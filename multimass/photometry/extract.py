"""Prepare public photometry and the published artificial-star-corrected counts.

Only this optional import step requires h5py. No GCfit code is executed.
The selected ACS catalogue columns and GCfit data ship with the project.
"""

from pathlib import Path
import argparse
import csv
import gzip
import hashlib
import io
import json
import zipfile

import numpy as np

HERE = Path(__file__).resolve().parent
WHEEL_SHA = "00d331d351e0bb26b15214794b518cb276f92882507705d694cc4bb36d2c447b"
HUGS_SHA = "b3381c14451915108ba2fdef65ef0c4096ce5e786f017ea42cf337c8b5c3cc87"


def verify(path, digest):
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Input differs from the release used for this work: {path}")


def extract_counts(wheel):
    import h5py

    verify(wheel, WHEEL_SHA)
    with zipfile.ZipFile(wheel) as z:
        hdf = z.read("gcfit/resources/NGC3201.hdf")
        notice = z.read("gcfit-3.3.0.dist-info/licenses/LICENSE")
    (HERE / "GCfit-LICENSE.txt").write_bytes(notice)
    with (
        h5py.File(io.BytesIO(hdf)) as f,
        (HERE / "published_bins.csv").open("w", newline="") as stream,
    ):
        config = dict(
            centre_deg=[float(f.attrs[k]) for k in ("RA", "DEC")], polygons_deg={}
        )
        writer = csv.writer(stream)
        writer.writerow(
            ["field", "r1_arcmin", "r2_arcmin", "m1", "m2", "N", "reported_error"]
        )
        for label in ("allcomb", "Piotto"):
            group = f["mass_function"][label]
            assert group.attrs["notes"] == "completeness corrected"
            assert (
                group["r1"].attrs["unit"] == "arcmin"
                and group["m1"].attrs["unit"] == "Msun"
            )
            assert group.attrs["field_unit"] == "deg"
            for row in zip(
                *(group[k][:] for k in ("r1", "r2", "m1", "m2", "N", "ΔN")), strict=True
            ):
                writer.writerow([label, *row])
            polygons = []
            # Some HST fields contain multiple separate, closed detector chips.
            for key, vertices in group["fields"].attrs.items():
                if key == "unit":
                    continue
                start = 0
                for i, point in enumerate(vertices):
                    if i > start and np.array_equal(point, vertices[start]):
                        polygons.append(vertices[start : i + 1].tolist())
                        start = i + 1
                assert start == len(vertices)
            config["polygons_deg"][label] = polygons
    (HERE / "footprints.json").write_text(json.dumps(config, indent=2) + "\n")


def extract_hugs(path):
    verify(path, HUGS_SHA)
    names = "hugs_id x y F606W rms606 q606 n606 good606 F814W rms814 q814 n814 good814 p_member ra dec"
    buf = io.StringIO(newline="")
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(names.split())
    with path.open() as stream:
        for row in stream:
            if not row.strip() or row.startswith("#"):
                continue
            parts = row.split()
            writer.writerow(
                [
                    parts[i]
                    for i in (
                        35,
                        0,
                        1,
                        20,
                        21,
                        22,
                        24,
                        25,
                        26,
                        27,
                        28,
                        30,
                        31,
                        32,
                        33,
                        34,
                    )
                ]
            )
    (HERE / "hugs.csv.gz").write_bytes(gzip.compress(buf.getvalue().encode(), mtime=0))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hugs", type=Path)
    parser.add_argument("wheel", type=Path)
    args = parser.parse_args()
    extract_counts(args.wheel)
    extract_hugs(args.hugs)
