"""Select Hubble motions from their own catalogue and measure the overlap with Gaia."""

import argparse
import hashlib
import json
import tarfile
from pathlib import Path

import numpy as np
from dynamics import HERE
from catalogue import write_rows
from hst_recovery import tangent, match
from hubble_motion import SHA256, MEMBER
from mock_survey import Survey

APERTURE = 90.0  # arcseconds from the fixed catalogue centre


def optical(phot):
    """Photometry screens inspired by Vitral et al. 2022 §3.2.2, in both bands."""
    return (
        (phot[:, 9] != 9)  # saturation flag
        & (phot[:, 5] > 0.85 * phot[:, 4])  # enough exposures retained
        & (phot[:, 3] < 0.5)  # neighbour contamination
        & (phot[:, 1] < 0.2)  # photometric rms
        & (phot[:, 2] > 0.8)  # PSF quality
        & (abs(phot[:, 6]) < 0.15)  # shape residual
    )


def extract(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Expected the public HACKS v1.0 NGC 3201 bundle")
    with tarfile.open(path, "r:gz") as archive:
        h = np.loadtxt(archive.extractfile(MEMBER))
        phot = []
        for band in ("f606w", "f814w"):
            name = next(
                n
                for n in archive.getnames()
                if f"_{band}_" in n and n.endswith("-ep1.txt")
            )
            table = np.loadtxt(archive.extractfile(name))
            if not np.array_equal(h[:, -1], table[:, -1]):
                raise ValueError("Mismatched Hubble photometry and motion IDs")
            phot.append(table)
    b, i = phot
    xy = tangent(h[:, 0], h[:, 1])
    quality = (
        (h[:, 5:8:2].min(axis=1) > 0)
        & (h[:, 5:8:2].max(axis=1) < 0.2)
        & (h[:, 8:10].max(axis=1) < 2.5)
        & (h[:, 8:10].min(axis=1) >= 0)
        & (h[:, 12] >= 3)
        & (h[:, 11] >= 5)
        & (h[:, 11] > 0.85 * h[:, 10])
    )
    color = b[:, 0] - i[:, 0]
    # No cut on measured speed or cross-match status. Keep the aperture fixed
    # even when testing a displaced dynamical centre.
    good = (
        quality
        & optical(b)
        & optical(i)
        & (b[:, 0] > 13)
        & (b[:, 0] < 19.5)
        & (color > 0.25)
        & (color < 1.8)
    )
    # Identify the intersection for auditing and remove any duplicates at
    # the aperture boundary. Gaia does not decide who enters the HST sample.
    g = Survey().stars
    sky = tangent(g["ra"], g["dec"], g["pmra"], g["pmdec"], 2010.1 - 2017.5)
    idx, ok, _ = match(xy, sky, 0.3)
    anchor = ok & (g["phot_g_mean_mag"][idx] < 17)
    shift = np.median(sky[idx[anchor]] - xy[anchor], axis=0)
    idx, ok, dist = match(xy + shift, sky, 0.12)
    r = np.linalg.norm(xy + shift, axis=1)
    chosen = good & (r < APERTURE)
    rows = []
    for k in np.flatnonzero(chosen):
        rows.append(
            dict(
                hacks_id=int(h[k, -1]),
                east_arcsec=xy[k, 0] + shift[0],
                north_arcsec=xy[k, 1] + shift[1],
                radius_arcsec=r[k],
                F606W=b[k, 0],
                F814W=i[k, 0],
                pm_e=h[k, 4],
                pm_n=h[k, 6],
                err_e=h[k, 5],
                err_n=h[k, 7],
                raw_e=h[k, 13],
                raw_n=h[k, 15],
                raw_err_e=h[k, 14],
                raw_err_n=h[k, 16],
                baseline_yr=h[k, 12],
                correction_flag=int(h[k, 17]),
                final_gaia_id=int(g["source_id"][idx[k]]) if ok[k] else -1,
            )
        )
    write_rows(HERE / "hubble_core.csv", rows)
    checks = dict(
        source="Libralato et al. (2022), HACKS v1.0, doi:10.17909/jpfd-2m08",
        sha256=SHA256,
        input=len(h),
        selected=len(rows),
        match=int((chosen & ok).sum()),
        frame_shift_arcsec=shift.tolist(),
        median_match_arcsec=float(np.median(dist[chosen & ok])),
        flag_one=int(h[chosen, 17].sum()),
        flag_one_entire_catalogue=int(h[:, 17].sum()),
        different_pm=int(
            np.sum(chosen & ((h[:, 4] != h[:, 13]) | (h[:, 6] != h[:, 15])))
        ),
    )
    (HERE / "catalogue_check.json").write_text(json.dumps(checks, indent=2) + "\n")
    print(checks)


def read_core():
    return np.genfromtxt(
        HERE / "hubble_core.csv",
        names=True,
        delimiter=",",
        encoding="utf-8",
        dtype=None,
    )


def check_overlap():
    h = read_core()
    g = Survey().stars
    h_radius = np.hypot(h["east_arcsec"], h["north_arcsec"])
    rows = []
    for radius in [3, 6, 12, 24, 48, 90]:
        inner = h_radius < radius
        overlap = inner & (h["final_gaia_id"] > 0)
        local = g["radius_arcmin"] * 60 < radius
        gaia = local & (g["phot_g_mean_mag"] > 13) & (g["phot_g_mean_mag"] <= 19.5)
        # Separate the match anywhere in the final Gaia catalogue from the
        # intersection of two samples cut at the very same angular radius.
        joint = inner & np.isin(h["final_gaia_id"], g["source_id"][gaia])
        rows.append(
            dict(
                radius_arcsec=radius,
                hubble=int(inner.sum()),
                gaia_all=int(local.sum()),
                gaia_central_sample=int(gaia.sum()),
                common_in_aperture=int(joint.sum()),
                matched_any_final_gaia=int(overlap.sum()),
                absent_from_final_gaia=int(inner.sum() - overlap.sum()),
            )
        )
    write_rows(HERE / "apertures.csv", rows)
    print(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    extract(parser.parse_args().bundle)
    check_overlap()
