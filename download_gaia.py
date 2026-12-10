"""Download a small, reproducible Gaia DR4 field around NGC 3201 from ESA.

The archive query makes no velocity or membership cut. A second query supplies
the cross-release identifiers needed to attach published EDR3 memberships.
The compressed full-sky Gaia catalogue is never downloaded.
"""

import argparse
import csv
import gzip
import hashlib
import io
import json
import tempfile
import zipfile
from datetime import datetime, timezone
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen


HERE = Path(__file__).resolve().parent
TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
MEMBERSHIP = "https://zenodo.org/records/4891252/files/clusters.zip?download=1"
RA, DEC, RADIUS, G_LIMIT = 154.4034, -46.4125, 0.20, 19.5
OUTER_RADIUS, OUTER_G = 0.35, 18.0  # reach beyond five projected half-light radii
FIELD = f"""1 = CONTAINS(POINT('ICRS',g.ra,g.dec),
        CIRCLE('ICRS',{RA},{DEC},{RADIUS}))
    AND g.phot_g_mean_mag <= {G_LIMIT}"""
OUTER = f"""1 = CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{RA},{DEC},{OUTER_RADIUS}))
    AND 0 = CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{RA},{DEC},{RADIUS}))
    AND g.phot_g_mean_mag <= {OUTER_G}"""
SOURCE = "gaiadr4.gaia_source AS g"
COLUMNS = """g.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp,
    g.parallax, g.parallax_error, g.pmra, g.pmdec,
    g.pmra_error, g.pmdec_error, g.pmra_pmdec_corr, g.ruwe,
    g.radial_velocity, g.radial_velocity_error"""


def query(adql):
    params = dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=200000, QUERY=adql)
    request = Request(TAP + "?" + urlencode(params), headers={"Accept-Encoding": "gzip"})
    with urlopen(request, timeout=180) as response:
        data = response.read()
        if response.headers.get("Content-Encoding", "").lower() == "gzip":
            data = gzip.decompress(data)
    if data.lstrip().startswith(b"<"):
        raise RuntimeError("The archive returned an error: " + data[:1500].decode(errors="replace"))
    return data


def fetch_table(directory, name, table, columns, footprint=FIELD):
    """Keep the exact ADQL and verify that the export was not silently truncated."""
    stmt = f"SELECT {columns}\nFROM {table}\nWHERE {footprint}"
    count_stmt = f"SELECT COUNT(*) AS n FROM {table} WHERE {footprint}"
    # Reuse only an export made with exactly this query. Check its row count even
    # on a rerun and reject any truncated or changed catalogue before publication.
    adql_path, csv_path = directory / f"{name}.adql", directory / f"{name}.csv.gz"
    cached = (
        csv_path.exists() and adql_path.exists() and adql_path.read_text().strip() == stmt.strip()
    )
    data = gzip.decompress(csv_path.read_bytes()) if cached else query(stmt)
    expected = int(next(csv.DictReader(io.StringIO(query(count_stmt).decode())))["n"])
    rows = sum(1 for _ in csv.DictReader(io.StringIO(data.decode())))
    if rows != expected or rows == 0:
        raise RuntimeError(f"{name}: expected {expected} rows, received {rows}")
    (directory / f"{name}.adql").write_text(stmt + "\n", encoding="utf-8")
    (directory / f"{name}.csv.gz").write_bytes(gzip.compress(data, mtime=0))
    return {"rows": rows, "sha256_uncompressed": hashlib.sha256(data).hexdigest()}


def get_neighbours(directory):
    """Fetch probable ESA crossmatches by indexed ID range, then match locally.

    Gaia source IDs encode a sky pixel in their high bits. Group nearby occupied
    pixels to avoid joining two multi-billion-row tables in an anonymous cone query.
    Neighbours outside the exact cone are retained here to expose ambiguous pairs.
    """
    ids = []
    for name in ("field", "outer_field"):
        with gzip.open(directory / f"{name}.csv.gz", "rt") as f:
            ids.extend(int(r["source_id"]) for r in csv.DictReader(f))
    # Order-8 HEALPix pixel = source_id // 2^43. Consecutive pixels can share a request.
    pixels = sorted(set(i >> 43 for i in ids))
    groups = []
    for pix in pixels:
        if groups and pix == groups[-1][-1] + 1 and len(groups[-1]) < 3:
            groups[-1].append(pix)
        else:
            groups.append([pix])
    trace = directory / "queries"
    trace.mkdir(exist_ok=True)

    def fetch(group):
        a, b = group[0] << 43, ((group[-1] + 1) << 43) - 1
        condition = f"source_id BETWEEN {a} AND {b} AND probable_match = 'true'"
        name = f"matches_{group[0]}_{group[-1]}"
        result = fetch_table(
            trace, name, "gaiadr4.dr3_neighbourhood", "source_id, dr3_source_id", condition
        )
        return name, result

    with ThreadPoolExecutor(max_workers=2) as pool:
        parts = dict(pool.map(fetch, groups))
    data = io.BytesIO()
    data.write(b"source_id,dr3_source_id\n")
    for name in parts:
        with gzip.open(trace / f"{name}.csv.gz", "rb") as part:
            next(part)
            data.write(part.read())
    content = data.getvalue()
    (directory / "neighbours.csv.gz").write_bytes(gzip.compress(content, mtime=0))
    return dict(
        rows=sum(r["rows"] for r in parts.values()),
        parts=parts,
        sha256_uncompressed=hashlib.sha256(content).hexdigest(),
    )


def _zip_entries(archive):
    return [archive.getinfo(name) for name in ("catalogues/NGC_3201.txt", "!readme.txt")]


def _download_member_ranges(path):
    """In a ZIP the directory is at the end. Request it, then the two entries we use."""

    def fetch(range_header):
        with urlopen(Request(MEMBERSHIP, headers={"Range": range_header}), timeout=150) as r:
            if r.status != 206:
                raise RuntimeError(
                    "Zenodo did not honour a byte-range request. Use --membership-zip."
                )
            return r.read(), r.headers["Content-Range"]

    tail, content_range = fetch("bytes=-65536")
    size = int(content_range.split("/")[-1])
    with path.open("w+b") as f:
        f.seek(size - len(tail))
        f.write(tail)
        with zipfile.ZipFile(f) as z:
            members = _zip_entries(z)
            offsets = sorted(i.header_offset for i in z.infolist()) + [z.start_dir]
        for member in members:
            start = member.header_offset
            end = min(o for o in offsets if o > start) - 1
            data, received = fetch(f"bytes={start}-{end}")
            if received != f"bytes {start}-{end}/{size}" or len(data) != end - start + 1:
                raise RuntimeError("Unexpected ZIP byte range.")
            f.seek(start)
            f.write(data)


def get_membership(directory, local_zip=None):
    """Keep the published table and its column definitions. ZipFile checks both CRCs."""
    with tempfile.TemporaryDirectory() as temp:
        archive = Path(local_zip) if local_zip else Path(temp) / "clusters.zip"
        if local_zip is None:
            _download_member_ranges(archive)
        with zipfile.ZipFile(archive) as z:
            table_entry, readme = _zip_entries(z)
            table = z.read(table_entry)
            (directory / "vb21_ngc3201.txt.gz").write_bytes(gzip.compress(table, mtime=0))
            (directory / "vb21_readme.txt").write_bytes(z.read(readme))
    return dict(
        url=MEMBERSHIP, member=table_entry.filename, sha256=hashlib.sha256(table).hexdigest()
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "observed")
    parser.add_argument(
        "--membership-zip", type=Path, help="Reuse a previously downloaded VB21 file."
    )
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    report = dict(
        archive=TAP,
        release="Gaia DR4",
        utc=datetime.now(timezone.utc).isoformat(),
        cluster="NGC 3201",
        pointing_deg=[RA, DEC],
        radius_deg=RADIUS,
        g_max=G_LIMIT,
        annulus_outer_deg=OUTER_RADIUS,
        annulus_g_max=OUTER_G,
    )
    for key, footprint in [("field", FIELD), ("outer_field", OUTER)]:
        report[key] = fetch_table(args.out, key, SOURCE, COLUMNS, footprint)
        print(f"{key}: {report[key]['rows']} rows verified", flush=True)
    report["neighbours"] = get_neighbours(args.out)
    if args.membership_zip or not (args.out / "vb21_ngc3201.txt.gz").exists():
        report["membership"] = get_membership(args.out, args.membership_zip)
    else:
        data = gzip.decompress((args.out / "vb21_ngc3201.txt.gz").read_bytes())
        report["membership"] = dict(
            url=MEMBERSHIP,
            member="catalogues/NGC_3201.txt",
            sha256=hashlib.sha256(data).hexdigest(),
        )
    if (
        report["membership"]["sha256"]
        != "509b005f18e616e77f2ef60374f144d70a09f45600c17dac8cd90ac212ba4ebc"
    ):
        raise ValueError("Membership bytes differ from the checked Zenodo version.")
    (args.out / "provenance.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
