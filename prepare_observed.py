"""Match Gaia DR4 to VB21 memberships and remove NGC 3201's motion across the sky."""

import argparse
import csv
import gzip
import json
from collections import Counter
from pathlib import Path

import numpy as np

from download_gaia import HERE, RA, DEC

# Baumgardt's structural catalogue (linked in README). The published centre is
# (154.40343, -46.41248) deg; the query centre agrees to a fraction of an arcsecond.
DISTANCE, HALF_LIGHT = 4.74, 5.17  # kpc, projected pc
K = 4.74047 * DISTANCE  # multiply mas/yr by K to get km/s


def csv_rows(path):
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)


def both_fields(directory, name):
    # Disjoint inner cone and brighter outer annulus. Always require both so that
    # a partly downloaded field cannot masquerade as the intended 21 arcmin sample.
    for prefix in ("", "outer_"):
        yield from csv_rows(directory / f"{prefix}{name}.csv.gz")


def member_links(directory):
    """Keep unique probable DR3--DR4 pairs in this field. IDs stay exact strings."""
    with gzip.open(directory / "vb21_ngc3201.txt.gz", "rt") as f:
        next(f)  # VB21's file is whitespace-delimited; the last column is memberprob
        memberships = {cols[0]: float(cols[-1]) for line in f if (cols := line.split())}
    pairs = [
        (row["source_id"], row["dr3_source_id"])
        for row in csv_rows(directory / "neighbours.csv.gz")
    ]
    n4, n3 = Counter(x for x, y in pairs), Counter(y for x, y in pairs)
    unique = {x: y for x, y in pairs if n4[x] == 1 and n3[y] == 1}
    linked = {x: (y, memberships[y]) for x, y in unique.items() if y in memberships}
    return linked, dict(probable_pairs_in_tiles=len(pairs), unique_pairs_in_tiles=len(unique))


def axes_on_sky(ra, dec):
    """Unit vectors along RA (east), Dec (north), and away from the observer."""
    a, d = np.deg2rad(ra), np.deg2rad(dec)
    east = np.stack((-np.sin(a), np.cos(a), np.zeros_like(a)), axis=-1)
    north = np.stack((-np.cos(a) * np.sin(d), -np.sin(a) * np.sin(d), np.cos(d)), axis=-1)
    sight = np.stack((np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)), axis=-1)
    return east, north, sight


def correct_perspective(stars, centre=(RA, DEC)):
    """Subtract the projection of one bulk 3D velocity at *each* star's position.

    NGC 3201 recedes very quickly. Its bulk radial motion makes the cluster appear
    to contract on the sky, even in the absence of physical contraction.
    """
    e0, n0, l0 = axes_on_sky(*centre)
    es, ns, ls = axes_on_sky(stars["ra"], stars["dec"])
    pe, pn, rv = stars["pmra"], stars["pmdec"], stars["radial_velocity"]
    # The bulk is estimated only from high-confidence members with good astrometry.
    good = (stars["prob"] >= 0.99) & (stars["ruwe"] < 1.4) & (stars["pmra_error"] < 0.15)
    rv_good = good & np.isfinite(rv) & (stars["radial_velocity_error"] < 10)
    if good.sum() < 10 or rv_good.sum() < 5:
        raise ValueError("Too few reliable proper motions or radial velocities for a rest frame.")
    mu_e, mu_n, v0 = np.median(pe[good]), np.median(pn[good]), np.median(rv[rv_good])
    bulk = K * mu_e * e0 + K * mu_n * n0 + v0 * l0
    # At this star the outward radial direction is the great circle away from the centre.
    # Components in the LOCAL east/north basis give the exact covariance rotation.
    re, rn = -(es @ l0), -(ns @ l0)
    sin_sep = np.hypot(re, rn)
    co, si = re / np.maximum(sin_sep, 1e-16), rn / np.maximum(sin_sep, 1e-16)
    vx, vy = K * pe - es @ bulk, K * pn - ns @ bulk
    vR, vT = co * vx + si * vy, -si * vx + co * vy
    ve, vn = (K * stars["pmra_error"]) ** 2, (K * stars["pmdec_error"]) ** 2
    cov = K * K * stars["pmra_pmdec_corr"] * stars["pmra_error"] * stars["pmdec_error"]
    er = np.sqrt(co * co * ve + si * si * vn + 2 * co * si * cov)
    et = np.sqrt(si * si * ve + co * co * vn - 2 * co * si * cov)
    sep = np.arctan2(sin_sep, ls @ l0)
    # Tangent-plane offsets are for the sky map only. Radii use the true angle.
    east_arcmin = np.rad2deg(np.arctan2(ls @ e0, ls @ l0)) * 60
    north_arcmin = np.rad2deg(np.arctan2(ls @ n0, ls @ l0)) * 60
    return dict(
        radius_arcmin=np.rad2deg(sep) * 60,
        east_arcmin=east_arcmin,
        north_arcmin=north_arcmin,
        vR_kms=vR,
        vT_kms=vT,
        vlos_kms=rv - ls @ bulk,
        errR_kms=er,
        errT_kms=et,
        errlos_kms=stars["radial_velocity_error"],
        covRT_kms2=co * si * (vn - ve) + (co * co - si * si) * cov,
    ), [mu_e, mu_n, v0]


def prepare(directory):
    links, report = member_links(directory)
    field = list(both_fields(directory, "field"))
    ids = [r["source_id"] for r in field]
    if len(set(ids)) != len(ids):
        raise ValueError("The source catalogue has duplicate DR4 IDs.")
    report["field_stars"] = len(field)
    report["field_with_published_probability"] = sum(i in links for i in ids)
    report["changed_ids_with_published_probability"] = sum(
        i in links and i != links[i][0] for i in ids
    )
    # Export members down to P=.5, so the analysis can vary the threshold later.
    kept = [r for r in field if r["source_id"] in links and links[r["source_id"]][1] >= 0.5]
    nums = [k for k in field[0] if k != "source_id"]
    stars = {k: np.array([float(r[k]) if r[k].strip() else np.nan for r in kept]) for k in nums}
    ids = [r["source_id"] for r in kept]
    stars["prob"] = np.array([links[k][1] for k in ids])
    mask = np.isfinite(stars["pmra"] + stars["pmdec"] + stars["pmra_pmdec_corr"])
    mask &= (
        (stars["pmra_error"] > 0) & (stars["pmdec_error"] > 0) & (abs(stars["pmra_pmdec_corr"]) < 1)
    )
    ids = [x for x, keep in zip(ids, mask) if keep]
    stars = {k: v[mask] for k, v in stars.items()}
    extra, bulk = correct_perspective(stars)
    all_cols = {**stars, **extra}
    with (directory / "members.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["source_id", "dr3_source_id", *all_cols])
        for i, k in enumerate(ids):
            writer.writerow([k, links[k][0], *(f"{v[i]:.10g}" for v in all_cols.values())])
    report.update(
        exported_ge_50pct_valid_pm=len(ids),
        exported_with_rv=int(np.isfinite(stars["radial_velocity"]).sum()),
        bulk_pmra_pmdec_rv=bulk,
        distance_kpc=DISTANCE,
        plummer_scale_pc=HALF_LIGHT,
    )
    (directory / "sample.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE / "observed")
    prepare(parser.parse_args().data)
