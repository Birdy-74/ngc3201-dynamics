"""Surface densities by mass from the Baumgardt et al. (2023) HST counts.

Use the tabulated completeness correction once. We still have to account for
the part of each ring that the telescope actually saw. In the off-centre fields
an annulus may intersect only a few detector corners.
"""

import csv
import json
from pathlib import Path

import numpy as np
from matplotlib.path import Path as Outline
from scipy.stats import qmc

HERE = Path(__file__).resolve().parent
EDGES = np.array([0.367, 0.540, 0.666, 0.783])
LABELS = ["low", "middle", "high"]


def read(name):
    return np.genfromtxt(
        HERE / name, names=True, delimiter=",", dtype=None, encoding="utf-8"
    )


def save(name, rows):
    with (HERE / name).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def outlines(field):
    data = json.loads((HERE / "footprints.json").read_text())
    lon, lat = np.radians(data["centre_deg"])
    for polygon in data["polygons_deg"][field]:
        ra, dec = np.radians(polygon).T
        den = np.sin(dec) * np.sin(lat) + np.cos(dec) * np.cos(lat) * np.cos(ra - lon)
        east = np.cos(dec) * np.sin(ra - lon) / den
        north = (
            np.sin(dec) * np.cos(lat) - np.cos(dec) * np.sin(lat) * np.cos(ra - lon)
        ) / den
        yield Outline(np.rad2deg(np.column_stack([east, north])) * 60)


def footprint(field, inner, outer, seed, power=18):
    """Integrate the union of all field polygons over a sky annulus."""
    u, v = qmc.Sobol(2, scramble=True, seed=seed).random_base2(power).T
    radius = np.sqrt(inner**2 + (outer**2 - inner**2) * u)
    xy = radius[:, None] * np.column_stack(
        [np.cos(2 * np.pi * v), np.sin(2 * np.pi * v)]
    )
    covered = np.logical_or.reduce(
        [polygon.contains_points(xy) for polygon in outlines(field)]
    )
    area = np.pi * (outer**2 - inner**2) * covered.mean()
    return area, radius[covered].mean(), covered.mean()


def overlap(data, edges=EDGES, slope=0.0):
    """Allocate partial bins assuming dN/dm proportional to mass**slope.

    Boundaries are exact in the central field. Native outer bins differ, so
    propagate the shared-bin covariance when a bin contributes to two groups.
    """
    lo, hi = data["m1"], data["m2"]

    def integral(a, b):
        if slope == -1:
            return np.log(b / a)
        return (b ** (1 + slope) - a ** (1 + slope)) / (1 + slope)

    if not np.allclose(lo[1:], hi[:-1]) or edges[0] < min(lo) or edges[-1] > max(hi):
        raise ValueError("Insufficient coverage for this mass range")
    return np.array(
        [
            integral(np.clip(a, lo, hi), np.clip(b, lo, hi)) / integral(lo, hi)
            for a, b in zip(edges[:-1], edges[1:])
        ]
    )


def ratio_error(count, cov):
    gradient = np.array([-1 / count[0], 0.0, 1 / count[2]])
    return np.sqrt(gradient @ cov @ gradient)


def measured_bins():
    data = read("published_bins.csv")
    for inner in np.unique(data["r1_arcmin"]):
        group = data[data["r1_arcmin"] == inner]
        yield group["field"][0], inner, group["r2_arcmin"][0], group


def run():
    profiles = []
    totals = []
    for field, inner, outer, d in measured_bins():
        area, radius, fraction = footprint(field, inner, outer, 8901)
        check = footprint(field, inner, outer, 7213)[0]
        assert abs(area / check - 1) < 0.004
        row = dict(
            field=field,
            inner_arcmin=inner,
            outer_arcmin=outer,
            mean_arcmin=radius,
            area_arcmin2=area,
            coverage=fraction,
            second_area_arcmin2=check,
        )
        W = overlap(d)
        count = W @ d["N"]
        formal = W @ np.diag(d["reported_error"] ** 2) @ W.T
        # Some published errors are smaller than sqrt(corrected count).
        # For a sensitivity check, allow variance N / 0.75, as for a Poisson
        # sample thinned uniformly to 75%. These are illustrative error bars.
        cov = W @ np.diag(np.maximum(d["N"] / 0.75, d["reported_error"] ** 2)) @ W.T
        totals.append((inner, count, cov))
        for j, label in enumerate(LABELS):
            row[label + "_N"] = count[j]
            row[label + "_per_arcmin2"] = count[j] / area
            row[label + "_error_per_arcmin2"] = np.sqrt(cov[j, j]) / area
        row["ratio_high_low"] = count[2] / count[0]
        row["se_log_ratio"] = ratio_error(count, cov)
        row["formal_se_log_ratio"] = ratio_error(count, formal)
        for slope in (-2.0, 2.0):
            n = overlap(d, slope=slope) @ d["N"]
            row[f"ratio_slope_{int(slope)}"] = n[-1] / n[0]
        profiles.append(row)
        print(
            field,
            inner,
            round(area, 3),
            np.round(count / area, 1),
            round(count[-1] / count[0], 3),
        )
    save("corrected_profiles.csv", profiles)
    # Pool counts only within observed fields. No extrapolation into the gap.
    contrasts = []
    for label, inside, outside in [
        ("core_vs_near", (0, 0.667), (0.667, 1.5)),
        ("core_vs_edge", (0, 0.667), (1.5, 2.0)),
        ("central_vs_outer", (0, 1.5), (3.667, 8.333)),
        ("edge_vs_outer", (1.5, 2.0), (3.667, 8.333)),
    ]:
        results = []
        for lo, hi in [inside, outside]:
            keep = [(n, C) for r, n, C in totals if lo <= r < hi]
            n, C = map(sum, zip(*keep))
            results.append((n[-1] / n[0], ratio_error(n, C)))
        (r1, e1), (r2, e2) = results
        factor = r1 / r2
        err = 1.96 * np.hypot(e1, e2)
        contrasts.append(
            dict(
                regions=label,
                inside_ratio=r1,
                outside_ratio=r2,
                ratio_of_ratios=factor,
                low=factor * np.exp(-err),
                high=factor * np.exp(err),
            )
        )
        print(label, round(factor, 3), np.round(factor * np.exp([-err, err]), 3))
    save("published_contrasts.csv", contrasts)


if __name__ == "__main__":
    run()
