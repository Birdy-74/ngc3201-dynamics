"""Infer a distribution of plausible stellar masses from each star's light.

These are estimates conditional on cluster membership. A poor colour match
or missing colour is marked explicitly. A photometric fit cannot identify an
individual binary or remove all background stars.
"""

import csv
import gzip
import io
import json
import sys
from dataclasses import dataclass

import numpy as np

from colours import Calibration, DISTANCE, MU, hugs, reliable, track
from profiles import HERE, EDGES, LABELS, read, save

sys.path.insert(0, str(HERE.parents[1]))
from fit_observed import select


@dataclass
class Stars:
    name: str
    ids: np.ndarray
    radius: np.ndarray
    observed: np.ndarray
    magnitude: np.ndarray
    colour: np.ndarray
    err1: np.ndarray
    err2: np.ndarray
    gaia_id: np.ndarray


def samples(cal):
    """The two kinematic catalogues and a deeper Hubble photometric sample."""
    f = HERE.parent / "black_hole" / "nested" / "hubble_core.csv"
    h = read(f)
    xy = cal.pixels(np.column_stack([h["east_arcsec"], h["north_arcsec"]]))
    v, c = cal.correct(xy, h["F606W"], h["F814W"])
    yield Stars(
        "HACKS",
        h["hacks_id"],
        h["radius_arcsec"],
        h["F606W"],
        v,
        c,
        np.zeros(len(v)),
        np.zeros(len(v)),
        h["final_gaia_id"],
    )

    g = read(HERE.parents[1] / "observed" / "members.csv")
    # The archived CSV is a superset. Use exactly the motion-fit quality cut.
    g = g[select(g)]
    v = g["phot_g_mean_mag"]
    yield Stars(
        "Gaia",
        g["source_id"],
        60 * g["radius_arcmin"],
        v,
        v,
        g["bp_rp"],
        np.zeros(len(v)),
        np.zeros(len(v)),
        g["source_id"],
    )

    h = hugs()
    xy = np.column_stack([h["x"], h["y"]])
    r = np.linalg.norm(cal.sky(xy), axis=1)
    use = reliable(h) & (r < 90) & (h["F606W"] < 24.4)
    h = h[use]
    v, c = cal.correct(xy[use], h["F606W"], h["F814W"])
    yield Stars(
        "HUGS",
        h["hugs_id"],
        r[use],
        h["F606W"],
        v,
        c,
        h["rms606"] / np.sqrt(h["good606"]),
        h["rms814"] / np.sqrt(h["good814"]),
        np.full(len(v), -1),
    )


def population(tag, cal, binary=0.08, distance=DISTANCE, adjust=True):
    """Quadrature on the coeval track, weighted by the initial mass function."""
    tab = track(tag)
    birth, imf, now, stage = tab[:, [3, 4, 5, 9]].T
    if tag == "gaia":
        bands = tab[:, -3:].copy()
    else:
        bands = tab[:, [-4, -1]].copy()
        # Empirical correction to main-sequence colour. Retain the model's
        # brightness-to-mass scale so a chosen radius cannot dictate mass.
        if adjust:
            bands[stage == 1, 1] -= cal.correction(bands[stage == 1, 0] + MU)

    # Subdivide steep portions, avoiding fictitious stars in discontinuous
    # jumps from one evolutionary phase to a different branch.
    valid = (
        (np.diff(birth) > 0)
        & (np.diff(imf) > 0)
        & (stage[1:] < 9)
        & (abs(np.diff(bands[:, 0])) < 2.0)
    )
    left = np.flatnonzero(valid)
    steps = np.clip(np.ceil(abs(np.diff(bands[:, 0])[left]) / 0.026).astype(int), 1, 90)
    j = np.repeat(left, steps)
    frac = np.concatenate([(np.arange(n) + 0.5) / n for n in steps])

    def interpolate(y):
        return y[j] + frac * (y[j + 1] - y[j])

    mass = interpolate(now)
    ms = stage == 1
    evolved = (stage[j] > 1).astype(float)
    light = np.column_stack([interpolate(band) for band in bands.T])
    prior = np.repeat(np.diff(imf)[left] / steps, steps)
    pieces = []
    for q, prob in [
        (0, 1 - binary),
        (0.6, binary / 3),
        (0.8, binary / 3),
        (0.95, binary / 3),
    ]:
        if prob == 0:
            continue
        combined = light
        total = mass
        if q:
            other = q * interpolate(birth)
            # Use flux addition. A companion below the bottom of the stellar
            # grid contributes negligible light in our observed range.
            sec = np.column_stack(
                [np.interp(other, birth[ms], mag[ms], left=99.0) for mag in bands.T]
            )
            combined = -2.5 * np.log10(10 ** (-0.4 * light) + 10 ** (-0.4 * sec))
            total = mass + np.where(
                other < birth[ms].min(), other, np.interp(other, birth[ms], now[ms])
            )
        mag = combined[:, 0] + 5 * np.log10(distance * 100)
        colour = combined[:, -2] - combined[:, -1]
        pieces.append(
            np.column_stack(
                [
                    mag,
                    colour,
                    prior * prob,
                    mass,
                    total,
                    evolved,
                    np.full(len(j), q > 0),
                ]
            )
        )
    grid = np.concatenate(pieces)
    # Sorting by brightness limits the cost of evaluating each star's weights.
    return grid[grid[:, 0].argsort()]


KEYS = [
    "primary",
    "system",
    "p_evolved",
    "p_binary",
    "p_low",
    "p_middle",
    "p_high",
    "primary_p16",
    "primary_p50",
    "primary_p84",
    "system_p16",
    "system_p84",
    "min_distance",
]


def estimate(data, grid):
    result = np.full((len(data.ids), len(KEYS)), np.nan)
    is_gaia = data.name == "Gaia"
    ok = np.isfinite(data.colour + data.magnitude)
    order = np.flatnonzero(ok)
    order = order[np.argsort(data.magnitude[order])]
    for start in range(0, len(order), 160):
        sub = order[start : start + 160]
        mv = data.magnitude[sub, None]
        a, b = np.searchsorted(grid[:, 0], [mv.min() - 1.25, mv.max() + 1.25])
        if a == b:
            continue
        model, col, prior, primary, system, evolved, binary = grid[a:b].T
        dg = mv - model
        dc = data.colour[sub, None] - col
        # Adopt a width for departures from a single ideal isochrone.
        # In HST the same F606W error appears in magnitude and colour.
        v1 = data.err1[sub, None] ** 2
        v2 = data.err2[sub, None] ** 2
        var_m = v1 + (0.14 if is_gaia else 0.08) ** 2
        var_c = v1 + v2 + (0.10 if is_gaia else 0.025) ** 2
        chi = (var_c * dg**2 + var_m * dc**2 - 2 * v1 * dg * dc) / (
            var_m * var_c - v1**2
        )
        best = chi.min(axis=1)
        weight = np.exp(-0.5 * (chi - best[:, None])) * prior
        weight /= weight.sum(axis=1, keepdims=True)
        groups = [
            (primary >= l) & (primary < h) & (evolved == 0)
            for l, h in zip(EDGES, EDGES[1:])
        ]
        stats = weight @ np.column_stack([primary, system, evolved, binary, *groups])

        def quantiles(m, probs):
            index = np.argsort(m)
            cdf = np.cumsum(weight[:, index], axis=1)
            return [m[index[np.argmax(cdf >= p, axis=1)]] for p in probs]

        values = np.column_stack(
            [
                stats,
                *quantiles(primary, [0.16, 0.5, 0.84]),
                *quantiles(system, [0.16, 0.84]),
                np.sqrt(best),
            ]
        )
        values[best > 9, :-1] = np.nan
        result[sub] = values
    return dict(zip(KEYS, result.T))


def write_catalogue(s, m):
    out = io.StringIO(newline="")
    writer = csv.writer(out, lineterminator="\n")
    name = {"HUGS": "hugs_id", "HACKS": "hacks_id", "Gaia": "source_id"}[s.name]
    writer.writerow(
        [name, "radius_arcsec", "observed_mag", "fitted_mag", "colour", "usable", *KEYS]
    )

    def fmt(x):
        return f"{x:.6f}" if np.isfinite(x) else ""

    for j, identifier in enumerate(s.ids):
        writer.writerow(
            [
                identifier,
                fmt(s.radius[j]),
                fmt(s.observed[j]),
                fmt(s.magnitude[j]),
                fmt(s.colour[j]),
                int(np.isfinite(m["primary"][j])),
                *[fmt(m[k][j]) for k in KEYS],
            ]
        )
    path = HERE / (s.name.lower() + "_masses.csv.gz")
    path.write_bytes(gzip.compress(out.getvalue().encode(), mtime=0))


def membership_check(stars, m):
    """Who has an HST membership probability, even before cutting on it?"""
    h = hugs()
    order = np.argsort(h["hugs_id"])
    index = order[np.searchsorted(h["hugs_id"][order], stars.ids)]
    assert np.array_equal(h["hugs_id"][index], stars.ids)
    p = h["p_member"][index]
    rows = []
    for lo, hi in [(0, 40), (40, 90), (0, 90)]:
        ring = (stars.radius >= lo) & (stars.radius < hi)
        for name, a, b in zip(LABELS, EDGES, EDGES[1:]):
            use = ring & (m["primary"] >= a) & (m["primary"] < b)
            known = use & (p >= 0)
            rows.append(
                dict(
                    inner_arcsec=lo,
                    outer_arcsec=hi,
                    group=name,
                    assigned=int(use.sum()),
                    available=int(known.sum()),
                    above_or_at_90=int((p[known] >= 90).sum()),
                    fraction_available=known.sum() / use.sum(),
                )
            )
    save("membership.csv", rows)


def run():
    cal = Calibration()
    summary = []
    matched = {}
    for s in samples(cal):
        tag = "gaia" if s.name == "Gaia" else "acs"
        trials = [
            ("base", {}),
            ("single", dict(binary=0.0)),
            ("more_binaries", dict(binary=0.2)),
            ("near", dict(distance=4.64)),
            ("far", dict(distance=5.05)),
        ]
        if tag == "acs":
            trials.extend(
                [
                    ("old", dict(tag="old")),
                    ("metal_poor", dict(tag="poor")),
                    ("no_colour_shift", dict(adjust=False)),
                ]
            )
        for trial, params in trials:
            grid = population(**dict({"tag": tag, "cal": cal}, **params))
            m = estimate(s, grid)
            ok = np.isfinite(m["primary"])
            if trial == "base":
                write_catalogue(s, m)
                if s.name == "HUGS":
                    membership_check(s, m)
                matched[s.name] = (s, m)
                print(s.name, ok.sum(), len(ok), flush=True)
            for label, ix in [("bright", s.observed <= 18), ("faint", s.observed > 18)]:
                take = ok & ix
                p = m["primary"][take]
                summary.append(
                    dict(
                        sample=s.name,
                        trial=trial,
                        group=label,
                        count=int(ix.sum()),
                        assigned=int(take.sum()),
                        median_primary=np.median(p),
                        mean_primary=p.mean(),
                        median_system=np.median(m["system"][take]),
                        mean_system=np.mean(m["system"][take]),
                        mean_evolved_probability=np.mean(m["p_evolved"][take]),
                        mean_binary_probability=np.mean(m["p_binary"][take]),
                        median_p84_minus_p16=np.median(
                            (m["primary_p84"] - m["primary_p16"])[take]
                        ),
                    )
                )
    save("mass_summary.csv", summary)
    h, a = matched["HACKS"]
    g, b = matched["Gaia"]
    i, j, k = np.intersect1d(h.gaia_id, g.ids, return_indices=True)
    delta = a["primary"][j] - b["primary"][k]
    keep = np.isfinite(delta)
    out = dict(
        matched=len(i),
        both_usable=int(keep.sum()),
        median_hst_minus_gaia=float(np.nanmedian(delta)),
        absolute_difference_50_90=np.nanpercentile(abs(delta), [50, 90]).tolist(),
    )
    (HERE / "matched_check.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out)


if __name__ == "__main__":
    run()
