"""Rebuild the four-component host and the common family of central mass models."""

import argparse
import csv
from dataclasses import replace
import gzip
from pathlib import Path
import numpy as np

from fit_joint import OUT, Combined, FastFit, VARIABLES
from compare import HOSTS, FRACTIONS, PLUMMER, host_grid, read_table, survey
from catalogue import write_rows
from models import MASSES, library, FAINT, BRIGHT
from equilibrium import make_model
from dynamics import solve, Nested
from validate_embedded import check
from joint_cluster import physical_row
from global_df import refined_profile as refined_profile

# Keep the common null just once. Index 5 is point, 6 extended at 0.5%.
GRID = [("none", 0.0)] + [
    (kind, q) for q in FRACTIONS[1:] for kind in ("point", "extended")
]
INJECT = (0, 5, 6)


def masses(data):
    """Pool only the disjoint fitted sightlines. IDs must stay integers."""
    samples = {}
    for label, d, key in [
        ("hacks", data.hst, "hacks_id"),
        ("gaia", data.gaia, "source_id"),
    ]:
        with gzip.open(
            OUT.parents[2] / "photometry" / f"{label}_masses.csv.gz", "rt"
        ) as f:
            index = {int(r[key]): r for r in csv.DictReader(f)}
        samples[label] = [index[int(i)] for i in d.s[key]]
    values = np.array(
        [
            [float(r[k]) if int(r["usable"]) else np.nan for k in ("primary", "system")]
            for rows in samples.values()
            for r in rows
        ]
    )
    groups = np.r_[data.hst.group, data.gaia.group]
    results = []
    for j in (FAINT, BRIGHT):
        sample = values[groups == j]
        primary, system = np.nanmedian(sample, axis=0)
        results.append(
            dict(
                group=int(j),
                stars=len(sample),
                usable=np.isfinite(sample[:, 0]).sum(),
                original=MASSES[j],
                primary=primary,
                system=system,
            )
        )
    return results


def host(mode, summary):
    """Re-solve Poisson's equation and the four normalisations before embedding."""
    original = host_grid(HOSTS[0])[0]
    if mode == "original":
        return original
    m = MASSES.copy()
    for row in summary:
        m[row["group"]] = row[mode]
    base = library()[int(original.base_id)]
    assert np.isclose(base.delta, 0.5) and np.allclose(
        base.s2 * MASSES, base.s2[0] * MASSES[0]
    )
    # Hold the low-mass temperature, anisotropy prescription and shares fixed.
    # Only the tracer mass ratios change. The original amplitudes initialise the solve.
    revised = replace(base, s2=base.s2 * (MASSES / m) ** (2 * base.delta))
    return make_model(revised, int(original.base_id), 0.0, shares=original.shares)[0]


def grid(cache, mode="primary"):
    with np.load(cache / f"{mode}.npz", allow_pickle=False) as arrays:
        return [
            Nested(**{key: arrays[f"{k}_{key}"] for key in Nested.__annotations__})
            for k in range(len(GRID))
        ]


def params(row):
    return np.array([float(row[key]) for key in VARIABLES])


def starts(mode="primary"):
    with (OUT / "observed.csv").open() as f:
        rows = [r for r in csv.DictReader(f) if r["masses"] == mode]
    assert len(rows) == len(GRID)
    return np.array([params(r) for r in rows])


def build(cache):
    cache.mkdir(parents=True, exist_ok=True)
    data = Combined("floor")
    assert (
        len(data.gaia.s) == 10880
        and len(data.hst.s) == 3232
        and data.gaia.rv.sum() == 427
    )
    assert not np.intersect1d(
        data.gaia.s["source_id"], data.hst.s["final_gaia_id"]
    ).size
    summary = masses(data)
    write_rows(OUT / "tracers.csv", summary)
    print(summary, flush=True)
    fitter = FastFit(data)
    earlier = [r for r in read_table("nested/bridge.csv") if r["sample"] == "floor"]
    rows = []
    for mode in ["primary", "original", "system"]:
        base = host(mode, summary)
        arrays = {}
        for k, (kind, q) in enumerate(GRID):
            m, it, err, _ = solve(base, q, PLUMMER if kind == "extended" else 0.0)
            mass_error, slope = check(m)
            x, ll = fitter.fit(m, params(earlier[k]))
            brute = data.scores(m, x).sum()
            assert abs(ll - brute) < 1.0e-6
            if mode == "original":
                assert abs(ll - float(earlier[k]["loglike"])) < 0.01
            values = physical_row(survey(), m, x)
            values["central_msun"] = values.pop("bh_msun")
            values["floor_masyr"] = 0.2 * np.sqrt(values.pop("error_share"))
            rows.append(
                dict(
                    masses=mode,
                    kind=kind,
                    k=k,
                    loglike=ll,
                    mass_error=mass_error,
                    inner_slope=slope,
                    plummer_pc=values["rh_pc"] * m.scale,
                    **values,
                    **dict(zip(VARIABLES, x)),
                )
            )
            arrays.update({f"{k}_{key}": v for key, v in vars(m).items()})
        np.savez(cache / f"{mode}.npz", **arrays)
        print(mode, "checked and fitted", flush=True)
    write_rows(OUT / "observed.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    build(p.parse_args().cache)
