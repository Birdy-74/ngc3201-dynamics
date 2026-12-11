"""Refine each equilibrium's size and velocity scales and repeat the DF integration.

The coarse grid screens equilibria. Within each segregation value, carry two
distinct equilibria forward. At each one recalculate the likelihood around
the best coarse scales and fit a local quadratic in their logarithms.
"""

import csv
import numpy as np
from catalogue import HERE, DATA, write_rows
from fit_king import Observations, df_scores, row, select
from models import library

PARAMETERS = (
    "velocity_unit",
    "rh_arcmin",
    "d_kpc",
    "delta_e_kms",
    "delta_n_kms",
    "delta_los_kms",
    "centre_e_arcsec",
    "centre_n_arcsec",
)


def observations():
    stars = np.genfromtxt(
        DATA / "members.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"
    )
    return Observations(stars[select(stars)])


def read(name):
    with (HERE / name).open() as f:
        return list(csv.DictReader(f))


def parameters(record):
    return np.array([float(record[name]) for name in PARAMETERS])


def shortlist(rows):
    ordered = sorted(rows, key=lambda r: float(r["loglike"]), reverse=True)
    seen = set()
    selected = []
    for r in ordered:
        i = int(r["model"])
        if i not in seen and sum(s["delta"] == r["delta"] for s in selected) < 2:
            seen.add(i)
            selected.append(r)
    return selected


def quadratic_peak(offsets, values, max_step=1.0):
    x, y = offsets.T
    design = np.column_stack((np.ones(len(x)), x, y, x * x / 2, x * y, y * y / 2))
    fallback = offsets[np.argmax(values)]
    if np.linalg.matrix_rank(design) < 6:
        return fallback
    _, gx, gy, xx, xy, yy = np.linalg.lstsq(design, values - values.max(), rcond=None)[
        0
    ]
    hessian = np.array([[xx, xy], [xy, yy]])
    if np.linalg.eigvalsh(hessian).max() >= 0:
        return fallback
    step = -np.linalg.solve(hessian, [gx, gy])
    return np.clip(step, -max_step, max_step)


def main():
    obs = observations()
    models = library()
    results = []
    for r in shortlist(read("df_grid.csv")):
        i = int(r["model"])
        m, par = models[i], parameters(r)
        # First centre a local grid on the interpolated coarse maximum. All
        # final scores are evaluated at actual physical parameter values.
        coarse = [rr for rr in read("df_grid.csv") if int(rr["model"]) == i]
        steps = np.array([0.040, 0.10])
        x = np.array([np.log(parameters(rr)[:2] / par[:2]) / steps for rr in coarse])
        estimate = quadratic_peak(x, np.array([float(rr["loglike"]) for rr in coarse]))
        par[:2] *= np.exp(steps * estimate)
        steps = np.array([0.017, 0.045])
        offsets = np.array([(x, y) for x in (-1, 0, 1) for y in (-1, 0, 1)])
        scales = par[:2] * np.exp(offsets * steps)
        keep = scales[:, 1] * m.rt > obs.geometry(par)[0].max()
        offset, scales = offsets[keep], scales[keep]
        scores = df_scores(obs, m, par, scales, 8, 1103)
        refined = par[:2] * np.exp(steps * quadratic_peak(offset, scores.sum(axis=1)))
        if refined[1] * m.rt <= obs.geometry(par)[0].max():
            refined = scales[scores.sum(axis=1).argmax()]
        par[:2] = refined
        # The same integration sequence is shared across models inside each
        # run. The two runs use separate scrambles, star shifts and resolutions.
        for power, seed in [(9, 7291), (10, 8923)]:
            bright, faint = df_scores(obs, m, par, [par[:2]], power, seed)[0]
            results.append(
                dict(
                    **row(i, m, par, bright + faint),
                    bright_loglike=bright,
                    faint_loglike=faint,
                    power=power,
                    seed=seed,
                )
            )
        write_rows(HERE / "refined.csv", results)
        print("Verified model", i, "delta", float(m.delta), flush=True)


if __name__ == "__main__":
    main()
