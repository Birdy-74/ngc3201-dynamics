"""Refit the continuous parameters at two external reference distances.

This tests how much of the difference with previous mass estimates is due to
distance. Multiply transverse speeds by D'/D to preserve their angular scale
in the starting guess. The available line-of-sight velocities are in km/s.
"""

import numpy as np
from catalogue import HERE, write_rows
from fit_king import df_scores, row
from joint_fit import improve
from models import library
from refine_king import observations, parameters, read


def run():
    obs = observations()
    fit = next(
        r
        for r in read("joint_fits.csv")
        if int(r["model"]) == 16 and int(r["power"]) == 11
    )
    m = library()[16]
    free = parameters(fit)
    rows = []
    for d in (free[2], 4.74, 4.635907):
        p = free.copy()
        if d != free[2]:
            p[[0, 3, 4]] *= d / free[2]
            p[2] = d
            for power, seed in [(7, 2191), (8, 3359)]:
                p = improve(obs, m, p, power, seed, np.array([0, 1, 3, 4, 5, 6, 7]))
        scores = df_scores(obs, m, p, [p[:2]], 11, 4711)[0]
        rows.append(row(16, m, p, scores.sum()))
    write_rows(HERE / "distance_check.csv", rows)


if __name__ == "__main__":
    run()
