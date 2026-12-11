"""Locate which measured stars distinguish two globally fitted equilibria."""

import numpy as np
from catalogue import HERE, write_rows
from fit_king import star_scores
from models import library, BRIGHT, FAINT
from refine_king import read, observations, parameters


def run():
    obs, models = observations(), library()
    rows = [r for r in read("joint_fits.csv") if int(r["power"]) == 10]
    scores = []
    for r in [
        max(rows, key=lambda r: float(r["loglike"])),
        next(r for r in rows if float(r["delta"]) == 0),
    ]:
        p = parameters(r)
        blocks = star_scores(obs, models[int(r["model"])], p, [p[:2]], 10, 8923)
        scores.append(np.concatenate([values[0] for values, _ in blocks]))
    advantage = scores[0] - scores[1]
    table = []
    for a, b in [(0, 0.4), (0.4, 0.8), (0.8, 1.5), (1.5, 2.5), (2.5, 12), (12, 21.01)]:
        for j in (BRIGHT, FAINT):
            take = (
                (obs.s["radius_arcmin"] >= a)
                & (obs.s["radius_arcmin"] < b)
                & (obs.groups == j)
            )
            table.append(
                dict(
                    inner=a,
                    outer=b,
                    group="bright" if j == BRIGHT else "faint",
                    n=int(take.sum()),
                    gain=advantage[take].sum(),
                )
            )
    if sum(r["n"] for r in table) != len(obs.s):
        raise ValueError("The rings must partition the sample")
    write_rows(HERE / "preference_by_radius.csv", table)


if __name__ == "__main__":
    run()
