"""Measure how the final selection depends on motion among Hubble reference members."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.special import expit
from scipy.optimize import brentq, minimize_scalar
from equilibrium import HERE
from catalogue import astrometry_ok, final_sample, write_rows
from hst_recovery import reference_catalogues, match
from mock_survey import R_EDGES, G_EDGES, speed_measure


def run(path):
    h, r, s, g, color, G, member, *_ = reference_catalogues(path)
    index, paired, _ = match(h, g, 0.12)
    ref = (member >= 90) & (color > 0.25) & (color < 1.8)
    good = ref & paired & astrometry_ok(s)[index]
    outcome = final_sample(s)[index]
    speed = speed_measure(
        s["vR_kms"][index],
        s["vT_kms"][index],
        s["errR_kms"][index] ** 2,
        s["errT_kms"][index] ** 2,
        s["covRT_kms2"][index],
    )
    cells = []
    for a, b in zip(R_EDGES[:-1], R_EDGES[1:]):
        for lo, hi in zip(G_EDGES[:-1], G_EDGES[1:]):
            mask = ref & (r >= a) & (r < b) & (G >= lo) & (G < hi)
            use = mask & good
            cells.append((speed[use], outcome[use], mask.sum(), a, lo, hi))

    def intercept(u, y, slope):
        if y.all():
            return 45.0
        if not y.any():
            return -45.0
        return brentq(lambda b: np.sum(expit(b + slope * u)) - y.sum(), -80.0, 80.0)

    def loss(slope, sets):
        total = 0.0
        for u, y, *_ in sets:
            logits = intercept(u, y, slope) + slope * u
            total += np.logaddexp(0, np.where(y, -logits, logits)).sum()
        return total

    slope = minimize_scalar(loss, args=(cells,), bounds=(-12, 12), method="bounded").x
    # Record the observed rates and the actual numerator/denominator in every cell.
    rows = []
    for u, y, n, a, lo, hi in cells:
        rows.append(
            dict(
                inner=a,
                g0=lo,
                g1=hi,
                hst=n,
                quality=len(y),
                final=y.sum(),
                quality_fraction=len(y) / n,
                membership_fraction=y.mean(),
                intercept=intercept(u, y, slope),
                speed_slope=slope,
            )
        )
    write_rows(HERE / "membership_selection.csv", rows)
    # Predict previously withheld selection decisions. Smoothing the cell
    # frequency gives a finite prediction in small all-success training cells.
    rng = np.random.default_rng(13081)
    folds = [rng.permutation(len(cell[0])) % 5 for cell in cells]
    heldout_gain = 0.0
    for fold in range(5):
        train = [
            (u[ids != fold], y[ids != fold]) for (u, y, *_), ids in zip(cells, folds)
        ]
        beta = minimize_scalar(
            loss, args=(train,), bounds=(-12, 12), method="bounded"
        ).x
        for (u, y, *_), ids, (u_train, y_train) in zip(cells, folds, train):
            expected = len(y_train) * (y_train.sum() + 0.5) / (len(y_train) + 1)
            score = []
            for b in (0.0, beta):
                const = brentq(
                    lambda a: expit(a + b * u_train).sum() - expected, -80, 80
                )
                logits = const + b * u[ids == fold]
                score.append(
                    -np.logaddexp(0, np.where(y[ids == fold], -logits, logits)).sum()
                )
            heldout_gain += score[1] - score[0]
    (HERE / "membership_validation.json").write_text(
        json.dumps(
            dict(
                quality_stars=sum(len(x[0]) for x in cells),
                final_stars=int(sum(x[1].sum() for x in cells)),
                fitted_speed_slope=slope,
                heldout_folds=5,
                heldout_loglike_gain=heldout_gain,
            ),
            indent=2,
        )
        + "\n"
    )
    print(
        "reference members with quality Gaia PMs, final, common speed slope, gain over radius/brightness alone:",
        sum(len(x[0]) for x in cells),
        sum(x[1].sum() for x in cells),
        slope,
        loss(0, cells) - loss(slope, cells),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hugs", type=Path)
    run(parser.parse_args().hugs)
