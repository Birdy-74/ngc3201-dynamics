"""Fit conditional survival probabilities and validate them on five sky wedges."""

import argparse
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

from measure import (
    HERE,
    STAGES,
    R_EDGES,
    G_EDGES,
    measure,
    pair_probability,
    write_rows,
)


def design(d, crowding=True, bands=True):
    """Rows use only information available from the Hubble scene."""
    r = np.searchsorted(R_EDGES, d.radius, side="right") - 1
    g = np.searchsorted(G_EDGES, d.G, side="right") - 1
    cell = 4 * r + g
    # Twelve offsets share one global mean. Regularisation limits extreme
    # predictions in cells with as few as four bright reference stars.
    terms = {"constant": np.ones(len(cell))}
    for k in range(12):
        terms[f"cell_{k}"] = 1.0 * (cell == k)
    terms["G"] = d.G - 18
    terms["faint_end"] = np.maximum(d.G - 19, 0) * 5
    terms["radius"] = d.radius - 0.75
    if crowding:
        # Use the published probability as a predictor, not a second rejection.
        # Zero deficit means no known brighter star inside two arcsec.
        terms["pair_deficit"] = 1 - pair_probability(d.rho, np.minimum(d.dm, 5)) / 0.96
        terms["near"] = np.exp(-d.rho / 0.5) * 3
        terms["contrast"] = np.exp(-d.rho) * np.minimum(d.dm, 5)
        terms["density"] = np.log1p(d.count)
        if bands:
            # Allow a sharper loss of cross-release links than a smooth
            # exponential predicts. These are the reporting bins in stages.csv.
            terms["inside_half"] = 2.0 * (d.rho < 0.5)
            terms["half_to_one"] = 2.0 * ((d.rho >= 0.5) & (d.rho < 1.0))
            terms["one_to_two"] = 2.0 * ((d.rho >= 1.0) & (d.rho <= 2.0))
    return np.column_stack(list(terms.values())), list(terms)


def logistic(x, y):
    """Binomial log likelihood with a fixed small ridge penalty, except on the mean."""

    def cost(b):
        u = x @ b
        penalty = b.copy()
        penalty[0] = 0.0
        loss = (np.logaddexp(0, u) - y * u).sum() + 0.5 * (penalty @ penalty)
        return loss, x.T @ (expit(u) - y) + penalty

    result = minimize(
        cost,
        np.zeros(x.shape[1]),
        jac=True,
        method="L-BFGS-B",
        options=dict(ftol=1e-12, maxiter=500),
    )
    if not result.success:
        raise RuntimeError(result.message)
    return result.x


def fit_chain(d, train, crowding=True, motion=True, bands=True):
    """Each fit sees only training stars surviving all earlier stages."""
    x, names = design(d, crowding, bands)
    rows, base, slopes = [], [], []
    use = train.copy()
    for k, (stage, y) in enumerate(zip(STAGES, d.stages)):
        speed = motion and k >= 3
        features = np.column_stack((x, d.speed)) if speed else x
        b = logistic(features[use], y[use])
        base.append(x @ b[: x.shape[1]])
        slopes.append(b[-1] if speed else 0.0)
        rows.append(
            dict(stage=stage, n=use.sum(), **dict(zip(names, b)), speed=slopes[-1])
        )
        use &= y
    return np.array(base), np.array(slopes), rows


def validate(d):
    all_rows = np.ones(len(d.G), bool)
    base, slope, rows = fit_chain(d, all_rows)
    write_rows(HERE / "coefficients.csv", rows)
    angle = np.arctan2(d.h[:, 1], d.h[:, 0]) % (2 * np.pi)
    fold = np.floor(5 * angle / (2 * np.pi)).astype(int)
    result, effects, by_distance = [], [], []
    for label, crowd, motion in [
        ("brightness_radius", False, False),
        ("crowding", True, False),
        ("smooth_speed", True, True),
        ("crowding_speed", True, True),
    ]:
        pred = np.zeros_like(base)
        for j in range(5):
            test = fold == j
            b, m, _ = fit_chain(d, ~test, crowd, motion, bands=label != "smooth_speed")
            pred[:, test] = expit(b[:, test] + m[:, None] * d.speed[test])
            if label == "crowding_speed":
                effects.append(dict(held_out=j, link=m[3], membership=m[4]))
        # Use conditional scores. A star without quality motions has no speed
        # to insert into the last two stages. A forward mock supplies that speed.
        use = all_rows.copy()
        for stage, y, p in zip(STAGES, d.stages, pred):
            for start, end in [(0, 0.5), (0.5, 1), (1, 2.001), (2.001, np.inf)]:
                a = use & (d.rho >= start) & ((d.rho < end) | np.isinf(end))
                by_distance.append(
                    dict(
                        model=label,
                        stage=stage,
                        sep0=start,
                        sep1=end,
                        n=a.sum(),
                        observed=y[a].sum(),
                        expected=p[a].sum(),
                    )
                )
            for j in [-1, 0, 1, 2, 3, 4]:
                a = use if j == -1 else use & (fold == j)
                loss = -np.log(np.where(y[a], p[a], 1 - p[a]))
                result.append(
                    dict(
                        model=label,
                        stage=stage,
                        wedge=j,
                        n=a.sum(),
                        observed=y[a].sum(),
                        expected=p[a].sum(),
                        brier=np.mean((y[a] - p[a]) ** 2),
                        log_loss=loss.mean(),
                    )
                )
            use &= y
    write_rows(HERE / "held_out.csv", result)
    write_rows(HERE / "held_out_separation.csv", by_distance)
    write_rows(HERE / "speed_stability.csv", effects)
    # Show separately whether a published probability exists and whether it passes.
    counts = []
    for lo, hi in zip([0, 0.5, 1, 1.5], [0.5, 1, 1.5, np.inf]):
        use = d.stages[2] & (d.speed >= lo) & (d.speed < hi)
        counts.append(
            dict(
                speed0=lo,
                speed1=hi,
                quality=use.sum(),
                linked=d.stages[3, use].sum(),
                final=d.stages[4, use].sum(),
            )
        )
    write_rows(HERE / "speed.csv", counts)
    print("Slopes", slope)
    for row in result:
        if row["wedge"] == -1:
            print(
                row["model"],
                row["stage"],
                round(row["expected"], 1),
                round(row["log_loss"], 5),
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hugs", type=Path)
    validate(measure(parser.parse_args().hugs))
