"""Apply the two speed-dependent probabilities to the common real star sample."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import expit, roots_legendre

from measure import measure, HERE, load_models, write_rows, speed_measure
from simulate import Scene
from recovery import ERROR_SHARES, projected_variances, velocity_log, STELLAR_MASS


def survival(u, base, slope):
    """Product for having a probability and passing the 90% cut given that link."""
    return expit(base[0] + slope[0] * u) * expit(base[1] + slope[1] * u)


def normalizer(formal, total, base, slope, order):
    """Mean survival under the candidate model, including noisy Gaia measurements.

    Write u=log(1+y' B^-1 y) with B=25 I + quoted covariance.
    In standard normal coordinates half the squared radius t is exponential.
    The quadratic form becomes 2t (mean + span cos(2 angle)), where mean
    and span are half the sum and difference of the two generalised eigenvalues.
    """
    b, d, f = formal
    b, d = b + 25, d + 25
    a, c, e = total
    det = b * d - f * f
    mean = (a * d + c * b - 2 * e * f) / (2 * det)
    span = np.sqrt(np.maximum(0, mean**2 - (a * c - e**2) / det))
    x, w = roots_legendre(order)
    r = 3 * (1 + x)
    # t=r^2 on [0,36]. The discarded exponential tail weighs <3e-16.
    weights = 6 * r * w * np.exp(-r * r)
    n = order // 4
    result = 0.0
    for angle in np.pi * (np.arange(n) + 0.5) / n:
        u = np.log1p(2 * r[:, None] ** 2 * (mean + span * np.cos(angle)))
        result += weights @ survival(u, base, slope)
    return result / n


def scan(cat, models, base, slope, order=24):
    formal = cat.covariance[:3]
    y = cat.motion
    rv = np.isfinite(y[2])
    log_s = np.log(survival(speed_measure(*y[:2], *formal), base, slope))
    rows = []
    for model in models:
        var = projected_variances(model, cat)
        candidates = []
        for eta in ERROR_SHARES:
            rr, tt, rt = formal + eta * cat.extra
            err = rr, tt, cat.covariance[3]
            # Treat the 2% broad component as a fraction after selection.
            tail = np.log(0.02) + velocity_log(y, err, rt, rv, [80.0**2] * 3)

            def loss(factor):
                member = velocity_log(y, err, rt, rv, var * factor)
                if np.any(slope):
                    total = (rr + var[0] * factor, tt + var[1] * factor, rt)
                    member += log_s - np.log(
                        normalizer(formal, total, base, slope, order)
                    )
                return -np.logaddexp(np.log(0.98) + member, tail).sum()

            opt = minimize_scalar(loss, bounds=(0.3, 3.0), method="bounded")
            assert opt.success and 0.301 < opt.x < 2.999
            candidates.append((-opt.fun, opt.x * STELLAR_MASS, eta))
        ll, mass, eta = max(candidates)
        rows.append(
            dict(
                q=round(float(model.q), 6),
                stellar=mass,
                central=model.q * mass,
                extra_share=eta,
                loglike=ll,
            )
        )
    peak = max(row["loglike"] for row in rows)
    for row in rows:
        row["loss"] = 2 * (peak - row["loglike"])
    return rows


def run(path):
    d = measure(path)
    scene = Scene(d)
    cat = scene.observed()
    models = load_models()
    base = scene.base[3:, d.stages[-1]]
    slope = scene.slope[3:]
    assert np.allclose(
        speed_measure(*cat.motion[:2], *cat.covariance[:3]), d.speed[d.stages[-1]]
    )
    rows = []
    for factor in (0.0, 0.5, 1.0, 1.5):
        fit = scan(cat, models, base, slope * factor)
        rows.extend(dict(speed_factor=factor, **r) for r in fit)
        print(factor, min(fit, key=lambda r: r["loss"]), fit[0]["loss"], flush=True)
    refined = scan(cat, models, base, slope, 48)
    delta = max(
        abs(a["loss"] - b["loss"])
        for a, b in zip(
            [r for r in rows if r["speed_factor"] == 1], refined, strict=True
        )
    )
    # Direct simulation at a subsample of measured error ellipses checks quadrature.
    ix = np.linspace(0, len(cat.R) - 1, 40, dtype=int)
    formal = cat.covariance[:3, ix]
    rr, tt, rt = formal + cat.extra[:, ix]
    v = projected_variances(models[3], cat)[:, ix]
    a, b = rr + v[0], tt + v[1]
    target = normalizer(formal, (a, b, rt), base[:, ix], slope, 24)
    x, y = np.random.default_rng(1612).normal(size=(2, 50000, len(ix)))
    u = speed_measure(
        np.sqrt(a) * x, rt / np.sqrt(a) * x + np.sqrt(b - rt**2 / a) * y, *formal
    )
    p = survival(u, base[:, ix], slope)
    z = (p.mean(axis=0) - target) / (p.std(axis=0) / np.sqrt(len(p)))
    checks = dict(
        stars=len(cat.R),
        rv=int(np.isfinite(cat.motion[2]).sum()),
        max_change_double_order=delta,
        mc_draws=len(p),
        mc_stars=len(ix),
        max_abs_mc_z=float(np.max(np.abs(z))),
    )
    print(checks)
    assert delta < 0.005 and checks["max_abs_mc_z"] < 5
    write_rows(HERE / "real_profile.csv", rows)
    (HERE / "numerics.json").write_text(json.dumps(checks, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hugs", type=Path)
    run(parser.parse_args().hugs)
