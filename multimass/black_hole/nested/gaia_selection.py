"""Condition the central Gaia velocity likelihood on surviving the membership cut.

This isolates the normalisation in Binney (9.5)–(9.12) with the same central
stars, equilibrium grid, measurement model and mass range as the earlier scan.
The selection acts on a noisy measurement. It follows the error convolution.
"""

import json
import numpy as np
from scipy.special import expit, roots_legendre
from scipy.optimize import minimize_scalar
from dynamics import HERE, load_models
from catalogue import write_rows
from joint_cluster import read_table
from mock_survey import Survey, speed_measure, STELLAR_MASS
from recovery import projected_variances, velocity_log, ERROR_SHARES


def coefficients(survey):
    # Observed catalogue order is the sorted union of the twelve pools.
    take = np.sort(np.concatenate(list(survey.pools.values())))
    stars = survey.stars[take]
    radius = stars["radius_arcmin"]
    g = stars["phot_g_mean_mag"]
    intercept = np.full(len(g), np.nan)
    slope = np.full(len(g), np.nan)
    for row in read_table("membership_selection.csv"):
        low = float(row["inner"])
        hi = {0.0: 0.4, 0.4: 0.8, 0.8: 1.5}[low]
        idx = (
            (radius >= low)
            & (radius < hi)
            & (g > float(row["g0"]))
            & (g <= float(row["g1"]))
        )
        intercept[idx] = float(row["intercept"])
        slope[idx] = float(row["speed_slope"])
    if not np.isfinite(intercept + slope).all():
        raise ValueError("Missing selection cell")
    return intercept, slope


def acceptance(formal, measured, intercept, slope, order=24):
    """E[S(Y)] for correlated Gaussian Y with measured (intrinsic + error) covariance.

    The speed used by the catalogue regression is log(1 + Y' B^-1 Y), with
    B = 25 I + formal covariance. Diagonalise in that metric. In the standard
    normal plane direction is uniform and half the squared length is exponential.
    Integrate in polar coordinates with all four quadrants contributing equally.
    """
    b, d, f = formal
    b = b + 25.0
    d = d + 25.0
    a, c, e = measured
    det = b * d - f * f
    mean = 0.5 * (a * d + c * b - 2 * e * f) / det
    span = np.sqrt(np.maximum(0.0, mean**2 - (a * c - e * e) / det))
    # The exponential weight is negligible beyond 36. Integrate with t=u² to
    # resolve the stronger curvature near zero in the fastest candidate models.
    x, w = roots_legendre(order)
    u = (x + 1) * 3
    t = u**2
    weights = 6 * u * w * np.exp(-t)
    angles = max(6, order // 4)
    result = np.zeros_like(mean)
    for phi in (np.arange(angles) + 0.5) * np.pi / angles:
        speed = np.log1p(2 * t[:, None] * (mean + span * np.cos(phi)))
        result += weights @ expit(intercept + slope * speed)
    return result / angles


def scan(cat, models, intercept, slope, order=24):
    rv = np.isfinite(cat.motion[2])
    formal = cat.covariance[:3]
    log_keep = -np.logaddexp(
        0.0, -intercept - slope * speed_measure(*cat.motion[:2], *formal)
    )
    rows = []
    for model in models:
        v = projected_variances(model, cat)
        fits = []
        for eta in ERROR_SHARES:
            rr, tt, cross = formal + eta * cat.extra
            err = rr, tt, cat.covariance[3]
            # This broad fraction is specified among selected measurements.
            tail = np.log(0.02) + velocity_log(
                cat.motion, err, cross, rv, [80.0**2] * 3
            )

            def score(factor):
                intrinsic = factor * v
                member = velocity_log(cat.motion, err, cross, rv, intrinsic)
                if np.any(slope):
                    mean_keep = acceptance(
                        formal,
                        (rr + intrinsic[0], tt + intrinsic[1], cross),
                        intercept,
                        slope,
                        order,
                    )
                    member += log_keep - np.log(mean_keep)
                return np.logaddexp(np.log(0.98) + member, tail).sum()

            opt = minimize_scalar(
                lambda m: -score(m),
                bounds=(0.3, 3.0),
                method="bounded",
                options={"xatol": 2.0e-6},
            )
            if not opt.success or not 0.301 < opt.x < 2.999:
                raise RuntimeError("Check the stellar mass search interval")
            fits.append((-opt.fun, opt.x, eta))
        ll, factor, eta = max(fits)
        rows.append(
            dict(
                q=round(float(model.q), 6),
                stellar_msun=factor * STELLAR_MASS,
                central_msun=model.q * factor * STELLAR_MASS,
                extra_share=eta,
                loglike=ll,
            )
        )
    best = max(r["loglike"] for r in rows)
    for row in rows:
        row["loss"] = 2 * (best - row["loglike"])
    return rows


def main():
    survey = Survey()
    cat = survey.observed()
    intercept, slope = coefficients(survey)
    models = load_models()
    rows = []
    for factor in (0.0, 0.5, 1.0, 1.5):
        fit = scan(cat, models, intercept, slope * factor)
        rows.extend(dict(slope_factor=factor, **r) for r in fit)
        print(factor, min(fit, key=lambda r: r["loss"]), flush=True)
    refined = scan(cat, models, intercept, slope, order=48)
    original = [
        r
        for r in read_table("central_profiles.csv")
        if r["sample"] == "Gaia"
        and r["statistic"] == "moments"
        and r["noise_fit"] == "profiled"
        and r["family"] == "baseline"
    ]

    def difference(base, factor):
        comparison = [r for r in rows if r["slope_factor"] == factor]
        return max(
            abs(float(a["loss"]) - b["loss"])
            for a, b in zip(base, comparison, strict=True)
        )

    # Simulate the noisy measurements before the selection for a direct check.
    rng = np.random.default_rng(16793)
    var = projected_variances(models[3], cat)
    formal = cat.covariance[:3]
    rr, tt, rt = formal + cat.extra
    a, c = rr + var[0], tt + var[1]
    target = acceptance(formal, (a, c, rt), intercept, slope)
    ix = np.linspace(0, len(a) - 1, 50, dtype=int)
    u, w = rng.normal(size=(2, 50000, len(ix)))
    x = np.sqrt(a[ix]) * u
    y = rt[ix] * x / a[ix] + np.sqrt(c[ix] - rt[ix] ** 2 / a[ix]) * w
    keep = expit(intercept[ix] + slope[ix] * speed_measure(x, y, *formal[:, ix]))
    z = (keep.mean(axis=0) - target[ix]) / (
        keep.std(axis=0) / np.sqrt(len(keep)) + 1e-12
    )
    checks = dict(
        stars=len(cat.R),
        quoted_slope=float(slope[0]),
        null_slope_loss_change=difference(original, 0.0),
        double_order_loss_change=difference(refined, 1.0),
        max_abs_mc_z=float(np.max(abs(z))),
        mc_draws_per_star=len(keep),
        mc_stars=len(ix),
    )
    print(checks)
    assert (
        checks["null_slope_loss_change"] < 0.001
        and checks["double_order_loss_change"] < 0.003
    )
    assert checks["max_abs_mc_z"] < 5
    write_rows(HERE / "gaia_selection.csv", rows)
    (HERE / "selection_check.json").write_text(json.dumps(checks, indent=2) + "\n")


if __name__ == "__main__":
    main()
