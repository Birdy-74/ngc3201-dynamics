"""Blind recovery of injected black holes. The fitter receives only Catalogue.

Each fit uses projected velocity variances from an equilibrium, each star's
error ellipse, and a broad outlier component. Simulations calibrate the resulting
working likelihood, including the boundary at zero black-hole mass.
"""

import argparse
import csv
import gzip
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.stats import binomtest
from equilibrium import HERE, Q_GRID, load_models
from catalogue import write_rows
from mock_survey import SCENARIOS, SPEED, STELLAR_MASS, Survey

MASS_FACTORS = np.array(
    [
        0.30,
        0.45,
        0.55,
        0.60,
        0.65,
        0.70,
        0.75,
        0.80,
        0.90,
        1.0,
        1.10,
        1.25,
        1.50,
        1.80,
        2.20,
        3.0,
    ]
)
BRACKETS = np.array([0.30, 0.50, 0.70, 0.90, 1.10, 1.40, 1.80, 2.30, 3.0])
ERROR_SHARES = np.array([0.0, 0.5, 1.0])


def projected_variances(model, cat):
    variance = np.empty((3, len(cat.R)))
    for j in np.unique(cat.group):
        use = cat.group == j
        for axis in range(3):
            variance[axis, use] = SPEED**2 * np.interp(
                cat.R[use], model.r, model.variance[j, axis]
            )
    return variance


def velocity_log(motion, error, cross, rv, intrinsic):
    """Log density of both PMs, multiplied by the LOS density when observed."""
    x, y, z = motion
    rr = intrinsic[0] + error[0]
    tt = intrinsic[1] + error[1]
    det = rr * tt - cross**2
    ll = -np.log(2 * np.pi) - 0.5 * (
        np.log(det) + (tt * x * x + rr * y * y - 2 * cross * x * y) / det
    )
    los = (intrinsic[2] + error[2])[..., rv]
    ll[..., rv] -= 0.5 * (np.log(2 * np.pi * los) + z[rv] ** 2 / los)
    return ll


def peak(mass, score):
    """Locate a smooth maximum in log mass; every suggested mass is scored again."""
    best = score.argmax()
    if best == 0 or best == len(score) - 1:
        return mass[best]
    a, b, c = np.log(mass[best - 1 : best + 2])
    fa, fb, fc = score[best - 1 : best + 2]
    left, right = (fb - fa) / (b - a), (fc - fb) / (c - b)
    curvature = (right - left) / (c - a)
    if curvature >= 0:
        return mass[best]
    vertex = (b + c) / 2 - right / (2 * curvature)
    return np.exp(np.clip(vertex, a, c))


def fit(cat, models, masses=BRACKETS, refine=True):
    """Return log likelihood by (BH fraction, Gaia excess variance share, stellar mass)."""
    rv = np.isfinite(cat.motion[2])
    variances = np.array([projected_variances(m, cat) for m in models])
    scores = np.empty(
        (len(models), len(ERROR_SHARES), len(masses) + (4 if refine else 0))
    )
    locations = np.empty_like(scores)
    for i, eta in enumerate(ERROR_SHARES):
        rr, tt, cross = cat.covariance[:3] + eta * cat.extra
        err = (rr, tt, cat.covariance[3])
        tail = np.log(0.02) + velocity_log(cat.motion, err, cross, rv, [80.0**2] * 3)
        for k, v in enumerate(variances):
            # The squared stellar velocity scale is proportional to stellar mass.
            def at(trials):
                member = velocity_log(
                    cat.motion, err, cross, rv, v[:, None, :] * trials[None, :, None]
                )
                return np.logaddexp(np.log(0.98) + member, tail).sum(axis=-1)

            coarse = at(masses)
            if not refine:
                scores[k, i], locations[k, i] = coarse, masses
                continue
            first = peak(masses, coarse)
            fine = np.clip(first * np.exp([-0.05, 0.0, 0.05]), masses[0], masses[-1])
            local = at(fine)
            optimum = peak(fine, local) if len(set(fine)) == 3 else first
            locations[k, i] = np.r_[masses, fine, optimum]
            scores[k, i] = np.r_[coarse, local, at(np.array([optimum]))]
    return scores, locations


def profiles(result):
    scores, _ = result
    return {"quoted": scores[:, 0, :].max(axis=1), "profiled": scores.max(axis=(1, 2))}


def recover_injection(job):
    k, calibration, tests, seed, fixed, narrow = job
    q = Q_GRID[k]
    models = load_models()
    survey = Survey()
    records = []
    for condition, scenario in enumerate(SCENARIOS):
        for split, repeats in enumerate((calibration, tests)):
            for i in range(repeats):
                rng = np.random.default_rng([seed + int(fixed), k, condition, split, i])
                cat = survey.draw(models[k], scenario, rng, fixed=fixed)
                if narrow:
                    scores = fit(
                        cat,
                        models,
                        np.array([0.70, 0.80, 0.90, 0.95, 1.0, 1.05, 1.10, 1.20, 1.30]),
                        refine=False,
                    )
                else:
                    scores = fit(cat, models)
                for method, profile in profiles(scores).items():
                    best = int(np.argmax(profile))
                    cell = (
                        scores[0][best, :1] if method == "quoted" else scores[0][best]
                    )
                    axis, mi = np.unravel_index(cell.argmax(), cell.shape)
                    losses = 2 * (profile[best] - profile)
                    records.append(
                        dict(
                            injected_q=q,
                            scenario=scenario,
                            split=["calibrate", "test"][split],
                            repeat=i,
                            method=method,
                            n_pm=len(cat.R),
                            n_rv=np.isfinite(cat.motion[2]).sum(),
                            best_q=Q_GRID[best],
                            best_mass_factor=scores[1][best, axis, mi],
                            **{f"loss_{j}": l for j, l in enumerate(losses)},
                        )
                    )
        print(f"Recovered q={q:g}, errors={scenario}", flush=True)
    return records


def simulate(calibration, tests, seed, fixed=False, workers=1):
    output = HERE / ("fixed_sky" if fixed else "generated_sky")
    output.mkdir(exist_ok=True)
    jobs = [(k, calibration, tests, seed, fixed, False) for k in range(len(Q_GRID))]
    if workers == 1:
        records = [r for job in jobs for r in recover_injection(job)]
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            records = [r for group in pool.map(recover_injection, jobs) for r in group]
    with gzip.open(
        output / "recovery_trials.csv.gz", "wt", newline="", encoding="utf-8"
    ) as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)
    summarize(records, output)


def summarize(records, output=HERE):
    rows = []
    thresholds = []
    for method in ("quoted", "profiled"):
        tests = {}
        crit = []
        for j, q in enumerate(Q_GRID):
            calibrations = []
            for scenario in SCENARIOS:
                group = [
                    r
                    for r in records
                    if float(r["injected_q"]) == q
                    and r["scenario"] == scenario
                    and r["method"] == method
                ]
                cal = [
                    float(r[f"loss_{j}"]) for r in group if r["split"] == "calibrate"
                ]
                tests[j, scenario] = [r for r in group if r["split"] == "test"]
                if method == "profiled" or scenario == "quoted":
                    # Finite-simulation upper rank. A tie stays in the confidence set.
                    rank = int(np.ceil(0.95 * (len(cal) + 1)))
                    calibrations.append(np.sort(cal)[min(rank, len(cal)) - 1])
            cutoff = max(calibrations)
            crit.append(cutoff)
            thresholds.append(dict(method=method, injected_q=q, cutoff=cutoff))
        for (j, scenario), group in tests.items():
            loss = np.array(
                [[float(r[f"loss_{k}"]) for k in range(len(Q_GRID))] for r in group]
            )
            n = len(group)
            detected = int((loss[:, 0] > crit[0]).sum())
            interval = binomtest(detected, n).proportion_ci(method="wilson")
            allowed = loss <= crit
            assigned = np.array([float(r["best_q"]) for r in group])
            rows.append(
                dict(
                    method=method,
                    scenario=scenario,
                    injected_q=Q_GRID[j],
                    injected_msun=Q_GRID[j] * STELLAR_MASS,
                    trials=n,
                    detections=detected,
                    detected_fraction=detected / n,
                    low95=interval.low,
                    high95=interval.high,
                    contains_truth=int(allowed[:, j].sum()),
                    median_best_q=np.median(assigned),
                    positive_best=int((assigned > 0).sum()),
                    median_pm=np.median([int(r["n_pm"]) for r in group]),
                    median_rv=np.median([int(r["n_rv"]) for r in group]),
                )
            )
    write_rows(output / "critical_values.csv", thresholds)
    write_rows(output / "recovery_summary.csv", rows)


def narrow_check(cal, tests, seed):
    """Reproduce the initial restricted-mass calibration on the same null catalogues."""
    rows = []
    for fixed in (True, False):
        records = recover_injection((0, cal, tests, seed, fixed, True))
        for method in ("quoted", "profiled"):
            scores = {
                (scenario, split): np.array(
                    [
                        r["loss_0"]
                        for r in records
                        if r["method"] == method
                        and r["scenario"] == scenario
                        and r["split"] == split
                    ]
                )
                for scenario in SCENARIOS
                for split in ("calibrate", "test")
            }
            rank = int(np.ceil(0.95 * (cal + 1)))
            thresholds = [
                np.sort(scores[s, "calibrate"])[rank - 1]
                for s in SCENARIOS
                if method == "profiled" or s == "quoted"
            ]
            for scenario in SCENARIOS:
                rows.append(
                    dict(
                        design="fixed_sky" if fixed else "generated_sky",
                        min_mass_factor=0.7,
                        max_mass_factor=1.3,
                        scenario=scenario,
                        method=method,
                        trials=tests,
                        detections=(scores[scenario, "test"] > max(thresholds)).sum(),
                    )
                )
    write_rows(HERE / "narrow_mass_check.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--calibration", type=int, default=200)
    parser.add_argument("--tests", type=int, default=300)
    parser.add_argument(
        "--fixed-sky",
        action="store_true",
        help="Condition on the exact observed sky positions and error ellipses",
    )
    parser.add_argument("--seed", type=int, default=320102)
    parser.add_argument(
        "--initial-mass-check",
        action="store_true",
        help="Reproduce the earlier restricted stellar-mass comparison",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=1,
        help="Independent injection masses to simulate in parallel",
    )
    args = parser.parse_args()
    if min(args.calibration, args.tests) < 20:
        parser.error("At least 20 realizations are needed per split for a 95% cutoff")
    if args.initial_mass_check:
        narrow_check(args.calibration, args.tests, args.seed)
    else:
        simulate(args.calibration, args.tests, args.seed, args.fixed_sky, args.workers)
