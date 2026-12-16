"""Repeat the 24 arcsec prediction test, refitting the annulus in EVERY mock."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

from build import OUT, INJECT, grid, refined_profile
from compare import Hubble, core, gaussian, KM_PER_PM
from draw import one_survey, TEST, CALIBRATION
from predict_core import train, INNER
from catalogue import write_rows
from global_df import Integrator
from joint_cluster import ClusterData

SIZE = 6.0  # arcmin, as in the original predict_core primary experiment
POWER = 9
SEED = 39321
SUBSET = [0, 10, 11, 12, 13]
SCALE = np.array([0.015, 0.45, 0.45, 0.25, 0.16])


def with_motion(observations, y):
    """Recompute both nuisance densities for the new relative motions."""
    h = observations.copy()
    h["pm_e"], h["pm_n"] = y[:2] / KM_PER_PM
    return Hubble(h)


def annulus_fit(data, m, x0):
    """At fixed angular size only a common multiplier changes the intrinsic variance."""
    initial = np.zeros(14)
    initial[1] = np.log(SIZE / 6)
    p = ClusterData.prediction(data, m, initial)
    a, d, f = p.rr - data.evar, p.nn - data.nvar, p.en - data.en
    unit = 0.01 * KM_PER_PM

    def objective(t):
        l, e, n, fp, bp = t * SCALE
        scale = np.exp(2 * l)
        x, y = data.y[:2] - unit * np.array([e, n])[:, None]
        r, s, c = data.evar + scale * a, data.nvar + scale * d, data.en + scale * f
        ll = gaussian(x, y, r, s, c)
        field, bad = fp / 100, bp / 100
        total = np.logaddexp(
            np.log1p(-field - bad) + ll,
            np.logaddexp(np.log(field) + data.field, np.log(bad) + data.bad),
        )
        det = r * s - c**2
        u = (s * x - c * y) / det
        v = (r * y - c * x) / det
        w = np.exp(ll - total)
        member = (1 - field - bad) * w
        g = [
            scale
            * (
                member
                @ (
                    a * (u * u - s / det)
                    + d * (v * v - r / det)
                    + 2 * f * (u * v + c / det)
                )
            ),
            unit * (member @ u),
            unit * (member @ v),
            np.sum(np.exp(data.field - total) - w) / 100,
            np.sum(np.exp(data.bad - total) - w) / 100,
        ]
        return -total.sum(), -SCALE * g

    bounds = np.array([[-1.0, 0.7], [-10, 10], [-10, 10], [0.001, 15.0], [0.001, 10.0]])
    opt = minimize(
        objective,
        x0[SUBSET] / SCALE,
        jac=True,
        method="L-BFGS-B",
        bounds=bounds / SCALE[:, None],
        options=dict(ftol=1.0e-13, maxls=50),
    )
    if not opt.success:
        raise RuntimeError(opt.message)
    initial[SUBSET] = opt.x * SCALE
    assert abs(data.score(m, initial).sum() + opt.fun) < 1.0e-6
    return initial


def split():
    h = core()
    inside = h["radius_arcsec"] < INNER
    assert inside.sum() == 372 and (~inside).sum() == 2860
    return h, inside


def generate(cache):
    h, inside = split()
    annulus = Hubble(h[~inside])
    models = grid(cache)
    # Only training data sets the simulation scale. No central motion enters it.
    x = train(annulus, models[0], SIZE)
    for k in INJECT:
        quick = annulus_fit(annulus, models[k], x)
        slow = train(annulus, models[k], SIZE)
        assert (
            abs(
                (annulus.score(models[k], quick) - annulus.score(models[k], slow)).sum()
            )
            < 0.001
        )
        count = TEST + (CALIBRATION if k == 0 else 0)
        # Distinct streams from the simultaneous two-survey fit.
        y, error = one_survey(Hubble(h), models[k], x, count, k + 100, True)
        np.save(cache / f"aperture_{k}.npy", y)
        print(k, count, error, flush=True)


def setup(cache):
    global models, refined, h, inside, mocks, start
    h, inside = split()
    models = grid(cache)
    refined = {k: refined_profile(models[k]) for k in INJECT}
    mocks = {k: np.load(cache / f"aperture_{k}.npy", mmap_mode="r") for k in INJECT}
    start = np.zeros(14)
    start[SUBSET] = [-0.12, 0, 0, 1, 0.1]


def evaluate(job):
    k, rep = job
    if k < 0:
        annulus, test = Hubble(h[~inside]), Hubble(h[inside])
    else:
        y = mocks[k][rep]
        annulus = with_motion(h[~inside], y[:, ~inside])
        test = with_motion(h[inside], y[:, inside])
    integrator = Integrator(test, POWER, SEED)
    rows = []
    for index in INJECT:
        x = annulus_fit(annulus, models[index], start)
        full = test.score(refined[index], x, integrator).sum()
        check = ""
        if rep < 2 or TEST <= rep < TEST + 2:
            check = test.score(refined[index], x, Integrator(test, 11, 73111)).sum()
        rows.append(
            dict(
                injection=k,
                rep=rep,
                split="observed" if k < 0 else ("test" if rep < TEST else "cal"),
                model=index,
                speed_masyr=10 * np.exp(x[0]) / KM_PER_PM,
                mean_e=0.01 * x[10],
                mean_n=0.01 * x[11],
                field_pct=x[12],
                bad_pct=x[13],
                moment=test.score(models[index], x).sum(),
                full=full,
                refined=check,
            )
        )
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("--workers", type=int, default=3)
    args = p.parse_args()
    generate(args.cache)
    jobs = [(-1, -1)] + [
        (k, i) for k in INJECT for i in range(TEST + (CALIBRATION if k == 0 else 0))
    ]
    with ProcessPoolExecutor(
        max_workers=args.workers, initializer=setup, initargs=(args.cache,)
    ) as pool:
        rows = []
        for i, batch in enumerate(pool.map(evaluate, jobs, chunksize=4)):
            rows.extend(batch)
            if i % 50 == 0:
                print(i, flush=True)
    write_rows(OUT / "aperture.csv", rows)
