"""Earlier Gaia-only scene, updated gravity and a calibrated speed-corrected fit.

Keep the modelling choices of selection/refit.py here so the effect of changing
the velocity model can be distinguished from switching to the joint footprint.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
import numpy as np
from scipy.special import roots_legendre, expit
from build import OUT, grid, INJECT
from draw import velocities, TEST, CALIBRATION
from catalogue import write_rows
from mock_survey import SPEED, Catalogue, speed_measure

sys.path.insert(0, str(OUT.parents[1] / "selection"))
from refit import Scene, measure, scan


def simulate(cache, hugs):
    s = Scene(measure(hugs))
    models = grid(cache)
    # This experiment keeps the earlier central distance, size and velocity scale.
    nodes = roots_legendre(96), roots_legendre(52)
    for k in INJECT:
        rng = np.random.default_rng([774411, k])
        count = TEST + (CALIBRATION if k == 0 else 0)
        y = np.empty((count, 3, len(s.R)))
        for i, (j, r) in enumerate(zip(s.group, s.R)):
            draws, err = velocities(models[k], j, r, count, rng, nodes)
            assert err < 0.001
            y[:, :, i] = np.array(draws).T * SPEED
        np.save(cache / f"central_{k}.npy", y)


def setup(cache, hugs):
    global scene, models, truth
    scene = Scene(measure(hugs))
    ms = grid(cache)
    models = [ms[k] for k in INJECT]
    truth = {k: np.load(cache / f"central_{k}.npy", mmap_mode="r") for k in INJECT}


def observe(k, rep):
    if k < 0:
        return scene.observed(), scene.d.stages[-1]
    # Use the same empirical probabilities and donor pools as selection/simulate.py.
    rng = np.random.default_rng([22195, k, rep])
    u = rng.random(scene.base.shape)
    quality = np.all(u[:3] < expit(scene.base[:3]), axis=0)
    donor = np.empty(len(scene.R), int)
    for parents, pool in scene.pools:
        donor[parents] = rng.choice(pool, len(parents))
    cov = scene.cov[:, donor]
    rr, tt, rt = cov[:3] + scene.extra
    y = truth[k][rep].copy()
    a, b, c = rng.normal(size=y.shape)
    y[0] += np.sqrt(rr) * a
    y[1] += rt / np.sqrt(rr) * a + np.sqrt(tt - rt**2 / rr) * b
    y[2] += np.sqrt(cov[3]) * c
    speed = speed_measure(*y[:2], *cov[:3])
    link, member = u[3:] < expit(scene.base[3:] + scene.slope[3:, None] * speed)
    keep = quality & link & member
    return Catalogue(
        scene.R[keep], scene.group[keep], y[:, keep], cov[:, keep], scene.extra[:, keep]
    ), keep


def evaluate(job):
    k, rep = job
    cat, keep = observe(k, rep)
    base, slope = scene.base[3:, keep], scene.slope[3:]
    rows = []
    for factor in [0, 1]:
        fit = scan(cat, models, base, factor * slope, order=12)
        if factor and rep in (-1, 0, TEST):
            fine = scan(cat, models, base, slope, order=24)
            error = max(abs(a["loss"] - b["loss"]) for a, b in zip(fit, fine))
            assert error < 0.005
        else:
            error = ""
        for i, row in zip(INJECT, fit):
            rows.append(
                dict(
                    injection=k,
                    rep=rep,
                    split="observed" if k < 0 else ("test" if rep < TEST else "cal"),
                    model=i,
                    count=int(keep.sum()),
                    correction=factor,
                    order_change=error,
                    **row,
                )
            )
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("hugs", type=Path)
    p.add_argument("--workers", type=int, default=3)
    args = p.parse_args()
    simulate(args.cache, args.hugs)
    jobs = [(-1, -1)] + [
        (k, i) for k in INJECT for i in range(TEST + (CALIBRATION if k == 0 else 0))
    ]
    with ProcessPoolExecutor(
        max_workers=args.workers, initializer=setup, initargs=(args.cache, args.hugs)
    ) as pool:
        rows = []
        for i, batch in enumerate(pool.map(evaluate, jobs, chunksize=4)):
            rows.extend(batch)
            if i % 50 == 0:
                print(i, flush=True)
    write_rows(OUT / "central.csv", rows)
