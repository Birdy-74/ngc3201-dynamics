"""Blind refits. Flush each batch of refitted parameters to the trial table."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np

from build import OUT, GRID, INJECT, starts, grid, Combined, physical_row, survey
from fit_joint import FastFit, set_measurements, VARIABLES
from draw import TEST, CALIBRATION


def setup(cache):
    global data, models, initial, mocks
    data = Combined("floor")
    models = grid(cache)
    initial = starts()
    mocks = {
        k: tuple(
            np.load(cache / f"{name}_{k}.npy", mmap_mode="r")
            for name in ("gaia", "hst")
        )
        for k in INJECT
    }


def catalogue(k, rep):
    set_measurements(data, *(obs[rep] for obs in mocks[k]))


def batch(job):
    k, first, last = job
    rows = []
    fitter = FastFit(data)
    for rep in range(first, last):
        catalogue(k, rep)
        for index, m in enumerate(models):
            x, ll = fitter.fit(m, initial[index])
            # A second implementation guards against stale cached data or unit errors.
            if abs(data.scores(m, x).sum() - ll) > 1.0e-6:
                raise ValueError("Fast and reference scores differ")
            params = physical_row(survey(), m, x)
            rows.append(
                dict(
                    injection=k,
                    rep=rep,
                    split="cal" if rep >= TEST else "test",
                    model=index,
                    kind=GRID[index][0],
                    q=m.q,
                    loglike=ll,
                    stellar=params["stellar_msun"],
                    central=params["bh_msun"],
                    distance=params["distance_kpc"],
                    floor=0.2 * np.sqrt(x[8]),
                    **dict(zip(VARIABLES, x)),
                )
            )
    return rows


def run(cache, workers):
    jobs = []
    for k in INJECT:
        n = TEST + (CALIBRATION if k == 0 else 0)
        jobs.extend((k, i, min(i + 5, n)) for i in range(0, n, 5))
    with ProcessPoolExecutor(
        max_workers=workers, initializer=setup, initargs=(cache,)
    ) as pool:
        with (OUT / "fits.csv").open("w", newline="") as f:
            for i, rows in enumerate(pool.map(batch, jobs)):
                if not i:
                    writer = csv.DictWriter(f, fieldnames=list(rows[0]))
                    writer.writeheader()
                writer.writerows(rows)
                f.flush()
                if i % 5 == 0:
                    print(i + 1, len(jobs), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("--workers", type=int, default=4)
    opts = p.parse_args()
    run(opts.cache, opts.workers)
