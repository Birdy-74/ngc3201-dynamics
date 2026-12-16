"""Score complete DFs at the refitted parameters, using the published project integrator."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np

from build import OUT, Combined, grid, params, refined_profile, INJECT
from fit_joint import set_measurements
from draw import TEST, CALIBRATION


def setup(cache):
    global data, measured, models, mocks
    data = Combined("floor")
    measured = data.gaia.y, data.hst.y
    models = {
        mode: [refined_profile(m) for m in grid(cache, mode)]
        for mode in ("original", "primary", "system")
    }
    mocks = {
        k: tuple(
            np.load(cache / f"{name}_{k}.npy", mmap_mode="r")
            for name in ("gaia", "hst")
        )
        for k in INJECT
    }


def score(job):
    row, power, seed = job
    k = int(row.get("injection", -1))
    rep = int(row.get("rep", -1))
    if k < 0:
        set_measurements(data, *measured)
    else:
        set_measurements(data, *(obs[rep] for obs in mocks[k]))
    j = int(row.get("model", row.get("k")))
    mode = row.get("masses", "primary")
    m = models[mode][j]
    x = params(row)
    ll = data.scores(m, x, data.integrators(power, seed))
    assert np.isfinite(ll).all()
    return dict(
        injection=k,
        rep=rep,
        split=row.get("split", "observed"),
        masses=mode,
        model=j,
        draws=2**power,
        seed=seed,
        moment=float(row["loglike"]),
        full=ll.sum(),
        gaia=ll[: len(data.gaia.s)].sum(),
        hubble=ll[len(data.gaia.s) :].sum(),
    )


def tasks(mock):
    if not mock:
        with (OUT / "observed.csv").open() as f:
            for row in csv.DictReader(f):
                if row["masses"] == "primary" and int(row["k"]) in INJECT:
                    yield row, 7, 21177
                for power, seed in [(8, 14011), (9, 8711)]:
                    yield row, power, seed
    else:
        with (OUT / "fits.csv").open() as f:
            for row in csv.DictReader(f):
                # A prespecified comparison at the injection fraction. Never
                # choose which mocks to integrate from their fitted scores.
                i = int(row["rep"])
                if int(row["model"]) in INJECT:
                    yield row, 7, 21177
                    if i < 3 or TEST <= i < TEST + 3:
                        yield row, 9, 8711


def main(cache, workers, mock):
    jobs = list(tasks(mock))
    if mock:
        assert len(jobs) == 3 * (3 * TEST + CALIBRATION + 12)
    else:
        assert len(jobs) == 69
    with ProcessPoolExecutor(
        max_workers=workers, initializer=setup, initargs=(cache,)
    ) as pool:
        with (OUT / ("full_trials.csv" if mock else "full_observed.csv")).open(
            "w", newline=""
        ) as f:
            for i, row in enumerate(pool.map(score, jobs)):
                if not i:
                    writer = csv.DictWriter(f, fieldnames=list(row))
                    writer.writeheader()
                writer.writerow(row)
                f.flush()
                if i % 15 == 0:
                    print(i + 1, len(jobs), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("--workers", type=int, default=3)
    p.add_argument("--mock", action="store_true")
    opts = p.parse_args()
    main(opts.cache, opts.workers, opts.mock)
