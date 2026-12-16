"""Independent physics, gradient, replay, and catalogue checks."""

import argparse
import json
from pathlib import Path
import numpy as np

from build import grid, starts, INJECT, OUT
from fit_joint import Combined, FastFit, FREE, STEP, set_measurements
from draw import velocities
from summary import read
from scipy.special import roots_legendre


def main(cache):
    models = grid(cache)
    initial = starts()
    data = Combined("floor")
    fast = FastFit(data)
    x = initial[0].copy()
    x[13] = 0.25  # stay inside the HST bad-measurement probability bounds
    grad_error = 0.0
    for k in INJECT:
        m = models[k]
        value, grad = fast.objective(m, x)
        assert abs(value + data.scores(m, x).sum()) < 1e-6
        for index, scale in zip(FREE, STEP):
            dx = np.eye(14)[index] * scale * 1e-5
            numeric = (data.scores(m, x - dx) - data.scores(m, x + dx)).sum() / 2e-5
            grad_error = max(grad_error, abs(grad[index] * scale - numeric))
    print("Scaled gradient check", grad_error, flush=True)
    assert grad_error < 0.005

    nodes = roots_legendre(96), roots_legendre(52)
    rng = np.random.default_rng(39016)
    worst = 0.0
    for k in INJECT:
        for j in (1, 2):
            m = models[k]
            for r in [0.002, 0.12, 1.6]:
                v, err = velocities(m, j, r, 60000, rng, nodes)
                assert err < 0.001
                # Compare directly with the independent projection in dynamics.py.
                for axis, y in enumerate(v):
                    target = np.interp(r, m.r, m.variance[j, axis])
                    dev = (np.mean(y**2) - target) * np.sqrt(len(y)) / np.std(y**2)
                    worst = max(worst, abs(dev))
    print("Largest second-moment deviation in standard errors", worst, flush=True)
    assert worst < 5

    results = read("fits.csv")
    replay = 0.0
    for k, rep in [(0, 0), (0, 298), (5, 99), (6, 0)]:
        stored = [
            r for r in results if int(r["injection"]) == k and int(r["rep"]) == rep
        ]
        y = [
            np.load(cache / f"{name}_{k}.npy", mmap_mode="r")[rep]
            for name in ("gaia", "hst")
        ]
        set_measurements(data, *y)
        assert len(stored) == 11
        for index in INJECT:
            _, score = fast.fit(models[index], initial[index])
            replay = max(replay, abs(score - float(stored[index]["loglike"])))
    print("Largest replay error", replay, flush=True)
    assert replay < 1e-5
    trials = read("full_trials.csv")
    assert len(trials) == 1533
    for row in trials:
        assert (
            abs(float(row["gaia"]) + float(row["hubble"]) - float(row["full"])) < 1e-6
        )
    for label in ["joint", "hubble"]:
        changes = [
            abs(float(r["change"]))
            for r in read("resolution.csv")
            if r["experiment"] == label
        ]
        print(
            label,
            "median and maximum absolute score shifts",
            np.median(changes),
            max(changes),
        )
    diagnostics = dict(
        max_scaled_gradient_error=grad_error,
        draws_per_location=60000,
        max_abs_second_moment_z=worst,
        max_replay_error=replay,
        replays=12,
    )
    (OUT / "checks.json").write_text(json.dumps(diagnostics, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    main(parser.parse_args().cache)
