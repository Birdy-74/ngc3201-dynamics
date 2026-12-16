"""Compare paired trials, verify the saved results, and score the observed stars blindly."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from measure import HERE, STAGES, measure, pair_probability, write_rows, load_models
from simulate import Scene
from recovery import fit, profiles
from refit import normalizer, survival


def read(name):
    with (HERE / name).open() as f:
        return list(csv.DictReader(f))


def check_trials(scene):
    table = np.genfromtxt(
        HERE / "trials.csv", delimiter=",", names=True, dtype=None, encoding="utf8"
    )
    reference = read("detection.csv")
    n = int(reference[0]["trials"])
    ncal = int(reference[0]["calibration"])
    assert len(table) == 2 * (ncal + 3 * n)
    assert np.all(np.diff(np.stack([table[k] for k in STAGES]), axis=0) <= 0)
    for prefix, count in [("cell", 12), ("sep", 4)]:
        assert np.array_equal(
            sum(table[f"{prefix}{i}"] for i in range(count)), table["final"]
        )
    # Use the speed-dependent survey's null cutoff for BOTH members of each pair.
    # A bootstrap samples paired catalogues together and leaves this cutoff fixed.
    cutoff = float(next(r["cutoff"] for r in reference if r["mode"] == "speed"))
    rng = np.random.default_rng(15111)
    pairs = []
    for q in (0.0, 0.005, 0.01):
        a = table[(table["q"] == q) & (table["rep"] < n)]
        left, right = a[a["mode"] == "no_speed"], a[a["mode"] == "speed"]
        assert np.array_equal(left["rep"], np.arange(n))
        assert np.array_equal(right["rep"], left["rep"])
        for name in STAGES[:3]:
            assert np.array_equal(left[name], right[name])
        x, y = left["statistic"] > cutoff, right["statistic"] > cutoff
        diff = y.astype(int) - x.astype(int)
        low, high = np.quantile(
            rng.choice(diff, (5000, n)).mean(axis=1), [0.025, 0.975]
        )
        pairs.append(
            dict(
                q=q,
                n=n,
                common_threshold=cutoff,
                no_speed=x.sum(),
                speed=y.sum(),
                lost=(x & ~y).sum(),
                gained=(y & ~x).sum(),
                change=diff.mean(),
                low=low,
                high=high,
            )
        )
    write_rows(HERE / "paired.csv", pairs)

    null = table[(table["q"] == 0) & (table["mode"] == "speed")]
    calibration = null[null["rep"] >= n]["statistic"]
    tests = null[null["rep"] < n]
    assert len(calibration) == ncal
    assert np.quantile(calibration, 0.95, method="higher") == cutoff
    bins = np.searchsorted([0.5, 1.0, 2.001], scene.d.rho, side="right")
    rows = []
    for i, label in enumerate(["0-.5", ".5-1", "1-2", "none within 2"]):
        values = tests[f"sep{i}"]
        a = bins == i
        rows.append(
            dict(
                brighter_arcsec=label,
                parents=a.sum(),
                observed=scene.d.stages[-1, a].sum(),
                mean=values.mean(),
                low=np.quantile(values, 0.025),
                high=np.quantile(values, 0.975),
            )
        )
    write_rows(HERE / "neighbour_counts.csv", rows)
    # Calibrate only the original working statistic. The analytic correction
    # in real_profile.csv uses a different likelihood and has no such cutoff.
    ll = profiles(fit(scene.observed(), load_models()))["profiled"]
    statistic = 2 * (ll.max() - ll[0])
    exceed = int((calibration >= statistic).sum())
    return dict(
        working_statistic=statistic,
        calibration=ncal,
        exceed=exceed,
        simulated_tail=(1 + exceed) / (1 + ncal),
        cutoff=cutoff,
    )


def run(path):
    assert np.isclose(pair_probability(0.184, 0), 0.48)
    assert np.isclose(pair_probability(np.inf, 3), 0.96)
    formal = np.array([[2.0, 3.0], [1.0, 8.0], [0.2, -0.4]])
    intercept = np.array([[2.0, 1.0], [-1.0, 0.5]])
    slope = np.zeros(2)
    expected = survival(0, intercept, slope)
    assert np.allclose(
        normalizer(formal, formal + np.array([[10], [12], [0]]), intercept, slope, 24),
        expected,
        atol=1e-8,
    )
    d = measure(path)
    assert np.array_equal(d.old_final, d.stages[-1])
    assert np.array_equal(d.stages.sum(axis=1), [2888, 2860, 1619, 1383, 1274])
    for k, stage in enumerate(STAGES):
        rows = [
            r
            for r in read("held_out.csv")
            if r["stage"] == stage
            and r["model"] == "crowding_speed"
            and int(r["wedge"]) >= 0
        ]
        assert (
            len(rows) == 5
            and sum(int(r["observed"]) for r in rows) == d.stages[k].sum()
        )
    result = check_trials(Scene(d))
    print(result)
    (HERE / "working_test.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hugs", type=Path)
    run(parser.parse_args().hugs)
