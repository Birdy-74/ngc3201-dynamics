"""Recount the seven recovery experiments using only Python and the published CSVs.

Run this script from any directory. It does not regenerate or edit any files.
For the slower independent orbit-distribution and optimiser checks see verify.py.
"""

from collections import Counter, defaultdict
import csv
from math import isclose, isfinite
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent
LABEL = {0: "none", 5: "point", 6: "extended"}


def read(name):
    with (ROOT / (name + ".csv")).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def close(a, b):
    assert isclose(float(a), float(b), abs_tol=1e-7, rel_tol=1e-10), (a, b)


def recount(name, rows, column, published, models):
    """Use direct ranks against the calibration scores, independent of quantile choice."""
    samples = defaultdict(dict)
    for row in rows:
        truth, rep = int(row.get("injection", -1)), int(row.get("rep", -1))
        model = int(row.get("model", row.get("k")))
        expected = "observed" if rep == -1 else ("cal" if rep >= 100 else "test")
        assert row.get("split", "observed") == expected
        scores = samples[truth, rep]
        assert model not in scores and isfinite(float(row[column]))
        scores[model] = float(row[column])
    assert all(set(scores) == set(models) for scores in samples.values())
    assert len(samples) == 500  # 199 calibration, 3 x 100 tests, one observation

    def improvement(key):
        values = samples[key]
        return 2 * (max(values.values()) - values[0])

    control = sorted(improvement((0, i)) for i in range(100, 299))

    def tail(key):
        return (1 + sum(t >= improvement(key) for t in control)) / 200

    real = samples[-1, -1]
    counts = []
    for truth, label in LABEL.items():
        outcome = Counter()
        gaps = []
        for i in range(100):
            scores = samples[truth, i]
            gaps.append(2 * (scores[5] - scores[6]))
            if tail((truth, i)) <= 0.05:
                best = max(sorted(scores), key=scores.get)
                assert best != 0
                outcome["point" if best % 2 else "extended"] += 1
        result = published[name, label]
        assert int(result["trials"]) == 100 and int(result["calibration"]) == 199
        assert int(result["grid"]) == len(models)
        close(result["threshold"], control[-10])
        close(result["observed_T"], improvement((-1, -1)))
        close(result["null_tail"], tail((-1, -1)))
        close(result["measured_D"], 2 * (real[0] - real[truth]))
        assert int(result["detections"]) == sum(outcome.values())
        for kind in ("point", "extended"):
            assert int(result["flagged_" + kind]) == outcome[kind]
        counts.append(sum(outcome.values()))
        if name == "joint_df" and truth:
            print(
                label,
                "median shape difference",
                round(median(gaps), 3),
                "within one log likelihood unit",
                sum(abs(g) < 2 for g in gaps),
            )
    print(name, "flags per 100 (none, point, extended)", counts)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so validation assertions are active.")
    summary = read("recovery")
    published = {(r["experiment"], r["injection"]): r for r in summary}
    assert len(published) == len(summary) == 21
    assert sum(int(r["stars"]) for r in read("tracers")) == 14112
    fitted = read("fits")
    observed = [r for r in read("observed") if r["masses"] == "primary"]
    assert len(fitted) == 5489 and len(observed) == 11
    recount("joint_grid", fitted + observed, "loglike", published, range(11))
    real = read("full_observed")
    for mode in ("original", "primary", "system"):
        scores = {
            int(r["model"]): float(r["full"])
            for r in real
            if r["masses"] == mode and r["draws"] == "512"
        }
        assert set(scores) == set(range(11))
        print(
            mode,
            "best model",
            max(scores, key=scores.get),
            "penalties",
            [round(2 * (scores[0] - scores[i]), 2) for i in [5, 6]],
        )
    trials = [r for r in read("full_trials") + real if r["draws"] == "128"]
    # Ensure each fast score belongs to the very same fit as its full score.
    fast = {
        (r.get("injection", "-1"), r.get("rep", "-1"), r.get("model", r.get("k"))): r[
            "loglike"
        ]
        for r in fitted + observed
    }
    for r in trials:
        close(r["moment"], fast[r["injection"], r["rep"], r["model"]])
    recount("joint_three", trials, "moment", published, LABEL)
    recount("joint_df", trials, "full", published, LABEL)
    for score in ["moment", "full"]:
        recount("hubble_" + score, read("aperture"), score, published, LABEL)
    pairs = {}
    for correction, name in enumerate(["gaia_naive", "gaia_corrected"]):
        group = [r for r in read("central") if int(r["correction"]) == correction]
        pairs[correction] = {
            (r["injection"], r["rep"], r["model"]): r["count"] for r in group
        }
        recount(name, group, "loglike", published, LABEL)
    assert pairs[0] == pairs[1]
    print("All seven experiments agree with recovery.csv.")


if __name__ == "__main__":
    main()
