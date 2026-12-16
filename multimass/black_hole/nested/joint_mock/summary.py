"""Use disjoint calibration and test draws for each specific statistic."""

import csv
from collections import defaultdict
import numpy as np

from build import OUT, GRID, INJECT
from draw import CALIBRATION, TEST
from hst_recovery import wilson
from catalogue import write_rows


def read(filename):
    with (OUT / filename).open() as f:
        return list(csv.DictReader(f))


def groups(rows, field):
    """Keep one complete vector of scores per independent catalogue."""
    out = defaultdict(dict)
    for r in rows:
        key = (int(r.get("injection", -1)), int(r.get("rep", -1)))
        k = int(r.get("model", r.get("k")))
        assert k not in out[key]
        out[key][k] = float(r[field])
    return out


def analyse(name, values):
    candidates = sorted(values[-1, -1])
    assert candidates in [list(INJECT), list(range(len(GRID)))]
    assert all(sorted(v) == candidates for v in values.values())
    assert len(values) == 1 + CALIBRATION + 3 * TEST

    def score(k, rep):
        x = values[k, rep]
        return np.array([x[i] for i in candidates])

    def statistic(y):
        return 2 * (y.max(axis=-1) - y[..., 0])

    real = score(-1, -1)
    null = np.array([score(0, i) for i in range(TEST, TEST + CALIBRATION)])
    cutoff = np.quantile(statistic(null), 0.95, method="higher")
    obs = statistic(real)
    p = (1 + np.sum(statistic(null) >= obs)) / (CALIBRATION + 1)
    rows = []
    for k in INJECT:
        tests = np.array([score(k, i) for i in range(TEST)])
        assert (
            np.isfinite(tests).all()
            and np.isfinite(null).all()
            and np.isfinite(real).all()
        )
        t = statistic(tests)
        reject = t > cutoff
        assert np.array_equal(
            reject,
            (1 + (statistic(null)[:, None] >= t).sum(axis=0)) / (CALIBRATION + 1)
            <= 0.05,
        )
        best = np.array([GRID[candidates[i]][0] for i in np.argmax(tests, axis=1)])
        low, high = wilson(reject.sum(), TEST)
        # Signed loss of the injected fraction against the null, on real data.
        # This is distinct from the search over all allowable central masses.
        ix = candidates.index(k)
        loss = 2 * (real[0] - real[ix])
        sim_loss = 2 * (tests[:, 0] - tests[:, ix])
        row = dict(
            experiment=name,
            injection=GRID[k][0],
            grid=len(candidates),
            calibration=CALIBRATION,
            threshold=cutoff,
            observed_T=obs,
            null_tail=p,
            trials=TEST,
            detections=int(reject.sum()),
            low95=low,
            high95=high,
            flagged_point=int(np.sum(reject & (best == "point"))),
            flagged_extended=int(np.sum(reject & (best == "extended"))),
            measured_D=loss,
            median_D=np.median(sim_loss),
            injected_at_least_D=int((sim_loss >= loss).sum()) if k else "",
        )
        rows.append(row)
    return rows


def parameters(rows):
    # Assess the physical parameters with and without searching over gravity.
    trials = defaultdict(list)
    for row in rows:
        if row["split"] == "test":
            trials[int(row["injection"]), int(row["rep"])].append(row)
    results = []
    for k in INJECT:
        for method in ("true_hypothesis", "best_grid"):
            summarise = []
            for rep in range(TEST):
                entries = trials[k, rep]
                chosen = (
                    max(entries, key=lambda r: float(r["loglike"]))
                    if method == "best_grid"
                    else next(r for r in entries if int(r["model"]) == k)
                )
                summarise.append(chosen)
            for key in ("stellar", "central", "distance", "floor", "q"):
                y = [float(r[key]) for r in summarise]
                a, b, c = np.percentile(y, [16, 50, 84])
                results.append(
                    dict(
                        injection=GRID[k][0],
                        fit=method,
                        parameter=key,
                        p16=a,
                        median=b,
                        p84=c,
                    )
                )
    return results


def resolution(label, rows, field, other):
    """Compare differences against the common zero model, never absolute scores."""
    a = groups(rows, field)
    b = groups(rows, other)
    result = []
    for key, x in a.items():
        for i in INJECT[1:]:
            d = 2 * (x[0] - x[i])
            fine = 2 * (b[key][0] - b[key][i])
            result.append(
                dict(
                    experiment=label,
                    injection=key[0],
                    rep=key[1],
                    model=i,
                    loss=d,
                    refined=fine,
                    change=fine - d,
                )
            )
    return result


def main():
    fits = read("fits.csv")
    observed = [r for r in read("observed.csv") if r["masses"] == "primary"]
    results = analyse("joint_grid", groups(fits + observed, "loglike"))
    write_rows(OUT / "recovered_parameters.csv", parameters(fits))
    full = read("full_trials.csv") + [
        r for r in read("full_observed.csv") if r["masses"] == "primary"
    ]
    coarse = [r for r in full if int(r["draws"]) == 128]
    for label, key in [("joint_three", "moment"), ("joint_df", "full")]:
        results += analyse(label, groups(coarse, key))
    fine = groups([r for r in full if int(r["draws"]) == 512], "full")
    checks = []
    for r in coarse:
        key = int(r["injection"]), int(r["rep"])
        if key in fine:
            checks.append(dict(r, refined=fine[key][int(r["model"])]))
    differences = resolution("joint", checks, "full", "refined")
    aperture = read("aperture.csv")
    for key in ("moment", "full"):
        results += analyse("hubble_" + key, groups(aperture, key))
    differences += resolution(
        "hubble", [r for r in aperture if r["refined"]], "full", "refined"
    )
    write_rows(OUT / "resolution.csv", differences)
    central = read("central.csv")
    for i, label in enumerate(["gaia_naive", "gaia_corrected"]):
        results += analyse(
            label, groups([r for r in central if int(r["correction"]) == i], "loglike")
        )
    write_rows(OUT / "recovery.csv", results)
    for row in results:
        print(
            row["experiment"],
            row["injection"],
            row["detections"],
            round(row["measured_D"], 2),
            row["null_tail"],
            row["flagged_point"],
            row["flagged_extended"],
        )


if __name__ == "__main__":
    main()
