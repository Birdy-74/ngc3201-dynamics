"""A follow-up fit with one gravity field for bright and faint stars.

Allow separate orbital shapes in the two samples. They still share the assumed
stellar density law. The disjoint samples allow us to add their log probabilities.
"""

import csv
import json
import argparse
from scipy.interpolate import RectBivariateSpline
from individual_fit import HERE, SHAPES, ALPHAS, MASSES, np
from report import load


def propose():
    broad = load(HERE / "results/grid.csv")
    params = set()
    pairs = []
    for kind, q in SHAPES:
        rows = sorted(
            (r for r in broad if r["family"] == kind and float(r["fraction"]) == q),
            key=lambda r: (float(r["alpha"]), float(r["mass"])),
        )
        a = np.linspace(min(ALPHAS), max(ALPHAS), 176)
        m = np.arange(80000.0, 240001.0, 500.0)
        surfaces = []
        for pop in ("bright_0.90", "faint_0.90"):
            ll = np.array([float(r[pop]) for r in rows]).reshape(len(ALPHAS), len(MASSES))
            surfaces.append(RectBivariateSpline(ALPHAS, MASSES, ll - ll.max())(a, m))
        score = sum(s.max(axis=0) for s in surfaces)
        j = score.argmax()
        # Test the proposed shared stellar mass and adjacent masses directly.
        for k in sorted(set(np.clip([j - 4, j, j + 4], 0, len(m) - 1))):
            ab, af = [round(a[s[:, k].argmax()], 2) for s in surfaces]
            pairs.append([kind, q, m[k], ab, af])
            params.update([(kind, q, ab, m[k]), (kind, q, af, m[k])])
    for file, header, rows in [
        ("shared_shortlist.csv", ["family", "fraction", "alpha", "mass"], sorted(params)),
        ("shared_pairs.csv", ["family", "fraction", "mass", "bright_alpha", "faint_alpha"], pairs),
    ]:
        with (HERE / file).open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(header)
            w.writerows(rows)


def summarise():
    rows = load(HERE / "shared/grid.csv")
    by_key = {
        (r["family"], float(r["fraction"]), float(r["mass"]), float(r["alpha"])): r for r in rows
    }
    trials = []
    for pair in load(HERE / "shared_pairs.csv"):
        k = pair["family"], float(pair["fraction"]), float(pair["mass"])
        ll = sum(
            float(by_key[k + (float(pair[group + "_alpha"]),)][group + "_0.90"])
            for group in ("bright", "faint")
        )
        trials.append({**pair, "loglike": ll})
    out = {}
    for fam in ("stars", "bh", "dark"):
        out[fam] = max(
            (r for r in trials if r["family"] in ("stars", fam)), key=lambda r: r["loglike"]
        )
    for row in out.values():
        row["delta_loglike"] = row["loglike"] - out["stars"]["loglike"]
    (HERE / "shared/summary.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", action="store_true")
    if parser.parse_args().report:
        summarise()
    else:
        propose()
