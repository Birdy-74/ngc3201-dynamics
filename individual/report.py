"""Report differences relative to the stars-only fit to the SAME stars."""

import csv
import json
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent


def load(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def best(rows, name):
    base = max(float(r[name]) for r in rows if r["family"] == "stars")
    result = {}
    for family in ("stars", "bh", "dark"):
        row = max(
            (r for r in rows if r["family"] in ("stars", family)),
            key=lambda r: float(r[name]),
        )
        result[family] = dict(
            fraction=float(row["fraction"]),
            stellar_mass=float(row["mass"]),
            alpha=float(row["alpha"]),
            delta_loglike=float(row[name]) - base,
            bh_mass=float(row["mass"]) * float(row["fraction"])
            if family == "bh"
            else None,
        )
    return result


def main():
    g = load(HERE / "confirmed/grid.csv")
    lo = load(HERE / "refined/grid.csv")
    names = list(g[0])[4:]
    output = {
        "confirmed": {k: best(g, k) for k in names},
        "independent_repeat": {k: best(lo, k) for k in names},
    }
    (HERE / "comparison.json").write_text(json.dumps(output, indent=2))
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    # At the original fractions the shortlist contains nuisance-parameter fits
    # for BOTH groups. Intermediate fractions were refined for just one group.
    # Drawing a profile through those points for the other group would create
    # artificial dips from its missing stellar-mass and orbital-shape trials.
    profiled = {
        "bh": {0.0, 0.003, 0.01, 0.02, 0.035, 0.055, 0.08, 0.12},
        "dark": {0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.65, 0.8},
    }
    for ax, family, label in zip(
        axes,
        ("bh", "dark"),
        ("Black-hole mass / stellar mass (%)", "Halo share of gravity at 26 pc (%)"),
    ):
        for group, color in [("bright", "#ae542a"), ("faint", "#2b6589")]:
            key = group + "_0.90"
            base = max(float(r[key]) for r in g if r["family"] == "stars")
            profile = {}
            for r in g:
                if (
                    r["family"] not in (family, "stars")
                    or float(r["fraction"]) not in profiled[family]
                ):
                    continue
                x = float(r["fraction"]) * 100
                profile[x] = max(profile.get(x, -np.inf), float(r[key]) - base)
            x = sorted(profile)
            ax.plot(
                x, [profile[t] for t in x], ".-", color=color, label=group.capitalize()
            )
        ax.axhline(0, color="gray", lw=0.7)
        ax.set(xlabel=label, ylim=(-40, ax.get_ylim()[1]))
        ax.grid(alpha=0.15)
        ax.legend(frameon=False)
    axes[0].set_ylabel("Change in best log likelihood from stars alone")
    fig.suptitle("NGC 3201   ·   each star scored at its observed sky position")
    fig.savefig(HERE / "mass_preferences.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    main()
