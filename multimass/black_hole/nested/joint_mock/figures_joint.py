"""Regenerate a self-contained comparison plot from the published summaries."""

import csv
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ink, green, coral, blue = "#1b334a", "#09715e", "#b94f2c", "#285383"


def read(name):
    with (HERE / name).open() as stream:
        return list(csv.DictReader(stream))


def plot():
    plt.rcParams.update(
        {
            "font.size": 11,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.spines.bottom": False,
            "axes.labelcolor": ink,
            "text.color": ink,
            "xtick.color": ink,
            "ytick.color": ink,
            "xtick.major.size": 0,
            "ytick.major.size": 0,
        }
    )
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.8, 4.6), layout="constrained")
    for a in (left, right):
        a.grid(axis="y", color="#dce3e9")
        a.set_axisbelow(True)
    left.set_title("Real stars  /  Fit penalty", loc="left", weight="bold", pad=14)
    trials = read("full_observed.csv")
    x = [0, 0.1, 0.25, 0.5, 0.75, 1]
    for group, name, style, color in [
        ("original", "Earlier point", "--", blue),
        ("primary", "Updated point", "-", coral),
        ("primary", "Updated extended", "-", green),
    ]:
        rows = {
            int(r["model"]): float(r["full"])
            for r in trials
            if r["masses"] == group and r["draws"] == "512"
        }
        ids = [0] + list(range(2 if color == green else 1, 11, 2))
        left.plot(
            x,
            [2 * (rows[0] - rows[k]) for k in ids],
            style,
            color=color,
            marker="o",
            lw=2,
            label=name,
        )
    left.set_ylabel("Twice the log likelihood lost relative to zero")
    left.set_xticks(x, ["0", "0.1", "0.25", "0.5", "0.75", "1"])
    left.set_xlabel("Central mass (% of stellar mass)", labelpad=9)
    left.legend(frameon=False, loc="upper left")
    left.set_ylim(-2, 103)

    right.set_title(
        "Simulated stars  /  What was flagged?", loc="left", weight="bold", pad=14
    )
    rows = [r for r in read("recovery.csv") if r["experiment"] == "joint_df"]
    bottom = np.zeros(3)
    for key, color, label in [
        ("flagged_point", coral, "Point preferred"),
        ("flagged_extended", green, "Extended preferred"),
    ]:
        height = np.array([int(r[key]) for r in rows])
        right.bar(range(3), height, width=0.56, bottom=bottom, color=color, label=label)
        for i, v in enumerate(height):
            if v >= 8:
                right.text(
                    i,
                    bottom[i] + v / 2,
                    str(v),
                    color="white",
                    ha="center",
                    va="center",
                    weight="bold",
                )
        bottom += height
    for i, total in enumerate(bottom):
        right.text(
            i,
            total + 2.2,
            f"{int(total)} flagged",
            ha="center",
            weight="bold",
            fontsize=10,
        )
    right.set_ylim(0, 112)
    right.set_xticks(range(3), ["None", "Point", "Extended"])
    right.set_xlabel("Injected shape at 1,176 solar masses, or zero", labelpad=9)
    right.set_ylabel("Flags per 100 test catalogues")
    right.legend(loc="upper left", frameon=False, fontsize=10)
    fig.savefig(HERE / "joint.png", dpi=158, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    plot()
