"""Build the two report figures from the tables, without rerunning any fit."""

from pathlib import Path
import csv
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

HERE = Path(__file__).resolve().parent
BLUE, ORANGE, GREEN, INK = "#20528A", "#B74820", "#087468", "#1c3148"
plt.rcParams.update(
    {
        "font.size": 11,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
    }
)


def rows(file):
    with (HERE / file).open() as f:
        return list(csv.DictReader(f))


def panel(ax, title):
    ax.set_title(title, loc="left", fontsize=13, weight="bold", pad=12)
    ax.grid(axis="y", color="#dce3e9")
    ax.set_axisbelow(True)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set_ylim(0, 1.03)


def sky():
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.7), layout="constrained")
    panel(a, "Does Gaia list the fainter star?")
    data = [r for r in rows("pairs.csv") if r["sample"] == "all"]
    y, lo, hi, p = np.array(
        [
            [float(r[k]) for r in data]
            for k in ("rate", "low95", "high95", "published_mean")
        ]
    )
    x = np.arange(len(y))
    a.errorbar(
        x - 0.08,
        y,
        yerr=[y - lo, hi - y],
        color=BLUE,
        fmt="o",
        capsize=4,
        label="NGC 3201, 95% interval",
    )
    a.scatter(x + 0.08, p, marker="D", color=ORANGE, label="Published pair model")
    a.set_xticks(x, ["<0.2", "0.2–0.3", "0.3–0.5", "0.5–1", "1–2"])
    a.set_xlabel("Separation from brighter star (arcsec)", labelpad=9)
    a.legend(loc="lower right", frameon=False, fontsize=10)
    panel(b, "Which stars enter the motion fit?")
    data = rows("neighbour_counts.csv")
    x = np.arange(len(data))
    n = np.array([float(r["parents"]) for r in data])
    kept = np.array([float(r["observed"]) for r in data])
    # Exclude the all-separations total in each brightness and radius bin.
    matches = [
        r
        for r in rows("stages.csv")
        if r["members"] == "True" and not (float(r["sep0"]) == 0 and r["sep1"] == "inf")
    ]

    def total(key):
        return np.array(
            [
                sum(int(r[key]) for r in matches if float(r["sep0"]) == v)
                for v in [0, 0.5, 1, 2.001]
            ]
        )

    assert np.array_equal(total("n"), n)
    for offset, values, color, label in [
        (-0.24, total("DR4"), "#94B5D5", "Matched"),
        (0, total("quality"), BLUE, "Good motion"),
        (0.24, kept, GREEN, "Final"),
    ]:
        b.bar(x + offset, values / n, 0.22, color=color, label=label)
    for i in x:
        b.text(
            i + 0.265,
            kept[i] / n[i] + 0.025,
            f"{kept[i] / n[i]:.1%}",
            ha="center",
            fontsize=8,
            color=GREEN,
        )
    b.set_xticks(x, ["<0.5", "0.5–1", "1–2", "None ≤2"])
    b.set_xlabel("Nearest brighter neighbour (arcsec)", labelpad=9)
    b.legend(
        ncol=3,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.16),
        fontsize=10,
        frameon=False,
    )
    fig.savefig(HERE / "recovery.png", dpi=175, bbox_inches="tight")
    plt.close(fig)


def masses():
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.3), layout="constrained")
    panel(a, "How often did the test flag a hole?")
    for mode, off, color, label in [
        ("no_speed", -0.08, ORANGE, "Speed omitted"),
        ("speed", 0.08, BLUE, "Speed included"),
    ]:
        table = [r for r in rows("detection.csv") if r["mode"] == mode]
        y = np.array([int(r["detected"]) / int(r["trials"]) for r in table])
        lo, hi = np.array([[float(r[k]) for r in table] for k in ("low95", "high95")])
        a.errorbar(
            np.arange(3) + off,
            y,
            yerr=[y - lo, hi - y],
            fmt="o",
            capsize=4,
            color=color,
            label=label,
        )
    a.set_xticks(range(3), ["0", "907", "1,815"])
    a.set_xlim(-0.35, 2.35)
    a.set_xlabel("Inserted mass (solar masses)", labelpad=10)
    a.legend(frameon=False, loc="upper left")
    b.set_title(
        "Which masses fit the 1,274 stars?",
        loc="left",
        weight="bold",
        fontsize=13,
        pad=12,
    )
    b.grid(axis="y", color="#dce3e9")
    for f, color, style, label in [
        (0, ORANGE, "--", "No correction"),
        (1, BLUE, "-", "Speed correction"),
    ]:
        data = [r for r in rows("real_profile.csv") if float(r["speed_factor"]) == f]
        b.plot(
            [100 * float(r["q"]) for r in data],
            [float(r["loss"]) for r in data],
            style,
            marker="o",
            color=color,
            label=label,
        )
    b.set_ylabel("Loss from best fit", labelpad=6)
    b.set_xlabel("Central mass as a fraction of stellar mass", labelpad=10)
    b.set_xticks(np.arange(5) / 2, ["0", "0.5%", "1%", "1.5%", "2%"])
    b.legend(frameon=False, loc="upper left")
    fig.savefig(HERE / "mass_test.png", dpi=175, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    sky()
    masses()
