"""Make both report figures from the distributed tables, with no fitting step."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

HERE = Path(__file__).resolve().parent
INK = "#173148"
TEAL = "#00776D"
ORANGE = "#BE4E20"
VIOLET = "#6753A0"
PALE = "#E9F2F8"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10.5,
        "axes.labelcolor": INK,
        "axes.edgecolor": "#BBC8CF",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titlecolor": INK,
        "axes.titleweight": "bold",
        "xtick.color": INK,
        "ytick.color": INK,
        "text.color": INK,
        "legend.frameon": False,
        "axes.axisbelow": True,
    }
)


def read(name):
    with (HERE / name).open() as stream:
        return list(csv.DictReader(stream))


def motion():
    data = np.genfromtxt(HERE / "published_profile.csv", names=True, delimiter=",")
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 5.1), sharey=True)
    fig.subplots_adjust(left=0.09, right=0.975, top=0.75, bottom=0.23, wspace=0.095)
    fig.text(
        0.032,
        0.926,
        "The same central motions tell different stories",
        fontsize=18,
        weight="bold",
    )
    fig.text(
        0.032,
        0.865,
        "The outer 2,860 Hubble stars set the mass scale. The inner 372 test each prediction.",
        fontsize=11.5,
    )
    x = data["r"]
    for ax, key, title in zip(
        axes,
        ("sersic", "binney"),
        (
            "One stellar population   /   Sérsic",
            "Four stellar populations   /   Binney method",
        ),
    ):
        ax.set_title(title, loc="left", fontsize=12, pad=11)
        ax.set(
            xlim=(0, 90),
            ylim=(0.155, 0.254),
            xticks=[0, 12, 24, 40, 60, 80],
            yticks=[0.16, 0.18, 0.2, 0.22, 0.24],
        )
        ax.grid(axis="y", color="#D8E1E6", lw=0.7)
        ax.axvspan(0, 24, color=PALE, zorder=0)
        ax.axvline(24, color="#9BB0BF", lw=1, ls="--")
        ax.text(12, 0.247, "TEST", fontsize=9, ha="center", weight="bold")
        ax.text(57, 0.247, "FITTED REGION", fontsize=9, ha="center", color="#5E7180")
        # Keep the projected half-mass radius identical within each pair.
        ax.plot(
            x,
            data[key + "_point_off"],
            color=TEAL,
            lw=2.4,
            label="No extra central mass",
        )
        ax.plot(
            x,
            data[key + "_point_on"],
            color=ORANGE,
            lw=2.4,
            label="1,144 solar masses in one object",
        )
        ax.errorbar(
            x,
            data["measured"],
            yerr=[data["measured"] - data["low"], data["high"] - data["measured"]],
            color=INK,
            fmt="o",
            markersize=5.6,
            mec="white",
            mew=1,
            capsize=3,
            lw=1.4,
            label="Measured spread",
            zorder=4,
        )
        ax.set_xlabel("Projected distance from centre (arcseconds)", labelpad=8)
    axes[0].set_ylabel("Motion spread per axis (mas/yr)", labelpad=8)
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="lower center",
        bbox_to_anchor=(0.5, 0.022),
        ncol=3,
        columnspacing=3,
        handlelength=3,
    )
    fig.savefig(HERE / "motion.png", dpi=170)
    plt.close(fig)


def mismatch():
    rows = read("residuals.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 5.1), sharey=True)
    fig.subplots_adjust(left=0.09, right=0.975, top=0.75, bottom=0.25, wspace=0.095)
    fig.text(
        0.032,
        0.926,
        "Where the measured spread departs from the model",
        fontsize=17,
        weight="bold",
    )
    fig.text(
        0.032,
        0.865,
        "Each panel uses the joint fit without added central mass. The shaded ring spans 90–180 arcseconds.",
        fontsize=11.3,
    )
    for ax, key, title in zip(
        axes,
        ["fixed", "floor"],
        ["Quoted Gaia uncertainties", "Extra scatter fitted in the shaded ring"],
    ):
        ax.set_title(title, loc="left", fontsize=12, pad=11)
        ax.axvspan(2.5, 3.5, color=PALE, zorder=0)
        ax.axvline(2.5, color="#9BB0BF", lw=1, ls="--")
        ax.grid(axis="y", color="#D8E1E6", lw=0.7)
        ax.axhline(0, color=INK, lw=1)
        ax.set(
            ylim=(-0.17, 0.211),
            xlim=(-0.5, 6.5),
            xticks=np.arange(7),
            yticks=[-0.15, -0.1, -0.05, 0, 0.05, 0.1, 0.15, 0.2],
        )
        ax.set_xticklabels(
            ["0–24", "24–48", "48–90", "90–180", "180–360", "360–720", "720–1260"],
            rotation=22,
            ha="right",
            fontsize=9,
        )
        ax.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
        ax.text(1, 0.182, "HUBBLE", fontsize=9, ha="center", weight="bold")
        ax.text(4.7, 0.182, "GAIA", fontsize=9, ha="center", weight="bold")
        for label, clr, dx, marker in [
            ("bright", VIOLET, -0.11, "s"),
            ("faint", ORANGE, 0.11, "o"),
        ]:
            group = [
                r
                for r in rows
                if r["sample"] == key and r["kind"] == "none" and r["group"] == label
            ]
            mean, lo, hi = np.array(
                [[float(r[c]) - 1 for c in ["ratio", "low", "high"]] for r in group]
            ).T
            ax.errorbar(
                np.arange(len(mean)) + dx,
                mean,
                yerr=[mean - lo, hi - mean],
                color=clr,
                fmt=marker,
                ms=6,
                lw=1.5,
                capsize=3,
                mec="white",
                mew=0.7,
                label=label.capitalize(),
            )
    axes[0].set_ylabel("Measured spread relative to prediction", labelpad=9)
    fig.text(0.09, 0.046, "Projected distance from centre (arcseconds)", fontsize=10.5)
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="lower right",
        bbox_to_anchor=(0.963, 0.02),
        ncol=2,
    )
    fig.savefig(HERE / "mismatch.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    motion()
    mismatch()
