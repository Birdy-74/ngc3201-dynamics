"""Show what is actually available to the NGC 3201 fit across radius and magnitude."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from fit_observed import select
from plot_mock import BLUE, GOLD, TEAL
from prepare_observed import DISTANCE, HALF_LIGHT
from mock_gaia import Scales


def make_plot(stars, output):
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.3, 4.1), constrained_layout=True)
    ok = select(stars)
    mag, r = stars["phot_g_mean_mag"], stars["radius_arcmin"]
    b = Scales(1e5, HALF_LIGHT, DISTANCE).arcsec / 60
    for take, color, label, edges in [
        (ok & (mag <= 17), TEAL, "G ≤ 17", np.array([0, 0.5, 1, 2, 3, 5, 8, 12, 16, 21.0])),
        (
            ok & (mag > 17) & (mag <= 18),
            BLUE,
            "17 < G ≤ 18",
            np.array([0, 0.5, 1, 2, 3, 5, 8, 12, 16, 21.0]),
        ),
        (
            ok & (mag > 18),
            GOLD,
            "18 < G ≤ 19.5 (inner field only)",
            np.array([0, 0.5, 1, 2, 3, 5, 8, 12.0]),
        ),
    ]:
        n, _ = np.histogram(r[take], edges)
        area = np.pi * np.diff(edges**2)
        rr = np.sqrt((edges[1:] ** 2 + edges[:-1] ** 2) / 2)
        nonzero = n > 0
        left.errorbar(
            rr[nonzero],
            (n / area)[nonzero],
            (np.sqrt(n) / area)[nonzero],
            fmt="o-",
            ms=4,
            lw=1,
            color=color,
            label=label,
            capsize=2,
        )
        if color == TEAL:
            # Normalise a Plummer reference at 3--5 arcmin; this is only a shape comparison.
            i = int(np.flatnonzero(edges[:-1] == 3)[0])
            R = np.geomspace(0.25, 21, 100)
            left.plot(
                R,
                n[i] / area[i] * ((1 + (rr[i] / b) ** 2) / (1 + (R / b) ** 2)) ** 2,
                ":",
                color="#5a6068",
                label="Plummer shape scaled to bright stars",
            )
    left.set(
        xscale="log",
        yscale="log",
        xlabel="Projected radius (arcmin)",
        ylabel="Selected members per square arcmin",
        title="Observed surface counts",
    )
    left.legend(frameon=False, fontsize=7.2)
    # Bin by magnitude inside the common footprint; retain PM-only stars in the denominator.
    bins = np.arange(12, 20.1, 0.5)
    total, _ = np.histogram(mag[ok & (r <= 12)], bins)
    has_rv = np.isfinite(stars["vlos_kms"]) & (stars["errlos_kms"] > 0) & (stars["errlos_kms"] < 20)
    with_rv, _ = np.histogram(mag[ok & (r <= 12) & has_rv], bins)
    mid = (bins[1:] + bins[:-1]) / 2
    use = total >= 10
    right.bar(mid[use], 100 * with_rv[use] / total[use], width=0.42, color=GOLD)
    right.set(
        xlabel="Gaia G magnitude",
        ylabel="Fraction with usable RV (%)",
        ylim=(0, 105),
        title="Radial-velocity coverage within 12 arcmin",
    )
    for axis in (left, right):
        axis.grid(alpha=0.15)
    fig.suptitle("What Gaia measured in NGC 3201")
    fig.savefig(Path(output) / "ngc3201_selection.png", dpi=165)
    plt.close(fig)


def plot_matched(curves, output):
    """Compare like with like: measure three dispersions on the same RV stars."""
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.1), sharey=True, constrained_layout=True)

    def series(ax, sample, channel, color, label, marker):
        rows = [r for r in curves[sample][0] if r["channel"] == channel]
        y = np.array([r["sigma_kms"] for r in rows])
        low = np.array([r["lo68_kms"] for r in rows])
        high = np.array([r["hi68_kms"] for r in rows])
        ax.errorbar(
            [r["r_median"] for r in rows],
            y,
            yerr=[y - low, high - y],
            color=color,
            fmt=marker + "-",
            ms=4,
            lw=1,
            capsize=2,
            label=label,
        )

    series(axes[0], "standard", "R", BLUE, "Main sample", "o")
    series(axes[0], "bright_only", "R", GOLD, "Only G ≤ 18", "^")
    series(axes[0], "rv_matched", "R", TEAL, "Only stars with RV", "s")
    for ch, color, label, marker in [
        ("R", BLUE, "Sky-radial PM", "o"),
        ("T", TEAL, "Sky-tangential PM", "s"),
        ("los", GOLD, "Line of sight", "^"),
    ]:
        series(axes[1], "rv_matched", ch, color, label, marker)
    axes[0].set(title="Same component, different stars", ylabel="Velocity dispersion (km/s)")
    axes[1].set_title("Three components on the same RV stars")
    for ax in axes:
        ax.set(xscale="log", xlabel="Projected radius (arcmin)")
        ax.grid(alpha=0.15)
        ax.legend(frameon=False, fontsize=8)
    fig.suptitle("NGC 3201   ·   How much does the choice of stars matter?")
    fig.savefig(Path(output) / "ngc3201_matched.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    stars = np.genfromtxt(
        root / "observed/members.csv", names=True, delimiter=",", dtype=None, encoding="utf-8"
    )
    make_plot(stars, root / "observed_results")
