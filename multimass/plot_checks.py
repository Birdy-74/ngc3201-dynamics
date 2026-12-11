"""Plot selection and kinematic comparisons from the saved numerical tables."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import json
from catalogue import HERE
from refine_king import read

BLUE, ORANGE, GREY = "#176b87", "#bd510f", "#394858"


def series(rows, key):
    return np.array([float(r[key]) for r in rows])


def intervals(ax, x, rows, key, lo, hi, label, color, fmt):
    y = series(rows, key)
    ax.errorbar(
        x,
        y,
        yerr=[y - series(rows, lo), series(rows, hi) - y],
        fmt=fmt,
        color=color,
        capsize=3,
        lw=1.4,
        label=label,
    )


def run():
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.0), layout="constrained")
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.18)
        ax.set_axisbelow(True)
    ax = axes[0]
    hst = [
        r
        for r in read("hubble_recovery.csv")
        if r["reference"] == "HST P>=90"
        and r["match_arcsec"] == "0.12"
        and (r["r0_arcmin"], r["r1_arcmin"])
        in [("0", "0.4"), ("0.4", "0.8"), ("0.8", "1.5")]
    ]
    for g, color, marker, label in [
        ("13", BLUE, "o", "Bright, G 13–18"),
        ("18", ORANGE, "s", "Faint, G 18–19.5"),
    ]:
        rows = [
            r
            for r in hst
            if r["G0"] == g and r["G1"] == ("18" if g == "13" else "19.5")
        ]
        x = np.arange(3) + (-0.035 if g == "13" else 0.035)
        intervals(
            ax, x, rows, "fraction", "low95", "high95", label, color, marker + "-"
        )
    ax.set(
        xticks=range(3),
        xticklabels=["0–0.4", "0.4–0.8", "0.8–1.5"],
        ylim=(0, 0.8),
        title="Hubble stars in our Gaia sample",
        ylabel="Fraction recovered",
        xlabel="Radius (arcmin)",
    )
    ax.legend(frameon=False, fontsize=9)
    ax = axes[1]
    ring = read("outer_dispersions.csv")
    for selection, dx, color, fmt, label in [
        ("0.9", -0.09, BLUE, "o", "Membership cut"),
        ("RV only", 0.09, GREY, "^", "Spectroscopic selection"),
    ]:
        rows = [r for r in ring if r["channel"] == "R" and r["selection"] == selection]
        intervals(
            ax, np.arange(3) + dx, rows, "sigma", "low68", "high68", label, color, fmt
        )
    field = [
        r
        for r in read("outer_field_mixture.csv")
        if r["control"] == "both" and r["bandwidth"] == "1.0"
    ]
    ax.plot(
        range(3),
        series(field, "sigma_R"),
        "s",
        color=ORANGE,
        mfc="white",
        label="No membership cut",
    )
    ax.set(
        xticks=range(3),
        xticklabels=["8.5–12", "12–16", "16–21"],
        xlim=(-0.3, 2.3),
        ylabel="Radial PM dispersion (km/s)",
        xlabel="Radius (arcmin)",
        title="Outer velocity spread",
    )
    ax.legend(frameon=False, fontsize=8)
    ax = axes[2]
    mocks = read("mock_gaps.csv")
    for s, dx, color, fmt, label in [
        ("members", -0.07, BLUE, "o", "Member mocks"),
        ("field and bad PM", 0.07, ORANGE, "s", "Contaminated mocks"),
    ]:
        rows = [r for r in mocks if r["scenario"] == s]
        intervals(
            ax,
            np.arange(3) + dx,
            rows,
            "mock_median",
            "low95",
            "high95",
            label,
            color,
            fmt,
        )
    ax.scatter(
        range(3),
        series(rows, "observed_gap"),
        marker="D",
        s=34,
        color=GREY,
        label="Gaia",
    )
    ax.axhline(0, color=".5", lw=0.7)
    ax.set(
        xticks=range(3),
        xticklabels=["0.4–0.8", "0.8–1.5", "1.5–2.5"],
        xlim=(-0.4, 2.4),
        title="Faint minus bright velocity spread",
        xlabel="Radius (arcmin)",
        ylabel="Radial PM dispersion difference (km/s)",
    )
    ax.legend(frameon=False, fontsize=8)
    fig.savefig(HERE / "selection_and_motion.png", dpi=170)
    plt.close(fig)
    matched = [r for r in read("hubble_pm_spreads.csv") if r["check"] == "primary"]
    gaps = [r for r in read("hubble_pm_gaps.csv") if r["check"] == "primary"]
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.4, 3.7), layout="constrained")
    rings = ["0–0.4", "0.4–0.8", "0.8–1.5", "1.5–2.5"]
    for ax in (left, right):
        ax.set(
            xticks=range(4),
            xticklabels=rings,
            xlabel="Radius (arcmin)",
            xlim=(-0.3, 3.3),
        )
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.18)
    for group, color in [("bright", BLUE), ("faint", ORANGE)]:
        rows = [r for r in matched if r["group"] == group]
        for name, fmt in [("Gaia", "o-"), ("Hubble", "s--")]:
            left.plot(
                range(4),
                series(rows, name),
                fmt,
                color=color,
                markerfacecolor=color if name == "Gaia" else "white",
                label=f"{name}, {group}",
            )
    left.set(
        title="Velocity spread of the same stars",
        ylabel="Radial PM dispersion (km/s)",
        ylim=(2.9, 6.55),
    )
    left.legend(frameon=False, fontsize=8, ncol=2, loc="upper right")
    intervals(
        right,
        np.arange(4),
        gaps,
        "difference_kms",
        "low95",
        "high95",
        "Paired 95% interval",
        GREY,
        "o",
    )
    right.axhline(0, color=".45", lw=1)
    right.set(
        title="How much larger is the gap in Gaia?",
        ylabel="Gaia gap minus Hubble gap (km/s)",
    )
    right.legend(frameon=False, fontsize=8)
    fig.savefig(HERE / "same_star_motions.png", dpi=170)
    plt.close(fig)


def family():
    local = json.loads((HERE / "ellipsoid.json").read_text())
    centre = local["centre"]
    # Project the full nominal 8-D ellipsoid onto (log D, log M), then
    # undo the logarithms for labels in familiar physical units.
    a = np.array([[0, 0, 1, 0, 0, 0, 0, 0], [2, 1, 3, 0, 0, 0, 0, 0]])
    cov = a @ np.asarray(local["coordinate_covariance"]) @ a.T
    t = np.linspace(0, 2 * np.pi, 400)
    coords = (
        np.sqrt(local["chi2_95_8"])
        * np.linalg.cholesky(cov)
        @ np.array([np.cos(t), np.sin(t)])
    )
    d, mass = np.exp(coords) * np.array(
        [[centre["d_kpc"]], [centre["mass_msun"] / 1e3]]
    )
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.0, 4.0), layout="constrained")
    left.fill(d, mass, color=BLUE, alpha=0.22, label="Nominal 8-parameter region")
    left.plot(d, mass, color=BLUE, lw=1)
    joined = [r for r in read("joint_fits.csv") if int(r["power"]) == 11]
    left.scatter(
        series(joined, "d_kpc"),
        series(joined, "mass_msun") / 1000,
        color=GREY,
        marker="o",
        s=24,
        label="Five equilibrium shapes",
    )
    fixed = read("distance_check.csv")[1:]
    left.scatter(
        series(fixed, "d_kpc"),
        series(fixed, "mass_msun") / 1000,
        color=ORANGE,
        marker="s",
        s=36,
        label="Distance fixed in refit",
    )
    left.set(
        xlabel="Distance (kpc)",
        ylabel="Cluster mass (thousand solar masses)",
        title="How distance trades against mass",
    )
    left.legend(frameon=False, fontsize=8)
    sensitivity = read("error_sensitivity.csv")
    for rate, color, style in [
        (0.0, GREY, "o-"),
        (0.5, BLUE, "s--"),
        (1.0, ORANGE, "^:"),
    ]:
        rows = sorted(
            (
                r
                for r in sensitivity
                if float(r["fraction_assigned_to_gaia"]) == rate
                and int(r["power"]) == 10
            ),
            key=lambda r: float(r["delta"]),
        )
        if len(rows) != 5:
            raise ValueError("Complete the error calibration refits before plotting")
        ll = series(rows, "loglike")
        right.plot(
            series(rows, "delta"),
            ll.max() - ll,
            style,
            color=color,
            label=f"{rate:.0%} of excess assigned to Gaia",
        )
    right.set(
        xlabel="Segregation parameter δ",
        ylabel="Log likelihood below best in each fit",
        title="Sensitivity to central motion errors",
    )
    right.legend(frameon=False, fontsize=8)
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.18)
        ax.set_axisbelow(True)
    fig.savefig(HERE / "model_family.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    run()
    family()
