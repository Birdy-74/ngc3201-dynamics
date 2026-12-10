"""Plot the two mass experiments and show where the wrong anisotropy fails."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from cluster_model import Distribution, Potential
from mock_gaia import Scales, read_catalogue

BLUE, GOLD, TEAL = "#325b8c", "#b05a25", "#14776f"


def sky_velocities(c, scales):
    """Rotate PMs and their error ellipses into sky-radial and tangential components."""
    x, y = c["east_arcsec"], c["north_arcsec"]
    R = np.hypot(x, y)
    co, si = x / R, y / R
    e, n = c["pm_e_masyr"], c["pm_n_masyr"]
    a, b = c["err_e_masyr"] ** 2, c["err_n_masyr"] ** 2
    d = c["pm_corr"] * np.sqrt(a * b)
    k = scales.kms / scales.masyr
    v = np.array([k * (co * e + si * n), k * (-si * e + co * n), c["rv_kms"]])
    err2 = np.array(
        [
            k * k * (co * co * a + si * si * b + 2 * co * si * d),
            k * k * (si * si * a + co * co * b - 2 * co * si * d),
            c["err_rv_kms"] ** 2,
        ]
    )
    return R / scales.arcsec, v, err2


def plot_results(directory):
    directory = Path(directory)
    summary = json.loads((directory / "summary.json").read_text())
    s = Scales()
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.0), constrained_layout=True)
    for ax, kind, factor, xlabel in zip(
        axes,
        ["bh", "dark"],
        [s.mass_msun, 100],
        [r"Central black-hole mass ($M_\odot$)", "Dark fraction of gravity at 5b (%)"],
    ):
        for name, label, color, style in [
            ("null", "No extra mass", BLUE, "-"),
            (kind + "_injected", "Injected mass", TEAL, "-"),
            ("shifted_centre", "No BH, centre shifted", GOLD, "--"),
        ]:
            if name not in summary[kind]:
                continue
            x, density = np.loadtxt(
                directory / f"{name}_{kind}_posterior.csv", delimiter=",", skiprows=1
            ).T
            # Rescale only the vertical axis for comparison of *shapes*.
            ax.plot(x * factor, density / density.max(), color=color, ls=style, lw=2, label=label)
            if name == "null":
                limit = summary[kind][name]["fraction_upper95"] * factor
                ax.axvline(limit, color=color, ls=":", label="95% upper limit (null mock)")
            if name == kind + "_injected":
                ax.scatter(
                    (0.025 if kind == "bh" else 0.35) * factor,
                    0.03,
                    marker="^",
                    s=60,
                    color=color,
                    label="True injected value",
                    zorder=4,
                )
        ax.set(xlabel=xlabel, ylim=(0, 1.08))
        ax.grid(alpha=0.15)
        ax.legend(frameon=False, fontsize=8)
    axes[0].set_ylabel("Marginal posterior / peak")
    fig.suptitle(
        f"How much extra gravity could this mock hide?   ·   {
            summary['stars']:,} stars per catalogue"
    )
    fig.savefig(directory / "mass_experiments.png", dpi=165)
    plt.close(fig)

    cat = read_catalogue(directory / "null_stars.csv")
    R, v, err2 = sky_velocities(cat, s)
    grid = np.geomspace(0.05, 5, 80)
    fig, axes = plt.subplots(2, 2, figsize=(10.1, 6.8), constrained_layout=True)
    for ax in axes.flat:
        ax.set_xscale("log")
        ax.grid(alpha=0.15)
    for alpha, color, label in [
        (-0.75, GOLD, "Tangential, α = −0.75"),
        (0, "#777777", "Isotropic, α = 0"),
        (summary["true_alpha"], TEAL, f"Input DF, α = {summary['true_alpha']:g}"),
    ]:
        m = Distribution(Potential(), alpha, resolution=96)
        _, radial, tangential = m.moments(grid)
        axes[0, 0].plot(grid, 1 - tangential / radial, color=color, label=label)
        for ax, variance in zip(axes.flat[1:], m.projected_variances(grid)):
            ax.plot(grid, variance * s.kms**2, color=color, lw=2)
    axes[0, 0].set(ylabel="Velocity anisotropy β(r)", xlabel="3D radius r / b")
    axes[0, 0].legend(frameon=False, fontsize=8)
    for j, ax in enumerate(axes.flat[1:]):
        # Form bins with similar sample sizes. v² - measurement variance estimates
        # the intrinsic second moment because the simulated systemic velocity is zero.
        use = np.isfinite(v[j])
        if use.sum() >= 10:
            for ids in np.array_split(
                np.flatnonzero(use)[np.argsort(R[use])], min(8, use.sum() // 10)
            ):
                estimates = v[j, ids] ** 2 - err2[j, ids]
                ax.errorbar(
                    np.median(R[ids]),
                    estimates.mean(),
                    yerr=estimates.std(ddof=1) / np.sqrt(len(ids)),
                    fmt="o",
                    color=BLUE,
                    ms=4,
                    capsize=2,
                )
        ax.set(
            xlabel="Projected radius R / b",
            ylabel=["Sky-radial PM", "Sky-tangential PM", "Line of sight"][j]
            + r"   $\langle v^2\rangle$  (km²/s²)",
        )
    fig.suptitle(
        "Same stellar density, different velocity distributions   ·   points show the null mock"
    )
    fig.savefig(directory / "anisotropy.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    plot_results(Path(__file__).resolve().parent / "mock_results")
