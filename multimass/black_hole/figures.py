"""Draw the recovery rates and the range of real cluster fits from the saved tables."""

import csv
import json
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
import numpy as np
from equilibrium import HERE


def table(path):
    with (HERE / path).open() as stream:
        return list(csv.DictReader(stream))


def best_full_fit():
    return max(
        (r for r in table("global_df_check.csv") if r["draws"] == "4096"),
        key=lambda r: float(r["loglike"]),
    )


def recovery():
    fixed = table("fixed_sky/recovery_summary.csv")
    generated = table("generated_sky/recovery_summary.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4), layout="constrained")
    sky = "#246488"
    warm = "#b55536"
    names = [
        "Initial stellar-mass range\n70–130% of input",
        "Expanded range\n30–300% of input",
    ]
    narrow = [r for r in table("narrow_mass_check.csv") if r["design"] == "fixed_sky"]
    for j, (method, color, label) in enumerate(
        [
            ("quoted", warm, "Trust quoted errors"),
            ("profiled", sky, "Fit extra scatter"),
        ]
    ):
        for i, source in enumerate((narrow, fixed)):
            row = next(
                r
                for r in source
                if r["method"] == method
                and r["scenario"] == "extra"
                and float(r.get("injected_q", 0)) == 0.0
            )
            pct = 100 * int(row["detections"]) / int(row["trials"])
            pos = i + (j - 0.5) * 0.34
            axes[0].bar(
                pos, pct, width=0.31, color=color, label=label if i == 0 else None
            )
            axes[0].text(pos, pct + 2, f"{pct:.1f}%", ha="center", size=9)
    axes[0].set(
        xticks=range(2),
        xticklabels=names,
        ylabel="False detections (%)",
        ylim=(0, 110),
        title="When the true black-hole mass is zero",
    )
    axes[0].legend(frameon=False, loc="upper right", fontsize=9)
    for data, ls, color, label in [
        (fixed, "-", sky, "Actual Gaia sky positions"),
        (generated, "--", warm, "New sky positions"),
    ]:
        group = [
            r for r in data if r["method"] == "profiled" and r["scenario"] == "extra"
        ]
        x = np.array([float(r["injected_msun"]) for r in group])
        y = np.array([100 * float(r["detected_fraction"]) for r in group])
        axes[1].plot(x, y, ls, marker="o", color=color, label=label, ms=4)
        axes[1].fill_between(
            x,
            [100 * float(r["low95"]) for r in group],
            [100 * float(r["high95"]) for r in group],
            color=color,
            alpha=0.11,
        )
    axes[1].set(
        xlabel="Injected black-hole mass (solar masses)",
        ylabel="Mocks detecting a black hole (%)",
        title="With Gaia–Hubble excess scatter",
        ylim=(0, 104),
    )
    axes[1].legend(frameon=False, fontsize=9, loc="lower right")
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.18)
        ax.set_axisbelow(True)
    fig.savefig(HERE / "recovery.png", dpi=175)
    plt.close(fig)


def family():
    rows = table("global_df_fits.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.5), layout="constrained")
    for n, color, marker in [("1024", "#bd6945", "s"), ("2048", "#246488", "o")]:
        selected = [r for r in rows if r["draws"] == n]
        fractions = np.unique([float(r["q"]) for r in selected])
        ll = np.array(
            [
                max(float(r["loglike"]) for r in selected if float(r["q"]) == q)
                for q in fractions
            ]
        )
        axes[0].plot(
            100 * fractions,
            2 * (ll.max() - ll),
            color=color,
            marker=marker,
            ms=4,
            markerfacecolor="none" if n == "1024" else color,
            label=f"{int(n):,} integration draws",
        )
    axes[0].set(
        title="Full-catalogue velocity fit",
        xlabel="Black-hole mass / stellar mass (%)",
        ylabel="Twice the log-likelihood loss",
    )
    axes[0].set_yscale("symlog", linthresh=5.0)
    axes[0].set_yticks([0, 2, 5, 10, 25, 50, 100, 200])
    axes[0].yaxis.set_major_formatter(ScalarFormatter())
    axes[0].legend(frameon=False, fontsize=9)
    examples = (
        table("confidence_family.csv")
        + table("confidence_df.csv")
        + table("confidence_df_ellipsoid.csv")
    )
    for accepted, color, marker, label in [
        (False, "#a1a9b0", "x", "Excluded example"),
        (True, "#246488", "o", "Retained example"),
    ]:
        group = [r for r in examples if (r["accepted_95"] == "True") == accepted]
        axes[1].scatter(
            [float(r["stellar_msun"]) / 1000 for r in group],
            [float(r["bh_msun"]) for r in group],
            color=color,
            marker=marker,
            alpha=0.72,
            s=26,
            label=label,
        )
    best = best_full_fit()
    axes[1].scatter(
        [float(best["stellar_msun"]) / 1000],
        [float(best["bh_msun"])],
        color="#b55536",
        marker="*",
        s=115,
        label="Highest full likelihood",
    )
    axes[1].set(
        title="Joint parameter examples tested on held-out stars",
        xlabel="Stellar mass (thousand solar masses)",
        ylabel="Black-hole mass (solar masses)",
    )
    axes[1].legend(frameon=False, fontsize=8)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.18)
        ax.set_axisbelow(True)
    fig.savefig(HERE / "mass_family.png", dpi=175)
    plt.close(fig)


def local_mass_distance():
    """Project the ten-parameter ellipsoid onto distance and total stellar mass."""
    best = best_full_fit()
    with (HERE / "full_df_covariance.json").open() as f:
        local = json.load(f)
    # M_star scales as (angular velocity scale)^2 * angular size * distance^3.
    # The changes of log(distance) and log(mass) are therefore linear functions
    # of the fit coordinates. Exponentiate only when labelling in physical units.
    log_mass = {"log_sky_speed": 2, "log_angular_size": 1, "log_distance": 3}
    names = local["coordinates"]
    projection = np.array(
        [[x == "log_distance" for x in names], [log_mass.get(x, 0) for x in names]]
    )
    projected = projection @ np.array(local["covariance"]) @ projection.T
    angle = np.linspace(0, 2 * np.pi, 361)
    unit_circle = np.array([np.cos(angle), np.sin(angle)])
    offsets = (
        np.linalg.cholesky(projected * local["chi_square_radius_squared"]) @ unit_circle
    )
    centre = np.array([float(best["distance_kpc"]), float(best["stellar_msun"]) / 1000])
    distance, mass = centre[:, None] * np.exp(offsets)

    fig, ax = plt.subplots(figsize=(6.5, 4.0), layout="constrained")
    ax.fill(distance, mass, color="#246488", alpha=0.12)
    ax.plot(distance, mass, color="#246488", label="Projected local ellipsoid")
    for accepted, marker, label in [
        (True, "o", "Retained example"),
        (False, "x", "Excluded example"),
    ]:
        examples = [
            r
            for r in table("confidence_df_ellipsoid.csv")
            if (r["accepted_95"] == "True") == accepted
        ]
        if examples:
            ax.scatter(
                [float(r["distance_kpc"]) for r in examples],
                [float(r["stellar_msun"]) / 1000 for r in examples],
                color="#315167",
                marker=marker,
                label=label,
            )
    ax.scatter(
        *centre,
        marker="*",
        color="#b55536",
        s=110,
        label="Highest full likelihood",
        zorder=5,
    )
    ax.set(
        xlabel="Distance (kpc)",
        ylabel="Stellar mass (thousand solar masses)",
        title="Mass and distance around the best zero-hole model",
    )
    ax.legend(frameon=False, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.18)
    ax.set_axisbelow(True)
    fig.savefig(HERE / "mass_distance.png", dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    recovery()
    family()
    local_mass_distance()
