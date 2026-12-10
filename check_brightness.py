"""Can measurement errors and sample sizes produce the observed brightness dependence?

Draw the same single-population equilibrium at the actual radii of the selected
Gaia stars. Give each simulated star its own measured error and brightness.
Compare disjoint bright and faint groups with exactly the same statistic in
observations and simulations. This is a diagnostic conditional on the sample.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from cluster_model import Distribution, Potential
from download_gaia import HERE
from fit_observed import select, dispersion_mle
from mock_gaia import Scales
from prepare_observed import HALF_LIGHT, DISTANCE


def brightness_gap(v, error, bright):
    """Difference of intrinsic sky-radial dispersions, faint minus bright, in km/s."""
    faint_sigma = dispersion_mle(v[~bright], error[~bright]).x[1]
    bright_sigma = dispersion_mle(v[bright], error[bright]).x[1]
    return faint_sigma - bright_sigma


def experiment(data, output, repeats=160, seed=511):
    if repeats < 10:
        raise ValueError("Use at least ten simulated catalogues.")
    stars = np.genfromtxt(
        data / "members.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"
    )
    result = json.loads((output / "summary.json").read_text())
    baseline = result["best_grid_models"]["standard"]["baseline"]
    scales = Scales(baseline["stellar_msun"], HALF_LIGHT, DISTANCE)
    model = Distribution(Potential(), baseline["alpha"], resolution=100)
    rng = np.random.default_rng(seed)
    report = dict(repeats=repeats, seed=seed, baseline=baseline, bins=[])
    simulated = []
    for inner, outer in [(0.4, 0.8), (0.8, 1.5), (1.5, 2.5)]:
        use = select(stars) & (stars["radius_arcmin"] >= inner) & (stars["radius_arcmin"] < outer)
        s = stars[use]
        R = s["radius_arcmin"] * 60 / scales.arcsec
        error = s["errR_kms"]
        bright = s["phot_g_mean_mag"] <= 18
        observed = brightness_gap(s["vR_kms"], error, bright)
        gaps = []
        for _ in range(repeats):
            # Plummer rho(R,z) ∝ (1+R²+z²)^(-5/2), so conditional on R the
            # exact depth is a Student t with 4 d.o.f. and scale sqrt(1+R²)/2.
            z = 0.5 * np.hypot(1, R) * rng.standard_t(4, len(R))
            # Spherical symmetry lets us rotate each star's sky radius onto x.
            # The first Cartesian velocity returned is then the sky-radial PM.
            xyz = np.column_stack((R, np.zeros_like(R), z))
            v = model.draw_velocities(rng, xyz)[:, 0] * scales.kms
            measured = v + rng.normal(0, error)
            gaps.append(brightness_gap(measured, error, bright))
        simulated.append(gaps)
        report["bins"].append(
            dict(
                inner=inner,
                outer=outer,
                bright=int(bright.sum()),
                faint=int((~bright).sum()),
                observed_gap_kms=observed,
                mock_median_kms=float(np.median(gaps)),
                mock_central95_kms=np.quantile(gaps, [0.025, 0.975]).tolist(),
                mock_at_least_observed=int(np.sum(np.array(gaps) >= observed)),
            )
        )
    (output / "brightness_control.json").write_text(json.dumps(report, indent=2) + "\n")
    np.savetxt(
        output / "brightness_control_draws.csv",
        np.transpose(simulated),
        delimiter=",",
        header="R_0p4_0p8,R_0p8_1p5,R_1p5_2p5",
        comments="",
    )
    plot_control(report, output)
    print(json.dumps(report, indent=2))


def plot_control(report, output):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7.5, 3.9), constrained_layout=True)
    for i, row in enumerate(report["bins"]):
        low, high = row["mock_central95_kms"]
        med = row["mock_median_kms"]
        ax.errorbar(
            i - 0.06,
            med,
            yerr=[[med - low], [high - med]],
            fmt="o",
            color="#325b8c",
            capsize=6,
            lw=2,
            label="Single-population simulations, central 95%" if i == 0 else None,
        )
        ax.scatter(
            i + 0.06,
            row["observed_gap_kms"],
            marker="D",
            s=55,
            color="#b05a25",
            label="Observed Gaia DR4" if i == 0 else None,
        )
    ax.set_xticks(
        np.arange(len(report["bins"])), [f"{r['inner']:g}–{r['outer']:g}" for r in report["bins"]]
    )
    ax.set(
        xlabel="Projected radial bin (arcmin)",
        ylabel="Faint minus bright radial PM dispersion (km/s)",
        title="NGC 3201   ·   Do measurement errors explain the difference?",
    )
    ax.axhline(0, color="#858b91", lw=0.7)
    ax.set_xlim(-0.45, len(report["bins"]) - 0.55)
    ax.grid(axis="y", alpha=0.18)
    ax.legend(frameon=False, fontsize=8)
    fig.savefig(output / "brightness_control.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE / "observed")
    parser.add_argument("--out", type=Path, default=HERE / "observed_results")
    parser.add_argument("--repeats", type=int, default=160)
    parser.add_argument("--seed", type=int, default=511)
    args = parser.parse_args()
    experiment(args.data, args.out, args.repeats, args.seed)
