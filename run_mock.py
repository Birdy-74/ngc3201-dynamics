"""Run the tutor's two experiments. Start here and follow main() in order."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, trapezoid
from scipy.interpolate import RegularGridInterpolator

from cluster_model import Distribution, Potential
from cluster_likelihood import ProjectedLikelihood
from mock_gaia import Scales, make_catalogue, save_catalogue

HERE = Path(__file__).resolve().parent
ALPHA = np.arange(-0.875, 0.876, 0.125)
BH = np.array(
    [
        0,
        0.0005,
        0.001,
        0.002,
        0.0035,
        0.005,
        0.0075,
        0.01,
        0.015,
        0.02,
        0.025,
        0.03,
        0.04,
        0.055,
        0.075,
        0.1,
    ]
)
DARK = np.array(
    [
        0,
        0.025,
        0.05,
        0.075,
        0.10,
        0.15,
        0.20,
        0.25,
        0.30,
        0.35,
        0.40,
        0.45,
        0.50,
        0.55,
        0.60,
        0.65,
        0.75,
    ]
)
TRUE_ALPHA = 0.375


def quantiles(x, density, probabilities):
    cdf = cumulative_trapezoid(density, x, initial=0)
    return np.interp(probabilities, cdf / cdf[-1], x)


def summarise(mass, scores):
    """Flat independent priors on mass fraction and alpha over the stated grid.

    Interpolate log likelihood, then integrate the *likelihood* over anisotropy
    with the correct interval widths. The one-sided 95% limit is its 95th percentile.
    """
    x = np.linspace(mass[0], mass[-1], 1201)
    a = np.linspace(ALPHA[0], ALPHA[-1], 351)
    xx, aa = np.meshgrid(x, a, indexing="ij")
    fine = RegularGridInterpolator((mass, ALPHA), scores)(np.stack((xx, aa), axis=-1))
    density = np.exp(fine - np.max(fine))
    marginal = trapezoid(density, a, axis=1)
    marginal /= trapezoid(marginal, x)
    i, j = np.unravel_index(np.argmax(scores), scores.shape)
    lo, med, hi = quantiles(x, marginal, [0.025, 0.5, 0.975])
    report = dict(
        best_fraction=float(mass[i]),
        best_alpha=float(ALPHA[j]),
        fraction_central95=[float(lo), float(hi)],
        fraction_median=float(med),
        fraction_upper95=float(quantiles(x, marginal, [0.95])[0]),
        alpha_central95=quantiles(a, trapezoid(density, x, axis=0), [0.025, 0.975]).tolist(),
        twice_delta_loglike_vs_no_extra_mass=float(2 * (scores.max() - scores[0].max())),
    )
    return report, np.column_stack((x, marginal))


def run_branch(kind, mass, evaluators, resolution, directory):
    """Fit one type of extra mass at a time. All columns change the DF at fixed rho."""
    grids = {name: np.empty((len(mass), len(ALPHA))) for name in evaluators}
    for i, fraction in enumerate(mass):
        p = Potential(**{kind: fraction})
        for j, alpha in enumerate(ALPHA):
            model = Distribution(p, alpha, resolution=resolution)
            for name, loglike in evaluators.items():
                grids[name][i, j] = loglike(model)
        print(f"{kind}: completed fraction {fraction:g}", flush=True)
    rows = {}
    for name, grid in grids.items():
        prefix = directory / f"{name}_{kind}"
        xx, aa = np.meshgrid(mass, ALPHA, indexing="ij")
        np.savetxt(
            str(prefix) + "_grid.csv",
            np.c_[xx.ravel(), aa.ravel(), grid.ravel()],
            delimiter=",",
            header="mass_fraction,alpha,log_likelihood",
            comments="",
        )
        rows[name], posterior = summarise(mass, grid)
        np.savetxt(
            str(prefix) + "_posterior.csv",
            posterior,
            delimiter=",",
            header="mass_fraction,posterior_density",
            comments="",
        )
    return rows, grids["null"][0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stars", type=int, default=1200, help="Stars in each independent mock.")
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument(
        "--power", type=int, default=9, help="Use 2**power integration points per star."
    )
    parser.add_argument(
        "--resolution", type=int, default=96, help="Energy grid density for each inversion."
    )
    parser.add_argument("--quadrature-seed", type=int, default=701)
    parser.add_argument(
        "--null-only", action="store_true", help="Skip injected-mass and shifted-centre controls."
    )
    parser.add_argument("--out", type=Path, default=HERE / "mock_results")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    # Step 1. Generate observations from known equilibria. Never pass truth to the likelihood.
    truth = {"null": Potential()}
    if not args.null_only:
        truth.update(bh_injected=Potential(bh=0.025), dark_injected=Potential(dark=0.35))
    samples, likelihoods, counts = {}, {}, {}
    for i, (name, p) in enumerate(truth.items()):
        model = Distribution(p, TRUE_ALPHA, resolution=max(args.resolution, 160))
        samples[name] = make_catalogue(model, args.stars, args.seed + i)
        save_catalogue(args.out / f"{name}_stars.csv", samples[name])
        likelihoods[name] = ProjectedLikelihood(
            samples[name], power=args.power, seed=args.quadrature_seed
        )
        counts[name] = int(np.isfinite(samples[name]["rv_kms"]).sum())
    if not args.null_only:
        likelihoods["shifted_centre"] = ProjectedLikelihood(
            samples["null"], centre=(0.06, 0), power=args.power, seed=args.quadrature_seed
        )
    # Step 2. Evaluate the same stars under alternative strengths of gravity and anisotropy.
    results = dict(
        stars=args.stars,
        seed=args.seed,
        power=args.power,
        quadrature_seed=args.quadrature_seed,
        resolution=args.resolution,
        true_alpha=TRUE_ALPHA,
        measured_rv=counts,
        solar_masses=Scales().mass_msun,
        centre_shift_b=0.06 if not args.null_only else None,
    )
    for kind, mass in [("bh", BH), ("dark", DARK)]:
        names = (
            ["null"]
            if args.null_only
            else (
                ["null", "bh_injected", "shifted_centre"]
                if kind == "bh"
                else ["null", "dark_injected"]
            )
        )
        results[kind], baseline = run_branch(
            kind, mass, {n: likelihoods[n] for n in names}, args.resolution, args.out
        )
    # Step 3. Isolate the effect of anisotropy at fixed luminous density and no extra mass.
    a = np.linspace(ALPHA[0], ALPHA[-1], 1501)
    density = np.exp(np.interp(a, ALPHA, baseline - baseline.max()))
    results["alpha_at_zero_mass"] = dict(
        best=float(ALPHA[np.argmax(baseline)]),
        central95=quantiles(a, density, [0.025, 0.975]).tolist(),
    )
    (args.out / "summary.json").write_text(json.dumps(results, indent=2) + "\n")
    from plot_mock import plot_results

    plot_results(args.out)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
