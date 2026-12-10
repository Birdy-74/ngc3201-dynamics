"""A first check of NGC 3201 with observed kinematics. Run after prepare_observed.py.

The true completeness of a Gaia + membership sample is unknown. Condition on the
observed radii and compare dispersions. Do not reuse the mock spatial selection
function or assign scientific upper limits from this diagnostic.
"""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize, minimize_scalar, brentq

from cluster_model import Distribution, Potential
from download_gaia import HERE, RA, DEC
from prepare_observed import DISTANCE, HALF_LIGHT, correct_perspective
from mock_gaia import Scales

BINS = np.array(
    [0, 0.4, 0.8, 1.5, 2.5, 4, 6, 8.5, 12, 16, 21.15]
)  # arcmin; last edge allows centre shift
CHANNELS = ("R", "T", "los")


def dispersion_nll(mu, sigma, v, error):
    """Negative log likelihood. The variance of a measured velocity is sigma² + error²."""

    def ln_normal(sd):
        return -np.log(sd) - 0.5 * ((v - mu) / sd) ** 2

    cluster = ln_normal(np.hypot(error, sigma)) + np.log(0.98)
    broad = ln_normal(np.hypot(error, 80.0)) + np.log(0.02)
    return -np.logaddexp(cluster, broad).sum()


def dispersion_mle(v, error):
    """A fixed broad component reduces the leverage of binaries and foreground objects."""
    fit = minimize(
        lambda a: dispersion_nll(*a, v, error),
        [np.median(v), 3.0],
        method="L-BFGS-B",
        bounds=[(-25.0, 25.0), (0.01, 50.0)],
    )
    if not fit.success:
        raise RuntimeError(f"Dispersion fit failed: {fit.message}")
    return fit


def fit_dispersion(v, error):
    """Fit one annulus. For the error bars, optimise the mean at every trial dispersion."""
    fit = dispersion_mle(v, error)
    mu, sigma = fit.x

    def profile(s):
        best = minimize_scalar(
            lambda m: dispersion_nll(m, s, v, error), bounds=(-25, 25), method="bounded"
        )
        return best.fun - fit.fun - 0.5

    lo = brentq(profile, 0.001, sigma) if sigma > 0.001 and profile(0.001) > 0 else 0.0
    hi = brentq(profile, sigma, 100.0) if profile(100.0) > 0 else np.nan
    return mu, sigma, lo, hi


def select(stars, threshold=0.9, g_limit=19.5):
    # A configurable exploratory astrometric quality cut. A missing RV never removes a PM.
    return (
        (stars["prob"] >= threshold)
        & (stars["phot_g_mean_mag"] <= g_limit)
        & (stars["ruwe"] < 1.4)
        & (stars["pmra_error"] < 0.20)
        & (stars["pmdec_error"] < 0.20)
    )


def profiles(stars, mask, data):
    rows, radii = [], []
    for j, channel in enumerate(CHANNELS):
        v, err = data[f"v{channel}_kms"], data[f"err{channel}_kms"]
        good = mask & np.isfinite(v) & np.isfinite(err) & (err > 0)
        if channel == "los":
            good &= err < 20
        radius = data["radius_arcmin"]
        for a, b in zip(BINS[:-1], BINS[1:]):
            take = good & (radius >= a) & (radius < b)
            if take.sum() < 12:
                continue
            mu, s, lo, hi = fit_dispersion(v[take], err[take])
            if not np.isfinite(hi):
                continue
            rows.append(
                dict(
                    channel=channel,
                    r_min=a,
                    r_max=b,
                    r_median=np.median(radius[take]),
                    n=int(take.sum()),
                    mean_kms=mu,
                    sigma_kms=s,
                    lo68_kms=lo,
                    hi68_kms=hi,
                )
            )
            radii.append(radius[take])
    return rows, radii


def save_rows(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def score_shape(grid, theory, radius_pc, rows, sample_radii):
    """Average moments within each bin and optimise the common stellar mass."""
    scale = Scales(mass_msun=1e5, radius_pc=radius_pc, distance_kpc=DISTANCE)
    prediction = []
    for row, radii in zip(rows, sample_radii):
        r = radii / (scale.arcsec / 60)
        if r.min() < grid[0] or r.max() > grid[-1]:
            raise ValueError("Increase projection grid range.")
        channel = CHANNELS.index(row["channel"])
        variance = np.interp(np.log(r), np.log(grid), theory[channel])
        prediction.append(scale.kms * np.sqrt(variance.mean()))
    prediction = np.asarray(prediction)
    y = np.array([row["sigma_kms"] for row in rows])
    error = np.array([(row["hi68_kms"] - row["lo68_kms"]) / 2 for row in rows])
    # Minimise sum [(sigma_obs - A*sigma_model)/error]^2 analytically.
    # A is the velocity multiplier, so the required mass multiplier is A².
    A = np.sum(y * prediction / error**2) / np.sum((prediction / error) ** 2)
    Q = np.sum(((y - A * prediction) / error) ** 2)
    return A * A * scale.mass_msun, Q


def scan(profiles_by_selection, output):
    # For a Plummer law the projected half-light radius IS its scale b.
    # The velocities at a fixed dimensionless radius scale as sqrt(G M_star / b).
    # This lets us fit stellar mass for every trial shape with one weighted average.
    grid = np.geomspace(0.00004, 12, 100)  # R/b, including alternative stellar scales
    alphas = np.r_[-0.875, -0.75, -0.5, -0.25, 0.0, 0.25, 0.5, 0.75, 0.875]
    values = (
        [("baseline", 0.0)]
        + [("bh", x) for x in [0.001, 0.003, 0.006, 0.01, 0.02, 0.035, 0.055, 0.08, 0.12]]
        + [("dark", x) for x in [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]]
    )
    selections = dict(profiles_by_selection)
    selections["free_stellar_scale"] = selections["standard"]
    scores = {k: [] for k in selections}
    for kind, mass_fraction in values:
        pot = Potential(**({kind: mass_fraction} if kind != "baseline" else {}))
        for alpha in alphas:
            theory = Distribution(pot, alpha, resolution=88).projected_variances(grid)
            for name, (rows, sample_radii) in selections.items():
                # Average model variances at the actual observed radii in each bin.
                # This avoids the bias of evaluating a steep cusp just at a bin centre.
                scales = (
                    [0.60, 0.75, 0.9, 1.0, 1.15, 1.3, 1.5]
                    if name == "free_stellar_scale"
                    else [1.0]
                )
                for relative_scale in scales:
                    radius_pc = HALF_LIGHT * relative_scale
                    stellar_mass, Q = score_shape(grid, theory, radius_pc, rows, sample_radii)
                    scores[name].append(
                        dict(
                            family=kind,
                            fraction=mass_fraction,
                            alpha=alpha,
                            stellar_msun=stellar_mass,
                            scale_pc=radius_pc,
                            Q=Q,
                            bins=len(rows),
                        )
                    )
    summary = {}
    for name, records in scores.items():
        save_rows(output / f"{name}_model_grid.csv", records)
        summary[name] = {
            kind: min(
                (r for r in records if r["family"] in (kind, "baseline")), key=lambda row: row["Q"]
            )
            for kind in ("baseline", "bh", "dark")
        }
    return summary


def plot(stars, mask, rows, summary, output):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from plot_mock import BLUE, GOLD, TEAL

    fig, ax = plt.subplots(2, 2, figsize=(10.1, 7), constrained_layout=True)
    pos = ax[0, 0]
    pos.scatter(
        stars["east_arcmin"][mask],
        stars["north_arcmin"][mask],
        s=1,
        c=BLUE,
        alpha=0.35,
        rasterized=True,
    )
    rv = (
        mask
        & np.isfinite(stars["vlos_kms"])
        & (stars["errlos_kms"] > 0)
        & (stars["errlos_kms"] < 20)
    )
    pos.scatter(
        stars["east_arcmin"][rv],
        stars["north_arcmin"][rv],
        s=7,
        c=GOLD,
        label=f"{rv.sum()} usable RVs",
    )
    pos.set(
        xlabel="East offset (arcmin)",
        ylabel="North offset (arcmin)",
        aspect="equal",
        title=f"{mask.sum():,} candidate members with good PMs",
    )
    pos.legend(fontsize=8, frameon=False)
    k = Scales(radius_pc=HALF_LIGHT, distance_kpc=DISTANCE).arcsec / 60
    R = np.geomspace(0.06, 21, 85)
    seen = set()
    for family, label, color, ls in [
        ("baseline", "Stars only", BLUE, "-"),
        ("bh", "Best BH grid model", GOLD, "--"),
        ("dark", "Best halo grid model", TEAL, ":"),
    ]:
        b = summary[family]
        key = (b["family"], b["fraction"], b["alpha"])
        if key in seen:
            continue  # the baseline may itself be the best in one or both extended families
        seen.add(key)
        p = Potential(**({b["family"]: b["fraction"]} if b["family"] != "baseline" else {}))
        v = Scales(b["stellar_msun"], HALF_LIGHT, DISTANCE).kms
        model = v * np.sqrt(Distribution(p, b["alpha"], resolution=96).projected_variances(R / k))
        for a, y in zip(ax.flat[1:], model):
            a.plot(R, y, color=color, ls=ls, lw=2, label=label)
    for a, ch, label in zip(
        ax.flat[1:], CHANNELS, ["Sky-radial PM", "Sky-tangential PM", "Line of sight"]
    ):
        for r in rows:
            if r["channel"] != ch:
                continue
            y = r["sigma_kms"]
            a.errorbar(
                r["r_median"],
                y,
                yerr=[[y - r["lo68_kms"]], [r["hi68_kms"] - y]],
                fmt="o",
                color="#282d35",
                ms=4,
                capsize=2,
            )
        a.set(
            xlabel="Projected radius (arcmin)",
            ylabel="Dispersion (km/s)",
            title=label,
            xscale="log",
        )
        a.grid(alpha=0.16)
    ax[0, 1].legend(frameon=False, fontsize=8)
    fig.suptitle("NGC 3201   ·   Gaia DR4 kinematics and spherical models")
    fig.savefig(output / "ngc3201_profiles.png", dpi=155)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE / "observed")
    parser.add_argument("--out", type=Path, default=HERE / "observed_results")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    stars = np.genfromtxt(
        args.data / "members.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"
    )
    data = {k: stars[k] for k in stars.dtype.names}
    # Test sensitivity to a less crowded/cleaner sample and a deliberately offset centre.
    shifted_ra = RA + (8 / 3600) / np.cos(np.deg2rad(DEC))
    shifted, _ = correct_perspective(stars, centre=(shifted_ra, DEC))
    # Change the magnitude and probability cuts separately to identify which matters.
    # Another control adds an illustrative independent PM error floor of 0.03 mas/yr.
    with_floor = dict(data)
    for column in ("errR_kms", "errT_kms"):
        with_floor[column] = np.hypot(data[column], 0.03 * 4.74047 * DISTANCE)
    has_rv = np.isfinite(data["vlos_kms"]) & (data["errlos_kms"] > 0) & (data["errlos_kms"] < 20)
    curves, counts = {}, {}
    for name, mask, d in [
        ("standard", select(stars), data),
        ("secure_only", select(stars, 0.99), data),
        ("bright_only", select(stars, 0.9, 18.0), data),
        ("bright_secure", select(stars, 0.99, 18.0), data),
        ("rv_matched", select(stars) & has_rv, data),
        ("pm_error_floor", select(stars), with_floor),
        ("shifted_8arcsec", select(stars), shifted),
    ]:
        curves[name] = profiles(stars, mask, d)
        save_rows(args.out / f"{name}_profiles.csv", curves[name][0])
        rv = mask & np.isfinite(d["vlos_kms"]) & (d["errlos_kms"] > 0) & (d["errlos_kms"] < 20)
        counts[name] = dict(
            pm=int(mask.sum()),
            rv=int(rv.sum()),
            inside_10arcsec=int((mask & (d["radius_arcmin"] < 1 / 6)).sum()),
        )
    by_sample = scan(curves, args.out)
    summary = dict(
        counts=counts,
        best_grid_models=by_sample,
        projected_half_light_pc=HALF_LIGHT,
        distance_kpc=DISTANCE,
        outermost_radius_in_half_light_radii=21 / (Scales(1e5, HALF_LIGHT, DISTANCE).arcsec / 60),
    )
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    plot(stars, select(stars), curves["standard"][0], by_sample["standard"], args.out)
    from plot_selection import make_plot, plot_matched

    make_plot(stars, args.out)
    plot_matched(curves, args.out)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
