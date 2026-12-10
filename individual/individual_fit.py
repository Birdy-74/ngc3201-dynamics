"""Fit individual velocities conditional on the observed sky position of each star.

Start with conditional_scores(), then read Draws. All input velocities and their
errors are in km/s. Missing line-of-sight velocities remain missing.
"""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from cluster_model import Distribution, Potential
from cluster_likelihood import _depth_proposal, _velocity_proposal
from fit_observed import select
from mock_gaia import Scales
from prepare_observed import DISTANCE, HALF_LIGHT

REF = Scales(160000.0, HALF_LIGHT, DISTANCE)
ALPHAS = [-0.875, -0.5, 0.0, 0.25, 0.5, 0.75, 0.875]
MASSES = np.arange(80000.0, 240001.0, 10000.0)
SHAPES = (
    [("stars", 0.0)]
    + [("bh", v) for v in [0.003, 0.01, 0.02, 0.035, 0.055, 0.08, 0.12]]
    + [("dark", v) for v in [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.65, 0.8]]
)
THRESHOLDS = [0.5, 0.9, 0.99]


def load_stars(data):
    """Use the same quality cuts, bulk motion and distance as the ring fits."""
    stars = np.genfromtxt(data, delimiter=",", names=True, dtype=None, encoding="utf-8")
    return stars[select(stars, threshold=0.5)]


def masks(stars):
    return {
        f"{group}_{p:.2f}": (sub & (stars["prob"] >= p))
        for group, sub in [
            ("bright", stars["phot_g_mean_mag"] <= 18),
            ("faint", stars["phot_g_mean_mag"] > 18),
        ]
        for p in THRESHOLDS
    }


def rv_mask(s):
    return np.isfinite(s["vlos_kms"]) & (s["errlos_kms"] > 0) & (s["errlos_kms"] < 20)


class Draws:
    """Common integration points for all candidate models in one block of stars."""

    def __init__(self, s, unit, shifts):
        self.R = s["radius_arcmin"] * 60 / REF.arcsec
        u = np.clip((unit[None, :, :] + shifts[:, None, :]) % 1.0, 1e-12, 1 - 1e-12)
        z, depth_density = _depth_proposal(u[:, :, 0], self.R)
        # By spherical symmetry rotate each star onto the positive projected x axis.
        # x velocity is now sky-radial, y tangential. Rotate the errors as well
        # (prepare_observed already did this, including the off-diagonal covariance).
        use_rv = rv_mask(s)
        k = REF.kms / REF.masyr
        c = dict(
            pm_e_masyr=s["vR_kms"] / k,
            pm_n_masyr=s["vT_kms"] / k,
            err_e_masyr=s["errR_kms"] / k,
            err_n_masyr=s["errT_kms"] / k,
            pm_corr=s["covRT_kms2"] / (s["errR_kms"] * s["errT_kms"]),
            rv_kms=np.where(use_rv, s["vlos_kms"], np.nan),
            err_rv_kms=np.where(use_rv, s["errlos_kms"], np.nan),
        )
        width2 = 0.30 / np.hypot(1, self.R) + 0.012 / (self.R + 0.035)
        v, log_evidence = _velocity_proposal(c, REF, width2, ndtri(u[:, :, 1:]))
        vx, vy, vz = v.transpose(2, 0, 1)
        self.r = np.hypot(self.R[:, None], z)
        self.kinetic = (vx**2 + vy**2 + vz**2) / 2
        self.L2 = (self.r * vy) ** 2 + (z * vx - self.R[:, None] * vz) ** 2
        log_prior = -1.5 * np.log(2 * np.pi * width2[:, None]) - self.kinetic / width2[:, None]
        # Combine cancelling terms in logs before exponentiating. A high-velocity
        # RV outlier can otherwise produce infinity times zero in a bound model.
        log_w = (
            log_evidence[:, None]
            - np.log(depth_density)
            - log_prior
            - np.log(len(unit))
            - (2 + use_rv.astype(int))[:, None] * np.log(REF.kms)
        )
        self.log_factor = log_w.max(axis=1)
        self.weight = np.exp(log_w - self.log_factor[:, None])
        # A small, fixed broad velocity distribution protects the mass estimate
        # from a bad measurement or interloper. Convolve its 80 km/s width with
        # exactly the same PM covariance and any observed RV error.
        e = 80**2 + s["errR_kms"] ** 2
        n = 80**2 + s["errT_kms"] ** 2
        h = s["covRT_kms2"]
        det = e * n - h * h
        x, y = s["vR_kms"], s["vT_kms"]
        self.log_broad = -np.log(2 * np.pi) - 0.5 * (
            np.log(det) + (n * x * x - 2 * h * x * y + e * y * y) / det
        )
        var = 80**2 + s["errlos_kms"][use_rv] ** 2
        self.log_broad[use_rv] -= 0.5 * (np.log(2 * np.pi * var) + s["vlos_kms"][use_rv] ** 2 / var)


def conditional_scores(block, model, mass, psi=None, surface=None):
    """Return the conditional velocity density (without the broad component).

    Integrate f(E,L) over depth and true velocity, then divide by the model's
    projected stellar density at that same radius. The unknown spatial detection
    probability cancels. Dependence of selection on velocity does not cancel.
    """
    p = model.potential
    if psi is None:
        psi = p.psi(block.r)
    if surface is None:
        surface = p.surface(block.R)
    ratio = mass / REF.mass_msun  # squared velocity unit relative to the reference
    f = model.phase_density(psi - block.kinetic / ratio, block.L2 / ratio)
    return restore_density(np.sum(f * block.weight, axis=1), block.log_factor, surface, ratio)


def restore_density(weighted_f, log_factor, surface, ratio):
    density = np.zeros_like(weighted_f)
    keep = weighted_f > 0
    density[keep] = np.exp(
        np.log(weighted_f[keep]) + log_factor[keep] - np.log(surface[keep]) - 1.5 * np.log(ratio)
    )
    return density


def mixed_log(density, log_broad, outliers=0.02):
    with np.errstate(divide="ignore"):
        return np.logaddexp(np.log1p(-outliers) + np.log(density), np.log(outliers) + log_broad)


def table_scores(block, models, mass, psi, surface):
    """Fast equivalent of conditional_scores for several orbital shapes.

    Precompute g on a fine, evenly spaced log-energy table. Each trial mass
    changes the binding energies. At that mass all orbital shapes share the
    same table indices, angular momenta and velocity-error integration weights.
    """
    ratio = mass / REF.mass_msun
    energy = psi - block.kinetic / ratio
    valid = energy > 0
    eps = np.maximum(energy, 1e-20)
    t = (np.log(eps) + 46.051701859880914) * 256
    idx = np.floor(t).astype(np.int32)
    np.clip(idx, 0, len(models[0][1]) - 2, out=idx)
    frac = np.clip(t - idx, 0, 1)
    angular = np.log1p(block.L2 / (2 * ratio * eps))
    base = block.weight * valid
    for alpha, g in models:
        interpolated = g[idx] + (g[idx + 1] - g[idx]) * frac
        summed = np.sum(base * interpolated * np.exp(-alpha * angular), axis=1)
        yield alpha, restore_density(summed, block.log_factor, surface, ratio)


def run(args):
    stars = load_stars(args.data)
    groups = masks(stars)
    unit = qmc.Sobol(4, scramble=True, seed=args.seed).random_base2(args.power)
    shifts = np.random.default_rng(args.seed + 1).random((len(stars), 4))
    args.out.mkdir(parents=True, exist_ok=True)
    counts = {k: dict(pm=int(v.sum()), rv=int(rv_mask(stars)[v].sum())) for k, v in groups.items()}
    (args.out / "counts.json").write_text(json.dumps(counts, indent=2))
    (args.out / "settings.json").write_text(
        json.dumps(
            dict(
                power=args.power,
                seed=args.seed,
                selection="positions fixed; no count likelihood",
                reference_mass=REF.mass_msun,
                primary_outlier_fraction=0.02,
                shortlist=args.shortlist.name if args.shortlist else None,
            ),
            indent=2,
        )
    )
    # Work in blocks so a higher integration resolution needn't allocate the
    # entire sky catalogue times all integration points at once.
    slices = [slice(i, min(i + args.block, len(stars))) for i in range(0, len(stars), args.block)]
    # Cache compact blocks at moderate resolutions only.
    blocks = [Draws(stars[i], unit, shifts[i]) for i in slices] if args.power <= 8 else None
    active = None
    if args.shortlist:
        with args.shortlist.open() as f:
            active = {
                (r["family"], float(r["fraction"]), float(r["alpha"]), float(r["mass"]))
                for r in csv.DictReader(f)
            }
    controls = {}
    if active is not None:
        for group in ("bright", "faint"):
            primary = groups[group + "_0.90"]
            controls[group + "_outliers005"] = (primary, 0.005)
            controls[group + "_outliers05"] = (primary, 0.05)
            controls[group + "_inner12"] = (primary & (stars["radius_arcmin"] <= 12), 0.02)
    names = [*groups, *controls]
    with (args.out / "grid.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["family", "fraction", "alpha", "mass", *names])
        for kind, fraction in (
            SHAPES if active is None else sorted({(k, q) for k, q, a, m in active})
        ):
            p = Potential(**({kind: fraction} if kind != "stars" else {}))
            params = (
                {(a, m) for a in ALPHAS for m in MASSES}
                if active is None
                else {(a, m) for k, q, a, m in active if k == kind and q == fraction}
            )
            if not params:
                continue
            log_energy = -46.051701859880914 + np.arange(16000) / 256
            models = [
                (a, Distribution(p, a, resolution=100).g(np.exp(log_energy)))
                for a in sorted({a for a, m in params})
            ]
            scores = {k: np.zeros(len(names)) for k in params}
            for b, i in enumerate(slices):
                block = blocks[b] if blocks is not None else Draws(stars[i], unit, shifts[i])
                psi = p.psi(block.r)
                surface = p.surface(block.R)
                for mass in sorted({m for a, m in params}):
                    needed = [model for model in models if (model[0], mass) in params]
                    for alpha, density in table_scores(block, needed, mass, psi, surface):
                        logs = mixed_log(density, block.log_broad)
                        if not np.isfinite(logs).all():
                            raise ArithmeticError("Non-finite stellar likelihood")
                        values = [logs[v[i]].sum() for v in groups.values()]
                        if controls:
                            other = {
                                0.02: logs,
                                0.005: mixed_log(density, block.log_broad, 0.005),
                                0.05: mixed_log(density, block.log_broad, 0.05),
                            }
                            values.extend(other[prob][v[i]].sum() for v, prob in controls.values())
                        scores[alpha, mass] += values
            for (a, m), values in sorted(scores.items()):
                writer.writerow([kind, fraction, a, m, *values])
            out.flush()
            print(kind, fraction, len(params), "models", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE.parent / "observed/members.csv")
    parser.add_argument("--out", type=Path, default=HERE / "results")
    parser.add_argument("--power", type=int, default=8)
    parser.add_argument("--seed", type=int, default=179)
    parser.add_argument("--block", type=int, default=256)
    parser.add_argument("--shortlist", type=Path)
    run(parser.parse_args())
