"""Fit multimass equilibria to individual Gaia measurements, conditional on sky position.

First optimise the geometry, bulk motion and physical scales with projected
velocity moments. Then compare the exact lowered-isothermal velocity DFs,
integrating over depth, missing velocities and correlated measurement errors.
"""

import argparse
import json
import sys

import numpy as np
from scipy.optimize import minimize
from scipy.stats import qmc

from catalogue import HERE, ROOT, DATA, write_rows
from models import library, MASSES, BRIGHT, FAINT
from prepare_observed import RA, DEC, axes_on_sky
from fit_observed import select

sys.path.insert(0, str(ROOT / "individual"))
from individual_fit import Draws, REF, mixed_log, restore_density, rv_mask

GRAVITY = 0.00430091  # pc (km/s)^2 per solar mass
ARC = np.pi / (180 * 3600)
G_TO_PM = 4.74047


class Observations:
    def __init__(self, stars, mass_weights=None):
        self.s = stars
        self.e, self.n, self.l = axes_on_sky(stars["ra"], stars["dec"])
        self.centre = np.array(axes_on_sky(RA, DEC))
        self.esc = self.e @ self.centre.T
        self.nsc = self.n @ self.centre.T
        self.lsc = self.l @ self.centre.T
        self.groups = np.where(stars["phot_g_mean_mag"] <= 18, BRIGHT, FAINT)
        self.weights = (
            np.eye(len(MASSES))[self.groups]
            if mass_weights is None
            else np.asarray(mass_weights)
        )
        if (
            self.weights.shape != (len(stars), len(MASSES))
            or np.any(self.weights < 0)
            or not np.allclose(self.weights.sum(axis=1), 1, atol=1e-10, rtol=0)
        ):
            raise ValueError("Each star needs one normalized set of mass probabilities")
        self.rv = rv_mask(stars)
        self.base = np.array(
            json.loads((DATA / "sample.json").read_text())["bulk_pmra_pmdec_rv"]
        )

    def geometry(self, par):
        # Fit distance and all three bulk components in the original observer
        # frame. At each star subtract the local projection of that 3D vector.
        vunit, h, distance, de, dn, dv, cx, cy = par
        k = G_TO_PM * distance
        bulk = self.base * [k, k, 1.0] + [de, dn, dv]
        s = self.s
        ve = k * s["pmra"] - self.esc @ bulk
        vn = k * s["pmdec"] - self.nsc @ bulk
        vl = s["radial_velocity"] - self.lsc @ bulk
        radius, c, t = self.projection(cx, cy)
        ee, nn = (k * s["pmra_error"]) ** 2, (k * s["pmdec_error"]) ** 2
        en = k * k * s["pmra_error"] * s["pmdec_error"] * s["pmra_pmdec_corr"]
        er = c * c * ee + t * t * nn + 2 * c * t * en
        et = t * t * ee + c * c * nn - 2 * c * t * en
        cov = c * t * (nn - ee) + (c * c - t * t) * en
        return radius, c * ve + t * vn, -t * ve + c * vn, vl, er, et, cov

    def projection(self, cx, cy):
        centre = np.array([cx * ARC, cy * ARC, 1.0])
        centre /= np.linalg.norm(centre)
        x, y = -(self.esc @ centre), -(self.nsc @ centre)
        sin_sep = np.hypot(x, y)
        radius = np.arctan2(sin_sep, self.lsc @ centre) / (60 * ARC)
        c, t = x / np.maximum(sin_sep, 1e-15), y / np.maximum(sin_sep, 1e-15)
        return radius, c, t

    def gaussian_log(self, geo, var):
        _, x, y, z, e, n, cross = geo
        a, b = e + var[0], n + var[1]
        det = a * b - cross**2
        ll = -np.log(2 * np.pi) - 0.5 * (
            np.log(det) + (b * x * x + a * y * y - 2 * cross * x * y) / det
        )
        rv = self.rv
        vlos = (
            self.s["radial_velocity_error"][rv] ** 2
            + np.broadcast_to(var[2], x.shape)[rv]
        )
        ll[rv] -= 0.5 * (np.log(2 * np.pi * vlos) + z[rv] ** 2 / vlos)
        return ll

    def variances(self, m, r):
        var = np.zeros((3, len(r)))
        for j, weights in enumerate(self.weights.T):
            take = weights > 0
            if not take.any():
                continue
            for axis in range(3):
                var[axis, take] += weights[take] * np.interp(
                    r[take], m.r, m.variance[j, axis]
                )
        return var

    def moment_score(self, m, par):
        vunit, h, distance = par[:3]
        geo = self.geometry(par)
        var = vunit**2 * self.variances(m, geo[0] / h)
        core = self.gaussian_log(geo, var)
        tail = self.gaussian_log(geo, np.full(3, 80.0**2))
        # The two observed angular velocities have a distance-dependent Jacobian.
        return np.logaddexp(np.log(0.98) + core, np.log(0.02) + tail).sum() + len(
            core
        ) * 2 * np.log(G_TO_PM * distance)

    def fit_moments(self, m):
        hmin = max(1.5, (max(self.s["radius_arcmin"]) + 0.36) / m.rt)
        bounds = [
            (5, 25),
            (hmin, 12),
            (3.5, 6.5),
            (-8, 8),
            (-8, 8),
            (-8, 8),
            (-15, 15),
            (-15, 15),
        ]
        start = [11, max(4.8, hmin + 0.01), 4.74, 0.0, 0.0, 0.0, 0.0, 0.0]
        opt = minimize(
            lambda p: -self.moment_score(m, p),
            start,
            bounds=bounds,
            method="L-BFGS-B",
            options={"ftol": 1e-11, "maxiter": 240, "maxls": 45, "eps": 0.0001},
        )
        if not opt.success:
            # Piecewise interpolation can put the optimum on a grid knot.
            # Refit without relying on numerical slopes at the knot.
            opt = minimize(
                lambda p: -self.moment_score(m, p),
                opt.x,
                bounds=bounds,
                method="Powell",
                options={"xtol": 1e-4, "ftol": 1e-9},
            )
        if not opt.success:
            raise RuntimeError(str(opt.message))
        return opt.x, -opt.fun

    def blocks(self, par, power, seed):
        # Change variables so Draws integrates depth in units of the candidate
        # half-mass radius. Its velocity integration stays in REF.kms units.
        geo = self.geometry(par)
        s = self.s.copy()
        s["radius_arcmin"] = geo[0] / par[1] * REF.arcsec / 60
        s["vR_kms"], s["vT_kms"], s["vlos_kms"] = geo[1:4]
        s["errR_kms"], s["errT_kms"], s["covRT_kms2"] = (
            np.sqrt(geo[4]),
            np.sqrt(geo[5]),
            geo[6],
        )
        shifts = np.random.default_rng(seed + 1).random((len(s), 4))
        u = qmc.Sobol(4, scramble=True, seed=seed).random_base2(power)
        for i in range(0, len(s), 128):
            take = slice(i, i + 128)
            yield Draws(s[take], u, shifts[take]), self.groups[take]


def density(block, m, j, take, vunit, radial_factor=1.0):
    # For g=1, LIMEPY's energy term is exp(E/s_j²)-1 for E>0.
    ratio = (vunit / REF.kms) ** 2
    r = block.r[take] * radial_factor
    phi = np.interp(r, m.r, m.phi, right=0.0)
    energy = np.maximum(phi - block.kinetic[take] / ratio, 0.0) / m.s2[j]
    l2 = block.L2[take] * radial_factor**2 / ratio
    f = m.A[j] * np.expm1(energy) * np.exp(-l2 / (2 * m.ra[j] ** 2 * m.s2[j]))
    surface = np.interp(block.R[take] * radial_factor, m.r, m.surface[j], right=0.0)
    if np.any(surface <= 0):
        raise ValueError("Model has no tracer density at an observed position")
    integral = (f * block.weight[take]).sum(axis=1) * radial_factor
    return restore_density(integral, block.log_factor[take], surface, ratio)


def star_scores(obs, m, par, scales, power, seed):
    """One observed-data log density per star for each pair of physical scales."""
    start = 0
    for b, groups in obs.blocks(par, power, seed):
        core = np.zeros((len(scales), len(groups)))
        # Sum conditional densities before taking a logarithm when the
        # colour/magnitude estimate leaves a star's mass ambiguous.
        for j, weights in enumerate(obs.weights[start : start + len(groups)].T):
            take = weights > 0
            if not np.any(take):
                continue
            for i, (v, h) in enumerate(scales):
                p = density(b, m, j, take, v, par[1] / h)
                core[i, take] += weights[take] * p
        scores = mixed_log(core, b.log_broad) + 2 * np.log(G_TO_PM * par[2])
        yield scores, groups
        start += len(groups)


def df_scores(obs, m, par, scales, power, seed):
    scores = np.zeros((len(scales), 2))
    for by_star, groups in star_scores(obs, m, par, scales, power, seed):
        for col, j in enumerate((BRIGHT, FAINT)):
            scores[:, col] += by_star[:, groups == j].sum(axis=1)
    return scores


def row(i, m, par, ll):
    v, h, d, de, dn, dv, cx, cy = par
    rh_pc = h * (60 * ARC) * d * 1000
    return dict(
        model=i,
        W0=float(m.w0),
        delta=float(m.delta),
        ra_input=float(m.ra_input),
        velocity_unit=v,
        rh_arcmin=h,
        d_kpc=d,
        delta_e_kms=de,
        delta_n_kms=dn,
        delta_los_kms=dv,
        centre_e_arcsec=cx,
        centre_n_arcsec=cy,
        rh_pc=rh_pc,
        mass_msun=v * v * rh_pc / GRAVITY,
        loglike=ll,
    )


def main(power=7, resume=False):
    s = np.genfromtxt(
        DATA / "members.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"
    )
    obs = Observations(s[select(s)])
    models = library()
    moments, full = [], []
    if resume:
        import csv

        with (HERE / "moment_grid.csv").open() as f:
            moments = list(csv.DictReader(f))
        with (HERE / "df_grid.csv").open() as f:
            full = list(csv.DictReader(f))
        for record in moments:
            model = models[int(record["model"])]
            if any(
                float(record[k]) != v
                for k, v in [
                    ("W0", model.w0),
                    ("delta", model.delta),
                    ("ra_input", model.ra_input),
                ]
            ):
                raise ValueError(
                    "Cannot resume after a model-library change affecting prior rows"
                )
    done = {int(row["model"]) for row in full}
    for i, m in enumerate(models):
        if i in done:
            continue
        par, ll = obs.fit_moments(m)
        moments.append(row(i, m, par, ll))
        tested = [
            (par[0] * v, par[1] * h)
            for v in (0.96, 1.0, 1.04)
            for h in (0.90, 1.0, 1.10)
            if par[1] * h * m.rt > obs.s["radius_arcmin"].max() + 0.36
        ]
        scores = df_scores(obs, m, par, tested, power, 529)
        for (v, h), (bright, faint) in zip(tested, scores):
            trial = par.copy()
            trial[:2] = v, h
            full.append(
                dict(
                    **row(i, m, trial, bright + faint),
                    bright_loglike=bright,
                    faint_loglike=faint,
                )
            )
        write_rows(HERE / "moment_grid.csv", moments)
        write_rows(HERE / "df_grid.csv", full)
        print("Evaluated equilibrium", i + 1, "of", len(models), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--power", type=int, default=7)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    main(args.power, args.resume)
