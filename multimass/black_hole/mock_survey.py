"""Make independent mock central Gaia catalogues with the measured survey design.

The mock has new stellar positions, new stellar velocities and new measurement
noise each time. Only the selection fractions and error templates come from
observations. The velocity fit never receives the simulated depth or membership.
"""

from dataclasses import dataclass
import csv
import json
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.special import expit
from equilibrium import HERE, energy_df, velocity_integrals
from catalogue import DATA
from field_controls import read_controls
from fit_king import G_TO_PM
from models import BRIGHT, FAINT
from refine_king import observations, read

R_EDGES = np.array([0.0, 0.4, 0.8, 1.5])  # arcmin
G_EDGES = np.array([13.0, 17.0, 18.0, 19.0, 19.5])
REFERENCE = next(
    row for row in read("distance_check.csv") if float(row["d_kpc"]) == 4.74
)
DISTANCE = float(REFERENCE["d_kpc"])
HALF_RADIUS = float(REFERENCE["rh_arcmin"])
STELLAR_MASS = float(REFERENCE["mass_msun"])
SPEED = float(REFERENCE["velocity_unit"])
KM_PER_PM = G_TO_PM * DISTANCE
SCENARIOS = {
    "quoted": (0.0, 0.0, 0.0),
    "extra": (1.0, 0.0, 0.0),
    "leakage": (1.0, 0.02, 0.005),
}


def local_velocities(model, j, r, rng):
    """Rejection-sample (radial, polar, azimuthal) velocity from the actual DF."""
    psi = model.potential(r)
    s2, ra = model.s2[j], model.ra[j]
    out = np.empty((len(r), 3))
    todo = np.arange(len(r))
    while len(todo):
        p = psi[todo]
        # A Gaussian proposal is efficient in the envelope. Use a uniform
        # escape-speed ball in the Kepler cusp and in the cold tidal layers.
        ball = (p > 1.4 * model.join) | (p < s2)
        v = rng.normal(size=(len(p), 3))
        unit = v[ball]
        v[ball] = (
            unit
            / np.linalg.norm(unit, axis=1)[:, None]
            * (np.sqrt(2 * p[ball]) * rng.random(ball.sum()) ** (1 / 3))[:, None]
        )
        v[~ball] *= np.sqrt(s2)
        v[~ball, 1:] /= np.sqrt(1 + (r[todo][~ball] / ra) ** 2)[:, None]
        e = np.maximum(p - np.sum(v * v, axis=1) / 2, 0.0)
        f = energy_df(e, model.join, s2, model.power)
        accept = f * np.exp(-e / s2)
        angular = (r[todo][ball] / ra) ** 2 * (v[ball, 1:] ** 2).sum(axis=1) / (2 * s2)
        accept[ball] = (
            f[ball] / energy_df(p[ball], model.join, s2, model.power) * np.exp(-angular)
        )
        keep = rng.random(len(p)) < accept
        out[todo[keep]] = v[keep]
        todo = todo[~keep]
    return out


class ProjectedRing:
    """Sample real 3-D positions whose sky projections fall in one annulus."""

    def __init__(self, model, j, lo, hi):
        self.lo, self.hi = lo, hi
        # At radius r, |cos(inclination)| is uniform from 0 to 1. Only the
        # interval between these two cosines projects into the requested ring.
        r = np.unique(np.r_[np.geomspace(max(lo, model.r[0]), model.r[-1], 2600), hi])
        cos_lo, cos_hi = self.cosines(r)
        rho = velocity_integrals(
            r,
            model.potential(r),
            model.join,
            model.s2,
            model.ra,
            model.A,
            power=model.power,
        )[:, j]
        cdf = cumulative_trapezoid(r * r * rho * (cos_lo - cos_hi), r, initial=0.0)
        self.fraction = 4 * np.pi * cdf[-1] / model.shares[j]
        self.cdf, self.r = cdf / cdf[-1], r

    def cosines(self, r):
        return (
            np.sqrt(np.maximum(1 - (self.lo / r) ** 2, 0.0)),
            np.sqrt(np.maximum(1 - (self.hi / r) ** 2, 0.0)),
        )

    def positions(self, rng, n):
        r = np.interp(rng.random(n), self.cdf, self.r)
        upper, lower = self.cosines(r)
        mu = rng.uniform(lower, upper) * rng.choice([-1.0, 1.0], n)
        return r, r * np.sqrt(1 - mu**2), r * mu


class FixedSightlines:
    """Draw unknown depths for specified sky positions from this group's density."""

    def __init__(self, model, j, R):
        self.R = R
        u = np.arccosh(model.r[-1] / R)[:, None] * np.linspace(0, 1, 321)
        rr = R[:, None] * np.cosh(u)
        rho = velocity_integrals(
            model.r,
            model.potential(model.r),
            model.join,
            model.s2,
            model.ra,
            model.A,
            power=model.power,
        )[:, j]
        density = np.interp(rr, model.r, rho)
        # z=R sinh(u), so the probability per unit u is proportional to rho(r)*r.
        integral = cumulative_trapezoid(density * rr, u, axis=1, initial=0.0)
        self.cdf = integral / integral[:, -1, None]
        self.z = R[:, None] * np.sinh(u)

    def positions(self, rng):
        u = rng.random(len(self.R))
        rows = np.arange(len(u))
        hi = np.clip((self.cdf < u[:, None]).sum(axis=1), 1, self.cdf.shape[1] - 1)
        lo = hi - 1
        t = (u - self.cdf[rows, lo]) / np.maximum(
            self.cdf[rows, hi] - self.cdf[rows, lo], 1e-20
        )
        z = ((1 - t) * self.z[rows, lo] + t * self.z[rows, hi]) * rng.choice(
            [-1.0, 1.0], len(u)
        )
        return np.hypot(self.R, z), self.R, z


@dataclass
class Catalogue:
    R: np.ndarray  # radius on the sky, in stellar half-mass radii
    group: np.ndarray  # bright or faint tracer class
    motion: np.ndarray  # sky radial, sky tangential, LOS, all in km/s
    covariance: np.ndarray  # RR, TT, RT, LOS measurement variance
    extra: np.ndarray  # RR, TT, RT from Gaia-minus-Hubble discrepancies


def sky_covariance(e, n, en, c, s):
    """Rotate an east/north covariance matrix into sky radial/tangential axes."""
    return np.array(
        [
            c * c * e + s * s * n + 2 * c * s * en,
            s * s * e + c * c * n - 2 * c * s * en,
            c * s * (n - e) + (c * c - s * s) * en,
        ]
    )


def speed_measure(x, y, xx, yy, xy):
    """Dimensionless measured speed relative to a 5 km/s width and the PM errors."""
    a, b = 25 + xx, 25 + yy
    return np.log1p((b * x * x + a * y * y - 2 * xy * x * y) / (a * b - xy**2))


class Survey:
    def __init__(self):
        obs = observations()
        self.obs = obs
        stars = obs.s
        self.stars = stars
        self.bulk = json.loads((DATA / "sample.json").read_text())[
            "bulk_pmra_pmdec_rv"
        ][:2]
        self.controls = np.concatenate(read_controls()[0])
        self.pools = {}
        self.recovery = {}
        for row in read("hubble_recovery.csv"):
            if row["reference"] == "HST P>=90" and float(row["match_arcsec"]) == 0.12:
                self.recovery[
                    float(row["r0_arcmin"]), float(row["G0"]), float(row["G1"])
                ] = float(row["fraction"])
        self.extra = np.zeros((len(stars), 2))
        order = np.argsort(stars["source_id"])
        fold = np.zeros(len(stars), int)
        fold[np.random.default_rng(11071).permutation(order)[::2]] = 1
        for row in read("error_calibration.csv"):
            take = (
                (stars["radius_arcmin"] >= float(row["inner"]))
                & (stars["radius_arcmin"] < float(row["outer"]))
                & ((stars["phot_g_mean_mag"] <= 18) == (row["bright"] == "True"))
                & (fold == int(row["applied_fold"]))
            )
            self.extra[take, int(row["axis"] == "pmdec")] = float(row["extra_masyr"])
        for ir, (a, b) in enumerate(zip(R_EDGES[:-1], R_EDGES[1:])):
            for ig, (g, h) in enumerate(zip(G_EDGES[:-1], G_EDGES[1:])):
                keep = (
                    (stars["radius_arcmin"] >= a)
                    & (stars["radius_arcmin"] < b)
                    & (stars["phot_g_mean_mag"] > g)
                    & (stars["phot_g_mean_mag"] <= h)
                )
                self.pools[ir, ig] = np.flatnonzero(keep)
                if not len(self.pools[ir, ig]) or self.recovery[a, g, h] <= 0:
                    raise ValueError(
                        "The mock needs a measured cell with positive recovery"
                    )
        self.rings = {}
        self.fixed_sightlines = {}
        self.radius, self.c, self.s = obs.projection(0.0, 0.0)

    def observed(self, centre=(0.0, 0.0), half_radius=HALF_RADIUS):
        """The same central stars under a chosen centre and assumed physical scale."""
        take = np.sort(np.concatenate(list(self.pools.values())))
        geo = self.obs.geometry([SPEED, half_radius, DISTANCE, 0.0, 0.0, 0.0, *centre])
        radius, c, s = self.obs.projection(*centre)
        xe, xn = KM_PER_PM * self.extra[take].T
        motion = np.array(geo[1:4])[:, take]
        los = np.where(self.obs.rv[take], self.stars["errlos_kms"][take] ** 2, np.nan)
        motion[2, ~np.isfinite(los)] = np.nan
        return Catalogue(
            radius[take] / half_radius,
            self.obs.groups[take],
            motion,
            np.vstack([np.array(geo[4:7])[:, take], los]),
            sky_covariance(xe**2, xn**2, 0.0, c[take], s[take]),
        )

    def set_parent_rates(self, reference):
        """One intrinsic luminosity normalization per magnitude bin for all trial clusters."""
        self.parent_rates = {}
        for ig, (g, h) in enumerate(zip(G_EDGES[:-1], G_EDGES[1:])):
            j = BRIGHT if h <= 18 else FAINT
            detected = 0.0
            counts = 0
            for ir, (a, b) in enumerate(zip(R_EDGES[:-1], R_EDGES[1:])):
                key = (id(reference), ir, j)
                if key not in self.rings:
                    self.rings[key] = ProjectedRing(
                        reference, j, a / HALF_RADIUS, b / HALF_RADIUS
                    )
                detected += self.rings[key].fraction * self.recovery[a, g, h]
                counts += len(self.pools[ir, ig])
            self.parent_rates[ig] = counts / detected

    def draw(
        self,
        model,
        scenario,
        rng,
        fixed=False,
        motion_selection=False,
        whole_cluster=False,
    ):
        if fixed and motion_selection:
            raise ValueError(
                "A forward membership cut requires the pre-selection parent sample"
            )
        if motion_selection and not hasattr(self, "membership"):
            with (HERE / "membership_selection.csv").open() as f:
                self.membership = {
                    (float(r["inner"]), float(r["g0"])): r for r in csv.DictReader(f)
                }
        eta, field_rate, bad_rate = SCENARIOS[scenario]
        rows = []
        for (ir, ig), pool in self.pools.items():
            a, b = R_EDGES[ir : ir + 2]
            g, h = G_EDGES[ig : ig + 2]
            group = BRIGHT if h <= 18 else FAINT
            key = (id(model), ir, group)
            if fixed:
                key = (id(model), ir, ig)
                if key not in self.fixed_sightlines:
                    self.fixed_sightlines[key] = FixedSightlines(
                        model, group, self.radius[pool] / HALF_RADIUS
                    )
                r, R, z = self.fixed_sightlines[key].positions(rng)
            else:
                if key not in self.rings:
                    self.rings[key] = ProjectedRing(
                        model, group, a / HALF_RADIUS, b / HALF_RADIUS
                    )
                recovery = self.recovery[a, g, h]
                # Fix the expected number per observed cell. Both its source
                # population and its survivors fluctuate between catalogues.
                # Splitting a Poisson whole-cluster population into disjoint
                # annuli gives these independent parent counts exactly.
                rate = (
                    self.parent_rates[ig] * self.rings[key].fraction
                    if whole_cluster
                    else len(pool) / recovery
                )
                parents = rng.poisson(rate)
                r, R, z = self.rings[key].positions(rng, parents)
                quality = (
                    float(self.membership[a, g]["quality_fraction"])
                    if motion_selection
                    else recovery
                )
                keep = rng.random(parents) < quality
                r, R, z = r[keep], R[keep], z[keep]
            n = len(r)
            vr, va, vt = local_velocities(model, group, r, rng).T * SPEED
            vr_sky = (R * vr + z * va) / r
            vlos = (z * vr - R * va) / r
            if fixed:
                donor = pool
                c, s = self.c[pool], self.s[pool]
            else:
                angle = rng.uniform(0, 2 * np.pi, n)
                c, s = np.cos(angle), np.sin(angle)
                donor = rng.choice(pool, n)
            template = self.stars[donor]
            e = KM_PER_PM * template["pmra_error"]
            north_err = KM_PER_PM * template["pmdec_error"]
            corr = template["pmra_pmdec_corr"]
            err1, err2 = rng.normal(size=(2, n))
            east = c * vr_sky - s * vt + e * err1
            north = (
                s * vr_sky
                + c * vt
                + north_err * (corr * err1 + np.sqrt(1 - corr**2) * err2)
            )
            xe, xn = KM_PER_PM * self.extra[donor].T
            east += np.sqrt(eta) * xe * rng.normal(size=n)
            north += np.sqrt(eta) * xn * rng.normal(size=n)
            los_err = template["errlos_kms"].copy()
            los_err[~((los_err > 0) & (los_err < 20))] = np.nan
            vlos += los_err * rng.normal(size=n)
            # These are measured field PMs. Applying Gaia noise again would count it twice.
            field = rng.random(n) < field_rate
            if field.any():
                ctrl = self.controls
                ctrl = ctrl[
                    (ctrl["phot_g_mean_mag"] > g) & (ctrl["phot_g_mean_mag"] <= h)
                ]
                interlopers = rng.choice(ctrl, field.sum())
                east[field] = KM_PER_PM * (interlopers["pmra"] - self.bulk[0])
                north[field] = KM_PER_PM * (interlopers["pmdec"] - self.bulk[1])
                vlos[field] = los_err[field] = np.nan
            bad = rng.random(n) < bad_rate
            east[bad] += 0.5 * KM_PER_PM * rng.standard_t(3, bad.sum())
            north[bad] += 0.5 * KM_PER_PM * rng.standard_t(3, bad.sum())
            cov = sky_covariance(e**2, north_err**2, e * north_err * corr, c, s)
            extra = sky_covariance(xe**2, xn**2, 0.0, c, s)
            row = (
                R,
                np.full(n, group),
                np.array([c * east + s * north, -s * east + c * north, vlos]),
                np.vstack([cov, los_err**2]),
                extra,
            )
            if motion_selection:
                selection = self.membership[a, g]
                speed = speed_measure(row[2][0], row[2][1], *cov)
                p = expit(
                    float(selection["intercept"])
                    + float(selection["speed_slope"]) * speed
                )
                keep = rng.random(n) < p
                row = tuple(v[..., keep] for v in row)
            rows.append(row)
        return Catalogue(*(np.concatenate(col, axis=-1) for col in zip(*rows)))
