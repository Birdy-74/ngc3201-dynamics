"""Fit the same spherical cluster to disjoint Hubble core and Gaia outer stars.

At each central mass the two surveys share the velocity scale, distance, size
and centre. Hubble reports relative motions, so it has its own zero point.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import numpy as np
from scipy.optimize import minimize
from dynamics import HERE, HOSTS, FRACTIONS, PLUMMER, load_models, solve
from catalogue import write_rows
from global_df import Integrator
from joint_cluster import ClusterData, NAMES, physical_row, coordinates, read_table
from mock_survey import Survey, KM_PER_PM, DISTANCE
from models import FAINT, BRIGHT
from sample import APERTURE, read_core

VARIABLES = [*NAMES, "hst_east", "hst_north", "hst_field_percent", "hst_bad_percent"]
FLOOR_DESIGNS = ("floor", "raw_floor")
BRIDGE = (*FLOOR_DESIGNS, "omit_faint", "bright_gaia")
FLOOR_UNIT = 0.2  # mas/yr, a numerical scale for the fitted variance


@lru_cache(maxsize=1)
def survey():
    return Survey()


@lru_cache(maxsize=1)
def core():
    return read_core()


@lru_cache(maxsize=3)
def host_grid(label):
    return load_models(label)


def model_for(host, kind, q):
    original = host_grid(host)
    if kind == "previous":
        return next(m for m in original if np.isclose(m.q, q))
    if kind not in ("none", "point", "extended", "weak_cusp", "strong_cusp"):
        raise ValueError(kind)
    strength = {"weak_cusp": 0.25, "strong_cusp": 4.0}.get(kind, 1.0)
    scale = PLUMMER if kind == "extended" else 0.0
    return solve(original[0], q, scale, strength)[0]


def gaussian(x, y, xx, yy, xy):
    det = xx * yy - xy * xy
    return -np.log(2 * np.pi) - 0.5 * (
        np.log(det) + (yy * x * x + xx * y * y - 2 * xy * x * y) / det
    )


class Hubble:
    """The same units and layout as ClusterData, with no spectra or perspective term."""

    def __init__(self, h, raw=False, correlation=0.0, split=18.0):
        self.s = h
        self.group = np.where(h["F606W"] <= split, BRIGHT, FAINT)
        self.rv = np.zeros(len(h), bool)
        self.zvar = np.full(len(h), np.nan)
        self.extra = np.zeros((len(h), 2))
        pe, pn, ee, en = (
            ("raw_e", "raw_n", "raw_err_e", "raw_err_n")
            if raw
            else ("pm_e", "pm_n", "err_e", "err_n")
        )
        self.y = np.array([KM_PER_PM * h[pe], KM_PER_PM * h[pn], self.zvar])
        self.evar = (KM_PER_PM * h[ee]) ** 2
        self.nvar = (KM_PER_PM * h[en]) ** 2
        self.en = correlation * np.sqrt(self.evar * self.nvar)

        # Two nuisance populations in measured angular units. The broad one
        # includes ordinary foreground/background stars. The intermediate one
        # protects the fit from occasional poor astrometry or binary motion.
        def tail(width):
            variance = (width * KM_PER_PM) ** 2
            return gaussian(
                *self.y[:2], self.evar + variance, self.nvar + variance, self.en
            )

        self.field = tail(10.0)
        self.bad = tail(0.7)

    def geometry(self, x):
        east = self.s["east_arcsec"] - 10 * x[6]
        north = self.s["north_arcsec"] - 10 * x[7]
        radius = np.maximum(np.hypot(east, north), 1e-6)
        angular = radius / (360 * np.exp(x[1]))
        sky = 10 * np.exp(x[0])
        physical = sky * 5 * np.exp(x[2]) / DISTANCE
        mean = np.array([0.01 * KM_PER_PM * x[10], 0.01 * KM_PER_PM * x[11], 0.0])[
            :, None
        ]
        return mean, angular, east / radius, north / radius, sky, physical

    def mix(self, member, x):
        field, bad = x[12:14] / 100.0
        other = np.logaddexp(np.log(field) + self.field, np.log(bad) + self.bad)
        return np.logaddexp(np.log1p(-field - bad) + member, other)

    def score(self, m, x, integrator=None):
        if integrator is None:
            p = ClusterData.prediction(self, m, x)
            member = gaussian(*(self.y - p.mean)[:2], p.rr, p.nn, p.en)
        else:
            member = integrator.stars(m, x, members_only=True)
        return self.mix(member, x)


class Combined:
    """The Gaia-only comparison uses exactly the previous 12,431 stars."""

    def __init__(self, design):
        self.design = design
        g = survey().stars
        self.hst = None
        if design == "gaia":
            self.gaia = ClusterData(survey())
            return
        h = core()
        # Selection and matching are frozen before any trial centre moves.
        outside = (g["radius_arcmin"] * 60 >= APERTURE) & ~np.isin(
            g["source_id"], h["final_gaia_id"]
        )
        self.gaia = ClusterData(survey(), np.flatnonzero(outside))
        if design == "short_field":
            self.gaia = ClusterData(
                survey(), np.flatnonzero(outside & (g["radius_arcmin"] < 7.5))
            )
        elif design in BRIDGE:
            # Explore the mismatch just beyond the boundary of the HST sample.
            # Choose the ring from the observed residuals and keep it fixed
            # for all candidate masses. This is an exploratory sensitivity test.
            faint = g["phot_g_mean_mag"] > 18
            nearby = faint & (g["radius_arcmin"] < 3.0)
            if design in FLOOR_DESIGNS:
                self.gaia.extra[:] = 0.0
                self.gaia.extra[nearby[self.gaia.indices]] = (
                    KM_PER_PM * FLOOR_UNIT
                ) ** 2
            else:
                omit = faint if design == "bright_gaia" else nearby
                self.gaia = ClusterData(survey(), np.flatnonzero(outside & ~omit))
        elif design == "matched":
            h = h[h["final_gaia_id"] > 0]
        elif design == "precise":
            h = h[np.maximum(h["err_e"], h["err_n"]) < 0.1]
        elif design == "long":
            h = h[h["baseline_yr"] > 6]
        elif design == "omit_inner":
            h = h[h["radius_arcsec"] >= 6]
        elif design not in (
            "both",
            "fixed",
            "raw",
            "rho_minus",
            "rho_plus",
            "brighter_split",
        ):
            raise ValueError(design)
        self.hst = Hubble(
            h,
            raw=design in ("raw", "raw_floor"),
            correlation={"rho_minus": -0.3, "rho_plus": 0.3}.get(design, 0.0),
            split=18.5 if design == "brighter_split" else 18.0,
        )

    def bounds(self, m):
        bounds = self.gaia.bounds(m) + [
            (-10, 10),
            (-10, 10),
            (0.001, 15.0),
            (0.001, 10.0),
        ]
        if self.hst is None:
            bounds[10:] = [(0.0, 0.0)] * 4
        else:
            # The Gaia excess-error calibration ends at 90 arcsec.
            bounds[8] = (0.0, 3.0) if self.design in FLOOR_DESIGNS else (0.0, 0.0)
        if self.design not in ("both", "gaia"):
            bounds[6] = bounds[7] = (0.0, 0.0)
        return np.array(bounds)

    def scores(self, m, x, integrators=None):
        g = self.gaia
        if integrators is None:
            gaia = g.prediction(m, x).score(g.y)
        else:
            gaia = integrators[0].stars(m, x)
        if self.hst is None:
            return gaia
        hst = self.hst.score(m, x, None if integrators is None else integrators[1])
        return np.r_[gaia, hst]

    def integrators(self, power, seed):
        result = [Integrator(self.gaia, power, seed)]
        if self.hst is not None:
            result.append(Integrator(self.hst, power, seed + 197))
        return result

    def optimize(self, m, init):
        bounds = self.bounds(m)

        def objective(x):
            return -self.scores(m, x).sum()

        result = minimize(
            objective,
            np.clip(init, *bounds.T),
            bounds=bounds,
            method="L-BFGS-B",
            options=dict(maxiter=240, eps=1e-5, ftol=5e-13, maxls=40),
        )
        if not result.success:
            raise RuntimeError(result.message)
        return result.x, -result.fun

    def record(self, host, kind, m, x, values):
        params = physical_row(survey(), m, x)
        if self.design in BRIDGE:
            # Slot 8 is now a free additive variance, not the fraction of the
            # Gaia-minus-HST scatter used in the original central Gaia fit.
            params["floor_masyr"] = FLOOR_UNIT * np.sqrt(params.pop("error_share"))
        # An extended mass is separate from the ordinary remnant mass budget.
        mass = params.pop("bh_msun")
        scale = getattr(m, "scale", 0.0) * params["rh_pc"]
        count = len(self.gaia.s)
        return dict(
            sample=self.design,
            host=host,
            kind=kind,
            central_msun=mass,
            plummer_pc=scale,
            gaia_n=count,
            rv_n=int(self.gaia.rv.sum()),
            hst_n=len(values) - count,
            loglike=values.sum(),
            gaia_loglike=values[:count].sum(),
            hst_loglike=values[count:].sum(),
            edge_over_half=m.r[-1],
            **params,
            **dict(zip(VARIABLES, x)),
        )


def start():
    best = max(
        (r for r in read_table("global_df_check.csv") if r["draws"] == "4096"),
        key=lambda r: float(r["loglike"]),
    )
    return np.r_[coordinates(best), 0.0, 0.0, 1.5, 0.5]


def scan(job):
    host, kind, q, designs = job
    m = model_for(host, kind, q)
    rows = []
    for design in designs:
        data = Combined(design)
        x = start()
        initial = [x]
        if q > 0 and design in ("both", "gaia"):
            # Check multiple centres because individual fast stars can generate
            # tiny secondary maxima near their own positions.
            for east, north in [(0.0, 0.0), (1.0, -1.0)]:
                alt = x.copy()
                alt[6:8] = east, north
                initial.append(alt)
        solutions = [data.optimize(m, s) for s in initial]
        x, score = max(solutions, key=lambda pair: pair[1])
        rows.append(data.record(host, kind, m, x, data.scores(m, x)))
    return rows


def jobs(sensitivity, bridge):
    for q in FRACTIONS:
        if bridge:
            for kind in ["point", "extended"] if q else ["none"]:
                yield HOSTS[0], kind, q, BRIDGE if q in (0.0, 0.005) else ["floor"]
        elif sensitivity:
            if q not in (0.0, 0.005):
                continue
            for kind in ["point", "extended"] if q else ["none"]:
                yield (
                    HOSTS[0],
                    kind,
                    q,
                    [
                        "matched",
                        "raw",
                        "long",
                        "precise",
                        "rho_minus",
                        "rho_plus",
                        "brighter_split",
                        "omit_inner",
                        "short_field",
                    ],
                )
            if q:
                for kind in ("weak_cusp", "strong_cusp"):
                    yield HOSTS[0], kind, q, ["fixed"]
        else:
            for host in HOSTS:
                designs = ["both", "gaia", "fixed"] if host == HOSTS[0] else ["both"]
                for kind in ["point", "extended"] if q else ["none"]:
                    yield host, kind, q, designs
            yield HOSTS[0], "previous", q, ["both", "gaia"]


def main(workers, sensitivity, bridge):
    todo = list(jobs(sensitivity, bridge))
    rows = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for idx, result in enumerate(pool.map(scan, todo)):
            rows.extend(result)
            print(
                idx + 1,
                len(todo),
                todo[idx][:3],
                round(result[0]["loglike"], 2),
                flush=True,
            )
    output = (
        "bridge.csv"
        if bridge
        else ("sensitivity.csv" if sensitivity else "moment_fits.csv")
    )
    write_rows(HERE / output, rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--sensitivity", action="store_true")
    mode.add_argument("--bridge", action="store_true")
    args = parser.parse_args()
    main(args.workers, args.sensitivity, args.bridge)
