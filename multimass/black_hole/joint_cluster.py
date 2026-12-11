"""Fit cluster structure, bulk motion, central noise and population together.

All models predict measurements in the SAME observer frame. This permits
direct likelihood comparisons when distance, bulk velocity and centre change.
The fast likelihood uses each equilibrium's projected second moments.
"""

import csv
from dataclasses import dataclass
import numpy as np
from scipy.optimize import minimize
from equilibrium import FAMILIES, HERE, load_models
from catalogue import write_rows
from refine_king import read
from fit_king import G_TO_PM, GRAVITY
from mock_survey import DISTANCE, KM_PER_PM, Survey

NAMES = [
    "log_sky_speed",
    "log_angular_size",
    "log_distance",
    "east_motion",
    "north_motion",
    "radial_velocity",
    "centre_east",
    "centre_north",
    "noise_share",
    "outlier_percent",
]
START = np.array([0.0, 0.0, np.log(5.2 / 5.0), 0.0, 0.0, 0.0, 0.0, 0.0, 0.65, 0.8])


def read_table(name):
    with (HERE / name).open() as f:
        return list(csv.DictReader(f))


def coordinates(row):
    return np.array([float(row[k]) for k in NAMES])


@dataclass
class Prediction:
    mean: np.ndarray  # three observed velocity components, relative to reference bulk
    rr: np.ndarray  # east and north measured variances and their covariance
    nn: np.ndarray
    en: np.ndarray
    los: np.ndarray
    broad: tuple
    outliers: float
    rv: np.ndarray

    def score(self, y):
        """Stored geometry lets many independently simulated velocities reuse one fit."""
        e, n, z = y - self.mean

        def gaussian(rr, nn, en, los):
            det = rr * nn - en**2
            ll = -np.log(2 * np.pi) - 0.5 * (
                np.log(det) + (nn * e * e + rr * n * n - 2 * en * e * n) / det
            )
            v = los[self.rv]
            ll[self.rv] -= 0.5 * (np.log(2 * np.pi * v) + z[self.rv] ** 2 / v)
            return ll

        member = gaussian(self.rr, self.nn, self.en, self.los)
        tail = gaussian(*self.broad)
        return np.logaddexp(
            np.log1p(-self.outliers) + member, np.log(self.outliers) + tail
        )


class ClusterData:
    def __init__(self, survey, indices=None):
        if indices is None:
            indices = np.arange(len(survey.stars))
        self.indices = indices
        obs = survey.obs
        self.s = survey.stars[indices]
        self.e, self.n, self.l = (axis[indices] for axis in (obs.esc, obs.nsc, obs.lsc))
        self.base = obs.base
        self.group = obs.groups[indices]
        self.rv = obs.rv[indices]
        self.extra = (KM_PER_PM * survey.extra[indices]) ** 2
        self.evar = (KM_PER_PM * self.s["pmra_error"]) ** 2
        self.nvar = (KM_PER_PM * self.s["pmdec_error"]) ** 2
        self.en = (
            KM_PER_PM**2
            * self.s["pmra_error"]
            * self.s["pmdec_error"]
            * self.s["pmra_pmdec_corr"]
        )
        self.zvar = np.where(self.rv, self.s["errlos_kms"] ** 2, np.nan)
        reference = self.base * [KM_PER_PM, KM_PER_PM, 1.0]
        self.ref_projection = np.array(
            [axis @ reference for axis in (self.e, self.n, self.l)]
        )
        self.y = (
            np.array(
                [
                    KM_PER_PM * self.s["pmra"],
                    KM_PER_PM * self.s["pmdec"],
                    np.where(self.rv, self.s["radial_velocity"], np.nan),
                ]
            )
            - self.ref_projection
        )

    def geometry(self, x):
        sky = 10 * np.exp(x[0])
        size = 6 * np.exp(x[1])
        distance = 5 * np.exp(x[2])
        physical = sky * distance / DISTANCE
        systemic = self.base + np.array([0.1 * x[3], 0.1 * x[4], x[5]])
        bulk = systemic * [G_TO_PM * distance, G_TO_PM * distance, 1.0]
        mean = (
            np.array(
                [
                    self.e @ bulk * DISTANCE / distance,
                    self.n @ bulk * DISTANCE / distance,
                    self.l @ bulk,
                ]
            )
            - self.ref_projection
        )
        centre = np.r_[np.radians(10 * x[6:8] / 3600), 1.0]
        centre /= np.linalg.norm(centre)
        east, north = -(self.e @ centre), -(self.n @ centre)
        ss = np.hypot(east, north)
        radius = np.rad2deg(np.arctan2(ss, self.l @ centre)) * 60 / size
        return (
            mean,
            radius,
            east / np.maximum(ss, 1e-20),
            north / np.maximum(ss, 1e-20),
            sky,
            physical,
        )

    def prediction(self, m, x):
        mean, R, c, s, sky, physical = self.geometry(x)
        # The archive is equally spaced in log radius. Interpolate every star
        # and velocity component once. Each star uses its own mass group.
        t = np.clip(
            np.log(np.maximum(R, m.r[0]) / m.r[0])
            * (len(m.r) - 1)
            / np.log(m.r[-1] / m.r[0]),
            0,
            len(m.r) - 1,
        )
        i = np.minimum(t.astype(int), len(m.r) - 2)
        frac = t - i
        low = m.variance[self.group, :, i]
        high = m.variance[self.group, :, i + 1]
        vr, vt, vl = (low + (high - low) * frac[:, None]).T
        ee = self.evar + x[8] * self.extra[:, 0]
        nn = self.nvar + x[8] * self.extra[:, 1]
        broad = (
            ee + (80 * sky / physical) ** 2,
            nn + (80 * sky / physical) ** 2,
            self.en,
            self.zvar + 80**2,
        )
        return Prediction(
            mean,
            ee + sky**2 * (c * c * vr + s * s * vt),
            nn + sky**2 * (s * s * vr + c * c * vt),
            self.en + sky**2 * c * s * (vr - vt),
            self.zvar + physical**2 * vl,
            broad,
            0.01 * x[9],
            self.rv,
        )

    def bounds(self, m):
        min_size = max(1.5, (self.s["radius_arcmin"].max() + 0.72) / m.r[-1])
        return [
            (np.log(0.42), np.log(2.2)),
            (np.log(min_size / 6), np.log(18 / 6)),
            (np.log(3.2 / 5), np.log(7.5 / 5)),
            (-3, 3),
            (-3, 3),
            (-10, 10),
            (-3, 3),
            (-3, 3),
            (0, 1),
            (0.001, 8),
        ]

    def optimize(self, m, start):
        bounds = self.bounds(m)
        init = np.clip(start, *np.array(bounds).T)

        def neg(x):
            return -self.prediction(m, x).score(self.y).sum()

        result = minimize(
            neg,
            init,
            method="L-BFGS-B",
            bounds=bounds,
            options=dict(eps=1e-5, maxiter=220, ftol=3e-13, maxls=40),
        )
        if not result.success:
            result = minimize(
                neg,
                result.x,
                method="Powell",
                bounds=bounds,
                options=dict(xtol=1e-5, ftol=2e-11, maxiter=180),
            )
        if not result.success or not np.isfinite(result.fun):
            raise RuntimeError(str(result.message))
        return result.x, -result.fun


def physical_row(survey, m, x):
    d = 5 * np.exp(x[2])
    vunit = 10 * np.exp(x[0]) * d / DISTANCE
    size = 6 * np.exp(x[1])
    rh_pc = np.radians(size / 60) * d * 1000
    mstar = vunit**2 * rh_pc / GRAVITY
    bulk = survey.obs.base + np.r_[x[3:5] * 0.1, x[5]]
    return dict(
        q=round(float(m.q), 6),
        low_mass_share=m.shares[0],
        remnant_share=m.shares[-1],
        stellar_msun=mstar,
        bh_msun=mstar * m.q,
        distance_kpc=d,
        rh_pc=rh_pc,
        size_arcmin=size,
        speed_kms=vunit,
        pm_e_masyr=bulk[0],
        pm_n_masyr=bulk[1],
        systemic_rv_kms=bulk[2],
        centre_e_arcsec=10 * x[6],
        centre_n_arcsec=10 * x[7],
        error_share=x[8],
        outlier_fraction=x[9] / 100,
    )


def split_stars(survey):
    # The training half supplies a fixed comparator for the confidence calculation.
    # The division uses only source IDs and a fixed random seed.
    order = np.argsort(survey.stars["source_id"])
    ids = np.random.default_rng(11071).permutation(order)
    return np.sort(ids[1::2]), np.sort(ids[::2])


def training_error_map(survey):
    # Applied-fold 1 was calibrated only on fold 0. Use that calibration for
    # BOTH parts in the holdout experiment, so training never reads test velocities.
    s = survey.stars
    survey.extra[:] = 0.0
    for row in read("error_calibration.csv"):
        if row["applied_fold"] != "1":
            continue
        cell = (
            ((s["phot_g_mean_mag"] <= 18) == (row["bright"] == "True"))
            & (s["radius_arcmin"] >= float(row["inner"]))
            & (s["radius_arcmin"] < float(row["outer"]))
        )
        survey.extra[cell, int(row["axis"] == "pmdec")] = float(row["extra_masyr"])


def run(parts=("all", "training")):
    survey = Survey()
    train, _ = split_stars(survey)
    for part, idx in [("all", None), ("training", train)]:
        if part not in parts:
            continue
        if part == "training":
            training_error_map(survey)
        rows = []
        data = ClusterData(survey, idx)
        # Pick the holdout comparator exclusively from training-star velocities.
        # A small prespecified shortlist keeps training independent and inexpensive.
        for label, *_ in FAMILIES:
            if part == "training" and label not in (
                "baseline",
                "higher_remnants",
                "other_shape",
            ):
                continue
            start = START.copy()
            for k, m in enumerate(load_models(label)):
                if part == "training" and k not in (0, 2, 3, 5):
                    continue
                x, ll = data.optimize(m, start)
                # The core of a point-mass model can favour a different centre.
                # Re-start on the other side of the published centre at nonzero q.
                if m.q:
                    second = x.copy()
                    second[6:8] = -x[6:8]
                    alt, alt_ll = data.optimize(m, second)
                    if alt_ll > ll:
                        x, ll = alt, alt_ll
                start = x
                rows.append(
                    dict(
                        sample=part,
                        family=label,
                        model=k,
                        n=len(data.s),
                        loglike=ll,
                        **physical_row(survey, m, x),
                        **dict(zip(NAMES, x)),
                    )
                )
            path = (
                "joint_cluster_fits.csv" if part == "all" else "training_reference.csv"
            )
            write_rows(HERE / path, rows)
            print(part, label, flush=True)


if __name__ == "__main__":
    import sys

    run(sys.argv[1:] or ("all", "training"))
