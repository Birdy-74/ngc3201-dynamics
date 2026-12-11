"""Invert a simulation-calibrated test for a whole physical parameter vector.

Fit one velocity predictor on training stars. On separate stars compare its score
to the candidate being tested. Calibrate that difference by simulating the
candidate's actual stellar distribution at the held-out positions. This works
with a non-Gaussian DF, fitted parameters on a boundary and disconnected families.
"""

import argparse
import json
import numpy as np
from scipy.stats import chi2
from equilibrium import HERE, FAMILIES, load_models
from catalogue import write_rows
from joint_cluster import (
    ClusterData,
    NAMES,
    coordinates,
    physical_row,
    read_table,
    split_stars,
    training_error_map,
)
from mock_survey import Survey, FixedSightlines, local_velocities, KM_PER_PM
from global_df import Integrator


class Replicas:
    def __init__(self, survey, data, model, x):
        self.data, self.model, self.x = data, model, x
        self.mean, R, self.c, self.s, self.sky, self.physical = data.geometry(x)
        if np.any(R >= model.r[-1]):
            raise ValueError("Candidate ends inside the held-out field")
        self.directions = []
        for j in np.unique(data.group):
            mask = data.group == j
            self.directions.append((j, mask, FixedSightlines(model, j, R[mask])))
        ee = data.evar + x[8] * data.extra[:, 0]
        nn = data.nvar + x[8] * data.extra[:, 1]
        self.e = np.sqrt(ee)
        self.coeff = data.en / self.e
        self.n = np.sqrt(nn - self.coeff**2)
        self.rv_err = np.sqrt(data.zvar)
        # The alternatives share the same member velocities. In one, contaminants
        # have the fitted broad distribution. In the other, their PMs are measured
        # Gaia control-field PMs and a few catalogue motions have large errors.
        ctrl = survey.controls
        self.fields = []
        bins = [-np.inf, 16, 18, 19, 19.5]
        for lo, hi in zip(bins[:-1], bins[1:]):
            match = (ctrl["phot_g_mean_mag"] > lo) & (ctrl["phot_g_mean_mag"] <= hi)
            rv = match & np.isfinite(ctrl["radial_velocity"])
            if not rv.any():
                rv = np.isfinite(ctrl["radial_velocity"])
            self.fields.append(
                (
                    (data.s["phot_g_mean_mag"] > lo)
                    & (data.s["phot_g_mean_mag"] <= hi),
                    ctrl[match],
                    ctrl[rv],
                )
            )

    def draw(self, rng):
        d = self.data
        v = np.empty((3, len(d.s)))
        for j, mask, sight in self.directions:
            r, R, z = sight.positions(rng)
            vr, va, vt = local_velocities(self.model, j, r, rng).T
            along = (R * vr + z * va) / r
            c, s = self.c[mask], self.s[mask]
            v[:, mask] = [
                self.sky * (c * along - s * vt),
                self.sky * (s * along + c * vt),
                self.physical * (z * vr - R * va) / r,
            ]
        field = rng.random(len(d.s)) < 0.01 * self.x[9]
        v[:, field] = (
            rng.normal(size=(3, field.sum()))
            * np.array(
                [80 * self.sky / self.physical, 80 * self.sky / self.physical, 80]
            )[:, None]
        )
        u, w, zerr = rng.normal(size=v.shape)
        y = (
            self.mean
            + v
            + np.array([self.e * u, self.coeff * u + self.n * w, self.rv_err * zerr])
        )
        empirical = y.copy()
        for mask, pool, rv_pool in self.fields:
            ix = mask & field
            if not ix.any():
                continue
            src = rng.choice(pool, ix.sum())
            empirical[:2, ix] = (
                KM_PER_PM * np.array([src["pmra"], src["pmdec"]])
                - d.ref_projection[:2, ix]
            )
            # Use the controls' actual PM–RV pairs where spectroscopy is present.
            iz = ix & d.rv
            src = rng.choice(rv_pool, iz.sum())
            empirical[:, iz] = (
                np.array(
                    [
                        KM_PER_PM * src["pmra"],
                        KM_PER_PM * src["pmdec"],
                        src["radial_velocity"],
                    ]
                )
                - d.ref_projection[:, iz]
            )
        bad = rng.random(len(d.s)) < 0.005
        empirical[:2, bad] += 0.5 * KM_PER_PM * rng.standard_t(3, size=(2, bad.sum()))
        return y, empirical


def score_covariance(star_scores, x, steps, interior):
    """Estimate local information from the slope of each observed star's log density."""
    scores = []
    for i in interior:
        d = np.eye(len(x))[i] * steps[i]
        scores.append((star_scores(x + d) - star_scores(x - d)) / (2 * steps[i]))
    info = np.array(scores) @ np.array(scores).T
    return np.linalg.inv(info)


def ellipsoid(data, best, m, full_df=False):
    x = coordinates(best)
    steps = np.array(
        [0.003, 0.004, 0.003, 0.008, 0.008, 0.035, 0.04, 0.04, 0.012, 0.01]
    )
    bounds = np.asarray(data.bounds(m))
    interior = np.flatnonzero(
        np.min(np.array([x - bounds[:, 0], bounds[:, 1] - x]), axis=0) > steps
    )
    details = {}
    if full_df:
        # Common draws within a derivative cancel integration noise. Repeat with
        # an independent scramble to measure the numerical precision of the axes.
        estimates = []
        for power, seed in [(10, 841), (11, 1253)]:
            integral = Integrator(data, power, seed)
            estimates.append(
                score_covariance(lambda v: integral.stars(m, v), x, steps, interior)
            )
        check, cov = estimates
        details = dict(
            integration_draws=[1024, 2048],
            integration_seeds=[841, 1253],
            standard_error_ratios_1024_over_2048=np.sqrt(
                np.diag(check) / np.diag(cov)
            ).tolist(),
        )
    else:
        cov = score_covariance(
            lambda v: data.prediction(m, v).score(data.y), x, steps, interior
        )
    radius2 = chi2.ppf(0.95, len(interior))
    examples = []
    for what, d in [
        ("stellar_mass", [2, 1, 3, 0, 0, 0, 0, 0, 0, 0]),
        ("distance", np.eye(len(x))[2]),
        ("central_noise", np.eye(len(x))[8]),
        ("centre_east", np.eye(len(x))[6]),
    ]:
        direction = np.asarray(d)[interior]
        if not direction.any():
            continue
        step = np.zeros_like(x)
        step[interior] = (
            np.sqrt(radius2) * (cov @ direction) / np.sqrt(direction @ cov @ direction)
        )
        for sign in [-1, 1]:
            vec = sign * step
            room = np.where(vec > 0, bounds[:, 1] - x, x - bounds[:, 0])
            scale = min(1.0, np.min(room[vec != 0] / abs(vec[vec != 0])))
            examples.append((f"{what}_{sign:+d}", x + scale * vec))
    path = HERE / ("full_df_covariance.json" if full_df else "local_covariance.json")
    path.write_text(
        json.dumps(
            dict(
                family=best["family"],
                model=int(best["model"]),
                coordinates=[NAMES[i] for i in interior],
                centre=x.tolist(),
                covariance=cov.tolist(),
                chi_square_radius_squared=radius2,
                **details,
            ),
            indent=2,
        )
        + "\n"
    )
    return examples


def evaluate(data, benchmark, simulator, prediction, cal, tests, seed):
    def gain(y):
        return (benchmark.score(y) - prediction.score(y)).sum()

    observed = gain(data.y)
    simulations = []
    for split, n in enumerate((cal, tests)):
        rng = np.random.default_rng([seed, split])
        simulations.append(
            np.array([[gain(y) for y in simulator.draw(rng)] for _ in range(n)])
        )
    calibration, test = simulations
    # Maximising gives a confidence set valid under either specified outlier model.
    p = (1 + (calibration >= observed).sum(axis=0)) / (cal + 1)
    rank = int(np.ceil(0.95 * (cal + 1)))
    cut = np.sort(calibration, axis=0)[rank - 1]
    coverage = (test <= max(cut)).sum(axis=0)
    return dict(
        holdout_gain=observed,
        p_broad=p[0],
        p_empirical=p[1],
        p_conservative=max(p),
        accepted_95=bool(max(p) > 0.05),
        critical_broad=cut[0],
        critical_empirical=cut[1],
        validation_broad=coverage[0],
        validation_empirical=coverage[1],
        independent_test_mocks=tests,
        calibration_mocks=cal,
    )


def run(cal, tests, df_finalists=False, df_ellipsoid=False):
    survey = Survey()
    models = {label: load_models(label) for label, *_ in FAMILIES}
    if df_ellipsoid:
        best = max(
            (r for r in read_table("global_df_check.csv") if r["draws"] == "4096"),
            key=lambda r: float(r["loglike"]),
        )
        m = models[best["family"]][int(best["model"])]
        candidates = [
            (best, name, x)
            for name, x in ellipsoid(ClusterData(survey), best, m, full_df=True)
        ]
        filename, base_seed = "confidence_df_ellipsoid.csv", 94019
    elif df_finalists:
        real = [r for r in read_table("global_df_fits.csv") if r["draws"] == "2048"]
        combined = {(r["family"], r["model"]): r for r in real}
        for r in read_table("global_df_check.csv"):
            if r["draws"] == "4096":
                combined[r["family"], r["model"]] = r
        candidates = [(r, "full_DF_fit", coordinates(r)) for r in combined.values()]
        filename, base_seed = "confidence_df.csv", 84019
    else:
        real = [r for r in read_table("joint_cluster_fits.csv") if r["sample"] == "all"]
        best = max(real, key=lambda r: float(r["loglike"]))
        m = models[best["family"]][int(best["model"])]
        extra = ellipsoid(ClusterData(survey), best, m)
        candidates = [(r, "fitted", coordinates(r)) for r in real] + [
            (best, name, x) for name, x in extra
        ]
        filename, base_seed = "confidence_family.csv", 74019
    _, held = split_stars(survey)
    training_error_map(survey)
    data = ClusterData(survey, held)
    trained = max(
        read_table("training_reference.csv"), key=lambda r: float(r["loglike"])
    )
    benchmark = data.prediction(
        models[trained["family"]][int(trained["model"])], coordinates(trained)
    )
    rows = []
    for i, (row, name, x) in enumerate(candidates):
        m = models[row["family"]][int(row["model"])]
        pred = data.prediction(m, x)
        result = evaluate(
            data,
            benchmark,
            Replicas(survey, data, m, x),
            pred,
            cal,
            tests,
            base_seed + i,
        )
        rows.append(
            dict(
                family=row["family"],
                model=row["model"],
                example=name,
                **physical_row(survey, m, x),
                **result,
                **dict(zip(NAMES, x)),
            )
        )
        write_rows(HERE / filename, rows)
        print(
            i + 1,
            len(candidates),
            row["family"],
            name,
            result["p_conservative"],
            flush=True,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--calibration", type=int, default=199)
    parser.add_argument("--tests", type=int, default=100)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--df-finalists", action="store_true")
    group.add_argument("--df-ellipsoid", action="store_true")
    args = parser.parse_args()
    if args.calibration < 19 or args.tests < 1:
        parser.error("Use at least 19 calibration and one validation catalogue")
    run(args.calibration, args.tests, args.df_finalists, args.df_ellipsoid)
