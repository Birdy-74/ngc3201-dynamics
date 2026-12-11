"""Does a mass-segregated cluster reproduce the observed bright/faint dispersion gap?

Keep the actual Gaia positions, magnitudes and error ellipses. Draw independent
3-D member velocities from the multimass DF. Two extra experiments allow true
field stars and large astrometric errors to leak into the selected catalogue.
"""

import argparse
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.special import dawsn, roots_legendre
from catalogue import HERE, write_rows
from fit_king import Observations, G_TO_PM
from field_controls import read_controls
from fit_observed import dispersion_mle
from prepare_observed import K
from models import library, BRIGHT, FAINT
from refine_king import parameters, observations, read


def density_3d(m, j):
    """Integrate the exact DF over speed and velocity direction at each radius."""
    nodes, weights = roots_legendre(64)
    v = np.sqrt(2 * m.phi)[:, None] * (1 + nodes) / 2
    x = m.r[:, None] * v / np.sqrt(2 * m.ra[j] ** 2 * m.s2[j])
    average = np.divide(dawsn(x), x, out=np.ones_like(x), where=x > 0)
    energy = (m.phi[:, None] - v * v / 2) / m.s2[j]
    integrand = v * v * m.A[j] * np.expm1(energy) * average
    return 4 * np.pi * (np.sqrt(2 * m.phi) / 2) * (integrand @ weights)


class Sightlines:
    def __init__(self, m, j, R):
        self.m, self.j, self.R = m, j, R
        # z = scale*tan(t) resolves both the dense core and extended halo.
        scale = np.hypot(R, 0.25)
        limit = np.sqrt(np.maximum(0, m.rt**2 - R**2))
        t = np.arctan2(limit, scale)[:, None] * np.linspace(0, 1, 193)
        self.z = scale[:, None] * np.tan(t)
        rho = np.interp(np.hypot(R[:, None], self.z), m.r, density_3d(m, j))
        self.cdf = cumulative_trapezoid(rho, self.z, axis=1, initial=0.0)
        self.cdf /= self.cdf[:, -1, None]

    def velocities(self, rng):
        m, j, R = self.m, self.j, self.R
        u = rng.random(len(R))
        hi = np.minimum((self.cdf < u[:, None]).sum(axis=1), self.cdf.shape[1] - 1)
        lo = np.maximum(hi - 1, 0)
        ix = np.arange(len(R))
        frac = (u - self.cdf[ix, lo]) / np.maximum(
            self.cdf[ix, hi] - self.cdf[ix, lo], 1e-15
        )
        z = (self.z[ix, lo] + frac * (self.z[ix, hi] - self.z[ix, lo])) * rng.choice(
            [-1, 1], len(R)
        )
        r = np.hypot(R, z)
        phi = np.interp(r, m.r, m.phi)
        # Boltzmann part of the DF is an anisotropic normal distribution.
        # Accept with 1-exp(-E/s²) to account for the finite escape speed.
        # In the cold outer tail a uniformly sampled velocity ball is faster.
        vel = np.empty((len(r), 3))
        todo = np.arange(len(r))
        while len(todo):
            p = phi[todo]
            vt_scale = np.sqrt(1 + (r[todo] / m.ra[j]) ** 2)
            trial = rng.normal(size=(len(todo), 3))
            cold = p < m.s2[j]
            normal = ~cold
            trial[normal] *= np.sqrt(m.s2[j])
            trial[normal, 1:] /= vt_scale[normal, None]
            unit = trial[cold]
            trial[cold] = (
                unit
                / np.linalg.norm(unit, axis=1)[:, None]
                * (np.sqrt(2 * p[cold]) * rng.random(cold.sum()) ** (1 / 3))[:, None]
            )
            energy = np.maximum(p - (trial**2).sum(axis=1) / 2, 0) / m.s2[j]
            accept = -np.expm1(-energy)
            angular = (
                (r[todo][cold] / m.ra[j]) ** 2
                * (trial[cold, 1:] ** 2).sum(axis=1)
                / (2 * m.s2[j])
            )
            accept[cold] = (
                np.expm1(energy[cold]) / np.expm1(p[cold] / m.s2[j]) * np.exp(-angular)
            )
            ok = rng.random(len(todo)) < accept
            vel[todo[ok]] = trial[ok]
            todo = todo[~ok]
        vr, va, vt = vel.T
        return np.column_stack(((R * vr + z * va) / r, vt, (z * vr - R * va) / r))


def run(repeats, seed):
    # Pre-specified representative equilibrium of the moderately segregated family.
    fit = next(
        r
        for r in read("refined.csv")
        if int(r["model"]) == 16 and int(r["power"]) == 10
    )
    m, p = library()[int(fit["model"])], parameters(fit)
    all_obs = observations()
    s = all_obs.s[
        (all_obs.s["radius_arcmin"] >= 0.4) & (all_obs.s["radius_arcmin"] < 2.5)
    ]
    obs = Observations(s)
    R, co, si = obs.projection(*p[6:])
    _, c, t = obs.projection(0.0, 0.0)
    orbit = {j: Sightlines(m, j, R[obs.groups == j] / p[1]) for j in (BRIGHT, FAINT)}
    k = G_TO_PM * p[2]
    bulk = obs.base * [k, k, 1] + p[3:6]
    nominal_bulk = obs.base * [K, K, 1]
    east0, north0 = obs.esc @ bulk / k, obs.nsc @ bulk / k
    ref_rad = c * (obs.esc @ nominal_bulk) + t * (obs.nsc @ nominal_bulk)
    controls = np.concatenate(read_controls()[0])
    # Use control stars' measured PMs, including their measurement error, once.
    mags = s["phot_g_mean_mag"]
    bins = np.digitize(mags, [16, 18, 19])
    pools = [
        controls[np.digitize(controls["phot_g_mean_mag"], [16, 18, 19]) == i]
        for i in range(4)
    ]
    rng = np.random.default_rng(seed)
    annuli = [(0.4, 0.8), (0.8, 1.5), (1.5, 2.5)]

    def gaps(v):
        result = []
        for a, b in annuli:
            ring = (s["radius_arcmin"] >= a) & (s["radius_arcmin"] < b)
            sig = []
            for j in (FAINT, BRIGHT):
                keep = ring & (obs.groups == j)
                sig.append(dispersion_mle(v[keep], s["errR_kms"][keep]).x[1])
            result.append(sig[0] - sig[1])
        return result

    actual = gaps(s["vR_kms"])
    draws = []
    for rep in range(repeats):
        vel = np.empty((len(s), 3))
        for j in (BRIGHT, FAINT):
            vel[obs.groups == j] = orbit[j].velocities(rng) * p[0]
        a, b = rng.normal(size=(2, len(s)))
        corr = s["pmra_pmdec_corr"]
        east = east0 + (co * vel[:, 0] - si * vel[:, 1]) / k + s["pmra_error"] * a
        north = (
            north0
            + (si * vel[:, 0] + co * vel[:, 1]) / k
            + s["pmdec_error"] * (corr * a + np.sqrt(1 - corr**2) * b)
        )
        simulated = {"members": K * (c * east + t * north) - ref_rad}
        leak = rng.random(len(s)) < 0.02
        for i, pool in enumerate(pools):
            keep = leak & (bins == i)
            contaminants = rng.choice(pool, keep.sum())
            east[keep], north[keep] = contaminants["pmra"], contaminants["pmdec"]
        simulated["field leak"] = K * (c * east + t * north) - ref_rad
        # A heavy-tailed *catalogue* PM error is an illustrative stress test.
        # There is no calibrated rate here for cosmic rays surviving Gaia processing.
        bad = rng.random(len(s)) < 0.005
        east[bad] += 0.5 * rng.standard_t(3, bad.sum())
        north[bad] += 0.5 * rng.standard_t(3, bad.sum())
        simulated["field and bad PM"] = K * (c * east + t * north) - ref_rad
        for scenario, v in simulated.items():
            for (a, b), gap in zip(annuli, gaps(v)):
                draws.append(
                    dict(repeat=rep, scenario=scenario, inner=a, outer=b, gap_kms=gap)
                )
    rows = []
    for scenario in simulated:
        for ix, (a, b) in enumerate(annuli):
            vals = np.array(
                [
                    d["gap_kms"]
                    for d in draws
                    if d["scenario"] == scenario and d["inner"] == a
                ]
            )
            lo, mid, hi = np.quantile(vals, [0.025, 0.5, 0.975])
            rows.append(
                dict(
                    model=int(fit["model"]),
                    seed=seed,
                    repeats=repeats,
                    scenario=scenario,
                    inner=a,
                    outer=b,
                    observed_gap=actual[ix],
                    mock_median=mid,
                    low95=lo,
                    high95=hi,
                    at_least_observed=int((vals >= actual[ix]).sum()),
                )
            )
    write_rows(HERE / "mock_gaps.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=160)
    parser.add_argument("--seed", type=int, default=9719)
    args = parser.parse_args()
    run(args.repeats, args.seed)
