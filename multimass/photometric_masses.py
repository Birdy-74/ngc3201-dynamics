"""Check the brightness-to-mass assumption with Gaia colour and an old stellar population.

An isochrone is the predicted colour and brightness of stars born at the same
time with different masses. Include evolved stars and combined binary light.
Keep the four-component gravitational model fixed in this tracer sensitivity test.
"""

import numpy as np
from scipy.special import logsumexp
from catalogue import HERE, write_rows
from fit_king import Observations, df_scores, row
from joint_fit import improve
from refine_king import observations, parameters, read
from models import library, MASSES, FAINT, BRIGHT


def population(binary_fraction, distance):
    track = np.loadtxt(HERE / "parsec_ngc3201.dat")
    # Current mass differs from initial mass on the giant branches. int_IMF
    # is the tabulated integral of the birth mass distribution.
    initial, imf, mass, stage = track[:, [3, 4, 5, 9]].T
    mag = track[:, -3:]
    ok = (
        (np.diff(initial) > 0) & (np.diff(imf) > 0) & (stage[:-1] < 9) & (stage[1:] < 9)
    )
    left = np.flatnonzero(ok)
    # Midpoint quadrature resolves long, steep segments on the main sequence.
    nstep = np.clip(np.ceil(abs(np.diff(mag[:, 0])[left]) / 0.04).astype(int), 1, 80)
    ix = np.repeat(left, nstep)
    times = np.concatenate([(np.arange(n) + 0.5) / n for n in nstep])

    def between(y):
        return y[ix] + times * (y[ix + 1] - y[ix])

    birth, current = between(initial), between(mass)
    phot = np.column_stack([between(band) for band in mag.T])
    primary_weights = np.repeat(np.diff(imf)[left] / nstep, nstep)
    evolved = stage[ix] > 1
    ms = stage == 1
    models = []
    # Illustrative binary mass ratios. Lighter coeval companions lie on the
    # main sequence; magnitudes must be combined in linear flux units.
    for q, prior in [
        (0, 1 - binary_fraction),
        (0.6, binary_fraction / 3),
        (0.8, binary_fraction / 3),
        (0.95, binary_fraction / 3),
    ]:
        if prior == 0:
            continue
        target = phot.copy()
        total = current.copy()
        if q:
            other = np.column_stack(
                [np.interp(q * birth, initial[ms], band[ms]) for band in mag.T]
            )
            target = -2.5 * np.log10(10 ** (-0.4 * phot) + 10 ** (-0.4 * other))
            total += np.interp(q * birth, initial[ms], mass[ms])
        G = target[:, 0] + 5 * np.log10(distance * 1000) - 5
        models.append(
            np.column_stack(
                (
                    G,
                    target[:, 1] - target[:, 2],
                    total,
                    primary_weights * prior,
                    evolved,
                    np.full(len(G), bool(q)),
                )
            )
        )
    return np.concatenate(models).T


def tracer_weights(mass):
    # Interpolate conditional velocity densities between tabulated masses.
    # At either edge use the nearest available tracer. Count clipped posteriors.
    lo = np.clip(np.searchsorted(MASSES, mass) - 1, 0, len(MASSES) - 2)
    t = np.clip((mass - MASSES[lo]) / (MASSES[lo + 1] - MASSES[lo]), 0, 1)
    w = np.zeros((len(mass), len(MASSES)))
    w[np.arange(len(mass)), lo] = 1 - t
    w[np.arange(len(mass)), lo + 1] = t
    return w


def classify(obs, binary_fraction, distance):
    G, color, mass, prior, evolved, binary = population(binary_fraction, distance)
    kernels = tracer_weights(mass)
    outputs = []
    # The adopted widths represent scatter in the colour-magnitude diagram,
    # including reddening and blended light; they are modelling assumptions.
    for ix in np.array_split(np.arange(len(obs.s)), max(1, len(obs.s) // 100)):
        g, c = obs.s["phot_g_mean_mag"][ix], obs.s["bp_rp"][ix]
        good = np.isfinite(c)
        chi = ((g[:, None] - G) / 0.14) ** 2 + (
            (np.nan_to_num(c)[:, None] - color) / 0.10
        ) ** 2
        good &= chi.min(axis=1) <= 9
        lp = np.log(prior) - chi / 2
        posterior = np.exp(lp - logsumexp(lp, axis=1)[:, None])
        dynamics = posterior @ kernels
        dynamics[dynamics < 1e-8] = 0
        dynamics /= dynamics.sum(axis=1, keepdims=True)
        dynamics[~good] = np.eye(len(MASSES))[obs.groups[ix][~good]]
        outputs.append(
            (
                dynamics,
                np.column_stack(
                    (
                        good,
                        posterior @ mass,
                        posterior @ evolved,
                        posterior @ binary,
                        posterior @ (mass > MASSES[-1]),
                    )
                ),
            )
        )
    return tuple(np.concatenate(part) for part in zip(*outputs))


def run():
    obs, models = observations(), library()
    table = []
    for fraction, d in [
        (0.0, 4.8),
        (0.08, 4.8),
        (0.20, 4.8),
        (0.08, 4.636),
        (0.08, 5.39),
    ]:
        weights, meta = classify(obs, fraction, d)
        for j, name in [(BRIGHT, "bright"), (FAINT, "faint")]:
            take = (obs.groups == j) & (meta[:, 0] > 0)
            med = np.median(meta[take, 1])
            lo, hi = np.quantile(meta[take, 1], [0.16, 0.84])
            table.append(
                dict(
                    assumed_binary_fraction=fraction,
                    photometric_distance_kpc=d,
                    group=name,
                    fit_colour_and_G=int(take.sum()),
                    all=int((obs.groups == j).sum()),
                    median_system_mass=med,
                    percentile16=lo,
                    percentile84=hi,
                    mean_evolved_probability=meta[take, 2].mean(),
                    mean_binary_probability=meta[take, 3].mean(),
                    probability_above_top_tracer=meta[take, 4].mean(),
                )
            )
        if fraction == 0.08 and d == 4.8:
            fiducial = weights
    write_rows(HERE / "photometric_masses.csv", table)
    checks, refits = [], []
    colour_obs = Observations(obs.s, fiducial)
    for r in read("joint_fits.csv"):
        if int(r["power"]) != 10:
            continue
        i = int(r["model"])
        par = parameters(r)
        ll = df_scores(colour_obs, models[i], par, [par[:2]], 10, 8923).sum()
        checks.append(
            dict(
                model=i,
                delta=float(r["delta"]),
                binary_fraction=0.08,
                photometric_distance_kpc=4.8,
                brightness_loglike=float(r["loglike"]),
                colour_loglike=ll,
            )
        )
        # Start from the previous dynamical fit. Refit the eight nuisance
        # parameters using the colour weights before the final comparison.
        if float(r["delta"]) > 0:
            par = improve(colour_obs, models[i], par, 8, 3359)
        for power, seed in [(9, 7291), (10, 8923)]:
            ll_new = df_scores(colour_obs, models[i], par, [par[:2]], power, seed).sum()
            refits.append(
                dict(**row(i, models[i], par, ll_new), power=power, seed=seed)
            )
        write_rows(HERE / "photometric_scores.csv", checks)
        write_rows(HERE / "photometric_refits.csv", refits)


if __name__ == "__main__":
    run()
