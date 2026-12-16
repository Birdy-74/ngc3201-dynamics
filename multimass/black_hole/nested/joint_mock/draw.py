"""Draw a whole set of Hubble and Gaia motions from the embedded distribution.

Retain the final sightlines, signal quality and available components. The archive
of mock measurements is a local scratch file. Fits see only the mock measurements.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre

from build import OUT, INJECT, grid, starts, Combined
from predict_core import quadrature
from mock_survey import KM_PER_PM
from joint_cluster import physical_row
from compare import survey

SEED = 320197
CALIBRATION = 199
TEST = 100


def velocities(model, group, R, count, rng, nodes):
    """Draw depth and speed jointly, then the velocity angle given both."""
    r, v, w, b, prob, err = quadrature(model, group, R, *nodes)
    cdf = np.cumsum(w.ravel())
    ix = np.unravel_index(np.searchsorted(cdf, rng.random(count) * cdf[-1]), w.shape)
    speed = v[ix]
    sin = R / r[ix[0]]
    cos = np.sqrt(1 - sin**2) * rng.choice([-1.0, 1.0], count)
    # The host has a Michie angular weight. The additional cusp is isotropic.
    strength = b[ix] * (rng.random(count) < prob[ix])
    mu = rng.uniform(-1.0, 1.0, count)
    pending = np.arange(count)
    while len(pending):
        log_accept = -strength[pending] * (1 - mu[pending] ** 2)
        pending = pending[np.log(rng.random(len(pending))) > log_accept]
        mu[pending] = rng.uniform(-1.0, 1.0, len(pending))
    phi = rng.uniform(0, 2 * np.pi, count)
    side = speed * np.sqrt(1 - mu**2)
    vr, va, vt = speed * mu, side * np.cos(phi), side * np.sin(phi)
    return (sin * vr + cos * va, vt, cos * vr - sin * va), err


def one_survey(data, model, x, count, k, hubble):
    mean, R, c, s, sky, physical = data.geometry(x)
    # One independent stream per survey and injection. Measurement and mixture
    # streams are separate from the rejection sampler.
    seeds = np.random.SeedSequence([SEED, k, int(hubble)]).spawn(2)
    rng, noise = [np.random.default_rng(seq) for seq in seeds]
    nodes = roots_legendre(96), roots_legendre(52)
    result = np.empty((count, 3, len(R)))
    worst = 0.0
    for i, (j, radius) in enumerate(zip(data.group, R)):
        (radial, side, los), err = velocities(model, j, radius, count, rng, nodes)
        worst = max(worst, err)
        result[:, 0, i] = sky * (c[i] * radial - s[i] * side)
        result[:, 1, i] = sky * (s[i] * radial + c[i] * side)
        result[:, 2, i] = physical * los

    # The Hubble contaminants are centred on the catalogue frame. Gaia's
    # broad component is centred on the projected systemic motion.
    y = result.transpose(0, 2, 1)
    u = noise.random(y.shape[:2])
    if hubble:
        y += mean.T
        f, b = x[12:14] / 100
        for mask, width in [(u < f, 10.0), ((u >= f) & (u < f + b), 0.7)]:
            y[mask] = noise.normal(size=(mask.sum(), 3)) * width * KM_PER_PM
    else:
        outlier = u < x[9] / 100
        y[outlier] = noise.normal(size=(outlier.sum(), 3)) * [
            80 * sky / physical,
            80 * sky / physical,
            80,
        ]
        y += mean.T

    # Apply the actual tilted Gaia error ellipses and the fitted extra variance.
    ee = data.evar + x[8] * data.extra[:, 0]
    nn = data.nvar + x[8] * data.extra[:, 1]
    cross = data.en / np.sqrt(ee)
    a, b, z = noise.normal(size=(3, count, len(R)))
    result[:, 0] += np.sqrt(ee) * a
    result[:, 1] += cross * a + np.sqrt(nn - cross**2) * b
    result[:, 2] += np.sqrt(data.zvar) * z
    assert np.all(np.isfinite(result[:, 2]) == data.rv)
    assert np.isfinite(result[:, :2]).all() and worst < 0.001, worst
    return result, float(worst)


def generate(args):
    cache, k = args
    data = Combined("floor")
    m = grid(cache)[k]
    # The null fit anchors the dimensional scales for ALL injected hypotheses.
    x = starts()[0]
    count = TEST + (CALIBRATION if k == 0 else 0)
    details = physical_row(survey(), m, x)
    details.update(k=k, count=count, plummer_pc=m.scale * details["rh_pc"], seed=SEED)
    for name in ("gaia", "hst"):
        y, err = one_survey(getattr(data, name), m, x, count, k, name == "hst")
        details[name + "_max_surface_error"] = err
        np.save(cache / f"{name}_{k}.npy", y)
    return details


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    opts = p.parse_args()
    with ProcessPoolExecutor(max_workers=3) as pool:
        records = list(pool.map(generate, [(opts.cache, k) for k in INJECT]))
    (OUT / "injections.json").write_text(json.dumps(records, indent=2) + "\n")
    print(records)
