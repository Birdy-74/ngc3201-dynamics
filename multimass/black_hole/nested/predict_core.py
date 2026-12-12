"""Predict central Hubble motions after fitting the 24–90 arcsec annulus alone.

Each mock keeps the observed positions, brightness classes and error bars in
the test aperture. Only the central motions are redrawn. The predicted counts
and individual-star scores use different summaries of those same observations.
"""

import argparse
import numpy as np
from scipy.optimize import minimize
from scipy.special import dawsn, roots_legendre
from dynamics import HERE, HOSTS, FRACTIONS
from compare import core, Hubble, model_for, gaussian
from catalogue import write_rows
from joint_cluster import ClusterData
from mock_survey import KM_PER_PM

INNER = 24.0
FAST = 0.4  # mas/yr, approximately twice the one-component central dispersion


def train(data, model, size, centre=(0.0, 0.0)):
    """Fit angular speed, two PM zero-points and two outlier rates, at fixed size."""
    x = np.zeros(14)
    x[1] = np.log(size / 6)
    x[6:8] = np.array(centre) / 10.0
    indices = [0, 10, 11, 12, 13]

    def loss(trials):
        x[indices] = trials
        return -data.score(model, x).sum()

    result = minimize(
        loss,
        [-0.12, 0.0, 0.0, 1.0, 0.1],
        method="L-BFGS-B",
        bounds=[
            (-1.0, 0.7),
            (-10.0, 10.0),
            (-10.0, 10.0),
            (0.001, 15.0),
            (0.001, 10.0),
        ],
        options=dict(ftol=1.0e-13, maxls=40),
    )
    if not result.success:
        raise RuntimeError(result.message)
    x[indices] = result.x
    return x


def predict(data, model, x, y):
    """A working likelihood using projected variances, also used on the mocks."""
    p = ClusterData.prediction(data, model, x)
    dx, dy = y[0] - p.mean[0], y[1] - p.mean[1]
    member = gaussian(dx, dy, p.rr, p.nn, p.en)

    def tail(width):
        var = (width * KM_PER_PM) ** 2
        return gaussian(*y, data.evar + var, data.nvar + var, data.en)

    f, b = x[12:14] / 100
    return np.logaddexp(
        np.log1p(-f - b) + member,
        np.logaddexp(np.log(f) + tail(10.0), np.log(b) + tail(0.7)),
    ).sum(axis=-1)


def quadrature(model, j, R, nz, nv):
    """Joint probability over depth and speed, integrating the angle analytically."""
    # At fixed speed v and depth z the anisotropic host has an angular weight
    # exp[-b(1-mu²)], mu=v_r/v. Its average over mu is Dawson(sqrt(b))/sqrt(b).
    z_nodes, wz = nz
    v_nodes, wv = nv
    u = np.arccosh(model.r[-1] / R)
    radius = R * np.cosh((z_nodes + 1) * u / 2)
    psi = model.potential(radius)
    escape = np.sqrt(2 * psi)
    speed = escape[:, None] * (v_nodes + 1) / 2
    energy = psi[:, None] - speed**2 / 2
    bare = np.interp(energy, model.energy, model.mapped)
    host = np.expm1(bare / model.s2[j])
    nucleus = model.cusp_amplitude()[j] * np.interp(energy, model.energy, model.cusp)
    root = radius[:, None] * speed / (np.sqrt(2 * model.s2[j]) * model.ra[j])
    angular = dawsn(root) / root
    total = host * angular + nucleus
    weight = (u * radius * wz * escape / 2)[:, None] * wv * speed**2 * total
    integral = 4 * np.pi * model.norm[j] * weight.sum()
    surface = np.interp(R, model.r, model.surface[j])
    return (
        radius,
        speed,
        weight,
        root**2,
        host * angular / total,
        abs(integral / surface - 1),
    )


def simulate(data, model, x, count, seed):
    rng = np.random.default_rng(seed)
    mean, R, c, s, sky, _ = data.geometry(x)
    y = np.empty((2, count, len(R)))
    nz, nv = roots_legendre(96), roots_legendre(52)
    errors = []
    for i, (j, projected) in enumerate(zip(data.group, R)):
        r, v, w, b, host_prob, error = quadrature(model, j, projected, nz, nv)
        errors.append(error)
        # Conditional draws use the joint depth and speed distribution of the
        # DF. Both signs of depth occur with equal probability.
        cdf = np.cumsum(w.ravel())
        ij = np.unravel_index(
            np.searchsorted(cdf, rng.random(count) * cdf[-1]), w.shape
        )
        sin_theta = projected / r[ij[0]]
        cos_theta = np.sqrt(1 - sin_theta**2) * rng.choice([-1.0, 1.0], count)
        speed = sky * v[ij]
        host = rng.random(count) < host_prob[ij]
        strength = b[ij] * host
        mu = rng.uniform(-1.0, 1.0, count)
        remaining = np.arange(count)
        while len(remaining):
            log_p = -strength[remaining] * (1 - mu[remaining] ** 2)
            remaining = remaining[np.log(rng.random(len(remaining))) > log_p]
            mu[remaining] = rng.uniform(-1.0, 1.0, len(remaining))
        phi = rng.uniform(0, 2 * np.pi, count)
        side = speed * np.sqrt(1 - mu**2)
        radial = sin_theta * speed * mu + cos_theta * side * np.cos(phi)
        transverse = side * np.sin(phi)
        y[0, :, i] = mean[0, 0] + c[i] * radial - s[i] * transverse
        y[1, :, i] = mean[1, 0] + s[i] * radial + c[i] * transverse
    # Use the same two contaminant populations as the fit, in the HST frame.
    field, bad = x[12:14] / 100
    choose = rng.random(y.shape[1:])
    for mask, width in [
        (choose < field, 10.0),
        ((choose >= field) & (choose < field + bad), 0.7),
    ]:
        y[:, mask] = rng.normal(scale=width * KM_PER_PM, size=(2, mask.sum()))
    y += (
        rng.normal(size=y.shape) * np.sqrt(np.stack((data.evar, data.nvar)))[:, None, :]
    )
    if max(errors) > 0.001:
        raise RuntimeError(
            f"Check quadrature at projected radius {R[np.argmax(errors)]}: {max(errors)}"
        )
    return y, max(errors)


def run(count):
    h = core()
    rows = []
    for sample, size in [("primary", 6.0), ("larger", 8.0), ("raw", 6.0)]:
        train_data = Hubble(h[h["radius_arcsec"] >= INNER], raw=sample == "raw")
        test = Hubble(h[h["radius_arcsec"] < INNER], raw=sample == "raw")
        null = model_for(HOSTS[0], "none", 0.0)
        base = train(train_data, null, size)
        observed = test.y[:2]
        actual_null = predict(test, null, base, observed)
        for k, q in enumerate(FRACTIONS):
            if sample != "primary" and q not in (0.0, 0.005, 0.01):
                continue
            for kind in ["point", "extended"] if q else ["none"]:
                m = model_for(HOSTS[0], kind, q) if q else null
                x = train(train_data, m, size)
                y, err = simulate(
                    test, m, x, count, 85000 + 100 * k + int(kind == "extended")
                )
                actual = actual_null - predict(test, m, x, observed)
                simulated = predict(test, null, base, y) - predict(test, m, x, y)
                # A large positive gain means the zero model predicts these
                # motions better than the specified central mass predicts them.
                p = (1 + np.sum(simulated >= actual)) / (count + 1)
                fast = np.hypot(*(y - base_zero(x))) > FAST * KM_PER_PM
                measured = np.hypot(*(observed - base_zero(x)[:, 0])) > FAST * KM_PER_PM
                rows.append(
                    dict(
                        sample=sample,
                        half_arcmin=size,
                        kind=kind,
                        q=q,
                        training=len(train_data.s),
                        heldout=len(test.s),
                        mocks=count,
                        speed_scale_masyr=10 * np.exp(x[0]) / KM_PER_PM,
                        field_percent=x[12],
                        bad_percent=x[13],
                        loss=2 * actual,
                        p_against_candidate=p if q else "",
                        observed_fast=int(measured.sum()),
                        predicted_fast=fast.sum(axis=1).mean(),
                        low=np.quantile(fast.sum(axis=1), 0.025),
                        high=np.quantile(fast.sum(axis=1), 0.975),
                        normalization_error=err,
                    )
                )
                print(sample, kind, q, round(2 * actual, 2), p, flush=True)
    write_rows(HERE / "core_predictions.csv", rows)


def base_zero(x):
    return (0.01 * KM_PER_PM * x[10:12])[:, None, None]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mocks", type=int, default=1999)
    run(parser.parse_args().mocks)
