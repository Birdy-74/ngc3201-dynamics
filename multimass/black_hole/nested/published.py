"""Compare two descriptions of the stars at the physical scales of Vitral et al.

Use the central values in their Table A2, rows 1–3. Do NOT use the paper's
AICc as a score on our stars. Our independent test uses Hubble alone, the same
projected Gaussian score for each model, and fixed observed sky positions.
"""

import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline
from scipy.special import gammaincinv, gamma, roots_legendre
from scipy.optimize import brentq, minimize, minimize_scalar
from dynamics import HERE, HOSTS, solve, load_models
from compare import Hubble, core, gaussian
from catalogue import write_rows
from predict_core import INNER, train
from joint_cluster import ClusterData
from mock_survey import KM_PER_PM
from fit_king import GRAVITY, G_TO_PM
from validate_embedded import check
from global_df import Integrator, refined_profile

DISTANCE = 4.74  # kpc, Vitral et al. Table 1
PC_PER_RADIAN = 1000 * DISTANCE
# (label, ordinary mass, projected half-mass radius, index, extra mass, Plummer scale)
PUBLISHED = [
    ("none", 155000.0, 5.070, 0.99, 0.0, 0.0),
    ("point", 153000.0, 5.269, 1.01, 1144.0, 0.0),
    ("extended", 156000.0, 5.378, 1.03, 1217.0, 0.153),
]


def sersic(R, re, n, a, order=96):
    """Numerical Abel inversion and projected isotropic Jeans solution.

    Return the separate contributions to the observed one-axis variance
    per solar mass in stars and per solar mass at the centre, respectively.
    The tracer number density follows the ordinary mass density in this test.
    """
    b = gammaincinv(2 * n, 0.5)
    norm = b ** (2 * n) / (2 * np.pi * n * gamma(2 * n) * re**2)
    grid = np.geomspace(1.0e-7 * re, 60 * re, 4097)
    x, w = roots_legendre(order)
    # The substitution S=r cosh u cancels the Abel square root.
    upper = np.arccosh(100 * re / grid)
    S = grid[:, None] * np.cosh(upper[:, None] * (x + 1) / 2)
    y = b * (S / re) ** (1 / n)
    gradient = norm * np.exp(-y) * y / (n * S)
    rho = upper * (gradient @ w) / (2 * np.pi)
    mass = cumulative_simpson(4 * np.pi * grid**3 * rho, x=np.log(grid), initial=0.0)
    assert abs(mass[-1] - 1) < 1.0e-6
    # After reversing the order of the pressure and projection integrals,
    # Sigma(R)*sigma²(R) = 2G int rho(r) M(r) sqrt(r²-R²)/r² dr.
    u = np.arccosh(grid[-1] / R)
    t = u[:, None] * (x + 1) / 2
    r = R[:, None] * np.cosh(t)
    # Very steep tails (e.g. the n=1/2 Gaussian test) underflow far outside
    # the observed field. Only guard the logarithm, not the mass integral.
    log_density = np.log(np.maximum(rho, np.finfo(float).tiny))
    density = np.exp(CubicSpline(np.log(grid), log_density)(np.log(r)))
    stars = CubicSpline(np.log(grid), mass)(np.log(r))
    centre = (r / np.hypot(r, a)) ** 3
    surface = norm * np.exp(-b * (R / re) ** (1 / n))
    check = u * ((r * density) @ w) / surface
    assert np.max(abs(check - 1)) < 1.0e-6
    kernel = GRAVITY * (u / surface)[:, None] * w * density * np.tanh(t) ** 2
    return (
        np.sum(kernel * np.array([stars, centre]), axis=2)
        * (KM_PER_PM / (DISTANCE * G_TO_PM)) ** 2
    )


def embedded(host, data, re, mass, central, a):
    """Match the projected ordinary half-mass radius and the physical dark scale."""
    scale = a / re * 0.75
    for _ in range(12):
        m, _, _, half = solve(host, central / mass, scale)
        enclosed = cumulative_simpson(
            2 * np.pi * m.r**2 * m.surface.sum(axis=0), x=np.log(m.r), initial=0.0
        )
        # Dimensionless projected half-mass radius in units of 3-D half mass.
        i = np.searchsorted(enclosed, 0.5)
        cell = slice(i - 3, i + 4)
        radius = CubicSpline(enclosed[cell], m.r[cell])(0.5)
        rh = re / radius
        if abs(m.scale * rh - a) < 1.0e-5:
            break
        scale = a * half / rh
    else:
        raise RuntimeError("Plummer scale mismatch")
    x = np.zeros(14)
    x[1] = np.log(np.rad2deg(rh / PC_PER_RADIAN) * 60 / 6)
    x[0] = np.log(np.sqrt(GRAVITY * mass / rh) * KM_PER_PM / (10 * G_TO_PM * DISTANCE))
    p = ClusterData.prediction(data, m, x)
    return (
        m,
        6 * np.exp(x[1]),
        np.array([p.rr - data.evar, p.nn - data.nvar, p.en - data.en]),
    )


def fit(data, training, variance, extra=0.0, free=False):
    """Offsets, two outlier rates and optionally a factor on the stellar variance."""

    def scores(x):
        ee, nn, en = variance * x[0] + extra
        dx, dy = data.y[:2] - (0.01 * KM_PER_PM * x[1:3])[:, None]
        member = gaussian(dx, dy, ee + data.evar, nn + data.nvar, en + data.en)
        return data.mix(member, np.r_[np.zeros(12), x[3:5]])

    result = minimize(
        lambda x: -scores(x)[training].sum(),
        [1.0, 0.0, 0.0, 1.0, 0.1],
        method="L-BFGS-B",
        bounds=[
            (0.3, 3.0) if free else (1.0, 1.0),
            (-10.0, 10.0),
            (-10.0, 10.0),
            (0.001, 15.0),
            (0.001, 10.0),
        ],
        options=dict(ftol=1.0e-13, maxls=50),
    )
    if not result.success:
        raise RuntimeError(result.message)
    return result.x, scores(result.x)


def profile(data, pars, predictions):
    """A visual check. No bins are used in the actual likelihood comparison."""
    radius = data.s["radius_arcsec"]
    dx, dy = data.y[:2] - (0.01 * KM_PER_PM * pars[1:3])[:, None]
    rows = []
    for lo, hi in [
        (0, 6),
        (6, 12),
        (12, 18),
        (18, 24),
        (24, 36),
        (36, 48),
        (48, 66),
        (66, 90),
    ]:
        keep = (radius >= lo) & (radius < hi)

        def loss(sigma):
            v = (KM_PER_PM * sigma) ** 2
            member = gaussian(dx, dy, data.evar + v, data.nvar + v, data.en)
            return -data.mix(member, np.r_[np.zeros(12), pars[3:5]])[keep].sum()

        result = minimize_scalar(loss, bounds=(0.0, 1.0), method="bounded")

        def error(s):
            return loss(s) - result.fun - 0.5

        row = dict(
            inner=lo,
            outer=hi,
            r=float(np.mean(radius[keep])),
            stars=int(keep.sum()),
            measured=result.x,
            low=brentq(error, 0.0, result.x),
            high=brentq(error, result.x, 1.0),
        )
        for name, variance in predictions.items():
            row[name] = np.sqrt(np.mean(variance[:2, keep])) / KM_PER_PM
        rows.append(row)
    write_rows(HERE / "published_profile.csv", rows)


def main():
    h = core()
    training = h["radius_arcsec"] >= INNER
    data = Hubble(h)
    annulus = Hubble(h[training])
    host = load_models(HOSTS[0])[0]
    R = np.radians(h["radius_arcsec"] / 3600) * PC_PER_RADIAN
    rows = []
    scores = {}
    predictions = {}
    test = Hubble(h[~training])
    integrate = Integrator(test, 11, 73111)
    for kind, mass, re, n, central, a in PUBLISHED:
        var = sersic(R, re, n, a)
        indices = np.linspace(0, len(R) - 1, 41, dtype=int)
        assert (
            np.max(abs(sersic(R[indices], re, n, a, 144) / var[:, indices] - 1))
            < 1.0e-6
        )
        stars, dark = [np.array([v, v, np.zeros(len(R))]) for v in var]
        for method in ("sersic", "binney"):
            for free in (False, True):
                for extra in [0.0, central] if central else [0.0]:
                    mstar = mass
                    if method == "sersic":
                        pars, score = fit(
                            data, training, stars * mass, dark * extra, free
                        )
                        mstar = mass * pars[0]
                        variance = stars * mstar + dark * extra
                        size = ""
                        full = ""
                    else:
                        # For fixed central mass, changing the stellar mass also
                        # changes q. Rebuild the equilibrium at each iteration.
                        for _ in range(15):
                            m, size, variance = embedded(
                                host, data, re, mstar, extra, a if extra else 0.0
                            )
                            if not free:
                                break
                            x = train(annulus, m, size)
                            inferred = (
                                10 * np.exp(x[0]) * G_TO_PM * DISTANCE / KM_PER_PM
                            ) ** 2
                            inferred *= np.radians(size / 60) * PC_PER_RADIAN / GRAVITY
                            if abs(inferred / mstar - 1) < 2.0e-5:
                                break
                            mstar = inferred
                        else:
                            raise RuntimeError("Host mass iteration did not converge")
                        check(m)
                        pars, score = fit(data, training, variance)
                        x = np.zeros(14)
                        x[0] = np.log(
                            np.sqrt(
                                GRAVITY
                                * mstar
                                / (np.radians(size / 60) * PC_PER_RADIAN)
                            )
                            * KM_PER_PM
                            / (10 * G_TO_PM * DISTANCE)
                        )
                        x[1] = np.log(size / 6)
                        x[10:14] = pars[1:5]
                        assert np.max(abs(data.score(m, x) - score)) < 1.0e-6
                        full = test.score(refined_profile(m), x, integrate).sum()
                        if kind == "none" and free:
                            common = pars
                    key = (method, kind, free, bool(extra))
                    scores[key] = score[~training]
                    if free:
                        predictions[
                            method + "_" + kind + ("_on" if extra else "_off")
                        ] = variance
                    rows.append(
                        dict(
                            method=method,
                            shape=kind,
                            refit_stars=free,
                            stellar_msun=mstar,
                            projected_half_pc=re,
                            half_3d_arcmin=size,
                            sersic_n=n if method == "sersic" else "",
                            central_msun=extra,
                            plummer_pc=a if extra else 0.0,
                            train_loglike=score[training].sum(),
                            test_loglike=score[~training].sum(),
                            full_test_loglike=full,
                        )
                    )
                    print(
                        method,
                        kind,
                        free,
                        round(mstar),
                        extra,
                        round(rows[-1]["test_loglike"], 2),
                        flush=True,
                    )
    profile(data, common, predictions)
    # Paired bootstrap. Each repeat uses exactly the same withheld stars for
    # both hypotheses. Freeze the training annulus and fitted parameters.
    picks = np.random.default_rng(311).integers(
        0, len(test.s), size=(5000, len(test.s))
    )
    for row in rows:
        nulls = {
            r["shape"]: r
            for r in rows
            if r["method"] == row["method"]
            and r["refit_stars"] == row["refit_stars"]
            and not r["central_msun"]
        }
        for column, key in [
            ("loss_vs_row1", "none"),
            ("loss_same_shape", row["shape"]),
        ]:
            row[column] = 2 * (nulls[key]["test_loglike"] - row["test_loglike"])
        label = (row["method"], row["shape"], row["refit_stars"])
        change = 2 * (
            scores[(*label, False)] - scores[(*label, bool(row["central_msun"]))]
        )
        assert abs(change.sum() - row["loss_same_shape"]) < 1.0e-7
        row["bootstrap_low"], row["bootstrap_high"] = np.quantile(
            change[picks].sum(axis=1), [0.025, 0.975]
        )
        row["full_same_shape"] = (
            2 * (nulls[row["shape"]]["full_test_loglike"] - row["full_test_loglike"])
            if row["method"] == "binney"
            else ""
        )
    write_rows(HERE / "published.csv", rows)


if __name__ == "__main__":
    main()
