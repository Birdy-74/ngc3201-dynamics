"""Numerical and physical checks of the embedded models before fitting them."""

import json
import numpy as np
from scipy.integrate import simpson
from scipy.special import roots_legendre
from dynamics import HERE, PLUMMER, HOSTS, FRACTIONS, load_models, solve
from catalogue import write_rows


def direct(model, group, radius, order=96):
    """Independent velocity integrals, including the polar direction explicitly."""
    x, w = roots_legendre(order)
    v = np.sqrt(2 * model.potential(radius))[:, None, None] * (x[None, :, None] + 1) / 2
    speed_weight = (
        w[None, :, None] * np.sqrt(2 * model.potential(radius))[:, None, None] / 2
    )
    mu = x[None, None, :]
    angular = (radius[:, None, None] * v) ** 2 * (1 - mu**2)
    df = model.phase_density(group, radius[:, None, None], 0.5 * v * v, angular)
    mass = 2 * np.pi * v**2 * speed_weight * w[None, None, :] * df
    rho = mass.sum(axis=(1, 2))
    radial = (mass * (v * mu) ** 2).sum(axis=(1, 2)) / rho
    return rho, radial


def check(model):
    grid = model.r
    assert np.all(np.isfinite(model.variance)) and (model.variance >= 0).all()
    assert np.all(np.diff(model.energy) > 0) and np.min(model.mapped) >= 0
    assert np.max(abs(model.enclosed[:, -1] - model.shares)) < 1e-8
    assert abs(np.interp(1.0, grid, model.enclosed.sum(axis=0)) - 0.5) < 2e-4
    projected = simpson(2 * np.pi * grid * model.surface, x=grid, axis=1)
    mass_err = np.max(abs(projected / model.shares - 1.0))
    assert mass_err < 0.001
    rho, radial = direct(model, 2, np.array([2.0e-8, 4.0e-8]))
    slope = -np.log(rho[1] / rho[0]) / np.log(2)
    if model.q and not model.scale:
        # Eq. (8.38c) gives the three-dimensional mean square speed.
        # One component has 4/11 of the Kepler circular speed squared.
        assert abs(slope - 1.75) < 0.06
        assert abs(radial[0] * 2.0e-8 / model.q - 4 / 11) < 0.01
    else:
        assert abs(slope) < 1e-5
    if model.scale:
        # For an extended component verify an isotropic nonnegative DF is
        # possible in the *total* potential by checking Eddington's integrand.
        # d rho/d Psi is proportional to r^3 / ((r²+a²)^(7/2) M_tot(<r)).
        # Its decrease with r implies d²rho/dPsi² >= 0. Beyond the stellar
        # edge the stellar mass is constant and this derivative falls to zero.
        a = model.scale
        mass = model.enclosed.sum(axis=0) + model.q * (grid / np.hypot(grid, a)) ** 3
        derivative = (grid / np.hypot(grid, a)) ** 3 / (np.hypot(grid, a) ** 4 * mass)
        assert np.max(np.diff(derivative)) / derivative[0] < 1.0e-6
    return mass_err, slope


def main():
    rows = []
    for host in HOSTS:
        original = load_models(host)[0]
        for q in FRACTIONS:
            for a in (0.0, PLUMMER) if q else (0.0,):
                m, n, err, half = solve(original, q, a)
                relative, slope = check(m)
                rows.append(
                    dict(
                        host=host,
                        q=q,
                        input_scale=a,
                        scale=m.scale,
                        iterations=n,
                        max_mass_change=err,
                        half_over_initial=half,
                        edge_over_half=m.r[-1],
                        projected_mass_error=relative,
                        inner_slope=slope,
                    )
                )
        print(host, "checked", flush=True)
    write_rows(HERE / "model_checks.csv", rows)
    host = load_models(HOSTS[0])[0]
    r = np.geomspace(0.001, 3.5, 240)

    def compare(m, b):
        errors = []
        for j in [1, 2]:
            for i in range(3):
                v1 = np.interp(r, m.r, m.variance[j, i])
                v2 = np.interp(r, b.r, b.variance[j, i])
                errors.append(np.max(abs(v1 / v2 - 1)))
        return float(max(errors))

    null = solve(host, 0.0)[0]
    diff = compare(host, null)
    assert diff < 0.002
    changes = []
    for a in [0.0, PLUMMER]:
        base = solve(host, 0.005, a)[0]
        fine = solve(host, 0.005, a, points=3001, order=96)[0]
        changes.append(compare(base, fine))
    assert max(changes) < 0.0015
    checks = dict(
        null_variance_difference=diff,
        refined_variance_differences=changes,
        projected_mass_error=max(x["projected_mass_error"] for x in rows),
        models=len(rows),
    )
    print(checks)
    (HERE / "numerics.json").write_text(json.dumps(checks, indent=2) + "\n")


if __name__ == "__main__":
    main()
