"""Check mass, velocity normalization, cusp physics and the independent mock sampler."""

import json
import numpy as np
from scipy.integrate import simpson
from equilibrium import HERE, FAMILIES, library, load_models, velocity_integrals
from mock_survey import FAINT, BRIGHT, FixedSightlines, local_velocities


def run():
    baseline = load_models()
    reference = library()[int(baseline[0].base_id)]
    # Compare two separate solvers for the original, black-hole-free equilibrium.
    R = np.geomspace(0.001, 2.0, 100)
    discrepancies = []
    for old, new in [
        (reference.surface, baseline[0].surface),
        (
            reference.variance.reshape(-1, len(reference.r)),
            baseline[0].variance.reshape(-1, len(baseline[0].r)),
        ),
    ]:
        for original, rebuilt in zip(old, new):
            lhs = np.interp(R, baseline[0].r, rebuilt)
            rhs = np.interp(R, reference.r, original)
            discrepancies.append(np.max(abs(lhs / rhs - 1)))
    worst = dict(
        null_reference_relative=max(discrepancies),
        stellar_mass_absolute=0.0,
        half_mass_absolute=0.0,
        projected_mass_relative=0.0,
        cusp_slope_absolute=0.0,
        kepler_variance_relative=0.0,
    )
    count = 0
    for label, *_ in FAMILIES:
        for model in load_models(label):
            r = model.r
            count += 1
            assert np.isfinite(model.surface).all() and np.min(model.variance) >= 0
            assert model.potential(r[-1] * 1.01) == 0
            assert (
                np.isinf(model.potential(0.0))
                if model.q
                else np.isfinite(model.potential(0.0))
            )
            mass = simpson(2 * np.pi * r[None, :] * model.surface, x=r, axis=1)
            worst["stellar_mass_absolute"] = max(
                worst["stellar_mass_absolute"],
                np.max(abs(model.enclosed[:, -1] - model.shares)),
            )
            worst["half_mass_absolute"] = max(
                worst["half_mass_absolute"],
                abs(np.interp(1.0, r, model.enclosed.sum(axis=0)) - 0.5),
            )
            worst["projected_mass_relative"] = max(
                worst["projected_mass_relative"], np.max(abs(mass / model.shares - 1))
            )
            if model.q:
                rr = np.array([5e-8, 1e-7])
                rho, pr, _ = velocity_integrals(
                    rr,
                    model.potential(rr),
                    model.join,
                    model.s2,
                    model.ra,
                    model.A,
                    True,
                    model.power,
                )
                slope = -np.log(rho[1] / rho[0]) / np.log(2.0)
                gamma = 1.5 + model.power
                worst["cusp_slope_absolute"] = max(
                    worst["cusp_slope_absolute"], np.max(abs(slope - gamma))
                )
                ratio = (pr / rho) * rr[:, None] * (1 + gamma) / model.q
                worst["kepler_variance_relative"] = max(
                    worst["kepler_variance_relative"], np.max(abs(ratio - 1))
                )
    for (key, value), limit in zip(
        worst.items(), [0.007, 3e-5, 0.0005, 0.003, 0.003, 0.003]
    ):
        assert value < limit, (key, value, limit)
    rng = np.random.default_rng(88123)
    comparisons = []
    for m, j, R in [
        (baseline[0], FAINT, 0.1),
        (baseline[5], BRIGHT, 0.002),
        (baseline[-1], FAINT, 0.12),
    ]:
        sight = FixedSightlines(m, j, np.array([R]))
        n = 80000
        z = np.interp(rng.random(n), sight.cdf[0], sight.z[0]) * rng.choice(
            [-1.0, 1.0], n
        )
        r = np.hypot(R, z)
        vr, va, vt = local_velocities(m, j, r, rng).T
        squared = np.square([(R * vr + z * va) / r, vt, (z * vr - R * va) / r])
        expected = np.array([np.interp(R, m.r, axis) for axis in m.variance[j]])
        residual = (squared.mean(axis=1) - expected) / (
            squared.std(axis=1, ddof=1) / np.sqrt(n)
        )
        assert np.max(abs(residual)) < 5, (m.q, j, R, residual)
        comparisons.append(
            dict(
                q=float(m.q),
                group=j,
                R=R,
                stars=n,
                variance_residual_in_mc_errors=residual.tolist(),
            )
        )
    result = dict(equilibria=count, maximum_errors=worst, sampled_moments=comparisons)
    (HERE / "validation.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    run()
