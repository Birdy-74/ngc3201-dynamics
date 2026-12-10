"""Unbinned likelihood of sky position, two proper motions and (when present) RV.

For each star integrate the stellar DF over line-of-sight depth and over the
uncertain true velocity. The same numerical integration points are used for
every candidate model to make likelihood differences reproducible.
"""

import numpy as np
from scipy.special import ndtri, logsumexp
from scipy.stats import qmc

from mock_gaia import APERTURE, BRIGHT_LIMIT, Scales, detected_fraction, selection


class ProjectedLikelihood:
    """Condition on observed magnitudes, the number detected and the RV mask.

    centre is the candidate cluster centre in units of the Plummer radius,
    measured relative to the survey pointing. Input columns use observable units.
    """

    def __init__(self, catalogue, scales=Scales(), centre=(0.0, 0.0), power=9, seed=701):
        if not (4 <= power <= 16):
            raise ValueError("Use a Sobol power from 4 to 16 (samples per star = 2**power).")
        self.centre = tuple(centre)
        self.scales = scales
        x_field = catalogue["east_arcsec"] / scales.arcsec
        y_field = catalogue["north_arcsec"] / scales.arcsec
        self.field_radius = np.hypot(x_field, y_field)
        self.faint = catalogue["g_mag"] > BRIGHT_LIMIT
        if (
            not len(catalogue)
            or not np.all(np.isfinite(self.field_radius))
            or not np.all(np.isfinite(catalogue["g_mag"]))
            or np.any(self.field_radius > APERTURE)
        ):
            raise ValueError(
                "Expected finite positions and magnitudes inside the survey footprint."
            )
        x, y = x_field - centre[0], y_field - centre[1]
        R = np.hypot(x, y)

        # Randomised quasi-Monte Carlo in four dimensions: depth, two PM errors,
        # and one RV error (or an unmeasured RV). Use an independent shift per star.
        unit = qmc.Sobol(4, scramble=True, seed=seed).random_base2(power)
        shifts = np.random.default_rng(seed + 1).random((len(R), 1, 4))
        draws = np.clip((unit[None, :, :] + shifts) % 1, 1e-12, 1 - 1e-12)
        z, depth_pdf = _depth_proposal(draws[:, :, 0], R)

        # A broad normal envelope proposes plausible velocities even for a very
        # noisy measurement. Its arbitrary scale cancels in the importance ratio.
        s2 = 0.30 / np.hypot(1, R) + 0.012 / (R + 0.035)
        v, log_evidence = _velocity_proposal(catalogue, scales, s2, ndtri(draws[:, :, 1:]))
        vx, vy, vz = v.transpose(2, 0, 1)
        self.r = np.hypot(R[:, None], z)
        self.kinetic = (vx * vx + vy * vy + vz * vz) / 2
        # L² = |r cross v|², stable even for nearly radial motion.
        self.L2 = (
            (y[:, None] * vz - z * vy) ** 2
            + (z * vx - x[:, None] * vz) ** 2
            + (x[:, None] * vy - y[:, None] * vx) ** 2
        )
        log_envelope = -1.5 * np.log(2 * np.pi * s2[:, None]) - self.kinetic / s2[:, None]
        self.log_weight = -np.log(depth_pdf) - log_envelope
        # Convert densities back to per arcsec², per (mas/yr)² and, if measured,
        # per km/s. These constants cancel in comparisons at fixed distance/mass.
        self.log_factor = (
            log_evidence
            + np.log(selection(self.field_radius, self.faint))
            - 2 * np.log(scales.arcsec * scales.masyr)
            - np.isfinite(catalogue["rv_kms"]) * np.log(scales.kms)
        )
        self._potential = None

    def per_star(self, model):
        # Reuse the energy and spatial selection integral while scanning anisotropy
        # at fixed mass profile. The model's DF alone changes across those rows.
        if self._potential != model.potential:
            self._eps = model.potential.psi(self.r) - self.kinetic
            fraction = detected_fraction(model.potential, self.centre)
            self._log_detected = np.log(fraction[self.faint.astype(int)])
            self._potential = model.potential
        f = model.phase_density(self._eps, self.L2)
        log_f = np.full_like(f, -np.inf)
        np.log(f, where=f > 0, out=log_f)
        # Dividing by the selected fraction normalises the *joint* position and
        # velocity density. The rho(R,z) factor is already present inside f.
        result = (
            logsumexp(self.log_weight + log_f, axis=1)
            - np.log(f.shape[1])
            + self.log_factor
            - self._log_detected
        )
        if not np.all(np.isfinite(result)):
            raise ValueError(
                "No resolved likelihood for a star. Check membership, errors or quadrature depth."
            )
        return result

    def __call__(self, model):
        return float(self.per_star(model).sum())


def _depth_proposal(u, R):
    """Mixture of two Cauchy depths, covering the extended envelope and a possible cusp."""
    broad = np.hypot(1, R[:, None])
    narrow = np.maximum(R[:, None], 1e-5)
    scale = np.where(u < 0.5, broad, narrow)
    z = scale * np.tan(np.pi * ((2 * u) % 1 - 0.5))
    pdf = (broad / (broad * broad + z * z) + narrow / (narrow * narrow + z * z)) / (2 * np.pi)
    return z, pdf


def _velocity_proposal(catalogue, scales, s2, normals):
    """Condition a Gaussian integration proposal on each star's measured velocity.

    Write q0(v)=N(0,s²I) and let p(y|v) be the actual Gaussian error law.
    q0(v) p(y|v) = q(v|y) p0(y) by Bayes' rule. We draw v from q(v|y)
    and weight by p0(y)/q0(v) to integrate the physical DF exactly in the limit
    of many samples. This also handles stars with only two measured components.
    """
    east, north = catalogue["err_e_masyr"] / scales.masyr, catalogue["err_n_masyr"] / scales.masyr
    corr = catalogue["pm_corr"]
    pm = np.column_stack((catalogue["pm_e_masyr"], catalogue["pm_n_masyr"])) / scales.masyr
    rv, erv = catalogue["rv_kms"] / scales.kms, catalogue["err_rv_kms"] / scales.kms
    measured = np.isfinite(rv)
    if (
        not np.all(np.isfinite(np.column_stack((pm, east, north, corr))))
        or np.any(east < 0)
        or np.any(north < 0)
        or np.any(abs(corr) >= 1)
        or np.any(np.isinf(rv))
        or np.any(np.isinf(erv))
        or np.any(np.isfinite(erv) != measured)
        or np.any(erv[measured] < 0)
    ):
        raise ValueError("Invalid proper motions, velocity errors, correlations, or RV mask.")

    # Rotate each measured PM pair into the eigenvectors of its error ellipse.
    covariance = np.empty((len(s2), 2, 2))
    covariance[:, 0, 0], covariance[:, 1, 1] = east**2, north**2
    covariance[:, 0, 1] = covariance[:, 1, 0] = corr * east * north
    variance, axes = np.linalg.eigh(covariance)
    pm_axes = np.einsum("nij,ni->nj", axes, pm)
    total_var = s2[:, None] + variance
    shrink = s2[:, None] / total_var
    mean = shrink * pm_axes
    sd = np.sqrt(shrink * variance)
    draws_axes = mean[:, None, :] + sd[:, None, :] * normals[:, :, :2]
    v = np.empty_like(normals)
    v[:, :, :2] = np.einsum("nij,nsj->nsi", axes, draws_axes)
    log_evidence = -0.5 * np.sum(np.log(2 * np.pi * total_var) + pm_axes**2 / total_var, axis=1)

    # Missing RV: integrate over the entire envelope, with no RV likelihood factor.
    v[:, :, 2] = np.sqrt(s2[:, None]) * normals[:, :, 2]
    total_var = s2[measured] + erv[measured] ** 2
    shrink = s2[measured] / total_var
    v[measured, :, 2] = (shrink * rv[measured])[:, None] + (np.sqrt(shrink) * erv[measured])[
        :, None
    ] * normals[measured, :, 2]
    log_evidence[measured] -= 0.5 * (np.log(2 * np.pi * total_var) + rv[measured] ** 2 / total_var)
    return v, log_evidence
