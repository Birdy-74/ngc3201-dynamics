"""Independent checks with known answers. Run directly, or with python -m unittest."""

import unittest
import csv
import gzip
import hashlib
import json

import numpy as np
from scipy.integrate import quad
from scipy.special import beta as beta_function

from cluster_model import Distribution, Potential
from cluster_likelihood import ProjectedLikelihood
from mock_gaia import CATALOG_FIELDS, Scales, detected_fraction, make_catalogue, selection
from prepare_observed import K, axes_on_sky, correct_perspective
from download_gaia import HERE, RA, DEC


class PhysicsChecks(unittest.TestCase):
    def test_isotropic_plummer(self):
        m = Distribution(Potential(), resolution=80)
        r = np.geomspace(0.016, 21, 45)
        psi = 1 / np.hypot(1, r)
        eps = np.geomspace(0.001, 0.999, 51)
        # These analytic formulae are independent of the numerical density inversion.
        C = 24 * np.sqrt(2) / (7 * np.pi**3)
        np.testing.assert_allclose(m.g(eps), C * eps**3.5, rtol=1e-7)
        rho, sr, st = m.moments(r)
        np.testing.assert_allclose(rho, 3 / (4 * np.pi) * (1 + r * r) ** -2.5, rtol=1e-7)
        np.testing.assert_allclose(sr, psi / 6, rtol=1e-7)
        np.testing.assert_allclose(st, sr, rtol=1e-7)
        projected = np.tile(3 * np.pi / 64 * psi, (3, 1))
        np.testing.assert_allclose(m.projected_variances(r), projected, rtol=1e-7)

    def test_gravity_and_tracer_mass(self):
        for p in [Potential(), Potential(bh=0.025), Potential(dark=0.35)]:
            r = np.geomspace(0.001, 25, 37)
            h = 2e-5 * r
            force = -(p.psi(r + h) - p.psi(r - h)) / (2 * h)
            np.testing.assert_allclose(force, p.mass(r) / r**2, rtol=2e-5)
            stellar_shell = (p.stellar_mass(r + h) - p.stellar_mass(r - h)) / (2 * h)
            np.testing.assert_allclose(stellar_shell, 4 * np.pi * r * r * p.density(r), rtol=1e-6)
            np.testing.assert_allclose(
                (p.mass(5) - p.stellar_mass(5) - p.bh) / p.mass(5), p.dark, atol=1e-12
            )

    def test_fixed_density_and_cusp(self):
        r = np.geomspace(0.0051, 19.7, 27)
        for p in [Potential(), Potential(bh=0.025), Potential(dark=0.35)]:
            for alpha in [-0.75, 0.75]:
                m = Distribution(p, alpha, resolution=100)
                rho, sr, st = m.moments(r, order=140)
                np.testing.assert_allclose(rho, p.density(r), rtol=0.0015)
                self.assertGreater(alpha * (1 - st[-1] / sr[-1]), 0)
        p = Potential(bh=0.025)
        m = Distribution(p, 0, resolution=100)
        # A Bahcall–Wolf density cusp and its high-binding-energy distribution.
        self.assertAlmostEqual(
            np.log(p.density(1e-6) / p.density(1e-5)) / np.log(10), 1.75, places=3
        )
        self.assertAlmostEqual(np.log(m.g(1000) / m.g(500)) / np.log(2), 0.25, delta=0.012)

    def test_velocity_draws(self):
        m = Distribution(Potential(), 0.6, resolution=80)
        # Place all test stars on the x axis, so vx is radial and vy,vz tangential.
        xyz = np.tile([1.5, 0, 0], (7500, 1))
        v = m.draw_velocities(np.random.default_rng(73), xyz)
        _, sr, st = m.moments(1.5)
        np.testing.assert_allclose(np.mean(v * v, axis=0), [sr, st, st], rtol=0.055)

    def test_projected_likelihood_with_and_without_rv(self):
        # Zero measurement errors allow an independent integral of the analytic Plummer DF.
        s, p = Scales(), Potential()
        cat = np.zeros(2, dtype=[(k, "f8") for k in CATALOG_FIELDS])
        R, vx, vy, vz = 0.65, 0.21, -0.15, 0.25
        cat["g_mag"], cat["east_arcsec"] = 16, R * s.arcsec
        cat["pm_e_masyr"], cat["pm_n_masyr"] = vx * s.masyr, vy * s.masyr
        cat["rv_kms"] = [vz * s.kms, np.nan]
        cat["err_rv_kms"] = [0, np.nan]
        C = 24 * np.sqrt(2) / (7 * np.pi**3)
        normalization = selection(R, False) / (detected_fraction(p)[0] * s.arcsec**2 * s.masyr**2)
        expected = []
        for measured in [True, False]:
            kinetic = (vx * vx + vy * vy + (vz * vz if measured else 0)) / 2
            zmax = np.sqrt(kinetic**-2 - 1 - R * R)

            def at_depth(z):
                eps = max(1 / np.sqrt(1 + R * R + z * z) - kinetic, 0)
                if measured:
                    return C * eps**3.5 / s.kms
                # Integral of C*(eps-vz²/2)^(7/2) over both signs of unobserved vz.
                return C * np.sqrt(2) * eps**4 * beta_function(0.5, 4.5)

            expected.append(2 * normalization * quad(at_depth, 0, zmax)[0])
        actual = ProjectedLikelihood(cat, power=14)(Distribution(p, resolution=80))
        self.assertAlmostEqual(actual, sum(np.log(expected)), delta=0.002)
        single = ProjectedLikelihood(cat, power=14).per_star(Distribution(p, resolution=80))
        np.testing.assert_allclose(np.exp(single), expected, rtol=0.002)

    def test_mock_reproducible_and_rv_mask(self):
        m = Distribution(Potential(), 0.375, resolution=70)
        a, b = [make_catalogue(m, 180, 42) for _ in range(2)]
        for name in a.dtype.names:
            np.testing.assert_equal(a[name], b[name])
        self.assertTrue(np.array_equal(np.isnan(a["rv_kms"]), np.isnan(a["err_rv_kms"])))
        self.assertTrue(0 < np.isfinite(a["rv_kms"]).sum() < len(a))

    def test_perspective_contraction(self):
        # Every star has the same 3D space velocity. Their apparent PMs still
        # differ because of perspective. Correcting it must recover zero everywhere.
        n = 15
        ra = RA + np.r_[np.zeros(n - 2), -0.2, 0.2]
        dec = DEC + np.r_[np.zeros(n - 2), -0.1, 0.15]
        e, north, sight = axes_on_sky(RA, DEC)
        bulk = 8.3 * K * e - 2 * K * north + 494 * sight
        e, north, sight = axes_on_sky(ra, dec)
        stars = dict(
            ra=ra,
            dec=dec,
            pmra=e @ bulk / K,
            pmdec=north @ bulk / K,
            radial_velocity=sight @ bulk,
            prob=np.ones(n),
            ruwe=np.ones(n),
            pmra_error=np.full(n, 0.03),
            pmdec_error=np.full(n, 0.04),
            pmra_pmdec_corr=np.full(n, -0.15),
            radial_velocity_error=np.full(n, 1.0),
        )
        result, estimated = correct_perspective(stars)
        np.testing.assert_allclose(estimated, [8.3, -2, 494], atol=1e-11)
        for name in ("vR_kms", "vT_kms", "vlos_kms"):
            np.testing.assert_allclose(result[name], 0, atol=1e-9)
        self.assertGreater(abs(stars["pmra"][-1] - 8.3) * K, 0.5)

    def test_observed_dispersion_estimator(self):
        from fit_observed import fit_dispersion

        rng = np.random.default_rng(821)
        err = rng.uniform(0.4, 3, 1800)
        v = rng.normal(1.4, np.hypot(err, 4.2))
        v[::50] = rng.normal(1.4, 80, len(v[::50]))
        mu, sigma, lo, hi = fit_dispersion(v, err)
        self.assertAlmostEqual(mu, 1.4, delta=0.25)
        self.assertAlmostEqual(sigma, 4.2, delta=0.3)
        self.assertTrue(lo < sigma < hi)

    def test_selection_with_displaced_centre(self):
        p = Potential(bh=0.025)
        xyz = p.draw_positions(np.random.default_rng(640), 200_000)
        offset = (0.06, 0.0)
        survey_radius = np.hypot(xyz[:, 0] + offset[0], xyz[:, 1] + offset[1])
        monte_carlo = [selection(survey_radius, faint).mean() for faint in (False, True)]
        np.testing.assert_allclose(detected_fraction(p, offset), monte_carlo, atol=0.0025)

    def test_archived_observations(self):
        # Recheck the bytes, inclusion of PM-only stars, and exact cross-release IDs
        # entirely offline. A float cannot represent every 19-digit Gaia source ID.
        d = HERE / "observed"
        report = json.loads((d / "provenance.json").read_text())
        for name in ("field", "outer_field", "neighbours"):
            table = gzip.decompress((d / f"{name}.csv.gz").read_bytes())
            self.assertEqual(hashlib.sha256(table).hexdigest(), report[name]["sha256_uncompressed"])
            self.assertEqual(len(table.splitlines()) - 1, report[name]["rows"])
        with (d / "members.csv").open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(set(r["source_id"] for r in rows)), len(rows))
        self.assertTrue(any(int(r["source_id"]) != int(r["dr3_source_id"]) for r in rows))
        self.assertTrue(any(np.isnan(float(r["vlos_kms"])) for r in rows))


if __name__ == "__main__":
    unittest.main(verbosity=2)
