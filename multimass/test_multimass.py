"""Independent checks on the selection, geometry, equilibrium and mock generator."""

import unittest
import numpy as np
from scipy.special import roots_legendre

from catalogue import field, final_sample
from fit_king import df_scores, Observations
from mock_brightness import Sightlines, density_3d
from models import library, SHARES, BRIGHT, FAINT
from prepare_observed import DISTANCE
from refine_king import observations
from photometric_masses import tracer_weights


class MultimassChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.models = library()
        cls.obs = observations()
        cls.raw = field()

    def test_same_final_stars(self):
        s = self.raw
        ids = s["source_id"][final_sample(s)]
        np.testing.assert_array_equal(np.sort(ids), np.sort(self.obs.s["source_id"]))
        self.assertEqual(len(ids), 12431)
        self.assertEqual(self.obs.rv.sum(), 494)

    def test_sky_rotation_and_covariance(self):
        p = [10, 6, DISTANCE, 0, 0, 0, 0, 0]
        s = self.obs.s.copy()
        # members.csv prints coordinates to ten significant figures. Restore
        # archive precision before comparing rotations right beside the centre.
        order = np.argsort(self.raw["source_id"])
        indices = order[np.searchsorted(self.raw["source_id"][order], s["source_id"])]
        for key in (
            "ra",
            "dec",
            "pmra",
            "pmdec",
            "pmra_error",
            "pmdec_error",
            "pmra_pmdec_corr",
        ):
            s[key] = self.raw[key][indices]
        g = Observations(s).geometry(p)
        for actual, key in zip(
            g[:4], ("radius_arcmin", "vR_kms", "vT_kms", "vlos_kms")
        ):
            np.testing.assert_allclose(actual, s[key], atol=2e-6)
        for actual, expected in zip(
            g[4:], (s["errR_kms"] ** 2, s["errT_kms"] ** 2, s["covRT_kms2"])
        ):
            np.testing.assert_allclose(actual, expected, atol=2e-6)

    def test_mass_and_velocity_normalization(self):
        for m in self.models:
            mass = np.trapezoid(2 * np.pi * m.r * m.surface, m.r, axis=-1)
            np.testing.assert_allclose(mass, SHARES, rtol=0.015)
        nodes, weights = roots_legendre(128)
        R = np.array([0.05, 0.6, 2.0])
        for i in (0, 16, 34, 57):
            m = self.models[i]
            zmax = np.sqrt(m.rt**2 - R**2)
            z = zmax[:, None] * (nodes + 1) / 2
            for j in (BRIGHT, FAINT):
                # Reconstruct the surface density directly from f(E,L). The
                # stored table was generated separately from LIMEPY's ODE.
                rho = np.interp(np.hypot(R[:, None], z), m.r, density_3d(m, j))
                total = zmax * (rho @ weights)
                np.testing.assert_allclose(
                    total, np.interp(R, m.r, m.surface[j]), rtol=0.005
                )

    def test_null_has_identical_tracer_distributions(self):
        m = next(m for m in self.models if m.delta == 0)
        np.testing.assert_allclose(
            m.surface[FAINT] / SHARES[FAINT],
            m.surface[BRIGHT] / SHARES[BRIGHT],
            rtol=1e-8,
            atol=1e-10,
        )
        np.testing.assert_allclose(
            m.variance[FAINT], m.variance[BRIGHT], rtol=1e-8, atol=1e-10
        )

    def test_colour_weights_preserve_null_likelihood(self):
        obs = Observations(self.obs.s[15:35])
        m = next(m for m in self.models if m.delta == 0)
        par = np.array([10.5, 6.0, 5.0, 0, 0, 0, 0, 0])
        w = tracer_weights(np.linspace(0.15, 1.5, len(obs.s)))
        np.testing.assert_allclose(w.sum(axis=1), 1)
        self.assertTrue(np.all(w >= 0))
        original = df_scores(obs, m, par, [par[:2]], 8, 77).sum()
        coloured = Observations(obs.s, w)
        self.assertAlmostEqual(
            df_scores(coloured, m, par, [par[:2]], 8, 77).sum(), original, places=7
        )

    def test_velocity_draws_match_all_three_projected_moments(self):
        m = self.models[16]
        for j in (BRIGHT, FAINT):
            R = 0.7
            rays = Sightlines(m, j, np.full(6000, R))
            vel = rays.velocities(np.random.default_rng(520 + j))
            expected = np.array([np.interp(R, m.r, v) for v in m.variance[j]])
            np.testing.assert_allclose(vel.var(axis=0), expected, rtol=0.065)
            self.assertTrue(np.all(abs(vel.mean(axis=0)) < 0.04 * np.sqrt(expected)))

    def test_scale_reuse_is_a_change_of_variables(self):
        # Different depth proposals give the same conditional likelihood.
        obs = Observations(self.obs.s[15:35])
        p = np.array([10.5, 6.0, 5.0, 0, 0, 0, 0, 0])
        other = p.copy()
        other[1] = 6.3
        m = self.models[16]
        a = df_scores(obs, m, p, [other[:2]], 12, 921)
        b = df_scores(obs, m, other, [other[:2]], 12, 921)
        np.testing.assert_allclose(a, b, atol=0.035, rtol=0)


if __name__ == "__main__":
    unittest.main()
