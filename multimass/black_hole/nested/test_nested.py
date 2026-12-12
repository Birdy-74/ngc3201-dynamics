"""Fast checks using only the supplied data. Run directly from the project root."""

import csv
import unittest
import numpy as np
from scipy.integrate import quad
from scipy.special import expit
from dynamics import HERE, HOSTS
from compare import Combined, Hubble, model_for, core, start
from gaia_selection import acceptance
from global_df import Integrator, refined_profile
from published import sersic, GRAVITY, G_TO_PM, KM_PER_PM, DISTANCE
from predict_core import predict, INNER


class Checks(unittest.TestCase):
    def test_disjoint_catalogues(self):
        data = Combined("fixed")
        h = core()
        ids = h["final_gaia_id"]
        common = ids[ids > 0]
        self.assertEqual(len(common), len(np.unique(common)))
        self.assertEqual(len(h), len(np.unique(h["hacks_id"])))
        self.assertFalse(np.isin(data.gaia.s["source_id"], common).any())
        self.assertEqual(
            (len(h), len(data.gaia.s), data.gaia.rv.sum()), (3232, 10880, 427)
        )
        self.assertEqual((h["radius_arcsec"] < INNER).sum(), 372)
        # Even the obvious nonmember within six arcsec remains in the mixture.
        extreme = np.hypot(h["pm_e"], h["pm_n"]) > 15.0
        self.assertTrue(np.any((h["radius_arcsec"] < 6) & extreme))

    def test_noise_scope(self):
        d = Combined("floor").gaia
        expected = (d.s["phot_g_mean_mag"] > 18.0) & (d.s["radius_arcmin"] < 3.0)
        np.testing.assert_array_equal(expected, (d.extra > 0).all(axis=1))
        self.assertEqual(expected.sum(), 2242)
        self.assertEqual(len(Combined("omit_faint").gaia.s), len(d.s) - expected.sum())
        self.assertFalse(np.any(Combined("fixed").gaia.extra))

    def test_speed_acceptance(self):
        # Isotropic special case. Y' B^-1 Y is exponential with mean 2V/B.
        v = np.array([19.0, 50.0, 144.0])
        zero = np.zeros(3)
        err = zero + 4.0
        a = acceptance((err, err, zero), (v, v, zero), 1.3, -0.5)
        ref = [
            quad(
                lambda t: np.exp(-t) * expit(1.3 - 0.5 * np.log1p(2 * t * var / 29.0)),
                0.0,
                np.inf,
            )[0]
            for var in v
        ]
        np.testing.assert_allclose(a, ref, atol=1.0e-6)
        self.assertTrue(np.all(np.diff(a) < 0))

    def test_angular_density_invariant_at_fixed_sky_speed(self):
        # Vary only distance. With no spectra, the implied mass changes but
        # both the velocity density and the measurement errors in mas/yr stay put.
        h = Hubble(core()[::40])
        m = refined_profile(model_for(HOSTS[0], "none", 0.0))
        work = Integrator(h, 8, 1217)
        x = start()
        x[6:8] = 0.0
        y = x.copy()
        y[2] += 0.2
        np.testing.assert_allclose(
            h.score(m, x, work), h.score(m, y, work), atol=1.0e-8
        )
        self.assertAlmostEqual(h.score(m, x).sum(), predict(h, m, x, h.y[:2]), places=7)

    def test_sersic_against_gaussian_virial(self):
        # n=1/2 deprojects to a Gaussian with standard deviation s.
        # Integrating projected velocity variances over that Gaussian must
        # give <v²>/3 = -W/(3M) for unit stellar and central point masses.
        s = 1.4
        R = np.geomspace(1e-6 * s, 9 * s, 601)
        variance = sersic(R, np.sqrt(2 * np.log(2)) * s, 0.5, 0.0)
        weight = R**2 / s**2 * np.exp(-0.5 * (R / s) ** 2)
        actual = np.trapezoid(variance * weight, np.log(R), axis=1)
        expected = np.array([0.5, np.sqrt(2.0)]) * GRAVITY / (3 * np.sqrt(np.pi) * s)
        expected *= (KM_PER_PM / (G_TO_PM * DISTANCE)) ** 2
        np.testing.assert_allclose(actual, expected, rtol=1.0e-6)

    def test_score_accounting(self):
        for name in ["full_checks.csv", "bridge_full.csv"]:
            with (HERE / name).open() as stream:
                for r in csv.DictReader(stream):
                    self.assertAlmostEqual(
                        float(r["loglike"]),
                        float(r["gaia_loglike"]) + float(r["hst_loglike"]),
                        places=7,
                    )
                    if r["sample"] != "gaia":
                        self.assertAlmostEqual(
                            float(r["outer90"]), float(r["gaia_loglike"]), places=7
                        )
        with (HERE / "published.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), 20)
        for r in rows:
            ref = next(
                b
                for b in rows
                if all(b[k] == r[k] for k in ["method", "shape", "refit_stars"])
                and not float(b["central_msun"])
            )
            self.assertAlmostEqual(
                float(r["loss_same_shape"]),
                2 * (float(ref["test_loglike"]) - float(r["test_loglike"])),
            )


if __name__ == "__main__":
    unittest.main()
