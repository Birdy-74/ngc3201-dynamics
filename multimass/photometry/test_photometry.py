"""Checks on source identities, calibration, sky coverage and recovery."""

import json
import unittest

import numpy as np

from colours import Calibration, hugs, ms_mag, ms_mass
from profiles import EDGES, HERE, LABELS, measured_bins, overlap, footprint, read
from masses import samples
from images import RINGS, measure, patches, unresolved
from recovery import compare, fit, infer, photometry_bins, replicate, response


class Photometry(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cal = Calibration()

    def test_catalogue_identity_and_probabilities(self):
        for stars in samples(self.cal):
            d = read(stars.name.lower() + "_masses.csv.gz")
            ids = d[d.dtype.names[0]]
            np.testing.assert_array_equal(ids, stars.ids)
            self.assertEqual(len(ids), len(np.unique(ids)))
            np.testing.assert_allclose(d["radius_arcsec"], stars.radius, atol=6e-7)
            ok = d["usable"] == 1
            self.assertTrue(np.all(np.isnan(d["primary"][~ok])))
            self.assertTrue(np.all(d["system"][ok] >= d["primary"][ok]))
            self.assertTrue(np.all(d["min_distance"][ok] <= 3))
            self.assertTrue(np.all(d["primary_p16"][ok] <= d["primary_p50"][ok]))
            self.assertTrue(np.all(d["primary_p50"][ok] <= d["primary_p84"][ok]))
            total = sum(d[k][ok] for k in ("p_low", "p_middle", "p_high", "p_evolved"))
            self.assertTrue(np.all((total >= 0) & (total <= 1.000003)))

    def test_coordinates_and_colour(self):
        xy = np.array([[5001, 5001], [3000, 4100], [6507, 5223]])
        np.testing.assert_allclose(self.cal.pixels(self.cal.sky(xy)), xy)
        h = hugs()
        self.assertEqual(len(h), 33470)
        self.assertEqual(len(np.unique(h["hugs_id"])), len(h))
        before, after = np.array(
            json.loads((HERE / "calibration.json").read_text())[
                "split_colour_scatter_before_after"
            ]
        ).T
        self.assertTrue(np.all(after < 0.8 * before))

    def test_mass_edges_and_unresolved_light(self):
        for tag in ("acs", "poor", "old"):
            for d in [4.64, 4.8, 5.05]:
                mags = ms_mag(EDGES, tag, d)
                self.assertTrue((np.diff(mags) < 0).all())
                np.testing.assert_allclose(ms_mass(mags, tag, d), EDGES)
        v = ms_mag(EDGES)
        brighter, c = unresolved(v, self.cal, np.ones(len(v)))
        np.testing.assert_allclose(brighter, v - 2.5 * np.log10(2))
        np.testing.assert_allclose(c, self.cal.colour(v))

    def test_footprints_and_published_counts(self):
        p = read("corrected_profiles.csv")
        self.assertEqual(len(p), 7)
        for i, (field, inner, outer, raw) in enumerate(measured_bins()):
            M = overlap(raw)
            self.assertTrue(np.all((M >= 0) & (M <= 1)))
            self.assertTrue(np.all(M.sum(axis=0) <= 1 + 1e-12))
            if field == "allcomb":
                np.testing.assert_allclose(M, np.rint(M))
            area, _, fraction = footprint(field, inner, outer, 1229, power=17)
            self.assertLess(abs(area / p["area_arcmin2"][i] - 1), 0.005)
            if outer <= 1.5:
                self.assertAlmostEqual(fraction, 1.0)
            if field == "Piotto":
                self.assertLess(fraction, 0.15)
            # Multiplying by the covered area must return the source's
            # completeness-corrected counts, with no second correction.
            values = np.array([p[key + "_per_arcmin2"][i] for key in LABELS])
            np.testing.assert_allclose(values * p["area_arcmin2"][i], M @ raw["N"])

    def test_sky_subtracted_aperture(self):
        # Same star measured on two different, perfectly flat backgrounds.
        y, x = np.mgrid[-12:13, -12:13]
        star = 500 * np.exp(-(x * x + y * y) / 2.2)
        test = np.stack([star + 5, star + 1000])
        f, h, ok = measure(patches(test, np.array([[12, 12]])))
        self.assertTrue(ok[0])
        self.assertLess(h[0], 0.2)
        np.testing.assert_allclose(f[0], f[1])

    def test_inversion_includes_migration(self):
        # One of ten brighter sources scatters faint, two faint ones scatter
        # bright, and the two groups suffer different losses.
        edges = np.array([1.0, 2.0, 3.0])
        truth = np.repeat([1.5, 2.5], 10)
        observed = np.repeat([1.5, 2.5, 1.5, 2.5], [7, 3, 2, 8])
        keep = np.tile(np.arange(10), 2) < np.repeat([8, 6], 10)
        M, n = response(truth, observed, keep, edges)
        np.testing.assert_allclose(M, [[0.7, 0.2], [0.1, 0.4]])
        x = np.array([55.0, 110.0])
        np.testing.assert_allclose(infer(M @ x, M, iterations=150), x, rtol=1.0e-7)
        np.testing.assert_allclose(infer(x, np.eye(2)), x)
        b = replicate(
            np.random.default_rng(444), np.array([1000, 2000]), np.eye(2), n, 1000
        )
        np.testing.assert_allclose(b.mean(axis=0), [1000, 2000], rtol=0.01)

    def test_real_images_and_calibration(self):
        with np.load(HERE / "stack_trials.npz") as data:
            s, t = data["sources"], data["trials"]
        self.assertEqual(t.shape, (275000, 11))
        self.assertTrue((t[:, 7] <= t[:, 6]).all())
        self.assertTrue((s[:, 2] < 90).all())
        self.assertTrue(np.isfinite(s).all())
        self.assertTrue(np.isfinite(t).all())
        self.assertEqual(np.unique(s[:, :2], axis=0).shape[0], len(s))
        edges, g = photometry_bins()
        self.assertEqual(g.shape, (3, len(edges) - 1))
        self.assertTrue((g.sum(axis=0) <= 1).all())
        for i, lo in enumerate(RINGS[:-1]):
            ring = (t[:, 0] >= lo) & (t[:, 0] < RINGS[i + 1])
            self.assertEqual(ring.sum(), 55000)
        raw, x, _ = fit(s, t, self.cal)
        d = read("image_profiles.csv")
        np.testing.assert_allclose(
            raw, np.stack([d[k + "_observed"] for k in LABELS], axis=1)
        )
        np.testing.assert_allclose(
            x, np.stack([d[k + "_corrected"] for k in LABELS], axis=1)
        )
        self.assertAlmostEqual(d["area_arcmin2"].sum(), np.pi * 1.5**2)
        self.assertAlmostEqual(
            compare(x)[2], read("image_contrasts.csv")["ratio_of_ratios"][1]
        )
        holdout = read("holdout.csv")
        planted = holdout["planted_weight"].reshape(-1, 3)
        recovered = holdout["recovered_weight"].reshape(-1, 3)
        self.assertAlmostEqual(compare(planted)[2], 1.0)
        self.assertLess(abs(compare(recovered)[2] - 1.0), 0.05)
        self.assertTrue(np.max(np.abs(holdout["fractional_error"])) < 0.10)
        self.assertTrue(np.max(read("aperture_check.csv")["median_abs606"][:3]) < 0.08)


if __name__ == "__main__":
    unittest.main()
