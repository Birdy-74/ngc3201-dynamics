"""Independent checks of normalization, missing velocities, errors and fast evaluation."""

import unittest
from scipy.integrate import quad
from scipy.special import beta
from individual_fit import *


def rows(n):
    names = "radius_arcmin vR_kms vT_kms vlos_kms errR_kms errT_kms errlos_kms covRT_kms2"
    return np.zeros(n, dtype=[(k, float) for k in names.split()])


def block(s, power=15):
    return Draws(
        s,
        qmc.Sobol(4, scramble=True, seed=274).random_base2(power),
        np.random.default_rng(90).random((len(s), 4)),
    )


class Tests(unittest.TestCase):
    def test_mass_recovery(self):
        # Generate positions first; predict only their velocities. Most RVs are hidden.
        rng = np.random.default_rng(820)
        p = Potential()
        m = Distribution(p, 0.5, resolution=100)
        xyz = p.draw_positions(rng, 1200)
        R = np.hypot(xyz[:, 0], xyz[:, 1])
        cos, sin = xyz[:, 0] / R, xyz[:, 1] / R
        v = m.draw_velocities(rng, xyz) * REF.kms
        s = rows(len(R))
        s["radius_arcmin"] = R * REF.arcsec / 60
        n1, n2, n3 = rng.normal(size=(3, len(R)))
        s["errR_kms"], s["errT_kms"], s["covRT_kms2"] = 0.8, 1.3, 0.8 * 1.3 * 0.4
        s["vR_kms"] = cos * v[:, 0] + sin * v[:, 1] + 0.8 * n1
        s["vT_kms"] = -sin * v[:, 0] + cos * v[:, 1] + 1.3 * (0.4 * n1 + np.sqrt(0.84) * n2)
        s["vlos_kms"] = s["errlos_kms"] = np.nan
        s["vlos_kms"][::6] = v[::6, 2] + n3[::6]
        s["errlos_kms"][::6] = 1
        b = block(s, 8)
        masses = np.arange(100000, 230001, 10000)
        scores = [mixed_log(conditional_scores(b, m, mass), b.log_broad).sum() for mass in masses]
        best = masses[np.argmax(scores)]
        print(f"Injected stellar mass {REF.mass_msun:.0f}; recovered {best} solar masses")
        self.assertLessEqual(abs(best - REF.mass_msun), 20000)

    def test_absolute_probability(self):
        # Analytic isotropic Plummer DF integrated by an independent 1D quadrature.
        # R=5.5 lies outside the mock survey. The conditional probability still exists.
        p = Potential()
        model = Distribution(p, 0.0, resolution=100)
        for R in [0.4, 5.5]:
            s = rows(2)
            s["radius_arcmin"] = R * REF.arcsec / 60
            x, y, z = 0.11, -0.13, 0.19
            s["vR_kms"], s["vT_kms"] = x * REF.kms, y * REF.kms
            s["vlos_kms"] = [np.nan, z * REF.kms]
            s["errlos_kms"] = [np.nan, 1e-8]
            s["errR_kms"] = s["errT_kms"] = 1e-8
            exact = []
            for has_rv in (False, True):
                k = (x * x + y * y + has_rv * z * z) / 2

                def integrand(depth):
                    eps = max(1 / np.sqrt(1 + R * R + depth * depth) - k, 0.0)
                    return eps**3.5 if has_rv else np.sqrt(2) * beta(0.5, 4.5) * eps**4

                norm = 24 * np.sqrt(2) / (7 * np.pi**3)
                exact.append(
                    2
                    * norm
                    * quad(integrand, 0, np.sqrt(k**-2 - 1 - R * R))[0]
                    / (p.surface(R) * REF.kms ** (2 + int(has_rv)))
                )
            np.testing.assert_allclose(
                conditional_scores(block(s), model, REF.mass_msun), exact, rtol=0.002
            )

    def test_covariance_and_mass_scaling(self):
        from mock_gaia import CATALOG_FIELDS, detected_fraction, selection
        from cluster_likelihood import ProjectedLikelihood

        # At known R divide the independently evaluated mock joint likelihood by
        # its selected position density. It should agree for other mass scales too.
        s = rows(2)
        R = 0.77
        s["radius_arcmin"] = R * REF.arcsec / 60
        s["vR_kms"] = [4, 2]
        s["vT_kms"] = [3, -2]
        s["errR_kms"] = 1
        s["errT_kms"] = 2
        s["covRT_kms2"] = 1.5
        s["vlos_kms"] = [4, np.nan]
        s["errlos_kms"] = [2, np.nan]
        k = REF.kms / REF.masyr
        c = np.zeros(2, dtype=[(key, float) for key in CATALOG_FIELDS])
        c["east_arcsec"] = R * REF.arcsec
        c["g_mag"] = 15
        c["pm_corr"] = 0.75
        for out, name in [
            ("pm_e_masyr", "vR_kms"),
            ("pm_n_masyr", "vT_kms"),
            ("err_e_masyr", "errR_kms"),
            ("err_n_masyr", "errT_kms"),
        ]:
            c[out] = s[name] / k
        c["rv_kms"] = s["vlos_kms"]
        c["err_rv_kms"] = s["errlos_kms"]
        p = Potential(bh=0.02)
        m = Distribution(p, 0.5, resolution=100)
        M = 123000.0
        other = ProjectedLikelihood(c, Scales(M, HALF_LIGHT, DISTANCE), power=15)
        norm = p.surface(R) * selection(R, False) / (REF.arcsec**2 * detected_fraction(p)[0])
        expected = np.exp(other.per_star(m)) / (norm * k * k)
        b = block(s)
        direct = conditional_scores(b, m, M)
        np.testing.assert_allclose(direct, expected, rtol=0.008)
        g = m.g(np.exp(-46.051701859880914 + np.arange(16000) / 256))
        _, fast = next(table_scores(b, [(0.5, g)], M, p.psi(b.r), p.surface(b.R)))
        np.testing.assert_allclose(fast, direct, rtol=0.0001)


if __name__ == "__main__":
    unittest.main(verbosity=2)
