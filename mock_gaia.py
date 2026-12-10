"""Make a mock catalogue in observable units from a spherical distribution function."""

from dataclasses import dataclass

import numpy as np
from scipy.special import expit

from cluster_model import unit_quadrature


@dataclass(frozen=True)
class Scales:
    mass_msun: float = 100_000.0
    radius_pc: float = 3.0
    distance_kpc: float = 5.0

    def __post_init__(self):
        if not all(
            np.isfinite(x) and x > 0 for x in (self.mass_msun, self.radius_pc, self.distance_kpc)
        ):
            raise ValueError("Mass, scale radius and distance must be finite and positive.")

    @property
    def kms(self):
        # sqrt(G M_star / b), with G in pc (km/s)^2 / solar mass.
        return np.sqrt(4.30091e-3 * self.mass_msun / self.radius_pc)

    @property
    def arcsec(self):
        return 206264.806 * self.radius_pc / (1000 * self.distance_kpc)

    @property
    def masyr(self):
        # At distance D kpc, 1 mas/yr corresponds to 4.74047 D km/s.
        return self.kms / (4.74047 * self.distance_kpc)


APERTURE = 5.0  # radius around the survey pointing in units of b
BRIGHT_LIMIT = 17.0
CATALOG_FIELDS = (
    "east_arcsec",
    "north_arcsec",
    "g_mag",
    "pm_e_masyr",
    "pm_n_masyr",
    "err_e_masyr",
    "err_n_masyr",
    "pm_corr",
    "rv_kms",
    "err_rv_kms",
)


def selection(radius, faint):
    """Assumed detection probability for the mock, relative to the survey pointing."""
    central_loss = np.where(faint, 0.65, 0.25)
    return (radius <= APERTURE) * (1 - central_loss * np.exp(-0.5 * (radius / 0.35) ** 2))


def detected_fraction(potential, centre=(0.0, 0.0)):
    """Integrate selection times Sigma over the aperture, for bright and faint stars.

    The survey pointing stays fixed when we try a different cluster centre.
    """
    u, weights = unit_quadrature(96)
    radius = APERTURE * u
    offset = np.hypot(*centre)
    if offset == 0:
        mean_surface = potential.surface(radius)
    else:
        phi = np.pi * (np.arange(96) + 0.5) / 96
        true_R = np.sqrt(
            radius[:, None] ** 2 + offset**2 - 2 * radius[:, None] * offset * np.cos(phi)
        )
        mean_surface = potential.surface(true_R).mean(axis=1)
    ring_mass = 2 * np.pi * radius * mean_surface * APERTURE * weights
    return np.array([ring_mass @ selection(radius, faint) for faint in (False, True)])


def pm_errors(g):
    """DR4 core-astrometry median formal errors (mas/yr), ESA Table 4.7."""
    magnitude = np.arange(12.0, 22.0)
    east = [0.0046, 0.0048, 0.0067, 0.0101, 0.0161, 0.0268, 0.048, 0.096, 0.216, 1.024]
    north = [0.0039, 0.0040, 0.0057, 0.0085, 0.0137, 0.0228, 0.040, 0.080, 0.176, 0.968]
    return np.array([np.exp(np.interp(g, magnitude, np.log(errors))) for errors in (east, north)])


def make_catalogue(model, n, seed, scales=Scales()):
    """Sample cluster members, apply the footprint and crowding, then add errors.

    No latent radii or true velocities are returned to the fitter. Magnitudes
    are independent of dynamics in this single-mass experiment.
    """
    if n < 1:
        raise ValueError("Need at least one star.")
    rng = np.random.default_rng(seed)
    positions, magnitudes = [], []
    remaining = n
    while remaining:
        # Sample the cumulative luminosity law dN/dG proportional to 10^(0.23 G).
        batch = remaining + 32
        g = np.log10(rng.uniform(10 ** (0.23 * 13), 10 ** (0.23 * 20.2), batch)) / 0.23
        xyz = model.potential.draw_positions(rng, batch)
        radius = np.hypot(xyz[:, 0], xyz[:, 1])
        keep = rng.random(batch) < selection(radius, g > BRIGHT_LIMIT)
        positions.append(xyz[keep][:remaining])
        magnitudes.append(g[keep][:remaining])
        remaining -= len(positions[-1])
    xyz = np.concatenate(positions)
    g = np.concatenate(magnitudes)
    velocity = model.draw_velocities(rng, xyz)

    # A synthetic per-star scatter and correlation represent differing scan coverage.
    err_e, err_n = pm_errors(g) * rng.lognormal(0, 0.15, n)
    corr = rng.uniform(-0.35, 0.35, n)
    noise_e, noise_n = rng.standard_normal((2, n))
    pm_e = velocity[:, 0] * scales.masyr + err_e * noise_e
    pm_n = velocity[:, 1] * scales.masyr + err_n * (corr * noise_e + np.sqrt(1 - corr**2) * noise_n)

    # An illustrative cool-star RVS selection, with coverage falling towards G=17.
    # G_RVS=G-1 and this completeness curve are controllable mock assumptions.
    has_rv = (g <= 17) & (rng.random(n) < 0.68 * expit((16.3 - g) / 0.45))
    grvs = g - 1.0
    err_rv = np.exp(
        np.interp(
            grvs, [11, 12, 13, 14, 15, 15.35, 16], np.log([0.35, 0.6, 1.0, 2.3, 5.5, 10.0, 13.0])
        )
    )
    rv = velocity[:, 2] * scales.kms + err_rv * rng.standard_normal(n)
    rv[~has_rv] = np.nan
    err_rv[~has_rv] = np.nan

    catalogue = np.empty(n, dtype=[(name, "f8") for name in CATALOG_FIELDS])
    for name, values in zip(
        CATALOG_FIELDS,
        (
            xyz[:, 0] * scales.arcsec,
            xyz[:, 1] * scales.arcsec,
            g,
            pm_e,
            pm_n,
            err_e,
            err_n,
            corr,
            rv,
            err_rv,
        ),
    ):
        catalogue[name] = values
    return catalogue


def save_catalogue(path, catalogue):
    np.savetxt(
        path,
        np.column_stack([catalogue[name] for name in CATALOG_FIELDS]),
        delimiter=",",
        header=",".join(CATALOG_FIELDS),
        comments="",
        fmt="%.12g",
    )


def read_catalogue(path):
    catalogue = np.genfromtxt(path, delimiter=",", names=True, ndmin=1)
    missing = set(CATALOG_FIELDS) - set(catalogue.dtype.names or ())
    if missing:
        raise ValueError(f"Missing input columns: {sorted(missing)}")
    return catalogue
