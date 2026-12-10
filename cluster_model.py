"""Spherical stellar equilibria. Internally G = stellar mass = Plummer radius = 1.

Read Potential first, then Distribution. The former supplies rho and the total
relative potential psi. The latter solves for the stellar f that reproduces rho.
"""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.linalg import lstsq
from scipy.optimize import brentq
from scipy.special import hyp2f1, roots_legendre


@lru_cache(maxsize=32)
def unit_quadrature(n):
    """Nodes and weights for integrating on (0,1)."""
    x, w = roots_legendre(n)
    return (x + 1) / 2, w / 2


def plummer_mass(r, scale):
    return (r / np.hypot(r, scale)) ** 3


@dataclass(frozen=True)
class Potential:
    """bh = M_BH/M_star. dark = dark fraction of radial gravity at r=5.

    Stars have a Plummer envelope. In the BH sequence a fraction of that
    stellar mass is reassigned to a compact gamma=7/4 Dehnen component.
    Each analytic component contributes its own gravity to psi.
    """

    bh: float = 0.0
    dark: float = 0.0
    halo_scale: float = 4.0
    cusp_scale: float = 0.20

    def __post_init__(self):
        if not (
            0 <= self.bh < 1 and 0 <= self.dark < 1 and self.halo_scale > 0 and self.cusp_scale > 0
        ):
            raise ValueError("Require 0 <= bh,dark < 1 and positive scale radii.")

    @property
    def cusp_fraction(self):
        # Explicit modelling choice. Total stellar mass always sums to one.
        return 2 * self.bh / (1 + 2 * self.bh)

    def stellar_mass(self, r):
        r = np.asarray(r)
        cusp = self.cusp_fraction
        return (1 - cusp) * plummer_mass(r, 1) + cusp * (r / (r + self.cusp_scale)) ** 1.25

    @property
    def halo_mass(self):
        baryons_at_five = self.stellar_mass(5) + self.bh
        return self.dark / (1 - self.dark) * baryons_at_five / plummer_mass(5, self.halo_scale)

    def mass(self, r):
        """Enclosed gravitating mass, including the central point mass."""
        return self.stellar_mass(r) + self.bh + self.halo_mass * plummer_mass(r, self.halo_scale)

    def density(self, r):
        """Stellar mass per volume, also the tracer probability per volume."""
        r = np.asarray(r)
        c = self.cusp_fraction
        rho = (1 - c) * (3 / (4 * np.pi)) * (1 + r * r) ** -2.5
        if c:
            s = self.cusp_scale
            rho = rho + c * 1.25 * s / (4 * np.pi * r**1.75 * (r + s) ** 2.25)
        return rho

    def psi(self, r):
        """Positive binding potential with zero at infinity; dpsi/dr = -M(r)/r²."""
        r = np.asarray(r)
        c = self.cusp_fraction
        psi = (1 - c) / np.hypot(r, 1) + self.halo_mass / np.hypot(r, self.halo_scale)
        if self.bh:
            # Dehnen relative potential: [1-(r/(r+s))^(2-gamma)]/[(2-gamma)s].
            s = self.cusp_scale
            psi = psi + c * (-np.expm1(-0.25 * np.log1p(s / r))) / (0.25 * s) + self.bh / r
        return psi

    def surface(self, R, order=64):
        """Projected stellar density Sigma(R) = integral rho(sqrt(R²+z²)) dz."""
        R = np.asarray(R, dtype=float)
        if np.any(R < 0):
            raise ValueError("Projected radius must be nonnegative.")
        c = self.cusp_fraction
        surface = (1 - c) / (np.pi * (1 + R * R) ** 2)
        if c:
            # z=R*tan(theta) removes the infinite upper integration limit.
            u, w = unit_quadrature(order)
            cos_theta = np.cos(np.pi * u / 2)
            # Handle the central ray separately. A r^-7/4 cusp has infinite
            # surface density at exactly R=0, but finite counts in a finite aperture.
            safe_R = np.where(R == 0, 1.0, R)
            r = safe_R[..., None] / cos_theta
            s = self.cusp_scale
            rho_cusp = c * 1.25 * s / (4 * np.pi * r**1.75 * (r + s) ** 2.25)
            surface = np.where(
                R == 0,
                np.inf,
                surface + np.pi * safe_R * np.sum(w * rho_cusp / cos_theta**2, axis=-1),
            )
        return surface

    def draw_positions(self, rng, n):
        """Draw positions from rho by inverting the enclosed mass of each component."""
        u = rng.random(n)
        radius = 1 / np.sqrt(u ** (-2 / 3) - 1)
        in_cusp = rng.random(n) < self.cusp_fraction
        u_cusp = u[in_cusp] ** (1 / 1.25)
        radius[in_cusp] = self.cusp_scale * u_cusp / (1 - u_cusp)
        direction = rng.normal(size=(n, 3))
        direction /= np.linalg.norm(direction, axis=1)[:, None]
        return radius[:, None] * direction


def angular_integral(chi, alpha, moment=0):
    """Integral from 0 to 1 of mu^(2*moment)[1+chi(1-mu²)]^(-alpha) dmu.

    mu=vr/v. The hypergeometric expression is the analytic angular integral.
    Interpolate it in log(1+chi) to avoid repeated special-function calls.
    """
    if alpha == 0:
        return np.full_like(chi, 1 / (2 * moment + 1), dtype=float)
    x, log_integral = _angular_table(alpha, moment)
    t = np.log1p(chi)
    if np.any(t > x[-1]):
        raise ValueError("Angular integral outside tabulated range.")
    return np.exp(np.interp(t, x, log_integral))


@lru_cache(maxsize=128)
def _angular_table(alpha, moment):
    x = np.linspace(0, 80, 16001)
    values = hyp2f1(1, alpha, 1.5 + moment, -np.expm1(x)) / (2 * moment + 1)
    return x, np.log(values)


class Distribution:
    """Cuddeford–Louis stellar f = g(eps) [1 + L²/(2 ra² eps)]^(-alpha).

    eps=psi-v²/2 is positive for bound stars. Supply the same Potential at
    different alpha to keep the stellar density and the gravitational field fixed.
    """

    def __init__(self, potential, alpha=0.0, ra=1.0, resolution=160):
        if not (-1 <= alpha < 1 and ra > 0 and resolution >= 32):
            raise ValueError("Use -1 <= alpha < 1, positive ra and resolution >= 32.")
        self.potential = potential
        self.alpha = float(alpha)
        self.ra = ra
        # rho ~ r^-n in a Keplerian outer field gives g ~ eps^(n-3/2-2 alpha).
        outer_slope = 4 if potential.bh else 5
        self.low_power = outer_slope - 1.5 - 2 * alpha
        edges, radii = self._energy_grid(resolution)
        self.scaled_g = self._invert_density(edges, radii)
        self.energy = edges[1:]

    def _energy_grid(self, n):
        p = self.potential
        host_depth = 1 - p.cusp_fraction + p.halo_mass / p.halo_scale
        low = np.geomspace(1e-5, 0.16, n, endpoint=False)
        main = np.linspace(0.16, 1, n)
        energy = host_depth * np.r_[0, low, main]
        if p.bh:
            # Resolve the transition near the depth of the envelope, then the
            # Keplerian high-binding-energy tail. The cusp has no finite psi(0).
            energy = np.r_[energy, host_depth * (1 + np.geomspace(0.002, 2000, n))]
        # Measure rho halfway across each bin and at its upper edge. Both sets
        # constrain the same continuous g, suppressing alternating-bin solutions.
        probes = np.column_stack(((energy[:-1] + energy[1:]) / 2, energy[1:])).ravel()
        radii = []
        total_mass = 1 + p.halo_mass + p.bh
        for eps in probes:
            if not p.bh and eps == energy[-1]:
                radii.append(0.0)
            else:
                # A spherical system obeys psi(r) <= M_total/r.
                inner = p.bh / (2 * eps) if p.bh else 0.0
                radii.append(brentq(lambda r: p.psi(r) - eps, inner, 1.01 * total_mass / eps))
        return energy, np.asarray(radii)

    def _scale(self, eps):
        if self.potential.bh:
            # High binding: a r^-7/4 density in a point-mass field has g ~ eps^1/4.
            return (eps / (1 + eps)) ** self.low_power * (1 + eps) ** 0.25
        return eps**self.low_power

    def _invert_density(self, edges, radii):
        """Velocity integration is triangular in binding energy (book eqs. 3.59–62).

        At radius r only eps <= psi(r) contributes. Fit a piecewise linear
        g/scale using two density measurements per energy interval.
        """
        widths = np.diff(edges)
        u, w = unit_quadrature(8)
        # eps=right-width*u² resolves the square-root endpoint in the last bin.
        eps = edges[1:, None] - widths[:, None] * u**2
        matrix = np.zeros((len(radii), len(widths)))
        for row, r in enumerate(radii):
            j = row // 2 + 1
            psi = edges[j] if row % 2 else (edges[j - 1] + edges[j]) / 2
            # In the top interval the integration stops at psi, even when it
            # lies halfway to the next knot of g.
            samples = eps[:j].copy()
            span = widths[:j].copy()
            span[-1] = psi - edges[j - 1]
            samples[-1] = psi - span[-1] * u**2
            kinetic = psi - samples
            chi = (r / self.ra) ** 2 * kinetic / samples
            # 4π v² dv integrates over both signs of vr and all azimuths.
            kernel = 4 * np.pi * np.sqrt(2 * kinetic) * angular_integral(chi, self.alpha)
            weight = kernel * self._scale(samples) * (2 * span[:, None] * u * w)
            right = (samples - edges[:j, None]) / widths[:j, None]
            matrix[row, :j] = np.sum(weight * right, axis=1)
            left = np.sum(weight * (1 - right), axis=1)
            matrix[row, : j - 1] += left[1:]
            matrix[row, 0] += left[0]  # use the asymptotic power below the first knot
        # Fit fractional density errors, giving the outskirts and core equal weight.
        matrix /= self.potential.density(radii)[:, None]
        norm = np.linalg.norm(matrix, axis=0)
        values = lstsq(matrix / norm, np.ones(len(radii)), lapack_driver="gelsy")[0] / norm
        if not np.all(np.isfinite(values)) or np.min(values) <= 0:
            raise ValueError("Density inversion gave a nonpositive DF; check model or resolution.")
        return values

    def g(self, eps):
        eps = np.maximum(eps, 0.0)
        return self._scale(eps) * np.interp(eps, self.energy, self.scaled_g)

    def phase_density(self, eps, L2):
        """Evaluate f on bound points; unbound phase space has zero density."""
        eps, L2 = np.broadcast_arrays(eps, L2)
        result = np.zeros(eps.shape)
        ok = eps > 0
        energy = eps[ok]
        result[ok] = self.g(energy) * (1 + L2[ok] / (2 * self.ra**2 * energy)) ** (-self.alpha)
        return result

    def moments(self, r, order=72):
        """Return recovered rho, radial variance, and ONE tangential variance."""
        r = np.asarray(r)
        psi = self.potential.psi(r)[..., None]
        u, w = unit_quadrature(order)
        speed = np.sqrt(2 * psi) * u
        eps = psi * (1 - u * u)
        chi = (r[..., None] / self.ra) ** 2 * u * u / (1 - u * u)
        weight = 4 * np.pi * (2 * psi) ** 1.5 * w * u * u * self.g(eps)
        angular = angular_integral(chi, self.alpha)
        radial = angular_integral(chi, self.alpha, moment=1)
        rho = np.sum(weight * angular, axis=-1)
        sr2 = np.sum(weight * speed**2 * radial, axis=-1) / rho
        st2 = np.sum(weight * speed**2 * (angular - radial), axis=-1) / (2 * rho)
        return rho, sr2, st2

    def projected_variances(self, R, order=64):
        """Sky radial PM, sky tangential PM and line-of-sight variances."""
        R = np.atleast_1d(np.asarray(R, dtype=float))
        if np.any(R <= 0):
            raise ValueError(
                "Evaluate at positive sky radii; the point-mass cusp is singular at R=0."
            )
        u, w = unit_quadrature(order)
        # z=R*sinh(t) resolves both a narrow central cusp and the much wider
        # stellar envelope. By z=10^5 max(1,R) the r^-4 or steeper tail is negligible.
        tmax = np.arcsinh(1e5 * np.maximum(1, R) / R)
        t = tmax[:, None] * u
        cos2 = 1 / np.cosh(t) ** 2  # R²/r², the radial velocity's sky projection factor
        r = R[:, None] * np.cosh(t)
        rho, sr2, st2 = self.moments(r)
        depth_weight = rho * w * r  # dz=r dt; common factors cancel in the average
        depth_weight /= depth_weight.sum(axis=1, keepdims=True)
        radial_part = sr2 - st2
        return np.array(
            [
                np.sum(depth_weight * var, axis=1)
                for var in (st2 + radial_part * cos2, st2, st2 + radial_part * (1 - cos2))
            ]
        )

    def draw_velocities(self, rng, xyz, points=257):
        """Draw actual DF velocities. First sample speed, then its angle to the radius."""
        r = np.linalg.norm(xyz, axis=1)
        psi = self.potential.psi(r)
        u = np.linspace(0, 1, points)  # speed / escape speed
        t = u[1:-1]
        chi = (r[:, None] / self.ra) ** 2 * t * t / (1 - t * t)
        pdf = np.zeros((len(r), points))
        pdf[:, 1:-1] = (
            t * t * self.g(psi[:, None] * (1 - t * t)) * angular_integral(chi, self.alpha)
        )
        speed_fraction = _sample_curves(rng, u, pdf)
        speed = speed_fraction * np.sqrt(2 * psi)

        chi = (r / self.ra) ** 2 * speed_fraction**2 / (1 - speed_fraction**2)
        mu_grid = 1 - (1 - u) ** 3  # extra nodes close to radial trajectories
        pdf_mu = (1 + chi[:, None] * (1 - mu_grid**2)) ** (-self.alpha)
        mu = _sample_curves(rng, mu_grid, pdf_mu) * rng.choice([-1, 1], size=len(r))

        radial = xyz / r[:, None]
        # Cross a random unit direction with e_r to draw an azimuth uniformly.
        tangent = np.cross(radial, rng.normal(size=xyz.shape))
        tangent /= np.linalg.norm(tangent, axis=1)[:, None]
        return speed[:, None] * (mu[:, None] * radial + np.sqrt(1 - mu * mu)[:, None] * tangent)


def _sample_curves(rng, x, pdf):
    """One inverse-CDF draw from each tabulated one-dimensional density."""
    cdf = cumulative_trapezoid(pdf, x, axis=1, initial=0)
    return np.array([np.interp(u * row[-1], row, x) for row, u in zip(cdf, rng.random(len(cdf)))])
