"""Embed a central mass by matching circular angular momenta (Binney §3.1.7).

Binding energies are positive here. G = total mass in ordinary stellar components
= 1. The input and the final model each use their own stellar half-mass radius.
The unmodified zero-mass model is the same host for both central mass profiles.
"""

from dataclasses import dataclass
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq
from scipy.special import dawsn, roots_legendre

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from equilibrium import load_models as load_models

# An input Plummer scale of 0.02 half-mass radii corresponds to about 0.16 pc
# at the reference scale. The output scale follows the response of the host.
PLUMMER = 0.02
FRACTIONS = (0, 0.001, 0.0025, 0.005, 0.0075, 0.01)
HOSTS = ("low26_rem8", "baseline", "other_shape")


def cumulative(y, log_r):
    return cumulative_simpson(y, x=log_r, axis=-1, initial=0)


def stellar_potential(r, mass):
    """Stellar binding potential relative to infinity, including exterior shells."""
    log_r = np.log(r)
    inward = cumulative((mass / r)[::-1], -log_r[::-1])
    return mass[-1] / r[-1] + inward[::-1]


def host_relation(host):
    """Circular angular momentum squared -> binding energy of the isolated host."""
    mass = host.enclosed.sum(axis=0)
    l2 = host.r * mass
    e = host.stellar_phi - 0.5 * mass / host.r
    # Host binding energy is measured from its tidal edge, so retain only E>0.
    last = np.flatnonzero(e <= 0)[0]
    cutoff = np.interp(0.0, e[last - 1 : last + 1][::-1], l2[last - 1 : last + 1][::-1])
    return PchipInterpolator(np.r_[l2[:last], cutoff], np.r_[e[:last], 0.0]), cutoff


def energy_map(r, mass, psi, q, a, relation):
    """Map the total binding energy to circular L² and then to isolated energy.

    The Gaussian in *actual* angular momentum in the Michie model stays intact.
    Only its energy factor undergoes Binney's circular-orbit construction.
    """
    inverse_host, cutoff = relation
    total = mass + q * (r / np.hypot(r, a)) ** 3
    l2 = total * r
    circular = psi - total / (2 * r)
    edge = PchipInterpolator(l2, circular)(cutoff)
    if not (psi[-1] < edge < psi[0]):
        raise ValueError("Radial grid fails to enclose the energy cutoff")
    # Relative energies measured from the new tidal edge. The run of orbital
    # energy on the circular sequence is strictly monotone outside the centre.
    allowed = (l2 < cutoff) & (circular < psi[0])
    e = np.r_[0.0, circular[allowed][::-1] - edge, psi[0] - edge]
    ell = np.r_[cutoff, l2[allowed][::-1], 0.0]
    keep = np.r_[np.diff(e) > 0, True]
    e, ell = e[keep], ell[keep]
    mapped = inverse_host(ell)
    mapped[0] = 0.0
    # Kepler circular orbit: binding = q²/(2 L_c²). At the innermost grid
    # point continue the Kepler asymptote one step, avoiding division by zero.
    kepler = np.zeros_like(e)
    if q and not a:
        kepler[:-1] = q * q / (2 * ell[:-1])
        kepler[-1] = kepler[-2] + e[-1] - e[-2]
    return edge, e, mapped, kepler


def speed_integrals(r, psi, e, mapped, cusp, s2, ra, norm, nodes, weights, amplitude):
    """Integrate the velocity DF and two principal pressures at physical radii."""
    # Integrate v/sqrt(2 psi) from 0 to 1. The transformed DF is tabulated in
    # relative energy, with the isotropic cusp tabulated separately.
    v = np.sqrt(2 * np.maximum(psi, 0))[:, None] * nodes
    energy = np.maximum(psi[:, None] - 0.5 * v * v, 0.0)
    bare = np.interp(energy, e, mapped)
    nuclear = np.interp(energy, e, cusp)
    volume = 4 * np.pi * v * v * np.sqrt(2 * np.maximum(psi, 0))[:, None] * weights
    rho, pr, pt = np.zeros((3, 4, len(r)))
    for j in range(4):
        x = r[:, None] * v / (np.sqrt(2 * s2[j]) * ra[j])
        angle = np.divide(dawsn(x), x, out=np.ones_like(x), where=x > 0)
        radial = np.divide(
            1 - angle, 2 * x * x, out=np.full_like(x, 1 / 3), where=x > 1e-4
        )
        host_f = volume * norm[j] * np.expm1(bare / s2[j])
        cusp_f = volume * norm[j] * amplitude[j] * nuclear
        rho[j] = (host_f * angle + cusp_f).sum(axis=1)
        pr[j] = ((host_f * radial + cusp_f / 3) * v * v).sum(axis=1)
        pt[j] = ((host_f * (angle - radial) / 2 + cusp_f / 3) * v * v).sum(axis=1)
    return rho, pr, pt


@dataclass
class Nested:
    q: float
    scale: float
    cusp_strength: float
    shares: np.ndarray
    r: np.ndarray
    stellar_phi: np.ndarray
    enclosed: np.ndarray
    s2: np.ndarray
    ra: np.ndarray
    norm: np.ndarray
    energy: np.ndarray
    mapped: np.ndarray
    cusp: np.ndarray
    surface: np.ndarray
    variance: np.ndarray

    def potential(self, r):
        stellar = np.interp(
            np.log(np.maximum(r, self.r[0])), np.log(self.r), self.stellar_phi
        )
        if self.q:
            stellar = stellar + self.q / np.hypot(r, self.scale)
        return np.where(r >= self.r[-1], 0.0, np.maximum(0.0, stellar))

    def phase_density(self, j, r, kinetic, L2):
        e = np.maximum(self.potential(r) - kinetic, 0.0)
        host_binding = np.interp(e, self.energy, self.mapped)
        host = np.expm1(host_binding / self.s2[j]) * np.exp(
            -L2 / (2 * self.ra[j] ** 2 * self.s2[j])
        )
        nuclear = np.interp(e, self.energy, self.cusp) * self.cusp_amplitude()[j]
        return self.norm[j] * (host + nuclear)

    def cusp_amplitude(self):
        return self.cusp_strength * np.expm1(self.mapped[-1] / self.s2) / self.s2**0.25


def solve(host, q, a=0.0, strength=1.0, points=1501, order=48):
    """Iterate gravity and phase densities until all four enclosed masses agree."""
    r = np.geomspace(1e-8, host.r[-1] * 1.8, points)
    log_r = np.log(r)
    relation = host_relation(host)
    init = PchipInterpolator(np.log(host.r), host.enclosed, axis=1)
    mass = init(np.clip(log_r, np.log(host.r[0]), np.log(host.r[-1])))
    stars = mass.sum(axis=0)
    nodes, weights = roots_legendre(order)
    nodes, weights = (nodes + 1) / 2, weights / 2
    for iteration in range(100):
        stellar = stellar_potential(r, stars)
        psi = stellar + q / np.hypot(r, a)
        edge, energy, mapped, kepler = energy_map(r, stars, psi, q, a, relation)
        # The nuclear DF has the shape of eq. (3.31). The smooth outer cutoff
        # r_cut = q/s_ref² limits it to the region of fast Keplerian orbits.
        cusp = np.zeros_like(energy)
        if q and not a:
            cusp = kepler**0.25 * np.exp(-host.s2[2] / (2 * kepler))
            cusp *= -np.expm1(-energy / host.s2[2])
        amplitude = strength * np.expm1(mapped[-1] / host.s2) / host.s2**0.25
        rho, pr, pt = speed_integrals(
            r,
            psi - edge,
            energy,
            mapped,
            cusp,
            host.s2,
            host.ra,
            host.A,
            nodes,
            weights,
            amplitude,
        )
        mass = cumulative(4 * np.pi * r**3 * rho, log_r)
        factors = host.shares / mass[:, -1]
        mass *= factors[:, None]
        updated = mass.sum(axis=0)
        error = np.max(abs(updated - stars))
        if error < 5e-8:
            break
        stars = 0.4 * stars + 0.6 * updated
    else:
        raise RuntimeError(f"No fixed point at q={q}, a={a}, residual={error}")

    half = np.exp(
        brentq(
            lambda t: PchipInterpolator(log_r, updated)(t) - 0.5, log_r[0], log_r[-1]
        )
    )
    edge_r = np.exp(
        brentq(lambda t: CubicSpline(log_r, psi)(t) - edge, log_r[0], log_r[-1])
    )
    last = r < edge_r
    # ClusterData's interpolation assumes equal log-radius steps, even after
    # moving the outer boundary. Resample the last partial cell as well.
    original = np.r_[r[last], edge_r]
    grid = np.geomspace(original[0], edge_r, len(original))

    def regular(y):
        return CubicSpline(np.log(original), y, axis=-1)(np.log(grid))

    def crop(y):
        return regular(
            np.concatenate((y[..., last], np.zeros_like(y[..., :1])), axis=-1)
        )

    enclosed = regular(np.column_stack((mass[:, last], host.shares)))
    stellar_psi = regular(np.r_[stellar[last] - edge, -q / np.hypot(edge_r, a)])
    # Under r_new=r/half, v_new=sqrt(half)*v, so f_new=half^(3/2) f.
    model = Nested(
        q,
        a / half,
        strength,
        host.shares,
        grid / half,
        stellar_psi * half,
        enclosed,
        host.s2 * half,
        host.ra / half,
        host.A * factors * half**1.5,
        energy * half,
        mapped * half,
        cusp * half**0.25,
        np.zeros((4, len(grid))),
        np.zeros((4, 3, len(grid))),
    )
    profiles = np.array([crop(y) * factors[:, None] for y in (rho, pr, pt)])
    profiles[0] *= half**3
    profiles[1:] *= half**4
    project(model, profiles)
    return model, iteration + 1, error, half


def project(model, profiles):
    """Project both sides of the spherical cluster along z = R sinh u."""
    grid = model.r
    nodes, weights = roots_legendre(96)
    R = grid[:-1, None]
    umax = np.arccosh(grid[-1] / R)
    radii = R * np.cosh(umax * (nodes + 1) / 2)
    jac = radii * umax * weights
    sin2 = (R / radii) ** 2
    for j in range(4):
        interp = CubicSpline(np.log(grid), profiles[:, j], axis=1)
        density, radial, tangent = np.maximum(0.0, interp(np.log(radii)))
        sigma = np.sum(jac * density, axis=1)
        model.surface[j, :-1] = sigma
        for axis, component in enumerate(
            (
                tangent + (radial - tangent) * sin2,
                tangent,
                radial + (tangent - radial) * sin2,
            )
        ):
            model.variance[j, axis, :-1] = np.sum(jac * component, axis=1) / sigma
