"""Matched multimass equilibria with an unsoftened central point mass.

The zero-mass limit is an existing Michie–King equilibrium. At high binding
energies its exponential is continued as a power law, following Miocchi's
construction. Solve Poisson's equation again for each black-hole mass. Both
the density and velocity distribution of the stars respond to the new gravity.
"""

from dataclasses import dataclass
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.optimize import root
from scipy.special import beta, dawsn, roots_legendre

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from models import SHARES, library

POWER = 0.25
NODES, WEIGHTS = roots_legendre(32)


def energy_df(energy, transition, temperature, power=POWER):
    """Dimensionless energy factor, continuous at the join and zero for unbound stars."""
    e = np.maximum(energy, 0.0)
    low = np.expm1(np.minimum(e, transition) / temperature)
    return low * (np.maximum(1.0, e / transition) ** power)


def velocity_integrals(
    radius, psi, join, s2, ra, amplitude, pressures=False, power=POWER
):
    """Integrate f, and optionally v_r² f and v_theta² f, at the given radii.

    The two speed intervals meet where the energy law changes. Dawson's
    integral gives the average of the anisotropy factor over velocity direction.
    The component arrays in the result have shape (number of radii, mass bins).
    """
    r, phi = np.atleast_1d(radius)[:, None], np.maximum(np.atleast_1d(psi), 0)[:, None]
    escape = np.sqrt(2 * phi)
    boundary = np.sqrt(2 * np.maximum(phi - join, 0))
    # A single interval suffices when all accessible energies are below the join.
    widths = escape - boundary
    v = boundary + widths * (1 + NODES) / 2
    dv = widths * WEIGHTS / 2
    if np.any(boundary > 0):
        v = np.concatenate((boundary * (1 + NODES) / 2, v), axis=1)
        dv = np.concatenate((boundary * WEIGHTS / 2, dv), axis=1)
    e = phi - v * v / 2
    x = (r * v)[:, :, None] / (np.sqrt(2 * s2) * ra)
    angle = np.divide(dawsn(x), x, out=np.ones_like(x), where=x != 0)
    weights = (
        4
        * np.pi
        * (v * v * dv)[:, :, None]
        * amplitude
        * energy_df(e[:, :, None], join, s2, power)
    )
    rho = np.sum(weights * angle, axis=1)
    if not pressures:
        return rho
    radial_angle = np.divide(
        1 - angle, 2 * x * x, out=np.full_like(x, 1 / 3), where=x > 1e-4
    )
    radial_angle = np.where(x < 1e-4, 1 / 3 - 2 * x * x / 15, radial_angle)
    second = weights * (v * v)[:, :, None]
    return (
        rho,
        (second * radial_angle).sum(axis=1),
        (second * (angle - radial_angle) / 2).sum(axis=1),
    )


def integrate_potential(
    base, bh, amplitude, power, central_stellar, join, *, full=False
):
    """Evolve the finite stellar potential separately from the known GM_bh/r term."""
    s2, ra = base.s2, base.ra
    r0 = 1e-9
    if bh:
        gamma = 1.5 + power
        # Coefficient of the exact asymptotic rho_j ~ C_j r^(-gamma).
        rho0 = (
            4
            * np.pi
            * np.sqrt(2)
            * amplitude
            * np.expm1(join / s2)
            * beta(1.5, 1 + power)
            * (bh / r0) ** gamma
            / join**power
        )
    else:
        gamma = 0.0
        rho0 = velocity_integrals(
            r0, central_stellar, join, s2, ra, amplitude, power=power
        )[0]
    enclosed0 = 4 * np.pi * rho0 * r0**3 / (3 - gamma)
    stellar0 = central_stellar - enclosed0.sum() / ((2 - gamma) * r0)

    def rhs(logr, y):
        r = np.exp(logr)
        density = velocity_integrals(
            r, y[0] + bh / r, join, s2, ra, amplitude, power=power
        )[0]
        return np.r_[-y[1:].sum() / r, 4 * np.pi * r**3 * density]

    sol = solve_ivp(
        rhs,
        (np.log(r0), np.log(base.rt)),
        np.r_[stellar0, enclosed0],
        method="DOP853",
        rtol=3e-8,
        atol=2e-13,
        max_step=0.45,
        dense_output=full,
    )
    if not sol.success:
        raise ValueError(sol.message)
    return sol


@dataclass
class Equilibrium:
    base_id: int
    q: float
    shares: np.ndarray
    power: float
    r: np.ndarray
    stellar_phi: np.ndarray
    enclosed: np.ndarray
    join: float
    s2: np.ndarray
    ra: np.ndarray
    A: np.ndarray
    surface: np.ndarray
    variance: np.ndarray

    def potential(self, r):
        r = np.asarray(r)
        if np.any(r < 0):
            raise ValueError("Radius must be nonnegative")
        stellar = np.interp(
            np.log(np.maximum(r, self.r[0])), np.log(self.r), self.stellar_phi
        )
        with np.errstate(divide="ignore"):
            total = stellar + self.q / r if self.q > 0 else stellar
        return np.where(r >= self.r[-1], 0.0, np.maximum(total, 0.0))

    def phase_density(self, j, r, kinetic, L2):
        energy = self.potential(r) - kinetic
        return (
            self.A[j]
            * energy_df(energy, self.join, self.s2[j], self.power)
            * np.exp(-L2 / (2 * self.ra[j] ** 2 * self.s2[j]))
        )


def make_model(
    base, base_id, q, shares=SHARES, power=POWER, resolution=560, start=None
):
    """Set G = stellar mass = 3-D stellar half-mass radius = 1 in each output."""
    if (
        q < 0
        or not 0 <= power < 0.5
        or min(shares) <= 0
        or not np.isclose(np.sum(shares), 1)
    ):
        raise ValueError(
            "Require q>=0, 0<=power<1/2 and positive shares summing to one"
        )
    # Set the energy join from the *reference* stellar potential at the radius
    # containing as many solar masses of stars as the trial hole. This is a
    # choice of matching prescription. For q=0 it is the central potential.
    baseline_rho = velocity_integrals(
        base.r, base.phi, base.phi[0], base.s2, base.ra, base.A
    ).sum(axis=1)
    baseline_mass = cumulative_trapezoid(
        4 * np.pi * base.r**2 * baseline_rho, base.r, initial=0.0
    )
    join = np.interp(q * baseline_mass[-1], baseline_mass, base.phi)

    def residual(params):
        sol = integrate_potential(
            base, q, base.A * np.exp(params[:4]), power, base.phi[0] + params[4], join
        )
        # In the input units match the reference tidal edge as well as the
        # four stellar masses. Let the central stellar potential respond.
        return np.r_[np.log(sol.y[1:, -1] / shares), base.rt * sol.y[0, -1] + q]

    initial = np.zeros(5) if start is None else start
    fit = root(residual, initial, options={"xtol": 2e-7, "eps": 1e-10})
    if not np.all(np.isfinite(fit.fun)) or np.max(abs(fit.fun)) > 2e-5:
        raise RuntimeError(f"Mass normalization failed for q={q}: {fit.message}")
    amp = base.A * np.exp(fit.x[:4])
    sol = integrate_potential(
        base, q, amp, power, base.phi[0] + fit.x[4], join, full=True
    )
    # Invert the monotonically increasing stellar mass to find its half-mass radius.
    from scipy.optimize import brentq

    total = sol.y[1:, -1].sum()
    logh = brentq(lambda t: sol.sol(t)[1:].sum() - 0.5 * total, sol.t[0], sol.t[-1])
    h = np.exp(logh)
    rraw = np.geomspace(np.exp(sol.t[0]), np.exp(sol.t[-1]), resolution)
    r = rraw / h
    stellar, enclosed = sol.sol(np.log(rraw))[0], sol.sol(np.log(rraw))[1:]
    rel = h / total
    eq = Equilibrium(
        base_id,
        q / total,
        np.array(shares),
        power,
        r,
        stellar * rel,
        enclosed / total,
        join * rel,
        base.s2 * rel,
        base.ra / h,
        amp * h**3 / (total * rel**1.5),
        np.empty((4, len(r))),
        np.zeros((4, 3, len(r))),
    )
    # z=R sinh(u) resolves the cusp and the much longer outer sightlines.
    nodes, weights = roots_legendre(80)
    umax = np.arccosh(r[-1] / r[:-1])
    u = umax[:, None] * (1 + nodes) / 2
    rr = r[:-1, None] * np.cosh(u)
    jac = rr * umax[:, None] * weights  # includes front and back of the cluster
    t2 = (r[:-1, None] / rr) ** 2
    # Project in short batches to keep the velocity quadrature small enough for a laptop.
    chunks = []
    for radii in np.array_split(rr, max(1, len(rr) // 24)):
        radii = radii.ravel()
        chunks.append(
            velocity_integrals(
                radii, eq.potential(radii), eq.join, eq.s2, eq.ra, eq.A, True, power
            )
        )
    rho, pr, pt = (np.concatenate(x).reshape(*rr.shape, 4) for x in zip(*chunks))
    surface = (jac[:, :, None] * rho).sum(axis=1)
    eq.surface[:, :-1] = surface.T
    eq.surface[:, -1] = 0
    for axis, pres in enumerate(
        (pt + (pr - pt) * t2[:, :, None], pt, pr + (pt - pr) * t2[:, :, None])
    ):
        eq.variance[:, axis, :-1] = ((jac[:, :, None] * pres).sum(axis=1) / surface).T
    return eq, fit.x


Q_GRID = np.array([0.0, 0.001, 0.0025, 0.005, 0.0075, 0.01, 0.015, 0.02])
FAMILIES = [
    ("baseline", 16, 0.15, 0.25),
    ("lower_remnants", 16, 0.08, 0.25),
    ("higher_remnants", 16, 0.23, 0.25),
    ("other_shape", 40, 0.15, 0.25),
    ("shallower_cusp", 16, 0.15, 0.0),
]
LOW_MASS_CORNERS = {
    f"low{low}_rem{rem}": (low / 100, rem / 100) for low in (26, 34) for rem in (8, 23)
}
FAMILIES += [(name, 16, rem, 0.25) for name, (_, rem) in LOW_MASS_CORNERS.items()]


def build(labels=None):
    base = library()
    # The alternatives change either the segregation/concentration, the remnant
    # mass budget, or the high-binding-energy exponent. Shared labels compare like with like.
    for label, i, remnants, p in FAMILIES:
        if labels and label not in labels:
            continue
        arrays = {}
        shares = np.r_[SHARES[:3] * (1 - remnants) / SHARES[:3].sum(), remnants]
        if label in LOW_MASS_CORNERS:
            low, _ = LOW_MASS_CORNERS[label]
            shares = np.r_[
                low, SHARES[1:3] * (1 - low - remnants) / SHARES[1:3].sum(), remnants
            ]
        start = None
        grid = Q_GRID if label == "baseline" else Q_GRID[Q_GRID <= 0.01]
        for k, q in enumerate(grid):
            eq, start = make_model(base[i], i, q, shares, p, start=start)
            for key, value in vars(eq).items():
                arrays[f"{k}_{key}"] = value
            print(label, q, flush=True)
        np.savez_compressed(HERE / f"{label}.npz", q_grid=grid, **arrays)


def load_models(label="baseline"):
    with np.load(HERE / f"{label}.npz", allow_pickle=False) as data:
        return [
            Equilibrium(
                **{key: data[f"{k}_{key}"] for key in Equilibrium.__annotations__}
            )
            for k in range(len(data["q_grid"]))
        ]


if __name__ == "__main__":
    build(sys.argv[1:])
