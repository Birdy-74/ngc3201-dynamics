"""Self-consistent multimass King/Michie equilibria (LIMEPY, Gieles & Zocchi).

Export in units G = total mass = 3D half-mass radius = 1. Changing these
dimensional scales later preserves equilibrium. Only building the library needs
LIMEPY. Fitting the distributed numerical profiles requires NumPy and SciPy.
"""

from dataclasses import dataclass
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "king_models.npz"
MASSES = np.array([0.35, 0.65, 0.80, 0.95])
SHARES = np.array([0.30, 0.30, 0.25, 0.15])
# Effective masses for low-mass stars, faint tracers, bright tracers, and remnants.
# These mass classes and their global gravitating shares are modelling assumptions.
FAINT, BRIGHT = 1, 2


@dataclass
class Profile:
    w0: float
    delta: float
    ra_input: float
    r: np.ndarray
    phi: np.ndarray
    A: np.ndarray
    s2: np.ndarray
    ra: np.ndarray
    surface: np.ndarray
    variance: np.ndarray
    projected_half_mass: np.ndarray

    def __post_init__(self):
        self.rt = self.r[-1]


def library(path=ARCHIVE):
    with np.load(path, allow_pickle=False) as data:
        if not (
            np.array_equal(data["masses"], MASSES)
            and np.array_equal(data["shares"], SHARES)
        ):
            raise ValueError(
                "The component masses have changed. Rebuild the equilibrium library."
            )
        return [
            Profile(**{name: data[f"{i}_{name}"] for name in Profile.__annotations__})
            for i in range(int(data["count"]))
        ]


def build():
    from limepy import limepy
    from scipy.interpolate import PchipInterpolator
    from scipy.special import roots_legendre

    u, weight = roots_legendre(96)
    u, weight = (u + 1) / 2, weight / 2
    entries = {}
    count = 0
    shapes = [
        (w, d, a)
        for w in (4.5, 6.0, 7.5)
        for d in (0.0, 0.2, 0.4, 0.5, 0.65)
        for a in (12.0, 1e8)
    ]
    # Resolve the trade between concentration, segregation and anisotropy.
    # Include centrally concentrated zero-segregation alternatives as controls.
    shapes += [
        (w, d, a)
        for w in (5.5, 6.5, 7.0, 8.0, 8.5, 9.0)
        for d in (0.0, 0.2, 0.4, 0.5, 0.65)
        for a in (12.0, 24.0)
    ]
    shapes += [
        (w, d, 24.0) for w in (4.5, 6.0, 7.5) for d in (0.0, 0.2, 0.4, 0.5, 0.65)
    ]
    for w0, delta, ra_input in shapes:
        try:
            m = limepy(
                w0,
                1,
                mj=MASSES.tolist(),
                Mj=SHARES.tolist(),
                delta=delta,
                ra=ra_input,
                G=1,
                M=1,
                rh=1,
                project=True,
            )
        except ValueError as exc:
            if "rmax" not in str(exc):
                raise
            print("No finite model", w0, delta, ra_input, flush=True)
            continue
        if not m.converged or not np.isfinite(m.rt) or m.rt > 1e4:
            raise RuntimeError(f"Invalid equilibrium {w0}, {delta}, {ra_input}")
        # Interpolate along the sightline and explicitly integrate rho and the
        # LOS, projected radial and projected tangential velocity variances.
        radii = np.r_[0.0, np.geomspace(1e-5, m.rt * 0.999999, 400), m.rt]
        zmax = np.sqrt(np.maximum(m.rt**2 - radii**2, 0))
        z = zmax[:, None] * u
        r3 = np.minimum(m.rt, np.hypot(radii[:, None], z))
        t2 = (radii[:, None] / np.maximum(r3, 1e-12)) ** 2
        surf, var = [], []
        for j in range(len(MASSES)):

            def interp(profile):
                return PchipInterpolator(m.r, profile)(r3)

            rho = np.maximum(interp(m.rhoj[j]), 0)
            vr, vt = interp(m.v2rj[j]), interp(m.v2tj[j]) / 2
            total = rho @ weight
            surf.append(2 * zmax * total)
            components = [vt + (vr - vt) * t2, vt, vr + (vt - vr) * t2]
            var.append(
                [(rho * v) @ weight / np.maximum(total, 1e-100) for v in components]
            )
        surface, variance = np.array(surf), np.maximum(var, 0.0)
        # Each projected profile must integrate to its input component mass.
        recovered = np.trapezoid(2 * np.pi * radii * surface, radii, axis=-1)
        if not np.allclose(recovered, SHARES, rtol=0.015):
            raise ValueError(f"Mass normalization failed: {recovered}")
        profile = Profile(
            w0,
            delta,
            ra_input,
            radii,
            np.maximum(m.interp_phi(radii), 0),
            m.A,
            m.s2j,
            m.raj,
            surface,
            variance,
            m.rhpj,
        )
        for name, value in vars(profile).items():
            if name in Profile.__annotations__:
                entries[f"{count}_{name}"] = value
        count += 1
    np.savez_compressed(ARCHIVE, count=count, masses=MASSES, shares=SHARES, **entries)
    print(f"Saved {count} equilibria to {ARCHIVE}")


if __name__ == "__main__":
    build()
