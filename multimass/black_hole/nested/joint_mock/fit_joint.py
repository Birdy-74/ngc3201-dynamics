"""Refit the fixed-centre Combined('floor') model efficiently on many catalogues.

The original compare.Combined score is the reference. Here we also calculate
its derivatives, so each optimisation step needs one pass over the stars.
"""

from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent))
from compare import (
    Combined as Combined,
    VARIABLES as VARIABLES,
    KM_PER_PM,
    DISTANCE,
    gaussian,
)
from fit_king import G_TO_PM

# Keep the centre fixed as in the Hubble + outer Gaia comparison. Scale the
# other coordinates to roughly comparable changes in the log likelihood.
FREE = np.array([0, 1, 2, 3, 4, 5, 8, 9, 10, 11, 12, 13])
STEP = np.array(
    [0.007, 0.025, 0.035, 0.016, 0.016, 0.22, 0.046, 0.05, 0.32, 0.32, 0.22, 0.14]
)


def set_measurements(data, gaia, hubble):
    """Replace all measured motions, including the cached Hubble tail densities."""
    g, h = data.gaia, data.hst
    g.y = gaia
    h.y = hubble
    assert np.array_equal(np.isfinite(g.y[2]), g.rv)
    assert np.isfinite(g.y[:2]).all() and np.isfinite(h.y[:2]).all()

    def tail(width):
        var = (width * KM_PER_PM) ** 2
        return gaussian(*h.y[:2], h.evar + var, h.nvar + var, h.en)

    h.field, h.bad = tail(10.0), tail(0.7)


def normal(e, n, rr, nn, en, z, los):
    """Gaussian log density and derivatives in mean and independent covariance entries."""
    det = rr * nn - en * en
    u, v = (nn * e - en * n) / det, (rr * n - en * e) / det
    w = z / los
    ll = -np.log(2 * np.pi) - 0.5 * (np.log(det) + e * u + n * v)
    # Only the subset with a spectrum contributes a third component.
    return (
        ll,
        -0.5 * (np.log(2 * np.pi * los) + w * z),
        u,
        v,
        w,
        0.5 * (u * u - nn / det),
        0.5 * (v * v - rr / det),
        u * v + en / det,
        0.5 * (w * w - 1 / los),
    )


class FastFit:
    def __init__(self, data):
        assert data.design == "floor"
        self.data = data
        g, h = data.gaia, data.hst
        self.ng = len(g.s)
        self.rv = np.flatnonzero(g.rv)
        x = np.zeros(14)
        _, rg, cg, sg, *_ = g.geometry(x)
        _, rh, ch, sh, *_ = h.geometry(x)
        self.logr = np.log(np.r_[rg, rh])
        c, s = np.r_[cg, ch], np.r_[sg, sh]
        self.cc, self.ss, self.cs = c * c, s * s, c * s
        self.group = np.r_[g.group, h.group]
        self.err = np.array(
            [np.r_[g.evar, h.evar], np.r_[g.nvar, h.nvar], np.r_[g.en, h.en]]
        )
        assert np.array_equal(g.extra[:, 0], g.extra[:, 1])
        self.floor = g.extra[:, 0]

    def objective(self, m, x):
        """Return negative log likelihood and its gradient in the original units."""
        g, h = self.data.gaia, self.data.hst
        ng, rv = self.ng, self.rv
        sky = 10 * np.exp(x[0])
        distance = 5 * np.exp(x[2])
        physical = sky * distance / DISTANCE
        scale = DISTANCE / distance
        bulk = g.base + [0.1 * x[3], 0.1 * x[4], x[5]]
        vel = bulk * [distance * G_TO_PM, distance * G_TO_PM, 1.0]
        a = g.y + g.ref_projection
        e = np.r_[a[0] - scale * (g.e @ vel), h.y[0] - 0.01 * KM_PER_PM * x[10]]
        n = np.r_[a[1] - scale * (g.n @ vel), h.y[1] - 0.01 * KM_PER_PM * x[11]]
        z = a[2, rv] - g.l[rv] @ vel

        # Piecewise linear interpolation in log radius, exactly as in ClusterData.
        rate = (len(m.r) - 1) / np.log(m.r[-1] / m.r[0])
        t = (self.logr - x[1] - np.log(m.r[0])) * rate
        i = np.clip(t.astype(int), 0, len(m.r) - 2)
        low = m.variance[self.group, :, i]
        diff = m.variance[self.group, :, i + 1] - low
        radial, side, line = (low + (t - i)[:, None] * diff).T
        cc, ss, cs = self.cc, self.ss, self.cs
        rr, nn, en = self.err.copy()
        rr[:ng] += x[8] * self.floor
        nn[:ng] += x[8] * self.floor
        zvar = g.zvar[rv]
        ll, lz, u, v, w, dr, dn, dc, dz = normal(
            e,
            n,
            rr + sky**2 * (cc * radial + ss * side),
            nn + sky**2 * (ss * radial + cc * side),
            en + sky**2 * cs * (radial - side),
            z,
            zvar + physical**2 * line[rv],
        )
        ll[rv] += lz
        broad = (80 * scale) ** 2
        tail, tz, tu, tv, tw, tr, tn, _, _ = normal(
            e[:ng], n[:ng], rr[:ng] + broad, nn[:ng] + broad, en[:ng], z, zvar + 80**2
        )
        tail[rv] += tz
        p, f, b = x[[9, 12, 13]] / 100
        gl = np.logaddexp(np.log1p(-p) + ll[:ng], np.log(p) + tail)
        hl = np.logaddexp(
            np.log1p(-f - b) + ll[ng:],
            np.logaddexp(np.log(f) + h.field, np.log(b) + h.bad),
        )
        # Responsibilities are the conditional chances that a star came from
        # each mixture component. Weight that component's derivatives by them.
        gt = np.exp(np.log(p) + tail - gl)
        hm = np.exp(np.log1p(-f - b) + ll[ng:] - hl)
        member = np.r_[1 - gt, hm]
        grad = np.zeros(14)
        grad[9] = np.sum(gt / p - (1 - gt) / (1 - p)) / 100
        grad[12] = np.sum(np.exp(h.field - hl) - hm / (1 - f - b)) / 100
        grad[13] = np.sum(np.exp(h.bad - hl) - hm / (1 - f - b)) / 100
        grad[8] = self.floor @ ((1 - gt) * (dr[:ng] + dn[:ng]) + gt * (tr + tn))

        # Convert the sky covariance derivatives back to radial and tangential axes.
        ar = member * sky**2 * (cc * dr + ss * dn + cs * dc)
        at = member * sky**2 * (ss * dr + cc * dn - cs * dc)
        az = member[rv] * physical**2 * dz
        grad[0] = 2 * (ar @ radial + at @ side + az @ line[rv])
        grad[1] = -rate * (ar @ diff[:, 0] + at @ diff[:, 1] + az @ diff[rv, 2])

        # Varying distance changes both perspective and the ratio of physical
        # to angular dispersion. The Hubble motions have a relative zero point.
        east = (1 - gt) * u[:ng] + gt * tu
        north = (1 - gt) * v[:ng] + gt * tv
        los = (1 - gt[rv]) * w + gt[rv] * tw
        angular = east @ g.e + north @ g.n
        radial_mean = los @ g.l[rv]
        grad[2] = (
            2 * az @ line[rv]
            - 2 * broad * (gt @ (tr + tn))
            - scale * vel[2] * angular[2]
            + radial_mean[:2] @ vel[:2]
        )
        grad[3:5] = 0.1 * (
            KM_PER_PM * angular[:2] + G_TO_PM * distance * radial_mean[:2]
        )
        grad[5] = scale * angular[2] + radial_mean[2]
        grad[10:12] = 0.01 * KM_PER_PM * np.array([hm @ u[ng:], hm @ v[ng:]])
        return -(gl.sum() + hl.sum()), -grad

    def fit(self, m, start):
        bounds = self.data.bounds(m)[FREE] / STEP[:, None]

        def objective(trial):
            x = np.zeros(14)
            x[FREE] = trial * STEP
            loss, grad = self.objective(m, x)
            return loss, grad[FREE] * STEP

        opt = minimize(
            objective,
            start[FREE] / STEP,
            jac=True,
            method="L-BFGS-B",
            bounds=bounds,
            options=dict(ftol=1e-12, maxls=50, maxiter=180),
        )
        if not opt.success or not np.isfinite(opt.fun):
            raise RuntimeError(opt.message)
        x = np.zeros(14)
        x[FREE] = STEP * opt.x
        return x, -opt.fun
