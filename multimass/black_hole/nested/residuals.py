"""Where does a global fit predict too much or too little proper-motion scatter?

Preserve the velocity ellipses, measurement errors and mixture parameters from
the joint fit. In each ring, vary only the amplitude of the intrinsic velocities.
The intervals give a local measure of precision conditional on that fit.
"""

import csv
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from dynamics import HERE, HOSTS
from compare import Combined, VARIABLES, Hubble, gaussian, model_for
from catalogue import write_rows
from joint_cluster import ClusterData
from models import BRIGHT, FAINT
from mock_survey import KM_PER_PM


def check_ring(data, p, x, keep):
    east, north = (data.y - p.mean)[:2, keep]
    xx = data.evar[keep] + x[8] * data.extra[keep, 0]
    yy = data.nvar[keep] + x[8] * data.extra[keep, 1]
    xy = data.en[keep]
    vv = p.rr[keep] - xx
    ww = p.nn[keep] - yy
    vw = p.en[keep] - xy
    if isinstance(data, Hubble):
        field, bad = x[12:14] / 100.0
        tail = np.logaddexp(
            np.log(field) + data.field[keep], np.log(bad) + data.bad[keep]
        )
        member = np.log1p(-field - bad)
    else:
        broad = gaussian(east, north, *(v[keep] for v in p.broad[:3]))
        tail = np.log(p.outliers) + broad
        member = np.log1p(-p.outliers)

    def loss(scale):
        c = scale**2
        measured = gaussian(east, north, xx + c * vv, yy + c * ww, xy + c * vw)
        return -np.logaddexp(member + measured, tail).sum()

    result = minimize_scalar(loss, bounds=(0.0, 3.0), method="bounded")
    if not result.success:
        raise RuntimeError(result.message)
    peak = result.x

    def half(scale):
        return loss(scale) - result.fun - 0.5

    lo = brentq(half, 0.0, peak) if half(0.0) > 0 else 0.0
    hi = brentq(half, peak, 4.0)
    predicted = np.sqrt(np.mean((vv + ww) / 2)) / KM_PER_PM
    return dict(
        n=int(keep.sum()),
        ratio=peak,
        low=lo,
        high=hi,
        predicted_masyr=predicted,
        estimated_masyr=peak * predicted,
        loss_at_one=2 * (loss(1) - result.fun),
    )


def run():
    rows = []
    with (HERE / "moment_fits.csv").open() as stream:
        fixed = [r for r in csv.DictReader(stream) if r["sample"] == "fixed"]
    with (HERE / "bridge.csv").open() as stream:
        fixed.extend(r for r in csv.DictReader(stream) if r["sample"] == "floor")
    for fit in fixed:
        data = Combined(fit["sample"])
        q = float(fit["q"])
        if q not in (0.0, 0.005):
            continue
        m = model_for(HOSTS[0], fit["kind"], q)
        x = np.array([float(fit[k]) for k in VARIABLES])
        for name, sample, edges in [
            ("Hubble", data.hst, [0.0, 24.0, 48.0, 90.0]),
            ("Gaia", data.gaia, [90.0, 180.0, 360.0, 720.0, 1260.0]),
        ]:
            radius = (
                sample.s["radius_arcsec"]
                if name == "Hubble"
                else 60 * sample.s["radius_arcmin"]
            )
            assert radius.min() >= edges[0] and radius.max() < edges[-1]
            p = ClusterData.prediction(sample, m, x)
            for inner, outer in zip(edges[:-1], edges[1:]):
                ring = (radius >= inner) & (radius < outer)
                for label, keep in [
                    ("all", ring),
                    ("bright", ring & (sample.group == BRIGHT)),
                    ("faint", ring & (sample.group == FAINT)),
                ]:
                    if not np.any(keep):
                        continue
                    rows.append(
                        dict(
                            sample=fit["sample"],
                            kind=fit["kind"],
                            q=q,
                            survey=name,
                            inner=inner,
                            outer=outer,
                            group=label,
                            **check_ring(sample, p, x, keep),
                        )
                    )
    write_rows(HERE / "residuals.csv", rows)
    for r in rows:
        if r["q"] == 0 and r["sample"] == "floor":
            print(
                r["survey"],
                r["inner"],
                r["group"],
                r["n"],
                *[round(r[key], 3) for key in ["ratio", "low", "high"]],
            )


if __name__ == "__main__":
    run()
