"""Refit outer dispersions including every quality-selected bright Gaia source.

Two off-cluster pointings constrain the density of foreground/background proper
motions. Membership probabilities from VB21 enter only the final diagnostic.
"""

import gzip
import hashlib
import json
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import gaussian_kde

from catalogue import HERE, field, astrometry_ok, write_rows
from prepare_observed import K


def read_controls():
    samples = []
    provenance = {}
    for side in ("east", "west"):
        path = HERE / "controls" / f"control_{side}.csv.gz"
        raw = gzip.decompress(path.read_bytes())
        table = np.genfromtxt(
            raw.splitlines(), delimiter=",", names=True, dtype=None, encoding="ascii"
        )
        samples.append(table[astrometry_ok(table)])
        provenance[side] = dict(
            archive_rows=len(table),
            quality_rows=len(samples[-1]),
            sha256_uncompressed=hashlib.sha256(raw).hexdigest(),
        )
    return samples, provenance


def field_density(controls, pm, G, bandwidth):
    # Use measured control PMs directly; each magnitude class has similar Gaia
    # errors to its counterpart in the cluster field. A small broad floor gives
    # finite probability to velocities outside the region sampled by the controls.
    out = np.empty(len(G))
    for a, b in [(-np.inf, 16.0), (16.0, 18.0), (18.0, 19.5)]:
        fit = controls[
            (controls["phot_g_mean_mag"] > a) & (controls["phot_g_mean_mag"] <= b)
        ]
        keep = (G > a) & (G <= b)
        if not keep.any():
            continue
        pts = np.stack((fit["pmra"], fit["pmdec"]))
        kde = gaussian_kde(pts, bw_method=lambda k: k.scotts_factor() * bandwidth)
        floor = (1 + np.sum((pm[:, keep] / 20.0) ** 2, axis=0) / 2) ** -2 / (
            2 * np.pi * 20**2
        )
        out[keep] = np.maximum(0.995 * kde(pm[:, keep]) + 0.005 * floor, 1e-300)
    return np.log(out)


def run():
    s = field()
    good = astrometry_ok(s) & (s["phot_g_mean_mag"] <= 18)
    controls, prov = read_controls()
    (HERE / "controls" / "provenance.json").write_text(json.dumps(prov, indent=2))
    rows = []
    for a, b in [(8.5, 12), (12, 16), (16, 21)]:
        keep = good & (s["radius_arcmin"] >= a) & (s["radius_arcmin"] < b)
        x, y, er, et, c, G, p = [
            s[key][keep]
            for key in (
                "vR_kms",
                "vT_kms",
                "errR_kms",
                "errT_kms",
                "covRT_kms2",
                "phot_g_mean_mag",
                "prob",
            )
        ]
        mag_bin = (G > 16).astype(int)
        pm = np.stack((s["pmra"][keep], s["pmdec"][keep]))
        for control, which, bw in [
            ("both", [0, 1], 1.0),
            ("east", [0], 1.0),
            ("west", [1], 1.0),
            ("both", [0, 1], 0.75),
            ("both", [0, 1], 1.25),
        ]:
            log_field = field_density(
                np.concatenate([controls[i] for i in which]), pm, G, bw
            )

            def scores(par):
                sr, st, mr, mt = par[:4]
                eg, ng = er**2 + sr**2, et**2 + st**2
                det = eg * ng - c**2
                X, Y = x - mr, y - mt
                lc = (
                    2 * np.log(K)
                    - np.log(2 * np.pi)
                    - 0.5
                    * (np.log(det) + (ng * X**2 + eg * Y**2 - 2 * c * X * Y) / det)
                )
                weight = expit(par[4:])[mag_bin]
                cluster = lc + np.log(weight)
                total = np.logaddexp(cluster, log_field + np.log1p(-weight))
                return total, np.exp(cluster - total)

            opt = minimize(
                lambda v: -scores(v)[0].sum(),
                [3, 3, 0, 0, -1, -1],
                method="L-BFGS-B",
                bounds=[(0.2, 15), (0.2, 15), (-8, 8), (-8, 8), (-12, 12), (-12, 12)],
            )
            if not opt.success:
                raise RuntimeError(str(opt.message))
            post = scores(opt.x)[1]
            rows.append(
                dict(
                    inner=a,
                    outer=b,
                    control=control,
                    bandwidth=bw,
                    all_quality=int(keep.sum()),
                    sigma_R=opt.x[0],
                    sigma_T=opt.x[1],
                    effective_members=post.sum(),
                    expected_members_outside_VB90=post[~(p >= 0.9)].sum(),
                    count_outside_VB90_with_new_P_above_90=int(
                        ((post >= 0.9) & ~(p >= 0.9)).sum()
                    ),
                )
            )
    write_rows(HERE / "outer_field_mixture.csv", rows)


if __name__ == "__main__":
    run()
