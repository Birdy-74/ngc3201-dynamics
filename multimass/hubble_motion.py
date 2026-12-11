"""Compare two instruments' radial proper motions for the same selected stars.

The HUGS photometry supplies the completeness denominator in hst_recovery.py.
This separate HACKS catalogue supplies Hubble stellar velocities.
"""

import argparse
import hashlib
import json
import tarfile
from pathlib import Path
import numpy as np
from catalogue import HERE, field, final_sample, write_rows
from hst_recovery import tangent, match
from get_hugs import fetch
from fit_observed import dispersion_mle
from prepare_observed import K, RA, DEC, axes_on_sky

URL = "https://archive.stsci.edu/hlsps/hacks/bundles/hlsp_hacks_hst_multi_ngc3201_multi_v1.0_phot-pm-catalog-bundle.tar.gz"
SHA256 = "eab43de087b12e577c0a5aef5bd7893832e58522a79b4e9875a913760fa26428"
MEMBER = "NGC3201/hlsp_hacks_hst_acs-wfc3_ngc3201_multi_v1.0_pm-catalog.txt"


def crossmatch(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Unexpected HACKS catalogue bundle")
    with tarfile.open(path, "r:gz") as f:
        h = np.loadtxt(f.extractfile(MEMBER))
    s = field()
    hpos = tangent(h[:, 0], h[:, 1])
    gpos = tangent(
        s["ra"],
        s["dec"],
        np.nan_to_num(s["pmra"]),
        np.nan_to_num(s["pmdec"]),
        2010.1 - 2017.5,
    )
    idx, ok, _ = match(hpos, gpos, 0.3)
    bright = ok & final_sample(s)[idx] & (s["phot_g_mean_mag"][idx] < 17)
    offset = np.median(gpos[idx[bright]] - hpos[bright], axis=0)
    idx, ok, dist = match(hpos + offset, gpos, 0.12)
    use = ok & final_sample(s)[idx]
    diagnostics = dict(
        hacks_rows=len(h),
        frame_shift_arcsec=offset.tolist(),
        anchors=int(bright.sum()),
        matches=int(use.sum()),
        median_arcsec=float(np.median(dist[use])),
        p95_arcsec=float(np.quantile(dist[use], 0.95)),
    )
    return h[use], {k: v[idx[use]] for k, v in s.items()}, diagnostics


def run(path, repeats):
    h, s, checks = crossmatch(path)
    e, n, _ = axes_on_sky(s["ra"], s["dec"])
    _, _, line = axes_on_sky(RA, DEC)
    c, t = -(e @ line), -(n @ line)
    norm = np.hypot(c, t)
    c, t = c / norm, t / norm
    rng = np.random.default_rng(5721)
    rows, gaps = [], []
    for tag, col, err_limit, rho in [
        ("primary", 4, 0.20, 0.0),
        ("raw HST PM", 13, 0.20, 0.0),
        ("HST errors <0.10", 4, 0.10, 0.0),
        ("HST corr -0.3", 4, 0.20, -0.3),
        ("HST corr +0.3", 4, 0.20, 0.3),
    ]:
        # HACKS PMs follow the local cluster frame. Mean offsets are fitted
        # in each dispersion. The catalogue supplies one error per axis.
        E, N = h[:, col], h[:, col + 2]
        eE, eN = h[:, col + 1], h[:, col + 3]
        hvel = K * (c * E + t * N)
        herr = K * np.sqrt((c * eE) ** 2 + (t * eN) ** 2 + 2 * c * t * rho * eE * eN)
        good = (
            (eE > 0)
            & (eE < err_limit)
            & (eN > 0)
            & (eN < err_limit)
            & (h[:, 8:10].max(axis=1) < 2.5)
            & (h[:, 8:10].min(axis=1) >= 0)
            & (h[:, 12] >= 3)
            & (h[:, 11] >= 5)
            & (h[:, 11] >= 0.8 * h[:, 10])
        )
        for a, b in [(0, 0.4), (0.4, 0.8), (0.8, 1.5), (1.5, 2.5)]:
            ring = good & (s["radius_arcmin"] >= a) & (s["radius_arcmin"] < b)
            extras = []
            for label, mask in [
                ("bright", s["phot_g_mean_mag"] <= 18),
                ("faint", s["phot_g_mean_mag"] > 18),
            ]:
                ix = np.flatnonzero(ring & mask)
                if len(ix) < 12:
                    continue
                g, gerr = s["vR_kms"][ix], s["errR_kms"][ix]
                H, err = hvel[ix], herr[ix]

                def spreads(k):
                    return np.array(
                        [
                            dispersion_mle(v[k], u[k]).x[1]
                            for v, u in [(g, gerr), (H, err)]
                        ]
                    )

                sg, sh = spreads(np.arange(len(ix)))
                # The common stellar velocity cancels in the measured difference.
                # The residual can include unmodelled errors of *either* survey.
                excess = dispersion_mle(g - H, np.hypot(gerr, err)).x[1]
                rows.append(
                    dict(
                        check=tag,
                        inner=a,
                        outer=b,
                        group=label,
                        n=len(ix),
                        Gaia=sg,
                        Hubble=sh,
                        residual_extra_masyr=excess / K,
                        correlation=np.corrcoef(g, H)[0, 1],
                    )
                )
                if tag == "primary":
                    boot = np.array(
                        [
                            spreads(rng.integers(len(ix), size=len(ix)))
                            for _ in range(repeats)
                        ]
                    )
                else:
                    boot = None
                extras.append((np.array([sg, sh]), boot))
            if len(extras) == 2:
                dg, dh = extras[1][0] - extras[0][0]
                out = dict(
                    check=tag,
                    inner=a,
                    outer=b,
                    Gaia_gap_kms=dg,
                    Hubble_gap_kms=dh,
                    difference_kms=dg - dh,
                    boot_repeats=0,
                    low95=None,
                    high95=None,
                    Hubble_gap_low95=None,
                    Hubble_gap_high95=None,
                )
                if tag == "primary":
                    delta = extras[1][1] - extras[0][1]
                    lo, hi = np.quantile(delta[:, 0] - delta[:, 1], [0.025, 0.975])
                    hl, hh = np.quantile(delta[:, 1], [0.025, 0.975])
                    out.update(
                        boot_repeats=repeats,
                        low95=lo,
                        high95=hi,
                        Hubble_gap_low95=hl,
                        Hubble_gap_high95=hh,
                    )
                gaps.append(out)
    write_rows(HERE / "hubble_pm_spreads.csv", rows)
    write_rows(HERE / "hubble_pm_gaps.csv", gaps)
    (HERE / "hubble_pm_checks.json").write_text(json.dumps(checks, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--repeats", type=int, default=200)
    args = parser.parse_args()
    if args.download:
        fetch(args.path, URL, 6147450, SHA256)
    run(args.path, args.repeats)
