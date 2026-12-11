"""NGC 3201 Hubble-to-Gaia recovery in the common field, with selection stages."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from catalogue import HERE, field, astrometry_ok, final_sample, write_rows
from prepare_observed import RA, DEC, axes_on_sky
from get_hugs import SHA256

ARCSEC = np.pi / (180 * 3600)


def tangent(ra, dec, pm_e=0.0, pm_n=0.0, years=0.0):
    east, north, sight = axes_on_sky(ra, dec)
    # pmra includes cos(dec). Move each Gaia source from J2017.5 to HUGS J2015.0.
    pos = sight + years * ARCSEC / 1000 * (
        np.asarray(pm_e)[..., None] * east + np.asarray(pm_n)[..., None] * north
    )
    e, n, c = axes_on_sky(RA, DEC)
    return np.column_stack((pos @ e, pos @ n)) / (pos @ c)[:, None] / ARCSEC


def match(h, g, limit):
    distance, index = cKDTree(g).query(h)
    _, reverse = cKDTree(h).query(g)
    ok = (distance < limit) & (reverse[index] == np.arange(len(h)))
    return index, ok, distance


def hst_g(f606, f814, truth, use):
    color = f606 - f814
    x = np.column_stack((np.ones_like(color), color, color**2))
    delta = truth - f606
    validate = np.arange(len(delta)) % 5 == 0
    train = use & ~validate
    for _ in range(5):
        coef = np.linalg.lstsq(x[train], delta[train], rcond=None)[0]
        resid = delta - x @ coef
        median = np.median(resid[train])
        mad = 1.4826 * np.median(abs(resid[train] - median))
        train = use & ~validate & (abs(resid - median) < max(4 * mad, 0.06))
    check = use & validate
    return f606 + x @ coef, dict(
        coefficients=coef.tolist(),
        calibration_n=int(train.sum()),
        heldout_n=int(check.sum()),
        heldout_abs_error_68=float(np.quantile(abs(resid[check]), 0.68)),
        heldout_abs_error_95=float(np.quantile(abs(resid[check]), 0.95)),
    )


def wilson(k, n):
    z = 1.959964
    p = k / n
    centre = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return max(0.0, centre - half), min(1.0, centre + half)


def reference_catalogues(path):
    """Align HUGS and Gaia and estimate Gaia-band brightness for every Hubble star."""
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA256:
        raise ValueError("HUGS file differs from the documented release")
    data = np.loadtxt(path, usecols=(20, 21, 24, 25, 26, 27, 30, 31, 32, 33, 34))
    f606, rms606, n606, good606, f814, rms814, n814, good814, prob, ra, dec = data.T
    optical = (
        (f606 > 11)
        & (f606 < 21.5)
        & (f814 > 10)
        & (f814 < 22)
        & (rms606 < 0.1)
        & (rms814 < 0.1)
        & (n606 >= 2)
        & (n814 >= 2)
        & (good606 >= 1)
        & (good814 >= 1)
    )
    f606, f814, prob, ra, dec = [v[optical] for v in (f606, f814, prob, ra, dec)]
    h = tangent(ra, dec)
    r = np.linalg.norm(h, axis=1) / 60
    s = field()
    g = tangent(
        s["ra"], s["dec"], np.nan_to_num(s["pmra"]), np.nan_to_num(s["pmdec"]), -2.5
    )
    G = s["phot_g_mean_mag"]
    anchors = (f606 > 13) & (f606 < 17.5)
    gi, ok, _ = match(h[anchors], g[G < 18.5], 0.35)
    offset = np.median(g[G < 18.5][gi[ok]] - h[anchors][ok], axis=0)
    h = h + offset
    gi, ok, sep = match(h, g, 0.12)
    color = f606 - f814
    train = (
        ok
        & (abs(G[gi] - f606) < 0.8)
        & (f606 > 13)
        & (f606 < 19.5)
        & (color > 0.25)
        & (color < 1.8)
    )
    predicted, calibration = hst_g(f606, f814, G[gi], train)
    return (
        h,
        r,
        s,
        g,
        color,
        predicted,
        prob,
        offset,
        calibration,
        len(data),
        float(np.median(sep[train])),
    )


def run(path):
    (
        h,
        r,
        s,
        g,
        color,
        predicted,
        prob,
        offset,
        calibration,
        n_hst,
        median_separation,
    ) = reference_catalogues(path)
    # Same HST magnitude estimates are used in numerator and denominator.
    # No unmatched source is assigned its nearest neighbour's G value.
    rows = []
    for radius in (0.08, 0.12, 0.18):
        index, paired, dist = match(h, g, radius)
        stages = [
            paired,
            paired & np.isfinite(s["prob"][index]),
            paired & astrometry_ok(s)[index],
            paired & final_sample(s)[index],
        ]
        shifted = [
            match(h + shift, g, radius)[1]
            for shift in [(2.0, 0.0), (-2.0, 0.0), (0.0, 2.0), (0.0, -2.0)]
        ]
        for ref, members in [
            ("all optical", np.ones(len(r), bool)),
            ("HST P>=90", prob >= 90),
        ]:
            for r0, r1 in [(0, 0.4), (0.4, 0.8), (0.8, 1.5), (1.5, 2.5), (0, 1.5)]:
                for g0, g1 in [
                    (13, 17),
                    (17, 18),
                    (18, 19),
                    (19, 19.5),
                    (13, 18),
                    (18, 19.5),
                ]:
                    use = (
                        members
                        & (r >= r0)
                        & (r < r1)
                        & (predicted >= g0)
                        & (predicted < g1)
                        & (color > 0.25)
                        & (color < 1.8)
                    )
                    n = int(use.sum())
                    if not n:
                        continue
                    counts = [int((st & use).sum()) for st in stages]
                    low, high = wilson(counts[-1], n)
                    rows.append(
                        dict(
                            reference=ref,
                            match_arcsec=radius,
                            r0_arcmin=r0,
                            r1_arcmin=r1,
                            G0=g0,
                            G1=g1,
                            HST=n,
                            Gaia_field=counts[0],
                            with_VB21=counts[1],
                            Gaia_quality=counts[2],
                            final=counts[3],
                            fraction=counts[3] / n,
                            low95=low,
                            high95=high,
                            shifted_match_rate=float(
                                np.mean([st[use].mean() for st in shifted])
                            ),
                        )
                    )
    write_rows(HERE / "hubble_recovery.csv", rows)
    summary = dict(
        hst_rows=n_hst,
        optical_quality_rows=len(h),
        gaia_rows=len(g),
        hst_epoch=2015.0,
        gaia_epoch=2017.5,
        sha256=SHA256,
        frame_offset_arcsec=offset.tolist(),
        median_separation_arcsec=median_separation,
        **calibration,
    )
    (HERE / "hubble_checks.json").write_text(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalogue", type=Path)
    run(parser.parse_args().catalogue)
