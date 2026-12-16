"""Measure catalogue, brightness, quality, association and membership separately."""

import argparse
import gzip
import hashlib
import io
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.spatial import cKDTree
from scipy.special import expit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from equilibrium import load_models as load_models
from catalogue import astrometry_ok, final_sample, write_rows
from hst_recovery import match, reference_catalogues, tangent, wilson
from mock_survey import R_EDGES, G_EDGES, speed_measure

STAGES = ("DR4", "G_limit", "quality", "linked", "final")


def central(dr):
    """Check cached ESA cone against its count and checksum, then propagate to 2015."""
    info = json.loads((HERE / "fields.json").read_text())[str(dr)]
    stem = "validation_dr4" if dr == "validation" else f"central_dr{dr}"
    raw = gzip.decompress((HERE / f"{stem}.csv.gz").read_bytes())
    if hashlib.sha256(raw).hexdigest() != info["sha256_uncompressed"]:
        raise ValueError("Central catalogue checksum failed")
    s = np.genfromtxt(io.BytesIO(raw), names=True, delimiter=",")
    assert len(s) == info["rows"]
    pos = tangent(
        s["ra"],
        s["dec"],
        np.nan_to_num(s["pmra"]),
        np.nan_to_num(s["pmdec"]),
        {3: -1.0, 4: -2.5, "validation": -2.5}[dr],
    )
    return s, pos


def pair_probability(separation, contrast):
    """Ziegler et al. 2026, equations 1-2. Use estimated G for red contrast."""
    half = 0.184 + (contrast / 6.35) ** 3.27
    return 0.96 * expit(8.7 * np.log(np.maximum(separation, 1e-12) / half))


def dr3_probability(G, m10):
    """Cantat-Gaudin et al. 2023, Eq. 1, GaiaUnlimited surveyTCG coefficients."""

    def broken(a, b, c):
        return a * m10 + b + (c - a) * max(0.0, m10 - 20.519369625540833)

    mid = broken(0.9848761394197864, 0.6473155510230146, 0.6929084598209412)
    width = broken(-0.003935382139847386, 0.2230529402297744, -0.09331877468160235)
    shape = broken(0.006144107896473064, 0.03681705933744438, 0.35140564525722895)
    return 1 - expit(2 * (G - mid) / width) ** shape


def neighbours(h, G, color, target):
    """Find the nearest brighter optical source, including possible nonmembers."""
    eligible = (color > 0.25) & (color < 1.8) & np.isfinite(G)
    tree = cKDTree(h)
    separation = np.full(len(target), np.inf)
    contrast = np.zeros(len(target))
    primary = np.full(len(target), -1)
    count = np.zeros(len(target), int)
    for k, (i, near) in enumerate(zip(target, tree.query_ball_point(h[target], 2.0))):
        near = np.asarray(near)
        near = near[eligible[near] & (near != i)]
        count[k] = len(near)
        bright = near[G[near] < G[i]]
        if len(bright):
            dist = np.linalg.norm(h[bright] - h[i], axis=1)
            j = bright[dist.argmin()]
            primary[k] = j
            contrast[k] = G[i] - G[j]
            separation[k] = dist.min()
    return separation, contrast, primary, count


def measure(path, tolerance=0.12, members=True):
    h, r, s, g, color, mag, prob, *_ = reference_catalogues(path)
    mask = (r < 1.5) & (mag >= 13) & (mag < 19.5) & (color > 0.25) & (color < 1.8)
    if members:
        mask &= prob >= 90
    target = np.flatnonzero(mask)
    rho, dm, primary, count = neighbours(h, mag, color, target)
    dr4, xy = central(4)
    full_index, found, _ = match(h, xy, tolerance)
    idx, old, _ = match(h, g, tolerance)
    # A fainter neighbour can change the mutual nearest match in the deeper list.
    # Require the *same* object throughout the chain. Do not transfer its PM.
    same = np.linalg.norm(g[idx] - xy[full_index], axis=1) < 1e-5
    limited = found & old & same & (dr4["phot_g_mean_mag"][full_index] <= 19.5)
    quality = limited & astrometry_ok(s)[idx]
    linked = quality & np.isfinite(s["prob"][idx])
    final = linked & final_sample(s)[idx]
    stages = np.array([found, limited, quality, linked, final])[:, target]
    assert np.all(stages[1:] <= stages[:-1])
    assert len(set(idx[final])) == final.sum()
    speed = np.zeros(len(r))
    i = idx[quality]
    speed[quality] = speed_measure(
        s["vR_kms"][i],
        s["vT_kms"][i],
        s["errR_kms"][i] ** 2,
        s["errT_kms"][i] ** 2,
        s["covRT_kms2"][i],
    )
    # The fixed scene is the Hubble reference, including Hubble's own selection.
    return SimpleNamespace(
        h=h[target],
        radius=r[target],
        G=mag[target],
        stages=stages,
        s=s,
        index=idx[target],
        speed=speed[target],
        rho=rho,
        dm=dm,
        count=count,
        primary_seen=(primary >= 0) & found[primary],
        old_final=(old & final_sample(s)[idx])[target],
        original=h,
        target=target,
        xy=xy,
    )


def external(d):
    """Use the optical reference before membership cuts for survey comparisons."""
    dr3, pos = central(3)
    r3 = np.linalg.norm(pos, axis=1) / 60
    few = (dr3["astrometric_matched_transits"] <= 10) & np.isfinite(
        dr3["phot_g_mean_mag"]
    )
    recovered = match(d.original, pos, 0.12)[1][d.target]
    rows = []
    for lo, hi in zip(R_EDGES[:-1], R_EDGES[1:]):
        sample = few & (r3 >= lo) & (r3 < hi)
        m10 = np.median(dr3["phot_g_mean_mag"][sample])
        for a, b in zip(G_EDGES[:-1], G_EDGES[1:]):
            use = (d.radius >= lo) & (d.radius < hi) & (d.G >= a) & (d.G < b)
            rows.append(
                dict(
                    r0=lo,
                    r1=hi,
                    g0=a,
                    g1=b,
                    reference=use.sum(),
                    low_transit=sample.sum(),
                    m10=m10,
                    dr3_expected=dr3_probability(d.G[use], m10).sum(),
                    dr3_found=recovered[use].sum(),
                    dr4_found=d.stages[0, use].sum(),
                )
            )
    write_rows(HERE / "releases.csv", rows)

    # Require a recovered primary, so recovery means both stars have separate matches.
    pairs = d.primary_seen & (d.dm <= 5)
    rows = []
    for name, sample in [
        ("all", pairs),
        ("isolated", pairs & (d.count == 1)),
        ("primary_G_6_16", pairs & (d.G - d.dm >= 6) & (d.G - d.dm <= 16)),
    ]:
        p = pair_probability(d.rho, d.dm)
        for lo, hi in zip([0, 0.2, 0.3, 0.5, 1], [0.2, 0.3, 0.5, 1, 2.001]):
            use = sample & (d.rho >= lo) & (d.rho < hi)
            n, k = use.sum(), d.stages[0, use].sum()
            if n:
                low, high = wilson(k, n)
                rows.append(
                    dict(
                        sample=name,
                        low=lo,
                        high=min(hi, 2),
                        n=n,
                        recovered=k,
                        rate=k / n,
                        low95=low,
                        high95=high,
                        published_mean=p[use].mean(),
                    )
                )
    write_rows(HERE / "pairs.csv", rows)


def audit(path):
    rows, checks = [], []
    for members in (False, True):
        for tol in (0.08, 0.12, 0.18):
            d = measure(path, tol, members)
            if not members and tol == 0.12:
                external(d)
            shifted = [
                match(d.original + delta, d.xy, tol)[1][d.target].mean()
                for delta in [(2, 0), (-2, 0), (0, 2), (0, -2)]
            ]
            checks.append(
                dict(
                    members=members,
                    tolerance=tol,
                    n=len(d.G),
                    shifted_rate=np.mean(shifted),
                    original=d.old_final.sum(),
                    changed=(d.old_final != d.stages[-1]).sum(),
                    **dict(zip(STAGES, d.stages.sum(axis=1))),
                )
            )
            if tol != 0.12:
                continue
            for lo, hi in zip(R_EDGES[:-1], R_EDGES[1:]):
                for a, b in [(13, 18), (18, 19.5)]:
                    for left, right in [
                        (0, 0.5),
                        (0.5, 1),
                        (1, 2.001),
                        (2.001, np.inf),
                        (0, np.inf),
                    ]:
                        use = (
                            (d.radius >= lo)
                            & (d.radius < hi)
                            & (d.G >= a)
                            & (d.G < b)
                            & (d.rho >= left)
                        )
                        if np.isfinite(right):
                            use &= d.rho < right
                        if not use.any():
                            continue
                        rows.append(
                            dict(
                                members=members,
                                r0=lo,
                                r1=hi,
                                g0=a,
                                g1=b,
                                sep0=left,
                                sep1=right,
                                n=use.sum(),
                                **dict(zip(STAGES, d.stages[:, use].sum(axis=1))),
                            )
                        )
    write_rows(HERE / "stages.csv", rows)
    write_rows(HERE / "matching.csv", checks)
    print(*checks, sep="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hugs", type=Path)
    audit(parser.parse_args().hugs)
