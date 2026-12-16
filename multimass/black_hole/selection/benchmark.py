"""Repeat the DR4 validation source filters and test on a second Hubble list."""

import argparse
from pathlib import Path
import numpy as np
from measure import HERE, central, match, tangent, measure, write_rows, R_EDGES
from hst_recovery import hst_g
from prepare_observed import K
from calibrate import design, logistic


def benchmark(path):
    dr4, xy = central("validation")
    # The HACKS sample is in a cluster-aligned 2010.1 frame. Where Gaia has
    # no PM, assume the median bulk motion only for the positional match.
    h = np.genfromtxt(
        HERE.parent / "nested" / "hubble_core.csv", names=True, delimiter=","
    )
    sky = np.column_stack((h["east_arcsec"], h["north_arcsec"]))

    def pm(key):
        mu = dr4[key]
        return np.where(np.isfinite(mu), mu, np.nanmedian(mu))

    gaia = tangent(dr4["ra"], dr4["dec"], pm("pmra"), pm("pmdec"), -7.4)
    idx, found, _ = match(sky, gaia, 0.12)
    G = dr4["phot_g_mean_mag"][idx]
    anchor = found & (abs(G - h["F606W"]) < 0.8)
    pred, _ = hst_g(h["F606W"], h["F814W"], G, anchor)
    d = measure(path, members=False)
    hugs = match(d.original, xy, 0.12)[1][d.target]
    radii = np.linalg.norm(xy, axis=1) / 60
    rows = []
    for label, r, g, ok in [
        ("HUGS", d.radius, d.G, hugs),
        ("HACKS", h["radius_arcsec"] / 60, pred, found),
    ]:
        for lo, hi in zip(R_EDGES[:-1], R_EDGES[1:]):
            area = np.pi * (hi**2 - lo**2) / 3600
            density = np.sum((radii >= lo) & (radii < hi)) / area
            for a, b in [(13, 17), (17, 18), (18, 19), (19, 19.5)]:
                use = (r >= lo) & (r < hi) & (g >= a) & (g < b)
                rows.append(
                    dict(
                        reference=label,
                        r0=lo,
                        r1=hi,
                        g0=a,
                        g1=b,
                        density_deg2=density,
                        n=use.sum(),
                        found=ok[use].sum(),
                    )
                )
    write_rows(HERE / "validation.csv", rows)

    # Compare speed measured by the two instruments on exactly the same stars.
    # Use Gaia IDs via propagation, not the HACKS final-match column, which
    # would remove the very Gaia failures we want to study.
    d = measure(path)
    s = d.s
    good = np.flatnonzero(d.stages[2])
    i = d.index[good]
    pos = tangent(s["ra"][i], s["dec"][i], s["pmra"][i], s["pmdec"][i], -7.4)
    ix, paired, _ = match(pos, sky, 0.12)
    take = good[paired]
    hub = h[ix[paired]]
    v = np.log1p(
        (K * hub["pm_e"]) ** 2 / (25 + (K * hub["err_e"]) ** 2)
        + (K * hub["pm_n"]) ** 2 / (25 + (K * hub["err_n"]) ** 2)
    )
    x, _ = design(d)
    rows = []
    for k, label in [(3, "linked"), (4, "membership"), (4, "both")]:
        use = d.stages[3, take] if label == "membership" else np.ones(len(take), bool)
        y = d.stages[k, take][use]
        # Draw the same stars for both instruments within each bootstrap replicate.
        # These intervals condition on the catalogue and ignore spatial correlations.
        rng = np.random.default_rng(3111)
        samples = rng.integers(len(y), size=(400, len(y)))
        for name, u in [("Gaia", d.speed[take]), ("HACKS", v)]:
            features = np.column_stack((x[take], u))[use]
            b = logistic(features, y)
            boot = [logistic(features[ix], y[ix])[-1] for ix in samples]
            rows.append(
                dict(
                    stage=label,
                    instrument=name,
                    n=len(y),
                    kept=y.sum(),
                    speed_slope=b[-1],
                    low=np.quantile(boot, 0.025),
                    high=np.quantile(boot, 0.975),
                )
            )
    write_rows(HERE / "independent_speed.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hugs", type=Path)
    benchmark(parser.parse_args().hugs)
