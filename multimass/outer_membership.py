"""Compare the same outer Gaia field under nested motion-based membership cuts."""

import argparse
import numpy as np
from catalogue import HERE, field, astrometry_ok, write_rows
from fit_observed import dispersion_mle, fit_dispersion


def run(repeats=200):
    s = field()
    good = astrometry_ok(s) & (s["phot_g_mean_mag"] <= 18)
    # Independent spectroscopic check. No proper-motion membership requirement.
    spec = (
        (s["radial_velocity_error"] > 0)
        & (s["radial_velocity_error"] < 10)
        & (np.abs(s["vlos_kms"]) < 15)
    )
    rng = np.random.default_rng(32411)
    rows, paired = [], []
    for a, b in [(8.5, 12), (12, 16), (16, 21)]:
        annulus = good & (s["radius_arcmin"] >= a) & (s["radius_arcmin"] < b)
        for channel in ("R", "T"):
            v, e = (s[k][annulus] for k in (f"v{channel}_kms", f"err{channel}_kms"))
            p, rv = s["prob"][annulus], spec[annulus]
            for label, mask in [(str(t), p >= t) for t in (0.1, 0.5, 0.9, 0.99)] + [
                ("RV only", rv)
            ]:
                n = int(mask.sum())
                mu, sig, lo, hi = (
                    fit_dispersion(v[mask], e[mask]) if n >= 12 else (np.nan,) * 4
                )
                rows.append(
                    dict(
                        inner=a,
                        outer=b,
                        channel=channel,
                        selection=label,
                        n=n,
                        sigma=sig,
                        low68=lo,
                        high68=hi,
                        eligible_by_rv=int(rv.sum()),
                        rv_stars_retained=int((rv & mask).sum()),
                    )
                )
            # Paired resampling retains the overlap between thresholds. Intervals
            # describe sensitivity within the recorded catalogue, including contamination.
            keep = p >= 0.1
            v, e, p = v[keep], e[keep], p[keep]
            thresholds = [0.1, 0.5, 0.9, 0.99]
            cuts = [np.flatnonzero(p >= t) for t in thresholds]

            def sigmas(idx):
                return np.array(
                    [
                        dispersion_mle(v[j], e[j]).x[1]
                        for t in thresholds
                        for j in [idx[p[idx] >= t]]
                    ]
                )

            full = sigmas(np.arange(len(v)))
            draws = np.array(
                [sigmas(rng.integers(len(v), size=len(v))) for _ in range(repeats)]
            )
            for k, t in enumerate(thresholds):
                if t == 0.9:
                    continue
                low, high = np.quantile(draws[:, k] - draws[:, 2], [0.025, 0.975])
                paired.append(
                    dict(
                        inner=a,
                        outer=b,
                        channel=channel,
                        cut=t,
                        reference=0.9,
                        delta_kms=full[k] - full[2],
                        low95=low,
                        high95=high,
                        n=len(cuts[k]),
                        repeats=repeats,
                    )
                )
    write_rows(HERE / "outer_dispersions.csv", rows)
    write_rows(HERE / "outer_paired.csv", paired)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=200)
    run(parser.parse_args().repeats)
