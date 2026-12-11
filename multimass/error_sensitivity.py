"""How sensitive are the Gaia multimass preferences to underestimated motion errors?

Estimate the excess Gaia-minus-Hubble scatter in the inner 1.5 arcmin, by
brightness, radius and sky axis. Use one half of the matched stars to set
the extra variance for the other half. Assigning some or all of the excess
to Gaia brackets a measurement assumption; Hubble has its own systematics.
"""

import argparse
from pathlib import Path
import numpy as np
from catalogue import HERE, write_rows
from hubble_motion import crossmatch
from fit_observed import dispersion_mle
from fit_king import Observations, df_scores, row
from joint_fit import improve
from models import library
from prepare_observed import K, axes_on_sky, RA, DEC
from refine_king import read, observations, parameters


def calibrate(obs, path):
    h, matched, _ = crossmatch(path)
    ids = obs.s["source_id"]
    # An ID-based split fixed before using either survey's measured motion.
    order = np.argsort(ids)
    fold = np.zeros(len(ids), int)
    fold[np.random.default_rng(11071).permutation(order)[::2]] = 1
    mi = order[np.searchsorted(ids[order], matched["source_id"])]
    np.testing.assert_array_equal(ids[mi], matched["source_id"])
    flags = (
        (h[:, 5] > 0)
        & (h[:, 5] < 0.2)
        & (h[:, 7] > 0)
        & (h[:, 7] < 0.2)
        & (h[:, 8:10].max(axis=1) < 2.5)
        & (h[:, 8:10].min(axis=1) >= 0)
        & (h[:, 12] >= 3)
        & (h[:, 11] >= 5)
        & (h[:, 11] >= 0.8 * h[:, 10])
    )
    centre = np.array(axes_on_sky(RA, DEC))
    bulk = (obs.base * [K, K, 1]) @ centre
    extra = np.zeros((len(ids), 2))
    rows = []
    for a, b in [(0, 0.4), (0.4, 0.8), (0.8, 1.5)]:
        for bright in (True, False):
            cell = (
                ((obs.s["phot_g_mean_mag"] <= 18) == bright)
                & (obs.s["radius_arcmin"] >= a)
                & (obs.s["radius_arcmin"] < b)
            )
            for target in (0, 1):
                train = cell[mi] & flags & (fold[mi] != target)
                keep = cell & (fold == target)
                for axis, (name, ix, local) in enumerate(
                    [("pmra", 4, obs.e), ("pmdec", 6, obs.n)]
                ):
                    y = (
                        K * (matched[name][train] - h[train, ix])
                        - local[mi[train]] @ bulk
                    )
                    err = K * np.hypot(
                        matched[name + "_error"][train], h[train, ix + 1]
                    )
                    floor = dispersion_mle(y, err).x[1] / K
                    extra[keep, axis] = floor
                    rows.append(
                        dict(
                            inner=a,
                            outer=b,
                            bright=bright,
                            axis=name,
                            applied_fold=target,
                            training_matches=int(train.sum()),
                            applied_stars=int(keep.sum()),
                            extra_masyr=floor,
                        )
                    )
    write_rows(HERE / "error_calibration.csv", rows)
    return extra


def run(path):
    original = observations()
    extra = calibrate(original, path)
    shapes = library()
    reference = [r for r in read("joint_fits.csv") if int(r["power"]) == 11]
    if len(reference) != 5:
        raise RuntimeError("Complete the baseline joint fits first")
    rows = []
    for fraction in (0.0, 0.5, 1.0):
        s = original.s.copy()
        old = s["pmra_error"] * s["pmdec_error"] * s["pmra_pmdec_corr"]
        for axis, name in enumerate(["pmra_error", "pmdec_error"]):
            s[name] = np.sqrt(s[name] ** 2 + fraction * extra[:, axis] ** 2)
        s["pmra_pmdec_corr"] = old / (s["pmra_error"] * s["pmdec_error"])
        obs = Observations(s)
        for r in reference:
            i = int(r["model"])
            m, p = shapes[i], parameters(r)
            if fraction:
                # Re-screen continuous parameters because a slower central
                # population can move both the best size and the best distance.
                p, _ = obs.fit_moments(m)
                for power, seed in [(7, 2191), (8, 3359)]:
                    p = improve(obs, m, p, power, seed)
            for power, seed in [(9, 7291), (10, 8923)]:
                bright, faint = df_scores(obs, m, p, [p[:2]], power, seed)[0]
                rows.append(
                    dict(
                        fraction_assigned_to_gaia=fraction,
                        power=power,
                        **row(i, m, p, bright + faint),
                        bright_loglike=bright,
                        faint_loglike=faint,
                    )
                )
            write_rows(HERE / "error_sensitivity.csv", rows)
            print("Assigned variance fraction", fraction, "model", i, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hacks_bundle", type=Path)
    run(parser.parse_args().hacks_bundle)
