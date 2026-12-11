"""Compare the BH mass profiles of two telescopes on exactly the same stars."""

import argparse
from pathlib import Path
import numpy as np
from equilibrium import HERE, load_models
from catalogue import write_rows
from hubble_motion import crossmatch
from mock_survey import Survey, Catalogue, KM_PER_PM, sky_covariance
from observed_check import subset, record
from recovery import fit


def run(path):
    survey = Survey()
    central = np.sort(np.concatenate(list(survey.pools.values())))
    h, matched, _ = crossmatch(path)
    keep = (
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
    _, gaia, hst = np.intersect1d(
        survey.stars["source_id"][central],
        matched["source_id"][keep],
        return_indices=True,
    )
    cat = subset(survey.observed(), gaia)
    h = h[keep][hst]
    c, s = survey.c[central[gaia]], survey.s[central[gaia]]
    models = load_models()
    rows = []
    record(rows, "matched Gaia", "baseline", "moments", models, fit(cat, models))
    for corr in (-0.3, 0.0, 0.3):
        east, north = KM_PER_PM * h[:, 4], KM_PER_PM * h[:, 6]
        # Hubble reports motion relative to local reference stars. Allow a
        # constant east/north offset before comparing internal motions.
        east -= np.median(east)
        north -= np.median(north)
        motion = np.array([c * east + s * north, -s * east + c * north, cat.motion[2]])
        e, n = KM_PER_PM * h[:, 5], KM_PER_PM * h[:, 7]
        cov = sky_covariance(e * e, n * n, corr * e * n, c, s)
        hubble = Catalogue(
            cat.R,
            cat.group,
            motion,
            np.vstack([cov, cat.covariance[3]]),
            np.zeros_like(cat.extra),
        )
        record(
            rows,
            f"matched Hubble corr {corr:g}",
            "baseline",
            "moments",
            models,
            fit(hubble, models),
        )
    for row in rows:
        row.update(n_pm=len(cat.R), n_rv=int(np.isfinite(cat.motion[2]).sum()))
    write_rows(HERE / "hubble_mass_profiles.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("hacks", type=Path)
    run(p.parse_args().hacks)
