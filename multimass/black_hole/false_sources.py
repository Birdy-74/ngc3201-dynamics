"""Inject entirely spurious catalogue entries carrying no underlying stellar orbit."""

import csv
import numpy as np
from equilibrium import HERE, load_models
from mock_survey import Catalogue, Survey, HALF_RADIUS, KM_PER_PM
from catalogue import write_rows
from recovery import Q_GRID, fit, profiles


def append_false_sources(stars, n, rng):
    # Already-published false entries can have believable formal errors. Give
    # them independent sky positions and heavy-tailed PMs near the cluster.
    R = 1.5 * np.sqrt(rng.random(n)) / HALF_RADIUS
    ring = np.digitize(stars.R * HALF_RADIUS, [0.4, 0.8])
    new_ring = np.digitize(R * HALF_RADIUS, [0.4, 0.8])
    donor = np.empty(n, dtype=int)
    for i in range(3):
        take = new_ring == i
        donor[take] = rng.choice(np.flatnonzero(ring == i), take.sum())
    y = np.vstack(
        [0.35 * KM_PER_PM * rng.standard_t(3, size=(2, n)), np.full(n, np.nan)]
    )
    cov = stars.covariance[:, donor].copy()
    cov[3] = np.nan
    fake = Catalogue(R, stars.group[donor], y, cov, stars.extra[:, donor])
    return Catalogue(
        *(
            np.concatenate([getattr(stars, k), getattr(fake, k)], axis=-1)
            for k in vars(stars)
        )
    )


def run(n=200):
    models = load_models()
    survey = Survey()
    survey.set_parent_rates(models[0])
    with (HERE / "generated_sky" / "critical_values.csv").open() as f:
        threshold = next(
            float(r["cutoff"])
            for r in csv.DictReader(f)
            if r["method"] == "profiled" and float(r["injected_q"]) == 0
        )
    rows = []
    for k in (0, 3, 5):
        flags = [[], [], []]
        counts = [[], [], []]
        for rep in range(n):
            rng = np.random.default_rng([83151, k, rep])
            stars = survey.draw(
                models[k], "extra", rng, motion_selection=True, whole_cluster=True
            )
            for i, rate in enumerate((0.0, 0.005, 0.02)):
                added = rng.poisson(rate * len(stars.R))
                cat = append_false_sources(stars, added, rng)
                curve = profiles(fit(cat, models))["profiled"]
                flags[i].append(2 * (max(curve) - curve[0]) > threshold)
                counts[i].append(added)
        for i, rate in enumerate((0.0, 0.005, 0.02)):
            rows.append(
                dict(
                    q=Q_GRID[k],
                    false_entry_rate=rate,
                    trials=n,
                    median_false_entries=np.median(counts[i]),
                    detections=np.sum(flags[i]),
                )
            )
    write_rows(HERE / "false_source_tests.csv", rows)


if __name__ == "__main__":
    run()
