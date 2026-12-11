"""Test central mass recovery on different stellar populations and explicit PM selection."""

import csv
import numpy as np
from equilibrium import HERE, load_models
from catalogue import write_rows
from mock_survey import Survey
from recovery import Q_GRID, fit, profiles


def run(n=200):
    survey = Survey()
    baseline = load_models()
    survey.set_parent_rates(baseline[0])
    rows = []
    for k, (label, fixed, membership) in enumerate(
        [
            ("baseline", False, True),
            ("lower_remnants", True, False),
            ("higher_remnants", True, False),
            ("other_shape", True, False),
            ("shallower_cusp", True, False),
            ("low26_rem23", True, False),
            ("low34_rem8", True, False),
        ]
    ):
        path = (
            HERE / ("fixed_sky" if fixed else "generated_sky") / "critical_values.csv"
        )
        with path.open() as f:
            critical = {
                float(r["injected_q"]): float(r["cutoff"])
                for r in csv.DictReader(f)
                if r["method"] == "profiled"
            }
        models = load_models(label)
        for i in (0, 3, 5):
            losses = []
            counts = []
            for j in range(n):
                rng = np.random.default_rng([73100, k, i, j])
                cat = survey.draw(
                    models[i],
                    "extra",
                    rng,
                    fixed=fixed,
                    motion_selection=membership,
                    whole_cluster=membership,
                )
                profile = profiles(fit(cat, baseline))["profiled"]
                losses.append(2 * (profile.max() - profile))
                counts.append(len(cat.R))
            losses = np.array(losses)
            rows.append(
                dict(
                    truth_family=label,
                    motion_selection=membership,
                    injected_q=Q_GRID[i],
                    trials=n,
                    median_stars=np.median(counts),
                    detections=(losses[:, 0] > critical[0.0]).sum(),
                    contains_truth=(losses[:, i] <= critical[Q_GRID[i]]).sum(),
                )
            )
        write_rows(HERE / "selection_stress.csv", rows)
        print(label, flush=True)


if __name__ == "__main__":
    run()
