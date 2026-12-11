"""Cross-check the observer-frame likelihood against the earlier independent integrator."""

import json
import numpy as np
from equilibrium import HERE, library, load_models
from fit_king import Observations, df_scores
from global_df import Integrator
from joint_cluster import ClusterData, START
from mock_survey import Survey, DISTANCE, KM_PER_PM
from recovery import fit, profiles


def run():
    survey = Survey()
    ids = np.sort(
        np.random.default_rng(1831).choice(len(survey.stars), 320, replace=False)
    )
    data = ClusterData(survey, ids)
    old = Observations(survey.stars[ids])
    king = library()[16]
    models = load_models()
    rebuilt = models[0]
    x = START.copy()
    x[8:] = [0, 2.0]
    checks = []
    for d in (4.74, 5.4):
        x[2] = np.log(d / 5)
        par = np.r_[10 * d / DISTANCE, 6.0, d, 0.0, 0.0, 0.0, 0.0, 0.0]
        # Convert both PM densities to mas/yr for comparison with the older code.
        logjac = len(ids) * 2 * np.log(KM_PER_PM)
        moment = (
            data.prediction(rebuilt, x).score(data.y).sum()
            + logjac
            - old.moment_score(king, par)
        )
        diffs = []
        for seed in (2331, 8894):
            new = Integrator(data, 12, seed).stars(rebuilt, x).sum() + logjac
            previous = df_scores(old, king, par, [par[:2]], 12, seed)[0].sum()
            diffs.append(new - previous)
        assert abs(moment) < 0.45 and max(abs(np.array(diffs))) < 1.8, (
            d,
            moment,
            diffs,
        )
        checks.append(
            dict(
                distance_kpc=d,
                stars=len(ids),
                moment_difference=moment,
                full_DF_differences=diffs,
            )
        )
    # The rapid quadratic refinement should agree with a densely sampled mass grid.
    cat = survey.observed()
    routine = profiles(fit(cat, models))["profiled"]
    dense = profiles(fit(cat, models, np.arange(0.3, 3.001, 0.025)))["profiled"]
    change = np.max(abs(2 * ((routine - routine.max()) - (dense - dense.max()))))
    assert change < 0.02, change
    (HERE / "likelihood_validation.json").write_text(
        json.dumps(
            dict(
                null_comparisons=checks,
                max_central_profile_loss_change=change,
                comparison_units="log density in angular PM and physical LOS velocity",
            ),
            indent=2,
        )
        + "\n"
    )
    print(checks, change)


if __name__ == "__main__":
    run()
