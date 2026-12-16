# Methods and code

[Project home](../README.md) · [Results](../01-results/README.md) · [Figures](../02-figures/README.md) · [Data and tables](../03-data/README.md) · [References and earlier work](../05-references/README.md)

## Choose a calculation

| Statistic | Formula | Interpretation |
|---|---|---|
| Ring fit | $Q=\sum_b[(\widehat\sigma_b-\sigma_b)/s_b]^2$ | Measured minus predicted spread divided by its error, squared and summed. Smaller wins. |
| Individual fit | $\ell=\sum_i\ln p_i$ | $p_i$ is a density for star $i$'s measured motions at its position. Larger wins. |
| Signed central loss | $D=2(\ell_{\rm without}-\ell_{\rm with})$ | Positive favours leaving out the extra mass. |
| Trial mass loss | $T(q)=2(\ell_{\rm best}-\ell_{\rm trial})$ | Nonnegative. Test against simulations for that mass fraction. |

Keep the stars, observed components and units fixed when comparing scores.

- [Mass estimates and artificial-star recovery](../multimass/photometry/METHODS.md)
- [Hubble motion predictions and central masses](../multimass/black_hole/nested/METHODS.md)
- [Gaia likelihood, simulations and confidence regions](../multimass/black_hole/METHODS.md)
- [Ring statistic Q and membership cuts](../multimass/README.md)
- [Individual motion likelihoods](../individual/README.md)

## Refitting the Hubble and Gaia samples

1. [Build the four stellar populations](../multimass/black_hole/nested/joint_mock/build.py) using the estimated group masses and solve for their common gravity.
2. [Draw new measurements](../multimass/black_hole/nested/joint_mock/draw.py) at fixed sky positions. [Refit 12 quantities](../multimass/black_hole/nested/joint_mock/fit_joint.py) for [each of 11 models](../multimass/black_hole/nested/joint_mock/recover.py).
3. [Score the full velocity distributions](../multimass/black_hole/nested/joint_mock/full.py) at those fitted parameters. Use three choices for the repeated test and all 11 for real stars.
4. [Predict the central Hubble stars](../multimass/black_hole/nested/joint_mock/holdout.py) and [repeat the Gaia cuts](../multimass/black_hole/nested/joint_mock/central.py) separately.
5. [Calibrate the decision](../multimass/black_hole/nested/joint_mock/summary.py) with $T=2(\ell_{\rm best}-\ell_0)$. Here $T$ equals the trial mass loss at $q=0$. [Replay checks](../multimass/black_hole/nested/joint_mock/verify.py) · [Figure](../multimass/black_hole/nested/joint_mock/figures_joint.py) · [Equations and run order](../multimass/black_hole/nested/METHODS.md#refitting-simulated-hubble-and-gaia-catalogues)

## Gaia recovery and motion selection

[Measure matches](../multimass/black_hole/selection/measure.py) · [Compare published surveys](../multimass/black_hole/selection/benchmark.py) · [Predict survival](../multimass/black_hole/selection/calibrate.py) · [Simulate](../multimass/black_hole/selection/simulate.py) · [Refit real stars](../multimass/black_hole/selection/refit.py) · [Check paired trials](../multimass/black_hole/selection/checks.py)

The [derivation and commands](../multimass/black_hole/METHODS.md#how-hubble-stars-enter-the-gaia-sample) describe all five steps and the two different likelihood tests.

## Run the checks

Use the repository root on the multimass-selection branch. These checks use the included data.

```sh
python -m pip install -r requirements.txt
python check_models.py
python individual/test_individual.py
python multimass/test_multimass.py
python multimass/black_hole/nested/test_nested.py
python multimass/photometry/test_photometry.py
```

<details>
<summary>Stellar masses and crowding</summary>

- [colours.py](../multimass/photometry/colours.py)
- [extract.py](../multimass/photometry/extract.py)
- [figures.py](../multimass/photometry/figures.py)
- [get_images.py](../multimass/photometry/get_images.py)
- [images.py](../multimass/photometry/images.py)
- [masses.py](../multimass/photometry/masses.py)
- [profiles.py](../multimass/photometry/profiles.py)
- [recovery.py](../multimass/photometry/recovery.py)
- [test_photometry.py](../multimass/photometry/test_photometry.py)

</details>

<details>
<summary>Hubble central motions</summary>

- [audit.py](../multimass/black_hole/nested/audit.py)
- [centre.py](../multimass/black_hole/nested/centre.py)
- [compare.py](../multimass/black_hole/nested/compare.py)
- [dynamics.py](../multimass/black_hole/nested/dynamics.py)
- [figures.py](../multimass/black_hole/nested/figures.py)
- [full_check.py](../multimass/black_hole/nested/full_check.py)
- [gaia_selection.py](../multimass/black_hole/nested/gaia_selection.py)
- [predict_core.py](../multimass/black_hole/nested/predict_core.py)
- [published.py](../multimass/black_hole/nested/published.py)
- [residuals.py](../multimass/black_hole/nested/residuals.py)
- [sample.py](../multimass/black_hole/nested/sample.py)
- [test_nested.py](../multimass/black_hole/nested/test_nested.py)
- [validate_embedded.py](../multimass/black_hole/nested/validate_embedded.py)

</details>

<details>
<summary>Gaia central mass models</summary>

- [confidence_family.py](../multimass/black_hole/confidence_family.py)
- [equilibrium.py](../multimass/black_hole/equilibrium.py)
- [false_sources.py](../multimass/black_hole/false_sources.py)
- [figures.py](../multimass/black_hole/figures.py)
- [global_df.py](../multimass/black_hole/global_df.py)
- [hubble_check.py](../multimass/black_hole/hubble_check.py)
- [joint_cluster.py](../multimass/black_hole/joint_cluster.py)
- [membership.py](../multimass/black_hole/membership.py)
- [mock_survey.py](../multimass/black_hole/mock_survey.py)
- [observed_check.py](../multimass/black_hole/observed_check.py)
- [recovery.py](../multimass/black_hole/recovery.py)
- [selection_stress.py](../multimass/black_hole/selection_stress.py)
- [validate.py](../multimass/black_hole/validate.py)
- [validate_likelihood.py](../multimass/black_hole/validate_likelihood.py)

</details>

<details>
<summary>Mass segregation and telescope comparisons</summary>

- [catalogue.py](../multimass/catalogue.py)
- [distance_check.py](../multimass/distance_check.py)
- [error_sensitivity.py](../multimass/error_sensitivity.py)
- [field_controls.py](../multimass/field_controls.py)
- [fit_king.py](../multimass/fit_king.py)
- [get_hugs.py](../multimass/get_hugs.py)
- [hst_recovery.py](../multimass/hst_recovery.py)
- [hubble_motion.py](../multimass/hubble_motion.py)
- [joint_fit.py](../multimass/joint_fit.py)
- [mock_brightness.py](../multimass/mock_brightness.py)
- [models.py](../multimass/models.py)
- [outer_membership.py](../multimass/outer_membership.py)
- [photometric_masses.py](../multimass/photometric_masses.py)
- [plot_checks.py](../multimass/plot_checks.py)
- [refine_king.py](../multimass/refine_king.py)
- [test_multimass.py](../multimass/test_multimass.py)
- [where_preference.py](../multimass/where_preference.py)

</details>

<details>
<summary>Individual stars and rings</summary>

- [check_shared.py](../individual/check_shared.py)
- [check_winners.py](../individual/check_winners.py)
- [compare_rings.py](../individual/compare_rings.py)
- [individual_fit.py](../individual/individual_fit.py)
- [refine.py](../individual/refine.py)
- [report.py](../individual/report.py)
- [shared_gravity.py](../individual/shared_gravity.py)
- [test_individual.py](../individual/test_individual.py)

</details>

<details>
<summary>Project setup and original models</summary>

- [check_brightness.py](../check_brightness.py)
- [check_models.py](../check_models.py)
- [cluster_likelihood.py](../cluster_likelihood.py)
- [cluster_model.py](../cluster_model.py)
- [download_gaia.py](../download_gaia.py)
- [first_model.py](../first_model.py)
- [fit_observed.py](../fit_observed.py)
- [mock_gaia.py](../mock_gaia.py)
- [plot_mock.py](../plot_mock.py)
- [plot_selection.py](../plot_selection.py)
- [prepare_observed.py](../prepare_observed.py)
- [run_mock.py](../run_mock.py)

</details>
