# Data and tables

[Project home](../README.md) · [Results](../01-results/README.md) · [Figures](../02-figures/README.md) · [Methods and code](../04-methods/README.md) · [References and earlier work](../05-references/README.md)

## Frequently used tables

| Looking for | File |
|---|---|
| Which Hubble stars survive Gaia cuts? | [Steps](../multimass/black_hole/selection/stages.csv) · [Pairs](../multimass/black_hole/selection/pairs.csv) · [DR3 and DR4](../multimass/black_hole/selection/releases.csv) · [HACKS](../multimass/black_hole/selection/validation.csv) |
| How do the tests compare? | [Withheld sectors](../multimass/black_hole/selection/held_out.csv) · [Mock recovery](../multimass/black_hole/selection/detection.csv) · [Common rule](../multimass/black_hole/selection/paired.csv) · [Real likelihood](../multimass/black_hole/selection/real_profile.csv) |
| Hubble and Gaia simulation inputs | [Masses by group](../multimass/black_hole/nested/joint_mock/tracers.csv) · [Inserted objects](../multimass/black_hole/nested/joint_mock/injections.json) |
| Real stars, updated models | [Parameters](../multimass/black_hole/nested/joint_mock/observed.csv) · [Full velocity scores](../multimass/black_hole/nested/joint_mock/full_observed.csv) |
| Simulations and fit recovery | [Detection rates](../multimass/black_hole/nested/joint_mock/recovery.csv) · [Recovered parameters](../multimass/black_hole/nested/joint_mock/recovered_parameters.csv) · [5,489 refits](../multimass/black_hole/nested/joint_mock/fits.csv) · [Full scores](../multimass/black_hole/nested/joint_mock/full_trials.csv) |
| Checks on the simulation | [Hubble predictions](../multimass/black_hole/nested/joint_mock/aperture.csv) · [Gaia selection](../multimass/black_hole/nested/joint_mock/central.csv) · [Integration accuracy](../multimass/black_hole/nested/joint_mock/resolution.csv) · [Replay](../multimass/black_hole/nested/joint_mock/checks.json) |
| Mass estimates by brightness | [Summary](../multimass/photometry/mass_summary.csv) |
| Counts before and after correcting for crowding | [Central measurements](../multimass/photometry/image_contrasts.csv) |
| Comparison with published counts | [Ring by ring](../multimass/photometry/profile_check.csv) |
| Gaia input and query history | [Candidates](../observed/members.csv) · [Queries and downloads](../observed/queries/) |
| Hubble motions | [Central candidates](../multimass/black_hole/nested/hubble_core.csv) |

Keep Gaia identifiers as text when importing into spreadsheets. The three stellar mass catalogues overlap. See the [column definitions](../multimass/photometry/METHODS.md) before joining them.

## File index

Compressed CSV files end in .gz. NumPy arrays end in .npz. Each table stays with the script that produces it.

<details>
<summary>Stellar masses and crowding</summary>

- [aperture_check.csv](../multimass/photometry/aperture_check.csv)
- [calibration.json](../multimass/photometry/calibration.json)
- [corrected_profiles.csv](../multimass/photometry/corrected_profiles.csv)
- [footprints.json](../multimass/photometry/footprints.json)
- [gaia_masses.csv.gz](../multimass/photometry/gaia_masses.csv.gz)
- [hacks_masses.csv.gz](../multimass/photometry/hacks_masses.csv.gz)
- [holdout.csv](../multimass/photometry/holdout.csv)
- [hugs.csv.gz](../multimass/photometry/hugs.csv.gz)
- [hugs_masses.csv.gz](../multimass/photometry/hugs_masses.csv.gz)
- [image_check.json](../multimass/photometry/image_check.json)
- [image_contrasts.csv](../multimass/photometry/image_contrasts.csv)
- [image_profiles.csv](../multimass/photometry/image_profiles.csv)
- [mass_summary.csv](../multimass/photometry/mass_summary.csv)
- [matched_check.json](../multimass/photometry/matched_check.json)
- [membership.csv](../multimass/photometry/membership.csv)
- [parsec_acs.dat](../multimass/photometry/parsec_acs.dat)
- [parsec_clear.dat](../multimass/photometry/parsec_clear.dat)
- [parsec_old.dat](../multimass/photometry/parsec_old.dat)
- [parsec_poor.dat](../multimass/photometry/parsec_poor.dat)
- [profile_check.csv](../multimass/photometry/profile_check.csv)
- [published_bins.csv](../multimass/photometry/published_bins.csv)
- [published_contrasts.csv](../multimass/photometry/published_contrasts.csv)
- [recovery.csv](../multimass/photometry/recovery.csv)
- [response.csv](../multimass/photometry/response.csv)
- [sequence.csv](../multimass/photometry/sequence.csv)
- [stack_trials.npz](../multimass/photometry/stack_trials.npz)

</details>

<details>
<summary>Hubble central motions</summary>

- [apertures.csv](../multimass/black_hole/nested/apertures.csv)
- [audit.csv](../multimass/black_hole/nested/audit.csv)
- [audit.json](../multimass/black_hole/nested/audit.json)
- [bridge.csv](../multimass/black_hole/nested/bridge.csv)
- [bridge_full.csv](../multimass/black_hole/nested/bridge_full.csv)
- [catalogue_check.json](../multimass/black_hole/nested/catalogue_check.json)
- [centre.csv](../multimass/black_hole/nested/centre.csv)
- [core_predictions.csv](../multimass/black_hole/nested/core_predictions.csv)
- [full_checks.csv](../multimass/black_hole/nested/full_checks.csv)
- [gaia_selection.csv](../multimass/black_hole/nested/gaia_selection.csv)
- [hubble_core.csv](../multimass/black_hole/nested/hubble_core.csv)
- [model_checks.csv](../multimass/black_hole/nested/model_checks.csv)
- [moment_fits.csv](../multimass/black_hole/nested/moment_fits.csv)
- [numerics.json](../multimass/black_hole/nested/numerics.json)
- [published.csv](../multimass/black_hole/nested/published.csv)
- [published_profile.csv](../multimass/black_hole/nested/published_profile.csv)
- [residuals.csv](../multimass/black_hole/nested/residuals.csv)
- [selection_check.json](../multimass/black_hole/nested/selection_check.json)
- [sensitivity.csv](../multimass/black_hole/nested/sensitivity.csv)

</details>

<details>
<summary>Gaia central mass models</summary>

- [baseline.npz](../multimass/black_hole/baseline.npz)
- [central_profiles.csv](../multimass/black_hole/central_profiles.csv)
- [confidence_df.csv](../multimass/black_hole/confidence_df.csv)
- [confidence_df_ellipsoid.csv](../multimass/black_hole/confidence_df_ellipsoid.csv)
- [confidence_family.csv](../multimass/black_hole/confidence_family.csv)
- [false_source_tests.csv](../multimass/black_hole/false_source_tests.csv)
- [fixed_sky/critical_values.csv](../multimass/black_hole/fixed_sky/critical_values.csv)
- [fixed_sky/recovery_summary.csv](../multimass/black_hole/fixed_sky/recovery_summary.csv)
- [fixed_sky/recovery_trials.csv.gz](../multimass/black_hole/fixed_sky/recovery_trials.csv.gz)
- [full_df_covariance.json](../multimass/black_hole/full_df_covariance.json)
- [generated_sky/critical_values.csv](../multimass/black_hole/generated_sky/critical_values.csv)
- [generated_sky/recovery_summary.csv](../multimass/black_hole/generated_sky/recovery_summary.csv)
- [generated_sky/recovery_trials.csv.gz](../multimass/black_hole/generated_sky/recovery_trials.csv.gz)
- [global_df_check.csv](../multimass/black_hole/global_df_check.csv)
- [global_df_fits.csv](../multimass/black_hole/global_df_fits.csv)
- [higher_remnants.npz](../multimass/black_hole/higher_remnants.npz)
- [hubble_mass_profiles.csv](../multimass/black_hole/hubble_mass_profiles.csv)
- [joint_cluster_fits.csv](../multimass/black_hole/joint_cluster_fits.csv)
- [likelihood_validation.json](../multimass/black_hole/likelihood_validation.json)
- [local_covariance.json](../multimass/black_hole/local_covariance.json)
- [low26_rem23.npz](../multimass/black_hole/low26_rem23.npz)
- [low26_rem8.npz](../multimass/black_hole/low26_rem8.npz)
- [low34_rem23.npz](../multimass/black_hole/low34_rem23.npz)
- [low34_rem8.npz](../multimass/black_hole/low34_rem8.npz)
- [lower_remnants.npz](../multimass/black_hole/lower_remnants.npz)
- [membership_selection.csv](../multimass/black_hole/membership_selection.csv)
- [membership_validation.json](../multimass/black_hole/membership_validation.json)
- [narrow_mass_check.csv](../multimass/black_hole/narrow_mass_check.csv)
- [other_shape.npz](../multimass/black_hole/other_shape.npz)
- [selection_stress.csv](../multimass/black_hole/selection_stress.csv)
- [shallower_cusp.npz](../multimass/black_hole/shallower_cusp.npz)
- [training_reference.csv](../multimass/black_hole/training_reference.csv)
- [validation.json](../multimass/black_hole/validation.json)

</details>

<details>
<summary>Mass segregation and telescope comparisons</summary>

- [controls/control_east.adql](../multimass/controls/control_east.adql)
- [controls/control_east.csv.gz](../multimass/controls/control_east.csv.gz)
- [controls/control_west.adql](../multimass/controls/control_west.adql)
- [controls/control_west.csv.gz](../multimass/controls/control_west.csv.gz)
- [controls/provenance.json](../multimass/controls/provenance.json)
- [df_grid.csv](../multimass/df_grid.csv)
- [distance_check.csv](../multimass/distance_check.csv)
- [ellipsoid.json](../multimass/ellipsoid.json)
- [ellipsoid_examples.csv](../multimass/ellipsoid_examples.csv)
- [error_calibration.csv](../multimass/error_calibration.csv)
- [error_sensitivity.csv](../multimass/error_sensitivity.csv)
- [hubble_checks.json](../multimass/hubble_checks.json)
- [hubble_pm_checks.json](../multimass/hubble_pm_checks.json)
- [hubble_pm_gaps.csv](../multimass/hubble_pm_gaps.csv)
- [hubble_pm_spreads.csv](../multimass/hubble_pm_spreads.csv)
- [hubble_recovery.csv](../multimass/hubble_recovery.csv)
- [joint_fits.csv](../multimass/joint_fits.csv)
- [king_models.npz](../multimass/king_models.npz)
- [mock_gaps.csv](../multimass/mock_gaps.csv)
- [moment_grid.csv](../multimass/moment_grid.csv)
- [outer_dispersions.csv](../multimass/outer_dispersions.csv)
- [outer_field_mixture.csv](../multimass/outer_field_mixture.csv)
- [outer_paired.csv](../multimass/outer_paired.csv)
- [parsec_ngc3201.dat](../multimass/parsec_ngc3201.dat)
- [photometric_masses.csv](../multimass/photometric_masses.csv)
- [photometric_refits.csv](../multimass/photometric_refits.csv)
- [photometric_scores.csv](../multimass/photometric_scores.csv)
- [preference_by_radius.csv](../multimass/preference_by_radius.csv)
- [refined.csv](../multimass/refined.csv)

</details>

<details>
<summary>Individual stars and rings</summary>

- [comparison.json](../individual/comparison.json)
- [confirmed/counts.json](../individual/confirmed/counts.json)
- [confirmed/grid.csv](../individual/confirmed/grid.csv)
- [confirmed/settings.json](../individual/confirmed/settings.json)
- [per_star_changes.csv](../individual/per_star_changes.csv)
- [refined/counts.json](../individual/refined/counts.json)
- [refined/grid.csv](../individual/refined/grid.csv)
- [refined/settings.json](../individual/refined/settings.json)
- [results/counts.json](../individual/results/counts.json)
- [results/grid.csv](../individual/results/grid.csv)
- [results/settings.json](../individual/results/settings.json)
- [rings/grid.csv](../individual/rings/grid.csv)
- [rings/summary.json](../individual/rings/summary.json)
- [shared/counts.json](../individual/shared/counts.json)
- [shared/grid.csv](../individual/shared/grid.csv)
- [shared/independent.json](../individual/shared/independent.json)
- [shared/settings.json](../individual/shared/settings.json)
- [shared/summary.json](../individual/shared/summary.json)
- [shared_pairs.csv](../individual/shared_pairs.csv)
- [shared_shortlist.csv](../individual/shared_shortlist.csv)
- [shortlist.csv](../individual/shortlist.csv)
- [verified_winners.json](../individual/verified_winners.json)

</details>

<details>
<summary>Gaia source catalogues</summary>

- [field.adql](../observed/field.adql)
- [field.csv.gz](../observed/field.csv.gz)
- [members.csv](../observed/members.csv)
- [neighbours.csv.gz](../observed/neighbours.csv.gz)
- [outer_field.adql](../observed/outer_field.adql)
- [outer_field.csv.gz](../observed/outer_field.csv.gz)
- [provenance.json](../observed/provenance.json)
- [sample.json](../observed/sample.json)
- [vb21_ngc3201.txt.gz](../observed/vb21_ngc3201.txt.gz)

</details>

<details>
<summary>Original Gaia fits</summary>

- [bright_only_model_grid.csv](../observed_results/bright_only_model_grid.csv)
- [bright_only_profiles.csv](../observed_results/bright_only_profiles.csv)
- [bright_secure_model_grid.csv](../observed_results/bright_secure_model_grid.csv)
- [bright_secure_profiles.csv](../observed_results/bright_secure_profiles.csv)
- [brightness_control.json](../observed_results/brightness_control.json)
- [brightness_control_draws.csv](../observed_results/brightness_control_draws.csv)
- [free_stellar_scale_model_grid.csv](../observed_results/free_stellar_scale_model_grid.csv)
- [pm_error_floor_model_grid.csv](../observed_results/pm_error_floor_model_grid.csv)
- [pm_error_floor_profiles.csv](../observed_results/pm_error_floor_profiles.csv)
- [rv_matched_model_grid.csv](../observed_results/rv_matched_model_grid.csv)
- [rv_matched_profiles.csv](../observed_results/rv_matched_profiles.csv)
- [secure_only_model_grid.csv](../observed_results/secure_only_model_grid.csv)
- [secure_only_profiles.csv](../observed_results/secure_only_profiles.csv)
- [shifted_8arcsec_model_grid.csv](../observed_results/shifted_8arcsec_model_grid.csv)
- [shifted_8arcsec_profiles.csv](../observed_results/shifted_8arcsec_profiles.csv)
- [standard_model_grid.csv](../observed_results/standard_model_grid.csv)
- [standard_profiles.csv](../observed_results/standard_profiles.csv)
- [summary.json](../observed_results/summary.json)

</details>

<details>
<summary>Original simulations</summary>

- [bh_injected_bh_grid.csv](../mock_results/bh_injected_bh_grid.csv)
- [bh_injected_bh_posterior.csv](../mock_results/bh_injected_bh_posterior.csv)
- [bh_injected_stars.csv](../mock_results/bh_injected_stars.csv)
- [convergence.json](../mock_results/convergence.json)
- [dark_injected_dark_grid.csv](../mock_results/dark_injected_dark_grid.csv)
- [dark_injected_dark_posterior.csv](../mock_results/dark_injected_dark_posterior.csv)
- [dark_injected_stars.csv](../mock_results/dark_injected_stars.csv)
- [null_bh_grid.csv](../mock_results/null_bh_grid.csv)
- [null_bh_posterior.csv](../mock_results/null_bh_posterior.csv)
- [null_dark_grid.csv](../mock_results/null_dark_grid.csv)
- [null_dark_posterior.csv](../mock_results/null_dark_posterior.csv)
- [null_stars.csv](../mock_results/null_stars.csv)
- [shifted_centre_bh_grid.csv](../mock_results/shifted_centre_bh_grid.csv)
- [shifted_centre_bh_posterior.csv](../mock_results/shifted_centre_bh_posterior.csv)
- [summary.json](../mock_results/summary.json)

</details>
