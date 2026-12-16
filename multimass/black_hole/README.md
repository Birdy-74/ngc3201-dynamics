# Does NGC 3201 need a central black hole?

**Scope.** This experiment uses Gaia motions and Hubble checks on measurement errors. A separate follow-up uses Hubble itself to predict the motions in the centre. Keep the two samples and their uncertainty estimates separate.

**The Gaia and Hubble motions are compatible with zero central black-hole mass.** We tested 56 gravitational equilibria in which stars of different masses have different spatial and velocity distributions. All four stellar populations and any central black hole contribute to the same gravity.

The full Gaia fit uses 12,431 stars, including 494 with line-of-sight velocities. The central experiments use the 1,533 selected stars within 1.5 arcmin and with Gaia magnitude G between 13 and 19.5. Only 49 of these have a line-of-sight velocity, and only five lie within 0.1 arcmin of the adopted centre.

## Could the sample hide a black hole?

A fast-moving star can carry evidence of a central mass. If the membership procedure rejects fast stars more often, that evidence becomes harder to see. We tested this on the **1,274 stars shared by the Hubble reference and selected Gaia samples**. This smaller sample has 19 line-of-sight velocities. The earlier central Gaia analysis used 1,533 stars because it did not require a Hubble reference match.

We found that stars with faster **Gaia-measured** motions were less likely to survive. We could also measure the speed with Hubble for 1,509 of the 1,619 stars with usable Gaia motions. On those same stars, the relationship was weaker and uncertain with Hubble speeds. Measurement problems can make a star appear fast and make a match unreliable. We cannot infer that the missing stars really move faster.

For the simulations we kept the 3,070 Hubble positions and their neighbours fixed. We drew a new depth and velocity for each star, added correlated measurement errors and applied the five cuts. Each simulated cluster went through two versions of the last two steps, one with and one without a dependence on measured speed. The two versions shared the same stars, errors and random draws.

| Central mass inserted | Speed omitted | Speed included |
|---|---:|---:|
| Zero, so any detection is false | 21/500 | 20/500 |
| 907 solar masses | 166/500 | 162/500 |
| 1,815 solar masses | 436/500 | 425/500 |

Each column uses its own detection threshold calibrated on another 1,000 simulations with zero central mass. This gives both tests the same target false-alarm rate of 5%. Counting the paired versions gives 5,000 fits. **The test missed about two thirds of the 907-solar-mass holes** when speed affected selection.

What if we keep the decision rule fixed? At the speed-dependent threshold, detections of the 907-solar-mass hole fell from 194 to 162. False alarms also fell, from 29 to 20. This explains why the difference is smaller after recalibrating each threshold.

![Paired simulations and the central mass fit with and without correcting for motion selection](selection/mass_test.png)

**Real stars.** The test statistic is $T=2[\ell_{\rm best}-\ell(0)]$, where the same fitting procedure is used on real and simulated stars. We obtained $T=0.616$. Of the 1,000 zero-hole simulations with speed-dependent selection, 144 scored at least as high. The simulated tail probability is $(144+1)/(1000+1)=0.145$. **The data do not establish a detection.** This probability describes results under one zero-hole model.

**A separate check.** We also corrected the velocity likelihood explicitly for preferential loss of fast measurements. The best tested ratio $M_\bullet/M_\star$ stayed at 0.5%. The corresponding mass moved from 574 to 604 solar masses as the fitted stellar mass changed. Zero remained close in score. The two curves on the right show how little this changed the preference. The simulated threshold above applies only to the original statistic.

These simulations test our survey procedure on one arrangement of stars and one family of cluster models. They use the earlier bright and faint mass assignments. They cannot recover Hubble's missing stars, determine whether an unseen central mass is compact or extended, or set a general upper limit.

## Could central measurement errors imitate a black hole?

The observed variance is modelled as $\sigma_{\rm obs}^2=\sigma_{\rm stars}^2+e_i^2+\lambda V_{\rm excess}$ per component. Here $e_i$ is the quoted error, $V_{\rm excess}$ comes from comparing matched stars and $\lambda$ is the fraction assigned to Gaia. If the last term is missing, the fit can raise the mass to explain the extra spread.

For a trial fraction $q=M_\bullet/M_\star$, let $\ell(q)$ be the best sum of log motion densities after fitting the other allowed parameters. The loss is

$$
T(q)=2[\max_{q'}\ell(q')-\ell(q)].
$$

In the detection experiments we simulate the losses under each proposed fraction. We count a detection if $T(0)$ exceeds the calibrated cutoff. If 9 of 300 trials with zero injected mass do this, the false detection rate is $9/300=3\%$.

The answer depends strongly on how freely the **stellar mass of the whole cluster** can vary. We made 300 independent validation catalogues with no black hole, the actual Gaia sky positions and the full extra motion scatter inferred from Gaia–Hubble differences. All four entries below refer to the same simulated catalogues. A detection means that the calibrated test excluded a zero black-hole mass.

| Stellar mass allowed in the fit | Trust only quoted Gaia errors | Fit the extra central scatter |
|---|---:|---:|
| Initial scan, 70–130% of the true stellar mass | 266/300 false detections (88.7%) | 11/300 (3.7%) |
| Expanded scan, 30–300% | 1/300 (0.3%) | 9/300 (3.0%) |

With the wider range, ignoring the extra scatter made the cluster's inferred stellar mass **42.4% too high at the median**. In 294 of 300 mocks its fitted value exceeded the old ceiling.

Allowing the extra scatter brought the median to **97.7% of the input stellar mass**. The early scan had forced excess motion into the central mass because it had capped the other source of gravity. The very low false-alarm rate of the wider quoted-error fit conceals a serious error in the inferred stellar mass.

![False black-hole detections under two stellar-mass ranges and detection power at the real and simulated sky positions](recovery.png)

## How large a black hole could the central Gaia sample see?

We generated member velocities from the full stellar distribution and fitted each mock without giving the fitter its true mass or the stars' depths. The table uses the actual Gaia positions, the empirically enlarged central errors and a fit that allows that enlargement. The injected stellar mass was 181,472 solar masses. There are 300 fresh test catalogues per row.

| Injected black-hole mass (solar masses) | Catalogues detecting a black hole | Detection rate (95% counting interval) |
|---:|---:|---:|
| 0 | 9/300 | 3% (2–6%) |
| 454 | 21/300 | 7% (5–10%) |
| 907 | 80/300 | 27% (22–32%) |
| 1,361 | 203/300 | 68% (62–73%) |
| 1,815 | 253/300 | 84% (80–88%) |
| 3,629 | 289/300 | 96% (94–98%) |

A hole of several hundred solar masses could easily be missed. Sampling fresh sky positions from the same reference equilibrium gave **296/300 detections** at 1,815 solar masses, compared with **253/300** at the actual Gaia positions.

Across all eight injected masses and three noise scenarios, the calibrated central confidence set contained the true mass fraction in **6,957/7,200** independent fixed-position tests (96.6%) and **6,939/7,200** generated-position tests (96.4%). Each design used another 4,800 catalogues to set its cutoffs.

On the real central Gaia sample the noise-aware moment fit peaks at a black-hole fraction of **0.25%**. The loss at zero is only **0.35** in twice log likelihood, against an independently simulated zero-mass cutoff of **2.90**. The central test retains the grid values **0, 0.1%, 0.25%, 0.5% and 0.75%**. It holds the centre, distance, cluster motion, size and reference population fixed. The global comparison below allows those quantities to vary.

Using the full shape of the velocity distribution on those same central measurements selects **zero** at all three integration resolutions. At 4,096 draws per star the 0.25% model is only **0.34** behind zero in twice log likelihood.

Detection and accurate mass measurement are separate questions. In an independent validation catalogue with a genuine 1,815-solar-mass hole, the full likelihood preferred 3,629 solar masses. The true 1% fraction was only 1.59 behind the best, while zero was 17.27 behind.

## What does the full Gaia catalogue prefer?

**Numerical update.** Recomputing the projected density and gravitational potential on a finer grid changes the 3.81 loss quoted below to 4.00 at the same fitted parameters. The ordering is unchanged. The published tables below retain their original values.

The fit lets the distance, centre, cluster motion, size, stellar mass, central measurement scatter and outlier fraction move together. It also tries different amounts of low-mass stars and remnants. In the initial full-distribution comparison, both independent integrations selected **zero central mass**.

Moving from zero to 0.1%, 0.5% and 1% of stellar mass cost **3.5, 22.2 and 61.9** respectively in twice log likelihood at the better-resolved integration. Each fraction gets its own refitted cluster. The log-likelihood differences rank models under this error law. The confidence calculation checks how well those rankings distinguish models when the contaminant distribution is uncertain.

After further refinement the highest-likelihood model still has **zero central mass**. The strongest tested positive alternative contains about **226 solar masses** at the centre. Its twice-log-likelihood loss is **3.81** at both 2,048 and 4,096 draws per star. The winning population assigns 26% of the stellar mass to the lightest group and 8% to remnants. These fractions identify the best tested combination. Other combinations survive the confidence test.

| Quantity | Highest-likelihood model |
|---|---:|
| Stellar mass including remnants | 225,300 solar masses |
| Three-dimensional stellar half-mass radius | 9.49 pc |
| Distance | 5.06 kpc |
| Bulk proper motion, east and north | +8.3405, −1.9717 mas/yr |
| Bulk line-of-sight velocity | +495.03 km/s |
| Centre relative to the catalogue centre | 10.6 arcsec west, 4.6 arcsec north |
| Share of central Gaia–Hubble excess variance assigned to Gaia | 70% |
| Fitted broad outlier fraction | 0.41% |

![Global likelihood versus black-hole fraction and tested cluster masses in the joint confidence family](mass_family.png)

The left axis is linear up to a loss of 5 and logarithmic above it. Fractions above 1% were evaluated only in the reference population. Each point on the right is a complete cluster model tested on stars held out from the comparison-model fit.

## How different are the models the data allow?

A different test checks each complete model on 6,216 reserved stars. A comparison model uses the other 6,215 stars. For the reserved motions we calculate

$$
T=\ell_{\rm comparison}-\ell_{\rm candidate},\qquad
p=\frac{1+\#\{T_{\rm simulated}\ge T_{\rm observed}\}}{200}.
$$

The denominator is 199 simulated catalogues plus the observed one. A large positive $T$ counts against the candidate. We retain it if either of two simulated contamination assumptions gives $p>0.05$. Passing means this test could not rule the model out. The range of surviving examples depends on which examples we tried.

The tutor's ellipsoid describes a small neighbourhood around one fit when the log likelihood is approximately quadratic. The tilt of an ellipsoid tells us which parameters can change together. A change of stellar population or cusp law takes us to another set of models, and the physical boundary at zero cuts off part of the black-hole mass axis. We saved local ellipsoids as well as a simulation-tested family of complete cluster models.

At the **best full-distribution fit**, the clearest link is between stellar mass and distance. At a larger distance the same angular motions correspond to higher physical speeds, and the same angular radius corresponds to a larger cluster. Both changes increase the mass needed to hold the cluster together. One model on the local ellipsoid has **155,400 solar masses at 4.49 kpc**, and another has **326,700 at 5.69 kpc**.

All eight tested ellipsoid examples passed the conservative held-out test. The lighter of these two examples passed under only one of the two contamination assumptions. The estimated local correlation between log mass and log distance is **0.98**, and repeating the numerical integration changes each of the ten parameter standard errors by less than 1.4%. These are joint examples conditional on the zero-hole population.

![Projection of the ten-parameter local ellipsoid onto distance and stellar mass, with the best fit and models tested on held-out stars](mass_distance.png)

Among **64 example vectors** from the global projected-moment fits and their local ellipsoid, the conservative 95% test retained **63**. Retained examples range from **151,700 to 316,500 solar masses in stars and remnants**, and from **4.44 to 5.63 kpc** in distance. They also include a zero-mass central object and a model with **3,581 solar masses** in the centre. For the latter model the held-out p-value was 0.005 assuming broad Gaussian contaminants and 0.075 using empirical field-star velocities plus rare PM errors.

Our rule retains a model if either tested observing process can account for the held-out score. The reference candidate with **4,880 solar masses** failed under both assumptions. These are individual parameter vectors. Other population families were computed only up to a 1% black-hole fraction.

We also tested **17 models** whose parameters were fitted using the full velocity distribution. The same held-out test retained **15**, including the best zero-mass model and a model with a **2,287-solar-mass** hole.

It rejected the examples with **3,557** and **4,842 solar masses**. The 3,557 and 3,581 examples have almost identical black-hole masses but different stellar and measurement parameters. One passes and the other fails because the test judges the whole cluster model.

Why can the 2,287-solar-mass model pass despite ranking well below the best fit? The ranking uses the entire shape of the velocity distribution on all 12,431 stars. The confidence test asks whether one independently fitted comparison model predicts velocity spreads sufficiently better on the 6,216 held-out stars to reject the candidate under both contamination assumptions.

That test is conservative. On fresh simulations at the original 64 parameter vectors it kept the true vector in **6,390/6,400** validations with Gaussian contaminants and **6,093/6,400** with the empirical contamination model. The largest retained example therefore gives little guidance on a general upper limit.

## What the telescopes and selection tell us

On **1,453 identical central stars**, using Hubble proper motions gives a peak at zero for assumed Hubble east–north error correlations of −0.3, 0 and +0.3. Substituting Gaia proper motions gives a peak at 0.25% when the extra central variance is fitted.

Both comparisons use the same 20 available line-of-sight velocities, so only the motion measured on the sky changes. Earlier work on these stars found that the large faint–bright velocity gap in the 0.4–0.8 arcmin ring was visible in Gaia and almost vanished in Hubble.

For the forward selection test, the model generates the whole parent cluster and predicts the numbers in each annulus. Hubble reference stars estimate the chance of obtaining a qualifying Gaia measurement. Of **1,619** reference members with such a measurement in the central field, **1,274** reached the final sample. At the same brightness and radius, faster measured motions were less likely to survive.

Including speed improved the log likelihood of previously withheld selection decisions by **14.27** across five folds. We applied this speed dependence after generating noisy measurements. We also tested field-star velocities from two Gaia comparison fields and injected entirely false entries with no underlying star or orbit. The false-entry rates are illustrative.

With that speed-dependent selection, the reference population produced **12 false detections in 200** zero-hole clusters. In a separate paired experiment with a 907-solar-mass hole, adding false entries at a rate of 2% lowered detections from **97/200 to 76/200**. For zero-hole clusters in that paired test the count changed from **8/200 to 10/200**. Poor data can therefore hide a moderate signal as well as produce an apparent one.

The outskirts have an independent observational check. At 16–21 arcmin the bright stars' radial spread on the sky was **2.27 km/s** with the published 90% membership cut and **2.32 km/s** after dropping it and estimating contamination from nearby fields. That small change concerns the bulk of the measured bright population. Rare fast stars without spectroscopy remain difficult to identify.

## Which assumptions matter?

The recovery percentages describe the specified stellar populations and observing process. The central Hubble reference measures losses relative to its own coverage. The velocity fits condition on measured sky positions and brightness group.

Inferring the intrinsic number of faint stars in the centre would also require accounting for stars Hubble missed. The models assume a spherical steady cluster and four representative stellar masses. Rotation, binary orbital motions, a distinct subsystem of heavy stellar black holes, spatially correlated astrometric errors, and a different cusp for each stellar mass could change an inferred central mass. The measured motions give stronger evidence about these fits' ability to detect a black hole than about a universal upper bound on its mass.

<details>
<summary>Source files, checks and further reading</summary>

- [Individual Gaia measurements](../../observed/members.csv)
- [Statistical and numerical methods](METHODS.md)
- [Initial scan](narrow_mass_check.csv)
- [Expanded-scan trials with fitted masses](fixed_sky/recovery_trials.csv.gz)
- [Actual-footprint results](fixed_sky/recovery_summary.csv)
- [Generated-footprint results](generated_sky/recovery_summary.csv)
- [Full likelihood and individual mock checks](central_profiles.csv)
- [Mass-specific confidence cutoffs](fixed_sky/critical_values.csv)
- [Check at 4,096 draws per star](nested/audit.csv)
- [All 56 global fits](joint_cluster_fits.csv)
- [Full velocity-likelihood comparisons](global_df_fits.csv)
- [Higher-resolution comparison and all fitted coordinates](global_df_check.csv)
- [Confidence procedure](METHODS.md#detection-confidence-and-coverage)
- [Local covariance at the full-distribution fit](full_df_covariance.json)
- [Individual model tests](confidence_df_ellipsoid.csv)
- [All example vectors, scores and validation counts](confidence_family.csv)
- [All 17 models and their test results](confidence_df.csv)
- [Matched mass profiles](hubble_mass_profiles.csv)
- [Matched velocity spreads](../RESULTS.md)
- [Hubble motion catalogue](https://archive.stsci.edu/hlsp/hacks)
- [Measured selection](membership_selection.csv)
- [Withheld selection check](membership_validation.json)
- [Population and membership stress tests](selection_stress.csv)
- [Paired catalogue tests](false_source_tests.csv)
- [Outer membership comparison](../RESULTS.md#do-membership-cuts-remove-fast-outer-stars)
- [Equilibrium and velocity-sampler checks](validation.json)
- [Independent likelihood checks](likelihood_validation.json)

</details>
