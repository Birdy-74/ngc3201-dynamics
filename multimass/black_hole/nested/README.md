# Does NGC 3201 need extra mass at its centre?

**The answer changes when we change how the ordinary stars are distributed.** We found no compelling evidence for a single central black hole. We also found that our earlier Gaia comparison gave too much weight to the outskirts when judging some central masses. A small central object or a concentration of stellar remnants remains possible.

## The most revealing test

Choose two descriptions of the same cluster. Use the motions of 2,860 Hubble stars between 24 and 90 arcseconds from the centre to set the stellar mass scale. Set aside the motions of the **372 stars inside 24 arcseconds**. Now ask which model better predicts those stars, with or without the extra mass. Both sides use the same measurements and the same treatment of measurement errors and possible nonmembers.

![Hubble motions and predictions for a point mass of 1,144 solar masses under two descriptions of the stellar cluster](motion.png)

Read the blue shaded regions first. A proper motion is the change of a star's position on the sky each year. The dots give the spread of these motions in milliarcseconds per year. Inside six arcseconds, the 32 measurements give **0.183** per axis. The left model starts low at **0.166**.

Adding one object of 1,144 solar masses takes it to **0.199**. On the right, the cluster already predicts **0.189**. The same addition takes it to **0.243**, well above the data. The lines connect predictions averaged over each ring. We scored the stars individually.

The left model describes all the stars with one smooth density profile. The right model allows lighter and heavier stars to occupy different orbits and lets the stars redistribute when the gravity changes. The models also differ in orbital directions and central structure. **This comparison cannot identify mass segregation alone as the cause.**

### Why this matters for the paper

[Vitral et al. (2022), Table A2, rows 1–3](https://arxiv.org/pdf/2202.01599#page=22) compared no extra mass, a point mass and a compact assembly of unresolved objects. Their best point and extended masses have very large lower uncertainties. Their information criterion mildly preferred the point model, while their simulations led them towards an extended component. They also found sensitivity to motion quality cuts. [Paper and conclusions](https://arxiv.org/abs/2202.01599)

We took their central masses, projected radii and distance of 4.74 kpc. For each comparison, we kept the stellar half-mass radius the same when we removed the extra mass and recalibrated the ordinary mass on the outer Hubble stars. Our simplified calculation uses their spherical, isotropic Sérsic setup as a control. Their measurements, fitted parameters, priors and likelihood differ from ours. These scores describe our experiment alone.

### Reading the signed score

For a given star, the fast calculation uses the sum of the predicted motion covariance $V_i$ and the measurement covariance $E_i$. Independent sources of scatter add in variance. Let $N_2(y;m,C)$ be the two-dimensional normal density with mean $m$ and covariance $C$. The Hubble-only comparison uses a member component and two broader components for possible poor measurements and unrelated stars,

$$
p_i=(1-a-b)N_2(y_i;m,V_i+E_i)
+a N_2(y_i;0,E_i+0.7^2 I)
+b N_2(y_i;0,E_i+10^2 I).
$$

Here $I$ is the two-dimensional identity, motions are in mas/yr, $m$ is an offset in the Hubble frame, and $a,b$ are fitted fractions. We calibrate the model on the outer stars, then keep its parameters fixed while scoring the inner stars. For the full velocity check we replace the Gaussian member component by the projected distribution function.

$$
\ell=\sum_{i\ \mathrm{inside}\ 24''}\ln p_i,\qquad
D=2(\ell_{\rm without}-\ell_{\rm with}).
$$

The point-mass example with four populations gives $2[-2171.6583-(-2183.4419)]=23.57$. Positive $D$ favours leaving out the extra mass, negative $D$ favours adding it. The ranges in the table come from repeatedly drawing 372 star indices with replacement and scoring both models on the same draw.

| Extra mass tested | One population, Sérsic | Four populations, Binney approach |
|---|---:|---:|
| One object of 1,144 solar masses | −1.56 (−12.66 to +8.38) | +23.57 (+11.09 to +35.89) |
| 1,217 solar masses spread over a Plummer radius of 0.153 pc | −3.59 (−13.24 to +5.39) | +10.78 (+2.65 to +18.33) |

A **positive** score favours leaving out the extra mass. It is twice the difference in log probability density summed over the 372 stars. The ranges cover the middle 95% of 5,000 resamples of those stars, holding each outer fit fixed.

Both Sérsic ranges cross zero. The four-population results keep the same sign when we integrate the entire velocity distribution, giving +26.63 and +12.94. Keeping the paper's ordinary stellar masses fixed also changes the Sérsic scores to +8.47 and +5.81.

We give the four-population construction more weight on physical grounds. Binney's eq. (3.14) implies that an isotropic equilibrium around a point mass needs a central rise in stellar density. Extending the shallow Sérsic profile in this example all the way to the point mass would violate that condition. Finite-radius data still admit different inner profiles. The adopted four-population model is one possibility.

## Which stars did Gaia miss?

The [previous matched check](../README.md#what-the-telescopes-and-selection-tell-us) compared the same stars through two telescopes. It could only see stars already selected by Gaia. This time we selected candidates from [Libralato et al.'s Hubble catalogue](https://archive.stsci.edu/hlsp/hacks) using optical photometry and measurement quality, with no cut on the measured speed or Gaia membership.

| Distance from centre | Hubble candidates | Previous central Gaia sample | In both apertures |
|---|---:|---:|---:|
| Under 3 arcsec | 10 | 1 | 0 |
| Under 6 arcsec | 32 | 5 | 2 |
| Under 24 arcsec | 372 | 124 | 106 |
| Under 90 arcsec | 3,232 | 1,533 | 1,389 |

Thirty of the innermost 32 have no match anywhere in the final Gaia sample. The 32 include a very fast probable nonmember. We keep it and let the fit account for such observations. The different brightness bands and quality cuts prevent us from reading completeness directly from these ratios.

One catalogue caveat matters. Every selected Hubble correction flag is zero, yet the nominally corrected and raw motion columns differ for every selected star. We tested both. The preference against large point masses in this family persists.

## A discrepancy beyond the crowded core

For the combined fit we use Hubble inside 90 arcseconds and Gaia outside, counting each star once. There are 14,112 motions, including 427 stars with a measured velocity along the line of sight. In the first Gaia ring the motion spread of the 2,242 faint stars is **14.7% higher** than predicted.

Bright stars there agree to about 1%. The earlier [same-star comparison](../../hubble_pm_spreads.csv) gives 5.29 km/s from Gaia and 4.40 km/s from Hubble for 470 faint stars in the overlapping 90–150 arcsecond region. Those numbers describe the radial component on the sky.

![The fitted spread of motions for bright and faint stars before and after allowing extra scatter in the first Gaia ring](mismatch.png)

We fitted an extra scatter of 0.112 mas/yr per axis for that faint group in the zero-mass model. This reduced its discrepancy to 0.4%. We chose the ring after inspecting the data. The improvement there is expected by construction. **Removing the group entirely gives a useful cross-check.** The remaining residuals, particularly among faint Hubble stars, show that the model still has limitations.

| Extra mass equal to 0.5% of ordinary stellar mass | Point mass | Extended mass |
|---|---:|---:|
| Gaia alone | +9.49 | +7.88 |
| Hubble core and Gaia outside, quoted errors | +54.87 | +38.78 |
| Same, with extra scatter in the faint Gaia ring | +32.96 | +21.63 |
| Omit that faint Gaia group | +31.99 | +20.79 |

These are full velocity scores at the fitted velocity-spread parameters. Each row compares against its own zero-mass case. A larger score across rows can partly reflect different stars, sizes or centre assumptions. The central masses in the extra-scatter row are 1,256 and 1,245 solar masses, and its extended scale is 0.296 pc. **This is a separate experiment from the fixed physical masses and radii above.**

Just **3.32 of the 32.96** in the point-mass comparison comes from the innermost six arcseconds. Another 5.66 comes from 6–24 arcseconds, 9.81 from 24–90 and 14.17 from Gaia outside. The outer stars constrain the size, mass and response of the whole cluster. They cannot directly resolve a small central object.

## What holds up from the previous analysis?

- **The Gaia result remains inconclusive.** Correcting the earlier central fit for the lower chance of keeping fast stars raises its preferred stellar mass by 7.8%. The preferred central fraction stays at 0.25%, and zero is only 0.21 behind.
- **The construction of the cluster matters.** With Gaia alone, changing how a point mass is embedded lowers the 0.5% penalty from 24.87 to 9.49 at matched integration settings. Even the faster comparison of velocity spreads gives a different answer from using the whole distribution.
- **The earlier ordering survives a numerical correction.** At the original fitted parameters, the 0.1% point-mass penalty in the leading family changes from 3.81 to 4.00.
- **A few fast stars cannot settle the question.** Of the inner 372, 44 move faster than 0.4 mas/yr. That count lies inside the simulated ranges for zero, a point mass and an extended mass at 0.5%. Their full patterns of motion provide more information.

We would report **no secure detection and no general upper bound**. The follow-up [radial counts by stellar mass](../../photometry/README.md) correct for stars missed by Hubble.

They provide an additional test of the assumed distribution of ordinary stars. We have kept the motion fits above unchanged. [Dickson et al., §5.3.4](https://arxiv.org/pdf/2308.13037#page=14) also discuss the sensitivity of NGC 3201's inferred remnant content to how strongly stars of different masses segregate. A population of stellar black holes and a single central black hole are different hypotheses.

[Methods, Binney references and reproduction commands](METHODS.md) · [Earlier Gaia fits and calibrated confidence families](../README.md)

<details>
<summary>Source files, checks and further reading</summary>

- [Values behind the plot](published_profile.csv)
- [Every comparison](published.csv)
- [Calculation](published.py)
- [Fit details](METHODS.md)
- [Individual Hubble measurements](hubble_core.csv)
- [Overlap audit](apertures.csv)
- [Earlier completeness experiment](../../RESULTS.md)
- [Catalogue checks](catalogue_check.json)
- [Alternative cuts and error assumptions](sensitivity.csv)
- [Ring estimates](residuals.csv)
- [Refitted parameters](bridge.csv)
- [Initial comparisons](full_checks.csv)
- [Extra scatter and omission tests](bridge_full.csv)
- [Selection tests](gaia_selection.csv)
- [Audit](audit.csv)
- [Simulated catalogues](core_predictions.csv)

</details>
