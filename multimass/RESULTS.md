# Gaia and Hubble · Do the same stars tell the same story?

**The largest central bright–faint velocity difference depends on which telescope measures the same stars.** Between 0.4 and 0.8 arcmin, Gaia gives a radial velocity spread on the sky of 3.98 km/s for 101 bright stars and 6.00 km/s for 205 faint stars. Hubble measures 3.96 and 4.00 km/s for those same two groups. Both instruments agree closely on the bright stars.

The faint stars account for most of the disagreement. Here “radial” means towards or away from the centre **on the sky**. All observational dispersions on this page use 4.74 kpc to convert angular motions to km/s.

![Matched Gaia and Hubble dispersions and their paired differences](same_star_motions.png)

Subtracting the bright dispersion from the faint one gives 2.02 km/s in Gaia and 0.04 km/s in Hubble. The *difference between those gaps* is 1.98 km/s, with a 95% paired bootstrap interval of 1.18–2.90 km/s. The Hubble gap alone has an interval of −0.55 to +0.76 km/s.

A small physical dependence on stellar mass remains compatible with the Hubble measurements. Missing faint stars can distort the radial counts, but the stars in this particular comparison are identical. Their actual locations and masses are the same whichever telescope measured them.

We matched 2,083 selected Gaia stars to the HACKS PM catalogue before applying Hubble error and exposure cuts. The median match separation is 0.0013 arcsec. Hubble measures motions relative to the cluster using a different time baseline and local reference stars. Using the published uncorrected Hubble motions changes its 0.04 km/s gap to 0.07 km/s.

Imposing a tighter Hubble uncertainty cut gives 0.04 km/s. Changing the assumed Hubble east–north error correlation from −0.3 to +0.3 gives 0.05–0.04 km/s. The differences can include systematics in either catalogue and, for binaries, orbital motion over the differing time baselines. The evidence gives particular reason to revisit faint central Gaia velocity errors before using them to infer a black hole.

## How many Hubble stars reach the final Gaia sample?

For a ring and brightness range, define the survival fraction as

$$
c=\frac{N(\text{Hubble reference stars also in the final Gaia sample})}
{N(\text{Hubble reference stars})}.
$$

For example $81/313=25.9\%$. The other 232 faint reference stars failed at some stage of detection, matching or selection.

The denominator below comprises optically well-measured HUGS stars with HST membership probability of at least 90%, in the sky area both surveys cover. Brightness is estimated in the Gaia G band from Hubble colours, including for stars Gaia missed. The numerator counts stars that survive **all** our Gaia proper-motion and membership cuts.

| Distance from centre | Bright, G 13–18 | Faint, G 18–19.5 |
|---|---:|---:|
| 0–0.4 arcmin | 29 / 61 (48%) | 81 / 313 (26%) |
| 0.4–0.8 arcmin | 64 / 150 (43%) | 203 / 694 (29%) |
| 0.8–1.5 arcmin | 147 / 276 (53%) | 750 / 1,576 (48%) |

Within 0.4 arcmin, **269 of 313** faint Hubble reference stars appear in the original Gaia field. Only 114 pass the Gaia astrometric quality cuts, 138 have a matched published membership probability, and 81 pass the final selection. Those two intermediate subsets overlap. Recovery falls to **12 of 109** in the faintest half-magnitude alone.

The 95% counting interval for 81/313 is 21–31%. All three match tolerances give 81. Using every qualifying Hubble star regardless of its membership flag gives 82/326. On 818 held-out matched stars the 68th percentile of the absolute error in the estimated Gaia G magnitude was 0.015 mag and the 95th percentile was 0.14 mag. The central bright reference has only four stars at G < 17, so its quoted fraction mainly describes G 17–18.

This measures survival *relative to the selected Hubble catalogue*. Both Hubble filters, exposure cuts and HST membership introduce selection of their own. The Hubble footprint also covers only parts of the larger annuli.

We use these fractions to diagnose the sample and keep spatial counts out of the velocity likelihood. The [image experiment](photometry/METHODS.md) measures detection for a separate photometric census. Cantat-Gaudin et al. tested the completeness of the overall Gaia DR3 source catalogue. Our combination of DR4 sources, quality cuts and cross-release membership has its own, substantially lower central recovery.

## Do membership cuts remove fast outer stars?

| Ring (arcmin) | Stars passing the published PM membership cut | Radial spread at the 90% cut (km/s) | Radial spread with no published membership cut (km/s) | Candidates selected by spectroscopy |
|---|---:|---:|---:|---:|
| 8.5–12 | 360 | 2.87 | 2.88 | 37 |
| 12–16 | 268 | 2.57 | 2.58 | 30 |
| 16–21 | 209 | 2.27 | 2.32 | 29 |

All four thresholds from 10% to 99% select exactly the same bright stars in these rings. That check on its own has little power to find members rejected at every threshold. For the no-cut fit, we used all **2,153** eligible stars in the outermost ring and estimated the unrelated population from two nearby Gaia comparison fields.

Its tangential spread changes from 2.11 to 2.14 km/s. Using the comparison fields separately or changing the smoothing gives radial values of 2.31–2.33 km/s. The ordinary 68% sampling interval for the original radial estimate is 2.16–2.40 km/s.

The spectroscopic selection uses speed along the line of sight, independently of the two PM measurements. All 29 outermost candidates pass even the 99% PM membership cut. Their radial PM dispersion is 2.68 km/s (68% interval 2.36–3.07). They are a small, bright subset. The present data show little change in the bulk outer spread under the tested cuts and leave room for rare fast members. This check reaches G = 18 at 21 arcmin.

![Hubble recovery, outer membership controls and mock central gaps](selection_and_motion.png)

## What does the multimass model fit?

All groups share the inward acceleration $G M(<r)/r^2$, with $M(<r)$ the total mass inside true radius $r$. Their model speed scales satisfy $s_j/s_k=(m_j/m_k)^{-\delta}$. Increasing $\delta$ lowers the scale of the heavier stars relative to the lighter ones. Their observed spread also depends on the orbits that project into each ring.

Here $W_0$ is the central depth of the gravitational potential relative to the cluster edge, in units of the squared reference speed. For each shape, $\ell=\sum_i\ln p_i$ adds the log densities of the measured motions at the stars' observed positions, including errors and a broad outlier component. The last column gives $\ell_{\rm best}-\ell_{\rm row}$. A zero marks the best fit in this search.

In this first fit, four mass groups generate one gravitational field. The 3,384 bright and 9,047 faint tracers have representative stellar masses of 0.80 and 0.65 solar masses. All 494 available line-of-sight velocities are in the bright group.

We vary the degree of mass segregation, the concentration and how much the orbits favour radial motion. We also fit eight continuous parameters, including the cluster's velocity, distance and centre. The Gaia-only baseline uses the published per-star random errors and a 2% broad outlier component.

| Segregation parameter δ | Central concentration W₀ | Distance (kpc) | 3D half-mass radius (pc) | Total mass (solar masses) | Log likelihood below best |
|---:|---:|---:|---:|---:|---:|
| 0 | 9.0 | 5.39 | 10.70 | 267,200 | 15.72 |
| 0.2 | 8.5 | 5.45 | 12.15 | 294,200 | 8.84 |
| 0.4 | 6.5 | 5.43 | 9.52 | 273,600 | 0.32 |
| 0.5 | 6.0 | 5.39 | 9.44 | 267,100 | 0 |
| 0.65 | 5.5 | 5.46 | 11.41 | 295,700 | 0.15 |

These are the best refitted candidates at each tested δ, evaluated at 2,048 integration draws per star. The order of the three close alternatives deserves little weight. The leading zero-segregation shape reaches the largest concentration tested, so a wider grid could improve that comparison. At the nominal best shape, refitting at the earlier adopted distance of **4.74 kpc** yields **181,500 solar masses**, versus 267,100 with distance free.

At Dickson et al.'s 4.636 kpc the fit gives **169,800 solar masses**. The respective losses in log likelihood are 6.88 and 9.93 for this shape. Distance alone can therefore explain much of the difference between these mass estimates. The data also favour different radii and concentrations at nearly the same likelihood.

Dickson et al.'s NGC 3201 results give δ ≈ 0.459, distance 4.636 kpc, 3D half-mass radius 9.60 pc and total mass approximately 175,600 solar masses. Their analysis includes mass-function and density information and allows their adopted stellar population and outer truncation to vary.

We fixed the four component masses, their global shares and the truncation law. Agreement on the rough segregation scale under the original Gaia errors gives no independent validation of our centre or mass.

The representative segregated mock at δ = 0.5 predicts a median 0.25 km/s faint-minus-bright gap at 0.4–0.8 arcmin. Its middle 95% runs from −0.46 to +0.94 km/s. The real full Gaia sample gives 2.25 km/s.

Zero of 160 catalogues were this extreme in each of the three scenarios, including the one with 2% empirical field stars and 0.5% large PM errors. The Hubble gap falls comfortably inside the predicted range. These rings were already known to be discrepant, so the simulations assess how well the model and error assumptions reproduce them.

### What changes when we change the motion errors or the stellar mass estimates?

For matched stars at 0.4–0.8 arcmin, subtracting their two measured radial motions leaves extra scatter beyond the quoted errors of **0.069 mas/yr for bright stars and 0.178 mas/yr for faint stars**. We used the other half of the sky catalogue's matched stars in each radius and brightness bin to estimate extra error variance per sky axis.

Each star therefore gets an error estimate independent of its own velocity residual. We refitted the same five equilibrium shapes under three assumptions about how much of the discrepancy comes from Gaia. These comparisons change the central errors inside 1.5 arcmin.

| Share of excess *variance* assigned to Gaia | Best tested δ | Log-likelihood gain over tested δ = 0 | Mass of best model (solar masses) |
|---|---:|---:|---:|
| 0% | 0.5 | 16.0 | 267,100 |
| 50% | 0.4 | 21.0 | 264,000 |
| 100% | 0.4 | 23.9 | 265,500 |

Thus a segregated model still fits the **whole catalogue** better among the five finalists even when we enlarge the central errors. Two independent integration runs select the same shape in each comparison. We also traced the original gain of 16.0 back to individual stars. At the two globally fitted parameter sets, the bright stars contribute **+24.1** log units and the faint stars contribute **−8.0**.

In the 0.4–0.8 arcmin ring alone the contributions are +5.2 and −1.8. The global preference can coexist with a local Gaia velocity excess among faint stars. The earlier 72-shape search selected the five candidates using the original errors. Calibrating a confidence level for segregation would require repeating the wider shape search and population assumptions.

We also used the stars' colours and magnitudes to check the adopted mass groups. On a single-star evolutionary track the median inferred mass is 0.81 solar masses in the bright sample and 0.74 in the faint sample. With an 8% binary prior, the median of each star's estimated **system** mass becomes 0.88 and 0.80 respectively. The photometric model gives usable mass weights for 3,234 of 3,384 bright stars and 8,131 of 9,047 faint stars. Many upper-track bright stars are evolved.

For the 1,066 stars off the adopted track or missing colour, we retain the original brightness assignment. Roughly 10% of the inferred mass probability for each group lies above our heaviest dynamical tracer, 0.95 solar masses. Its velocity distribution is approximated by the top model component. Refitting each of the five shapes with individual mass weights gives δ = 0.5 at the best tested values, with δ = 0.65 only 0.79 log units behind. The δ = 0 model is 21.23 log units behind in this comparison. The photometric uncertainty model and the global mass shares remain assumptions.

## How different can similarly fitting models be?

![Mass and distance covariance and sensitivity of the segregation fits to central errors](model_family.png)

Within the nominal δ = 0.5 equilibrium, the fitted cluster motion is approximately (+8.340, −1.971) mas/yr east and north, and +495.05 km/s along the line of sight. In addition to trying different equilibrium shapes, we constructed the local eight-parameter confidence ellipsoid around this solution.

Its low- and high-mass example models have **193,200** and **365,900** solar masses, at distances **4.87** and **5.97** kpc. Higher distance allows a higher physical speed and mass for much the same sky motion.

### What the confidence ellipsoid represents

Let $u$ collect the eight fitted quantities at a single equilibrium shape and let $\ell_i$ be the log density for one star. The code estimates the information matrix by adding products of the slopes,

$$
g_i=\nabla_u\ell_i(\hat u),\qquad I=\sum_i g_i g_i^T,\qquad
2[\ell(\hat u)-\ell(u)]\simeq(u-\hat u)^TI(u-\hat u).
$$

At an interior maximum the first derivative of the total log likelihood vanishes. A second-order expansion gives the quadratic on the right, with $I$ estimating the negative curvature. Along an eigenvector with positive eigenvalue $\lambda$, moving a distance $t$ costs about $\lambda t^2$.

The nominal 95% boundary is at $t=\sqrt{15.51/\lambda}$, where 15.51 is the 95th percentile of a chi-squared distribution with eight degrees of freedom. A small eigenvalue lets the parameters move far together. This local construction does not include alternate stellar populations or handle a boundary at zero black-hole mass.

The full likelihood gives twice-log-likelihood losses of 8.59 and 11.07 for those two examples, while the ideal ellipsoid predicts 15.51 at its surface. Two sky-centre extremes leave the fitted search bounds.

The nominal ellipsoid assumes the baseline velocity errors and one equilibrium shape with zero central point mass. The follow-up tests specific parameter vectors across stellar populations and black-hole masses against held-out velocities and independently simulated catalogues.

<details>
<summary>Source files, checks and further reading</summary>

- [Matched measurements](hubble_pm_spreads.csv)
- [Hubble motion catalogue, Libralato et al.](https://archive.stsci.edu/hlsp/hacks)
- [Matched gap and sensitivity table](hubble_pm_gaps.csv)
- [Matching and paired resampling](hubble_motion.py)
- [Recovery counts, alternatives and intervals](hubble_recovery.csv)
- [HUGS reference catalogue](https://archive.stsci.edu/prepds/hugs/)
- [Cantat-Gaudin et al.](https://arxiv.org/abs/2208.09335)
- [Control-field fits](outer_field_mixture.csv)
- [Annular fits and intervals](outer_dispersions.csv)
- [Paired threshold comparisons](outer_paired.csv)
- [Membership catalogue](https://doi.org/10.1093/mnras/stab1475)
- [Independent integration repeats](joint_fits.csv)
- [Distance refits](distance_check.csv)
- [Dickson et al.](https://academic.oup.com/mnras/article/529/1/331/7608522)
- [Their published parameter table, NGC3201 row](https://github.com/nmdickson/GCfit-results/blob/master/parameters/summary.txt#L8)
- [Their fitting method](https://gcfit.readthedocs.io/en/latest/fitting.html)
- [Mock draws summarized by ring and scenario](mock_gaps.csv)
- [Calibration by axis and fold](error_calibration.csv)
- [Refitted models](error_sensitivity.csv)
- [Where the baseline preference comes from](preference_by_radius.csv)
- [Photometric masses and sensitivity to binary fraction and distance](photometric_masses.csv)
- [Per-star colour-weighted refits](photometric_refits.csv)
- [Original ellipsoid examples](ellipsoid_examples.csv)
- [Covariance and correlations](ellipsoid.json)
- [Follow-up confidence family](black_hole/confidence_family.csv)

</details>
