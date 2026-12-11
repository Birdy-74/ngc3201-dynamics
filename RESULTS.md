# NGC 3201 and the mock experiments

The latest [multimass black-hole comparison](multimass/black_hole/README.md) fits the cluster motion and stellar populations jointly and reports what the actual Gaia footprint can detect. Its [methods and confidence guide](multimass/black_hole/METHODS.md) links each result to its data and calculation.

The [multimass analysis](multimass/RESULTS.md) follows up the bright/faint discrepancy below using a shared gravitational field, Hubble reference stars and independent Gaia comparison fields. The [statistical methods](multimass/README.md#numerical-method-and-confidence-family) give the definitions of the ring score Q and the individual-star likelihood.

## What the real Gaia data show

NGC 3201 has a well-resolved decline in velocity dispersion with projected radius. The sky-radial proper-motion dispersion falls from **5.37 km/s** in the innermost 0.4 arcmin to **2.27 km/s** at 16–21 arcmin. A central point mass improves a simple fit to the main sample. **The improvement disappears when the comparison is restricted to brighter stars.** The same data therefore give a reason to investigate the stellar population and selection before quoting a black-hole mass limit.

![Gaia DR4 dispersions and model fits](observed_results/ngc3201_profiles.png)

The points show intrinsic dispersions estimated in radial bins with measurement errors included. The lines are the best grid models in three separate families. The blue curve uses stars alone. The orange curve adds a central point mass and its stellar cusp. The green curve adds only an extended dark halo. A close visual agreement in one panel can coexist with a poor fit in another.

### Which stars went into the fit?

| Stage | Number |
|---|---:|
| Gaia DR4 sources in the two magnitude-limited sky regions | 23,930 |
| Sources with an unambiguous cross-release match and a published membership probability | 22,300 |
| Likely members exported with probability ≥0.5 and valid proper motions | 14,620 |
| Main analysis with probability ≥0.9 and the astrometric quality cuts | 12,431 |
| Main-sample stars with usable Gaia radial velocities | 494 |
| Main-sample stars within 10 arcsec of the adopted centre | 22 |

Of the 22,300 matched sources with probabilities, 1,153 have different DR3 and DR4 IDs. A join on identical IDs would have missed them. Of the 22 central stars in the main sample, only **two** have usable RVs. Beyond 12 arcmin the download has a brighter limit. The outermost radius is 5.60 adopted projected half-light radii. See [the exact queries and provenance](observed/provenance.json), [the selected-star catalogue](observed/members.csv) and [the surface counts and RV coverage](observed_results/ngc3201_selection.png).

### What changes when we vary the model or sample?

Each entry below is the minimum of the same weighted sum of squared dispersion residuals, Q, within that row and model family. Smaller Q means a closer fit. The stellar mass and anisotropy were refitted for every candidate. Comparing the models **within a row** keeps the observations fixed. The main sample supplies 29 dispersion measurements. The matched-RV subset supplies 27.

| Sample or assumption | Stars only Q | With central BH Q | With extended halo Q |
|---|---:|---:|---:|
| Main sample | 106.0 | 85.6 | 105.8 |
| Tighten only membership to ≥0.99 | 106.0 | 87.7 | 105.0 |
| Keep only G ≤18, same membership threshold | 78.3 | 78.3 | 38.7 |
| Shift assumed centre east by 8 arcsec | 113.5 | 100.0 | 112.8 |
| Allow the stellar scale to vary, same main sample | 97.2 | 82.3 | 63.3 |
| Use the same 494 RV stars for all three components | 39.5 | 39.5 | 27.7 |

* **Central BH.** The main sample's best grid point has q = 0.02 and M★ ≈ 162,300 solar masses, giving M_BH ≈ 3,250 solar masses. Its residuals remain large. Tightening the membership threshold alone has little effect. With G ≤18, zero BH already gives the best result in that family. This is a best-fitting grid point under one set of assumptions, not a detection or upper limit.
* **Extended dark gravity.** At the fixed literature scale the main sample gives almost no improvement over stellar gravity alone (Q changes by 0.2). The bright sample instead favours a halo fraction of 0.30 at 5b. Allowing the main sample's Plummer scale to float also favours 0.30, but at the smallest stellar scale tried (3.10 pc). The halo trades off against how concentrated the assumed stellar mass is. The fraction refers to gravity at a specified radius and that physical radius changes when b changes.
* **One discrepancy you can see directly.** In the 0.4–0.8 arcmin bin the radial PM dispersion is 5.15 km/s from 336 stars. It is 3.78 km/s from the 128 brighter stars in the same bin. For the 19 stars with RVs it is 3.01 km/s, versus 2.38 km/s along the line of sight. These subsets overlap and the small last subset has larger uncertainty. The magnitude dependence makes a single tracer population a poor starting assumption for a firm mass limit. The data here do not isolate a unique cause.

![Matched tracer comparison](observed_results/ngc3201_matched.png)

We tested the brightness effect on **disjoint** samples. In each of 160 simulations per radial bin, bright and faint stars were drawn from one common, stars-only DF at the actual stellar radii and given their individual Gaia proper-motion errors. At 0.4–0.8 arcmin the observed faint-minus-bright difference in radial PM dispersion is **2.25 km/s**. The central 95% of the simulations runs from **−0.73 to +0.74 km/s**. At 0.8–1.5 and 1.5–2.5 arcmin the observed differences are 0.89 and 0.68 km/s, also above their simulated intervals. This checks finite sample sizes, radial sampling and the reported random errors under the fitted stellar model. It does not reproduce velocity-dependent membership cuts, underestimated errors, or dynamical differences between populations. These bins were examined after seeing the profiles, so the simulation counts are descriptive, not a blind discovery significance.

![Observed brightness dependence against single-population mock stars](observed_results/brightness_control.png)

The additional error-floor control, all parameter estimates, and the full score grids are in [observed_results](observed_results/). The quoted errors on each individual dispersion are profile-likelihood intervals under the stated noise model. Q is an exploratory comparison, not a calibrated likelihood ratio for discovering a BH or dark matter. It neglects possible covariance between different binned dispersion estimates.

## What the mock data establish

For the controlled test, every catalogue has 1,200 stars. The stellar mass, distance, light profile and measurement process are known. Anisotropy is allowed to vary in each fit. The numbers below come from the full unbinned projected DF likelihood, including position, PM covariance and any available RV.

| Generated catalogue | Quantity returned by the fit |
|---|---|
| No BH or halo, correct centre, 93 RVs | One-sided 95% BH upper limit **932 solar masses**. In a separate fit the one-sided 95% halo upper limit is **12.55% of the gravity at 5b**. |
| Same stars, assumed centre shifted by 0.06b (7.4 arcsec) | The BH upper limit becomes **767 solar masses**. A displaced centre can change the limit in either direction across data sets. |
| True BH of 2,500 solar masses, 91 RVs | Median 1,742 solar masses. The central 95% range is **690–2,933 solar masses**, containing the input. |
| True dark gravity fraction 35%, 92 RVs | Median 33.6%. The central 95% range is **23.5–42.5%**, containing the input. |
| Fixed stellar potential, varying α only | The null catalogue's central 95% range is **0.30–0.87**, with true α = 0.375. There is appreciable density near the adopted upper prior boundary. |

The finer repeat doubled the integration points per star, changed the randomised quadrature and increased the energy resolution. The no-extra-mass limits changed to **950 solar masses** and **12.70%**. These tests measure numerical sensitivity on the same stars. The injected catalogues test recovery on two particular draws.

See the [mass posterior figure](mock_results/mass_experiments.png), [fixed-density anisotropy figure](mock_results/anisotropy.png), [main numerical results](mock_results/summary.json) and [resolution check](mock_results/convergence.json). In the anisotropy figure increasing radial bias separates the radial and tangential PM dispersions towards the outskirts. The central dispersions have less leverage on anisotropy.

## The most useful next scientific step

Fit bright and faint members as **separate tracer populations in a shared gravitational potential**. Give each population its own measured surface-density profile and account for detection and membership completeness as a function of radius and magnitude. Validate the central counts against independent imaging and check the RVs for binaries, crowding and spatial systematics. Then repeat the centre and stellar-profile tests and use matched synthetic catalogues to check how often the reported bound covers the input mass. That would address the observed discrepancy that most affects the present conclusions.
