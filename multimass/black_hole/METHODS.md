# How the black-hole comparison works

This calculation fits Gaia velocities using four stellar groups and a central point mass. Write $q=M_\bullet/M_\star$, where $M_\star$ includes stellar remnants. For $q=0.005$ and $M_\star=100000\,M_\odot$, the point mass is $500\,M_\odot$. The small central experiment and the full-cluster fit have different free parameters.

## Give the black hole and the stars a consistent gravitational field

Each spherical cluster has four mass groups, represented by 0.35, 0.65, 0.80 and 0.95 solar masses. The second and third groups supply the faint and bright measured stars. The fourth represents remnants in the mass budget. The starting equilibrium has central concentration $W_0=6$, segregation parameter $\delta=0.5$ and the radial anisotropy of the earlier Michie–King fit. Another family uses $W_0=6.5,\ \delta=0.4$.

Nine choices of stellar population, outer shape or inner cusp give 56 equilibria. Across the population variants the remnant share takes values of 8%, 15% and 23%. Four additional combinations vary the low-mass share between 26% and 34% independently of the remnant share. All alternatives are available at each of the six fractions from zero to 1%. The reference family also reaches 1.5% and 2%. Trial normalization solves at 2% did not converge across all remnant mixtures, so comparisons across every population use the common 0–1% range.

Write the positive binding energy as $E=\Psi(r)-v^2/2$, and $L$ for angular momentum per unit mass. In each population the stellar distribution is zero when $E\le0$. For bound stars we use

$$
 f_j(E,L)=A_j
 \left[\exp\!\left(\frac{\min(E,E_t)}{s_j^2}\right)-1\right]
 \max(1,E/E_t)^p\exp\!\left[-\frac{L^2}{2r_{a,j}^2s_j^2}\right].
$$

The index $j$ runs over mass groups. $A_j$ fixes the group's total mass, $s_j$ is its characteristic speed and $r_{a,j}$ controls the preference for radial orbits. $E_t$ is the energy at which the prescription changes. Below it, the energy factor is $e^{E/s_j^2}-1$. Above it the energy factor becomes $(e^{E_t/s_j^2}-1)(E/E_t)^p$. Both expressions agree at the join.

The low-binding part reproduces the earlier lowered-isothermal distribution. Simply extending its exponential arbitrarily close to a point mass would give an unphysical central stellar density. Following the high-binding construction in Miocchi, we join it to a power law.

We choose the joining energy from the reference stellar potential at the radius enclosing a stellar mass equal to the trial black hole. That matching rule and the common exponent for the four populations are assumptions of this implementation. We try $p=1/4$ and a shallower $p=0$. Miocchi's published model uses its own matching conditions and treatment of different masses.

Integrating $f_j$ over velocity gives each stellar density $\rho_j$. We solve $dM_j/dr=4\pi r^2\rho_j$ and $d\Psi_\star/dr=-G\sum_jM_j(<r)/r^2$, adding the exact $GM_\bullet/r$ term to the relative potential. The four distribution normalizations and the finite central stellar potential are adjusted to match the chosen component masses and reference tidal boundary in the input units. Every saved model is then expressed in units $G=M_\star=r_{\rm half}=1$.

The archive contains the enclosed masses, the potential, surface densities and the projected velocity variances. In a Kepler field a velocity integral of $f\propto E^p$ scales as $\Psi^{3/2+p}$. The resulting density thus approaches $r^{-(3/2+p)}$. The tests check that slope, the associated central velocity variance, all component masses and the original equilibrium at zero black-hole mass.

## What one measured star contributes

For a star of group $j$ at projected radius $R$, the model assigns its measured motion $y$ the density

$$
 p_j(y\mid R)=\frac{1}{\Sigma_j(R)}
 \int dz\,d^3v\, f_j(E,L)\,p(y\mid \mathbf v,z).
$$

The numerator counts the possible depths and velocities capable of producing that measurement. Dividing by the surface density $\Sigma_j$ conditions on finding that particular star at $R$. Both proper-motion errors and their measured correlation enter the two-dimensional measurement density.

A star with a measured line-of-sight velocity has a third error term. For every other star we integrate over the entire unobserved velocity component. We add log densities across the stars. Star counts have no term in this velocity statistic.

The earlier ring statistic was $Q=\sum_b[(\hat\sigma_b-\sigma_{b,\mathrm{model}})/s_b]^2$. Here $\hat\sigma_b$ is the measured velocity spread in a ring and motion component, and $s_b$ is half the width of its reported 68% interval. Smaller $Q$ means a closer match to those ring measurements. Lowercase $q$ throughout this report denotes a physical mass fraction.

For repeated fits we approximate the member's velocity distribution by a Gaussian with the equilibrium's projected variances. These variances already include integration over depth. For the full distribution-function (DF) calculation we instead integrate the formula above. We use $z=R\sinh u$, propose true velocities conditional on the measured ones, and divide out the proposal density.

Independently scrambled Sobol sequences check the integration. The global search first optimises the projected-moment likelihood for all 56 equilibria. It then screens all 56 using the full DF, refines the best candidate at each black-hole fraction and each family's best candidate, and repeats those comparisons at 1,024 and 2,048 draws per star. These are numerical optima on a finite grid.

The full-catalogue fit adjusts ten continuous quantities for every equilibrium. They comprise stellar velocity scale, angular half-mass radius, distance, two components of bulk proper motion, bulk line-of-sight velocity, two coordinates of the centre, the share of excess central variance assigned to Gaia, and the fraction in a broad outlier distribution. These parameters jointly determine stellar mass and black-hole mass.

Each bright or faint star gets its group's own velocity distribution. The empirical east and north excess variances depend on brightness and radius inside 1.5 arcmin. The outlier component has a one-dimensional width of 80 km/s. The distance calculation includes the conversion between physical velocities and the common observed angular units.

For the small differences near zero mass we refit the leading zero and positive candidates again, challenge them with the two leading populations at both zero and 0.1%, and evaluate those solutions at 2,048 and 4,096 integration draws. In the central full-DF check we use a mixture of narrow and broad velocity proposals so that a star with an unmeasured line-of-sight motion can probe the fast tail of a black-hole model. Independent repeats reach 4,096 draws there as well.

## Three views of the observing process

1. **New sky positions.** Draw three-dimensional positions and true velocities from the chosen equilibrium. For the main calibration match the expected numbers in the twelve observed brightness–radius cells. In each cell generate a fluctuating parent population and thin it by the observed fraction of Hubble reference stars reaching the final Gaia sample. Resample the actual Gaia error ellipses and spectroscopic availability for stars of similar brightness and radius. The luminosity normalizations describe the observing design.
2. **The exact Gaia footprint.** Keep each observed star's position, brightness class, error ellipse and spectroscopic availability. Draw a fresh depth and a fresh physical velocity from the model at that position. This checks sensitivity to the small number of actual measurements closest to the centre. On simulated field replacements we retain only the control-field PMs in these central experiments.
3. **A whole parent cluster and a motion-dependent membership cut.** Set one intrinsic normalization per brightness bin using the zero-hole cluster, then hold it fixed. The model predicts how many stars project into each annulus at every injected mass. Independent Poisson parent counts per annulus are mathematically equivalent to projecting a single Poisson cluster and discarding stars outside the footprint. Apply the empirically measured Gaia-quality fraction first. After generating noisy motions, apply the measured probability of passing the remaining cuts. Among Hubble reference members with qualifying Gaia motions we fit a common speed dependence and a separate intercept by brightness and radius. In each cell the mean fitted probability reproduces its observed pass fraction. This checks what happens when a fast member is less likely to survive.

In the central experiments we test quoted random errors, the full additional Gaia–Hubble variance, and that additional variance with 2% field-star leakage plus 0.5% large motion errors. Those field PMs come from two actual Gaia comparison fields. The additional motion errors have Student-$t$ tails with three degrees of freedom and a 0.5 mas/yr scale.

A separate experiment adds wholly false catalogue entries with fresh positions, plausible formal errors, no spectroscopy and no underlying stellar orbit. We vary their post-selection rate from zero to 2% and use a 0.35 mas/yr heavy-tailed motion distribution around the cluster. These assumed rates test vulnerability to catalogue failures. Identifying the fraction caused by detector cosmic rays would require exposure-level information.

## How Hubble stars enter the Gaia sample

Starting with 3,070 likely Hubble members, 2,888 have a DR4 match, 2,860 satisfy the observed magnitude limit, 1,619 pass motion quality, 1,383 have a membership link and 1,274 pass its 90% threshold. [Counts by radius, brightness and neighbour](selection/stages.csv) and [matching checks](selection/matching.csv) record the denominators. This experiment uses the 90″ central region. It complements the earlier whole-cluster simulations.

### Measure the five steps

1. **Find the reference.** Use the HUGS method-1 optical cuts and the colour regression in [hst_recovery.py](../hst_recovery.py). Estimate $G$ for matched and unmatched stars from F606W and F814W. Use $13\le G<19.5$, colour between 0.25 and 1.8, and Hubble membership at least 90% for the dynamical experiment. Drop the membership requirement for the survey benchmarks, leaving 3,223 stars.
2. **Match each telescope's positions.** The [ESA query](selection/central_dr4.adql) covers 108″ without a magnitude cut. Propagate DR4 positions back to 2015.0, using zero displacement if the corresponding motion is missing. Align with bright stars. Require each star to be the other's nearest match within 0.12″. Changing this to 0.08″ or 0.18″ gives 2,865 or 2,900 matches and the same 1,274 final members. Shifting the reference by 2″ in four directions gives an average 1.13% match rate at 0.12″. This diagnoses coincidences without assigning a false-match probability to each star.
3. **Apply brightness and motion requirements.** Require the same Gaia counterpart in the restricted field with $G\le19.5$. Require both motions, a valid covariance, $0<e_\alpha,e_\delta<0.20$ mas/yr and RUWE below 1.4.
4. **Separate a missing probability from a low one.** Use a unique probable DR4 to DR3 link and a finite [Vasiliev & Baumgardt membership estimate](https://zenodo.org/records/4891252), then require $P\ge0.90$. An absent link can reflect an earlier catalogue omission, ambiguity or absent published membership.

### Three external checks

**Pairs.** Measure separation $\rho$ in arcseconds to the nearest brighter eligible optical neighbour within 2″. Include possible nonmembers. Let $\Delta G$ be the target magnitude minus the neighbour magnitude. [Ziegler et al., equations 1 and 2](https://arxiv.org/pdf/2612.17811#page=3) give

$$
a=0.184+(\Delta m/6.35)^{3.27},\qquad
P_{\rm pair}=\frac{0.96}{1+(a/\rho)^{8.7}}.
$$

At $\rho=a$ the probability is **0.48**, half the maximum. We approximate red-filter contrast with $\Delta G$ and restrict the comparison to contrasts up to five magnitudes and a matched brighter neighbour. A projected neighbour need not be physically bound. At 0.2–0.3″ we find 17/31 (55%, approximate 95% Wilson interval 38–71%) against 86% predicted. At 1–2″ we find 942/986 (96%) against 96%. Only 22 of the 1,538 pairs have a brighter star at $6\le G\le16$. The calibration sample, filters and local crowding differ. [Pair measurements](selection/pairs.csv) include that small subset.

**DR3.** We computed $M_{10}$ as the median $G$ of DR3 sources with at most ten matched astrometric transits in each ring. At 0–24″, 24–48″ and 48–90″ we obtained 19.25, 19.40 and 19.86. The [Cantat-Gaudin et al. model, §3.2](https://arxiv.org/pdf/2208.09335) predicts

$$
C_3(G)=1-\left[1+\exp\left(-2(G-G_0)/w\right)\right]^{-s}.
$$

The midpoint parameter $G_0$, width $w$ and shape $s$ follow the [GaiaUnlimited coefficients](https://github.com/gaia-unlimited/gaiaunlimited/blob/main/src/gaiaunlimited/selectionfunctions/surveyTCG.py). Our annuli replace the usual sky pixels. The [DR3 and DR4 comparison](selection/releases.csv) gives 2,871 expected DR3 entries, 2,752 DR3 matches and 2,995 DR4 matches among 3,223 optical stars. For $19\le G<19.5$ inside 24″ the corresponding numbers are 60, 58 and 97 out of 118. These are catalogue matches before assessing motion quality.

**DR4.** We repeated the Gaia team's [§3.5, Figure 6](https://arxiv.org/pdf/2612.02792#page=6) source cuts, requiring more than one G-band observation and excluding entries from the dedicated crowded-field processing. Our ring densities of 2.6–3.6 million entries per square degree lie in the paper's high-density range. The published curve pools multiple fields. We get 97/118 from HUGS and 84/103 from our separate quality-screened HACKS list for $19\le G<19.5$ inside 24″, both about 82%. HACKS uses its own colour calibration and positions at 2010.1. For that match we use the median Gaia motion for missing components. These [local recovery rates](selection/validation.csv) depend on Hubble quality screens, magnitude estimates and footprint. A single pooled completeness curve cannot be applied to our final motion sample.

### Fit probabilities and test them on withheld sky sectors

Let $x$ denote the measured scene. For each stage $k$ we fit only stars that passed the preceding stages. With $p_k$ the conditional probability and $y_k$ the observed pass indicator, use

$$
p_k=\frac{1}{1+\exp[-(b_k+x^T a_k+c_k u)]},\qquad
P_{\rm final}=\prod_{k=1}^5 p_k.
$$

The [design](selection/calibrate.py) includes twelve radius–brightness cells with boundaries 0, 24, 48, 90″ and magnitudes 13, 17, 18, 19, 19.5. We add continuous brightness and radius, a slope change at 19, neighbour count, separation bands, smooth distance and contrast terms and the deficit $1-P_{\rm pair}/0.96$. Contrast is capped at five. With no brighter neighbour within 2″, the deficit and distance-decaying terms vanish. Applying the pair formula again as a random cut would double-count crowding.

We maximise $\sum_i[y_i\ln p_i+(1-y_i)\ln(1-p_i)]-(\lVert a_k\rVert^2+c_k^2)/2$. The penalty limits extreme coefficients in small groups. The intercept is unpenalised. Only the last two steps use the speed variable

$$
u=\ln[1+\mathbf v^T(25I+C)^{-1}\mathbf v].
$$

Here $\mathbf v$ is the measured two-component sky velocity relative to the cluster, in km/s. $C$ is its quoted error covariance in squared km/s. The 25 is a reference variance of $(5\,\mathrm{km/s})^2$. The [fitted slopes](selection/coefficients.csv) are −0.255 for a link and −0.336 for passing membership given a link. At fixed scene, increasing $u$ by one multiplies the corresponding odds by 0.775 and 0.715.

In [five withheld sectors](selection/held_out.csv), smaller mean negative log probability of the observed outcome is better. Each stage is evaluated among the actual survivors of the preceding steps. The optical calibration and field alignment are shared across sectors.

| Step | Brightness and radius | Add neighbours | Add measured speed |
|---|---:|---:|---:|
| Gaia match | 0.214 | 0.190 | 0.190 |
| Brightness limit | 0.040 | 0.039 | 0.039 |
| Motion quality | 0.638 | 0.610 | 0.610 |
| Membership available | 0.386 | 0.286 | 0.285 |
| Membership passes | 0.275 | 0.266 | 0.265 |

We added the separation bands after inspecting errors in the smooth fit. At 1–2″ the predicted number with good motions improved from 477 to 524, with 524 observed. The [sector checks by separation](selection/held_out_separation.csv) helped develop the model, so the measured improvements may be optimistic.

**Does fast mean physically fast?** On the same 1,509 stars with HACKS measurements we refit a single probability for surviving both membership steps. The speed coefficient is −0.285 with Gaia and −0.069 with Hubble. The middle 95% of 400 star resamples spans −0.476 to −0.092 and −0.349 to +0.218 respectively. The Hubble comparison uses its quoted errors with zero assumed cross-correlation. This [comparison](selection/independent_speed.csv) allows a selection effect tied to the Gaia measurement itself. The resampling omits spatially shared errors.

### Simulate and refit

We condition on the positions, brightness groups and neighbours of the 3,070 Hubble candidates. Each simulated star draws a depth and velocity from the multimass equilibrium. It draws an error ellipse and spectroscopic availability from the 1,619 stars passing motion quality within the same radius–brightness cell. We add the full earlier excess variance, averaging its two calibration folds. The mock treats all reference stars as members and samples individual outcomes independently given their scene. It cannot reproduce every correlation from a shared blend, a Hubble omission or a falsely linked source.

The [paired simulations](selection/simulate.py) use identical random draws in each pair. We refit the last two probabilities with speed omitted for the comparison. The main test fits projected Gaussian variances at eight central mass fractions, optimising stellar mass and the share of additional noise. For each selection rule, 1,000 zero-mass mocks set the 95th percentile of $T=2[\ell_{\rm best}-\ell(0)]$. We take the higher neighbouring order statistic. Another 500 trials at each of three masses test recovery. These [thresholds](selection/detection.csv) are 2.333 without speed and 1.899 with speed. At the latter common cutoff 41 of 500 detections at 907 solar masses were lost and nine gained. The [paired difference](selection/paired.csv) is −6.4 percentage points, with a 95% resampling range of −9.2 to −3.8 holding the cutoff fixed. This excludes uncertainty in the fitted selection probabilities.

The mock counts average 1,270 survivors for zero mass, compared with 1,274 real stars. All twelve [cell counts](selection/counts.csv) and four [separation counts](selection/neighbour_counts.csv) fall in their simulated middle 95% ranges. These are consistency checks on the fitted sample. For the real [working statistic](selection/working_test.json), 144 of 1,000 simulations with no black hole were at least as extreme.

In a separate [velocity refit](selection/real_profile.csv) we allow explicitly for the preference against large measured speeds. Write $f(v\mid x)$ for the predicted velocity density after adding measurement noise. At fixed scene and error ellipse let $S(v)=p_4(v)p_5(v)$. Bayes' rule gives the selected member density

$$
f(v\mid x,\mathrm{selected})=
\frac{S(v) f(v\mid x)}{\int S(w) f(w\mid x)\,d^2 w}.
$$

The first three probabilities cancel under our assumption that they are speed-independent at fixed scene. The remaining two act on noisy motions. We keep the broad outlier fraction at 2% **among selected stars**. The [numerical check](selection/numerics.json) doubles the integration order and compares with 50,000 random draws for each of 40 error ellipses. The maximum change in profile loss is below $10^{-8}$. The best central fraction remains 0.5% when both speed coefficients are scaled by 0, 0.5, 1 or 1.5. This corrected likelihood has its own score, so we do not apply the original simulation threshold to it.

### Repeat the calculation

From the repository root, supply the HUGS file location. The three comparison fields, queries and checksums are included. To refresh them from ESA, run [central_fields.py](selection/central_fields.py) separately. The full trial table is [trials.csv](selection/trials.csv). Rows with zero injected mass and repetition numbers 500–1499 calibrate the test.

```powershell
$hugs = "$env:TEMP/ngc3201-hugs1.txt"
$sel = "multimass/black_hole/selection"
$env:OPENBLAS_NUM_THREADS = "1"
python multimass/get_hugs.py $hugs
python "$sel/measure.py" $hugs
python "$sel/calibrate.py" $hugs
python "$sel/benchmark.py" $hugs
python "$sel/simulate.py" $hugs
python "$sel/refit.py" $hugs
python "$sel/checks.py" $hugs
python "$sel/plot.py"
```

## Detection, confidence and coverage

**Central mass recovery.** At each $q$ take the highest working log likelihood over the tested stellar masses and, in the noise-aware analysis, over 0%, 50% or 100% of the measured excess variance. The narrow central experiment fixes distance at 4.74 kpc, angular half-mass radius at 5.97 arcmin, the published centre and the reference bulk motion. Its true injected stellar mass is 181,472 solar masses.

The test statistic for any proposed fraction is $T(q)=2[\max_{q'}\ell(q')-\ell(q)]$. Calling a detection means that zero lies outside the simulated confidence set. A positive best fit alone is much easier to obtain.

For each observing design, mass and error scenario, 200 independent simulated clusters set the cutoff and another 300 test it. We use the 191st ordered calibration loss for 95% coverage. For the noise-aware fit we take the largest cutoff among the three scenarios separately at each mass.

For the quoted-error fit we calibrate solely on quoted-error simulations, then test its behaviour when that assumption fails. The tables give the number of detections, the number of intervals containing the input fraction, and Wilson intervals for detection frequencies. These are frequentist recovery rates under the stated model.

An initial central scan restricted stellar mass to 70–130% of the reference mass. Some real-data fits landed on its lower edge.

The reported experiments search 30–300%, interpolate the local peak in log stellar mass and evaluate the likelihood at the suggested mass. Comparing the real-data profile against a grid spaced by 2.5% of the reference mass changes twice the log-likelihood loss by less than 0.001. We also checked the observer-frame normalization against the earlier independent integrator on 320 stars at two distances.

**Joint confidence family.** A fully specified candidate includes the mass fractions, cusp law, black-hole fraction and all ten continuous parameters. Use 6,215 training stars to fit a comparison model. Use the other 6,216 stars to evaluate $T=\ell_{\rm comparison}-\ell_{\rm candidate}$, in the same observed velocity units for both.

A large positive value counts against the candidate. The comparison model and its central error calibration use only training-star velocities. The split uses a fixed permutation of source IDs.

Simulate the candidate's full DF at the held-out stars' exact positions, errors and spectroscopy pattern. Because the statistic is calibrated by simulation, its Gaussian moment approximation need not give the exact stellar velocity density. For each candidate we use 199 calibration catalogues under each of two contaminant assumptions, followed by 100 independent validation catalogues under each. One assumption uses the fitted broad contaminant law. The other uses actual control-field PMs and, where spectroscopy exists, actual PM–RV pairs, plus rare large PM errors.

For each assumption compute $p=(1+\#\{T_{\rm sim}\ge T_{\rm observed}\})/200$. Retain a candidate if the larger of the two values exceeds 0.05. For any fixed true candidate under either simulated observation law, the rank test retains that candidate at least 95% of the time over repeated observations, up to ties which make it conservative. A retained value of $p$ does not give the probability that a candidate is true. The two simulated laws share member draws within each replicate. Calibration and validation replicates are independent.

The rule defines a joint set and can be evaluated at any supported parameter vector. The tables list evaluated members and exclusions, including actual fits and points along a local likelihood ellipsoid. We also run the same holdout procedure on the parameter vectors preferred by the full velocity distribution. Full-data fits determine which illustrative points to inspect.

Confidence applies to inversion of the fixed-candidate test. Endpoints of the displayed examples are examples of the range spanned by retained vectors. A sharp upper bound after searching a continuous space of all cluster models would require additional assumptions. The central one-parameter thresholds above have their own narrower interpretation.

**The local ellipsoid at the highest full likelihood.** Fix the stellar population and black-hole fraction at their best grid values and let the ten continuous parameters vary. For each star $i$ we estimate the gradient $s_i=\nabla_x\log p_i$ by central differences, reusing the same integration points at both ends of each difference. The inverse of $\sum_i s_i s_i^T$ estimates the local covariance $C$ when the likelihood model is correct. The usual joint 95% ellipsoid contains displacements $h$ satisfying $h^T C^{-1}h\le\chi^2_{10,0.95}$.

This approximation describes the curvature near one fit. We checked it at two independently scrambled integration resolutions. To pick eight examples for the simulation test above, we moved along the directions that maximise or minimise stellar mass, distance, central measurement scatter or the east coordinate of the centre. We shortened a move if it reached a physical or numerical parameter bound. Black-hole mass is on a boundary at this optimum and was tested separately by stepping across the equilibria.

### Counting uncertainty in a simulated detection rate

For $k$ detections out of $n$ runs let $\hat p=k/n$ and $z=1.96$. The lower and upper Wilson endpoints are

$$
\frac{\hat p+z^2/(2n)\ \pm\ z\sqrt{\hat p(1-\hat p)/n+z^2/(4n^2)}}{1+z^2/n}.
$$

For 80 detections in 300 catalogues this gives roughly 22–32%. The interval describes the simulated detection rate for that observing design. It cannot be read as a range of black-hole masses.

## Reproduce the results

From the repository root, use the environment in the [main setup guide](../../README.md). All model grids and result tables are supplied. Only rebuilding the two telescope cross-matches needs the external HUGS and HACKS catalogues, with download links and checksums in the [multimass guide](../README.md).

```powershell
$env:OPENBLAS_NUM_THREADS="1"
python multimass/black_hole/equilibrium.py
python multimass/black_hole/validate.py
python multimass/black_hole/validate_likelihood.py
python multimass/black_hole/membership.py path/to/hugs1.txt
python multimass/black_hole/recovery.py
python multimass/black_hole/recovery.py --fixed-sky
python multimass/black_hole/recovery.py --initial-mass-check
python multimass/black_hole/selection_stress.py
python multimass/black_hole/false_sources.py
python multimass/black_hole/observed_check.py
python multimass/black_hole/hubble_check.py path/to/hacks.tar.gz
python multimass/black_hole/joint_cluster.py
python multimass/black_hole/global_df.py
python multimass/black_hole/confidence_family.py
python multimass/black_hole/confidence_family.py --df-finalists
python multimass/black_hole/confidence_family.py --df-ellipsoid
python multimass/black_hole/figures.py
```

<details>
<summary>Source files, checks and further reading</summary>

- [Model construction and grids](equilibrium.py)
- [Original four-population models](../models.py)
- [Miocchi](https://arxiv.org/abs/astro-ph/0702479)
- [Gieles & Zocchi](https://arxiv.org/abs/1508.02120)
- [Numerical validation](validation.json)
- [Earlier statistic and uncertainty calculation](../README.md#numerical-method-and-confidence-family)
- [Global parameter fit](joint_cluster.py)
- [Full global likelihood](global_df.py)
- [Central full-DF check](observed_check.py)
- [All fitted parameters](joint_cluster_fits.csv)
- [Error calibration](../error_calibration.csv)
- [High-resolution global check](global_df_check.csv)
- [Central fits and validation mocks](central_profiles.csv)
- [Selection measurements](membership_selection.csv)
- [Survey simulator](mock_survey.py)
- [Membership and alternative-population tests](selection_stress.csv)
- [False-entry experiments](false_source_tests.csv)
- [Fixed-footprint results](fixed_sky/recovery_summary.csv)
- [Generated-footprint results](generated_sky/recovery_summary.csv)
- [Calculation](recovery.py)
- [Initial scan for comparison](narrow_mass_check.csv)
- [Numerical comparisons](likelihood_validation.json)
- [Joint confidence calculation](confidence_family.py)
- [Parameter vectors and validation counts](confidence_family.csv)
- [Full-DF candidate tests](confidence_df.csv)
- [Local covariance](local_covariance.json)
- [Covariance and integration check](full_df_covariance.json)
- [Eight models and held-out tests](confidence_df_ellipsoid.csv)

</details>
