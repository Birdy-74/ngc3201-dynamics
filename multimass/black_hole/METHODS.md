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
