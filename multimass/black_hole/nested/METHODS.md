# How the comparisons work

[Read the findings first](README.md). References to James Binney, *Stellar Dynamics for Physicists*, use the printed pages of the second edition. The earlier draft has different page numbers. The code files below contain the actual calculations.

## Refitting simulated Hubble and Gaia catalogues

The [joint experiment](joint_mock/recovery.csv) tests parameter recovery, sensitivity to central gravity and confusion between a point and an extended mass. The Hubble prediction and the earlier central Gaia selection are separate experiments. All three use the updated four-component distribution function. The earlier comparisons further down use their original mass assignments.

### Rebuild the stellar equilibrium

The reference is the existing low26_rem8 family with mass fractions 0.26, 0.36, 0.30 and 0.08 in low-mass stars, faint tracers, bright tracers and remnants. Remove any Gaia counterpart already represented by Hubble. Match the retained stars to the photometry by integer identifier. Of the 10,411 faint and 3,701 bright stars, 9,831 and 3,540 have usable primary masses. The other stars retain their group membership in the velocity fit.

| Masses in solar units | Faint | Bright |
|---|---:|---:|
| Earlier model | 0.650 | 0.800 |
| Median estimated primary | 0.742 | 0.811 |
| Median estimated system including companions | 0.785 | 0.876 |

The [tracer table](joint_mock/tracers.csv) supplies group medians. We use the primary estimates for the simulations. System masses are a sensitivity check on the real data. We retain 0.35 and 0.95 solar masses for the other groups. In the reference host the velocity scale varies as $s_j\propto m_j^{-\delta}$ with $\delta=0.5$. The input to the new solve is therefore

$$
s_{j,\rm new}^2=s_{j,\rm old}^2
\left(\frac{m_{j,\rm old}}{m_{j,\rm new}}\right)^{2\delta}.
$$

This changes the distribution function before we solve for the potential and the four density normalisations. The index $j$ labels the stellar group and $s_j$ sets its velocity scale. The [builder](joint_mock/build.py) then repeats the circular-angular-momentum embedding below for each candidate. There is one shared null and a point and a Plummer model at each of 0.1%, 0.25%, 0.5%, 0.75% and 1% of ordinary stellar mass. The dimensionless input Plummer scale is 0.02 before the equilibrium readjusts. The physical radius varies with the fitted cluster size. The [real fit table](joint_mock/observed.csv) records those scales.

### Generate a measurement at a fixed position

For projected radius $R$, write $r^2=R^2+z^2$, speed $v$, and $\mu=v_r/v$. Here $z$ is depth, $v_r$ the velocity along the radius from the cluster centre and $\phi$ the direction around that radius. At fixed $R$ and mass group $j$ the probability element is proportional to

$$
v^2 f_j(r,v,\mu)\,dz\,dv\,d\mu\,d\phi.
$$

The [sampler](joint_mock/draw.py) integrates the angular part using [the same quadrature as the core prediction](predict_core.py). It draws depth and speed jointly using 96 depth nodes and 52 speed nodes. Both signs of depth are equally likely. It draws the host or cusp according to their contributions at that depth and speed. The nuclear component is isotropic. For the host, retain a uniform draw of $\mu$ between −1 and 1 with probability

$$
\exp\left[-\frac{r^2v^2(1-\mu^2)}{2r_{a,j}^2s_j^2}\right].
$$

Here $r_{a,j}$ sets the scale beyond which radial motions become more likely. Rotate into the measured axes, add the projected cluster motion and draw measurement errors using the Gaia covariance and the quoted Hubble errors. The 427 measured line-of-sight velocities retain their individual errors. All other spectra remain missing. Gaia's broad contaminants and both Hubble nuisance components are drawn from the same mixtures used for fitting. The extra Gaia variance affects faint stars at 90–180″. That ring was chosen after examining the observations. It remains fixed across the mocks.

Each joint simulation uses the fitted zero model's dimensional parameters. With a nonzero injection we change the gravitational model at those same scales. [Injection parameters](joint_mock/injections.json) include the normalisation checks. The 11 hypotheses are refitted on every catalogue. Each fit adjusts the velocity scale, angular size, distance, three systemic motion components, extra Gaia variance, Gaia outlier fraction, two Hubble motion offsets and two Hubble nuisance fractions. This is the fixed-centre joint fit with 12 adjustable quantities.

### Fit and calibrate

[FastFit](joint_mock/fit_joint.py) evaluates derivatives of the existing likelihood. For simulated and observed stars we verify the fitted score against [Combined](compare.py). The [trial table](joint_mock/fits.csv) records all 5,489 fits, including fitted nuisance parameters. The [full distribution check](joint_mock/full.py) uses those moment-fit parameters without a further optimisation. We compute the full likelihood on all 11 real-data models for all three stellar prescriptions. For simulations we preselect indices 0, 5 and 6, corresponding to zero, a point at 0.5% and an extended component at 0.5%. The same indices are used for the three-model comparison on the real data.

For an allowed set of candidates $\mathcal M$, define

$$
T=2\left[\max_{m\in\mathcal M}\ell_m-\ell_0\right],
\qquad p_{\rm sim}=\frac{1+\#\{T_{\rm cal}\geq T\}}{200}.
$$

The calibration set contains the 199 zero-mass replicates numbered 100–298. The 100 test replicates for each truth are numbered 0–99. Flag extra mass for $p_{\rm sim}\leq0.05$. A flag is labelled by whichever alternative scores highest. Each row below uses its own threshold. The same catalogues can be scored in more than one way. The seven rows are dependent.

| Test | False alarms / 100 | Point flagged / 100 | Extended flagged / 100 |
|---|---:|---:|---:|
| Joint, 11 candidates, velocity spreads | 4 | 69 | 53 |
| Joint, 3 candidates, velocity spreads | 4 | 69 | 53 |
| Joint, 3 candidates, full distributions | 5 | 87 | 62 |
| Hubble prediction, velocity spreads | 6 | 45 | 8 |
| Hubble prediction, full distributions | 6 | 50 | 9 |
| Central Gaia, omit speed correction in fit | 9 | 18 | 17 |
| Central Gaia, include speed correction in fit | 9 | 18 | 17 |

The last two columns count any flag given the indicated injection. For the joint full-distribution test, 95% Wilson intervals for these two rates are 79–92% and 52–71%. They describe counting uncertainty at a fixed calibrated cutoff. The realised false-alarm rate can differ from the target of 5%. For the central Gaia corrected test, for example, nine false alarms in 100 trials give a 95% interval of about 5–16%.

The [recovery table](joint_mock/recovery.csv) also gives $D=2(\ell_0-\ell_m)$ for the specific injected shape and fraction on the real stars. At 128 integration draws per star, the joint values are +22.24 and +16.06. None of 100 mocks generated under each respective alternative gives a penalty that large. This challenges those two specific injections within the assumed family. It does not rule out all central masses. The real stars give $T=0$ for the joint fits because the zero model scores highest. The resulting tail probability of one is a consequence of the statistic's lower boundary.

**How close are the two shapes?** For each test catalogue in [the full scores](joint_mock/full_trials.csv), take the 128-draw rows for models 5 and 6. Form $\Delta=2(\ell_5-\ell_6)$, positive when the point mass wins. The median was +0.60 with a point injected and −1.06 with an extended mass injected. The two log likelihoods differed by less than one unit, $|\Delta|<2$, in 63 and 69 of the 100 cases respectively. This is a descriptive comparison across all trials, including cases with no flag. It is independent of the threshold used to flag extra mass.

### Additional experiments and numerical checks

- **Hubble alone.** [Holdout](joint_mock/holdout.py) fixes the angular half-mass radius at 6′. It fits the null velocity scale using the outer annulus to generate new motions. Each mock refits the scale, two offsets and two contamination fractions for each hypothesis on 2,860 outer stars. Only the 372 held-out central motions contribute to the test score. At the illustrative distance 4.74 kpc the injected 0.5% corresponds to about 734 solar masses. These [prediction trials](joint_mock/aperture.csv) use a fixed fraction, distinct from the fixed physical masses in the Vitral comparison.
- **Gaia alone.** [Central selection](joint_mock/central.py) starts with the earlier 3,070 Hubble reference positions and repeats all five survey stages. We generate new velocities from the embedded models, resample error ellipses before membership, and apply speed-dependent cuts to noisy motions. The [paired fits](joint_mock/central.csv) compare omitting and including the selection normalisation on those same survivors. They use the earlier distance and size, with a 907-solar-mass injection. The real corrected score is 0.832, below its 1.464 threshold. The central Gaia cuts do not apply to the independently selected Hubble core.
- **Parameters.** In the [joint grid search](joint_mock/recovered_parameters.csv), median recovered stellar mass and distance across 100 zero-mass tests were 236,026 solar masses and 5.006 kpc. The generating values were 235,236 and 5.022. The middle 68% of recovered central masses at the point injection spans 620–1,865 solar masses. These ranges condition on the simulated host, the retained positions and the nuisance assumptions.
- **Integration.** [Real full scores](joint_mock/full_observed.csv) use 256 and 512 draws per star. We use 128 for the [matched joint calibration](joint_mock/full_trials.csv). The real joint point penalty at 0.5% changes from 22.24 at 128 to 23.31 at 512. Across the real catalogue and 12 replayed joint catalogues the largest absolute change in either signed penalty is 1.26. Hubble uses 512 draws with a 2,048-draw check, giving a maximum change of 0.105 across its checked catalogues. [Resolution checks](joint_mock/resolution.csv) use different integration seeds. The maximum change in $\Delta$ across the 13 checked joint catalogues was 0.60. The preferred shape stayed the same in those checks, although closer rankings can switch. We never transfer a cutoff from one score to another.
- **Independent checks.** [Verification](joint_mock/verify.py) tests the analytic derivatives, compares sampled velocity variances with independent projections at three radii in both tracer groups, and replays 12 trial fits. The [diagnostics](joint_mock/checks.json) include the maximum discrepancy. The original joint fit penalties are recovered with the original masses.

### Reproduce the updated simulations

Run from the research branch root in PowerShell. The generated equilibrium arrays and mock measurements go to a scratch directory. The tables and figures are already included. The HUGS catalogue is required for the central Gaia experiment.

```powershell
$j = "multimass/black_hole/nested/joint_mock"
$cache = Join-Path ([System.IO.Path]::GetTempPath()) "ngc3201-joint"
$hugs = Join-Path $cache "hugs1.txt"
$env:OPENBLAS_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
python "$j/build.py" $cache
python "$j/draw.py" $cache
python "$j/recover.py" $cache
python "$j/full.py" $cache
python "$j/full.py" $cache --mock
python "$j/holdout.py" $cache
python multimass/get_hugs.py $hugs
python "$j/central.py" $cache $hugs
python "$j/summary.py"
python "$j/verify.py" $cache
python "$j/figures_joint.py"
```

## Three different questions

| Question | Positions and motions used | What varies |
|---|---|---|
| What if we give the stars the same physical scales as the published study? | Hubble only, fit at 24–90 arcsec and predict at 0–24 | Stellar profile, ordinary mass calibration and extra mass as in Table A2 |
| Does a central mass improve the joint fit? | Hubble inside 90 arcsec, Gaia from 90 arcsec to 21 arcmin | Cluster scale, distance, motion, outliers, extra scatter and central mass fraction |
| What changed in the previous Gaia fit? | Original 1,533 central stars or 12,431 global stars, separately | Membership normalisation, integration accuracy or the way the nucleus is added |

For each star we condition on its measured position and brightness class. The conditional probability describes its motion. It gives no credit for predicting how many stars appear at that radius. This avoids treating an incomplete catalogue as a census. It also means that **we cannot measure the true radial density from this likelihood**.

## How to read a score

For a specified sample let $\ell$ be the sum of the individual log probability densities. Our signed loss is

$$
D=2[\ell(\text{without extra mass})-\ell(\text{with extra mass})].
$$

Positive values favour the first model. Compare like with like, using the same stars, coordinate units, score and integration seed. For the earlier Gaia selection scan the saved loss instead uses the best fraction as reference. None of the new losses has been converted to a significance in standard deviations.

The quick score uses a Gaussian with each equilibrium's projected velocity covariances. The full score integrates the distribution function, or DF, which assigns a density to each position and velocity. We integrate over depth, unmeasured velocity and measurement error, retaining stars with no spectrum. The observation-frame conversion includes its Jacobian.

The full scores evaluate the parameters obtained from the quick fit. They do not maximise the full score anew for every model. In the free-centre Gaia-only run, the quick point-mass fit favours 0.25% over zero by 3.43. The full check favours zero over 0.25% by 3.59 at 512 draws and 3.23 at 256. The apparent signal is sensitive to how the velocity distribution is described.

### From an error ellipse to a likelihood

If east and north errors have standard deviations $e_E,e_N$ and correlation $\rho$, their covariance matrix is

$$
E_i=\begin{pmatrix}
 e_E^2 & \rho e_E e_N \\
 \rho e_E e_N & e_N^2
\end{pmatrix}.
$$

Use the same units for the data and prediction. A measured line-of-sight speed adds an independent variance on the diagonal. For a residual vector $d$ of length $k$, the measurement density is

$$
\mathcal N_k(d;E_i)=
\frac{\exp(-d^TE_i^{-1}d/2)}{(2\pi)^{k/2}\sqrt{\det E_i}}.
$$

Large errors widen this density. Its normalising factor keeps the integral equal to one. If $P_i$ projects a true velocity into the observed components and units after removing the bulk motion, the member density at fixed sky position is

$$
p_i=\frac{\int dz\,d^3v\, f_j(\mathbf r,\mathbf v)\,
\mathcal N_k(\mathbf y_i-P_i\mathbf v;E_i)}
{\int dz\,d^3v\, f_j(\mathbf r,\mathbf v)}.
$$

Here $f_j$ describes population $j$ in position and velocity, $\mathbf y_i$ is the measurement and $z$ the unknown depth. The denominator is the surface density. Integrating the numerator over every possible measurement removes the normal density and gives precisely that denominator. That is why the conditional density integrates to one. With only two measured components, $k=2$ and we still integrate over three true velocity components.

## Why use Binney's construction?

A measured velocity spread can be reproduced by more than one distribution of stars and mass. Conversely, satisfying a moment equation alone does not guarantee a physically possible collection of orbits.

**A specific example.** Put $\Psi=-\Phi$ and let $\mathcal E$ be positive binding energy. For a spherical population with the same velocity distribution in every direction, Binney's eq. (3.14), p. 121, gives, up to a positive factor,

$$
\frac{\rho(\Psi)}{\sqrt{\Psi}}
\propto\int_0^\Psi f(\mathcal E)
\sqrt{1-\mathcal E/\Psi}\,d\mathcal E .
$$

If $f\ge0$, the right side cannot decrease when $\Psi$ increases. Every old term increases and new terms are nonnegative. Near a point mass $\Psi\sim GM_\bullet/r$, so the stellar density must grow at least as fast as $r^{-1/2}$. This is the isotropic case of [An & Evans](https://arxiv.org/abs/astro-ph/0511686).

To see the restriction, start with $\rho=4\pi\int_0^{\sqrt{2\Psi}}v^2 f(\Psi-v^2/2)\,dv$. Put $\mathcal E=\Psi-v^2/2$, so $v\,dv=-d\mathcal E$. Reversing the limits gives

$$
\rho=4\pi\sqrt{2}\int_0^\Psi f(\mathcal E)\sqrt{\Psi-\mathcal E}\,d\mathcal E.
$$

Dividing by $\sqrt\Psi$ gives the previous equation. The deprojection used for the alternative surface profile is

$$
\rho(r)=-\frac{1}{\pi}\int_r^\infty
\frac{d\Sigma(R)}{dR}\frac{dR}{\sqrt{R^2-r^2}}.
$$

It reconstructs a three-dimensional density from a circularly symmetric image under spherical symmetry.

For a Sérsic surface profile $\Sigma(R)\propto\exp[-b(R/R_e)^{1/n}]$, its central derivative scales as $R^{1/n-1}$. Substituting $R=r u$ into the spherical Abel inversion gives $\rho\propto r^{1/n-1}$ as $r\to0$ for $n>1$. The point-mass control has $n=1.01$, giving a limiting slope of only about 0.01.

Its extrapolation to arbitrarily small radii cannot be an isotropic nonnegative DF in that potential. The test does not invalidate a Sérsic fit over a finite observed range. An inner break or different velocity directions could change the conclusion. The argument also does not rule out a finite-density extended component.

**The stellar response.** Our [previous grid](../equilibrium.py) joins a lowered exponential in binding energy to a power law. It solves for gravity consistently, but changing the join changes the outer system considerably. For the baseline host the tidal edge in stellar half-mass radii changes from 10.57 to 6.65 between zero and 1% point mass. In the new construction it goes from 10.58 to 11.14. The new construction still allows the cluster to respond.

[The new solver](dynamics.py) follows §3.1.7, pp. 126–128. In spherical symmetry a circular orbit has $L_c^2=G M(<r)r$ and binding energy $\mathcal E_c=\Psi-GM(<r)/(2r)$. Given an energy in the combined potential, we find the circular angular momentum at that energy. We then find the energy with the same circular angular momentum in the original cluster. That energy enters the smooth part of the original distribution. This avoids evaluating an unbounded exponential in a point-mass potential.

Our extension keeps the original dependence on **actual** angular momentum for noncircular orbits. Each group retains its total mass. We recompute the stellar densities, gravitational field and binding-energy map until the largest change in enclosed stellar mass is below $5\times10^{-8}$ in stellar-mass units.

The default masses are 0.35, 0.65, 0.80 and 0.95 solar masses, with fractions 26%, 36%, 30% and 8%. The last is a representative distributed remnant group. These discrete populations are assumptions inherited from [the earlier comparison](../METHODS.md).

### What the code adds at high binding energy

Let $E_0(E)$ be the original binding energy found by matching the circular angular momenta, $s_j$ each group's velocity scale, $s_b$ the bright group's scale and $r_{a,j}$ its group's anisotropy radius. For positive binding energy the new distribution is

$$
f_j=A_j\left[
(e^{E_0(E)/s_j^2}-1)e^{-L^2/(2r_{a,j}^2s_j^2)}+B_j h(E)
\right].
$$

The constants $A_j$ normalise the populations. $L$ is the actual orbit's angular momentum per unit mass. The circular value $L_c(E)$ enters only the energy mapping and cusp. For the point-mass experiment the extra central term is

$$
h(E)=E_K^{1/4} e^{-s_b^2/(2E_K)}(1-e^{-E/s_b^2}),
\qquad E_K=\frac{(GM_\bullet)^2}{2L_c(E)^2}.
$$

The last factor goes to zero at escape. $B_j$ sets the cusp amplitude. The extended model sets $h=0$. These are choices of our solver.

- **Point mass.** We add the exact $GM_\bullet/r$ binding potential and a stellar cusp motivated by eq. (3.31). We use $\mathcal E_K^{1/4}\exp[-s_{\rm bright}^2/(2\mathcal E_K)]$ with $\mathcal E_K=(GM_\bullet)^2/(2L_c^2)$ and an extra smooth taper to zero at escape. The common exponent, taper, angular-momentum extension and amplitude are implementation choices. At small radii the density tends to $r^{-7/4}$ and one velocity component has variance $4GM_\bullet/(11r)$, consistent with §8.2, eq. (8.38). We also try a quarter and four times the cusp amplitude.
- **Extended mass.** A Plummer sphere has binding potential $GM_c/\sqrt{r^2+a^2}$, following §3.1.2. Its density contributes to gravity. We check the sign of the Eddington inversion integrand in the combined potential using §3.1.3, eq. (3.19). We do not identify its constituents, fit their internal evolution or simultaneously add a point mass. The fraction grid uses $a=0.02$ times the original three-dimensional stellar half-mass radius, then rescales to the fitted cluster. The paper comparison fixes $a$ in pc.

## How the paper comparison isolates assumptions

[Vitral et al.](https://arxiv.org/pdf/2202.01599#page=22) report projected half-mass radii, stellar masses, Sérsic indices and central masses. [published.py](published.py) uses rows 1–3 of Table A2 and their distance. For each of the two proposed central components we also construct a comparison without it using the same projected stellar half-mass radius and, for the Sérsic control, the same index. These extra zero-mass controls isolate the consequence of adding mass. The column `loss_vs_row1` instead references the paper's first set of stellar parameters.

For the control, deproject the Sérsic surface density by Abel inversion. With stellar tracer density $\nu$ and isotropic velocities, the stationary Jeans equation gives $d(\nu\sigma_r^2)/dr=-\nu GM(<r)/r^2$ (see Binney, Problem 3.19, p. 180). Integrate from the edge inward, project the pressure along the line of sight and reverse the two integrations. One projected component then satisfies

$$
\Sigma(R)\sigma^2(R)=2G\int_R^\infty
\nu(r) M(<r)\frac{\sqrt{r^2-R^2}}{r^2}\,dr .
$$

This is a controlled comparison of velocity spreads. It does not reproduce MAMPOSST-PM's fit to individual velocities, surface counts, prior information or posterior samples. For the four-population calculation we match the *projected* half-mass radius numerically.

Its three-dimensional half-mass radius differs. For `refit_stars=True` we update the velocity scale on the training annulus and rebuild the equilibrium at the implied stellar mass, keeping the physical central mass and radius fixed, until fractional mass changes are below 0.00002. This is a scale calibration, with no claim of a global maximum over stellar populations.

For the figure, the points use one intrinsic variance per ring with the offset and outlier mixture fixed by the outer no-extra-mass fit. Bars mark a decline of 0.5 in log likelihood. Model curves use the root mean of the predicted variances at the actual positions and brightnesses in each bin. The plotted bins never enter fitting or scoring.

## Selection, measurements and uncertainties

**Hubble.** [sample.py](sample.py) checks the archive hash and joins the motion and optical tables by verified row IDs. We retain stars within 90 arcsec with $13<\mathrm{F606W}<19.5$, colour F606W minus F814W between 0.25 and 1.8 and reliable shapes, photometry, fits and baselines. The cuts draw on [Vitral et al., §3.2.2](https://arxiv.org/abs/2202.01599).

We align the frame with bright matches and use mutual nearest neighbours within 0.12 arcsec for the overlap audit. The default bright boundary of 18 in F606W is a proxy. Shifting it to 18.5 is a sensitivity test. The sample still has its own crowding and quality selection.

The [HACKS catalogue](https://doi.org/10.17909/jpfd-2m08) lists the main and raw measurements separately. See [Libralato et al., Table A2](https://arxiv.org/pdf/2206.09924#page=26). We keep the same stars for the raw-motion check.

We fit two offsets for the Hubble relative frame and two broad, zero-centred outlier populations with per-axis scales of 0.7 and 10 mas/yr, convolved with individual errors. These are approximations to poor measurements and unrelated stars. The default within-star error correlation is zero, tested at ±0.3. We do not model correlations between neighbouring stars.

**Gaia.** [compare.py](compare.py) uses the previous individual uncertainties, east–north covariance, perspective correction for bulk motion, available spectra and broad outlier component. The shared physical scales are tied by $M_\star=v_{\rm scale}^2r_{\rm half}/G$. The standard joint fit has 11 adjustable quantities at each mass fraction, including angular size, velocity scale, distance, three bulk components, Gaia outlier rate and four Hubble parameters.

The `floor` design adds one variance only for faint Gaia stars from 90 to 180 arcsec. The `noise_share` column there is the variance in units of $(0.2\,\mathrm{mas/yr})^2$. Use `floor_masyr` for the fitted standard deviation.

Our fixed centre is (154.4034°, −46.4125°), close to the photometric estimate of [Goldsbury et al., Table 1](https://iopscience.iop.org/article/10.1088/0004-6256/140/6/1830). The free-centre joint fit puts the zero-mass centre about 20 arcsec west and 9 north. Some higher-mass fits reach our 30 arcsec search boundary. These displacements exceed the roughly 1 arcsec photometric uncertainty.

We report them as warnings about the fit. The [one-arcsecond tests](centre.csv) hold the sky selection fixed. At 0.5% and a 6 arcmin three-dimensional half-mass scale, the full Hubble-only test loss stays between 5.90 and 6.49 for a point mass and 3.41 and 3.44 for extended mass. Omitting only the nearest star gives 5.48 and 3.33 at the catalogue centre.

**The membership correction.** Binney §§9.1.2 and 9.2.1, pp. 398–403, especially eqs. (9.5)–(9.12), motivate normalising over what could have been observed. Let $p(y\mid R,g)$ already include measurement error. If $S$ is the probability that a star survives the speed cut on the **measured** motion, its selected density is

$$
p(y\mid R,g,\mathrm{kept})=
\frac{S(y,R,g)p(y\mid R,g)}
{\int S(y',R,g)p(y'\mid R,g)\,dy'} .
$$

The denominator changes with the model. [gaia_selection.py](gaia_selection.py) applies this to the earlier central Gaia member term, using the [empirical speed dependence](../membership_selection.csv) after quality selection. The 2% broad background is defined after selection. The preferred stellar mass moves from 128,026 to 138,002 solar masses and the point mass from 320 to 345.

The speed calibration and centre are fixed in this test. The joint sample excludes central Gaia motions, and the same calibration would be an extrapolation for the outer Gaia stars. See the [outer membership tests](../../RESULTS.md#do-membership-cuts-remove-fast-outer-stars).

## What was checked

- [validate_embedded.py](validate_embedded.py) checks 33 equilibria. Maximum fractional projected mass error was $8.5\times10^{-8}$ or less. The previous and new zero-mass variance profiles agree within 0.062% on the tested range. Doubling radial and speed resolution changed the two tested variance profiles by at most 0.014%.
- [audit.py](audit.py) tests whether the same physical model gives the same score on different numerical grids. Using the original linear lookups, two nearly identical zero-mass models differed by 7.59 log units at identical parameters. Spline refinement and reprojecting the previous stellar density reduced the gap to 0.025 at 16 subdivisions and 0.0054 at 32. The new full checks use 16. The previous tables remain available unchanged for reproducibility.
- [predict_core.py](predict_core.py) draws depths and three-dimensional velocities from each DF, adds outliers and individual errors, then evaluates the same projected Gaussian score on simulated and real measurements. At five test positions with 150,000 draws each, the largest relative variance error was 0.63% or less. A second [selection check](selection_check.json) compared numerical acceptance probabilities with 50,000 simulations per star for 50 Gaia stars.
- In [the mock test](core_predictions.csv) we count how many of 1,999 catalogues generated from a candidate have losses at least as large as observed. With $k$ such catalogues, the reported tail frequency is $(1+k)/2000$. At 0.5%, changing the assumed angular half-mass size from 6 to 8 arcmin changes the point-mass frequency from 0.0055 to 0.011 and the extended frequency from 0.020 to 0.0855. These are conditional predictive checks at fitted outer parameters. They do not cover a search across sizes, centres or hypotheses. The paper comparison instead holds the physical mass fixed.
- The 372 inner stars are excluded from each annulus fit, but the catalogue was examined while developing these tests. The resampling treats stars as independent and holds outer parameters fixed. No new joint confidence region has been calibrated. The [earlier confidence families](../README.md#how-different-are-the-models-the-data-allow) apply to the previous models and data alone.

## Reproduction

Run from the repository root with the [project requirements](../../../requirements.txt). The selected public data and input equilibria are included. The first two commands check the delivered results and regenerate the plots without refitting.

```powershell
python multimass/black_hole/nested/test_nested.py
python multimass/black_hole/nested/figures.py
```

For a full rerun, the commands below overwrite the derived tables in this directory. One or two workers keep memory usage modest.

```powershell
$env:OPENBLAS_NUM_THREADS="1"
$folder = "multimass/black_hole/nested"
python "$folder/validate_embedded.py"
python "$folder/gaia_selection.py"
python "$folder/compare.py" --workers 2
python "$folder/compare.py" --sensitivity --workers 2
python "$folder/compare.py" --bridge --workers 2
python "$folder/full_check.py" --workers 2
python "$folder/full_check.py" --bridge --workers 2
python "$folder/residuals.py"
python "$folder/predict_core.py" --mocks 1999
python "$folder/centre.py"
python "$folder/published.py"
python "$folder/audit.py" --workers 2
python "$folder/test_nested.py"
python "$folder/figures.py"
```

To reconstruct the Hubble input before a full rerun, download the [HACKS NGC 3201 bundle](https://archive.stsci.edu/hlsps/hacks/bundles/hlsp_hacks_hst_multi_ngc3201_multi_v1.0_phot-pm-catalog-bundle.tar.gz) or use the earlier [download instructions](../../README.md). Run `python multimass/black_hole/nested/sample.py ../ngc3201-hacks.tar.gz` with the path to that file.

This verifies the SHA-256 checksum before processing. Cite the catalogue and [Libralato et al. (2022)](https://arxiv.org/abs/2206.09924) when reusing these observations.

<details>
<summary>Source files, checks and further reading</summary>

- [Original integral](../METHODS.md#what-one-measured-star-contributes)
- [Full integrator](../global_df.py)
- [Numerical comparisons](full_check.py)
- [Table](published.csv)
- [Resampling and prediction code](published.py)
- [Model checks](model_checks.csv)
- [Summary](numerics.json)
- [Original parameters rescored](audit.csv)
- [Convergence](audit.json)

</details>
