# A multimass model for NGC 3201

The [black-hole methods guide](black_hole/METHODS.md) extends the model below to nonzero point masses, variable remnant fractions, speed-dependent selection and simulation-calibrated confidence sets. [Latest results](black_hole/README.md)

The [results and figures](RESULTS.md) compare three things we can measure separately. How many Hubble stars survive our Gaia cuts? How fast are the stars selected by different membership rules? Can one gravitational field explain how fast the bright and faint groups move?

## What gravity do the stars feel?

All four groups contribute to the gravitational field. Each has its own distribution of positions and velocities in that common field. In a segregated equilibrium the heavier group can be more centrally concentrated and move more slowly at the same radius. A star's brightness is an imperfect guide to its mass. We compare a simple brightness assignment with one using each star's colour, magnitude, possible evolutionary stage and possible binary companion.

| Component | Representative mass (solar masses) | Fraction of total gravitating mass |
|---|---:|---:|
| Low-mass stars | 0.35 | 0.30 |
| Faint tracers, Gaia G > 18 | 0.65 | 0.30 |
| Bright tracers, Gaia G ≤ 18 | 0.80 | 0.25 |
| Remnants, represented by one effective mass | 0.95 | 0.15 |

The four masses and shares above are fixed assumptions. LIMEPY solves for the common potential. We use its spherical Michie–King distribution with truncation parameter $g=1$. Each component has a velocity scale proportional to its representative mass raised to the power $-\delta$. At $\delta=0$ the groups have identical normalized spatial and velocity distributions. At positive $\delta$ the actual dispersion also depends on radius, the depth of the potential and the directional distribution of the velocities. A central point mass, a separate halo and a population of massive stellar black holes would each require an extension of this baseline. [Gieles & Zocchi](https://arxiv.org/abs/1508.02120) · [Equilibrium builder](models.py)

## How one star contributes to the fit

For the colour-based comparison we use a PARSEC v1.2S track with age 11 Gyr, metallicity [M/H] = −1.39, extinction Aᵥ = 0.806 mag and photometric distance 4.8 kpc. These choices follow the NGC 3201 study by Giesers et al. The track supplies Gaia EDR3 passbands, which we use as an approximation for our photometry. The faint and bright samples have the same prior on the binary fraction. For a possible unresolved binary we add its stars' fluxes and use their total system mass. A Kroupa birth-mass distribution supplies the relative weights of the portions of the track. We adopt widths of 0.14 mag in G and 0.10 mag in colour, try binary fractions of 0%, 8% and 20%, and vary the photometric distance. For stars within three adopted widths of the track (in quadrature), we average velocity densities over possible mass components. Other stars retain their brightness assignment. At a mass beyond the model grid we use the nearest tracer class. The global mass shares remain an assumption. [Mass-assignment code](photometric_masses.py) · [Exact input track and model credits](parsec_ngc3201.dat) · [Study of NGC 3201 binaries](https://www.aanda.org/articles/aa/abs/2019/12/aa36203-19/aa36203-19.html) · [PARSEC CMD service](https://stev.oapd.inaf.it/cgi-bin/cmd)

Imagine two stars at the same angular distance from the centre. One could be physically closer to the centre than the other because Gaia measures their positions on the sky much better than their depths inside the cluster. For each trial model, we average over the possible depths and true velocities of a star in its mass group. At each point we ask how likely the star's reported motion would be, including its error ellipse and, where available, its line-of-sight velocity.

$$
p_i=\frac{1}{\Sigma_{j}(R_i)}
  \int dz\,d^3v\; f_{j}(r,\mathbf v)\,
  p(\mathbf y_i\mid\mathbf v,D,\mathbf v_{\rm cluster}).
$$

Here $j$ denotes the tracer group and $\Sigma_j(R_i)$ is its projected density at that position. Dividing by it makes this a probability density for *motion given position*. The likelihood includes each star's Gaia PM correlation and the full sky projection of the cluster's bulk motion. For a star without a spectrum, its line-of-sight velocity is integrated over. The two angular PMs are scored in mas/yr, so their conversion from km/s contributes a factor $(4.74047D)^2$, with distance $D$ in kpc. This factor matters when fitting the distance.

We maximize $\ell=\sum_i\log[0.98p_i+0.02p_{\rm broad,i}]$. The broad component has a dispersion of 80 km/s in each direction, convolved with the measurement errors. It reduces the leverage of an extreme observation. It is a simple protection for the selected catalogue. The outer control-field analysis below instead measures the field-star motion distribution. The conditional fit can tolerate missing stars according to position and brightness, provided selection at fixed position and group is independent of the velocity being fitted. A motion-based cut or a crowding-dependent velocity error can violate that assumption. [Per-star likelihood](fit_king.py) · [Error and missing-velocity integrals](../individual/individual_fit.py)

## Numerical method and confidence family

1. Screen 72 finite equilibria with different central concentrations, segregation strengths and anisotropy radii. Eight continuous parameters set the angular half-mass radius, velocity scale, distance, three components of bulk motion and two coordinates of the cluster centre. A projected Gaussian using each equilibrium's own velocity variances provides starting values.
2. Evaluate the full distribution function on the individual stars. Scrambled Sobol integration points cover depth and true velocity. Compare models using the same points, then repeat with independent points. Within each segregation strength, refine the two best distinct equilibrium shapes in angular radius and speed. Refit all eight parameters of the leading shape at each segregation strength. Re-evaluate these finalists with 512, 1,024 and 2,048 draws per star. The grid and the optimization are finite. [Grid fit](fit_king.py) · [Scale refinement](refine_king.py) · [Joint fit](joint_fit.py)
3. The inferred total mass is $M=v_0^2r_h/G_{\rm Newton}$, with $r_h$ the **three-dimensional half-mass radius**. Proper motions measure an angular speed. Roughly, at a given angular size, doubling the assumed distance doubles both the inferred transverse speed and the physical size, increasing the inferred mass by a factor of eight. The spectra help break this dependence. We also refit at external distances. [Distance check](distance_check.py)
4. For the leading discrete shape, compute the eight derivatives of each star's log likelihood and sum their outer products to estimate the information matrix $I$. The local, nominal 95% joint region is $(u-\hat u)^T I(u-\hat u)\leq 15.51$ in the tabulated coordinates. The threshold is the 95th percentile for eight degrees of freedom. This assumes a well-described population, independent stars and a locally quadratic log likelihood. We check the full likelihood at the example points and flag points outside the search bounds. The matrix, its correlations and the actual likelihood losses are saved. Discrete equilibrium shapes, tracer-mass assumptions and systematic errors are additional dimensions of uncertainty. [Matrix and centre](ellipsoid.json) · [Example models](ellipsoid_examples.csv)

The older ring analysis uses a different statistic. For each ring and motion component it measures a dispersion $\hat\sigma_b$ and a 68% interval with half-width $s_b=(u_b-l_b)/2$. It ranks models by $Q=\sum_b[(\hat\sigma_b-\sigma_{b,\rm model})/s_b]^2$. Smaller Q means better agreement with those summaries. The calculation treats the ring estimates as independent. Only compare Q for the same set of measurements. [Ring score](../fit_observed.py) · [Earlier ring results](../RESULTS.md)

## How the observations and mocks were checked

- **Hubble recovery.** Start with HUGS method-1 stars with optical photometry in F606W and F814W. Estimate Gaia G using a quadratic colour term fitted on secure matches. Hold out every fifth catalogue entry from this calibration. Match positions in both directions after bringing Gaia positions to Hubble's epoch and correcting the small frame offset. Count raw Gaia matches, catalogue links, astrometric-quality passes and final inclusions against the same HST denominator. A shifted-position comparison estimates accidental matches. Tables give Wilson 95% counting intervals, three matching tolerances and two choices of reference membership. The optical and HST membership cuts also have their own selection. [Cross-match](hst_recovery.py) · [HUGS at MAST, Piotto et al. and Nardiello et al.](https://archive.stsci.edu/prepds/hugs/) · [Gaia DR3 source-completeness study](https://arxiv.org/abs/2208.09335)
- **Outer membership.** Compare thresholds 0.10, 0.50, 0.90 and 0.99 and independently select candidates within 15 km/s of the cluster's projected line-of-sight speed, with RV errors below 10 km/s. All these comparisons use G ≤ 18, the astrometric quality cuts and the earlier distance of 4.74 kpc. Each one-dimensional fit estimates a mean and an intrinsic spread while allowing for formal errors. Paired resampling preserves overlap between thresholds. Separately use every eligible Gaia source, including objects without a membership probability. The cluster is a two-dimensional Gaussian with free radial and tangential spreads and means. The foreground/background distribution comes from control fields east and west of the cluster, measured in matching magnitude ranges. Each ring has separate member fractions in its two brightness ranges. [Threshold and RV fits](outer_membership.py) · [Field mixture](field_controls.py) · [Field queries and exports](controls/)
- **Mock bright/faint comparison.** Keep the observed positions, magnitudes and error ellipses. Draw each star's depth and three velocity components from a representative segregated equilibrium, add its correlated Gaia errors, and remeasure the radial PM dispersion in each group using the same procedure as for the real data. A second scenario replaces 2% of measured PMs with real off-cluster PMs at similar brightness. A third adds large, heavy-tailed PM errors to 0.5% of entries. These two rates test sensitivity. An incident cosmic ray on one exposure has no established rate of producing a false star in this final multi-epoch catalogue. This experiment tests catalogue-level contamination and measurement failures. The empirical sky positions already reflect missing stars, so the conditional experiment uses those positions once. [Mock generator](mock_brightness.py) · [Earlier mock with simulated positions and spectra](../README.md)

## Comparing the same stars' motions

The second Hubble catalogue, HACKS, provides internal motions measured from multiple HST epochs. We match Gaia to its J2010.1 positions after propagating the Gaia measurements, remove a small translation, and select mutual neighbours within 0.12 arcsec. We require both HST uncertainties below 0.20 mas/yr, reduced chi-square below 2.5 on each axis, at least a three-year baseline and at least five exposures retained, accounting for at least 80% of those considered. We compare the two instruments on the same stars. The paired bootstrap resamples stars within each brightness group and retains each star's two measurements together. For the noise sensitivity run we estimate extra east and north variance separately in each of three rings and each brightness group inside 1.5 arcmin. Each star receives the calibration fitted on the other half of the matched catalogue. We repeat the dynamical fit with 0%, 50% and 100% of this excess assigned to Gaia, preserving Gaia's reported off-diagonal covariance. Uncertainties in the calibration and spatially correlated errors would also matter for a definitive interval. [HACKS catalogue and paper](https://archive.stsci.edu/hlsp/hacks) · [Independent PM comparison](hubble_motion.py) · [Noise sensitivity refits](error_sensitivity.py)

## Reproduce the results

Run these commands from the repository root. Install the [project dependencies](../requirements.txt) first. The Gaia fields and the tabulated equilibria are included. The HUGS command downloads a public catalogue, checks its hash and reuses completed pieces after an interruption.

```powershell
python multimass/get_hugs.py ../ngc3201-hugs.txt
python multimass/hst_recovery.py ../ngc3201-hugs.txt
python multimass/hubble_motion.py ../ngc3201-hacks.tar.gz --download
python multimass/outer_membership.py
python multimass/field_controls.py
$env:OPENBLAS_NUM_THREADS="1"
python multimass/fit_king.py
python multimass/refine_king.py
python multimass/joint_fit.py
python multimass/distance_check.py
python multimass/photometric_masses.py
python multimass/where_preference.py
python multimass/error_sensitivity.py ../ngc3201-hacks.tar.gz
python multimass/mock_brightness.py
python multimass/plot_checks.py
python multimass/test_multimass.py
```

To rebuild just the equilibrium library, use Python 3.13.2, NumPy 2.2.4, SciPy 1.15.2 and the [tested LIMEPY revision](https://github.com/mgieles/limepy/tree/ef2a4796a006506a2d38f35b368c039a37ae15f1), then run `python multimass/models.py`. The newer SciPy integrator in our other environment rejected the upstream step-count setting. The saved profiles can be used directly there. The tests check component mass, velocity normalization, the three projected velocity spreads of simulated stars, and recovery of exactly the source IDs in the original selected sample.
