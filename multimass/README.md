# A multimass model for NGC 3201

**Question.** Can one gravitational field account for bright and faint stars if those stars occupy different orbits? This first calculation has no central point mass. It fits velocities at the measured positions.

## What gravity do the stars feel?

All four groups contribute to the gravitational field. Each has its own distribution of positions and velocities in that common field. In a segregated equilibrium the heavier group can be more centrally concentrated and move more slowly at the same radius. A star's brightness is an imperfect guide to its mass. We compare a simple brightness assignment with one using each star's colour, magnitude, possible evolutionary stage and possible binary companion.

| Component | Representative mass (solar masses) | Fraction of total gravitating mass |
|---|---:|---:|
| Low-mass stars | 0.35 | 0.30 |
| Faint tracers, Gaia G > 18 | 0.65 | 0.30 |
| Bright tracers, Gaia G ≤ 18 | 0.80 | 0.25 |
| Remnants, represented by one effective mass | 0.95 | 0.15 |

The four masses and shares above are fixed assumptions. LIMEPY solves for the common potential. We use its spherical Michie–King distribution with truncation parameter $g=1$.

Each component has a velocity scale proportional to its representative mass raised to the power $-\delta$. At $\delta=0$ the groups have identical normalized spatial and velocity distributions. At positive $\delta$ the actual dispersion also depends on radius, the depth of the potential and the directional distribution of the velocities. A central point mass, a separate halo and a population of massive stellar black holes would each require an extension of this baseline.

### How the four groups share gravity

Let $r$ be the true distance from the centre and let $\Psi$ be the binding potential relative to the outer edge $r_t$. At speed $v$ the specific binding energy is $\mathcal E=\Psi-v^2/2$. Let $L$ be the magnitude of specific angular momentum. The baseline distribution for bound stars in group $j$ is

$$
f_j=A_j\left(e^{\mathcal E/s_j^2}-1\right)
\exp\left[-\frac{L^2}{2r_{a,j}^2s_j^2}\right],
\qquad s_j=s_{\rm ref}(m_j/m_{\rm ref})^{-\delta}.
$$

Set $f_j=0$ for $\mathcal E\leq0$. The constant $A_j$ fixes the total mass in the group. The first factor sets the speed distribution. The last factor suppresses high angular momentum, hence sideways motion, more strongly for smaller anisotropy radius $r_{a,j}$. The dimensionless central depth is $W_0=\Psi(0)/s_{\rm ref}^2$ in the model's reference units.

$$
\rho_j(r)=\int f_j\,d^3v,\quad
M(<r)=4\pi\int_0^r t^2\sum_j\rho_j(t)\,dt,\quad
\Psi(r)=\int_r^{r_t}\frac{G M(<t)}{t^2}\,dt .
$$

The last integral gives back the potential needed in the first equation. Solving them together makes the equilibrium self-consistent. Each population responds to the mass of all the others.

## How one star contributes to the fit

For the colour-based comparison we use a PARSEC v1.2S track with age 11 Gyr, metallicity [M/H] = −1.39, extinction Aᵥ = 0.806 mag and photometric distance 4.8 kpc. These choices follow the NGC 3201 study by Giesers et al. The track supplies Gaia EDR3 passbands, which we use as an approximation for our photometry. The faint and bright samples have the same prior on the binary fraction. For a possible unresolved binary we add its stars' fluxes and use their total system mass.

A Kroupa birth-mass distribution supplies the relative weights of the portions of the track. We adopt widths of 0.14 mag in G and 0.10 mag in colour, try binary fractions of 0%, 8% and 20%, and vary the photometric distance. For stars within three adopted widths of the track (in quadrature), we average velocity densities over possible mass components. Other stars retain their brightness assignment. At a mass beyond the model grid we use the nearest tracer class. The global mass shares remain an assumption.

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

To convert the density in two transverse speeds to a density in proper motions, set $v_E=k\mu_E$ and $v_N=k\mu_N$ with $k=4.74047D$ for distance in kpc. Then $dv_E\,dv_N=k^2\,d\mu_E\,d\mu_N$. This factor matters when comparing distances.

We maximize $\ell=\sum_i\log[0.98p_i+0.02p_{\rm broad,i}]$. The broad component has a dispersion of 80 km/s in each direction, convolved with the measurement errors. It reduces the leverage of an extreme observation.

It is a simple protection for the selected catalogue. The outer control-field analysis below instead measures the field-star motion distribution. The conditional fit can tolerate missing stars according to position and brightness, provided selection at fixed position and group is independent of the velocity being fitted. A motion-based cut or a crowding-dependent velocity error can violate that assumption.

## Numerical method and confidence family

1. Screen 72 finite equilibria with different central concentrations, segregation strengths and anisotropy radii. Eight continuous parameters set the angular half-mass radius, velocity scale, distance, three components of bulk motion and two coordinates of the cluster centre. A projected Gaussian using each equilibrium's own velocity variances provides starting values.
2. Evaluate the full distribution function on the individual stars. Scrambled Sobol integration points cover depth and true velocity. Compare models using the same points, then repeat with independent points. Within each segregation strength, refine the two best distinct equilibrium shapes in angular radius and speed. Refit all eight parameters of the leading shape at each segregation strength. Re-evaluate these finalists with 512, 1,024 and 2,048 draws per star. The grid and the optimization are finite.
3. The inferred total mass is $M=v_0^2r_h/G_{\rm Newton}$, with $r_h$ the **three-dimensional half-mass radius**. Proper motions measure an angular speed. Roughly, at a given angular size, doubling the assumed distance doubles both the inferred transverse speed and the physical size, increasing the inferred mass by a factor of eight. The spectra help break this dependence. We also refit at external distances.
4. For the leading discrete shape, compute the eight derivatives of each star's log likelihood and sum their outer products to estimate the information matrix $I$. The local, nominal 95% joint region is $(u-\hat u)^T I(u-\hat u)\leq 15.51$ in the tabulated coordinates. The threshold is the 95th percentile for eight degrees of freedom. This assumes a well-described population, independent stars and a locally quadratic log likelihood. We check the full likelihood at the example points and flag points outside the search bounds. The matrix, its correlations and the actual likelihood losses are saved. Discrete equilibrium shapes, tracer-mass assumptions and systematic errors are additional dimensions of uncertainty.

The older ring analysis uses a different statistic. For each ring and motion component it measures a dispersion $\hat\sigma_b$ and a 68% interval with half-width $s_b=(u_b-l_b)/2$. It ranks models by $Q=\sum_b[(\hat\sigma_b-\sigma_{b,\rm model})/s_b]^2$. Smaller Q means better agreement with those summaries. The calculation treats the ring estimates as independent. Only compare Q for the same set of measurements.

### What the confidence ellipsoid represents

Let $u$ collect the eight fitted quantities at a single equilibrium shape and let $\ell_i$ be the log density for one star. The code estimates the information matrix by adding products of the slopes,

$$
g_i=\nabla_u\ell_i(\hat u),\qquad I=\sum_i g_i g_i^T,\qquad
2[\ell(\hat u)-\ell(u)]\simeq(u-\hat u)^TI(u-\hat u).
$$

At an interior maximum the first derivative of the total log likelihood vanishes. A second-order expansion gives the quadratic on the right, with $I$ estimating the negative curvature. Along an eigenvector with positive eigenvalue $\lambda$, moving a distance $t$ costs about $\lambda t^2$.

The nominal 95% boundary is at $t=\sqrt{15.51/\lambda}$, where 15.51 is the 95th percentile of a chi-squared distribution with eight degrees of freedom. A small eigenvalue lets the parameters move far together. This local construction does not include alternate stellar populations or handle a boundary at zero black-hole mass.

## How the observations and mocks were checked

- **Hubble recovery.** Start with HUGS method-1 stars with optical photometry in F606W and F814W. Estimate Gaia G using a quadratic colour term fitted on secure matches. Hold out every fifth catalogue entry from this calibration. Match positions in both directions after bringing Gaia positions to Hubble's epoch and correcting the small frame offset. Count raw Gaia matches, catalogue links, astrometric-quality passes and final inclusions against the same HST denominator. A shifted-position comparison estimates accidental matches. Tables give Wilson 95% counting intervals, three matching tolerances and two choices of reference membership. The optical and HST membership cuts also have their own selection.
- **Outer membership.** Compare thresholds 0.10, 0.50, 0.90 and 0.99 and independently select candidates within 15 km/s of the cluster's projected line-of-sight speed, with RV errors below 10 km/s. All these comparisons use G ≤ 18, the astrometric quality cuts and the earlier distance of 4.74 kpc. Each one-dimensional fit estimates a mean and an intrinsic spread while allowing for formal errors. Paired resampling preserves overlap between thresholds. Separately use every eligible Gaia source, including objects without a membership probability. The cluster is a two-dimensional Gaussian with free radial and tangential spreads and means. The foreground/background distribution comes from control fields east and west of the cluster, measured in matching magnitude ranges. Each ring has separate member fractions in its two brightness ranges.
- **Mock bright/faint comparison.** Keep the observed positions, magnitudes and error ellipses. Draw each star's depth and three velocity components from a representative segregated equilibrium, add its correlated Gaia errors, and remeasure the radial PM dispersion in each group using the same procedure as for the real data. A second scenario replaces 2% of measured PMs with real off-cluster PMs at similar brightness. A third adds large, heavy-tailed PM errors to 0.5% of entries. These two rates test sensitivity. An incident cosmic ray on one exposure has no established rate of producing a false star in this final multi-epoch catalogue. This experiment tests catalogue-level contamination and measurement failures. The empirical sky positions already reflect missing stars, so the conditional experiment uses those positions once.

## Comparing the same stars' motions

The second Hubble catalogue, HACKS, provides internal motions measured from multiple HST epochs. We match Gaia to its J2010.1 positions after propagating the Gaia measurements, remove a small translation, and select mutual neighbours within 0.12 arcsec. We require both HST uncertainties below 0.20 mas/yr, reduced chi-square below 2.5 on each axis, at least a three-year baseline and at least five exposures retained, accounting for at least 80% of those considered. We compare the two instruments on the same stars.

The paired bootstrap resamples stars within each brightness group and retains each star's two measurements together. For the noise sensitivity run we estimate extra east and north variance separately in each of three rings and each brightness group inside 1.5 arcmin. Each star receives the calibration fitted on the other half of the matched catalogue. We repeat the dynamical fit with 0%, 50% and 100% of this excess assigned to Gaia, preserving Gaia's reported off-diagonal covariance. Uncertainties in the calibration and spatially correlated errors would also matter for a definitive interval.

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

To rebuild just the equilibrium library, use Python 3.13.2, NumPy 2.2.4, SciPy 1.15.2 and the [tested LIMEPY revision](https://github.com/mgieles/limepy/tree/ef2a4796a006506a2d38f35b368c039a37ae15f1), then run `python multimass/models.py`. The newer SciPy integrator in our other environment rejected the upstream step-count setting.

The saved profiles can be used directly there. The tests check component mass, velocity normalization, the three projected velocity spreads of simulated stars, and recovery of exactly the source IDs in the original selected sample.

<details>
<summary>Source files, checks and further reading</summary>

- [Gieles & Zocchi](https://arxiv.org/abs/1508.02120)
- [Equilibrium builder](models.py)
- [Mass-assignment code](photometric_masses.py)
- [Exact input track and model credits](parsec_ngc3201.dat)
- [Study of NGC 3201 binaries](https://www.aanda.org/articles/aa/abs/2019/12/aa36203-19/aa36203-19.html)
- [PARSEC CMD service](https://stev.oapd.inaf.it/cgi-bin/cmd)
- [Grid fit](fit_king.py)
- [Error and missing-velocity integrals](../individual/individual_fit.py)
- [Scale refinement](refine_king.py)
- [Joint fit](joint_fit.py)
- [Distance check](distance_check.py)
- [Matrix and centre](ellipsoid.json)
- [Example models](ellipsoid_examples.csv)
- [Ring score](../fit_observed.py)
- [Earlier ring results](../RESULTS.md)
- [Cross-match](hst_recovery.py)
- [HUGS at MAST, Piotto et al. and Nardiello et al.](https://archive.stsci.edu/prepds/hugs/)
- [Gaia DR3 source-completeness study](https://arxiv.org/abs/2208.09335)
- [Threshold and RV fits](outer_membership.py)
- [Field mixture](field_controls.py)
- [Field queries and exports](controls/)
- [Mock generator](mock_brightness.py)
- [Earlier mock with simulated positions and spectra](../README.md)
- [HACKS catalogue and paper](https://archive.stsci.edu/hlsp/hacks)
- [Independent PM comparison](hubble_motion.py)
- [Noise sensitivity refits](error_sensitivity.py)

</details>
