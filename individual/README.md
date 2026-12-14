# Fitting one Gaia star at a time

Start at `conditional_scores` in [individual_fit.py](individual_fit.py). The question for each star is “Given where this star appears in the sky, how likely are its measured motions in this gravity model?” We add the log probabilities for all the stars in **one** chosen sample. The code does not score how many stars appear in the centre or the outskirts.

## What the fitter knows

We use the existing cluster-centred NGC 3201 data, the same distance (4.74 kpc), the same fixed stellar scale (5.17 pc), and the same correction for the motion of the cluster as a whole. Each star supplies its projected distance from the centre, two motions across the sky, their two uncertainties and their correlation.

A third velocity along the line of sight is included when its formal uncertainty is positive and below 20 km/s. A missing velocity leaves an integral over possible velocities.

The two main samples are disjoint. Bright stars have Gaia G ≤ 18. Faint stars have G > 18. Each group is fitted separately. A point-mass model fitted to the faint sample and a halo model fitted to the bright sample are separate experiments on the same cluster. They do not describe two different physical gravitational fields. The catalogue outside 12 arcmin contains only brighter stars.

## How one star receives a probability

1. Try a position along the unseen line of sight and a true velocity in each of the three directions. The measurement-error distribution tells us how well those velocities reproduce the observations. Both proper-motion uncertainties and their correlation enter together.
2. The cluster model supplies the relative likelihood of a star actually occupying that position and moving at that speed and direction. This is the stellar distribution function, abbreviated DF in the code.
3. Integrate over the hidden position and true velocities. Divide by the model's surface density at the observed sky radius. The same spatial density occurs in the joint probability and in the probability of being at that radius. This division gives a velocity probability with integral one at **each** sky position. A model earns no points merely for putting more stars in a densely observed region.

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

For independent stars we multiply likelihoods, or add their natural logarithms. In the reference individual Gaia fit,

$$
\ell=\sum_i\ln(0.98p_i+0.02p_{{\rm broad},i}),\qquad
\Delta\ell=\ell_{\rm candidate}-\ell_{\rm reference}.
$$

The broad distribution has width 80 km/s per axis before measurement noise. Positive $\Delta\ell$ favours the candidate on these same stars. It is a relative score, not the probability that the model is true.

The code reuses the mock fitter's integration proposals. The Gaussian proposal is a way to choose numerical integration points. The intrinsic stellar velocities come from the full distribution function. The numerical weights undo the proposal.

We also mix in a broad velocity distribution with a fixed weight of 2% and a width of 80 km/s in each component, convolved with the star's errors. This guards against extreme velocities. It does not calibrate foreground membership or binary motion. Scores with 0.5% and 5% are included as sensitivity checks on the shortlisted models.

Spatial selection cancels only when selection is independent of velocity given the information used. Membership probabilities were derived in part from motions. Tightening the probability threshold tests sensitivity but cannot reconstruct the velocities of stars that failed the original selection.

## Which gravity models are compared?

The models match the existing ring experiment. Stars alone give the reference. One sequence adds a point mass and its prescribed stellar cusp. The other adds a broad halo of scale 4b, where b is the stellar scale.

The halo parameter is its share of the total gravitational acceleration at 3D radius 5b. At every trial fraction we also search over stellar mass and the mix of radial and sideways stellar orbits. No trial fits a central point and a halo simultaneously. There is no separate compact-remnant population in this model grid.

### How a ring becomes a score

A ring groups stars by projected distance from the centre. Fit one component of motion at a time. Write $v_i$ for star $i$'s measured velocity, $e_i$ for its one-standard-deviation error, $u$ for the unknown mean and $\sigma$ for the physical spread. Write $N(v;u,V)$ for a normal density with **variance** $V$,

$$
N(v;u,V)=\frac{\exp[-(v-u)^2/(2V)]}{\sqrt{2\pi V}}.
$$

Independent measurement noise adds variance. To reduce the effect of extreme velocities we give 2% weight to a broad component of width 80 km/s. The ring log likelihood is

$$
\ell(u,\sigma)=\sum_i\ln\left[0.98N(v_i;u,\sigma^2+e_i^2)+0.02N(v_i;u,80^2+e_i^2)\right].
$$

Maximising gives $\widehat\sigma$. Refit the mean at each trial spread. The two points where the best log likelihood falls by 0.5 give an approximate 68% interval $[l_b,u_b]$ for ring and component $b$. Put $s_b=(u_b-l_b)/2$.

A model predicts a different variance at each star's position. Average those **variances** in a ring, then take the square root to get the reference prediction $t_b$. At fixed shape the speed scale $A$ grows as the square root of stellar mass. Minimising the weighted squared residuals gives

$$
Q(A)=\sum_b\frac{(\widehat\sigma_b-A t_b)^2}{s_b^2},
\qquad
\widehat A=\frac{\sum_b\widehat\sigma_b t_b/s_b^2}{\sum_b t_b^2/s_b^2}.
$$

The second formula follows by setting $dQ/dA=0$. The fitted mass is $\widehat A^2$ times the reference mass. A difference of two error bars contributes four to $Q$. A lower score wins on the same measurements. This score alone supplies no discovery threshold.

## Run it again

From this folder, in the project's existing Python environment:

```powershell
$env:OPENBLAS_NUM_THREADS="1"
python test_individual.py
python compare_rings.py
python individual_fit.py --power 8 --seed 179
python refine.py
python individual_fit.py --power 9 --seed 657 --shortlist shortlist.csv --out refined
python individual_fit.py --power 10 --seed 1291 --shortlist shortlist.csv --out confirmed
python report.py
python check_winners.py
python shared_gravity.py
python individual_fit.py --power 9 --seed 657 --shortlist shared_shortlist.csv --out shared
python shared_gravity.py --report
python check_shared.py
```

The first search uses 256 integration points per star and 1,904 candidate models. Interpolation proposes additional stellar masses, orbital shapes and intermediate mass fractions. The new candidates are evaluated directly.

Two independently randomised repeats use 512 and 1,024 points per star. A final check evaluates the leading candidates with 4,096 points, a finer energy grid and direct evaluation of the distribution function. Sampling resolution is finite, as is the search over gravity models.

[compare_rings.py](compare_rings.py) repeats the original velocity-spread comparison with exactly the same brightness and membership cuts. Its score is a sum of squared deviations of the ring measurements. Its numerical values cannot be compared directly to the individual-star log probabilities. Compare the preferred models and their mass fractions within each method.

The follow-up in [shared_gravity.py](shared_gravity.py) forces both samples to feel one gravity field and have the same total stellar mass. The two groups may have different orbital shapes. Their assumed stellar density profiles still have the same shape. This is a check on what happens when the samples must agree on gravity, rather than a complete model of two different stellar populations. See [FINDINGS.md](FINDINGS.md) for the numerical conclusions.
