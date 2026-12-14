# What the individual Gaia motions tell us about NGC 3201

**Fitting the same Gaia stars individually preserves the disagreement seen in the ring fits.** Fainter stars favour a central mass in our model. Brighter stars favour extra gravity farther out. There is one gravitational field in the cluster, so the disagreement is a reason to question how well the model describes the two populations. These results do not establish a black hole or a dark halo.

## Compare the methods on identical stars

The main sample uses a catalogue membership probability of at least 90%. Bright means Gaia G ≤ 18. A star occurs in only one of the two groups. The ring fit measures how widely the velocities are spread in each ring around the centre. The individual fit scores each measured velocity at that star’s own projected radius. Each row below compares gravity models fitted to the same set of stars.

| Group | Stars | With usable line-of-sight velocities | Individual velocities | Velocities grouped in rings |
|---|---:|---:|---|---|
| Bright | 3,384 | 494 | Best central point mass zero. A broad halo supplies about 30% of the gravity at 5 stellar scale radii. | Same two preferences, including the 30% halo fraction. |
| Faint | 9,047 | 0 | Best central point mass about 6,000 solar masses. The halo gives no improvement. | About 8,500 solar masses at the centre. The halo gives no improvement. |

Here 5 stellar scale radii is about 26 pc, or 18.75 arcmin on the sky at the adopted distance. The halo percentage describes its share of the gravitational acceleration **at that radius**. It is not a percentage of the cluster’s total mass.

The faint catalogue stops at 12 arcmin. The bright catalogue reaches 21 arcmin. Only 6 bright and 16 faint stars lie within 10 arcseconds of the centre. A preferred point mass of zero is a best fit on this grid, with no upper limit implied.

### Why the scores have different units

For rings, $Q=\sum_b[(\widehat\sigma_b-\sigma_{b,\rm model})/s_b]^2$ adds squared differences in units of the measurement uncertainty $s_b$. The index $b$ runs over rings and motion components. Smaller values fit better. Individual-star fits compare the full velocity densities, so they can distinguish two models that predict equal spreads but different numbers of fast stars.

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

## What changes when the samples share one gravity field?

We repeated the individual fit with the same total stellar mass and the same extra gravity for both groups, while each group could have its own mix of radial and sideways orbits. Among the tested central-mass models the shared fit prefers zero. The best broad halo supplies about 10% of the gravity at 5 stellar scale radii.

An independent, finer numerical check increases the combined log likelihood by 5.77 relative to stars alone. Its bright-star contribution is +9.12 and its faint-star contribution is −3.35. This is a compromise between the two groups. The uncertainty in the form of the stellar model is important here, so these scores cannot establish what the extra gravity is made of.

## Which checks matter?

- At 90% membership, the independent calculation with 4,096 integration points per star gives a gain of 17.25 in log likelihood for the faint sample’s central mass over its best stars-only fit. Stars within 0.8 arcmin contribute 14.66 of that gain. No individual star contributes more than 2.46. The bright sample gains 24.47 for a halo, with positive contributions in each of the five radial ranges tested. A gain means that the affected stars’ measured motions are collectively more probable in that model. It is not a detection significance.
- The split persists at 50%, 90% and 99% minimum membership probability. Those cuts retain 3,396, 3,384 and 3,354 bright stars respectively, and 9,096, 9,047 and 8,957 faint stars. The motion of a star helped determine its catalogue membership. The threshold check cannot recover stars rejected during that process.
- Allowing either 0.5% or 5% of the velocities to come from a very broad distribution, instead of the usual 2%, preserves the main preferences among the shortlisted models. Restricting the bright sample to the same 12 arcmin reached by the faint sample also preserves its preference for a halo.
- The calculation reproduces a velocity distribution with a known formula, agrees with an independent implementation that includes correlated errors and missing velocities, and recovers an input stellar mass of 160,000 solar masses in a simulated sample. These checks test the numerical method. Stars with different brightness could still have different density profiles, binary populations or error distributions in the real cluster. We used one stellar density prescription for both groups.

## What this says about the paper

[Vitral et al. (2022)](https://arxiv.org/abs/2202.01599) studied **NGC 3201** using 6,358 Hubble proper motions and 1,064 Gaia EDR3 proper motions. Hubble provides measurements in the crowded centre. Their Section 5.2.1 finds only marginal evidence for extra central mass from the observed-data fit alone. The difference in their model-selection score between one point mass and a compact group of remnants is just 1.88, too small to tell them apart. Their synthetic observations and cluster-evolution simulations give the additional reason to favour a group of stellar-mass black holes. Table 2’s 108 black holes are in their model of the cluster. They were not counted in the sky.

The paper compares fits with a corrected Akaike information criterion. If $k$ parameters are fitted to $n$ observations, its usual form is

$$
\mathrm{AICc}=2k-2\ell_{\max}+\frac{2k(k+1)}{n-k-1}.
$$

The first and last terms penalise additional parameters. Lower is better when comparing fits to the same observations. The quoted difference belongs to the paper's fits. Our log likelihood gains above have no such penalty.

The most useful picture is [Figure 4 on page 12](https://arxiv.org/pdf/2202.01599v2#page=12). The authors made artificial catalogues with a known central mass distribution and analysed them just like the real catalogue. A compact group reproduced the preferred size in the real data better than a single black hole did. [Figure 7](https://arxiv.org/pdf/2202.01599v2#page=16) then compares the inferred mass and size with their cluster-evolution simulations.

Our halo has a scale of about 21 pc. Their compact group has a fitted projected half-mass radius around 0.15 pc (Table A1). This early grid omitted the compact group. The later Hubble analysis tested it separately. Our bright-star halo and faint-star point mass cannot confirm or rule out the paper’s proposed explanation.

See [the mass comparison plot](mass_preferences.png), [the independent numerical check](verified_winners.json), [the joint-fit check](shared/independent.json) and [the method and repeat commands](README.md).
