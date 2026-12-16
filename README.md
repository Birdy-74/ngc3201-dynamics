# Does NGC 3201 need a central black hole?

**We have no secure detection.** A simple model predicts too little motion near the centre. A model that lets stars of different masses occupy different orbits already predicts about the observed spread. Adding the same black hole then makes the prediction worse. We cannot give a reliable upper limit that applies across models.

**What we can measure more confidently** is how the stellar population changes with radius. The inner field contains about 61 heavier stars for every 100 lighter stars, compared with 31 in the outer fields. Missing faint stars exaggerates the difference. We measured that bias by adding artificial stars to Hubble images.

**Simulated clusters.** We refitted 499 simulated catalogues with the same Hubble and Gaia stars and measurement errors as the joint analysis. With a point mass of 1,176 solar masses inserted, 87 of 100 tests flagged extra gravity. Only 55 flagged it and preferred a point over an extended mass. The real motions still favour zero added mass. [See the experiment](#what-changes-when-we-refit-the-whole-cluster).

**Gaia selection.** Of 160 likely members with a brighter neighbour closer than 0.5″, 120 have a Gaia match but only one enters our final motion sample. Sections 3 and 6 show where these stars disappear and how the losses affect the black-hole test.

**Reading guide.** Sections 1–3 explain the measurements. Section 4 derives the scores. Sections 5–7 use them to test the black hole and explain the remaining uncertainty. The figures and worked examples are all on this page.

| Symbol | Meaning |
|---|---|
| $R$, $r$ | Distance from the centre on the sky and in three dimensions |
| $M_\star$, $M_\bullet$ | Total stellar mass including remnants, and mass of a possible central black hole |
| $\sigma$, $e_i$ | Physical velocity spread and the measurement error for star $i$ |
| $Q$, $\ell$ | Ring mismatch, where smaller wins, and log likelihood, where larger wins |

## 1. What do the telescopes measure?

NGC 3201 is a globular cluster, a collection of stars held together by their mutual gravity. A star's motion tells us about the mass pulling on it. A heavy object near the centre could make nearby stars move faster. We see only a snapshot of each orbit, so we compare the **spread of velocities** among many stars.

A proper motion is the change in a star's direction on the sky, measured here in milliarcseconds per year (mas/yr). One arcsecond is 1,000 milliarcseconds. A spectrum can also give the velocity towards or away from us. These are three different components.

Let $D$ be the distance in kiloparsecs (kpc) and $\mu$ one component of proper motion after removing the cluster's bulk motion. At 1 kpc, 1 mas corresponds to one astronomical unit. Travelling that distance in a year means 4.74047 km/s. Hence

$$
v_{\rm sky}=4.74047\,D\,\mu\quad\text{km/s}.
$$

For example, at the comparison distance of 4.74 kpc, a spread of 0.183 mas/yr gives $4.74047\times4.74\times0.183=4.11$ km/s. The **radial motion on the sky** points along the line from the apparent centre to the star. The **line-of-sight velocity** points along our viewing direction.

| Sample | What entered the calculation | Why use it? |
|---|---|---|
| Gaia motions | 12,431 candidates, including 494 with usable spectra | Large area and the motion of the cluster as a whole |
| Hubble motions | 3,232 candidates inside 90 arcseconds, selected independently of Gaia membership | More measurements in the crowded centre |
| Deeper Hubble images | Light in two filters, including stars too faint for our motion samples | Estimate masses and count stars missed by the surveys |

These samples overlap. Adding their sizes would double-count some stars. We use the intersection to compare instruments. In a joint motion fit we use Hubble inside 90 arcseconds and Gaia outside.

### Why the first result was puzzling

In the original Gaia fit, a central mass improved the agreement with the full sample. When we used only bright stars, the improvement vanished. To check whether the stars really move differently we compared **the same stars** in both instruments, between 24 and 48 arcseconds from the centre.

| Matched stars | Gaia spread | Hubble spread |
|---|---:|---:|
| 101 bright stars | 3.98 km/s | 3.96 km/s |
| 205 faint stars | 6.00 km/s | 4.00 km/s |

The faint-minus-bright gap is $6.00-3.98=2.02$ km/s with Gaia and $4.00-3.96=0.04$ km/s with Hubble. Changing the telescope leaves the gravity unchanged. Measurement errors or selection therefore need to be investigated before attributing the Gaia gap to gravity. This comparison alone cannot tell us how much error belongs to each instrument.

![Radial motion spread for the same stars measured by Gaia and Hubble](https://raw.githubusercontent.com/Birdy-74/ngc3201-dynamics/multimass-selection/multimass/same_star_motions.png)

## 2. How do we estimate the mass of a star?

A very bright star can be an evolved giant or two unresolved stars. We use **colour as well as brightness**. With Hubble the brightness variable is the magnitude in the F606W filter. The colour is the difference between magnitudes in two filters,

$$
c=m_{606}-m_{814}.
$$

Smaller magnitudes mean more light. Dust makes a star look fainter and redder. We estimate local differences in dust absorption from neighbouring stars. On stars held out of this local correction, the typical colour scatter falls from about 0.015 to 0.009 magnitudes.

An **isochrone** is a prediction of the brightness and colour of stars of different masses at one age. Our reference model uses an age of 11 billion years and a distance of 4.8 kpc. This photometric distance and the 4.74 kpc used for the motion comparison are separate assumptions. We vary the distance to check sensitivity.

For a measured brightness and colour $\mathbf d$, compare each possible star or pair $j$ with prediction $\mathbf d_j$. The matrix $C$ describes our adopted uncertainty in the two measurements, including their correlation. A larger mismatch in a well-measured direction costs more.

$$
\chi_j^2=(\mathbf d-\mathbf d_j)^T C^{-1}(\mathbf d-\mathbf d_j),
\qquad
w_j=\frac{\pi_j e^{-\chi_j^2/2}}{\sum_k\pi_k e^{-\chi_k^2/2}}.
$$

Here $\pi_j$ is the relative weight before seeing this star's light. It accounts for the assumed distribution of birth masses and the chance of an unresolved companion, initially 8%. We use the same starting weights at every radius. The estimated current mass is $\widehat m=\sum_j w_j m_j$. For example, weights 0.7 and 0.3 on 0.75 and 0.70 solar masses give 0.735 solar masses. This calculation assumes cluster membership.

| Group | Earlier assigned mass | Median estimated primary mass | Usable estimates |
|---|---:|---:|---:|
| Hubble bright | 0.80 | 0.812 | 744 of 794 |
| Hubble faint | 0.65 | 0.748 | 2,426 of 2,438 |
| Gaia bright | 0.80 | 0.811 | 3,234 of 3,384 |
| Gaia faint | 0.65 | 0.742 | 8,131 of 9,047 |

All masses are in solar masses, written $M_\odot$. Bright means magnitude 18 or lower in the instrument's own band. The primary is the main star in a possible pair. The total system mass includes the companion. The difference matters for dynamics.

![Hubble colour and magnitude with the estimated mass ranges of the motion samples](https://raw.githubusercontent.com/Birdy-74/ngc3201-dynamics/multimass-selection/multimass/photometry/mass_scale.png)

**Why this matters.** As an illustration, if each group had the same mean kinetic energy per star at the same location, then $m_b\sigma_b^2=m_f\sigma_f^2$. Here $b$ and $f$ denote bright and faint, and $\sigma$ is the spread in one velocity component for isotropic motions. The predicted ratio would change from $\sqrt{0.80/0.65}=1.11$ to $\sqrt{0.812/0.748}=1.04$. Real clusters can share energy only partly. This example explains the direction of the effect.

## 3. Are heavier stars more concentrated?

This question needs deeper images. Both motion samples miss many low-mass stars. We compare two ranges on the main sequence, where stars still burn hydrogen in their cores. The lighter group spans 0.367–0.540 solar masses and the heavier group 0.666–0.783. These intervals differ from the bright and faint motion groups.

For a ring with inner and outer radii $R_1,R_2$, let $f_{\rm sky}$ be the fraction covered by the detector. For a group with corrected count $N$, the number per unit area is

$$
A=f_{\rm sky}\pi(R_2^2-R_1^2),\qquad \Sigma=N/A.
$$

A dense centre will have more stars of both types. **Mass segregation** means that the mix changes with radius. Within the same footprint, area cancels in the ratio. We measure

$$
H=\frac{N_{\rm heavy}}{N_{\rm light}},
\qquad C_{\rm radial}=\frac{H_{\rm inner}}{H_{\rm outer}}.
$$

A contrast of one means the mix is unchanged. In the published Hubble counts, already corrected for missed detections, the ratio inside 90 arcseconds is $3300/5444\simeq0.606$. The two outer fields between 220 and 500 arcseconds give 0.306. Their contrast is $0.606/0.306\simeq1.98$.

![Measured surface densities and heavy-to-light count ratios in the observed Hubble fields](https://raw.githubusercontent.com/Birdy-74/ngc3201-dynamics/multimass-selection/multimass/photometry/profiles.png)

The grey band has no measurements. The two outer fields cover only about 13–14% of their rings. The broad trend is clear in the observed fields. We cannot infer how smoothly it continues through the gap.

### Could crowding produce the same trend?

A bright neighbour can hide a faint star. We added 275,000 artificial sources to the central Hubble images, one at a time, and tried to recover them. Inside six arcseconds we recovered about 60% of lighter and 81% of heavier single-star trials. Between 60 and 90 arcseconds the fractions were 83% and 93%.

If a star can only be missed, dividing 60 observed stars by a recovery fraction of 0.60 gives an estimate of 100. In practice a blend can also make a star look brighter. We record where the star ends up,

$$
M_{ij}=\frac{\text{number planted in brightness bin }j\text{ and measured in }i}
{\text{number planted in }j},\qquad
\mathbb E[y_i]=\sum_j M_{ij}x_j.
$$

Here $x_j$ is the unknown true count and $y_i$ the observed count. We fit nonnegative counts whose predictions agree with the observed ones under Poisson counting noise. We then combine the brightness bins into mass groups.

| Inner 0–40″ compared with outer 40–90″ | Heavy per 100 light inside | Heavy per 100 light outside | Contrast |
|---|---:|---:|---:|
| Our images before correction | 90.0 | 72.9 | 1.235 |
| Our images after correction | 74.0 | 64.6 | 1.146 |
| Published counts | 66.9 | 58.6 | 1.142 |

**Worked example.** The apparent excess is $100(C_{\rm radial}-1)$ percent. It falls from 23.5% to 14.6%. This comparison covers only the central field. The factor of 1.98 above compares that field with much more distant stars.

![Recovery of artificial stars and the effect on the observed ratios](https://raw.githubusercontent.com/Birdy-74/ngc3201-dynamics/multimass-selection/multimass/photometry/recovery.png)

Three checks determine how much weight to give the result.

- **Known answer.** We used half the single-star injections to calibrate the correction. In the remaining half we set the true contrast to 1.000. We measured 1.104 before correction and 0.993 afterwards.
- **Random uncertainty.** Repeating the observed counts and the recovery outcomes 2,000 times gave a middle 95% range of 1.013–1.291. A weak central trend remains plausible. This range omits errors common to all the images.
- **Absolute counts.** Our totals inside 90″ are 12–20% lower than the published counts. The fractions of each mass group in the four common rings agree within 1.1 percentage points. We trust the radial shapes more than the totals. The two analyses share sky and may share exposures.

### Which stars survive the Gaia cuts?

The artificial stars above test how we count stars on Hubble images. To measure Gaia's recovery, we start with **real stars that Hubble already sees**. Inside 90″, 3,070 stars meet our optical quality cuts, have estimated Gaia magnitudes $13\leq G<19.5$ and have Hubble membership probabilities of at least 90%. This is the reference population for the next test. It can itself miss crowded or unusually fast stars.

| Requirements added in order | All 3,070 | Faint stars inside 24″ |
|---|---:|---:|
| Hubble reference | 3,070 | 313 |
| Matching Gaia DR4 entry at any brightness | 2,888 | 274 |
| Same match in our field with measured $G\leq19.5$ | 2,860 | 269 |
| Two usable proper motions and acceptable errors | 1,619 | 114 |
| Unique match to an older membership estimate | 1,383 | 92 |
| Membership probability at least 90% | 1,274 | 81 |

For the last column, faint means $18\leq G<19.5$ as estimated from Hubble. **Gaia lists 87.5% of these stars, yet only 25.9% enter the fit.** The biggest single loss is the 155 stars that fail the motion-quality requirements. We require a valid error correlation, errors below 0.20 mas/yr in each direction and RUWE below 1.4. RUWE measures how well a simple model of the star's motion fits Gaia's measurements.

We count every star against the original reference. Equivalently, multiply the chances of passing each successive step among those still eligible,

$$
P(\mathrm{final})=\frac{274}{313}\frac{269}{274}
\frac{114}{269}\frac{92}{114}\frac{81}{92}=\frac{81}{313}.
$$

**The distance to a brighter neighbour matters.** Of 160 likely members with a brighter Hubble neighbour within 0.5″, 120 have a Gaia match, 39 pass the motion-quality cuts and only **one** has a usable membership link. That star passes the final cut. With no brighter neighbour within 2″, 769 of 1,490 enter the fit. These raw groups also differ in brightness and location.

![Gaia recovery of close pairs and losses through the motion and membership cuts](https://raw.githubusercontent.com/Birdy-74/ngc3201-dynamics/multimass-selection/multimass/black_hole/selection/recovery.png)

**Left.** We check whether Gaia lists the fainter star when the brighter one already has a match, using the wider Hubble optical sample. Between 0.2″ and 0.3″ the [published pair model](https://arxiv.org/pdf/2612.17811#page=3) predicts 86% on average. We find 17 of 31, or 55%. Most of our neighbours are much fainter than the study's primary stars. The blue intervals show counting uncertainty.

**Right.** Each bar uses all Hubble reference members in that separation range as its denominator. Green includes every cut. Here 0.5″ measures the separation of **two stars**. The 0.12″ matching tolerance measures how closely the two telescopes must agree on the position of **one star**.

We fitted the chance of passing each step using brightness, radius and nearby stars. To check predictions, we divided the field into five sectors, fitted on four and predicted the fifth in turn. The first smooth model expected about five membership links among the 39 qualifying close neighbours. Allowing the probability to change more sharply with separation brought that prediction down to about two. We chose this refinement after inspecting the discrepancies. An independent field would give a stronger test.

## 4. How does gravity predict the motions?

Let $R$ be the projected distance from the centre and $z$ the unseen depth. The actual distance is $r=\sqrt{R^2+z^2}$. In a spherical model the inward acceleration has magnitude

$$
g(r)=\frac{G\,M(<r)}{r^2},\qquad
M(<r)=M_\bullet+\sum_j4\pi\int_0^r \rho_j(s)s^2\,ds.
$$

Here $G$ is Newton's constant, $M_\bullet$ a possible point mass and $\rho_j$ the mass density of stellar group $j$, including any distributed remnants. A point mass contributes its entire mass even at very small $r$. An extended component contributes only what lies inside $r$.

Different groups share this gravity but can have different orbits. A **distribution function** $f_j(\mathbf r,\mathbf v)$ tells us how much of group $j$ occupies a small region of position and velocity. Adding over velocities gives $\rho_j=\int f_j\,d^3v$. In the four-group model the velocity scales obey

$$
\frac{s_j}{s_k}=\left(\frac{m_j}{m_k}\right)^{-\delta}.
$$

With $\delta=0$ the scales are equal. With $\delta=1/2$ the scale varies as the inverse square root of mass. The measured spread also depends on radius and orbit directions. In the first four-group fit the best tested value was 0.5, but 0.4 and 0.65 fitted nearly as well.

### First method · compare rings

The **dispersion** $\sigma$ measures the spread of one component of velocity around its mean. If independent measurement error has standard deviation $e_i$, the observed variance is $\sigma^2+e_i^2$. We estimate the intrinsic spread in each ring, allowing a small fraction of outliers. Then we score the model,

$$
Q=\sum_b\left(\frac{\widehat\sigma_b-\sigma_{b,\rm model}}{s_b}\right)^2,
\qquad s_b=\frac{u_b-l_b}{2}.
$$

Here $b$ identifies a ring and motion component. The endpoints $l_b,u_b$ give the approximate 68% interval for the measured dispersion. This $s_b$ is an uncertainty on a measurement. A discrepancy of 0.6 km/s with uncertainty 0.3 contributes $(0.6/0.3)^2=4$.

**Smaller is better for the same measurements.** For all selected Gaia stars, the original stars-only model scored 106.0 and the best central-mass model scored 85.6. For the bright sample both scored 78.3. The improvement within the bright sample is zero. The two samples have different data, so subtracting their scores would be misleading.

### Second method · fit one star at a time

Instead of compressing a ring into one number, ask how well a model predicts the motion of a star already observed at $R_i$. Write $\mathbf y_i$ for its measurements, $P_i$ for the projection into the measured directions and units, and $E_i$ for the measurement-error covariance. With the mean motion removed, the member density is

$$
p_i=\frac{\displaystyle\int dz\int d^3v\ f_j(\mathbf r,\mathbf v)
\,\mathcal N(\mathbf y_i\mid P_i\mathbf v,E_i)}
{\displaystyle\int dz\int d^3v\ f_j(\mathbf r,\mathbf v)}.
$$

The numerator adds all the hidden depths and velocities compatible with the observation. The Gaussian $\mathcal N$ gives greater weight to predictions near the measurement. For the two proper motions with uncertainties $e_E,e_N$ and correlation coefficient $c_i$, put $\mathbf d=\mathbf y_i-P_i\mathbf v$. Then

$$
E_i=\begin{pmatrix}e_E^2&c_i e_E e_N\\c_i e_E e_N&e_N^2\end{pmatrix},
\qquad
\mathcal N=\frac{\exp(-\mathbf d^T E_i^{-1}\mathbf d/2)}{2\pi\sqrt{\det E_i}}.
$$

The off-diagonal terms allow an eastward measurement error to be associated with a northward one. When a spectrum is missing we retain all possible line-of-sight velocities. The denominator is the projected density at that position. Dividing by it makes the integral over all measured motions equal to one.

This division is why the motion fit cannot tell us how many faint stars are missing. It also requires care when a membership cut removes stars according to their speed. In the outermost Gaia ring the fitted sky-radial spread changed from 2.27 to 2.32 km/s on removing the published membership cut in a field-contamination analysis.

The first individual Gaia analysis allowed 2% of observations to follow a broad velocity distribution. For independent measurements, multiplying the individual densities is equivalent to adding their natural logarithms,

$$
L=\prod_i(0.98p_i+0.02p_{{\rm broad},i}),\qquad
\ell=\ln L=\sum_i\ln(0.98p_i+0.02p_{{\rm broad},i}).
$$

**Larger log likelihood is better for the same stars.** A density at a measured velocity is different from a star's probability of membership. In separate fits, faint stars preferred a central object of about 6,000 solar masses while bright stars preferred zero. When the two groups had to share gravity, the best tested point mass was zero. This motivated testing the stellar model itself.

## 5. What did the central stars predict?

We fitted the ordinary mass scale and measurement parameters on 2,860 Hubble stars between 24 and 90 arcseconds. We reserved the 372 stars inside 24 arcseconds for checking the predictions. Each stellar model was tested with and without the same proposed extra mass, keeping its projected stellar half-mass radius fixed.

![Measured motion spreads in the centre against predictions with and without a point mass](https://raw.githubusercontent.com/Birdy-74/ngc3201-dynamics/multimass-selection/multimass/black_hole/nested/motion.png)

Read the innermost points first. For the 32 stars inside six arcseconds, the measured spread was 0.183 mas/yr. The smooth one-population model predicted 0.166. Adding 1,144 solar masses raised it to 0.199. The four-population model already predicted 0.189. The same addition raised it to 0.243.

The curves summarise the models. The score uses individual motions of **all 372** reserved stars. We report twice the difference of their log likelihoods,

$$
D_{\rm loss}=2(\ell_{\rm without}-\ell_{\rm with}).
$$

Positive values favour leaving out the extra mass. For the four-population point-mass test the actual log likelihoods give

$$
2[-2171.6583-(-2183.4419)]=23.57.
$$

| Proposed extra mass | One smooth stellar population | Four populations responding to gravity |
|---|---:|---:|
| Point mass of 1,144 solar masses | −1.56 | +23.57 |
| Extended 1,217 solar masses, scale 0.153 pc | −3.59 | +10.78 |

We resampled the same 372 stars in pairs of predictions, keeping the outer fit fixed. For the point mass, the middle 95% of 5,000 repeats spanned −12.66 to +8.38 in the smooth model and +11.09 to +35.89 in the four-group model. The first range includes both signs. The second consistently favours leaving out this particular mass.

The models also differ in orbital directions and their central stellar profiles. We cannot attribute the difference solely to segregation. There is a physical reason to favour the responsive model. Close to a point mass, a spherical equilibrium with equal velocity dispersions in all directions and an isotropic distribution function requires a sufficiently steep increase in stellar density. The smooth model extrapolates to a much shallower centre. We use it as a comparison over the observed radii.

### Why the inner density matters

Let $\Psi$ be the positive binding potential and $\mathcal E=\Psi-v^2/2$ the binding energy per unit mass. For an isotropic distribution that depends only on energy, integrating over velocity directions gives $4\pi v^2\,dv$. Changing variables from speed to energy gives

$$
\frac{\rho(\Psi)}{\sqrt{\Psi}}=4\pi\sqrt{2}
\int_0^\Psi f(\mathcal E)\sqrt{1-\mathcal E/\Psi}\,d\mathcal E.
$$

For a nonnegative distribution $f$, increasing $\Psi$ increases the available energy range and the square-root factor at each fixed energy. The right side cannot fall. Near a point mass, $\Psi\simeq GM_\bullet/r$, so $\rho$ must rise at least as fast as $r^{-1/2}$ towards the centre. The smooth comparison model extrapolates to about $r^{-0.01}$. This argument applies to the assumed isotropic model at very small radii. It does not establish which central object the data contain.

## 6. How much uncertainty remains?

**Could a real black hole escape detection?** In one experiment we generated simulated stars at the actual Gaia positions with known input masses. At each trial fraction $q=M_\bullet/M_\star$ we maximised the log likelihood over the other tested parameters. Denote this best value by $\ell_{\rm prof}(q)$. The loss relative to the best fraction is

$$
T(q)=2\left[\max_{q'}\ell_{\rm prof}(q')-\ell_{\rm prof}(q)\right].
$$

This loss is always nonnegative. We used simulations to decide how large a loss would be unusual if $q$ were true. We called a detection only when zero was excluded. Under the stated central Gaia simulation, 9 of 300 clusters with no hole triggered a detection. With a real 907-solar-mass hole, only 80 of 300 did. A missed detection is compatible with a substantial central mass.

**Why can very different models fit?** For angular half-mass radius $\theta_h$ in radians, $r_h\simeq D\theta_h$ in consistent length units. The velocity scale $v_0$ inferred from proper motions grows with distance too. In the model units,

$$
M_\star=\frac{v_0^2r_h}{G}\ \propto\ D^3
$$

at fixed angular motion, angular size and model shape. A 10% increase in distance alone would imply a mass factor of $1.1^3=1.331$. Spectra help because their measured speeds do not require a distance conversion.

For a first approximation near the maximum, write the fitted parameter vector as $\hat{\mathbf u}$ and the matrix of local curvature as $I$. The loss near that point is approximately

$$
2[\ell(\hat{\mathbf u})-\ell(\mathbf u)]
\simeq(\mathbf u-\hat{\mathbf u})^TI(\mathbf u-\hat{\mathbf u}).
$$

Restricting the right side to at most 15.51 gives a nominal joint 95% ellipsoid for eight regular parameters in the early fixed-shape fit. The long directions describe combinations of parameters that can change together at little cost. The real likelihood departs from this approximation. A black-hole mass also has a boundary at zero.

### How we tested whole models

We fitted a comparison model on 6,215 Gaia stars. On the other 6,216 we calculated $T_{\rm check}=\ell_{\rm comparison}-\ell_{\rm candidate}$ using the predicted spreads. A large positive difference counts against the candidate. We then simulated 199 catalogues under that candidate for each of two assumptions about contamination. With $k$ simulations giving a difference at least as large as the measured one,

$$
p=\frac{1+k}{200}.
$$

We retained the model if either assumption gave $p>0.05$. For example, $k=12$ yields $13/200=0.065$. This is a check of how unusual the result would be under the candidate. It gives no probability that the candidate is true.

In one set, 15 of 17 examples survived, including a zero-mass model and one with 2,287 solar masses at the centre. These are examples that passed a particular prediction test. The largest example is **not a measured upper limit**.

### Could the sample hide a black hole?

A fast-moving star can carry evidence of a central mass. If the membership procedure rejects fast stars more often, that evidence becomes harder to see. We tested this on the **1,274 stars shared by the two selections** above. This smaller sample has 19 line-of-sight velocities. The earlier central Gaia analysis used 1,533 stars because it did not require a Hubble reference match.

We found that stars with faster **Gaia-measured** motions were less likely to survive. We could also measure the speed with Hubble for 1,509 of the 1,619 stars with usable Gaia motions. On those same stars, the relationship was weaker and uncertain with Hubble speeds. Measurement problems can make a star appear fast and make a match unreliable. We cannot infer that the missing stars really move faster.

For the simulations we kept the 3,070 Hubble positions and their neighbours fixed. We drew a new depth and velocity for each star, added correlated measurement errors and applied the five cuts. Each simulated cluster went through two versions of the last two steps, one with and one without a dependence on measured speed. The two versions shared the same stars, errors and random draws.

| Central mass inserted | Speed omitted | Speed included |
|---|---:|---:|
| Zero, so any detection is false | 21/500 | 20/500 |
| 907 solar masses | 166/500 | 162/500 |
| 1,815 solar masses | 436/500 | 425/500 |

Each column uses its own detection threshold calibrated on another 1,000 simulations with zero central mass. This gives both tests the same target false-alarm rate of 5%. Counting the paired versions gives 5,000 fits. **The test missed about two thirds of the 907-solar-mass holes** when speed affected selection.

What if we keep the decision rule fixed? At the speed-dependent threshold, detections of the 907-solar-mass hole fell from 194 to 162. False alarms also fell, from 29 to 20. This explains why the difference is smaller after recalibrating each threshold.

![Paired simulations and the central mass fit with and without correcting for motion selection](https://raw.githubusercontent.com/Birdy-74/ngc3201-dynamics/multimass-selection/multimass/black_hole/selection/mass_test.png)

**Real stars.** The test statistic is $T=2[\ell_{\rm best}-\ell(0)]$, where the same fitting procedure is used on real and simulated stars. We obtained $T=0.616$. Of the 1,000 zero-hole simulations with speed-dependent selection, 144 scored at least as high. The simulated tail probability is $(144+1)/(1000+1)=0.145$. **The data do not establish a detection.** This probability describes results under one zero-hole model.

**A separate check.** We also corrected the velocity likelihood explicitly for preferential loss of fast measurements. The best tested ratio $M_\bullet/M_\star$ stayed at 0.5%. The corresponding mass moved from 574 to 604 solar masses as the fitted stellar mass changed. Zero remained close in score. The two curves on the right show how little this changed the preference. The simulated threshold above applies only to the original statistic.

These simulations test our survey procedure on one arrangement of stars and one family of cluster models. They use the earlier bright and faint mass assignments. They cannot recover Hubble's missing stars, determine whether an unseen central mass is compact or extended, or set a general upper limit.

### What changes when we refit the whole cluster?

**The combined Hubble and Gaia measurements still favour zero extra central mass.** In simulations, the same test often detected extra gravity but confused a point mass with a compact distribution of matter. That distinction matters when interpreting a possible black hole.

We use the 3,232 Hubble stars inside 90″ and 10,880 Gaia stars outside, including 427 with spectra. Each star enters once. We keep the observed sky positions, errors and availability of spectra. We draw new depths and velocities for cluster members, add measurement errors and include occasional unrelated or badly measured stars. This tests what we can learn from the stars we actually have. The five Gaia cuts in the earlier Gaia-only experiment apply to a different sample.

**First, update the stellar masses.** Among these stars the median estimated primary mass is 0.742 solar masses for the faint group and 0.811 for the bright group. The earlier model used 0.65 and 0.80. We rebuilt the equilibrium so each group's density, velocity distribution and contribution to gravity could respond. We kept the four groups' total mass shares fixed. The radial star counts remain an independent check.

**Then fit each simulated catalogue as we fit the real one.** Each candidate gets a fresh estimate of the cluster mass, size, distance, motion, extra Gaia scatter and contamination. We fix the centre. We first fit the predicted velocity spreads, then score the full distribution of velocities at those parameters. The second score also tests how many unusually fast stars the model predicts. We keep the fitted parameters from the first step when calculating it.

Let $q=M_{\rm central}/M_\star$ be the ratio of added mass to ordinary stellar mass including remnants, and let $\ell$ be the summed log likelihood of the motions. For a particular candidate the penalty is $D=2[\ell(0)-\ell(q)]$. A positive penalty means that zero fits better. Here are the results for $q=0.005$ using the full distributions on the real stars. The fitted stellar mass can vary, so fixing the ratio still allows the added mass in solar units to change.

| Mass assigned to each group | Point mass penalty | Extended mass penalty |
|---|---:|---:|
| Earlier assignments | 32.96 | 21.63 |
| Updated primary masses | 23.31 | 16.92 |
| Include possible companions in the mass | 18.60 | 13.83 |

Changing the assigned masses weakens the preference for zero. All three choices still favour zero across the tested grid. Under the updated zero model, the estimated ordinary mass including remnants is 235,236 solar masses and the fitted distance is 5.02 kpc. For the two updated alternatives at 0.5%, the refitted masses are 1,205 and 1,201 solar masses, respectively. The extended model has a scale radius of 0.257 pc.

![Real-star fit penalties and the number of simulated clusters flagged for extra central mass](https://raw.githubusercontent.com/Birdy-74/ngc3201-dynamics/multimass-selection/multimass/black_hole/nested/joint_mock/joint.png)

**How to read the right panel.** We gave the test three choices. One has zero added mass. The other two contain $0.005\times235{,}236\simeq1{,}176$ solar masses, either in a point or spread over a Plummer scale of 0.237 pc. Here we set the mass using the same starting cluster for every simulation. We used 199 simulations with no added mass to set a threshold targeting 5% false alarms. A flag means that at least one of the two alternatives beat zero by more than this threshold. We then tested 100 fresh catalogues in each row.

| What we put in | No flag | Flag, point preferred | Flag, extended preferred |
|---|---:|---:|---:|
| No extra mass | 95 | 0 | 5 |
| Point mass | 13 | 55 | 32 |
| Extended mass | 38 | 20 | 42 |

**Of the 100 point-mass simulations, 87 raised a flag and only 55 favoured the correct shape.** Conversely, 20 of the 100 extended-mass simulations produced a flag favouring a point. The shape preferences were often small. In 63 of the 100 point-mass simulations the two alternatives were less than one log likelihood unit apart. These counts do not establish that any individual shape identification is secure.

For the same three choices, using only velocity spreads flagged 69 point-mass and 53 extended-mass simulations. The full distribution raised those counts to 87 and 62. We also searched 11 models using the faster score. With a point inserted, the middle 68% of best-fitting central masses ran from 620 to 1,865 solar masses. This range describes the scatter in simulated answers. It cannot serve as a confidence interval for NGC 3201.

**Two additional checks.** We also redrew the Hubble measurements, fitted the 2,860 stars at 24–90″ and predicted the 372 inside 24″. The Hubble test favoured zero on the real stars and flagged 50 of 100 simulated point masses of about 734 solar masses. The updated Gaia-only test accounted for the preferential loss of fast stars and flagged 18 of 100 simulated point masses of about 907 solar masses. Its small preference for extra mass was common in zero-mass simulations, with a simulated tail probability of 0.165. These tests share stars with the joint analysis and have different physical scales. We do not combine their probabilities.

**Limits.** All 11 real-data models were scored using the full velocity distributions. The repeated full-distribution test covers the three choices above. Its threshold applies only to those choices. The simulations assume one stellar population mix and one centre. They test motion measurements at the observed positions. They cannot tell us how many stars both telescopes missed. A different distribution of remnants, a different centre or a different model for measurement errors could change the answer. We have no model-independent upper limit.

## 7. What follows from the evidence?

1. **The mix of stars changes with radius.** Correcting for crowding reduces the apparent central excess. Our absolute counts still differ from the published counts.
2. **The central mass depends on the assumed stellar distribution.** A fit to a single population can assign missing stellar gravity or extra measurement scatter to a black hole.
3. **The new counts have yet to enter the motion fit.** The next calculation should predict the radial counts and individual motions together. We now measure the separate Gaia selection probabilities among Hubble candidates. A joint fit still needs to account for Hubble omissions, uncertain membership and stars seen by both telescopes.

## Evidence and further reading

This is the original Gaia branch. The later analyses and their source files are on the [research branch](https://github.com/Birdy-74/ngc3201-dynamics/tree/multimass-selection). The sections above give the full argument. These direct sources are for readers who want to check a number or run a calculation.

| Question | Measurement | Calculation |
|---|---|---|
| Can we detect and identify a central mass? | [Simulation outcomes](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/black_hole/nested/joint_mock/recovery.csv) · [Parameter recovery](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/black_hole/nested/joint_mock/recovered_parameters.csv) · [Real scores](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/black_hole/nested/joint_mock/full_observed.csv) | [How we simulated and refitted the stars](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/black_hole/nested/METHODS.md#refitting-simulated-hubble-and-gaia-catalogues) |
| How does Gaia selection affect the central test? | [Five steps](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/black_hole/selection/stages.csv) · [Paired trials](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/black_hole/selection/paired.csv) | [Selection equations and checks](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/black_hole/METHODS.md#how-hubble-stars-enter-the-gaia-sample) |
| Which stars enter the study? | [Gaia selection and matched motions](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/RESULTS.md) | [Four-population model](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/README.md) |
| What masses do their colours suggest? | [Mass estimates](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/photometry/mass_summary.csv) | [Light, dust and binaries](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/photometry/METHODS.md) |
| How much does crowding matter? | [Correction tests](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/photometry/image_contrasts.csv) | [Count recovery](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/photometry/recovery.py) |
| How do the first two fits compare? | [Ring results](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/RESULTS.md) | [Individual stars](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/individual/FINDINGS.md) |
| Why does the central prediction change? | [Exact scores](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/black_hole/nested/published.csv) | [Gravity and projection](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/black_hole/nested/METHODS.md) |
| Which models survive the tests? | [Detection and confidence results](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/black_hole/README.md) | [Simulation design](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/black_hole/METHODS.md) |

[Results by question](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/01-results/README.md) · [Figure gallery](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/02-figures/README.md) · [Data tables](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/03-data/README.md) · [Scripts](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/04-methods/README.md) · [References](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/05-references/README.md)

The count comparison uses [Baumgardt et al.](https://arxiv.org/abs/2303.01636) and the [HUGS images](https://archive.stsci.edu/prepds/hugs/). The central experiment uses [HACKS motions](https://archive.stsci.edu/hlsp/hacks) and physical scales from [Vitral et al., Table A2](https://arxiv.org/pdf/2202.01599#page=22). It is our own comparison at those scales.


<details>
<summary>Technical appendix · Original Gaia experiment, equations and setup</summary>

Start with [first_model.py](first_model.py). It computes two stellar systems with the **same density at every radius**. In one, the velocities have no preferred direction. In the other, stars far from the centre move preferentially along the radius. Run the script and compare the density ratio with the anisotropy in the next column. This is the central idea of the tutor's globular-cluster exercise.

There are two experiments here. In the **mock experiment** we know the correct answer because we generated the stars. In the **observational experiment** we use Gaia DR4 measurements of NGC 3201, the globular cluster illustrated in [the tutor's reference, §9 and Fig. 17](https://arxiv.org/html/2612.03738v1#S9). The two experiments have separate catalogues, fits and plots.

## Running the project

Open this folder in a terminal with Python 3.11 or newer. The numerical dependencies are NumPy, SciPy and Matplotlib. No AGAMA, archive account or internet connection is needed to use the included data.

```powershell
python first_model.py
python check_models.py
python run_mock.py
python fit_observed.py
python check_brightness.py
```

In a fresh environment use `python -m pip install -r requirements.txt`. For repeated model inversions on a multicore machine, setting `$env:OPENBLAS_NUM_THREADS="1"` before starting Python usually helps. All scripts save to folders beside themselves, regardless of the terminal's current directory.

The supplied results are ready to open. See [the findings](RESULTS.md), [mock mass limits](mock_results/mass_experiments.png), [mock anisotropy](mock_results/anisotropy.png), [observed dispersions](observed_results/ngc3201_profiles.png) and [observed surface counts and RV availability](observed_results/ngc3201_selection.png).

## From the book to the code

| Start here | Question it answers |
|---|---|
| [cluster_model.py](cluster_model.py), `Potential` | Given a stellar profile, a central mass and an extended halo, what gravity does a star experience? |
| [cluster_model.py](cluster_model.py), `Distribution._invert_density` | What energy weights reproduce the chosen stellar density at the specified anisotropy? |
| [cluster_model.py](cluster_model.py), `moments`, `projected_variances`, `draw_velocities` | What would the local motions look like, what would we see in projection, and how do we draw an individual star? |
| [mock_gaia.py](mock_gaia.py), `make_catalogue` | What would this collection of stars look like after crowding, measurement noise and incomplete RV coverage? |
| [cluster_likelihood.py](cluster_likelihood.py), `ProjectedLikelihood.per_star` | What probability does a candidate DF assign to one star's measured position and velocities? |
| [run_mock.py](run_mock.py), `main`, `run_branch`, `summarise` | Which models fit one mock, and how is a one-sided upper limit calculated? |
| [download_gaia.py](download_gaia.py) and [prepare_observed.py](prepare_observed.py) | Where do the real stars come from, who is likely to be a member, and how do we subtract the cluster's bulk motion? |
| [fit_observed.py](fit_observed.py), `profiles` and `scan` | How does the measured dispersion change with radius, and does either form of extra gravity improve the fit? |
| [check_brightness.py](check_brightness.py), `experiment` | Can one common stellar population reproduce the bright–faint discrepancy if Gaia observes the same stars' radii with their actual error bars? |

### 1. Construct the equilibrium

Write the positive binding energy as ε = Ψ(r) − v²/2, with Ψ = −Φ and Φ(∞) = 0. The magnitude of angular momentum per unit mass is L = |r × v|. The code implements the Cuddeford–Louis distribution in *Stellar Dynamics for Physicists*, §3.2.5, equations (3.53–3.54),

$$
f(\varepsilon,L)=
\begin{cases}
g(\varepsilon)\left(1+\dfrac{L^2}{2r_a^2\varepsilon}\right)^{-\alpha},&\varepsilon>0,\\
0,&\varepsilon\leq0.
\end{cases}
$$

Positive α suppresses high angular momentum at a given energy. At radius r the requirement is ρ(r) = ∫ f d³v. Once Ψ, α and the anisotropy radius ra are specified, this integral is linear in the unknown function g. The code represents g on energy intervals, solves that linear system, rejects a negative DF and reintegrates it to check the density. This is the inversion in equations (3.59–3.62). Simply changing α while reusing the old g would also change the stellar density. The local measurable anisotropy is β(r) = 1 − σθ²/σr² in spherical symmetry. It approaches α at sufficiently large r in this family.

The baseline uses the book's Plummer example. In internal units G = M★ = b = 1. Here b is the projected stellar half-mass radius for the pure Plummer model. The experiments fix ra = b. There are two separate mass sequences.

* **Central black hole.** A point of mass q M★ changes the inner gravitational field. A fraction 2q/(1+2q) of the stellar mass is assigned to a spherical Dehnen cusp of scale 0.2b and inner slope −7/4. The rest stays in the Plummer envelope. This gives the single-mass Bahcall–Wolf inner slope from §8.2 and g ∝ ε^(1/4) deep in the Keplerian region. The cusp size and its relation to q are model choices. We do not evolve the cluster through stellar encounters. Section 3.1.7 motivates adding a component. Here we add its analytic potential and solve directly for the equilibrium stellar DF in the combined field.
* **Extended dark component.** Stars keep exactly the Plummer density. A dark Plummer halo with scale 4b adds gravity. Its parameter is the fraction of the **total radial gravitational acceleration** supplied by the halo at 3D radius 5b. A value of 0.2 gives one fifth of the gravity at that radius. It does not mean one fifth of the total mass at infinity.

The stellar density supplies its own gravity in both experiments. The dark profile and point mass are specified sources of the total potential. No dark-particle DF is fitted.

### 2. From an equilibrium to a measured star

For the mock, draw r from the enclosed stellar mass, then draw speed and direction from the DF at that r. Projection hides the line-of-sight depth z. Gaia measures two proper motions on the sky and sometimes an RV. We apply magnitude-dependent, correlated proper-motion errors and a lower central detection probability, especially for faint stars. The median PM error curve comes from [ESA's Gaia DR4 astrometry results, Table 4.7](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_results/). The synthetic luminosity function, crowding curve and RV selection are illustrative choices. The RV noise scale is guided by the [DR4 spectroscopy validation](https://arxiv.org/abs/2612.05093). These choices do not claim to reproduce the selection of NGC 3201.

The fitter receives only the noisy catalogue. For one star it evaluates the following integral, conditional on magnitude and on which velocity components were measured.

$$
p(\mathbf R,y\mid m,\mathrm{seen})=
\frac{S(\mathbf R,m)}{P(\mathrm{seen}\mid m)}
\int dz\,d^3v\,f(\varepsilon,L)\,p(y\mid\mathbf v).
$$

Here $S$ is the detection probability, $m$ the magnitude, $\mathbf R$ the sky position, $z$ the depth and $y$ the measured motion. The denominator averages $S$ over the model sky distribution.

The integral over z already includes the **projected density of stars**. Multiplying by a second surface-density factor would double-count position. For a missing RV the integral includes every possible true line-of-sight velocity. It never substitutes zero for a missing measurement. The Gaussian in the integration proposal is a numerical sampling device. The intrinsic velocity distribution in this likelihood is the full DF. We use the same quadrature draws for each candidate and verify convergence with a second run.

### 3. Infer or change a parameter

The fiducial mock has M★ = 100,000 solar masses, b = 3 pc and distance 5 kpc. The three catalogues have α = 0.375 and independently drawn stars. One has no extra mass, one has q = 0.025, and one has dark fraction 0.35. We vary one mass component at a time and marginalise over α with a flat prior on [−0.875, 0.875]. The priors on q and the dark fraction are uniform on [0, 0.10] and [0, 0.75] respectively. Scale, distance, halo shape, cusp prescription and stellar mass stay fixed in the mocks. A separate sensitivity check displaces the assumed centre by 0.06b.

### How the simulated limit is calculated

A mock has a known detection probability $S(\mathbf R,m)$ at sky position $\mathbf R$ and magnitude $m$. Write $p(\mathbf R,y)$ for the model's joint density of position and measured motion and $p(\mathbf R)$ for its integral over motion. Holding magnitude and the available components fixed gives

$$
p(\mathbf R,y\mid\mathrm{seen},m)
=\frac{S(\mathbf R,m)\,p(\mathbf R,y)}
{\int S(\mathbf R',m)\,p(\mathbf R')\,d^2R'} .
$$

The denominator is the predicted fraction detected. The position term appears once. For a mass fraction $q$ and orbital parameter $\alpha$, sum log densities over stars to get $\ell(q,\alpha)$. With the stated flat priors the marginal density and one-sided 95% limit satisfy

$$
p(q\mid\mathrm{data})\propto\int e^{\ell(q,\alpha)}\,d\alpha,
\qquad
\int_0^{q_{95}}p(q\mid\mathrm{data})\,dq=0.95.
$$

The second equation uses the normalised density. For a point mass multiply the limit by the fixed stellar mass. The simulated null example gives $0.00932\times100000=932$ solar masses. The shifted-centre run fixes the centre at a different point. It does not average over uncertain centres.

To change the sample size or repeat with a different population draw, use, for example,

```powershell
python run_mock.py --stars 800 --seed 40 --out my_trial
python run_mock.py --null-only --power 10 --quadrature-seed 1729 --resolution 128 --out refinement
```

The 95% upper limit encloses 95% of the marginal posterior below it. A continuous prior assigns no individual mass, including zero, finite probability. A two-sided interval that excludes the point zero is therefore **not a detection test**. See the zero-mass likelihood comparison and the injected controls. One random draw cannot verify frequentist coverage.

## The observed catalogue

The ESA download contains a 12 arcmin cone to G = 19.5 and its disjoint 12–21 arcmin annulus to G = 18. The brighter outer limit keeps the download small while reaching beyond 5b. Both field queries include foreground and background stars. Membership is assigned separately.

1. [ESA Gaia Archive](https://gea.esac.esa.int/archive/) supplies DR4 positions, PMs, the PM error covariance, photometry, quality indicators and RVs. The exact ADQL, compressed tables, row counts and hashes are in [observed](observed/). The code checks each export against a count query.
2. [ESA's release inventory](https://www.cosmos.esa.int/web/gaia/dr4) lists the DR4 cluster-members table for 2027. We use [Vasiliev & Baumgardt (2021)](https://doi.org/10.1093/mnras/stab1475) and their [versioned membership data](https://zenodo.org/records/4891252). Only unique probable associations from ESA's `gaiadr4.dr3_neighbourhood` are kept within the queried sky tiles. This permits changed source IDs. Source IDs stay integers or text throughout the matching. The two input catalogues use different Gaia releases.
3. `members.csv` retains published membership probabilities ≥0.5 with valid PMs and contains both IDs. The primary analysis requires probability ≥0.9, RUWE <1.4 and both formal PM errors <0.20 mas/yr. RV errors must be positive and <20 km/s for use of that component. RUWE here is an exploratory cut. A second analysis uses membership ≥0.99 and G ≤18.
4. To remove perspective contraction we estimate the bulk 3D motion from secure members and project it onto each star's own east, north and line-of-sight axes. Merely subtracting two constant mean PMs would leave a radial pattern for this rapidly receding cluster. We adopt the [literature distance and projected half-light radius](https://people.smp.uq.edu.au/HolgerBaumgardt/globular/parameter.html) of 4.74 kpc and 5.17 pc. The published half-light radius is used as a Plummer scale, an approximation tested by inspecting the residuals.
5. We fit an intrinsic dispersion and a mean in each annulus, allowing for each star's own uncertainty and a 2% broad outlier component. We compare these measurements with projected DF moments, allowing the stellar mass to vary at every model grid point, and repeat after shifting the centre by eight arcseconds. Further controls vary the magnitude and membership cuts separately, compare the same stars across all three velocity components, vary the stellar scale and add an illustrative PM error floor. These are exploratory moment fits. The displayed count profiles have no completeness correction. Reusing the mock detection law as if it were measured for NGC 3201 would bias a central mass inference.

To rebuild from the archive, run the following commands. The first one is the only step that needs the internet.

```powershell
python download_gaia.py
python prepare_observed.py
python fit_observed.py
```

Gaia data credit goes to the European Space Agency mission Gaia and the Gaia Data Processing and Analysis Consortium (DPAC). The membership catalogue is credited separately above.

</details>
