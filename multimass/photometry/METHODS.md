# Measuring mass and radius in NGC 3201

[Results and plots](README.md) · [Reproduction steps](#reproduce-the-calculation) · [Earlier motion analysis](../black_hole/nested/README.md)

Two observations do different jobs. A measured colour and brightness give a distribution of plausible masses for a particular star. A census of the cluster must also account for stars that were missed altogether. We use the motion catalogues for the first question and deeper Hubble imaging for the second. The fitted velocities and the assumed segregation of the earlier cluster model play no role in these counts.

## 1. Which star is which?

| Sample | Starting point | How to join |
|---|---|---|
| HACKS | [3,232 Hubble motion candidates](../black_hole/nested/hubble_core.csv) selected on position, photometry and measurement quality, with no speed cut | [Mass file](hacks_masses.csv.gz), `hacks_id` |
| Gaia | [Member candidates](../../observed/members.csv) after [the exact motion-fit cut](../../fit_observed.py), 12,431 rows | [Mass file](gaia_masses.csv.gz), `source_id` as a 64-bit integer or text |
| HUGS | [Deeper Hubble catalogue](hugs.csv.gz), good measurements in both optical bands inside 90″, observed F606W below 24.4 | [Mass file](hugs_masses.csv.gz), `hugs_id` as text |

These lists overlap. Keep them separate. Rounding a Gaia source ID to a spreadsheet number can turn one star into another. The HUGS source file repeats `R0000905` twice about 0.006 pixels apart.

We verify position and flux agreement and keep its first row. The HUGS exposure code 99 denotes saturation and is excluded. We require at least two detections, at least one good exposure, quality above 0.85 and scatter below 0.12 mag in each band. See [colours.py](colours.py) and [masses.py](masses.py).

## 2. How light gives an estimate of mass

An **isochrone** predicts the light of stars of different initial masses observed at one age. The mass remaining today can differ from the initial mass. A giant can be very luminous because it has expanded. Treating it as a very massive main-sequence star would give the wrong answer.

We use [PARSEC 1.2S through CMD 3.9](https://stev.oapd.inaf.it/cgi-bin/cmd) with the NGC 3201 parameters of [Giesers et al., p. 5](https://www.aanda.org/articles/aa/pdf/2019/12/aa36203-19.pdf#page=5). They give an age of 11 billion years, [M/H] of −1.39, distance 4.8 kpc and reddening E(B−V) of 0.26. We used A_V = 3.1 × 0.26 = 0.806.

This distance differs slightly from 4.74 kpc used in the earlier motion comparison. The photometric sensitivity runs span 4.64–5.05 kpc. Stellar tracks and choices are archived with their headers.

- Hubble uses [F606W and F814W](parsec_acs.dat), the ACS WFC 2021 filter tables. Control tracks use [zero dust](parsec_clear.dat), [12.5 billion years](parsec_old.dat) or [M/H of −1.54](parsec_poor.dat), one change at a time.
- Gaia uses [G, BP and RP](../parsec_ngc3201.dat). The Gaia measurements extend far beyond our Hubble dust map. We use broader tolerances there.

### Correcting for patches of dust

In the Hubble field let $v$ be F606W magnitude and $c$ be F606W minus F814W. A local extra extinction $a$ moves a star by $(a,ka)$ where $k=0.3423$ from the paired stellar tracks. If the local slope of the colour sequence is $s$, the excess colour at the measured brightness is approximately $(k-s)a$. Divide the excess by $k-s$ to estimate $a$.

[Calibration](colours.py) uses 5,507 well-measured stars with HUGS membership probability at least 90%, $18<v<20.8$ and colour near the model sequence. It takes the median of the 75 nearest reference estimates on a grid, then interpolates. Subtract the local **difference** in extinction from each star. The mean dust screen is already in the model. Fit a smooth residual colour offset along the main sequence with the [observed median colours](sequence.csv). The model still determines the mass scale.

As a test, split the references randomly in half. Estimate the dust map from one half and measure the other half, then swap. The typical colour scatter falls from 0.0143 to 0.0090 and from 0.0148 to 0.0092 mag. We use 1.4826 times the median absolute deviation about the median. The test holds stars out of the local dust estimate. Both halves share the final colour sequence.

### Why a colour shift gives a dust estimate

For intrinsic sequence $c_0(v)$ and observed magnitude $v$, a star dimmed by $a$ started at $v-a$. The difference from the sequence at its measured brightness is

$$
c_{\rm obs}-c_0(v)=c_0(v-a)+ka-c_0(v)
\simeq(k-c_0'(v))a.
$$

This first-order expansion explains the slope correction. Where the sequence runs parallel to the dust shift the denominator is small and the estimate becomes unstable. We use the brighter reference interval for the map.

### Weighting alternatives for one star

In [population and estimate](masses.py), each possibility has a present primary mass, companion mass, brightness and colour. We include evolved branches. A pair has combined magnitude $-2.5\log_{10}(10^{-0.4m_1}+10^{-0.4m_2})$ in each band. We assume an 8% chance of an unresolved pair, with equal weights at initial mass ratios 0.60, 0.80 and 0.95. The companion lies on the main sequence. This is an explicit approximation.

For observed magnitude and colour $d$ and a model prediction $d_j$, assign

$$
w_j \propto \pi_j \exp\left[-\tfrac12(d-d_j)^T C^{-1}(d-d_j)\right],
\qquad \sum_j w_j=1.
$$

The starting weight $\pi_j$ comes from the increment of the track's integrated Kroupa birth mass distribution and the assumed pair fraction. The prior is the same at every radius. It is a working choice for assigning masses to observed stars, since the cluster has lost stars over time. Hubble magnitude and colour tolerances are 0.08 and 0.025 mag.

Gaia uses 0.14 and 0.10 mag. HUGS also includes the tabulated scatter divided by the square root of good exposures, with the shared F606W variance in the off-diagonal of $C$. These adopted widths include model mismatch. They do not capture every systematic.

A row is usable when it has a measured colour and lies within a weighted distance of three from the grid. Keep failures with blank mass fields. The weights assume membership. They give **no probability of membership**.

| Column | Meaning |
|---|---|
| `primary`, `system` | Weighted mean of the current mass of the main star, and of the whole unresolved system, in solar masses |
| `primary_p16`, `primary_p50`, `primary_p84` | Percentiles of the primary mass under the adopted model. Also see the system's 16th and 84th percentiles |
| `p_binary`, `p_evolved` | Model weights of unresolved pairs and of primary stars beyond the main sequence |
| `p_low`, `p_middle`, `p_high` | Weight for a main-sequence primary in each of the three mass ranges. Evolved and out-of-range possibilities are omitted so the sum can be less than one |
| `min_distance` | Closest weighted distance in brightness and colour |
| `observed_mag`, `fitted_mag`, `colour` | Original magnitude and the values used for the fit after the local Hubble correction, where applicable |

[Mass summaries](mass_summary.csv) report the median across stars of their individual weighted means. The bright–faint split uses the observed F606W or Gaia G magnitude, as in the motion fits. [Matching across telescopes](matched_check.json) uses only the existing HACKS cross-identifications. [Membership availability](membership.csv) groups HUGS stars by their estimated primary mass before any membership cut.

## 3. How many stars are at each radius?

A projected radius is the distance from the centre **on the sky**. We have not assigned each star a depth. We use three disjoint intervals in solar masses, $[0.367,0.540)$, $[0.540,0.666)$ and $[0.666,0.783)$. They follow native boundaries of the central published counts and stay on the main sequence.

For group $g$ and observed field area $A_i$ in a ring, the projected number density is $\Sigma_{ig}=N_{ig}/A_i$. In a given ring the ratio $N_\mathrm{high}/N_\mathrm{low}$ cancels the area if the two groups cover the same field. To compare two regions we divide their ratios.

A contrast of 1 means the mix is the same. A contrast of 2 means twice as many heavy stars **per light star** in the first region. The mass intervals have different widths, so a ratio of 1 has no particular significance within a single region.

### Published measurements out to 8.33 arcminutes

[Baumgardt et al. (2023), §§2–3](https://arxiv.org/pdf/2303.01636#page=3) used artificial stars and DOLPHOT to estimate missed detections. We use their NGC 3201 counts distributed in [GCfit 3.3.0](https://pypi.org/project/GCfit/3.3.0/). Both `allcomb` and `Piotto` are explicitly labelled “completeness corrected”. We use those counts once. Their stellar mass calibration and observing strategy can differ from ours.

[profiles.py](profiles.py) projects the [detector polygons](footprints.json) onto the sky and uses 262,144 evenly distributed, scrambled Sobol samples per ring. The fraction inside the **union** of the polygons times $\pi(R_2^2-R_1^2)$ gives the effective area. Overlapping chips count once. A second scramble checks numerical precision. The outer fields sample only 13–14% of their rings, so their average densities need not represent every direction.

We combine [native mass bins](published_bins.csv) with a matrix $W$. Its entries are the fraction of each bin assigned to a group. The central boundaries are exact. In partial outer bins we assume uniform counts per unit mass and test slopes of −2 and +2.

The error matrix is $W\,\mathrm{diag}(s_i^2)\,W^T$. It includes the covariance when two groups share part of a bin. We give the tabulated errors separately for the log ratio. As an illustrative allowance for missed stars we also use the larger of the supplied variance and $N_i/0.75$, the variance expected for randomly retaining 75% then dividing the count by 0.75. **75% is a sensitivity assumption.** No count is divided again.

[Contrasts](published_contrasts.csv) pool counts in each region before taking the ratio. The displayed ranges use 1.96 approximate standard errors in log contrast. They omit shared errors in stellar masses, star detection and field contamination. The [surface densities](corrected_profiles.csv) leave 2–3.67 arcminutes unmeasured.

### Direct recovery on the central Hubble images

[images.py](images.py) reads the two HUGS ACS stacks. We sum the filters to locate peaks, measure light inside a small circular aperture and subtract the median sky between five and eight pixels. Thresholds on peak light, concentration, saturation and neighbours reject questionable detections. We calibrate both filters on a random half of the isolated HUGS reference stars. [The other half](aperture_check.csv) tests the brightness scale. Isolated stars from the calibration half give paired templates with realistic shapes and different positions within a pixel.

One artificial star at a time is added to an unmodified 19 × 19 pixel patch. This is sufficient for all measurements within a pixel of the target. We distribute positions uniformly in area in five rings. Brightness spans 17.75–24.35 in F606W before the local dust shift. This leaves a buffer on both sides of the requested mass range.

Artificial stars follow the measured colour sequence with a scatter of 0.012 mag. Local extinction is added before measurement. We draw photon noise with four effective exposures and repeat with one as a sensitivity check. The templates already have some noise. This is an approximation to the stacked images.

Each ring has 30,000 ordinary trials, 10,000 with extra photon noise and 15,000 unresolved pairs. A successful match must have a peak within one pixel in both coordinates and agree within 0.30 mag in both filters. This brightness check guards against an unrelated neighbour being called a recovery.

We also test dropping it. Real and planted sources face the same detection, shape, isolation and colour rules. The main colour window is ±0.09 mag at the bright end and grows to ±0.135 at the faint end. No speed or membership cut is applied.

**Which mass is being counted?** In the images we ask what mass a single main-sequence star of this light would have. We use the same mass–brightness relation and colour sequence as in the individual estimates.

We calibrate intervals directly by their brightness boundaries, avoiding a second initial mass prior in the counts. The unresolved-pair sensitivity runs instead bin by the planted primary's brightness and count each system once. The faint companion colours extrapolate the last measured colour offset where needed.

### Fitting the underlying counts

For a Poisson model with independent observed bins, the log likelihood up to a constant is

$$
\ell(x)=\sum_i[y_i\ln\lambda_i-\lambda_i],\qquad
\lambda_i=\sum_j M_{ij}x_j .
$$

For an interior maximum, $\partial\ell/\partial x_j=\sum_i M_{ij}(y_i/\lambda_i-1)=0$. Rearranging gives the fixed point used below. A positive starting vector and nonnegative update keep the counts physically meaningful.

[recovery.py](recovery.py) allows a noisy source to move between brightness bins. Define

$$
M_{ij} = \frac{\text{stars planted in bin }j\text{ and recovered in }i}
                  {\text{all stars planted in bin }j}.
$$

Each column sums to the measured probability of being kept. If $x$ are the true counts, the expected observed counts are $Mx$. Starting at positive counts, we update 20 times using observed counts $y$,

$$
x_j \leftarrow \frac{x_j}{\sum_i M_{ij}}\sum_i M_{ij}\frac{y_i}{(Mx)_i}.
$$

This is a nonnegative Poisson fit. With no bin migration, it reduces to dividing the observed count by the recovery fraction. We combine narrow bins only after this correction.

In the pair tests we replace the matrix by $(1-f)M_\mathrm{single}+f M_\mathrm{pair}$ for the assumed fraction $f$. [Sensitivity results](image_contrasts.csv) also vary isolation, colour, photon noise, blending, bin width, the faint zero point, distance and metallicity. Subtracting adjacent colour strips of the same total width tests contamination. Some real binaries can enter these strips.

- [Recovery fractions](recovery.csv) and [matrix entries](response.csv) use zero-based indices in order of increasing magnitude within each ring. Missing entries in the matrix are zero. Guard bins are excluded from the final profiles.
- [Image profiles](image_profiles.csv) use the full ring area because the random placements include unusable patches. Group recovery is averaged over the uniform injected magnitude distribution. Corrected counts use the full matrix.
- In 2,000 repetitions we draw Poisson observed counts and multinomial recovery columns including lost stars. The intervals capture counting noise and finite injections, conditional on the templates and sky. They omit calibration errors and correlations from reusing a field.
- [Split test](holdout.csv) calibrates on half the injections. In the other half we set the total weight of each brightness bin to the same value across all rings, with larger weights in fainter bins. The true inner-to-outer contrast is exactly one. We check the contrast before and after correcting the counts. Both halves use the same kinds of sources, sky and templates.
- [Cross-check](profile_check.csv) compares absolute counts and the fraction in each ring with the publication. The centres differ by about 0.11″ and ring edges by at most 0.02″. The two analyses can share exposures. Combining them as independent measurements would overstate precision.

The image recovery applies to our own aperture measurements. It cannot be used as a detection probability for a HACKS or Gaia proper motion. Using star counts to constrain the dynamics would require predicting the selected counts jointly with velocities and accounting for the shared stars.

## Reproduce the calculation

From the repository root with the [project dependencies](../../requirements.txt), the supplied tables and the compressed [image measurements and all injections](stack_trials.npz) suffice. No network or archive account is needed.

```text
python multimass/photometry/colours.py
python multimass/photometry/masses.py
python multimass/photometry/profiles.py
python multimass/photometry/recovery.py
python multimass/photometry/figures.py
python multimass/photometry/test_photometry.py
```

To rebuild the image measurements first, choose a cache directory with at least 650 MB free. Run the two commands below before `recovery.py`. [get_images.py](get_images.py) reads complete central rows by verified HTTP ranges and keeps the inner 5,000 × 5,000 pixels of each filter. [image_check.json](image_check.json) records calibration and injection counts.

```text
python multimass/photometry/get_images.py ../ngc3201-cache
python multimass/photometry/images.py ../ngc3201-cache
```

To regenerate the source extracts, download the HUGS method-1 file with [get_hugs.py](../get_hugs.py) and the [GCfit wheel](https://files.pythonhosted.org/packages/44/c7/983acebfd26162cd96b22ef2594d785133245d6430393150abb6cc389081/gcfit-3.3.0-py3-none-any.whl). [extract.py](extract.py) checks SHA-256 digests and reads only the NGC 3201 data and [licence](GCfit-LICENSE.txt). Only this optional import needs `h5py`.

```text
python multimass/get_hugs.py ../hugs1.txt
python -m pip download --no-deps --only-binary=:all: GCfit==3.3.0 -d ..
python multimass/photometry/extract.py ../hugs1.txt ../gcfit-3.3.0-py3-none-any.whl
```

The Hubble images and photometry are [HUGS, Piotto et al. 2015 and Nardiello et al. 2018](https://archive.stsci.edu/prepds/hugs/), [DOI 10.17909/T9810F](https://doi.org/10.17909/T9810F). Hubble motion candidates come from [HACKS, Libralato et al. 2022](https://archive.stsci.edu/hlsp/hacks).

The [Gaia sample and provenance](../../observed/) are unchanged. The stellar models are [PARSEC, Bressan et al. 2012](https://doi.org/10.1111/j.1365-2966.2012.21948.x). The source wheel contains the [Baumgardt et al. measurements](https://arxiv.org/abs/2303.01636) used by [Dickson et al.](https://arxiv.org/abs/2308.13037).

<details>
<summary>Source files, checks and further reading</summary>

- [Check and sky-coordinate transform](calibration.json)

</details>
