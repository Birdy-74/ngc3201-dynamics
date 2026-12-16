# Are heavier stars more concentrated in NGC 3201?

**Yes, over the range that Hubble sampled.** Using published counts corrected for missed stars, the inner field has about **61 heavier stars per 100 lighter stars**. In the two outer fields the number falls to **31 per 100**. Crowding makes the inner contrast look stronger in uncorrected images.

**Which telescope does this test?** The artificial stars measure losses in our Hubble image analysis. For Gaia we separately matched real Hubble stars to DR4. Of 313 faint Hubble candidates inside 24″, 274 have matches and 81 reach the motion fit. The [Gaia recovery measurements](../black_hole/selection/stages.csv) apply only to stars already visible to Hubble.

The other important result concerns the stars whose motions we modelled. The typical mass of a star in the “faint” motion sample is about **0.74–0.75 solar masses**. The earlier four-population model assigned it **0.65**. That difference matters for how much faster we expect the fainter stars to move.

[Methods, data and reproduction](METHODS.md) · [Earlier central-mass experiment](../black_hole/nested/README.md)

## 1. Which stellar masses do the motion measurements represent?

![Colour and brightness of deep Hubble stars and mass ranges represented by the two motion samples](mass_scale.png)

The left panel shows stars in two Hubble filters. A dot farther down is fainter. The dark curve follows stars still burning hydrogen in their cores. On this curve a fainter star is generally less massive. The orange points mark the boundaries we use for the count experiment. We also allow evolved stars and unresolved companions when estimating individual masses.

### How a dot becomes a mass

The horizontal coordinate is the colour $c=m_{606}-m_{814}$. A model of an 11-billion-year-old population predicts a magnitude and colour for each possible star or pair. Let $d$ be the two measured quantities, $d_j$ a prediction, and $C$ the matrix of adopted variances and covariance. The predicted primary mass $m_j$ contributes with weight

$$
w_j=\frac{\pi_j e^{-\chi_j^2/2}}{\sum_k\pi_k e^{-\chi_k^2/2}},
\quad \chi_j^2=(d-d_j)^TC^{-1}(d-d_j),
\quad \hat m=\sum_jw_jm_j.
$$

The prior weights $\pi_j$ account for birth masses and the assumed frequency of binaries. Both stars' light contributes to a pair. We estimate each star's mass this way, then take the median over the usable stars in each group.

The right panel shows the typical mass of the main star in each system. The bars describe the spread **between stars**. They are not error bars on a single measurement. The bright group includes stars brighter than or equal to magnitude 18 in the relevant band. Hubble uses F606W and Gaia uses G.

| Motion sample | Usable / selected | Median primary mass | Median system mass |
|---|---:|---:|---:|
| Hubble bright | 744 / 794 | 0.812 | 0.867 |
| Hubble faint | 2,426 / 2,438 | 0.748 | 0.764 |
| Gaia bright | 3,234 / 3,384 | 0.811 | 0.877 |
| Gaia faint | 8,131 / 9,047 | 0.742 | 0.796 |

Masses are in solar units. Each estimate assumes the star belongs to the cluster. For an unresolved pair the system mass includes the companion. Its inferred value depends strongly on the assumed frequency of pairs. For example, changing that assumption from zero to 20% changes the median Gaia bright system estimate from 0.813 to 0.965. The primary changes only from 0.813 to 0.809. The actual mass moving through the cluster matters for the dynamics.

Three checks help interpret these numbers.

- **Agreement across telescopes.** Among 1,389 matches, 1,034 have usable mass estimates from both. The median absolute difference is 0.004 solar masses and 90% differ by less than 0.015. The two estimates share the same underlying stellar model.
- **Changing assumptions.** Varying distance, pair fraction and, for Hubble, age, composition and the colour calibration gives faint-group medians of 0.733–0.755 for Hubble and 0.737–0.750 for Gaia. These are sensitivity ranges.
- **Going deeper.** We obtained estimates for 15,097 of 15,510 selected HUGS sources. Their median primary mass is 0.508. This sample is heavily affected by which stars can be measured. It overlaps the other two lists. Do not add their counts.

The individual mass files contain identifiers, estimates, uncertainty ranges, probabilities for different mass groups and an explicit flag for failed estimates.

## 2. How does the mix change with radius?

![Published Hubble surface densities in three mass ranges and the ratio of heavier to lighter stars](profiles.png)

Imagine two rings on the sky. More stars of **every** mass usually appear per unit area in the inner ring. The test for mass segregation is whether the *mix* changes. Count stars between 0.666 and 0.783 solar masses for every 100 stars between 0.367 and 0.540. We also tabulate the intervening group.

In one ring with observed area $A$, the density is $\Sigma=N/A$. The reported number per 100 is $100\,\Sigma_{\rm heavy}/\Sigma_{\rm light}=100\,N_{\rm heavy}/N_{\rm light}$ because the areas agree. The contrast divides that ratio in the inner region by the ratio in the outer region. Pool the counts before dividing.

| Projected distance from the centre | Heavier per 100 lighter | Fraction of ring observed |
|---|---:|---:|
| 0–20″ | 73 | 100% |
| 20–40″ | 65 | 100% |
| 40–60″ | 58 | 100% |
| 60–90″ | 59 | 100% |
| 90–120″ | 49 | 79% |
| 220–350″ | 29 | 14% |
| 350–500″ | 32 | 13% |

The pooled ratio inside 90″ is **1.98 times** that in the observed sky between 220″ and 500″. The difference across the central field alone is much smaller. Comparing 0–40″ with 40–90″ gives a factor of **1.14**. The two outer fields cover small parts of their rings. There are no measurements between 120″ and 220″ here. We cannot infer a steady decline at every radius.

These are [Baumgardt et al. (2023) measurements](https://arxiv.org/pdf/2303.01636#page=3) distributed with GCfit. Our contribution is combining consistent mass intervals, measuring how much of each ring was observed and comparing the populations. The authors already corrected for missed stars.

## 3. Can crowding mimic the result?

Yes. If a dim star is lost in the light of a bright neighbour, the apparent proportion of bright stars goes up. That is why the comparison needs a measurement of recovery in the same images at the same radius.

We measured sources directly on [the two Hubble images](https://archive.stsci.edu/prepds/hugs/). We then added 275,000 artificial sources, one at a time. We know each source's brightness, colour and location, so we can count how often a source disappears or is recorded in the wrong brightness range.

The test includes 150,000 ordinary single stars, 50,000 with extra photon noise and 75,000 unresolved pairs. The reference counts assign each source the mass of a single main-sequence star giving the measured light. The pair experiments test how this changes when a companion contributes.

![Recovery by brightness and radius and the contrast before and after correction](recovery.png)

If all missed stars simply disappeared, we would divide the observed counts by the recovery fraction. Blends also change brightness. Write $M_{ij}$ for the fraction planted in bin $j$ and recovered in bin $i$. Then the expected measured counts are $\lambda_i=\sum_jM_{ij}x_j$, where $x_j$ are the true counts we fit. Each column sums to the probability of retaining that type of star.

**How much does it matter?** Inside 6″ we recover about 60% of the lighter artificial stars and 81% of the heavier ones. Between 60″ and 90″ these rise to 83% and 93%. Only 17 lighter and 22 heavier real sources passed the cuts in the innermost ring. Its uncertainty is large, so compare two wider regions.

| Method | Heavier per 100 lighter at 0–40″ | Heavier per 100 lighter at 40–90″ | Inner / outer |
|---|---:|---:|---:|
| Our images, as counted | 90.0 | 72.9 | 1.235 |
| Our images, corrected | 74.0 | 64.6 | 1.146 |
| Published counts, corrected | 66.9 | 58.6 | 1.142 |

In the images the apparent excess falls from **23.5% to 14.6%**. The middle 95% of 2,000 resamples gives a contrast of 1.013–1.291, accounting for counting noise and the finite number of artificial stars. The result is close to one at the lower end. Varying the assumptions one at a time gives values of 1.081–1.184. Distance and whether binaries are more common in one region matter more here than the width of our colour cut.

**Can the correction remove a false signal?** We assigned the same mix of masses to each ring in a separate half of the single-star tests. The true contrast was 1.000. The raw counts gave 1.104. Applying the correction learned from the other half gave **0.993**. This checks the method on artificial stars. Real blends can be harder to identify.

**An unresolved discrepancy.** Inside 90″ our corrected counts total about 4,344 lighter stars, 3,016 intermediate stars and 2,907 heavier stars. The published counts give 5,444, 3,469 and 3,300 respectively. Our totals are **12–20% lower**. When we compare the fraction of each mass group falling into each of the four common rings, the largest difference is 1.1 percentage points.

The radial shapes agree much better than the totals. Different stellar models, background treatment, binaries and the use of combined images could contribute. We have not identified a single cause. The analyses share sky and can share exposures.

**Why avoid a membership cut here?** In the deeper catalogue, a Hubble membership probability exists for 2,878 of 2,915 heavier stars (99%) and only 1,105 of 4,274 lighter stars (26%). Missing information alone would remove three quarters of the lighter group. Instead we count stars along the cluster's observed colour sequence and test contamination using strips on either side of it. Unrelated stars and blends can remain.

## What this changes for the black-hole question

The measured populations argue for giving different masses different spatial distributions. They also show that our two motion groups are closer in mass than our original representative values implied. At a given degree of energy sharing, a smaller mass difference predicts a smaller difference in the spread of velocities.

For example, imagine single stars at the same position with equal mean kinetic energy in both groups. Then $m_\mathrm{bright}\sigma_\mathrm{bright}^2=m_\mathrm{faint}\sigma_\mathrm{faint}^2$. The original masses give $\sqrt{0.80/0.65}=1.11$ for the ratio of faint to bright velocity spreads.

Using the Hubble medians gives $\sqrt{0.812/0.748}=1.04$. This illustrates the scale of the change. The cluster may share energy only partly, binaries have extra mass, and stars seen at the same projected radius can be at different depths.

The [previous black-hole comparisons](../black_hole/nested/README.md) still use their original masses and stellar profiles. No black-hole mass or upper limit has been updated here.

The next fit should predict the observed radial counts and the motions together, account for overlapping stars and allow uncertainty in how light maps to mass. The recovery of stars from a Hubble image cannot be substituted for the probability of obtaining a reliable Gaia or Hubble motion.

<details>
<summary>Source files, checks and further reading</summary>

- [Matched check](matched_check.json)
- [All variants](mass_summary.csv)
- [Hubble motions](hacks_masses.csv.gz)
- [Gaia motions](gaia_masses.csv.gz)
- [Deep Hubble photometry](hugs_masses.csv.gz)
- [Native measurements](published_bins.csv)
- [Densities](corrected_profiles.csv)
- [Regional comparisons](published_contrasts.csv)
- [All assumptions tested](image_contrasts.csv)
- [Ring measurements](image_profiles.csv)
- [Control experiment](holdout.csv)
- [Recovery by brightness](recovery.csv)
- [Direct comparison](profile_check.csv)
- [Brightness checks](aperture_check.csv)
- [Membership check](membership.csv)

</details>
