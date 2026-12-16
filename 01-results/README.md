# Results

[Project home](../README.md) · [Figures](../02-figures/README.md) · [Data and tables](../03-data/README.md) · [Methods and code](../04-methods/README.md) · [References and earlier work](../05-references/README.md)

## What have we learned?

**No secure central black-hole detection.** For the innermost 32 Hubble stars, the measured spread is 0.183 mas/yr. A model with four stellar populations predicts 0.189 without the proposed 1,144-solar-mass object and 0.243 with it. The score uses all 372 stars reserved for testing, including these 32.

**Crowding explains part of the apparent concentration of heavier stars.** Let $H=N_{\rm heavy}/N_{\rm light}$. The excess $100(H_{\rm inner}/H_{\rm outer}-1)$ falls from 23.5% to 14.6% after correction when comparing 0–40 with 40–90 arcseconds. These measurements have yet to be fitted together with the motions.

![Recovery test](../multimass/photometry/recovery.png)

**Gaia selection matters.** Only 81 of 313 faint candidates inside 24″ enter our motion sample. In 1,000 zero-hole simulations with the measured selection, 144 gave a signal at least as strong as the real 1,274-star comparison. The result remains compatible with no central black hole.

![Central mass and selection](../multimass/black_hole/selection/mass_test.png)

## Can we recognise a black hole in simulated data?

We simulated measurements at 14,112 observed positions. For this test we fitted the cluster scale, distance, motion and error terms again for every candidate. The full velocity test chose between no extra mass, a point and an extended concentration. We set the threshold using a separate set of 199 simulations with no added mass.

| Added mass | Flagged out of 100 | Of these, point preferred | Of these, extended preferred |
|---|---:|---:|---:|
| None | 5 | 0 | 5 |
| 1,176 solar masses in a point | 87 | 55 | 32 |
| 1,176 solar masses spread out | 62 | 20 | 42 |

The combined Hubble and Gaia observations favour zero under all three choices of the typical stellar masses. A signal of extra gravity would still leave its source uncertain.

[Recovery rates](../multimass/black_hole/nested/joint_mock/recovery.csv) · [Fitted parameters](../multimass/black_hole/nested/joint_mock/recovered_parameters.csv) · [Real scores](../multimass/black_hole/nested/joint_mock/full_observed.csv) · [Equations and reproduction](../multimass/black_hole/nested/METHODS.md#refitting-simulated-hubble-and-gaia-catalogues)

## Evidence by question

| Question | Read first | Follow the evidence |
|---|---|---|
| Are heavier stars more concentrated? | [Stellar masses and missed stars](../multimass/photometry/README.md) | [Corrected radial counts](../multimass/photometry/image_profiles.csv) |
| Does the centre need a black hole? | [372 Hubble stars](../multimass/black_hole/nested/README.md) | [Central mass comparisons](../multimass/black_hole/nested/published.csv) |
| How different can acceptable models be? | [Gaia black-hole fits](../multimass/black_hole/README.md) | [Confidence family](../multimass/black_hole/confidence_family.csv) |
| Do Gaia and Hubble agree? | [Matched stars and selection](../multimass/RESULTS.md) | [Motion comparison](../multimass/same_star_motions.png) |
| Does the choice of statistic matter? | [Individual stars versus rings](../individual/FINDINGS.md) | [Mass preferences](../individual/mass_preferences.png) |
| Can the method recover a known mass? | [Original simulations](../RESULTS.md) | [Mock results](../mock_results/) |

Start with the first two rows. The newer star counts have yet to be incorporated into the dynamical fits.
