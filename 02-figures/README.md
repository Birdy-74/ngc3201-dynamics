# Figures

[Project home](../README.md) · [Results](../01-results/README.md) · [Data and tables](../03-data/README.md) · [Methods and code](../04-methods/README.md) · [References and earlier work](../05-references/README.md)

[Mass estimates](#mass-scale) · [Radial counts](#profiles) · [Central motions](#motion)

Each caption explains what to compare. Angles are measured from the cluster centre. One arcminute equals 60 arcseconds.

## Refitting simulated clusters

![Extra mass penalties and simulation outcomes](../multimass/black_hole/nested/joint_mock/joint.png)

**Left.** A higher curve means the extra mass fits worse than zero on real stars. Changing the assumed stellar masses reduces that penalty. **Right.** Each row represents 100 new simulations. A point mass of 1,176 solar masses raised 87 flags. In 32 of those, the extended model scored higher. [Trial counts](../multimass/black_hole/nested/joint_mock/recovery.csv)

## Selection in the central field

On the left, the fainter star in a pair can be harder to recover than the published model suggests. On the right, even a successful match often fails later motion and membership checks.

![Recovery of neighbours](../multimass/black_hole/selection/recovery.png)

Each simulated survey has its own decision threshold. The two real-data curves on the right show the effect of accounting for measured speed in the likelihood.

![Central mass tests](../multimass/black_hole/selection/mass_test.png)

## Stellar masses and crowding

### Mass scale

The dots on the right show typical masses. The lines show the middle 80% of stars. The faint motion samples still miss most of the low-mass stars seen in the deep image.

![Mass scale](../multimass/photometry/mass_scale.png)

### Profiles

Read across the right panel. The ratio falls from 61 heavier stars per 100 lighter stars in the inner field to 31 in the outer fields. The grey strip has no data.

![Profiles](../multimass/photometry/profiles.png)

### How many stars does crowding hide?

Compare the orange and blue curves at the same magnitude. The centre loses more faint stars. On the right the corrected ratios are lower, especially near the centre.

![How many stars does crowding hide?](../multimass/photometry/recovery.png)


## Hubble central motions

### Where the velocity model misses the observations

A point above zero indicates more scatter than predicted. Extra measurement noise improves agreement in the shaded ring, which was selected after inspecting the data.

![Where the velocity model misses the observations](../multimass/black_hole/nested/mismatch.png)

### Motion

The dots are the same Hubble measurements on both sides. Inside 6 arcseconds, the four-population prediction without a point mass is already close to the observed spread.

![Motion](../multimass/black_hole/nested/motion.png)


## Gaia central mass models

### Why mass and distance move together

The tilted ellipse shows how a more distant cluster can fit the same angular motions if its mass increases. This is a local approximation for one model.

![Why mass and distance move together](../multimass/black_hole/mass_distance.png)

### How well do alternative central masses fit?

Lower loss on the left means a better full-sample fit. On the right, a separate prediction test accepts some models that rank much lower.

![How well do alternative central masses fit?](../multimass/black_hole/mass_family.png)

### Can Gaia recover an artificial black hole?

Left, all simulated clusters lack a central hole. The tall bar counts false detections. Right, the detection fraction rises with the mass inserted into the simulations.

![Can Gaia recover an artificial black hole?](../multimass/black_hole/recovery.png)


## Mass segregation and telescope comparisons

### Segregation and distance uncertainty

The left panel shows the mass and distance trade-off in the first four-group model. On the right, several values of the segregation parameter give nearly the same score.

![Segregation and distance uncertainty](../multimass/model_family.png)

### The same stars measured twice

Solid lines give Gaia spreads and dashed lines give Hubble spreads. The largest disagreement is among faint stars at 0.4 to 0.8 arcminutes.

![The same stars measured twice](../multimass/same_star_motions.png)

### Who survives the motion cuts?

From left to right, compare the fraction reaching Gaia, the outer spread under different cuts and the observed bright–faint gap against simulations.

![Who survives the motion cuts?](../multimass/selection_and_motion.png)


## Individual stars and rings

### Separate fits to bright and faint stars

The vertical scale is the gain in log likelihood over the stars-only model. The two groups prefer different additions to gravity. Neither curve establishes a detection.

![Separate fits to bright and faint stars](../individual/mass_preferences.png)


## Original Gaia fits

### Can the quoted errors explain the difference?

The diamonds show the measured faint-minus-bright gap. The intervals come from simulated stars drawn from one population with the reported Gaia errors.

![Can the quoted errors explain the difference?](../observed_results/brightness_control.png)

### What happens when the star list changes?

The left panel compares the same motion component in different samples. The right compares three components measured on the same stars.

![What happens when the star list changes?](../observed_results/ngc3201_matched.png)

### How velocity spread changes with radius

The sky map shows which stars have spectra. The other panels compare velocity spreads with radius, separately for the three directions of motion.

![How velocity spread changes with radius](../observed_results/ngc3201_profiles.png)

### How much of the sample has spectra?

The left panel counts detected stars before a completeness correction. The right panel shows why the faintest stars contribute almost no line-of-sight velocities.

![How much of the sample has spectra?](../observed_results/ngc3201_selection.png)


## Original simulations

### Different orbits at the same density

Radial bias changes the relative sizes of radial and sideways velocity spreads. The models share a density profile, so counts alone cannot identify the orbit distribution.

![Different orbits at the same density](../mock_results/anisotropy.png)

### Recovering a known mass in simulations

The vertical marks indicate the injected values. The curves show which values remain plausible after marginalising over the mix of orbital directions.

![Recovering a known mass in simulations](../mock_results/mass_experiments.png)
