# Can the joint Hubble and Gaia fit recover a central mass?

We repeated the measurement of motions at 14,112 observed star positions. Each simulated cluster contains either no extra central mass, a point mass of 1,176 solar masses or the same mass spread over a Plummer scale of 0.237 pc. Each fit estimates the ordinary cluster mass, size, distance, motion, extra scatter and contamination again.

![Real data and simulations](joint.png)

The real data favour zero across this grid. The three-choice test using the full distributions raised a flag in 5 of 100 simulations with no added mass, 87 of 100 with a point and 62 of 100 with an extended mass. **Only 55 of the 100 point injections both raised a flag and ranked the point first.** These rates are specific to this model and selection of stars.

## Check the numbers in seconds

With Python 3, run `python audit.py` in this directory. It reads the supplied tables, independently ranks each score against 199 separate calibration catalogues and checks all seven sets of detection counts. It needs no downloads or third-party packages.

## What is in the files?

| Question | Tables | Calculation |
|---|---|---|
| What was held fixed? | [Stellar masses](tracers.csv) · [Injected models](injections.json) | [Rebuild the equilibrium](build.py) · [Draw mock motions](draw.py) |
| How do the real stars fit? | [Parameters](observed.csv) · [Full velocity scores](full_observed.csv) | [Fit the velocity spreads](fit_joint.py) · [Score the full distributions](full.py) |
| What did the simulated fits recover? | [5,489 refits](fits.csv) · [Full scores](full_trials.csv) · [Parameter ranges](recovered_parameters.csv) | [Blind refits](recover.py) |
| How often did each test signal extra mass? | [Recovery rates](recovery.csv) | [Calibration](summary.py) · [Independent recount](audit.py) · [Plot](figures_joint.py) |
| How do the two separate telescope checks work? | [Hubble](aperture.csv) · [Gaia](central.csv) | [Predict the inner 24″](holdout.py) · [Apply the five Gaia cuts](central.py) |
| Do the numerical checks pass? | [Resolution](resolution.csv) · [Checks](checks.json) | [Gradients, sampling and replays](verify.py) |

In the trial files, `injection` identifies the true model and `model` the candidate being scored. A value of −1 for the injection denotes real stars. Model 0 has no extra mass. At 0.1%, 0.25%, 0.5%, 0.75% and 1% of stellar mass, successive pairs of codes (1, 2) to (9, 10) represent a point and an extended mass. Codes 5 and 6 are the injected alternatives. Match trials by experiment, injection and replicate. A replicate number alone does not identify a catalogue.

The full score uses the parameters fitted from the velocity spreads. The repeated full-score test compares models 0, 5 and 6. The real stars and the faster simulated fits cover all 11. The two telescope checks use their own physical scales and calibrations.

[Read the results](../README.md) · [Equations and assumptions](../METHODS.md#refitting-simulated-hubble-and-gaia-catalogues) · [Run the whole experiment](../METHODS.md#reproduce-the-updated-simulations)
