# Fitting one Gaia star at a time

Start at `conditional_scores` in [individual_fit.py](individual_fit.py). The question for each star is “Given where this star appears in the sky, how likely are its measured motions in this gravity model?” We add the log probabilities for all the stars in **one** chosen sample. The code does not score how many stars appear in the centre or the outskirts.

## What the fitter knows

We use the existing cluster-centred NGC 3201 data, the same distance (4.74 kpc), the same fixed stellar scale (5.17 pc), and the same correction for the motion of the cluster as a whole. Each star supplies its projected distance from the centre, two motions across the sky, their two uncertainties and their correlation. A third velocity along the line of sight is included when its formal uncertainty is positive and below 20 km/s. A missing velocity leaves an integral over possible velocities.

The two main samples are disjoint. Bright stars have Gaia G ≤ 18. Faint stars have G > 18. Each group is fitted separately. A point-mass model fitted to the faint sample and a halo model fitted to the bright sample are separate experiments on the same cluster. They do not describe two different physical gravitational fields. The catalogue outside 12 arcmin contains only brighter stars.

## How one star receives a probability

1. Try a position along the unseen line of sight and a true velocity in each of the three directions. The measurement-error distribution tells us how well those velocities reproduce the observations. Both proper-motion uncertainties and their correlation enter together.
2. The cluster model supplies the relative likelihood of a star actually occupying that position and moving at that speed and direction. This is the stellar distribution function, abbreviated DF in the code.
3. Integrate over the hidden position and true velocities. Divide by the model's surface density at the observed sky radius. The same spatial density occurs in the joint probability and in the probability of being at that radius. This division gives a velocity probability with integral one at **each** sky position. A model earns no points merely for putting more stars in a densely observed region.

In symbols, with measured motion y, sky radius R, depth z, true velocity v, Gaussian measurement law N, and projected stellar density Σ,

```text
p(y | R, model) = integral f(r,v) N(y | measured components of v) dz d³v / Σ(R).
```

The code reuses the mock fitter's integration proposals. The Gaussian proposal is a way to choose numerical integration points. The intrinsic stellar velocities come from the full distribution function. The numerical weights undo the proposal. We also mix in a broad velocity distribution with a fixed weight of 2% and a width of 80 km/s in each component, convolved with the star's errors. This guards against extreme velocities. It does not calibrate foreground membership or binary motion. Scores with 0.5% and 5% are included as sensitivity checks on the shortlisted models.

Spatial selection cancels only when selection is independent of velocity given the information used. Membership probabilities were derived in part from motions. Tightening the probability threshold tests sensitivity but cannot reconstruct the velocities of stars that failed the original selection.

## Which gravity models are compared?

The models match the existing ring experiment. Stars alone give the reference. One sequence adds a point mass and its prescribed stellar cusp. The other adds a broad halo of scale 4b, where b is the stellar scale. The halo parameter is its share of the total gravitational acceleration at 3D radius 5b. At every trial fraction we also search over stellar mass and the mix of radial and sideways stellar orbits. No trial fits a central point and a halo simultaneously. There is no separate compact-remnant population in this model grid.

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

The first search uses 256 integration points per star and 1,904 candidate models. Interpolation proposes additional stellar masses, orbital shapes and intermediate mass fractions. The new candidates are evaluated directly. Two independently randomised repeats use 512 and 1,024 points per star. A final check evaluates the leading candidates with 4,096 points, a finer energy grid and direct evaluation of the distribution function. Sampling resolution is finite, as is the search over gravity models.

[compare_rings.py](compare_rings.py) repeats the original velocity-spread comparison with exactly the same brightness and membership cuts. Its score is a sum of squared deviations of the ring measurements. Its numerical values cannot be compared directly to the individual-star log probabilities. Compare the preferred models and their mass fractions within each method.

The follow-up in [shared_gravity.py](shared_gravity.py) forces both samples to feel one gravity field and have the same total stellar mass. The two groups may have different orbital shapes. Their assumed stellar density profiles still have the same shape. This is a check on what happens when the samples must agree on gravity, rather than a complete model of two different stellar populations. See [FINDINGS.md](FINDINGS.md) for the numerical conclusions.
