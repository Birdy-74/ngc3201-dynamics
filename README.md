# NGC 3201 · Stellar dynamics

How do crowding and the distribution of ordinary stars affect the evidence for unseen mass in this globular cluster?

**Start here** · [Stellar masses and crowding](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/photometry/README.md) · [The central black-hole test](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/black_hole/nested/README.md) · [Reproduce the measurements](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/multimass/photometry/METHODS.md)

The latest analysis lives on [multimass-selection](https://github.com/Birdy-74/ngc3201-dynamics/tree/multimass-selection). The guide links there. The original Gaia study remains on this branch.

| Browse | What you’ll find |
|---|---|
| [01 · Results](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/01-results/README.md) | Read the findings, from current measurements to earlier experiments. |
| [02 · Figures](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/02-figures/README.md) | Browse all 18 plots, grouped by scientific question. |
| [03 · Data and tables](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/03-data/README.md) | Find the observations, stellar masses, simulations and fitted parameters. |
| [04 · Methods and code](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/04-methods/README.md) | Trace each calculation from the equations to its Python implementation. |
| [05 · References and earlier work](https://github.com/Birdy-74/ngc3201-dynamics/blob/multimass-selection/05-references/README.md) | Find the original papers, catalogue credits and the first Gaia study. |

**Which results go together?** The Hubble images show that crowding exaggerates the central excess of heavier stars. The earlier black-hole fits still use their original stellar masses. Those fits give no secure detection.

## Original Gaia study and setup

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

The configured interpreter in the parent's `FrontiersPython.code-workspace` also works. In a fresh environment use `python -m pip install -r requirements.txt`. For repeated model inversions on a multicore machine, setting `$env:OPENBLAS_NUM_THREADS="1"` before starting Python usually helps. All scripts save to folders beside themselves, regardless of the terminal's current directory.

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

```text
f(ε,L) = g(ε) [1 + L²/(2 ra² ε)]^(−α)     for ε > 0
       = 0                                  for ε ≤ 0.
```

Positive α suppresses high angular momentum at a given energy. At radius r the requirement is ρ(r) = ∫ f d³v. Once Ψ, α and the anisotropy radius ra are specified, this integral is linear in the unknown function g. The code represents g on energy intervals, solves that linear system, rejects a negative DF and reintegrates it to check the density. This is the inversion in equations (3.59–3.62). Simply changing α while reusing the old g would also change the stellar density. The local measurable anisotropy is β(r) = 1 − σθ²/σr² in spherical symmetry. It approaches α at sufficiently large r in this family.

The baseline uses the book's Plummer example. In internal units G = M★ = b = 1. Here b is the projected stellar half-mass radius for the pure Plummer model. The experiments fix ra = b. There are two separate mass sequences.

* **Central black hole.** A point of mass q M★ changes the inner gravitational field. A fraction 2q/(1+2q) of the stellar mass is assigned to a spherical Dehnen cusp of scale 0.2b and inner slope −7/4. The rest stays in the Plummer envelope. This gives the single-mass Bahcall–Wolf inner slope from §8.2 and g ∝ ε^(1/4) deep in the Keplerian region. The cusp size and its relation to q are model choices. We do not evolve the cluster through stellar encounters. Section 3.1.7 motivates adding a component. Here we add its analytic potential and solve directly for the equilibrium stellar DF in the combined field.
* **Extended dark component.** Stars keep exactly the Plummer density. A dark Plummer halo with scale 4b adds gravity. Its parameter is the fraction of the **total radial gravitational acceleration** supplied by the halo at 3D radius 5b. A value of 0.2 gives one fifth of the gravity at that radius. It does not mean one fifth of the total mass at infinity.

The stellar density supplies its own gravity in both experiments. The dark profile and point mass are specified sources of the total potential. No dark-particle DF is fitted.

### 2. From an equilibrium to a measured star

For the mock, draw r from the enclosed stellar mass, then draw speed and direction from the DF at that r. Projection hides the line-of-sight depth z. Gaia measures two proper motions on the sky and sometimes an RV. We apply magnitude-dependent, correlated proper-motion errors and a lower central detection probability, especially for faint stars. The median PM error curve comes from [ESA's Gaia DR4 astrometry results, Table 4.7](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_results/). The synthetic luminosity function, crowding curve and RV selection are illustrative choices. The RV noise scale is guided by the [DR4 spectroscopy validation](https://arxiv.org/abs/2612.05093). These choices do not claim to reproduce the selection of NGC 3201.

The fitter receives only the noisy catalogue. For one star it evaluates the following integral, conditional on magnitude and on which velocity components were measured.

```text
probability density = [detection probability at this sky position / detected fraction]
                      × ∫ dz ∫ d³v  f(ε,L) × measurement-error density.
```

The integral over z already includes the **projected density of stars**. Multiplying by a second surface-density factor would double-count position. For a missing RV the integral includes every possible true line-of-sight velocity. It never substitutes zero for a missing measurement. The Gaussian in the integration proposal is a numerical sampling device. The intrinsic velocity distribution in this likelihood is the full DF. We use the same quadrature draws for each candidate and verify convergence with a second run.

### 3. Infer or change a parameter

The fiducial mock has M★ = 100,000 solar masses, b = 3 pc and distance 5 kpc. The three catalogues have α = 0.375 and independently drawn stars. One has no extra mass, one has q = 0.025, and one has dark fraction 0.35. We vary one mass component at a time and marginalise over α with a flat prior on [−0.875, 0.875]. The priors on q and the dark fraction are uniform on [0, 0.10] and [0, 0.75] respectively. Scale, distance, halo shape, cusp prescription and stellar mass stay fixed in the mocks. A separate sensitivity check displaces the assumed centre by 0.06b.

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
