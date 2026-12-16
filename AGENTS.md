# Research guidance

Use these principles when extending an analysis, reviewing a result or updating
the report. Keep numerical findings in the reports and generated tables so this
guide stays useful when the data or models change.

## Start with the scientific question

- Define the quantity being estimated, the population it describes and what
  observation could change the conclusion. Distinguish catalogue recovery,
  measurement quality and eligibility for the final analysis.
- Check primary papers, survey validation, release documentation and available
  code before building a new approximation. Record the equation or figure,
  release, units, filters and range over which it was tested. Check its predictions
  on the target sample, especially where the calibration has few examples.
- For stellar dynamics, compare the assumptions and derivation with Binney's
  *Stellar Dynamics for Physicists*. Explain any discrepancy and follow the
  book for the dynamical argument when methods conflict. Use survey documentation
  for instrument behaviour and catalogue definitions.

## Trace what enters the sample

- Keep a reference population before applying cuts. Record counts and
  denominators at every step, including missing measurements and ambiguous
  associations. A missing membership estimate is different from a low estimate.
  State which stars the reference population might itself miss.
- Before matching catalogues, check epochs, coordinate frames, units and
  identifiers. Test match tolerances, duplicate assignments and chance matches.
  Distinguish the distance between two stars from the disagreement between two
  measurements of the same star.
- Examine recovery by brightness, radius, neighbour separation and contrast.
  Look for errors in small but influential groups even when totals agree.
  Compare independent measurements on the same objects where possible.
- Separate measured probabilities, published benchmarks and assumed stress
  tests. Apply each loss once. An artificial-source test measures the recovery
  of the images and procedure that actually processed the sources.

## Match the inference to the observing process

- State what the likelihood conditions on. A motion fit at fixed positions
  cannot by itself estimate missing stars or spatial segregation. Explain what
  cancels under conditioning and which normalisation still depends on the model.
- Simulate cuts on the quantities actually used for selection. For cuts on
  measured motion, add correlated measurement errors first. Include the
  selection probability and its model-dependent integral when correcting
  the velocity likelihood. Integrate out unobserved components where possible.
- Check whether an apparent physical trend can arise from measurement errors,
  contamination, catalogue matching or sample selection. Distinguish a trend
  in measured speed from a claim about true speed.

## Validate the comparison

- Hold out data in a way that respects shared errors, such as sky regions.
  Report which preprocessing was shared and whether diagnostics influenced
  model choice. A check used to tune the model becomes a development check.
- For paired experiments reuse the same objects, noise and random draws while
  changing the assumption under study. Compare a common decision threshold
  and separately calibrated thresholds when both questions matter.
- Keep threshold calibration separate from evaluation. Measure false alarms
  and recovery of known signals. Use the same statistic and fitting procedure
  on observed and simulated data. Recalibrate when the statistic changes.
- Check limiting cases, numerical convergence and independent random
  realisations. Distinguish simulation counting uncertainty from uncertainty
  in the fitted selection, measurement errors and physical model.

## Make the result reproducible and readable

- Save queries, release identifiers, input checksums, seeds, commands and
  machine-readable outputs. Keep the original comparison available. Replay
  representative trials and verify the reported numbers against saved results.
- Lead with the conclusion and its limits. Define symbols, units and statistics
  where used. Show the equation, a worked example and the relevant figure or
  table on the same page. Link directly to supporting code and data.
- Report how much worse plausible alternatives fit, including the null model.
  A best fit alone does not establish a detection. Explain what a null result
  could miss, and state which model family any limit applies to.
- When publishing, check figure paths, equations and links on each branch.
  Verify the remote revisions and public files after pushing. Keep credentials,
  local machine paths and private data out of published changes.
