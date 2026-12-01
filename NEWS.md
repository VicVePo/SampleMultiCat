# SampleMultiCat 1.0.0

First tagged release (v1.0.0) on GitHub, prepared to CRAN standards.

## New features

* `SampleMultinomial()` gains `method = "pate"`, which implements the three
  minimum sample size criteria of Pate et al. (2023) for multinomial
  prediction models: (i) shrinkage in every pairwise logistic model,
  (ii) optimism in the Nagelkerke R2 of the overall model and (iii) precision
  of the overall risk of each category. Inputs are pairwise C-statistics
  (`cstat_pairwise`) or pairwise Cox-Snell R2 values (`r2cs_pairwise`). The
  implementation reproduces the worked example of the original article.
* `SampleOrdinal()` now returns the index of the worst cumulative cut
  (`worst_cut`), the table of all cuts (`cut_table`) and which criterion
  determined `N_total` (`binding`).
* `SampleOrdinal()` and `ValidateSample()` (ordinal model) also report the
  effective sample size of the ordinal outcome, `N * (1 - sum(probs^3))`
  (Harrell 2015), and its ratio to `k` (`ESS`, `ESS_per_parameter`).
* A simulation study of the worst-cut EPP criterion for proportional odds
  models (72 scenarios, 1000 replicates) is distributed in the `simulation/`
  folder of the repository. The worst-cut rule with EPP = 20 gave stable
  estimation and limited overfitting, unlike the naive rule N = EPP x k, but
  the effective sample size per parameter tracked model performance more
  closely than the worst-cut EPP; both are reported.

## Breaking changes

* `ValidateSample()` no longer returns `risk_level` with evaluative labels
  ("critical", "caution", "acceptable", "excellent"). It returns `epp_band`,
  a purely descriptive interval ("EPP < 10", "10 <= EPP < 20",
  "20 <= EPP < 30", "EPP >= 30"), and its printed output carries an explicit
  caution against using EPP alone to judge a published study.
* The evaluative messages (`[X]`, `[!]`, `[OK]`, `[OK+]`) were removed from
  the output of `SampleOrdinal()` and `SampleMultinomial()`.
* All functions now return their result visibly and write to the console
  only through their `print()` methods. Assigning the result
  (`x <- SampleOrdinal(...)`) is silent.

## Documentation

* The documentation distinguishes the two aims the package serves: EPP-type
  criteria (and the Pate criteria) for model development, and the
  power-based calculation (`OR_min`, Whitehead 1993) for association studies.
* The ordinal worst-cut criterion is documented as a heuristic proposed by
  the package authors, with a pointer to the simulation evidence.

## Infrastructure

* Unit tests with testthat (edition 3), including cross-checks against
  `Hmisc::posamsize()`, `pmsampsize` and the published worked example of
  Pate et al. (2023).
* Continuous integration with GitHub Actions (R CMD check on Windows, macOS
  and Linux).
* `CITATION`, `CITATION.cff` and `.zenodo.json` metadata.

# SampleMultiCat 0.5.0

* Fixed a floating-point precision bug: `ceiling()` on imprecise divisions
  (e.g. `60 / 0.0999...`) produced N + 1 instead of N. Sample sizes are now
  computed with `ceiling(round(x, 8))`.
* The label of `k` changed from "Predictors" to "Parameters".
* Unified the category symbol to J in both models; renamed EPV to EPP and
  EPVm to EPPm for consistency with k = parameters.
