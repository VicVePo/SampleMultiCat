# SampleMultiCat

<!-- badges: start -->
[![R-CMD-check](https://github.com/VicVePo/SampleMultiCat/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/VicVePo/SampleMultiCat/actions/workflows/R-CMD-check.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/VicVePo/SampleMultiCat/blob/main/LICENSE.md)
<!-- DOI badge: add after the first Zenodo release, e.g.
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX) -->
<!-- badges: end -->

Bilingual (English/Spanish) R package for sample size calculation in regression
models with polytomous outcomes: proportional odds (ordinal) and multinomial
logistic regression.

**Version 1.0.0** - see [NEWS.md](https://github.com/VicVePo/SampleMultiCat/blob/main/NEWS.md) for the list of changes.

## What the package does

| Function | Model | Criterion | Aim |
|---|---|---|---|
| `SampleOrdinal()` | Proportional odds | Events per parameter at the worst cumulative cut (heuristic proposed by the authors); Harrell's effective sample size is reported alongside | Model development |
| `SampleOrdinal(OR_min = )` | Proportional odds, two groups | Whitehead (1993), via `Hmisc::posamsize()` | Association (power) |
| `SampleMultinomial()` | Multinomial logistic | EPPm (de Jong et al. 2019) | Model development |
| `SampleMultinomial(method = "pate")` | Multinomial logistic | Three criteria of Pate et al. (2023): shrinkage in every pairwise model, optimism in Nagelkerke R2, precision of the overall risks | Prediction model development |
| `ValidateSample()` | Either | Effective EPP / EPPm from observed counts, reported in descriptive bands | Post hoc description |

All functions return S3 objects (printing is done by `print()` methods), accept
`language = "es"` (default) or `"en"`, and the planning functions can produce a
scenario table (`scenarios = TRUE`).

## Scope: prediction versus association

The criteria answer different design questions.

- `N_EPP` (ordinal), EPPm and the criteria of Pate et al. (multinomial) are meant
  for studies that **develop a multivariable model**. They aim to limit
  overfitting and unstable estimates; they give no power for a specific
  coefficient.
- For an **association** aim, what matters is precision or power for the effect
  of interest. `SampleOrdinal(OR_min = )` gives Whitehead's sample size for an
  unadjusted two-group comparison under proportional odds.

When both are requested the output reports them separately and states which one
determines the recommended sample size.

## The ordinal criterion is a heuristic

No performance-targeted, closed-form criterion (of the Riley et al. type) has
been published for proportional odds models; Pate et al. (2023) note that their
multinomial criteria can be applied to an ordinal outcome only as a conservative
approximation. The worst-cut rule implemented here,

```
N_EPP = ceiling(EPP * k / p_min),   p_min = min_j min{ P(Y <= j), P(Y > j) }
```

is our own proposal. It was evaluated in a simulation study (72 scenarios, 1000
replicates each; code and results in [`simulation/`](https://github.com/VicVePo/SampleMultiCat/tree/main/simulation)).

Median (minimum to maximum) across the 72 scenarios:

| Sample size rule | N | Relative bias of the coefficients, % | Coverage of 95% CI, % | Mean calibration slope | Scenarios with slope >= 0.90 |
|---|---|---|---|---|---|
| Naive, N = 10k | 80 (40 to 120) | 12.7 (8.5 to 22.2) | 93.8 (93.0 to 95.6) | 0.59 (0.40 to 0.76) | 0/72 |
| Naive, N = 20k | 160 (80 to 240) | 5.7 (2.8 to 10.1) | 94.3 (93.8 to 95.0) | 0.79 (0.60 to 0.88) | 0/72 |
| Worst cut, EPP = 10 | 400 (89 to 4000) | 1.9 (0.0 to 7.5) | 94.7 (94.1 to 95.6) | 0.92 (0.71 to 1.01) | 44/72 |
| Worst cut, EPP = 20 | 800 (178 to 8000) | 0.8 (0.0 to 4.2) | 94.9 (94.3 to 95.5) | 0.96 (0.85 to 1.04) | 64/72 |

What the simulation shows:

- Applying EPP to the total sample size (N = EPP x k) is inadequate for ordinal
  outcomes: marked overfitting and, with a rare extreme category, up to 36% of
  samples with an empty category.
- The worst-cut rule with EPP = 20 gave stable estimation, nominal coverage and
  a mean calibration slope of at least 0.85 in every scenario. EPP = 10 was not
  enough when the outcome was balanced or had rare middle categories.
- The worst-cut EPP is **not** the best indicator of performance. The effective
  sample size per parameter, `N * (1 - sum(probs^3)) / k`, explained (together
  with the strength of the predictors) 93% of the variation in the calibration
  slope between scenarios, against 70% for the worst-cut EPP. The rule is more demanding than necessary when an extreme
  category is rare, and least protective when the worst cut is close to an even
  split. `SampleOrdinal()` therefore reports both quantities.
- As orientation (maximum likelihood, weak to moderate predictors): the mean
  calibration slope was at least 0.85 in every scenario with an effective sample
  size per parameter of about 50 or more, and at least 0.90 with about 90 or
  more. These are not thresholds; they depend on the strength of the predictors.

## What is `k`?

`k` is the number of **regression parameters** (degrees of freedom used by the
predictors), not the number of variables.

| Variable type | How to count |
|---|---|
| Continuous (linear) | 1 parameter |
| Categorical with m levels | m - 1 parameters |
| Spline / polynomial / interaction | one per additional term |

Example: 3 continuous variables + 1 categorical variable with 4 levels gives
`k = 3 + (4 - 1) = 6`. In a multinomial model with J categories the total number
of slope parameters is `(J - 1) * k`.

## Installation

```r
# install.packages("remotes")
remotes::install_github("VicVePo/SampleMultiCat")
```

## Examples

```r
library(SampleMultiCat)

# Ordinal model: 4 ordered categories, 8 parameters, EPP = 20
SampleOrdinal(k = 8, probs = c(0.60, 0.20, 0.15, 0.05), EPP = 20, language = "en")

# Ordinal model plus power for a minimum odds ratio (association aim)
SampleOrdinal(k = 5, probs = c(0.50, 0.25, 0.15, 0.10), EPP = 20, OR_min = 1.5,
              language = "en")

# Scenario table (EPP = 10, 20, 30, 40, 50)
SampleOrdinal(k = 6, probs = c(0.40, 0.30, 0.20, 0.10), scenarios = TRUE,
              language = "en")

# Multinomial model, EPPm rule
SampleMultinomial(k = 10, probs = c(0.50, 0.20, 0.15, 0.15), EPPm = 20,
                  language = "en")

# Multinomial model, criteria of Pate et al. (2023):
# anticipated C-statistic for each pair of categories (order: 1-2, 1-3, 1-4, 2-3, 2-4, 3-4)
SampleMultinomial(k = 10, probs = c(0.50, 0.20, 0.15, 0.15), method = "pate",
                  cstat_pairwise = rep(0.75, 6), language = "en")

# Post hoc description of a completed study
ValidateSample(observed_counts = c(180, 170, 100), k = 12, model = "ordinal",
               language = "en")

# Results can be stored and reused
res <- SampleOrdinal(k = 8, probs = c(0.60, 0.20, 0.15, 0.05))
res$N_total
res$n_by_category
```

### EPPm versus the criteria of Pate et al.

| Scenario | Outcome distribution (%) | k | Pairwise C | N, EPPm = 10 | N, EPPm = 20 | N, Pate | EPPm at N, Pate |
|---|---|---|---|---|---|---|---|
| A | 33/33/33 | 8 | 0.70 | 480 | 960 | 833 | 17.4 |
| B | 33/33/33 | 8 | 0.80 | 480 | 960 | 510 | 10.6 |
| C | 50/20/15/15 | 10 | 0.75 | 2000 | 4000 | 1448 | 7.2 |
| D | 50/20/15/15 | 10 | 0.85 | 2000 | 4000 | 684 | 3.4 |
| E | 40/25/20/10/5 | 13 | 0.75 | 10400 | 20800 | 4202 | 4.0 |
| F (worked example of Pate et al.) | 73/5/5/13/3 | 17 | 0.71-0.99 | 19868 | 39735 | 13064 | 6.6 |

The published value for scenario F is 13 063; the difference of one participant
arises because the package converts C-statistics to Cox-Snell R2 by numerical
integration instead of simulation. Reproduce with `simulation/03_eppm_vs_pate.R`.

## `ValidateSample()` does not rate study quality

The function reports the effective EPP/EPPm of a completed study and the band in
which it falls (`< 10`, `10 to < 20`, `20 to < 30`, `>= 30`). The bands are
descriptive. Earlier versions attached labels such as "critical" or "excellent";
these were removed in version 1.0.0 because a fixed cut-off cannot establish
whether a published model is valid: EPP ignores effect sizes, penalisation or
shrinkage, validation and the aim of the analysis.

## Comparison with existing tools

| Tool | Outcome / model | Aim | Multivariable ordinal model | Multinomial model |
|---|---|---|---|---|
| `pmsampsize` (R, Stata) | Continuous, binary, time-to-event | Prediction model development (Riley et al.) | No | No |
| `Hmisc::posamsize()`, `popower()` | Ordinal, two groups | Association (power; Whitehead) | No | No |
| `artcat` (Stata) | Ordinal, trial arms | Association (power) | No | No |
| Code of Pate et al. (R scripts) | Multinomial logistic | Prediction model development | No | Yes (scripts, not a package) |
| **SampleMultiCat** | Ordinal and multinomial | Model development; association (ordinal) | Yes (heuristic) | Yes (EPPm and Pate et al.) |

## Software quality

- Unit tests with `testthat` (closed-form results, argument validation, bilingual
  output, agreement with `Hmisc::posamsize()`, `pmsampsize` and the published
  worked example of Pate et al.): `devtools::test()`.
- Continuous integration: `R CMD check` on Windows, macOS and Linux
  ([workflow](https://github.com/VicVePo/SampleMultiCat/blob/main/.github/workflows/R-CMD-check.yaml)).
- Reproducible simulation study: `simulation/01_run_simulation.R`,
  `simulation/02_summarise.R`.

## Limitations

- EPP-type rules are heuristics; they do not guarantee calibration, shrinkage or
  power.
- The ordinal functions assume proportional odds; the package does not check the
  assumption and does not cover partial proportional odds models.
- Independent observations are assumed (no clustering, weighting or complex
  sampling); penalised estimation and variable selection are not considered.
- The criteria of Pate et al. need anticipated pairwise C-statistics (or
  Cox-Snell R2 values), which may not be available at the design stage.

## Citation

```r
citation("SampleMultiCat")
```

## References

- de Jong VMT, et al. Sample size considerations and predictive performance of
  multinomial logistic prediction models. Stat Med. 2019;38(9):1601-1619.
  doi:10.1002/sim.8063
- Harrell FE Jr. Regression Modeling Strategies. 2nd ed. Springer; 2015.
- Pate A, et al. Minimum sample size for developing a multivariable prediction
  model using multinomial logistic regression. Stat Methods Med Res.
  2023;32(3):555-571. doi:10.1177/09622802231151220
- Peduzzi P, et al. A simulation study of the number of events per variable in
  logistic regression analysis. J Clin Epidemiol. 1996;49(12):1373-1379.
- Riley RD, et al. Calculating the sample size required for developing a clinical
  prediction model. BMJ. 2020;368:m441. doi:10.1136/bmj.m441
- Riley RD, Van Calster B, Collins GS. A note on estimating the Cox-Snell R2 from
  a reported C statistic (AUROC). Stat Med. 2021;40(4):859-864.
  doi:10.1002/sim.8806
- Whitehead J. Sample size calculations for ordered categorical data. Stat Med.
  1993;12(24):2257-2271. doi:10.1002/sim.4780122404

## Author

Victor J. Vera-Ponce ([ORCID](https://orcid.org/0000-0003-4075-9049))

## License

MIT. See [LICENSE.md](https://github.com/VicVePo/SampleMultiCat/blob/main/LICENSE.md).
