#' SampleMultiCat: sample size for ordinal and multinomial regression models
#'
#' Sample size calculations for regression models with polytomous outcomes,
#' with bilingual (English/Spanish) output.
#'
#' @section Main functions:
#' \describe{
#'   \item{\code{\link{SampleOrdinal}}}{Proportional odds ordinal logistic
#'     regression: events per parameter at the worst cumulative cut, with an
#'     optional power-based calculation (Whitehead 1993).}
#'   \item{\code{\link{SampleMultinomial}}}{Multinomial logistic regression:
#'     EPPm criterion (de Jong et al. 2019) or the three criteria of
#'     Pate et al. (2023).}
#'   \item{\code{\link{ValidateSample}}}{Descriptive post hoc summary of the
#'     effective EPP/EPPm of a completed study.}
#' }
#'
#' @section Scope:
#' EPP-type criteria and the criteria of Pate et al. address the development
#' of multivariable (prediction) models. For association studies, precision
#' or power is the relevant target; \code{SampleOrdinal(OR_min = )} provides
#' a power-based calculation for a two-group comparison.
#'
#' @keywords internal
#' @importFrom stats qnorm dnorm plogis integrate qchisq
#' @importFrom utils combn
"_PACKAGE"
