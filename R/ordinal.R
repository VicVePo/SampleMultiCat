#' Sample size for proportional odds ordinal logistic regression
#'
#' Calculates the sample size for a proportional odds (cumulative logit)
#' model with J ordered categories using an events-per-parameter (EPP)
#' criterion evaluated at the most unbalanced cumulative cut-point
#' ("worst cut"). Optionally adds a power-based calculation for a minimum
#' odds ratio through \code{\link[Hmisc]{posamsize}}.
#'
#' @param k Integer. Total number of regression parameters in the model
#'   (degrees of freedom consumed by all predictors). For continuous variables,
#'   count 1 per variable. For categorical variables with m levels, count m-1.
#'   For example: 3 continuous + 1 categorical with 4 levels = 3 + 3 = 6.
#' @param probs Numeric vector. Expected probabilities for each ordered category
#'   (length J >= 3). Must sum to 1 (or will be rescaled with a warning).
#' @param EPP Numeric. Target events per parameter (default 20).
#' @param OR_min Numeric or NULL. Minimum odds ratio of interest. If supplied,
#'   a power-based sample size is also computed (association aim).
#' @param power Numeric. Desired power for the OR_min component (default 0.80).
#' @param alpha Numeric. Two-sided significance level (default 0.05).
#' @param fraction Numeric. Fraction of subjects in group 1 for
#'   \code{Hmisc::posamsize} (default 0.5).
#' @param scenarios Logical. If TRUE, returns a table of scenarios for
#'   EPP = 10, 20, 30, 40, 50.
#' @param language Character. 'es' (Spanish) or 'en' (English).
#'
#' @return An object of class \code{'SampleOrdinal'} (a list) with, among
#'   others, the elements \code{N_EPP}, \code{N_power}, \code{N_total},
#'   \code{p_min}, \code{worst_cut}, \code{EPP_achieved}, \code{ESS}
#'   (effective sample size), \code{ESS_per_parameter} and
#'   \code{n_by_category}. If \code{scenarios = TRUE}, a data frame of class
#'   \code{'SampleMultiCatScenarios'}. Both have \code{print} methods; nothing
#'   is written to the console unless the object is printed.
#'
#' @details
#' \strong{Worst-cut criterion.} The proportional odds model can be read as
#' J-1 cumulative dichotomisations sharing one coefficient vector. For each
#' cut j, \eqn{p_j = \min\{P(Y \le j), P(Y > j)\}} and
#' \eqn{p_{min} = \min_j p_j}. The EPP-based sample size is
#' \deqn{N_{EPP} = \lceil EPP \cdot k / p_{min} \rceil .}
#' This is a planning heuristic proposed by the package authors. No
#' closed-form, performance-targeted criterion (of the kind available for
#' binary, continuous, time-to-event and multinomial outcomes) has been
#' published for ordinal models. A simulation study distributed with the
#' package sources (folder \code{simulation/} of the repository; 72
#' scenarios, 1000 replicates) documents the operating characteristics of
#' this rule. With maximum likelihood estimation, EPP = 20 at the worst cut
#' gave a median relative bias of the coefficients below 1 percent, nominal
#' coverage and a mean calibration slope of at least 0.85 in every scenario
#' (at least 0.90 in 64 of 72), whereas the naive rule N = 20k gave a
#' median calibration slope of 0.79. The rule is more demanding than
#' necessary when an extreme category is rare and least protective when the
#' worst cut is close to an even split.
#'
#' \strong{Effective sample size.} As complementary information the output
#' reports the effective sample size of an ordinal outcome,
#' \eqn{m = N (1 - \sum_j \pi_j^3)} (Harrell 2015; Whitehead 1993), and its
#' ratio to k. Under proportional odds the information about the regression
#' coefficients is proportional to m rather than to the size of the worst
#' cut, so the worst-cut rule is conservative for the coefficients when the
#' outcome distribution is skewed. In the simulation study the effective
#' sample size per parameter tracked model performance more closely than the
#' worst-cut EPP (adjusted R-squared for the calibration slope 0.93 versus
#' 0.70); the mean calibration slope was at least 0.85 in every scenario
#' with about 50 or more, and at least 0.90 with about 90 or more. These
#' figures depend on the strength of the predictors and are given as
#' orientation, not as thresholds.
#'
#' \strong{Two different aims.} \code{N_EPP} addresses model stability and
#' overfitting when a multivariable model is developed (prediction aim). It
#' says nothing about power. \code{N_power} addresses a different aim: the
#' power of a two-group comparison to detect \code{OR_min} under proportional
#' odds (Whitehead 1993), without covariate adjustment. When both are
#' requested, \code{N_total} is the larger of the two and \code{binding}
#' reports which one determined it.
#'
#' The parameter \code{k} must reflect the total degrees of freedom consumed
#' by all predictors, not simply the number of variables: a model with 2
#' continuous variables and 1 categorical variable with 5 levels requires
#' k = 2 + 4 = 6, not k = 3.
#'
#' @references
#' Peduzzi P, Concato J, Kemper E, Holford TR, Feinstein AR (1996).
#' A simulation study of the number of events per variable in logistic
#' regression analysis. J Clin Epidemiol 49:1373-1379.
#' \doi{10.1016/S0895-4356(96)00236-3}
#'
#' Whitehead J (1993). Sample size calculations for ordered categorical data.
#' Stat Med 12:2257-2271. \doi{10.1002/sim.4780122404}
#'
#' Harrell FE (2015). Regression Modeling Strategies. Springer.
#' \doi{10.1007/978-3-319-19425-7}
#'
#' @examples
#' # Depression scale: none, mild, moderate, severe
#' # Model with 5 continuous + 1 categorical (3 levels) = 5 + 2 = 7 parameters
#' probs_dep <- c(0.50, 0.20, 0.20, 0.10)
#' SampleOrdinal(k = 7, probs = probs_dep, EPP = 20, language = 'en')
#'
#' # With the power component (association aim)
#' res <- SampleOrdinal(k = 7, probs = probs_dep, EPP = 20, OR_min = 1.5,
#'                      language = 'en')
#' res$N_EPP
#' res$N_power
#'
#' # Multiple scenarios
#' SampleOrdinal(k = 7, probs = probs_dep, scenarios = TRUE, language = 'en')
#'
#' @export
SampleOrdinal <- function(k,
                          probs,
                          EPP = 20,
                          OR_min = NULL,
                          power = 0.8,
                          alpha = 0.05,
                          fraction = 0.5,
                          scenarios = FALSE,
                          language = 'es') {

  .check_language(language)

  if (missing(k)) {
    stop(.tr(language,
             'Debe especificar k (parametros de regresion)',
             'You must specify k (regression parameters)'), call. = FALSE)
  }
  .check_k(k, language)

  if (missing(probs)) {
    stop(.tr(language,
             'Debe especificar probs (vector de probabilidades)',
             'You must specify probs (vector of probabilities)'), call. = FALSE)
  }
  probs <- .check_probs(probs, language, model = 'ordinal')
  .check_positive(EPP, 'EPP', language)

  J     <- length(probs)
  wc    <- .worst_cut(probs)
  p_min <- wc$p_min

  cut_table <- data.frame(
    cut          = seq_len(J - 1L),
    P_le         = wc$cum,
    P_gt         = 1 - wc$cum,
    smaller_side = wc$q
  )

  N_power      <- NA_integer_
  power_object <- NULL

  if (!is.null(OR_min)) {
    .check_positive(OR_min, 'OR_min', language)
    if (isTRUE(all.equal(OR_min, 1))) {
      stop(.tr(language, 'OR_min debe ser distinto de 1',
               'OR_min must differ from 1'), call. = FALSE)
    }
    .check_unit(power, 'power', language)
    .check_unit(alpha, 'alpha', language)
    .check_unit(fraction, 'fraction', language)

    power_object <- Hmisc::posamsize(
      p          = probs,
      odds.ratio = OR_min,
      fraction   = fraction,
      alpha      = alpha,
      power      = power
    )
    N_power <- as.integer(safe_ceiling(power_object$n))
  }

  if (isTRUE(scenarios)) {
    EPP_vals  <- c(10, 20, 30, 40, 50)
    N_EPP_vec <- vapply(EPP_vals, function(e) safe_ceiling(e * k / p_min),
                        numeric(1))
    N_power_vec <- rep(N_power, length(EPP_vals))
    N_total_vec <- if (is.null(OR_min)) N_EPP_vec else pmax(N_EPP_vec, N_power_vec)

    counts <- t(vapply(N_total_vec, function(N) distribute_counts(N, probs),
                       integer(J)))
    colnames(counts) <- paste0('cat', seq_len(J))

    res <- data.frame(
      EPP     = EPP_vals,
      N_EPP   = as.integer(N_EPP_vec),
      N_power = N_power_vec,
      N_total = as.integer(N_total_vec),
      p_min   = rep(p_min, length(EPP_vals)),
      counts,
      row.names = NULL
    )
    attr(res, 'meta') <- list(model = 'ordinal', J = J, k = k, p_min = p_min,
                              OR_min = OR_min, power = power, alpha = alpha,
                              language = language)
    class(res) <- c('SampleMultiCatScenarios', 'data.frame')
    return(res)
  }

  N_EPP   <- as.integer(safe_ceiling(EPP * k / p_min))
  N_total <- if (is.null(OR_min)) N_EPP else max(N_EPP, N_power)
  binding <- if (is.null(OR_min)) 'EPP' else if (N_power > N_EPP) 'power' else 'EPP'

  n_cat        <- distribute_counts(N_total, probs)
  EPP_achieved <- (p_min * N_total) / k
  ESS          <- N_total * (1 - sum(probs^3))

  res <- list(
    design        = .tr(language,
                        'Modelo con desenlace ordinal (odds proporcionales)',
                        'Model with ordinal outcome (proportional odds)'),
    model         = .tr(language,
                        'Regresion logistica ordinal (odds proporcionales)',
                        'Proportional odds ordinal logistic regression'),
    J_categories  = J,
    k_parameters  = k,
    probs         = probs,
    EPP_target    = EPP,
    EPP_achieved  = EPP_achieved,
    p_min         = p_min,
    worst_cut     = wc$which,
    cut_table     = cut_table,
    OR_min        = OR_min,
    power         = if (!is.null(OR_min)) power else NA_real_,
    alpha         = if (!is.null(OR_min)) alpha else NA_real_,
    fraction      = if (!is.null(OR_min)) fraction else NA_real_,
    N_EPP         = N_EPP,
    N_power       = N_power,
    N_total       = N_total,
    binding       = binding,
    ESS           = ESS,
    ESS_per_parameter = ESS / k,
    n_by_category = n_cat,
    power_object  = power_object,
    language      = language
  )
  class(res) <- c('SampleOrdinal', 'list')
  res
}


#' @export
print.SampleOrdinal <- function(x, ...) {
  lang <- x$language
  es   <- lang == 'es'
  has_power <- !is.null(x$OR_min)

  cat(.tr(lang,
          '\n=== TAMANO MUESTRAL - MODELO ORDINAL (ODDS PROPORCIONALES) ===\n',
          '\n=== SAMPLE SIZE - ORDINAL MODEL (PROPORTIONAL ODDS) ===\n'))
  cat(.tr(lang, 'Categorias (J):', 'Categories (J):'), x$J_categories, '\n')
  cat(.tr(lang, 'Parametros (k):', 'Parameters (k):'), x$k_parameters, '\n')
  cat(.tr(lang, 'EPP objetivo:', 'Target EPP:'), x$EPP_target, '\n')
  cat(.tr(lang, 'p_min (peor corte acumulativo):',
          'p_min (worst cumulative cut):'), round(x$p_min, 4),
      .tr(lang, paste0('[corte ', x$worst_cut, ']'),
          paste0('[cut ', x$worst_cut, ']')), '\n')
  cat(.tr(lang, 'Tamano por EPP (N_EPP):', 'EPP-based size (N_EPP):'),
      x$N_EPP, '\n')
  if (has_power) {
    cat('OR_min:', x$OR_min, ' | Power:', x$power, ' | Alpha:', x$alpha, '\n')
    cat(.tr(lang, 'Tamano por poder (N_power):', 'Power-based size (N_power):'),
        x$N_power, '\n')
  }
  cat('----------------------------------------------------------\n')
  cat(.tr(lang, '>>> TAMANO MUESTRAL RECOMENDADO (N_total):',
          '>>> RECOMMENDED TOTAL SAMPLE SIZE (N_total):'), x$N_total, '<<<\n')
  if (has_power) {
    cat(.tr(lang, 'Criterio que determina N_total:',
            'Criterion determining N_total:'),
        if (x$binding == 'EPP') 'EPP' else .tr(lang, 'poder', 'power'), '\n')
  }
  cat(.tr(lang, 'EPP efectivo con N_total:', 'Achieved EPP with N_total:'),
      round(x$EPP_achieved, 2), '\n')
  cat(.tr(lang, 'Tamano muestral efectivo (Harrell):',
          'Effective sample size (Harrell):'), round(x$ESS),
      .tr(lang, paste0('[', round(x$ESS_per_parameter, 1), ' por parametro]'),
          paste0('[', round(x$ESS_per_parameter, 1), ' per parameter]')), '\n')
  .print_counts(x$n_by_category, lang)

  if (x$N_total > 10000) {
    if (es) {
      cat('\n[AVISO] N_total muy grande (', x$N_total, '). Considere:\n', sep = '')
      cat('        - Fusionar categorias raras\n')
      cat('        - Reducir el numero de parametros\n')
      cat('        - Aceptar un EPP menor (con cautela)\n')
    } else {
      cat('\n[WARNING] Very large N_total (', x$N_total, '). Consider:\n', sep = '')
      cat('          - Merging rare categories\n')
      cat('          - Reducing the number of parameters\n')
      cat('          - Accepting a lower EPP (with caution)\n')
    }
  }

  cat('\n')
  .note_k(lang)
  if (es) {
    cat('      N_EPP es una heuristica de planificacion para el desarrollo de\n')
    cat('      modelos (estabilidad/sobreajuste) en el peor corte acumulativo;\n')
    cat('      no garantiza poder, calibracion ni un encogimiento especifico.\n')
    if (has_power) {
      cat('      N_power (Whitehead 1993) responde a otro objetivo: poder para\n')
      cat('      detectar OR_min en una comparacion de dos grupos sin ajuste.\n')
    } else {
      cat('      Para estudios de asociacion, especifique OR_min (poder).\n')
    }
  } else {
    cat('      N_EPP is a planning heuristic for model development\n')
    cat('      (stability/overfitting) at the worst cumulative cut; it does not\n')
    cat('      guarantee power, calibration or a specific shrinkage.\n')
    if (has_power) {
      cat('      N_power (Whitehead 1993) serves a different aim: power to\n')
      cat('      detect OR_min in an unadjusted two-group comparison.\n')
    } else {
      cat('      For association studies, specify OR_min (power).\n')
    }
  }
  cat('\n')
  invisible(x)
}


#' @export
print.SampleMultiCatScenarios <- function(x, ...) {
  meta <- attr(x, 'meta')
  tab  <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  if (is.null(meta)) {
    print(tab, row.names = FALSE)
    return(invisible(x))
  }
  lang <- meta$language
  es   <- lang == 'es'

  if (meta$model == 'ordinal') {
    cat(.tr(lang,
            '\nESCENARIOS DE TAMANO MUESTRAL - MODELO ORDINAL (ODDS PROPORCIONALES)\n',
            '\nSAMPLE SIZE SCENARIOS - ORDINAL MODEL (PROPORTIONAL ODDS)\n'))
    cat(.tr(lang, 'Categorias (J):', 'Categories (J):'), meta$J, '\n')
    cat(.tr(lang, 'Parametros (k):', 'Parameters (k):'), meta$k, '\n')
    cat(.tr(lang, 'p_min (peor corte acumulativo):',
            'p_min (worst cumulative cut):'), round(meta$p_min, 4), '\n')
    if (!is.null(meta$OR_min)) {
      cat(.tr(lang, 'OR_min para componente de poder:',
              'OR_min for power component:'), meta$OR_min, '\n')
      cat(.tr(lang, 'Power objetivo:', 'Target power:'), meta$power,
          ' | Alpha:', meta$alpha, '\n')
    }
    cat('\n')
    print(tab, row.names = FALSE)
    if (es) {
      cat('\nNota: N_EPP = heuristica de estabilidad/sobreajuste (desarrollo de modelos);\n')
      cat('      N_power = poder para OR_min (asociacion; dos grupos, sin ajuste).\n')
      cat('      N_total es el maximo de ambos criterios.\n')
      cat('      Se asume odds proporcionales; si se viola, considerar modelos\n')
      cat('      de odds proporcionales parciales o modelos multinomiales.\n')
      cat('      k = parametros de regresion (grados de libertad), no variables.\n\n')
    } else {
      cat('\nNote: N_EPP = stability/overfitting heuristic (model development);\n')
      cat('      N_power = power for OR_min (association; two groups, unadjusted).\n')
      cat('      N_total is the maximum of both criteria.\n')
      cat('      Proportional odds are assumed; if violated, consider partial\n')
      cat('      proportional odds or multinomial models.\n')
      cat('      k = regression parameters (degrees of freedom), not variables.\n\n')
    }
  } else {
    cat(.tr(lang,
            '\nESCENARIOS DE TAMANO MUESTRAL - LOGISTICA MULTINOMIAL (EPPm)\n',
            '\nSAMPLE SIZE SCENARIOS - MULTINOMIAL LOGISTIC (EPPm)\n'))
    cat(.tr(lang, 'Categorias (J):', 'Categories (J):'), meta$J, '\n')
    cat(.tr(lang, 'Parametros (k):', 'Parameters (k):'), meta$k, '\n')
    cat(.tr(lang, 'Parametros totales del modelo (P):',
            'Total model parameters (P):'), meta$P, '\n')
    cat(.tr(lang, 'Proporcion minima esperada (p_min):',
            'Smallest expected proportion (p_min):'), round(meta$p_min, 4), '\n\n')
    print(tab, row.names = FALSE)
    if (es) {
      cat('\nNota: EPPm es una heuristica de estabilidad/sobreajuste;\n')
      cat('      no garantiza un poder especifico.\n')
      cat('      k = parametros de regresion (grados de libertad), no variables.\n\n')
    } else {
      cat('\nNote: EPPm is a stability/overfitting heuristic;\n')
      cat('      it does not guarantee a specific power.\n')
      cat('      k = regression parameters (degrees of freedom), not variables.\n\n')
    }
  }
  invisible(x)
}
