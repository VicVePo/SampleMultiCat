#' Sample size for multinomial logistic regression
#'
#' Calculates the sample size for a multinomial logistic regression model
#' with J nominal categories. Two methods are available: the events per
#' parameter criterion EPPm of de Jong et al. (2019) (\code{method = 'eppm'},
#' the default) and the three minimum sample size criteria of Pate et al.
#' (2023) for prediction model development (\code{method = 'pate'}).
#'
#' @param k Integer. Total number of regression parameters per linear
#'   predictor (degrees of freedom consumed by all predictors). For continuous
#'   variables, count 1 per variable. For categorical variables with m levels,
#'   count m-1. For example: 3 continuous + 1 categorical with 4 levels =
#'   3 + 3 = 6.
#' @param probs Numeric vector. Expected probabilities for each category
#'   (J >= 3). Must sum to 1 (or will be rescaled with a warning).
#' @param EPPm Numeric. Target EPPm (default 20).
#' @param scenarios Logical. If TRUE, returns a table of scenarios for
#'   EPPm = 10, 20, 30, 40, 50 (only for \code{method = 'eppm'}).
#' @param language Character. 'es' or 'en'.
#' @param method Character. \code{'eppm'} (de Jong et al. 2019) or
#'   \code{'pate'} (Pate et al. 2023).
#' @param cstat_pairwise Only for \code{method = 'pate'}. Anticipated pairwise
#'   C-statistics, one for each pair of outcome categories, either as a vector
#'   of length J(J-1)/2 ordered (1,2), (1,3), ..., (1,J), (2,3), ..., (J-1,J),
#'   or as a symmetric J x J matrix. They are converted to Cox-Snell
#'   \eqn{R^2} values with the approach of Riley et al. (2021).
#' @param r2cs_pairwise Only for \code{method = 'pate'}. Alternative to
#'   \code{cstat_pairwise}: anticipated (optimism-adjusted) Cox-Snell
#'   \eqn{R^2} of each pairwise logistic model, in the same format.
#' @param r2_nagelkerke Only for \code{method = 'pate'}. Anticipated
#'   (optimism-adjusted) Nagelkerke \eqn{R^2} of the overall multinomial
#'   model. Defaults to 0.15, the conservative value suggested by
#'   Pate et al. (2023) when no information is available.
#' @param r2cs_overall Only for \code{method = 'pate'}. Alternative to
#'   \code{r2_nagelkerke}: anticipated Cox-Snell \eqn{R^2} of the overall
#'   multinomial model.
#' @param shrinkage Target shrinkage factor for criterion (i) (default 0.9).
#' @param r2_diff Target absolute difference between apparent and adjusted
#'   Nagelkerke \eqn{R^2} for criterion (ii) (default 0.05).
#' @param margin Target margin of error for the overall risk of each category
#'   in criterion (iii) (default 0.05).
#' @param alpha Family-wise significance level of the simultaneous confidence
#'   intervals in criterion (iii) (default 0.05).
#'
#' @return An object of class \code{'SampleMultinomial'} (a list). For
#'   \code{method = 'pate'} it additionally contains \code{criteria} (a data
#'   frame with the sample size required by each criterion and each pair of
#'   categories), \code{N_pate} and, for comparison, \code{N_EPPm}. If
#'   \code{scenarios = TRUE}, a data frame of class
#'   \code{'SampleMultiCatScenarios'}. Nothing is written to the console
#'   unless the object is printed.
#'
#' @details
#' The total number of slope parameters is \eqn{P = (J-1) k}.
#'
#' \strong{EPPm} (de Jong et al. 2019): \eqn{EPPm = n_{min} / P}, with
#' \eqn{n_{min}} the size of the least frequent category, so that
#' \eqn{N = \lceil EPPm \cdot P / p_{min} \rceil}.
#'
#' \strong{Pate et al. (2023)} extend the criteria of Riley et al. to
#' multinomial models:
#' \enumerate{
#'   \item a shrinkage factor of at least \code{shrinkage} in each of the
#'     J(J-1)/2 pairwise ("distinct") logistic regression models:
#'     \eqn{m_{a,b} = k / [(S-1) \ln(1 - R^2_{CS,a,b}/S)]} individuals from
#'     categories a or b, i.e. \eqn{N = m_{a,b} / (p_a + p_b)} in total;
#'   \item a difference of at most \code{r2_diff} between the apparent and
#'     the adjusted Nagelkerke \eqn{R^2} of the overall model;
#'   \item a margin of error of at most \code{margin} for the overall risk of
#'     every category (simultaneous confidence intervals).
#' }
#' The recommended sample size is the largest of the three.
#'
#' Both methods target prediction model development (overfitting and
#' stability). Neither provides power for a specific association.
#'
#' The conversion of a pairwise C-statistic into a Cox-Snell \eqn{R^2}
#' follows Riley et al. (2021): the linear predictor is assumed normal with
#' unit variance in both categories and a mean difference of
#' \eqn{\sqrt{2}\,\Phi^{-1}(C)}. The expected likelihood ratio is obtained here
#' by numerical integration instead of simulation, so results are
#' deterministic and agree with the simulation-based value used by
#' \pkg{pmsampsize} to about three decimals.
#'
#' @references
#' de Jong VMT, Eijkemans MJC, van Calster B, et al. (2019).
#' Sample size considerations and predictive performance of multinomial
#' logistic prediction models. Stat Med 38:1601-1619.
#' \doi{10.1002/sim.8063}
#'
#' Pate A, Riley RD, Collins GS, et al. (2023). Minimum sample size for
#' developing a multivariable prediction model using multinomial logistic
#' regression. Stat Methods Med Res 32:555-571.
#' \doi{10.1177/09622802231151220}
#'
#' Riley RD, Van Calster B, Collins GS (2021). A note on estimating the
#' Cox-Snell R2 from a reported C statistic (AUROC) to inform sample size
#' calculations for developing a prediction model with a binary outcome.
#' Stat Med 40:859-864. \doi{10.1002/sim.8806}
#'
#' @examples
#' # Tumor subtypes: 5 nominal categories
#' # Model: 8 continuous + 2 categorical (3 and 4 levels) = 8 + 2 + 3 = 13
#' probs_tumor <- c(0.40, 0.25, 0.20, 0.10, 0.05)
#' SampleMultinomial(k = 13, probs = probs_tumor, EPPm = 20, language = 'en')
#'
#' # Multiple scenarios
#' SampleMultinomial(k = 13, probs = probs_tumor, scenarios = TRUE,
#'                   language = 'en')
#'
#' # Criteria of Pate et al. (2023): 4 categories, pairwise C-statistics
#' SampleMultinomial(k = 10, probs = c(0.50, 0.20, 0.15, 0.15),
#'                   method = 'pate',
#'                   cstat_pairwise = c(0.75, 0.75, 0.75, 0.75, 0.75, 0.75),
#'                   language = 'en')
#'
#' @export
SampleMultinomial <- function(k,
                              probs,
                              EPPm = 20,
                              scenarios = FALSE,
                              language = 'es',
                              method = c('eppm', 'pate'),
                              cstat_pairwise = NULL,
                              r2cs_pairwise = NULL,
                              r2_nagelkerke = 0.15,
                              r2cs_overall = NULL,
                              shrinkage = 0.9,
                              r2_diff = 0.05,
                              margin = 0.05,
                              alpha = 0.05) {

  .check_language(language)
  method <- match.arg(method)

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
  probs <- .check_probs(probs, language, model = 'multinomial')
  .check_positive(EPPm, 'EPPm', language)

  K     <- length(probs)
  P     <- (K - 1) * k
  p_min <- min(probs)

  if (isTRUE(scenarios)) {
    if (method == 'pate') {
      stop(.tr(language,
               'scenarios = TRUE solo esta disponible con method = "eppm"',
               'scenarios = TRUE is only available with method = "eppm"'),
           call. = FALSE)
    }
    EPPm_vals   <- c(10, 20, 30, 40, 50)
    N_total_vec <- vapply(EPPm_vals, function(e) safe_ceiling(e * P / p_min),
                          numeric(1))
    counts <- t(vapply(N_total_vec, function(N) distribute_counts(N, probs),
                       integer(K)))
    colnames(counts) <- paste0('cat', seq_len(K))

    res <- data.frame(
      EPPm         = EPPm_vals,
      K_categories = rep(K, length(EPPm_vals)),
      k_parameters = rep(k, length(EPPm_vals)),
      parameters   = rep(P, length(EPPm_vals)),
      p_min        = rep(p_min, length(EPPm_vals)),
      N_total      = as.integer(N_total_vec),
      counts,
      row.names    = NULL
    )
    attr(res, 'meta') <- list(model = 'multinomial', J = K, k = k, P = P,
                              p_min = p_min, language = language)
    class(res) <- c('SampleMultiCatScenarios', 'data.frame')
    return(res)
  }

  N_EPPm <- as.integer(safe_ceiling(EPPm * P / p_min))

  pate <- NULL
  if (method == 'pate') {
    pate <- .pate_criteria(k = k, probs = probs,
                           cstat_pairwise = cstat_pairwise,
                           r2cs_pairwise = r2cs_pairwise,
                           r2_nagelkerke = r2_nagelkerke,
                           r2cs_overall = r2cs_overall,
                           shrinkage = shrinkage, r2_diff = r2_diff,
                           margin = margin, alpha = alpha,
                           language = language)
    N_total <- pate$N_pate
  } else {
    N_total <- N_EPPm
  }

  n_cat         <- distribute_counts(N_total, probs)
  EPPm_achieved <- (p_min * N_total) / P

  res <- list(
    design        = .tr(language, 'Desenlace multinomial (nominal)',
                        'Multinomial outcome (nominal)'),
    model         = .tr(language, 'Regresion logistica multinomial',
                        'Multinomial logistic regression'),
    method        = method,
    K_categories  = K,
    k_parameters  = k,
    parameters    = P,
    probs         = probs,
    EPPm_target   = EPPm,
    EPPm_achieved = EPPm_achieved,
    p_min         = p_min,
    N_EPPm        = N_EPPm,
    N_pate        = if (is.null(pate)) NA_integer_ else pate$N_pate,
    N_total       = N_total,
    n_by_category = n_cat,
    criteria      = if (is.null(pate)) NULL else pate$criteria,
    pate          = pate,
    language      = language
  )
  class(res) <- c('SampleMultinomial', 'list')
  res
}


# -----------------------------------------------------------------------------
# Internal: Pate et al. (2023) criteria
# -----------------------------------------------------------------------------

# Sample size for a target shrinkage S given p parameters and Cox-Snell R2
# (Riley et al. 2019, criterion 1)
.n_shrinkage <- function(p, r2cs, S) {
  p / ((S - 1) * log(1 - r2cs / S))
}

# Maximum Cox-Snell R2 for an outcome with category proportions probs
.max_r2cs <- function(probs) {
  1 - exp(2 * sum(probs * log(probs)))
}

# Cox-Snell R2 implied by a C-statistic and an outcome proportion
# (Riley, Van Calster & Collins 2021), by numerical integration
.cstat_to_r2cs <- function(cstat, prev) {
  mu   <- sqrt(2) * stats::qnorm(cstat)
  a    <- log(prev / (1 - prev)) - mu^2 / 2
  f    <- function(x) {
    eta <- a + mu * x
    prev * stats::dnorm(x, mu, 1) * stats::plogis(eta, log.p = TRUE) +
      (1 - prev) * stats::dnorm(x, 0, 1) * stats::plogis(-eta, log.p = TRUE)
  }
  ll_model <- stats::integrate(f, lower = -12, upper = mu + 12,
                               rel.tol = 1e-10, subdivisions = 500L)$value
  ll_null  <- prev * log(prev) + (1 - prev) * log(1 - prev)
  1 - exp(-2 * (ll_model - ll_null))
}

# Turn a vector / matrix of pairwise values into a vector ordered as combn()
.pairwise_vector <- function(x, K, name, language) {
  n_pairs <- K * (K - 1) / 2
  pairs   <- utils::combn(K, 2)
  if (is.matrix(x)) {
    if (!all(dim(x) == K)) {
      stop(.tr(language,
               paste(name, 'debe ser una matriz J x J'),
               paste(name, 'must be a J x J matrix')), call. = FALSE)
    }
    up <- x[t(pairs)]
    lo <- x[t(pairs[2:1, , drop = FALSE])]
    if (any(abs(up - lo) > 1e-8, na.rm = TRUE)) {
      stop(.tr(language,
               paste(name, 'debe ser una matriz simetrica'),
               paste(name, 'must be a symmetric matrix')), call. = FALSE)
    }
    x <- up
  }
  if (!is.numeric(x) || length(x) != n_pairs || anyNA(x)) {
    stop(.tr(language,
             paste0(name, ' debe tener J(J-1)/2 = ', n_pairs,
                    ' valores (uno por par de categorias)'),
             paste0(name, ' must have J(J-1)/2 = ', n_pairs,
                    ' values (one per pair of categories)')), call. = FALSE)
  }
  as.numeric(x)
}

.pate_criteria <- function(k, probs, cstat_pairwise, r2cs_pairwise,
                           r2_nagelkerke, r2cs_overall, shrinkage, r2_diff,
                           margin, alpha, language) {

  K     <- length(probs)
  pairs <- utils::combn(K, 2)

  .check_unit(shrinkage, 'shrinkage', language)
  .check_unit(r2_diff, 'r2_diff', language)
  .check_unit(margin, 'margin', language)
  .check_unit(alpha, 'alpha', language)

  if (is.null(cstat_pairwise) && is.null(r2cs_pairwise)) {
    stop(.tr(language,
             'method = "pate" requiere cstat_pairwise o r2cs_pairwise',
             'method = "pate" requires cstat_pairwise or r2cs_pairwise'),
         call. = FALSE)
  }
  if (!is.null(cstat_pairwise) && !is.null(r2cs_pairwise)) {
    stop(.tr(language,
             'Especifique solo uno: cstat_pairwise o r2cs_pairwise',
             'Specify only one of cstat_pairwise or r2cs_pairwise'),
         call. = FALSE)
  }

  p_pair   <- probs[pairs[1, ]] + probs[pairs[2, ]]
  phi_pair <- probs[pairs[2, ]] / p_pair

  if (!is.null(cstat_pairwise)) {
    cstat <- .pairwise_vector(cstat_pairwise, K, 'cstat_pairwise', language)
    if (any(cstat <= 0.5 | cstat >= 1)) {
      stop(.tr(language,
               'cstat_pairwise debe estar entre 0.5 y 1 (exclusivo)',
               'cstat_pairwise must be between 0.5 and 1 (exclusive)'),
           call. = FALSE)
    }
    r2_pair <- mapply(.cstat_to_r2cs, cstat, phi_pair)
  } else {
    cstat   <- rep(NA_real_, ncol(pairs))
    r2_pair <- .pairwise_vector(r2cs_pairwise, K, 'r2cs_pairwise', language)
    max_pair <- 1 - exp(2 * (phi_pair * log(phi_pair) +
                               (1 - phi_pair) * log(1 - phi_pair)))
    if (any(r2_pair <= 0 | r2_pair >= max_pair)) {
      stop(.tr(language,
               'r2cs_pairwise debe ser > 0 y menor que el R2 de Cox-Snell maximo de cada par',
               'r2cs_pairwise must be > 0 and below the maximum Cox-Snell R2 of each pair'),
           call. = FALSE)
    }
  }
  if (any(r2_pair >= shrinkage)) {
    stop(.tr(language,
             'El R2 de Cox-Snell de algun par es >= shrinkage; revise las entradas',
             'The Cox-Snell R2 of some pair is >= shrinkage; check the inputs'),
         call. = FALSE)
  }

  # Criterion (i): shrinkage in every pairwise logistic model
  m_pair <- .n_shrinkage(k, r2_pair, shrinkage)
  n_pair <- m_pair / p_pair
  N1     <- safe_ceiling(max(n_pair))

  # Criterion (ii): optimism in Nagelkerke R2 of the overall model
  max_r2 <- .max_r2cs(probs)
  if (!is.null(r2cs_overall)) {
    .check_unit(r2cs_overall, 'r2cs_overall', language)
    r2_overall <- r2cs_overall
  } else {
    .check_unit(r2_nagelkerke, 'r2_nagelkerke', language)
    r2_overall <- r2_nagelkerke * max_r2
  }
  if (r2_overall >= max_r2) {
    stop(.tr(language,
             'r2cs_overall supera el R2 de Cox-Snell maximo posible',
             'r2cs_overall exceeds the maximum possible Cox-Snell R2'),
         call. = FALSE)
  }
  S2 <- r2_overall / (r2_overall + r2_diff * max_r2)
  N2 <- safe_ceiling(.n_shrinkage((K - 1) * k, r2_overall, S2))

  # Criterion (iii): precise overall risk in every category
  n_risk <- stats::qchisq(1 - alpha / K, df = 1) * probs * (1 - probs) / margin^2
  N3     <- safe_ceiling(max(n_risk))

  N_pate <- as.integer(max(N1, N2, N3))

  crit_pairs <- data.frame(
    criterion  = 'i',
    target     = paste0(pairs[1, ], ' vs ', pairs[2, ]),
    cstatistic = cstat,
    r2_cs      = r2_pair,
    proportion = p_pair,
    N          = safe_ceiling(n_pair),
    stringsAsFactors = FALSE
  )
  crit_other <- data.frame(
    criterion  = c('ii', 'iii'),
    target     = c('overall R2', paste0('risk cat ', which.max(n_risk))),
    cstatistic = NA_real_,
    r2_cs      = c(r2_overall, NA_real_),
    proportion = c(1, 1),
    N          = c(N2, N3),
    stringsAsFactors = FALSE
  )

  list(
    criteria        = rbind(crit_pairs, crit_other),
    N_criterion_i   = as.integer(N1),
    N_criterion_ii  = as.integer(N2),
    N_criterion_iii = as.integer(N3),
    N_pate          = N_pate,
    binding         = c('i', 'ii', 'iii')[which.max(c(N1, N2, N3))],
    binding_pair    = crit_pairs$target[which.max(n_pair)],
    r2cs_overall    = r2_overall,
    max_r2cs        = max_r2,
    shrinkage       = shrinkage,
    shrinkage_ii    = S2,
    r2_diff         = r2_diff,
    margin          = margin,
    alpha           = alpha
  )
}


#' @export
print.SampleMultinomial <- function(x, ...) {
  lang <- x$language
  es   <- lang == 'es'
  pate <- identical(x$method, 'pate')

  if (pate) {
    cat(.tr(lang,
            '\n=== TAMANO MUESTRAL - LOGISTICA MULTINOMIAL (Pate et al. 2023) ===\n',
            '\n=== SAMPLE SIZE - MULTINOMIAL LOGISTIC (Pate et al. 2023) ===\n'))
  } else {
    cat(.tr(lang,
            '\n=== TAMANO MUESTRAL - LOGISTICA MULTINOMIAL (EPPm) ===\n',
            '\n=== SAMPLE SIZE - MULTINOMIAL LOGISTIC (EPPm) ===\n'))
  }
  cat(.tr(lang, 'Categorias (J):', 'Categories (J):'), x$K_categories, '\n')
  cat(.tr(lang, 'Parametros (k):', 'Parameters (k):'), x$k_parameters, '\n')
  cat(.tr(lang, 'Parametros totales del modelo (P):',
          'Total model parameters (P):'), x$parameters, '\n')
  cat(.tr(lang, 'Proporcion minima esperada (p_min):',
          'Smallest expected proportion (p_min):'), round(x$p_min, 4), '\n')

  if (pate) {
    pt <- x$pate
    cat(.tr(lang, '\nCriterio (i): encogimiento >= ',
            '\nCriterion (i): shrinkage >= '), pt$shrinkage,
        .tr(lang, ' en cada modelo logistico por pares\n',
            ' in every pairwise logistic model\n'), sep = '')
    tab <- x$criteria[x$criteria$criterion == 'i',
                      c('target', 'cstatistic', 'r2_cs', 'proportion', 'N')]
    tab$r2_cs      <- round(tab$r2_cs, 4)
    tab$proportion <- round(tab$proportion, 4)
    if (all(is.na(tab$cstatistic))) tab$cstatistic <- NULL
    names(tab)[1] <- .tr(lang, 'par', 'pair')
    print(tab, row.names = FALSE)
    cat(.tr(lang, '  N criterio (i)  :', '  N criterion (i)  :'),
        pt$N_criterion_i, '\n')
    cat(.tr(lang, 'Criterio (ii): diferencia en R2 de Nagelkerke <= ',
            'Criterion (ii): difference in Nagelkerke R2 <= '), pt$r2_diff,
        ' (R2_CS = ', round(pt$r2cs_overall, 4), ', max = ',
        round(pt$max_r2cs, 4), ')\n', sep = '')
    cat(.tr(lang, '  N criterio (ii) :', '  N criterion (ii) :'),
        pt$N_criterion_ii, '\n')
    cat(.tr(lang, 'Criterio (iii): margen de error del riesgo global <= ',
            'Criterion (iii): margin of error of overall risk <= '),
        pt$margin, '\n', sep = '')
    cat(.tr(lang, '  N criterio (iii):', '  N criterion (iii):'),
        pt$N_criterion_iii, '\n')
  } else {
    cat(.tr(lang, 'EPPm objetivo:', 'Target EPPm:'), x$EPPm_target, '\n')
  }

  cat('----------------------------------------------------------\n')
  cat(.tr(lang, '>>> TAMANO MUESTRAL RECOMENDADO (N_total):',
          '>>> RECOMMENDED TOTAL SAMPLE SIZE (N_total):'), x$N_total, '<<<\n')
  if (pate) {
    cat(.tr(lang, 'Criterio que determina N_total:',
            'Criterion determining N_total:'), paste0('(', x$pate$binding, ')'),
        if (x$pate$binding == 'i') paste0('[', x$pate$binding_pair, ']') else '',
        '\n')
    cat(.tr(lang, 'EPPm resultante con N_total:', 'Resulting EPPm with N_total:'),
        round(x$EPPm_achieved, 2), '\n')
    cat(.tr(lang, paste0('Comparacion: N por EPPm = ', x$EPPm_target, ':'),
            paste0('For comparison: N for EPPm = ', x$EPPm_target, ':')),
        x$N_EPPm, '\n')
  } else {
    cat(.tr(lang, 'EPPm efectivo con N_total:', 'Achieved EPPm with N_total:'),
        round(x$EPPm_achieved, 2), '\n')
  }
  .print_counts(x$n_by_category, lang)

  if (x$N_total > 10000) {
    if (es) {
      cat('\n[AVISO] N_total muy grande (', x$N_total, '). Considere:\n', sep = '')
      cat('        - Fusionar categorias raras\n')
      cat('        - Usar modelo ordinal si tiene sentido clinico\n')
      cat('        - Reducir el numero de parametros\n')
      if (!pate) cat('        - Aceptar un EPPm menor (con cautela)\n')
    } else {
      cat('\n[WARNING] Very large N_total (', x$N_total, '). Consider:\n', sep = '')
      cat('          - Merging rare categories\n')
      cat('          - Using an ordinal model if clinically reasonable\n')
      cat('          - Reducing the number of parameters\n')
      if (!pate) cat('          - Accepting a lower EPPm (with caution)\n')
    }
  }

  cat('\n')
  .note_k(lang)
  if (es) {
    if (pate) {
      cat('      Criterios de Pate et al. (2023) para desarrollo de modelos de\n')
      cat('      prediccion; no proporcionan poder para una asociacion.\n')
    } else {
      cat('      EPPm (de Jong et al. 2019) es una heuristica de planificacion\n')
      cat('      para desarrollo de modelos; no garantiza poder ni calibracion.\n')
      cat('      Para criterios orientados al rendimiento use method = "pate".\n')
    }
  } else {
    if (pate) {
      cat('      Criteria of Pate et al. (2023) for prediction model\n')
      cat('      development; they do not provide power for an association.\n')
    } else {
      cat('      EPPm (de Jong et al. 2019) is a planning heuristic for model\n')
      cat('      development; it does not guarantee power or calibration.\n')
      cat('      For performance-targeted criteria use method = "pate".\n')
    }
  }
  cat('\n')
  invisible(x)
}
