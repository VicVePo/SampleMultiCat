#' Post hoc description of the effective EPP / EPPm of a study
#'
#' Computes the effective events per parameter (EPP, worst cumulative cut)
#' of an ordinal model, or the effective EPPm of a multinomial model, from
#' the observed counts per outcome category of a completed study, and
#' reports the descriptive band in which the value falls.
#'
#' @param observed_counts Numeric vector. Observed counts per category.
#' @param k Integer. Total number of regression parameters (degrees of
#'   freedom consumed by all predictors). For continuous variables, count 1
#'   per variable. For categorical variables with m levels, count m-1.
#' @param model Character. 'ordinal' or 'multinomial'.
#' @param language Character. 'es' or 'en'.
#'
#' @return An object of class \code{'ValidateSample'} (a list) with the
#'   effective EPP (\code{EPP_effective}) or EPPm (\code{EPPm_effective}),
#'   the descriptive band (\code{epp_band}), for ordinal models the effective
#'   sample size \eqn{N (1 - \sum_j p_j^3)} (\code{ESS}) and the inputs. Nothing is written
#'   to the console unless the object is printed.
#'
#' @details
#' The bands (< 10, 10 to < 20, 20 to < 30, >= 30) are purely descriptive
#' intervals of a heuristic quantity. They are \strong{not} a quality rating
#' and must not be read as a verdict on the validity of a published model:
#' EPP ignores effect sizes, the use of penalisation or shrinkage, internal
#' and external validation, and the aim of the study (prediction versus
#' association). Earlier versions of the package (<= 0.5.0) attached
#' evaluative labels ("critical", "caution", "acceptable", "excellent") to
#' these bands; they were removed in version 1.0.0 for this reason.
#'
#' @examples
#' # Ordinal study with 8 regression parameters
#' ValidateSample(observed_counts = c(500, 200, 150, 50), k = 8,
#'                model = 'ordinal', language = 'en')
#'
#' # Multinomial study with 10 regression parameters per linear predictor
#' res <- ValidateSample(observed_counts = c(400, 250, 200, 100, 50), k = 10,
#'                       model = 'multinomial', language = 'en')
#' res$EPPm_effective
#' res$epp_band
#'
#' @export
ValidateSample <- function(observed_counts,
                           k,
                           model = c('ordinal', 'multinomial'),
                           language = 'es') {

  .check_language(language)
  model <- match.arg(model)

  if (missing(k)) {
    stop(.tr(language,
             'Debe especificar k (parametros de regresion)',
             'You must specify k (regression parameters)'), call. = FALSE)
  }
  .check_k(k, language)

  if (missing(observed_counts)) {
    stop(.tr(language, 'Debe especificar observed_counts',
             'You must specify observed_counts'), call. = FALSE)
  }

  counts <- as.numeric(observed_counts)
  if (anyNA(counts) || any(counts < 0)) {
    stop(.tr(language,
             'observed_counts no puede contener valores negativos ni faltantes',
             'observed_counts cannot contain negative or missing values'),
         call. = FALSE)
  }

  N_total <- sum(counts)
  if (N_total <= 0) {
    stop(.tr(language, 'La suma de observed_counts debe ser > 0',
             'The sum of observed_counts must be > 0'), call. = FALSE)
  }

  J <- length(counts)
  if (J < 3) {
    stop(.tr(language,
             'Se requieren al menos 3 categorias',
             'At least 3 categories are required'), call. = FALSE)
  }

  if (model == 'ordinal') {
    cum     <- cumsum(counts)[seq_len(J - 1L)]
    side    <- pmin(cum, N_total - cum)
    n_min   <- min(side)
    EPP_eff <- n_min / k

    res <- list(
      model         = 'ordinal',
      N_total       = N_total,
      J_categories  = J,
      k_parameters  = k,
      n_min         = n_min,
      p_min         = n_min / N_total,
      worst_cut     = which.min(side),
      EPP_effective = EPP_eff,
      epp_band      = .epp_band(EPP_eff, 'EPP'),
      ESS           = N_total * (1 - sum((counts / N_total)^3)),
      ESS_per_parameter = N_total * (1 - sum((counts / N_total)^3)) / k,
      counts        = counts,
      language      = language
    )
  } else {
    P        <- (J - 1) * k
    n_min    <- min(counts)
    EPPm_eff <- n_min / P

    res <- list(
      model          = 'multinomial',
      N_total        = N_total,
      J_categories   = J,
      k_parameters   = k,
      parameters     = P,
      n_min          = n_min,
      p_min          = n_min / N_total,
      EPPm_effective = EPPm_eff,
      epp_band       = .epp_band(EPPm_eff, 'EPPm'),
      counts         = counts,
      language       = language
    )
  }

  class(res) <- c('ValidateSample', 'list')
  res
}


#' @export
print.ValidateSample <- function(x, ...) {
  lang <- x$language
  es   <- lang == 'es'
  ord  <- x$model == 'ordinal'
  lab  <- if (ord) 'EPP' else 'EPPm'

  if (ord) {
    cat(.tr(lang, '\n=== DESCRIPCION POST HOC - MODELO ORDINAL (EPP) ===\n',
            '\n=== POST HOC DESCRIPTION - ORDINAL MODEL (EPP) ===\n'))
  } else {
    cat(.tr(lang, '\n=== DESCRIPCION POST HOC - MODELO MULTINOMIAL (EPPm) ===\n',
            '\n=== POST HOC DESCRIPTION - MULTINOMIAL MODEL (EPPm) ===\n'))
  }
  cat(.tr(lang, 'Muestra total:', 'Total sample:'), x$N_total, '\n')
  cat(.tr(lang, 'Categorias (J):', 'Categories (J):'), x$J_categories, '\n')
  cat(.tr(lang, 'Parametros (k):', 'Parameters (k):'), x$k_parameters, '\n')
  if (ord) {
    cat(.tr(lang, 'Lado menos frecuente del peor corte (n_min):',
            'Less frequent side of the worst cut (n_min):'), x$n_min,
        .tr(lang, paste0('[corte ', x$worst_cut, ']'),
            paste0('[cut ', x$worst_cut, ']')), '\n')
    cat(.tr(lang, 'EPP efectivo (peor corte acumulativo):',
            'Effective EPP (worst cumulative cut):'),
        round(x$EPP_effective, 2), '\n')
    cat(.tr(lang, 'Tamano muestral efectivo (Harrell):',
            'Effective sample size (Harrell):'), round(x$ESS),
        .tr(lang, paste0('[', round(x$ESS_per_parameter, 1), ' por parametro]'),
            paste0('[', round(x$ESS_per_parameter, 1), ' per parameter]')), '\n')
  } else {
    cat(.tr(lang, 'Parametros totales del modelo (P):',
            'Total model parameters (P):'), x$parameters, '\n')
    cat(.tr(lang, 'n minimo de categoria:', 'Minimum category count:'),
        x$n_min, '\n')
    cat(.tr(lang, 'EPPm efectivo:', 'Effective EPPm:'),
        round(x$EPPm_effective, 2), '\n')
  }
  cat(.tr(lang, 'Banda descriptiva:', 'Descriptive band:'), x$epp_band, '\n')

  if (es) {
    cat('\nBandas (solo descriptivas):', lab, '< 10 | 10 a < 20 | 20 a < 30 | >= 30\n')
    cat('\nADVERTENCIA: ', lab, ' es una heuristica. La banda NO es un veredicto\n', sep = '')
    cat('sobre la validez o la calidad del estudio: no considera el tamano de\n')
    cat('los efectos, el uso de penalizacion o encogimiento, la validacion del\n')
    cat('modelo ni el objetivo del analisis (prediccion o asociacion).\n')
    cat('No debe usarse por si sola para juzgar un articulo publicado.\n')
    cat('\nNota: k = parametros de regresion (grados de libertad), no variables.\n\n')
  } else {
    cat('\nBands (descriptive only):', lab, '< 10 | 10 to < 20 | 20 to < 30 | >= 30\n')
    cat('\nCAUTION: ', lab, ' is a heuristic. The band is NOT a verdict on the\n', sep = '')
    cat('validity or quality of the study: it ignores effect sizes, the use of\n')
    cat('penalisation or shrinkage, model validation and the aim of the\n')
    cat('analysis (prediction or association). It must not be used on its own\n')
    cat('to judge a published article.\n')
    cat('\nNote: k = regression parameters (degrees of freedom), not variables.\n\n')
  }
  invisible(x)
}
