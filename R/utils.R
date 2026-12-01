#' Safe ceiling that handles floating-point imprecision
#'
#' Rounds the input to 8 decimal places before applying \code{ceiling()},
#' preventing off-by-one errors caused by IEEE 754 floating-point
#' arithmetic (e.g. \code{ceiling(60 / 0.09999999...)} returning 601
#' instead of 600).
#'
#' @param x Numeric value.
#' @return Numeric (ceiling of x after rounding to 8 decimals).
#' @keywords internal
#' @noRd
safe_ceiling <- function(x) {
  ceiling(round(x, 8))
}


#' Distribute N into integer counts preserving proportions
#'
#' Largest-remainder allocation of a total N into integer counts per
#' category, ensuring \code{sum(counts) == N} exactly.
#'
#' @param N Total sample size.
#' @param probs Vector of probabilities (must sum to 1).
#' @return Integer vector of counts per category.
#' @keywords internal
#' @noRd
distribute_counts <- function(N, probs) {
  raw_counts <- N * probs
  n_floor    <- floor(round(raw_counts, 8))
  remainder  <- as.integer(round(N - sum(n_floor)))

  if (remainder > 0) {
    frac      <- raw_counts - n_floor
    idx_order <- order(frac, decreasing = TRUE)
    idx       <- idx_order[seq_len(remainder)]
    n_floor[idx] <- n_floor[idx] + 1
  }

  as.integer(n_floor)
}


# Bilingual message helper ----------------------------------------------------
.tr <- function(language, es, en) {
  if (identical(language, 'es')) es else en
}


# Argument checks -------------------------------------------------------------
.check_language <- function(language) {
  if (!is.character(language) || length(language) != 1L ||
      !language %in% c('es', 'en')) {
    stop('language must be "es" or "en"', call. = FALSE)
  }
  invisible(TRUE)
}

.check_k <- function(k, language) {
  if (!is.numeric(k) || length(k) != 1L || is.na(k) || k <= 0 ||
      k != round(k)) {
    stop(.tr(language,
             'k debe ser un entero positivo (parametros de regresion, no variables)',
             'k must be a positive integer (regression parameters, not variables)'),
         call. = FALSE)
  }
  invisible(TRUE)
}

.check_probs <- function(probs, language, model = c('ordinal', 'multinomial')) {
  model <- match.arg(model)
  if (!is.numeric(probs) || anyNA(probs) || any(probs <= 0)) {
    stop(.tr(language,
             'probs debe ser numerico y > 0 en todas las categorias',
             'probs must be numeric and > 0 in all categories'),
         call. = FALSE)
  }
  if (length(probs) < 3L) {
    stop(if (model == 'ordinal') {
      .tr(language,
          'Se requieren al menos 3 categorias para un modelo ordinal',
          'At least 3 categories are required for an ordinal model')
    } else {
      .tr(language,
          'Se requieren al menos 3 categorias para un modelo multinomial',
          'At least 3 categories are required for a multinomial model')
    }, call. = FALSE)
  }
  s <- sum(probs)
  if (abs(s - 1) > 1e-6) {
    probs <- probs / s
    warning(.tr(language,
                'probs no sumaba 1. Se ha reescalado para que sume 1.',
                'probs did not sum to 1. It has been rescaled to sum to 1.'),
            call. = FALSE)
  }
  probs
}

.check_positive <- function(x, name, language) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x <= 0) {
    stop(.tr(language,
             paste(name, 'debe ser un numero positivo'),
             paste(name, 'must be a positive number')),
         call. = FALSE)
  }
  invisible(TRUE)
}

.check_unit <- function(x, name, language) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x <= 0 || x >= 1) {
    stop(.tr(language,
             paste(name, 'debe estar entre 0 y 1 (exclusivo)'),
             paste(name, 'must be between 0 and 1 (exclusive)')),
         call. = FALSE)
  }
  invisible(TRUE)
}


# Descriptive EPP band (no quality judgement) ---------------------------------
.epp_band <- function(x, label = 'EPP') {
  if (x < 10) {
    paste(label, '< 10')
  } else if (x < 20) {
    paste('10 <=', label, '< 20')
  } else if (x < 30) {
    paste('20 <=', label, '< 30')
  } else {
    paste(label, '>= 30')
  }
}


# Worst cumulative cut of an ordinal distribution ------------------------------
.worst_cut <- function(probs) {
  J   <- length(probs)
  cum <- cumsum(probs)[seq_len(J - 1L)]
  q   <- pmin(cum, 1 - cum)
  list(cum = cum, q = q, p_min = min(q), which = which.min(q))
}


# Shared console notes --------------------------------------------------------
.note_k <- function(language) {
  if (language == 'es') {
    cat('Nota: k = parametros de regresion (grados de libertad), no variables.\n')
    cat('      Continuas: 1 parametro por variable.\n')
    cat('      Categoricas: (numero de niveles - 1) parametros.\n')
  } else {
    cat('Note: k = regression parameters (degrees of freedom), not variables.\n')
    cat('      Continuous: 1 parameter per variable.\n')
    cat('      Categorical: (number of levels - 1) parameters.\n')
  }
}

.print_counts <- function(n_cat, language) {
  cat(.tr(language, 'Frecuencia esperada por categoria:\n',
          'Expected counts per category:\n'))
  for (j in seq_along(n_cat)) {
    cat('  Cat', j, ':', n_cat[j], '\n')
  }
}
