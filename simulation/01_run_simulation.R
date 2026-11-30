# =============================================================================
# SampleMultiCat - Simulation study of the worst-cut EPP criterion
# for proportional odds (cumulative logit) models
#
# Usage (from the package root):
#   Rscript simulation/01_run_simulation.R [n_rep] [n_cores] [out_dir]
#
# Defaults: n_rep = 1000, n_cores = detectCores() - 1,
#           out_dir = simulation/results
#
# Every scenario x sample-size cell uses its own seed (base_seed + cell id),
# so results do not depend on the number of cores.
# Requires: ordinal (fitting), parallel (base R).
# =============================================================================

args    <- commandArgs(trailingOnly = TRUE)
n_rep   <- if (length(args) >= 1) as.integer(args[1]) else 1000L
n_cores <- if (length(args) >= 2) as.integer(args[2]) else
  max(1L, parallel::detectCores() - 1L)
out_dir <- if (length(args) >= 3) args[3] else file.path("simulation", "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

base_seed <- 20261130L
n_val     <- 10000L      # size of the independent validation sample
n_big     <- 200000L     # Monte Carlo sample used to calibrate the intercepts

# -----------------------------------------------------------------------------
# 1. Factors
# -----------------------------------------------------------------------------
patterns <- list(
  "3" = list(balanced     = rep(1 / 3, 3),
             moderate     = c(0.50, 0.30, 0.20),
             rare_extreme = c(0.70, 0.25, 0.05),
             rare_middle  = c(0.45, 0.10, 0.45)),
  "4" = list(balanced     = rep(0.25, 4),
             moderate     = c(0.40, 0.30, 0.20, 0.10),
             rare_extreme = c(0.60, 0.20, 0.15, 0.05),
             rare_middle  = c(0.40, 0.10, 0.10, 0.40)),
  "5" = list(balanced     = rep(0.20, 5),
             moderate     = c(0.35, 0.25, 0.20, 0.12, 0.08),
             rare_extreme = c(0.55, 0.20, 0.15, 0.07, 0.03),
             rare_middle  = c(0.35, 0.12, 0.06, 0.12, 0.35))
)
k_values      <- c(4L, 8L, 12L)
signal_values <- c(0.5, 1.5)        # variance of the true linear predictor
epp_values    <- c(10, 20)

safe_ceiling <- function(x) ceiling(round(x, 8))

worst_cut <- function(probs) {
  cp <- cumsum(probs)[-length(probs)]
  min(pmin(cp, 1 - cp))
}

# Sample-size rules compared
#   worst_cut : N = EPP * k / p_min           (package recommendation)
#   naive     : N = EPP * k                   (EPP applied to the total N)
#   min_cat   : N = EPP * k / min(pi_j)       (rarest category as "events")
grid <- list()
id <- 0L
for (Jc in names(patterns)) for (pat in names(patterns[[Jc]])) {
  probs <- patterns[[Jc]][[pat]]
  for (k in k_values) for (v in signal_values) {
    pm <- worst_cut(probs)
    Ns <- c()
    for (e in epp_values) {
      Ns <- rbind(Ns,
                  data.frame(rule = "worst_cut", EPP = e,
                             N = safe_ceiling(e * k / pm)),
                  data.frame(rule = "naive", EPP = e, N = e * k),
                  data.frame(rule = "min_cat", EPP = e,
                             N = safe_ceiling(e * k / min(probs))))
    }
    for (i in seq_len(nrow(Ns))) {
      id <- id + 1L
      grid[[id]] <- data.frame(cell = id, J = as.integer(Jc), pattern = pat,
                               k = k, signal = v, rule = Ns$rule[i],
                               EPP_target = Ns$EPP[i], N = Ns$N[i],
                               p_min = pm, pi_min = min(probs),
                               stringsAsFactors = FALSE)
    }
  }
}
grid <- do.call(rbind, grid)

# A (scenario, N) pair shared by two rules is simulated once
grid$scenario <- with(grid, paste(J, pattern, k, signal, sep = "|"))
grid$run_key  <- with(grid, paste(scenario, N, sep = "|"))
runs <- grid[!duplicated(grid$run_key), ]
runs$run_id <- seq_len(nrow(runs))
grid$run_id <- runs$run_id[match(grid$run_key, runs$run_key)]

cat("Rule cells:", nrow(grid), "| distinct simulation runs:", nrow(runs),
    "| replicates:", n_rep, "| cores:", n_cores, "\n")

# -----------------------------------------------------------------------------
# 2. One simulation run (all replicates of one scenario at one N)
# -----------------------------------------------------------------------------
run_cell <- function(i, runs, patterns, n_rep, n_val, n_big, base_seed) {
  r     <- runs[i, ]
  J     <- r$J
  k     <- r$k
  N     <- r$N
  probs <- patterns[[as.character(J)]][[r$pattern]]

  # --- true coefficients: half continuous N(0,1), half binary Bernoulli(0.5);
  #     every predictor has the same effect per SD; Var(linear predictor) = signal
  k_cont <- k / 2
  k_bin  <- k / 2
  beta   <- c(rep(sqrt(r$signal / k), k_cont), rep(2 * sqrt(r$signal / k), k_bin))

  gen_X <- function(n) {
    X <- cbind(matrix(rnorm(n * k_cont), n, k_cont),
               matrix(rbinom(n * k_bin, 1, 0.5), n, k_bin))
    colnames(X) <- paste0("x", seq_len(k))
    X
  }

  # --- thresholds calibrated so that the marginal distribution equals probs
  #     (scenario-level seed: identical truth for every N of the same scenario)
  set.seed(base_seed + 100000L +
             sum(utf8ToInt(paste(r$J, r$pattern, r$k, r$signal))))
  lp_big <- drop(gen_X(n_big) %*% beta)
  cum    <- cumsum(probs)[-J]
  alpha  <- vapply(cum, function(cp)
    uniroot(function(a) mean(plogis(a - lp_big)) - cp,
            interval = c(-15, 15), tol = 1e-10)$root, numeric(1))

  gen_y <- function(lp) findInterval(lp + rlogis(length(lp)), alpha) + 1L

  # --- independent validation sample (fixed within the run)
  set.seed(base_seed + 500000L + r$run_id)
  X_val <- gen_X(n_val)
  y_val <- factor(gen_y(drop(X_val %*% beta)), levels = seq_len(J))

  # --- replicates
  set.seed(base_seed + r$run_id)
  res <- matrix(NA_real_, n_rep, 5 + 2 * k)
  colnames(res) <- c("error", "nonconv", "extreme", "empty", "slope",
                     paste0("b", seq_len(k)), paste0("se", seq_len(k)))

  for (rep_i in seq_len(n_rep)) {
    X  <- gen_X(N)
    y  <- gen_y(drop(X %*% beta))
    nl <- length(unique(y))
    res[rep_i, "empty"] <- as.numeric(nl < J)
    if (nl < 2) {
      res[rep_i, c("error", "nonconv", "extreme")] <- c(1, 1, 0)
      next
    }
    dat <- data.frame(y = factor(y), X)
    fit <- tryCatch(suppressWarnings(ordinal::clm(y ~ ., data = dat)),
                    error = function(e) NULL)
    if (is.null(fit)) {
      res[rep_i, c("error", "nonconv", "extreme")] <- c(1, 1, 0)
      next
    }
    b  <- fit$beta[colnames(X)]
    vc <- tryCatch(suppressWarnings(vcov(fit)), error = function(e) NULL)
    se <- if (is.null(vc)) rep(NA_real_, k) else
      suppressWarnings(sqrt(diag(vc))[colnames(X)])
    code    <- fit$convergence$code
    nonconv <- !isTRUE(code == 0) || any(!is.finite(b)) || any(!is.finite(se))
    extreme <- any(abs(b) > 10, na.rm = TRUE) || any(se > 20, na.rm = TRUE)

    slope <- NA_real_
    if (all(is.finite(b))) {
      lp_val <- drop(X_val %*% b)
      fv <- tryCatch(suppressWarnings(
        ordinal::clm(y_val ~ lp_val)), error = function(e) NULL)
      if (!is.null(fv)) slope <- unname(fv$beta["lp_val"])
    }
    res[rep_i, ] <- c(0, as.numeric(nonconv), as.numeric(extreme),
                      res[rep_i, "empty"], slope, b, se)
  }

  # --- summaries
  usable <- res[, "error"] == 0 & res[, "nonconv"] == 0 & res[, "extreme"] == 0
  usable[is.na(usable)] <- FALSE
  B  <- res[usable, paste0("b", seq_len(k)), drop = FALSE]
  SE <- res[usable, paste0("se", seq_len(k)), drop = FALSE]
  nu <- sum(usable)
  beta_mat <- matrix(beta, nrow = nu, ncol = k, byrow = TRUE)

  rel_bias_j   <- if (nu > 0) colMeans(B) / beta - 1 else rep(NA_real_, k)
  med_bias_j   <- if (nu > 0) apply(B, 2, median) / beta - 1 else rep(NA_real_, k)
  cover        <- if (nu > 0) abs(B - beta_mat) <= qnorm(0.975) * SE else NA
  rel_rmse_j   <- if (nu > 0) sqrt(colMeans((B - beta_mat)^2)) / beta else rep(NA_real_, k)
  se_ratio_j   <- if (nu > 1) colMeans(SE) / apply(B, 2, sd) else rep(NA_real_, k)
  sl           <- res[usable, "slope"]
  # pooled relative error across coefficients (for the Monte Carlo SE)
  pooled_rel   <- if (nu > 0) rowMeans(B / beta_mat - 1) else NA_real_

  data.frame(
    run_id          = r$run_id,
    n_rep           = n_rep,
    n_usable        = nu,
    pct_nonconv     = 100 * mean(res[, "nonconv"] == 1, na.rm = TRUE),
    pct_extreme     = 100 * mean(res[, "extreme"] == 1, na.rm = TRUE),
    pct_empty       = 100 * mean(res[, "empty"] == 1, na.rm = TRUE),
    pct_unusable    = 100 * (1 - nu / n_rep),
    rel_bias_pct    = 100 * mean(rel_bias_j),
    rel_bias_mcse   = if (nu > 1) 100 * sd(pooled_rel) / sqrt(nu) else NA_real_,
    rel_bias_max    = 100 * rel_bias_j[which.max(abs(rel_bias_j))][1],
    med_bias_pct    = 100 * mean(med_bias_j),
    rel_rmse_pct    = 100 * mean(rel_rmse_j),
    coverage_pct    = if (nu > 0) 100 * mean(cover) else NA_real_,
    coverage_min    = if (nu > 0) 100 * min(colMeans(cover)) else NA_real_,
    se_ratio        = mean(se_ratio_j),
    slope_mean      = mean(sl, na.rm = TRUE),
    slope_median    = median(sl, na.rm = TRUE),
    slope_sd        = sd(sl, na.rm = TRUE),
    slope_mcse      = sd(sl, na.rm = TRUE) / sqrt(sum(!is.na(sl))),
    slope_p10       = unname(quantile(sl, 0.10, na.rm = TRUE)),
    pct_slope_lt_09 = 100 * mean(sl < 0.9, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

# -----------------------------------------------------------------------------
# 3. Run
# -----------------------------------------------------------------------------
t0 <- Sys.time()
ord <- order(runs$N, decreasing = TRUE)          # heaviest runs first
if (n_cores > 1) {
  cl <- parallel::makeCluster(n_cores)
  out <- parallel::parLapplyLB(cl, ord, run_cell, runs = runs,
                               patterns = patterns, n_rep = n_rep,
                               n_val = n_val, n_big = n_big,
                               base_seed = base_seed, chunk.size = 1)
  parallel::stopCluster(cl)
} else {
  out <- lapply(ord, run_cell, runs = runs, patterns = patterns, n_rep = n_rep,
                n_val = n_val, n_big = n_big, base_seed = base_seed)
}
out <- do.call(rbind, out)
elapsed <- difftime(Sys.time(), t0, units = "mins")

results <- merge(grid[, c("cell", "run_id", "J", "pattern", "k", "signal",
                          "rule", "EPP_target", "N", "p_min", "pi_min")],
                 out, by = "run_id")
results <- results[order(results$cell), ]
results$pi <- vapply(seq_len(nrow(results)), function(i)
  paste(round(patterns[[as.character(results$J[i])]][[results$pattern[i]]], 4),
        collapse = "/"), character(1))

write.csv(results, file.path(out_dir, "simulation_results.csv"), row.names = FALSE)
writeLines(c(
  paste("date:", format(Sys.time(), "%Y-%m-%d %H:%M")),
  paste("n_rep:", n_rep), paste("n_cores:", n_cores),
  paste("n_val:", n_val), paste("base_seed:", base_seed),
  paste("elapsed_min:", round(as.numeric(elapsed), 1)),
  paste("R:", R.version.string),
  paste("ordinal:", as.character(utils::packageVersion("ordinal")))
), file.path(out_dir, "simulation_session.txt"))

cat("Done in", round(as.numeric(elapsed), 1), "min. Results in", out_dir, "\n")
