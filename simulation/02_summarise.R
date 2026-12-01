# =============================================================================
# SampleMultiCat - Summary of the simulation study (tables and figure)
#
# Usage (from the package root, after 01_run_simulation.R):
#   Rscript simulation/02_summarise.R [results_dir]
#
# Requires the SampleMultiCat package to be installed: the script checks that
# the sample sizes simulated under the "worst_cut" rule are exactly those
# returned by SampleOrdinal().
# =============================================================================

args    <- commandArgs(trailingOnly = TRUE)
res_dir <- if (length(args) >= 1) args[1] else file.path("simulation", "results")
res     <- read.csv(file.path(res_dir, "simulation_results.csv"),
                    stringsAsFactors = FALSE)

# -----------------------------------------------------------------------------
# 0. The simulated N of the worst-cut rule is the N returned by the package
# -----------------------------------------------------------------------------
wc <- res[res$rule == "worst_cut", ]
N_pkg <- vapply(seq_len(nrow(wc)), function(i) {
  probs <- as.numeric(strsplit(wc$pi[i], "/")[[1]])
  probs <- probs / sum(probs)
  SampleMultiCat::SampleOrdinal(k = wc$k[i], probs = probs,
                                EPP = wc$EPP_target[i])$N_total
}, numeric(1))
stopifnot(all(N_pkg == wc$N))
cat("Check passed: all", nrow(wc),
    "worst-cut sample sizes equal SampleOrdinal()$N_total\n")

# -----------------------------------------------------------------------------
# 1. Derived quantities
# -----------------------------------------------------------------------------
sum_pi3 <- vapply(res$pi, function(s) {
  p <- as.numeric(strsplit(s, "/")[[1]]); p <- p / sum(p); sum(p^3)
}, numeric(1))
res$spp        <- res$N / res$k                          # subjects per parameter
res$epp_worst  <- res$N * res$p_min / res$k              # worst-cut EPP
res$epp_rarest <- res$N * res$pi_min / res$k             # rarest-category EPP
res$ess_pp     <- res$N * (1 - sum_pi3) / res$k          # Harrell's effective n / k
res$rule_lab   <- paste0(res$rule, "_EPP", res$EPP_target)

fmt_range <- function(x, d = 1) {
  sprintf(paste0("%.", d, "f (%.", d, "f to %.", d, "f)"),
          median(x, na.rm = TRUE), min(x, na.rm = TRUE), max(x, na.rm = TRUE))
}

# -----------------------------------------------------------------------------
# 2. Table S-main: performance by rule (median and range across scenarios)
# -----------------------------------------------------------------------------
summ_rule <- function(d) {
  data.frame(
    scenarios        = nrow(d),
    N                = sprintf("%d (%d to %d)", as.integer(median(d$N)),
                               as.integer(min(d$N)), as.integer(max(d$N))),
    pct_unusable     = fmt_range(d$pct_unusable, 1),
    pct_empty        = fmt_range(d$pct_empty, 1),
    rel_bias_pct     = fmt_range(d$rel_bias_pct, 1),
    rel_rmse_pct     = fmt_range(d$rel_rmse_pct, 0),
    coverage_pct     = fmt_range(d$coverage_pct, 1),
    slope_mean       = fmt_range(d$slope_mean, 2),
    n_slope_ge_090   = sum(d$slope_mean >= 0.90),
    n_bias_le_5      = sum(abs(d$rel_bias_pct) <= 5),
    n_cover_93_97    = sum(d$coverage_pct >= 93 & d$coverage_pct <= 97),
    stringsAsFactors = FALSE
  )
}
rules_main <- c("naive_EPP10", "naive_EPP20", "worst_cut_EPP10", "worst_cut_EPP20")
tab_main <- do.call(rbind, lapply(rules_main, function(r)
  cbind(rule = r, summ_rule(res[res$rule_lab == r, ]))))
write.csv(tab_main, file.path(res_dir, "table_main_by_rule.csv"), row.names = FALSE)

# numeric version (for the manuscript text)
num_rule <- aggregate(
  cbind(N, pct_unusable, pct_empty, rel_bias_pct, rel_rmse_pct, coverage_pct,
        slope_mean, pct_slope_lt_09) ~ rule + EPP_target, data = res,
  FUN = function(x) round(c(median = median(x), min = min(x), max = max(x)), 3))
num_rule <- do.call(data.frame, num_rule)
write.csv(num_rule, file.path(res_dir, "table_main_by_rule_numeric.csv"),
          row.names = FALSE)

# -----------------------------------------------------------------------------
# 3. Worst-cut rule by outcome distribution and signal strength
# -----------------------------------------------------------------------------
wc <- res[res$rule == "worst_cut", ]
tab_pat <- aggregate(
  cbind(N, rel_bias_pct, coverage_pct, slope_mean, pct_slope_lt_09,
        pct_empty, pct_unusable) ~ pattern + signal + EPP_target, data = wc,
  FUN = function(x) round(c(min = min(x), median = median(x), max = max(x)), 3))
tab_pat <- do.call(data.frame, tab_pat)
write.csv(tab_pat, file.path(res_dir, "table_worstcut_by_pattern.csv"),
          row.names = FALSE)

# rare-middle pattern: worst cut versus rarest category
rm_tab <- res[res$pattern == "rare_middle" & res$rule %in% c("worst_cut", "min_cat"),
              c("J", "k", "signal", "rule", "EPP_target", "N", "rel_bias_pct",
                "coverage_pct", "slope_mean", "pct_empty", "pct_unusable")]
write.csv(rm_tab, file.path(res_dir, "table_rare_middle.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 4. Which index tracks performance? (one row per distinct simulation run)
# -----------------------------------------------------------------------------
runs <- res[!duplicated(res$run_id), ]
indices <- c(spp = "Subjects per parameter (N/k)",
             epp_rarest = "Rarest-category EPP (N*min(pi)/k)",
             epp_worst = "Worst-cut EPP (N*p_min/k)",
             ess_pp = "Effective sample size per parameter (N*(1-sum(pi^3))/k)")
outcomes <- list(
  slope_mean   = function(d) d$slope_mean,
  log_rel_rmse = function(d) log(d$rel_rmse_pct),
  abs_rel_bias = function(d) log(abs(d$rel_bias_pct) + 0.1)
)
r2_tab <- do.call(rbind, lapply(names(indices), function(ix) {
  out <- vapply(names(outcomes), function(o) {
    y <- outcomes[[o]](runs)
    x <- log(runs[[ix]])
    ok <- is.finite(y) & is.finite(x)
    # flexible (cubic) relation with the index, separate level per signal
    summary(lm(y[ok] ~ poly(x[ok], 3) + factor(runs$signal[ok])))$adj.r.squared
  }, numeric(1))
  rho <- suppressWarnings(cor(runs[[ix]], runs$slope_mean, method = "spearman",
                              use = "complete.obs"))
  data.frame(index = ix, label = indices[[ix]], t(round(out, 3)),
             spearman_slope = round(rho, 3), stringsAsFactors = FALSE)
}))
write.csv(r2_tab, file.path(res_dir, "table_index_r2.csv"), row.names = FALSE)

# smallest index value above which every scenario attains a target
threshold <- function(ix, target = 0.90) {
  x <- round(runs[[ix]], 6)
  v <- sort(unique(x))
  # smallest observed value v such that every run with index >= v (ties
  # included) satisfies the target
  good <- vapply(v, function(t) all(runs$slope_mean[x >= t] >= target),
                 logical(1))
  if (!any(good)) NA_real_ else v[which(good)[1]]
}
thr <- data.frame(
  index = names(indices),
  all_slope_ge_090_from = vapply(names(indices), threshold, numeric(1), target = 0.90),
  all_slope_ge_085_from = vapply(names(indices), threshold, numeric(1), target = 0.85)
)
write.csv(thr, file.path(res_dir, "table_index_thresholds.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 5. Supplementary table: every scenario
# -----------------------------------------------------------------------------
supp <- res[, c("J", "pattern", "pi", "k", "signal", "rule", "EPP_target", "N",
                "p_min", "pct_nonconv", "pct_extreme", "pct_empty",
                "pct_unusable", "rel_bias_pct", "rel_bias_mcse", "med_bias_pct",
                "rel_rmse_pct", "coverage_pct", "se_ratio", "slope_mean",
                "slope_mcse", "slope_median", "slope_p10", "pct_slope_lt_09")]
supp <- supp[order(supp$J, supp$pattern, supp$k, supp$signal, supp$rule,
                   supp$EPP_target), ]
num <- vapply(supp, is.numeric, logical(1))
supp[num] <- lapply(supp[num], round, 3)
write.csv(supp, file.path(res_dir, "table_supplementary_all_scenarios.csv"),
          row.names = FALSE)

# -----------------------------------------------------------------------------
# 6. Figure: calibration slope against four candidate indices
# -----------------------------------------------------------------------------
draw <- function() {
  op <- par(mfrow = c(2, 2), mar = c(4.2, 4.2, 2.2, 0.8), mgp = c(2.4, 0.7, 0),
            cex = 0.85, las = 1)
  on.exit(par(op))
  cols <- c("0.5" = "#1F78B4", "1.5" = "#E66101")
  pchs <- c(balanced = 16, moderate = 17, rare_extreme = 15, rare_middle = 18)
  labs <- c(spp = "Subjects per parameter, N / k",
            epp_rarest = expression("Rarest-category EPP, " * N %.% min(pi[j]) / k),
            epp_worst = expression("Worst-cut EPP, " * N %.% p[min] / k),
            ess_pp = expression("Effective sample size per parameter, " *
                                  N %.% (1 - sum(pi[j]^3)) / k))
  panels <- c("spp", "epp_rarest", "epp_worst", "ess_pp")
  for (i in seq_along(panels)) {
    ix <- panels[i]
    plot(runs[[ix]], runs$slope_mean, log = "x", type = "n",
         xlab = labs[[ix]], ylab = "Mean calibration slope",
         ylim = c(min(0.3, min(runs$slope_mean, na.rm = TRUE)), 1.02))
    abline(h = c(0.9, 1), lty = c(2, 1), col = "grey55")
    points(runs[[ix]], runs$slope_mean,
           col = adjustcolor(cols[as.character(runs$signal)], 0.75),
           pch = pchs[runs$pattern], cex = 0.9)
    mtext(LETTERS[i], side = 3, adj = 0, line = 0.5, font = 2)
    if (i == 1) {
      legend("bottomright", bty = "n", cex = 0.85,
             legend = c("Var(LP) = 0.5", "Var(LP) = 1.5", "Balanced",
                        "Moderately skewed", "Rare extreme", "Rare middle"),
             col = c(cols, rep("grey30", 4)), pch = c(16, 16, pchs))
    }
  }
}
png(file.path(res_dir, "figure_calibration_slope_by_index.png"),
    width = 2400, height = 2100, res = 300)
draw()
dev.off()

cat("\n--- Performance by rule (median and range across scenarios) ---\n")
print(tab_main, row.names = FALSE)
cat("\n--- Adjusted R2 of performance on each index ---\n")
print(r2_tab[, -2], row.names = FALSE)
cat("\n--- Index value from which all runs reach the slope target ---\n")
print(thr, row.names = FALSE)
cat("\nTables and figure written to", res_dir, "\n")
