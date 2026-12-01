# =============================================================================
# SampleMultiCat - EPPm (de Jong et al. 2019) versus the criteria of
# Pate et al. (2023) in illustrative multinomial scenarios
#
# Usage (from the package root):  Rscript simulation/03_eppm_vs_pate.R
# =============================================================================
library(SampleMultiCat)

res_dir <- file.path("simulation", "results")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

iota <- c(2557, 186, 176, 467, 120)   # worked example of Pate et al. (2023)

scenarios <- list(
  list(id = "A", label = "3 balanced categories",
       probs = rep(1 / 3, 3), k = 8, cstat = rep(0.70, 3)),
  list(id = "B", label = "3 balanced categories",
       probs = rep(1 / 3, 3), k = 8, cstat = rep(0.80, 3)),
  list(id = "C", label = "4 categories (Case 2)",
       probs = c(0.50, 0.20, 0.15, 0.15), k = 10, cstat = rep(0.75, 6)),
  list(id = "D", label = "4 categories (Case 2)",
       probs = c(0.50, 0.20, 0.15, 0.15), k = 10, cstat = rep(0.85, 6)),
  list(id = "E", label = "5 categories, rare category",
       probs = c(0.40, 0.25, 0.20, 0.10, 0.05), k = 13, cstat = rep(0.75, 10)),
  list(id = "F", label = "Worked example of Pate et al. (2023)",
       probs = iota / sum(iota), k = 17,
       cstat = c(0.85, 0.92, 0.99, 0.95, 0.75, 0.95, 0.87, 0.87, 0.71, 0.82))
)

tab <- do.call(rbind, lapply(scenarios, function(s) {
  e10 <- SampleMultinomial(k = s$k, probs = s$probs, EPPm = 10)
  e20 <- SampleMultinomial(k = s$k, probs = s$probs, EPPm = 20)
  pt  <- SampleMultinomial(k = s$k, probs = s$probs, method = "pate",
                           cstat_pairwise = s$cstat)
  data.frame(
    scenario    = s$id,
    description = s$label,
    probs       = paste(sprintf("%.3f", s$probs), collapse = "/"),
    J           = length(s$probs),
    k           = s$k,
    P           = (length(s$probs) - 1) * s$k,
    cstat       = if (length(unique(s$cstat)) == 1) sprintf("%.2f", s$cstat[1])
                  else sprintf("%.2f to %.2f", min(s$cstat), max(s$cstat)),
    N_EPPm10    = e10$N_total,
    N_EPPm20    = e20$N_total,
    N_pate_i    = pt$pate$N_criterion_i,
    N_pate_ii   = pt$pate$N_criterion_ii,
    N_pate_iii  = pt$pate$N_criterion_iii,
    N_pate      = pt$N_total,
    binding     = pt$pate$binding,
    EPPm_at_pate = round(pt$EPPm_achieved, 1),
    stringsAsFactors = FALSE
  )
}))

write.csv(tab, file.path(res_dir, "table_eppm_vs_pate.csv"), row.names = FALSE)
print(tab, row.names = FALSE)
