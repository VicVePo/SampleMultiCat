test_that("EPPm sample size matches de Jong's definition", {
  res <- SampleMultinomial(k = 10, probs = c(0.50, 0.20, 0.15, 0.15),
                           EPPm = 20)
  expect_s3_class(res, "SampleMultinomial")
  expect_identical(res$method, "eppm")
  expect_equal(res$parameters, 30)
  expect_equal(res$N_total, 4000L)
  expect_equal(res$N_EPPm, 4000L)
  expect_true(is.na(res$N_pate))
  expect_equal(res$n_by_category, c(2000L, 800L, 600L, 600L))
  expect_equal(res$EPPm_achieved, 20)
})

test_that("EPPm scenarios scale linearly", {
  sc <- SampleMultinomial(k = 10, probs = c(0.4, 0.3, 0.2, 0.1),
                          scenarios = TRUE)
  expect_s3_class(sc, "SampleMultiCatScenarios")
  expect_equal(sc$N_total, c(3000L, 6000L, 9000L, 12000L, 15000L))
  expect_equal(rowSums(sc[, paste0("cat", 1:4)]), sc$N_total,
               ignore_attr = TRUE)
  expect_error(SampleMultinomial(k = 10, probs = c(0.4, 0.3, 0.2, 0.1),
                                 scenarios = TRUE, method = "pate",
                                 cstat_pairwise = rep(0.7, 6)))
})

test_that("Pate criteria reproduce the published worked example", {
  # Pate et al. (2023), Section 5: ovarian tumour model, K = 5, Q = 17
  ev    <- c(2557, 186, 176, 467, 120)
  cstat <- c(0.85, 0.92, 0.99, 0.95, 0.75, 0.95, 0.87, 0.87, 0.71, 0.82)
  res <- SampleMultinomial(k = 17, probs = ev / sum(ev), method = "pate",
                           cstat_pairwise = cstat)
  crit <- res$criteria

  # criterion (i): published pairwise values were obtained by simulation
  published <- c(1574, 982, 246, 1067, 7147, 1128, 3629, 2045, 13063, 3813)
  expect_equal(crit$N[crit$criterion == "i"], published, tolerance = 0.01)
  expect_equal(res$pate$N_criterion_i, 13063, tolerance = 0.005)
  expect_identical(res$pate$binding, "i")
  expect_identical(res$pate$binding_pair, "3 vs 5")

  # criteria (ii) and (iii) are deterministic
  expect_equal(res$pate$max_r2cs, 0.841, tolerance = 1e-3)
  expect_equal(res$pate$N_criterion_ii, 1477L)
  expect_equal(res$pate$N_criterion_iii, 524L)

  expect_equal(res$N_total, res$pate$N_pate)
  expect_equal(res$N_pate, max(res$pate$N_criterion_i, 1477L, 524L))
  expect_equal(sum(res$n_by_category), res$N_total)
})

test_that("pairwise inputs can be given as a matrix or as R2 values", {
  probs <- c(0.5, 0.3, 0.2)
  cvec  <- c(0.70, 0.80, 0.75)
  cmat  <- matrix(NA_real_, 3, 3)
  cmat[1, 2] <- cmat[2, 1] <- 0.70
  cmat[1, 3] <- cmat[3, 1] <- 0.80
  cmat[2, 3] <- cmat[3, 2] <- 0.75
  a <- SampleMultinomial(k = 6, probs = probs, method = "pate",
                         cstat_pairwise = cvec)
  b <- SampleMultinomial(k = 6, probs = probs, method = "pate",
                         cstat_pairwise = cmat)
  expect_equal(a$N_total, b$N_total)

  r2 <- a$criteria$r2_cs[1:3]
  d <- SampleMultinomial(k = 6, probs = probs, method = "pate",
                         r2cs_pairwise = r2)
  expect_equal(d$pate$N_criterion_i, a$pate$N_criterion_i)

  # overall Cox-Snell R2 instead of Nagelkerke
  e <- SampleMultinomial(k = 6, probs = probs, method = "pate",
                         cstat_pairwise = cvec,
                         r2cs_overall = 0.15 * a$pate$max_r2cs)
  expect_equal(e$pate$N_criterion_ii, a$pate$N_criterion_ii)
})

test_that("Pate method validates its inputs", {
  probs <- c(0.5, 0.3, 0.2)
  expect_error(SampleMultinomial(k = 6, probs = probs, method = "pate"),
               "cstat_pairwise")
  expect_error(SampleMultinomial(k = 6, probs = probs, method = "pate",
                                 cstat_pairwise = c(0.7, 0.8)))
  expect_error(SampleMultinomial(k = 6, probs = probs, method = "pate",
                                 cstat_pairwise = c(0.7, 0.8, 1.2)))
  expect_error(SampleMultinomial(k = 6, probs = probs, method = "pate",
                                 cstat_pairwise = c(0.7, 0.8, 0.75),
                                 r2cs_pairwise = c(0.1, 0.1, 0.1)))
  expect_error(SampleMultinomial(k = 6, probs = probs, method = "pate",
                                 r2cs_pairwise = c(0.1, 0.1, 0.99)))
  expect_error(SampleMultinomial(k = 6, probs = probs, method = "pate",
                                 cstat_pairwise = c(0.7, 0.8, 0.75),
                                 r2_nagelkerke = 1.2))
})

test_that("building blocks agree with the pmsampsize reference implementation", {
  skip_if_not_installed("pmsampsize")
  # Riley's shrinkage criterion for a binary outcome
  ref <- pmsampsize::pmsampsize(type = "b", csrsquared = 0.2, parameters = 10,
                                prevalence = 0.3)
  expect_equal(ceiling(SampleMultiCat:::.n_shrinkage(10, 0.2, 0.9)),
               unname(ref$results_table["Criteria 1", "Samp_size"]))
  expect_equal(SampleMultiCat:::.max_r2cs(c(0.3, 0.7)), ref$max_r2a,
               tolerance = 1e-3)

  # C-statistic to Cox-Snell R2 (pmsampsize uses simulation, we integrate)
  cs2r2 <- get("cstat2rsq", asNamespace("pmsampsize"))
  skip_on_cran()   # the reference value takes a few seconds to simulate
  for (case in list(c(0.71, 0.405), c(0.80, 0.20))) {
    expect_equal(SampleMultiCat:::.cstat_to_r2cs(case[1], case[2]),
                 cs2r2(case[1], case[2])$R2.coxsnell, tolerance = 0.02)
  }
})

test_that("C-statistic conversion is symmetric and monotone", {
  f <- SampleMultiCat:::.cstat_to_r2cs
  expect_equal(f(0.75, 0.2), f(0.75, 0.8), tolerance = 1e-6)
  r <- vapply(c(0.6, 0.7, 0.8, 0.9), f, numeric(1), prev = 0.3)
  expect_true(all(diff(r) > 0))
  expect_lt(f(0.9, 0.3), SampleMultiCat:::.max_r2cs(c(0.3, 0.7)))
})

test_that("printing works for both methods and languages", {
  res <- SampleMultinomial(k = 10, probs = c(0.5, 0.2, 0.15, 0.15),
                           language = "en")
  expect_output(print(res), "MULTINOMIAL LOGISTIC \\(EPPm\\)")
  out <- paste(capture.output(print(res)), collapse = " ")
  expect_false(grepl("robust|acceptable|\\[OK", out))
  pate <- SampleMultinomial(k = 10, probs = c(0.5, 0.2, 0.15, 0.15),
                            method = "pate", cstat_pairwise = rep(0.75, 6))
  expect_output(print(pate), "Pate et al. 2023")
  expect_output(print(pate), "Criterio \\(i\\)")
  expect_silent(SampleMultinomial(k = 10, probs = c(0.5, 0.2, 0.15, 0.15)))
})
