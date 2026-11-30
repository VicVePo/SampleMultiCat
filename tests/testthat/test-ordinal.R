test_that("worst-cut EPP sample size matches the closed form", {
  res <- SampleOrdinal(k = 8, probs = c(0.60, 0.20, 0.15, 0.05), EPP = 20)
  expect_s3_class(res, "SampleOrdinal")
  expect_equal(res$p_min, 0.05)
  expect_equal(res$worst_cut, 3L)
  expect_equal(res$N_EPP, 3200L)
  expect_equal(res$N_total, 3200L)
  expect_equal(res$n_by_category, c(1920L, 640L, 480L, 160L))
  expect_equal(res$EPP_achieved, 20)
  expect_identical(res$binding, "EPP")
  # Harrell's effective sample size, N * (1 - sum(pi^3))
  expect_equal(res$ESS, 3200 * (1 - sum(c(0.60, 0.20, 0.15, 0.05)^3)))
  expect_equal(res$ESS_per_parameter, res$ESS / 8)
})

test_that("effective sample size never falls below the information of any cut", {
  # for a binary split p(1-p) = (1 - p^3 - (1-p)^3) / 3; collapsing loses information
  for (p in list(c(0.6, 0.2, 0.15, 0.05), c(0.45, 0.10, 0.45), rep(0.2, 5))) {
    wc  <- SampleMultiCat:::.worst_cut(p)
    ess <- (1 - sum(p^3)) / 3
    expect_true(all(ess >= wc$cum * (1 - wc$cum) - 1e-12))
  }
})

test_that("the worst cut is not necessarily the rarest category", {
  # rare middle category: min(pi) = 0.10 but the worst cut has 0.45
  res <- SampleOrdinal(k = 5, probs = c(0.45, 0.10, 0.45), EPP = 10)
  expect_equal(res$p_min, 0.45)
  expect_equal(res$N_EPP, ceiling(10 * 5 / 0.45))
  # symmetric rare extremes
  res2 <- SampleOrdinal(k = 5, probs = c(0.05, 0.90, 0.05), EPP = 10)
  expect_equal(res2$p_min, 0.05)
  expect_equal(res2$N_EPP, 1000L)
})

test_that("floating-point imprecision does not add one participant", {
  # 1 - 0.9 is not exactly 0.1 in IEEE 754 arithmetic
  expect_equal(SampleOrdinal(k = 6, probs = c(0.40, 0.30, 0.20, 0.10),
                             EPP = 10)$N_total, 600L)
  expect_equal(SampleOrdinal(k = 5, probs = c(0.50, 0.30, 0.20),
                             EPP = 10)$N_total, 250L)
  sc <- SampleOrdinal(k = 6, probs = c(0.40, 0.30, 0.20, 0.10),
                      scenarios = TRUE)
  expect_equal(sc$N_total, c(600L, 1200L, 1800L, 2400L, 3000L))
})

test_that("expected counts always add up to N_total", {
  set.seed(1)
  for (i in 1:50) {
    J <- sample(3:7, 1)
    p <- runif(J, 0.05, 1)
    p <- p / sum(p)
    res <- SampleOrdinal(k = sample(1:20, 1), probs = p,
                         EPP = sample(c(10, 15, 20, 30), 1))
    expect_equal(sum(res$n_by_category), res$N_total)
    expect_gte(res$EPP_achieved, res$EPP_target - 1e-8)
  }
})

test_that("power component agrees with Hmisc::posamsize", {
  probs <- c(0.50, 0.25, 0.15, 0.10)
  res <- SampleOrdinal(k = 5, probs = probs, EPP = 20, OR_min = 1.5)
  ref <- Hmisc::posamsize(p = probs, odds.ratio = 1.5, fraction = 0.5,
                          alpha = 0.05, power = 0.8)
  expect_equal(res$N_power, ceiling(ref$n))
  expect_equal(res$N_EPP, 1000L)
  expect_equal(res$N_total, max(res$N_EPP, res$N_power))
  expect_identical(res$binding, "EPP")

  # a small odds ratio makes power the binding criterion
  res2 <- SampleOrdinal(k = 2, probs = probs, EPP = 10, OR_min = 1.2)
  expect_identical(res2$binding, "power")
  expect_equal(res2$N_total, res2$N_power)
  expect_gt(res2$N_power, res2$N_EPP)
})

test_that("scenario table has the documented structure", {
  sc <- SampleOrdinal(k = 7, probs = c(0.5, 0.2, 0.2, 0.1), scenarios = TRUE,
                      OR_min = 1.5)
  expect_s3_class(sc, "SampleMultiCatScenarios")
  expect_s3_class(sc, "data.frame")
  expect_equal(sc$EPP, c(10, 20, 30, 40, 50))
  expect_true(all(sc$N_total == pmax(sc$N_EPP, sc$N_power)))
  expect_equal(rowSums(sc[, paste0("cat", 1:4)]), sc$N_total,
               ignore_attr = TRUE)
})

test_that("invalid arguments are rejected", {
  p <- c(0.5, 0.3, 0.2)
  expect_error(SampleOrdinal(probs = p), "k")
  expect_error(SampleOrdinal(k = 0, probs = p))
  expect_error(SampleOrdinal(k = 2.5, probs = p))
  expect_error(SampleOrdinal(k = 5))
  expect_error(SampleOrdinal(k = 5, probs = c(0.5, 0.5)))
  expect_error(SampleOrdinal(k = 5, probs = c(0.5, 0.5, 0)))
  expect_error(SampleOrdinal(k = 5, probs = p, EPP = 0))
  expect_error(SampleOrdinal(k = 5, probs = p, OR_min = -1))
  expect_error(SampleOrdinal(k = 5, probs = p, OR_min = 1))
  expect_error(SampleOrdinal(k = 5, probs = p, language = "fr"))
})

test_that("probabilities that do not sum to one are rescaled with a warning", {
  expect_warning(res <- SampleOrdinal(k = 5, probs = c(50, 30, 20)),
                 "reescalado")
  expect_equal(sum(res$probs), 1)
  expect_equal(res$N_total, 500L)
  expect_warning(SampleOrdinal(k = 5, probs = c(50, 30, 20), language = "en"),
                 "rescaled")
})

test_that("computation is silent and printing is bilingual", {
  expect_silent(res_en <- SampleOrdinal(k = 8, probs = c(0.6, 0.2, 0.15, 0.05),
                                        language = "en"))
  expect_output(print(res_en), "RECOMMENDED TOTAL SAMPLE SIZE")
  expect_output(print(res_en), "planning heuristic")
  res_es <- SampleOrdinal(k = 8, probs = c(0.6, 0.2, 0.15, 0.05))
  expect_output(print(res_es), "TAMANO MUESTRAL RECOMENDADO")
  # no evaluative labels in the output
  out <- paste(capture.output(print(res_en)), collapse = " ")
  expect_false(grepl("robust|acceptable|\\[OK", out))
  sc <- SampleOrdinal(k = 8, probs = c(0.6, 0.2, 0.15, 0.05),
                      scenarios = TRUE, language = "en")
  expect_output(print(sc), "SAMPLE SIZE SCENARIOS")
})
