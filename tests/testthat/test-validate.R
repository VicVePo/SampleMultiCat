test_that("effective EPP of an ordinal study uses the worst cumulative cut", {
  res <- ValidateSample(observed_counts = c(180, 170, 100), k = 12,
                        model = "ordinal")
  expect_s3_class(res, "ValidateSample")
  expect_equal(res$N_total, 450)
  expect_equal(res$n_min, 100)
  expect_equal(res$worst_cut, 2L)
  expect_equal(res$EPP_effective, 100 / 12)
  expect_identical(res$epp_band, "EPP < 10")
  expect_equal(res$ESS, 450 * (1 - sum((c(180, 170, 100) / 450)^3)))
  expect_equal(res$ESS_per_parameter, res$ESS / 12)
})

test_that("effective EPPm of a multinomial study uses the rarest category", {
  res <- ValidateSample(observed_counts = c(400, 250, 200, 100, 50), k = 10,
                        model = "multinomial")
  expect_equal(res$parameters, 40)
  expect_equal(res$n_min, 50)
  expect_equal(res$EPPm_effective, 50 / 40)
  expect_identical(res$epp_band, "EPPm < 10")
})

test_that("bands are descriptive and carry no quality judgement", {
  band <- SampleMultiCat:::.epp_band
  expect_identical(band(9.99), "EPP < 10")
  expect_identical(band(10), "10 <= EPP < 20")
  expect_identical(band(19.99), "10 <= EPP < 20")
  expect_identical(band(20), "20 <= EPP < 30")
  expect_identical(band(30), "EPP >= 30")
  expect_identical(band(45, "EPPm"), "EPPm >= 30")

  res <- ValidateSample(c(500, 200, 150, 50), k = 8, model = "ordinal",
                        language = "en")
  expect_null(res$risk_level)
  out <- paste(capture.output(print(res)), collapse = " ")
  expect_false(grepl("critical|excellent|acceptable|Risk level", out))
  expect_match(out, "NOT a verdict")
  out_es <- paste(capture.output(print(
    ValidateSample(c(500, 200, 150, 50), k = 8, model = "ordinal"))),
    collapse = " ")
  expect_match(out_es, "NO es un veredicto")
})

test_that("validation is consistent with the planning functions", {
  plan <- SampleOrdinal(k = 8, probs = c(0.6, 0.2, 0.15, 0.05), EPP = 20)
  back <- ValidateSample(plan$n_by_category, k = 8, model = "ordinal")
  expect_equal(back$EPP_effective, 20)

  plan_m <- SampleMultinomial(k = 10, probs = c(0.5, 0.2, 0.15, 0.15),
                              EPPm = 20)
  back_m <- ValidateSample(plan_m$n_by_category, k = 10, model = "multinomial")
  expect_equal(back_m$EPPm_effective, 20)
})

test_that("invalid arguments are rejected", {
  expect_error(ValidateSample(k = 5))
  expect_error(ValidateSample(c(10, 20, 30)))
  expect_error(ValidateSample(c(10, -1, 30), k = 5))
  expect_error(ValidateSample(c(0, 0, 0), k = 5))
  expect_error(ValidateSample(c(10, 20), k = 5))
  expect_error(ValidateSample(c(10, 20, 30), k = 5, model = "poisson"))
  expect_silent(ValidateSample(c(10, 20, 30), k = 5))
})
