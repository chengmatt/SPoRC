# The helpers that read an observation handed over by RTMB::oneStepPredict (exact), i.e. the values, the keep
# indicator in the first column, and the lower and upper CDF indicators in the second and third. A plain vector,
# as in ordinary fitting, reads as all kept with no CDF terms.

library(SPoRC)
library(testthat)

test_that("the keep and CDF indicators are read from their own columns", {

  values <- c(12, 7, 3)
  keep <- matrix(c(1, 1, 0,       # keep
                   0.1, 0.2, 0.3, # lower CDF
                   0.6, 0.5, 0.4), nrow = 3) # upper CDF
  obs <- methods::new("osa", x = RTMB::advector(values), keep = RTMB::advector(keep))

  expect_equal(SPoRC:::osa_extract_values(obs), values)
  expect_equal(as.numeric(RTMB:::getValues(SPoRC:::osa_extract_keep(obs, n = 3))), keep[,1])

  cdf <- SPoRC:::osa_extract_cdf(obs, n = 3)
  expect_equal(as.numeric(RTMB:::getValues(cdf$lower)), keep[,2])
  expect_equal(as.numeric(RTMB:::getValues(cdf$upper)), keep[,3])

})

test_that("an observation with a keep indicator alone, or a plain vector, has no CDF terms", {

  # keep as a vector, with every value kept or not, and nothing for the CDF
  obs <- methods::new("osa", x = RTMB::advector(c(12, 7, 3)), keep = RTMB::advector(c(1, 0, 1)))
  expect_equal(as.numeric(RTMB:::getValues(SPoRC:::osa_extract_keep(obs, n = 3))), c(1, 0, 1))
  cdf <- SPoRC:::osa_extract_cdf(obs, n = 3)
  expect_equal(cdf$lower, rep(0, 3))
  expect_equal(cdf$upper, rep(0, 3))

  # ordinary fitting
  expect_equal(SPoRC:::osa_extract_values(c(12, 7, 3)), c(12, 7, 3))
  expect_equal(SPoRC:::osa_extract_keep(c(12, 7, 3), n = 3), rep(1, 3))
  cdf <- SPoRC:::osa_extract_cdf(c(12, 7, 3), n = 3)
  expect_equal(cdf$lower, rep(0, 3))
  expect_equal(cdf$upper, rep(0, 3))

})
