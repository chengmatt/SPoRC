# The size-age matrix a closed loop operating model is conditioned on (exact), i.e. the fit's in the fitted years and
# the terminal year's in every closed loop year when lengths are fit, and none handed over when they are not.

library(SPoRC)
library(testthat)
data("dusky_rtmb_model")

test_that("the size-age matrix is extended when lengths are fit and left out when they are not", {

  model <- dusky_rtmb_model
  n_hist <- length(model$data$years)
  closed_loop_yrs <- 2
  n_sims <- 2

  condition <- function(fit_lengths) {
    data <- model$data
    data$fit_lengths <- fit_lengths
    suppressWarnings(suppressMessages(condition_closed_loop_simulations(closed_loop_yrs = closed_loop_yrs, n_sims = n_sims, data, model$parameters, model$mapping,
                                                                        sd_rep = model$sdrep, rep = model$rep, random = NULL)))
  }

  # lengths fit, [pop, region, year, season, length, age, sex, replicate]
  with_lengths <- condition(fit_lengths = 1)
  expect_equal(dim(with_lengths$SizeAgeTrans), c(dim(model$data$SizeAgeTrans)[1:2], n_hist + closed_loop_yrs, dim(model$data$SizeAgeTrans)[4:7], n_sims))
  for(sim in 1:n_sims) {
    expect_equal(with_lengths$SizeAgeTrans[1,1,1:n_hist,1,,,1,sim], model$data$SizeAgeTrans[1,1,1:n_hist,1,,,1], label = sprintf("fitted years, replicate %d", sim))
    for(y in n_hist + 1:closed_loop_yrs) {
      expect_equal(with_lengths$SizeAgeTrans[1,1,y,1,,,1,sim], model$data$SizeAgeTrans[1,1,n_hist,1,,,1], label = sprintf("closed loop year %d, replicate %d", y, sim))
    } # end y loop
  } # end sim loop

  # every age's lengths add to one, so the matrix handed over is a real one
  expect_equal(colSums(with_lengths$SizeAgeTrans[1,1,n_hist + 1,1,,,1,1]), rep(1, dim(model$data$SizeAgeTrans)[6]), tolerance = 1e-8)

  # lengths not fit, so the data list still has a matrix, and it is not handed over
  expect_false(all(is.na(model$data$SizeAgeTrans)))
  expect_null(condition(fit_lengths = 0)$SizeAgeTrans)

})
