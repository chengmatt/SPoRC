# The recruitment bias ramp over the initial ages and the model years, against the ramp worked out by hand
# (1e-12), with the four ramp years placed so that initial ages sit on each part of it and on its break points, i.e.
# rising, full, falling and off.

library(SPoRC)
library(testthat)

test_that("each initial age and year takes the ramp at the year it was born", {

  # seven ages, so the initial ages 2 to 7 were born in years 0, -1, -2, -3, -4 and -5
  n_ages <- 7
  n_yrs <- 8
  bias_year <- c(-5, -3, -1, 2) # start of the rise, start of the full correction, start of the fall, end
  max_fct <- 0.8

  il <- suppressWarnings(suppressMessages(sweep_input(
    dims = list(n_regions = 1, n_sexes = 1, n_fish_fleets = 1, n_yrs = n_yrs, n_ages = n_ages),
    rec = list(do_rec_bias_ramp = 1, bias_year = bias_year, max_bias_ramp_fct = max_fct)
  )))
  rep <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep

  # the ramp at one birth year
  ramp_at <- function(year) {
    if(year >= bias_year[1] && year < bias_year[2]) return(max_fct * (year - bias_year[1]) / (bias_year[2] - bias_year[1])) # rising
    if(year >= bias_year[2] && year < bias_year[3]) return(max_fct) # full
    if(year >= bias_year[3] && year < bias_year[4]) return(max_fct * (1 - (year - bias_year[3]) / (bias_year[4] - bias_year[3]))) # falling
    0
  }

  birth_year <- 1 - (1:(n_ages - 1)) # of initial ages 2 to 7
  by_hand_init <- rep(0, n_ages - 1)
  for(i in 1:(n_ages - 1)) by_hand_init[i] <- ramp_at(birth_year[i])
  expect_equal(as.numeric(rep$init_bias_ramp), by_hand_init, tolerance = 1e-12)

  # written out, born in year 0 two thirds down the fall, in year -1 at its start, -2 and -3 on the full
  # correction, -4 halfway up the rise, -5 at its start
  expect_equal(as.numeric(rep$init_bias_ramp), max_fct * c(2 / 3, 1, 1, 1, 0.5, 0), tolerance = 1e-12)

  # the model years continue down the same fall, and are off from year 2
  by_hand_years <- rep(0, n_yrs)
  for(y in 1:n_yrs) by_hand_years[y] <- ramp_at(y)
  expect_equal(as.numeric(rep$bias_ramp), by_hand_years, tolerance = 1e-12)
  expect_equal(as.numeric(rep$bias_ramp), c(max_fct / 3, rep(0, n_yrs - 1)), tolerance = 1e-12)

  # with the bias correction switched off, both read zero
  il$data$bias_correct_pe <- 0
  rep_off <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep
  expect_equal(as.numeric(rep_off$init_bias_ramp), rep(0, n_ages - 1))
  expect_equal(as.numeric(rep_off$bias_ramp), rep(0, n_yrs))

})

test_that("without a ramp the correction is full for every initial age and year", {

  il <- suppressWarnings(suppressMessages(sweep_input(dims = list(n_regions = 1, n_sexes = 1, n_fish_fleets = 1, n_yrs = 8, n_ages = 7))))
  rep <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep
  expect_equal(as.numeric(rep$init_bias_ramp), rep(1, 6))
  expect_equal(as.numeric(rep$bias_ramp), rep(1, 8))

})
