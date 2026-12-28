# Discard mortality in the years a closed loop runs past the fit. Each fleet keeps the rate of the last year it fished,
# so the fish it throws back still die, with total mortality and true discards compared with by-hand values (1e-12).

library(SPoRC)
library(testthat)

n_closed_loop_yrs <- 2

# a model whose discard mortality changes by region, year, season and fleet. fleet 2 does not fish season 1 of region 1 in
# the last two years, and fleet 1 never fishes season 3 of region 2
dmr_model <- local({

  d <- ret_len
  fished <- array(1, dim = c(d$n_regions, d$n_yrs, d$n_seas, d$n_fleets))
  fished[1,d$n_yrs - 0:1,1,2] <- 0
  fished[2,,3,1] <- 0
  input_list <- ret_len_input(catch = list(ObsCatch = 10 * fished, UseCatch = fished, UseDiscard = fished))
  set.seed(8)
  input_list$par$logit_dmr_devs[] <- stats::rnorm(length(input_list$par$logit_dmr_devs), mean = 0, sd = 0.5)
  evaluate_input(input_list)

})

# the closed loop conditioned on that model
dmr_closed_loop <- function(...) {
  suppressWarnings(suppressMessages(condition_closed_loop_simulations(
    closed_loop_yrs = n_closed_loop_yrs,
    n_sims = 2,
    data = dmr_model$data,
    parameters = dmr_model$parameters,
    mapping = dmr_model$mapping,
    sd_rep = list(par.fixed = dmr_model$par, par.random = NULL),
    rep = dmr_model$rep,
    random = NULL,
    ...
  )))
}

test_that("each fleet keeps the discard mortality of the last year it fished", {

  d <- ret_len
  fit_dmr <- array(dmr_model$rep$dmr, dim = c(d$n_regions, d$n_yrs, d$n_seas, d$n_fleets))
  expect_equal(fit_dmr[1,d$n_yrs,1,2], 0) # a closed season has no discard mortality in the fit
  expected <- fit_dmr[,d$n_yrs,,]
  expected[1,1,2] <- fit_dmr[1,d$n_yrs - 2,1,2]
  expect_true(all(expected[-2,,] > 0))
  expect_gt(length(unique(as.vector(expected))), 8) # the rates differ, so one read from the wrong fleet or season would show

  sim_list <- dmr_closed_loop()
  for(sim in 1:2) {
    expect_equal(as.vector(sim_list$dmr[,1:d$n_yrs,,,sim]), as.vector(fit_dmr), tolerance = 1e-12)
    for(y in d$n_yrs + 1:n_closed_loop_yrs) {
      expect_equal(as.vector(sim_list$dmr[,y,,,sim]), as.vector(expected), tolerance = 1e-12, info = paste("replicate", sim, "year", y))
    } # end y loop
  } # end sim loop
  expect_equal(max(sim_list$dmr[2,,3,1,]), 0) # never fished, so there is no rate to keep

  # a supplied array is used as it is
  supplied <- array(0.3, dim = dim(sim_list$dmr))
  expect_identical(dmr_closed_loop(dmr_input = supplied)$dmr, supplied)

})

test_that("fish thrown back past the fit die at that rate", {

  d <- ret_len
  sim_list <- dmr_closed_loop()
  past_fit <- d$n_yrs + 1:n_closed_loop_yrs
  sim_list$Fmort[,past_fit,,,] <- 0.2 # in place of a management procedure
  sim_list$Fmort[2,past_fit,3,1,] <- 0 # still not fished
  sim_env <- suppressMessages(Setup_sim_env(sim_list))
  set.seed(8)
  for(y in 1:sim_list$n_yrs) run_annual_cycle(y, 1, sim_env)

  y <- sim_list$n_yrs
  for(r in 1:d$n_regions) {
    for(seas in 1:d$n_seas) {
      where <- paste("region", r, "season", seas)

      # retained and dead discarded fish, on top of natural mortality
      sel <- array(sim_env$fish_sel[1,r,y,seas,,,,1], dim = c(d$n_ages, d$n_sexes, d$n_fleets))
      ret <- array(sim_env$ret_sel[1,r,y,seas,,,,1], dim = c(d$n_ages, d$n_sexes, d$n_fleets))
      total_mortality <- matrix(0.2 / d$n_seas, d$n_ages, d$n_sexes)
      for(f in 1:d$n_fleets) {
        total_mortality <- total_mortality + sim_env$Fmort[r,y,seas,f,1] * sel[,,f] * (ret[,,f] + (1 - ret[,,f]) * sim_env$dmr[r,y,seas,f,1])
      } # end f loop
      expect_equal(matrix(sim_env$ZAA[1,r,y,seas,,,1], d$n_ages, d$n_sexes), total_mortality, tolerance = 1e-12, info = where)

      # every fish thrown back is a discard, dead or alive
      present <- sim_env$NAA[1,r,y,seas,,,1] * (1 - exp(-total_mortality)) / total_mortality
      for(f in 1:d$n_fleets) {
        if(sim_env$Fmort[r,y,seas,f,1] == 0) next
        thrown <- sum(present * sim_env$Fmort[r,y,seas,f,1] * sel[,,f] * (1 - ret[,,f]) * sim_env$WAA_disc[1,r,y,seas,,,f,1])
        expect_equal(sim_env$TrueDiscard[r,y,seas,f,1], thrown, tolerance = 1e-12, info = paste(where, "fleet", f))
        expect_gt(thrown, 0)
      } # end f loop

    } # end seas loop
  } # end r loop

})
