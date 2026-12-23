# F and discard mortality deviations drawn in the operating model, against the same draws written out by hand
# from the same random numbers (1e-12), where conditioning years keep the fit's values, only estimated cells after them
# are drawn, at the sd over the root of the penalty weight, and a fleet's years with no deviation are left alone.

library(SPoRC)
library(testthat)

# Setup ----------------------------------------------------------------------

# one region, eight years, one season, two fleets, two replicates, the first three years kept at the fit
fleet_draw <- list(n_yrs = 8, n_cond = 3, n_sims = 2, sigma_F = c(0.3, 0.5), sigma_dmr = c(0.4, 0.2), Wt_F = 4, Wt_D = 0.25,
                   F_mean = c(0.10, 0.05), dmr_mean = c(0.2, 0.6))

# fleet 2 stops fishing after year 5, so its years 6 to 8 have no deviation and no F
fleet_draw$est <- array(TRUE, dim = c(1, 8, 1, 2)) # [region, year, season, fleet]
fleet_draw$est[1,6:8,1,2] <- FALSE
set.seed(40)
fleet_draw$fit_F_devs <- array(stats::rnorm(16, 0, 0.2), dim = c(1, 8, 1, 2)) * fleet_draw$est
fleet_draw$fit_dmr_devs <- array(stats::rnorm(16, 0, 0.2), dim = c(1, 8, 1, 2)) * fleet_draw$est

# the environment the draw reads, at the fit's F and discard mortality
fleet_draw_env <- function() {
  map <- array(NA, dim = c(1, 8, 1, 2))
  map[fleet_draw$est] <- seq_len(sum(fleet_draw$est))
  sim_env <- new.env()
  sim_env$n_yrs <- fleet_draw$n_yrs
  sim_env$n_sims <- fleet_draw$n_sims
  sim_env$n_cond_yrs <- fleet_draw$n_cond
  sim_env$fleet_devs_on <- c(F = TRUE, dmr = TRUE, fish = FALSE, ret = FALSE, srv = FALSE)
  sim_env$fleet_dev_data <- list(years = 1:8, map_ln_F_devs = map, map_logit_dmr_devs = map, Fdev_model = 1, Wt_F = fleet_draw$Wt_F, Wt_D = fleet_draw$Wt_D)
  sim_env$fleet_dev_pars <- list(list(
    ln_F_mean = array(log(fleet_draw$F_mean), dim = c(1, 1, 2)), ln_F_devs = fleet_draw$fit_F_devs, ln_sigmaF = array(log(fleet_draw$sigma_F), dim = c(1, 1, 2)),
    logit_dmr_mean = array(stats::qlogis(fleet_draw$dmr_mean), dim = c(1, 1, 2)), logit_dmr_devs = fleet_draw$fit_dmr_devs,
    ln_sigma_dmr = array(log(fleet_draw$sigma_dmr), dim = c(1, 1, 2))
  ))
  sim_env$Fmort <- sim_env$dmr <- array(0, dim = c(1, 8, 1, 2, 2)) # [region, year, season, fleet, replicate]
  for(sim in 1:2) {
    for(f in 1:2) {
      sim_env$Fmort[1,,1,f,sim] <- fleet_draw$F_mean[f] * exp(fleet_draw$fit_F_devs[1,,1,f]) * fleet_draw$est[1,,1,f]
      sim_env$dmr[1,,1,f,sim] <- stats::plogis(stats::qlogis(fleet_draw$dmr_mean[f]) + fleet_draw$fit_dmr_devs[1,,1,f])
    } # end f loop
  } # end sim loop
  sim_env
}

# Tests ----------------------------------------------------------------------

test_that("drawn F and discard mortality deviations are the hand draws, and everything else is the fit's", {

  sim_env <- fleet_draw_env()
  fit_Fmort <- sim_env$Fmort
  fit_dmr <- sim_env$dmr
  set.seed(77)
  SPoRC:::draw_sim_fleet_devs(sim_env)

  # the same random numbers in the same order, i.e. per replicate, F by fleet over its estimated years past the
  # conditioning years, then discard mortality over the same cells
  set.seed(77)
  hand_F_devs <- hand_dmr_devs <- array(0, dim = c(1, 8, 1, 2, 2))
  for(sim in 1:2) {
    hand_F_devs[,,,,sim] <- fleet_draw$fit_F_devs
    hand_dmr_devs[,,,,sim] <- fleet_draw$fit_dmr_devs
    for(f in 1:2) {
      drawn_yrs <- which(fleet_draw$est[1,,1,f] & 1:8 > fleet_draw$n_cond)
      for(y in drawn_yrs) hand_F_devs[1,y,1,f,sim] <- stats::rnorm(1, 0, fleet_draw$sigma_F[f] / sqrt(fleet_draw$Wt_F))
    } # end f loop
    for(f in 1:2) {
      drawn_yrs <- which(fleet_draw$est[1,,1,f] & 1:8 > fleet_draw$n_cond)
      for(y in drawn_yrs) hand_dmr_devs[1,y,1,f,sim] <- stats::rnorm(1, 0, fleet_draw$sigma_dmr[f] / sqrt(fleet_draw$Wt_D))
    } # end f loop
  } # end sim loop

  expect_equal(sim_env$ln_F_devs, hand_F_devs, tolerance = 1e-12)
  expect_equal(sim_env$logit_dmr_devs, hand_dmr_devs, tolerance = 1e-12)

  for(sim in 1:2) {
    for(f in 1:2) {
      label <- sprintf("fleet %d replicate %d", f, sim)
      drawn_yrs <- which(fleet_draw$est[1,,1,f] & 1:8 > fleet_draw$n_cond)
      kept_yrs <- setdiff(1:8, drawn_yrs)

      # drawn years are the mean times the new deviation
      expect_equal(sim_env$Fmort[1,drawn_yrs,1,f,sim], fleet_draw$F_mean[f] * exp(hand_F_devs[1,drawn_yrs,1,f,sim]), tolerance = 1e-12, label = paste("drawn F,", label))
      expect_equal(sim_env$dmr[1,drawn_yrs,1,f,sim], stats::plogis(stats::qlogis(fleet_draw$dmr_mean[f]) + hand_dmr_devs[1,drawn_yrs,1,f,sim]),
                   tolerance = 1e-12, label = paste("drawn discard mortality,", label))

      # conditioning years, and years with no deviation, are as they were
      expect_equal(sim_env$Fmort[1,kept_yrs,1,f,sim], fit_Fmort[1,kept_yrs,1,f,sim], tolerance = 1e-12, label = paste("kept F,", label))
      expect_equal(sim_env$dmr[1,kept_yrs,1,f,sim], fit_dmr[1,kept_yrs,1,f,sim], tolerance = 1e-12, label = paste("kept discard mortality,", label))
    } # end f loop
  } # end sim loop

  # fleet 2 is still not fishing in years 6 to 8, and the two replicates drew their own deviations
  expect_equal(sim_env$Fmort[1,6:8,1,2,], matrix(0, 3, 2))
  expect_gt(max(abs(sim_env$ln_F_devs[1,4:8,1,1,1] - sim_env$ln_F_devs[1,4:8,1,1,2])), 0.01)

})
