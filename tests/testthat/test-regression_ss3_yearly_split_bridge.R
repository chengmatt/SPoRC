# A seasonal SS3 model with one recruitment deviation a year and yearly deviations on the split of recruits between
# populations. Expectations are SS3's own spawning biomass, recruits, split and age composition likelihood.

library(SPoRC)
library(testthat)

dat <- readRDS(test_path("ss3_yearly_split_reference.rds"))
input_list <- suppressWarnings(build_ss3_seasonal_bridge(dat))
yrs <- seq_along(dat$years)

# largest relative or absolute gaps from SS3
gaps_from_ss3 <- function(rep) {
  SSB <- apply(rep$SSB[,,yrs], 3, sum)
  Rec <- apply(rep$Rec[,,yrs], c(1, 3), sum) # population, year
  c(SSB = max(abs(SSB / dat$ss3$SSB - 1)),
    Rec = max(abs(colSums(Rec) / dat$ss3$Rec - 1)),
    rec_pop_prop = max(abs(sweep(Rec, 2, colSums(Rec), "/") - dat$ss3$rec_pop_prop)))
}

test_that("the seasonal model with a yearly split matches SS3 at its estimates", {

  rep <- suppressWarnings(fit_model(input_list$data, input_list$par, input_list$map, do_optim = FALSE, silent = TRUE))$rep
  gaps <- gaps_from_ss3(rep)
  expect_lt(gaps["SSB"], 1e-5)
  expect_lt(gaps["Rec"], 1e-5)
  expect_lt(gaps["rec_pop_prop"], 1e-10)
  expect_equal(rep$rec_pop_prop, dat$ss3$rec_pop_prop, tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(sum(rep$FishAgeComps_nLL) + sum(rep$SrvAgeComps_nLL), dat$ss3$age_nLL, tolerance = 1e-5)

  # the penalty on the split, over the populations and years with deviations
  devs <- dat$est$rec_pop_prop_devs[c(1, 3),dat$dev_yrs]
  expect_equal(rep$rec_prop_nLL, -sum(stats::dnorm(devs, 0, dat$sigma_rec_pop_prop, log = TRUE)), tolerance = 1e-8)

})

test_that("the refit from another start ends at SS3's fit", {

  skip_on_cran()

  # recruitment and the split start without deviations
  start <- input_list$par
  start$ln_RecDevs[] <- 0
  start$rec_pop_prop_devs[] <- 0
  start$rec_pop_prop_pars[] <- 0
  start$ln_global_R0[] <- start$ln_global_R0 + 0.3
  for(sigmaC in c(0.1, 0.01, 0.001)) { # catch loosely matched at first
    start$ln_sigmaC[] <- log(sigmaC)
    fit <- suppressWarnings(fit_model(input_list$data, start, input_list$map, newton_loops = 3, silent = TRUE))
    start <- fit$env$parList(fit$env$last.par.best)
  } # end sigmaC loop

  expect_lt(max(abs(fit$gr(fit$env$last.par.best))), 1e-3) # catch has a sd of 0.001, so this is a tiny error in catch
  gaps <- gaps_from_ss3(fit$report(fit$env$last.par.best))
  expect_lt(gaps["SSB"], 1e-4)
  expect_lt(gaps["Rec"], 1e-4)
  expect_lt(gaps["rec_pop_prop"], 1e-4)

})
