# Seasonal recruitment options through the tools around the model. The operating model draws the proportions' deviations from
# the process they were fitted under, the closed loop goes on from the fit, peels keep the years they should, and the
# estimated proportions and deviations come back from data without error.

library(SPoRC)
library(testthat)

n_yrs <- seas_rec_cfg$n_yrs
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
one_curve <- list(rec_dd = "global", rec_pop_prop = seas_rec_cfg$rec_pop_prop)
sigma <- 0.3

# the model at its own parameters, in the form a fit is passed on in
at_parameters <- function(input_list, random = NULL) {
  obj <- quiet(fit_model(input_list$data, input_list$par, input_list$map, random = random, do_optim = FALSE, silent = TRUE))
  full <- obj$env$last.par.best
  is_random <- seq_along(full) %in% obj$env$random
  list(obj = obj, rep = obj$report(full), sd_rep = list(par.fixed = full[!is_random], par.random = full[is_random]))
}

test_that("the closed loop starts from the fit and draws the proportions past it", {

  input_list <- seas_rec_input(rec = c(one_curve, list(rec_seas_prop_model = "ar1", rec_settle_frac = seas_rec_cfg$settle_frac)))
  input_list$par$ln_sigma_rec_seas_prop[] <- log(sigma)
  input_list$par$rec_seas_prop_rho[] <- atanh(0.6)
  input_list$par$ln_sigmaR[] <- log(1e-3)
  fit <- at_parameters(input_list)
  n_sims <- 300
  sim_list <- quiet(condition_closed_loop_simulations(closed_loop_yrs = 6, n_sims = n_sims, data = fit$obj$data, parameters = input_list$par, mapping = input_list$map, sd_rep = fit$sd_rep, rep = fit$rep, random = NULL))
  set.seed(4)
  sim_env <- quiet(Setup_sim_env(sim_list))
  for(y in 1:(n_yrs + 1)) quiet(run_annual_cycle(y, 1, sim_env))

  # the fitted years are the fit's
  expect_equal(as.numeric(sim_env$NAA[,,1:n_yrs,,,,1]), as.numeric(fit$rep$NAA[,,1:n_yrs,,,]), tolerance = 1e-8)
  expect_equal(as.numeric(sim_env$rec_seas_prop[,1:n_yrs,,1]), as.numeric(fit$rep$rec_seas_prop[,1:n_yrs,]), tolerance = 1e-10)

  # past them the deviations follow the ar1 from the last fitted one
  devs <- sim_env$rec_seas_prop_devs[1,,1,]
  innovations <- devs[n_yrs + 2:6,] - 0.6 * devs[n_yrs + 1:5,]
  expect_equal(stats::sd(innovations), sigma, tolerance = 0.05)
  error <- apply(sim_env$rec_seas_prop_devs[,n_yrs + 1,,], c(1,2), mean) - 0.6 * input_list$par$rec_seas_prop_devs[,n_yrs,]
  expect_lt(max(abs(error)) / (sigma / sqrt(n_sims)), 3.5) # within the error of the draws
  expect_equal(apply(sim_env$rec_seas_prop[,n_yrs + 6,,], c(1,3), sum), matrix(1, 2, n_sims), tolerance = 1e-12)

  # the rate that takes a catch takes it with recruits settling partway through a season
  y <- n_yrs + 1
  target <- array(0, dim = c(2, 3, 1))
  for(r in 1:2) {
    for(seas in 1:3) target[r,seas,1] <- 0.7 * sum(sim_env$CAA[,r,n_yrs,seas,,,1,1] * sim_env$WAA_fish[,r,n_yrs,seas,,,1,1])
  } # end r loop
  sim_env$Fmort[,y,,,1] <- catch_to_F_om(target = target, y = y, sim = 1, sim_env = sim_env)$Fmort
  quiet(run_annual_cycle(y, 1, sim_env))
  taken <- target
  for(r in 1:2) {
    for(seas in 1:3) taken[r,seas,1] <- sum(sim_env$CAA[,r,y,seas,,,1,1] * sim_env$WAA_fish[,r,y,seas,,,1,1])
  } # end r loop
  expect_equal(taken, target, tolerance = 1e-6)

})

test_that("a peel keeps the proportions and deviations of the years it keeps", {

  for(rec in list(list(rec_seas_prop_model = "iid"), list(fixed_rec_seas_prop = seas_rec_props_by_yr()))) {
    input_list <- seas_rec_input(rec = rec)
    full <- quiet(evaluate_input(input_list))$rep
    peel <- SPoRC:::truncate_yr(3, input_list$data, input_list$par, input_list$map)
    peeled <- quiet(fit_model(peel$retro_data, peel$retro_parameters, peel$retro_mapping, do_optim = FALSE, silent = TRUE))$rep
    keep <- 1:(n_yrs - 3)
    expect_equal(peeled$rec_seas_prop[,keep,], full$rec_seas_prop[,keep,], tolerance = 1e-12)
    expect_equal(as.numeric(peeled$NAA[,,keep,,,]), as.numeric(full$NAA[,,keep,,,]), tolerance = 1e-10)
  } # end rec loop

})

test_that("proportions by population, and deviations by year, are estimated from data without error", {

  refit <- function(input_list, start, what) {
    truth <- at_parameters(input_list)
    quiet(simulation_self_test(data = truth$obj$data, parameters = start, mapping = input_list$map, random = NULL, rep = truth$rep, sd_rep = truth$sd_rep,
                               n_sims = 1, newton_loops = 3, perfect_data = TRUE, what = what))
  }

  # each population's proportion, which their different seasons identify. deviations by population would stand in for it
  input_list <- seas_rec_input(rec = c(one_curve, list(rec_pop_prop_spec = "est")))
  input_list$map$ln_RecDevs <- factor(rep(NA, length(input_list$par$ln_RecDevs)))
  input_list$map$ln_InitDevs <- factor(rep(NA, length(input_list$par$ln_InitDevs)))
  start <- input_list$par
  start$rec_pop_prop_pars[] <- start$rec_pop_prop_pars - 0.8
  start$ln_global_R0[] <- start$ln_global_R0 + 0.3
  res <- refit(input_list, start, "rec_pop_prop")
  expect_equal(as.numeric(res$rec_pop_prop), seas_rec_cfg$rec_pop_prop, tolerance = 0.01)

  # the proportions by year of one population
  input_list <- seas_rec_input(n_pop = 1, rec = list(rec_seas_prop_model = "iid", sigma_rec_seas_prop_spec = "fix"))
  input_list$par$ln_sigma_rec_seas_prop[] <- log(2) # a wide penalty, which leaves the proportions to the data
  start <- input_list$par
  start$rec_seas_prop_devs[] <- 0
  res <- refit(input_list, start, "rec_seas_prop")
  truth <- at_parameters(input_list)$rep$rec_seas_prop
  expect_equal(as.numeric(res$rec_seas_prop), as.numeric(truth), tolerance = 0.01)

})

test_that("a joint self test draws the deviations around the proportions the fit has without them", {

  input_list <- seas_rec_input(rec = list(rec_seas_prop_model = "iid", sigma_rec_seas_prop_spec = "fix"))
  input_list$par$ln_sigma_rec_seas_prop[] <- log(sigma)
  for(name in setdiff(names(input_list$par), "ln_global_R0")) input_list$map[[name]] <- factor(rep(NA, length(input_list$par[[name]]))) # one thing to estimate
  input_list$map$rec_seas_prop_devs <- factor(input_list$data$map_rec_seas_prop_devs)
  fit <- quiet(fit_model(input_list$data, input_list$par, input_list$map, random = "rec_seas_prop_devs", do_optim = FALSE, silent = TRUE))
  sd_rep <- quiet(RTMB::sdreport(fit, getJointPrecision = TRUE))
  sd_rep$jointPrecision <- methods::as(100 * Matrix::Diagonal(length(fit$env$last.par.best)), "generalMatrix") # these are not estimates, so give the draws a spread
  sd_rep$jointPrecision <- Matrix::forceSymmetric(sd_rep$jointPrecision)

  set.seed(6)
  n_sims <- 3
  sim_path <- tempfile(fileext = ".rds")
  quiet(simulation_self_test(data = fit$data, parameters = fit$parameters, mapping = fit$mapping, random = "rec_seas_prop_devs", rep = fit$rep, sd_rep = sd_rep,
                             obj = fit, n_sims = n_sims, newton_loops = 0, what = "SSB", what_par = "ln_global_R0", sim_type = "joint", output_path = sim_path))
  om <- readRDS(sim_path)

  # the yearly proportions in the operating model are the ones without deviations, moved by its own draws
  expect_equal(dim(om$rec_seas_prop)[2:4], c(dim(om$rec_seas_prop_devs)[2], seas_rec_cfg$n_seas, n_sims))
  for(sim in 1:n_sims) {
    by_hand <- array(0, dim = dim(om$rec_seas_prop)[1:3])
    for(p in 1:2) {
      for(y in seq_len(dim(by_hand)[2])) {
        by_hand[p,y,] <- seas_rec_cfg$props[p,] * exp(c(0, om$rec_seas_prop_devs[p,y,,sim]))
        by_hand[p,y,] <- by_hand[p,y,] / sum(by_hand[p,y,])
      } # end y loop
    } # end p loop
    expect_equal(om$rec_seas_prop[,,,sim], by_hand, tolerance = 1e-10)
  } # end sim loop
  expect_gt(stats::sd(om$rec_seas_prop_devs[,1:n_yrs,,] - rep(om$rec_seas_prop_devs[,1:n_yrs,,1], n_sims)), 0.1) # and differ by replicate

})
