# Yearly deviations on each population's proportion of the recruits, when every population is on one stock-recruitment
# curve. They move recruits between populations and leave the total to the shared recruitment deviation.

library(SPoRC)
library(testthat)

n_yrs <- seas_rec_cfg$n_yrs
prop <- c(0.3, 0.5, 0.2)
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
rep_of <- function(input_list) quiet(evaluate_input(input_list))$rep

# three populations on one curve, each entering in its own season, with recruitment and split deviations away from zero
split_input <- function(rec = list(), n_regions = 1, natal_region = c(1, 1, 1), move = list()) {
  rec <- utils::modifyList(list(rec_model = "bh_rec", rec_dd = "global", h_spec = "fix", ln_global_R0 = rep(log(1e6), 3), rec_pop_prop = prop,
                                RecDevs_spec = "est_shared_pop_r", InitDevs_spec = "est_shared_pop_r", rec_pop_prop_model = "iid",
                                use_fixed_rec_seas_prop = 1, fixed_rec_seas_prop = diag(3)), rec)
  dims <- list(n_pop = 3, n_regions = n_regions, natal_region = natal_region, n_yrs = n_yrs, n_ages = seas_rec_cfg$n_ages, n_seas = 3,
               n_sexes = 1, n_fish_fleets = 1, n_srv_fleets = 1)
  input_list <- quiet(sweep_input(dims = dims, rec = rec, move = move))
  input_list$par$steepness_h[] <- stats::qlogis((0.7 - 0.2) / 0.8)
  set.seed(9)
  year_devs <- stats::rnorm(n_yrs, sd = 0.4)
  for(p in 1:3) input_list$par$ln_RecDevs[p,natal_region[p],] <- year_devs
  if(!is.null(input_list$par$rec_pop_prop_devs)) {
    free <- !is.na(input_list$map$rec_pop_prop_devs)
    input_list$par$rec_pop_prop_devs[free] <- stats::rnorm(sum(free), sd = 0.5)
    input_list$par$ln_sigma_rec_pop_prop[] <- log(c(0.4, 0.7))
    input_list$par$rec_pop_prop_rho[] <- atanh(c(0.6, -0.3))
  }
  return(input_list)
}

# the split of each year, written out
split_by_hand <- function(devs) {
  prop_yr <- matrix(0, length(prop), ncol(devs))
  for(y in seq_len(ncol(devs))) prop_yr[,y] <- prop * exp(c(0, devs[,y])) / sum(prop * exp(c(0, devs[,y])))
  return(prop_yr)
}

test_that("deviations move recruits between populations and the total stays on the curve", {

  for(rec_model in c("bh_rec", "ricker_rec")) {
    input_list <- split_input(list(rec_model = rec_model))
    rep <- rep_of(input_list)
    prop_yr <- split_by_hand(input_list$par$rec_pop_prop_devs)
    Rec <- rep$Rec[,1,1:n_yrs]
    expect_equal(rep$rec_pop_prop, prop_yr, tolerance = 1e-12)
    expect_equal(sweep(Rec, 2, colSums(Rec), "/"), prop_yr, tolerance = 1e-10)

    # total recruits from the curve, whose unfished spawning biomass keeps the split without deviations
    base <- input_list
    base$par$rec_pop_prop_devs[] <- 0
    unfished <- base
    unfished$par$ln_F_mean[] <- -50
    unfished$par$ln_RecDevs[] <- 0
    unfished$par$ln_InitDevs[] <- 0
    SB0 <- sum(rep_of(unfished)$SSB[,1,1])
    R0 <- exp(input_list$par$ln_global_R0[1])
    lag <- input_list$data$rec_lag
    rel_SSB <- colSums(rep$SSB[,1,1:n_yrs]) / SB0
    for(y in (lag + 1):n_yrs) {
      x <- rel_SSB[y - lag]
      curve <- if(rec_model == "bh_rec") 4 * 0.7 * x / (0.3 + (5 * 0.7 - 1) * x) else x * exp(log(4 * 0.7 / 0.3) * (1 - x))
      expect_equal(sum(Rec[,y]), R0 * curve * exp(input_list$par$ln_RecDevs[1,1,y]), tolerance = 1e-8)
    } # end y loop

    # the same dynamics as a deviation for each population
    by_pop <- split_input(list(rec_model = rec_model, RecDevs_spec = "est_shared_r", rec_pop_prop_model = "none"))
    for(p in 1:3) by_pop$par$ln_RecDevs[p,1,] <- input_list$par$ln_RecDevs[p,1,] + log(prop_yr[p,] / prop[p])
    expect_equal(rep_of(by_pop)$NAA, rep$NAA, tolerance = 1e-10)
    expect_equal(rep_of(base)$rec_pop_prop, matrix(prop, 3, n_yrs), tolerance = 1e-12)
  } # end rec_model loop

})

test_that("the penalty is that of each process, over the populations and years with deviations", {

  sigma <- c(0.4, 0.7)
  rho <- c(0.6, -0.3)
  for(model in c("iid", "rw", "ar1")) {
    input_list <- split_input(list(rec_pop_prop_model = model, sigma_rec_pop_prop_spec = "est_all", rec_pop_prop_rho_spec = "est_all"))
    fit <- quiet(evaluate_input(input_list))
    devs <- input_list$par$rec_pop_prop_devs
    nLL <- 0
    for(k in 1:2) {
      previous <- c(0, devs[k,-n_yrs])
      mean_dev <- switch(model, iid = 0, rw = previous, ar1 = rho[k] * previous)
      sd_dev <- rep(sigma[k], n_yrs)
      if(model == "ar1") sd_dev[1] <- sigma[k] / sqrt(1 - rho[k]^2)
      nLL <- nLL - sum(stats::dnorm(devs[k,], mean_dev, sd_dev, log = TRUE))
    } # end k loop
    expect_equal(fit$rep$rec_prop_nLL, nLL, tolerance = 1e-8, info = model)
    expect_jnLL_decomposes(fit)
  } # end model loop

  # one population and some years
  input_list <- split_input(list(rec_pop_prop_dev_pops = 3, rec_pop_prop_dev_yrs = 4:9, sigma_rec_pop_prop_spec = "est_all"))
  devs <- input_list$par$rec_pop_prop_devs
  map <- matrix(as.integer(input_list$map$rec_pop_prop_devs), 2, n_yrs)
  expect_true(all(is.na(map[1,])))
  expect_equal(which(!is.na(map[2,])), 4:9)
  expect_equal(is.na(input_list$map$ln_sigma_rec_pop_prop), c(TRUE, FALSE))
  expect_equal(rep_of(input_list)$rec_prop_nLL, -sum(stats::dnorm(devs[2,4:9], 0, 0.7, log = TRUE)), tolerance = 1e-8)

  # how the standard deviation and correlation are estimated
  expect_equal(as.integer(split_input()$map$ln_sigma_rec_pop_prop), c(1, 1))
  expect_true(all(is.na(split_input()$map$rec_pop_prop_rho)))
  expect_equal(as.integer(split_input(list(rec_pop_prop_model = "ar1", rec_pop_prop_rho_spec = "est_all"))$map$rec_pop_prop_rho), 1:2)

})

test_that("the prior reads the split before the deviations, and the arrays are labeled", {

  alpha <- c(3, 5, 4)
  off <- split_input(list(rec_pop_prop_spec = "est"))
  on <- split_input(list(rec_pop_prop_spec = "est", use_rec_pop_prop_prior = 1, rec_pop_prop_prior = alpha))
  prior <- -(lgamma(sum(alpha)) - sum(lgamma(alpha)) + sum((alpha - 1) * log(prop)))
  rep_on <- rep_of(on)
  expect_equal(rep_on$jnLL - rep_of(off)$jnLL, prior, tolerance = 1e-8)
  expect_equal(as.vector(remove_rec_pop_prop_devs(rep_on$rec_pop_prop, on$par$rec_pop_prop_devs)), prop, tolerance = 1e-12)
  expect_equal(names(dimnames(quiet(label_dims(rep_on, on$data))$rec_pop_prop)), c("Pop", "Year"))
  expect_equal(names(dimnames(quiet(label_dims(on$par, on$data))$rec_pop_prop_devs)), c("Pop_Par", "Year"))

})

test_that("combinations the model cannot take are refused", {

  expect_error(split_input(list(RecDevs_spec = "est_shared_r")), "est_shared_pop_r")
  expect_error(split_input(list(rec_pop_prop_dev_pops = 1:2)), "rec_pop_prop_dev_pops")
  expect_error(split_input(list(rec_pop_prop_dev_yrs = 0:3)), "rec_pop_prop_dev_yrs")
  expect_error(split_input(list(rec_pop_prop_model = "weekly")), "rec_pop_prop_model")
  expect_error(split_input(list(sigma_rec_pop_prop_spec = "est_shared_seas")), "not recognized")
  expect_error(seas_rec_input(rec = list(rec_pop_prop_model = "iid")), "one stock-recruitment curve")

})

test_that("the operating model has the estimation model's numbers", {

  cases <- list(iid = split_input(), ricker = split_input(list(rec_model = "ricker_rec", rec_pop_prop_model = "ar1")), regions = split_input(n_regions = 2, natal_region = c(1, 2, 1)),
                mean = split_input(list(rec_model = "mean_rec")))
  for(name in names(cases)) {
    run <- lockstep_om(cases[[name]])
    for(from_devs in c(FALSE, TRUE)) { # recruits given, then made in the operating model from the deviations
      if(from_devs) {
        run$sim_list$Rec_input <- NULL
        run$sim_list$ln_RecDevs_input <- array(run$rep$ln_RecDevs, dim = c(dim(run$rep$ln_RecDevs), 1))
        run$om <- quiet(Simulate_Pop_Static(run$sim_list))
      }
      diffs <- lockstep_diffs(run)
      diffs <- diffs[!is.na(diffs)]
      expect_true(length(diffs) > 8, info = name)
      expect_lt(max(diffs), 1e-8, label = paste(name, from_devs, names(diffs)[which.max(diffs)]))
    } # end from_devs loop
  } # end name loop

})

test_that("a peel keeps the split of the years it keeps", {

  input_list <- split_input()
  full <- rep_of(input_list)
  peel <- SPoRC:::truncate_yr(3, input_list$data, input_list$par, input_list$map)
  peeled <- quiet(fit_model(peel$retro_data, peel$retro_parameters, peel$retro_mapping, do_optim = FALSE, silent = TRUE))$rep
  keep <- 1:(n_yrs - 3)
  expect_equal(peeled$rec_pop_prop, full$rec_pop_prop[,keep], tolerance = 1e-12)
  expect_equal(as.numeric(peeled$NAA[,,keep,,,]), as.numeric(full$NAA[,,keep,,,]), tolerance = 1e-10)

})

test_that("a long projection settles at the reference points, with recruits split by the recent mean", {

  n_proj_yrs <- 121
  moving <- list(Fixed_Movement = array(rep(c(0.7, 0.1, 0.3, 0.9), each = 3), dim = c(3, 2, 2, n_yrs, seas_rec_cfg$n_seas, seas_rec_cfg$n_ages, 1)))
  cases <- list(list(what = "MSY", type = "single_region"), list(what = "SPR", type = "single_region"), list(what = "global_MSY", type = "multi_region"))
  for(case in cases) {
    on_curve <- case$what != "SPR"
    input_list <- if(case$type == "single_region") split_input() else split_input(n_regions = 2, natal_region = c(1, 2, 1), move = moving)
    fit <- quiet(evaluate_input(input_list))
    refpts <- quiet(Get_Reference_Points(data = fit$data, rep = fit$rep, SPR_x = 0.4, type = case$type, what = case$what))
    projected <- quiet(Setup_Mod_Projection(input_list, n_proj_yrs = n_proj_yrs, f_opt = "refpt", refpt_type = case$type, refpt_what = case$what,
                                            SPR_x = if(on_curve) NULL else 0.4, rec_opt = "mean", recruitment_opt = if(on_curve) "bh_rec" else "mean_rec"))
    inside <- rep_of(projected)
    expect_equal(as.numeric(inside$proj_f_ref_pt), as.numeric(refpts$f_ref_pt), tolerance = 1e-6, info = case$what)
    expect_equal(as.numeric(inside$proj_b_ref_pt), as.numeric(refpts$b_ref_pt), tolerance = 1e-6, info = case$what)
    expect_equal(as.numeric(inside$proj_SSB[,,n_proj_yrs - 1]), as.numeric(refpts$b_ref_pt), tolerance = 1e-6, info = case$what)

    # recruits of the last projected year, over the seasons they enter in
    if(on_curve && case$type == "single_region") {
      entering <- numeric(3)
      for(p in 1:3) entering[p] <- inside$proj_NAA[p,1,n_proj_yrs - 1,p,1,1]
      avg_yrs <- (n_yrs - projected$data$proj_n_avg_yrs + 1):n_yrs
      expect_equal(entering / sum(entering), rowMeans(fit$rep$rec_pop_prop[,avg_yrs,drop = FALSE]), tolerance = 1e-8)
    }
  } # end case loop

})

test_that("projected recruitment follows the total, and the terminal option keeps the terminal split", {

  input_list <- split_input()
  data <- input_list$data
  rep <- rep_of(input_list)
  scale <- rep$rec_pop_prop / prop
  avg_yrs <- (n_yrs - 2):n_yrs
  pars <- input_list$par
  pars$ln_RecDevs <- array(c(pars$ln_RecDevs, rep(0.2, 3 * 4)), dim = c(3, 1, n_yrs + 4)) # four projected years
  data$map_ln_RecDevs <- array(rep(1:(n_yrs + 4), each = 3), dim = c(3, 1, n_yrs + 4))
  get_devs <- function(rec_opt, on_curve, model = 1) {
    data$RecDevs_model <- model
    get_proj_rec_devs(rec_opt = rec_opt, n_proj_yrs = 5, rec_yrs = 1:n_yrs, Rec = rep$Rec, bias_ramp = rep(1, n_yrs + 4), dsem_margvar_grid = NULL, data = data, pars = pars,
                      on_curve = on_curve, rec_pop_scale = scale, avg_yrs = avg_yrs)
  }
  mean_rec <- rowMeans(rep$Rec[,1,])

  # a random walk goes on from the terminal year's total, over the mean split
  walk <- mean_rec * get_devs(1, FALSE, 2)[,1,3]
  terminal_dev <- pars$ln_RecDevs[1,1,n_yrs]
  expect_equal(sum(walk), sum(rep$Rec[,1,n_yrs]) * exp(0.2 - terminal_dev), tolerance = 1e-10)
  expect_equal(walk / sum(walk), mean_rec / sum(mean_rec), tolerance = 1e-10)

  # on the curve, the mean split over the recent years, or the terminal year's
  expect_equal(get_devs(2, TRUE)[,1,3], rowMeans(scale[,avg_yrs]), tolerance = 1e-12)
  expect_equal(get_devs(3, TRUE)[,1,3], scale[,n_yrs] * exp(terminal_dev), tolerance = 1e-12)
  expect_equal(mean_rec * get_devs(3, FALSE)[,1,3], rep$Rec[,1,n_yrs], tolerance = 1e-12)

})

test_that("the closed loop starts from the fit and draws the split past it", {

  n_sims <- 300
  input_list <- split_input(list(rec_pop_prop_model = "ar1", rec_pop_prop_dev_pops = 3))
  input_list$par$ln_sigmaR[] <- log(1e-3)
  obj <- quiet(fit_model(input_list$data, input_list$par, input_list$map, do_optim = FALSE, silent = TRUE))
  sim_list <- quiet(condition_closed_loop_simulations(closed_loop_yrs = 6, n_sims = n_sims, data = obj$data, parameters = input_list$par, mapping = input_list$map,
                                                      sd_rep = list(par.fixed = obj$env$last.par.best, par.random = NULL), rep = obj$rep, random = NULL))
  set.seed(4)
  sim_env <- quiet(Setup_sim_env(sim_list))
  for(y in 1:(n_yrs + 1)) quiet(run_annual_cycle(y, 1, sim_env))
  expect_equal(as.numeric(sim_env$NAA[,,1:n_yrs,,,,1]), as.numeric(obj$rep$NAA[,,1:n_yrs,,,]), tolerance = 1e-8)
  expect_equal(get_sim_rec_pop_prop(sim_env, 1:n_yrs, 1), obj$rep$rec_pop_prop, tolerance = 1e-12)

  # recruits past the fit follow the drawn split, for the population that has one
  Rec <- sim_env$Rec[,1,n_yrs + 1,1]
  expect_equal(Rec / sum(Rec), as.vector(get_sim_rec_pop_prop(sim_env, n_yrs + 1, 1)), tolerance = 1e-10)
  expect_true(all(sim_env$rec_pop_prop_devs[1,,] == 0))
  devs <- sim_env$rec_pop_prop_devs[2,,]
  innovations <- devs[n_yrs + 1:6,] - tanh(input_list$par$rec_pop_prop_rho[2]) * devs[n_yrs + 0:5,]
  expect_equal(stats::sd(innovations), 0.7, tolerance = 0.06)

  # reference points from the true values are those of the fit at its last year
  in_loop <- quiet(get_closed_loop_reference_points(use_true_values = TRUE, sim_env = sim_env, y = n_yrs, sim = 1,
                                                    reference_points_opt = list(n_avg_yrs = 1, SPR_x = 0.4, type = "single_region", what = "MSY"), n_proj_yrs = 1))
  fitted <- quiet(Get_Reference_Points(data = obj$data, rep = obj$rep, SPR_x = 0.4, type = "single_region", what = "MSY"))
  expect_equal(as.numeric(in_loop$f_ref_pt[,1]), as.numeric(fitted$f_ref_pt), tolerance = 1e-6)

})

test_that("the yearly split comes back from data without error", {

  input_list <- split_input(list(sigma_rec_pop_prop_spec = "fix"))
  input_list$par$ln_sigma_rec_pop_prop[] <- log(3) # a wide penalty, which leaves the split to the data
  input_list$par$ln_sigmaR[] <- log(3)
  for(name in setdiff(names(input_list$par), c("ln_global_R0", "ln_RecDevs"))) {
    if(name != "rec_pop_prop_devs") input_list$map[[name]] <- factor(rep(NA, length(input_list$par[[name]])))
  } # end name loop
  obj <- quiet(fit_model(input_list$data, input_list$par, input_list$map, do_optim = FALSE, silent = TRUE))
  start <- input_list$par
  start$rec_pop_prop_devs[] <- 0
  res <- quiet(simulation_self_test(data = obj$data, parameters = start, mapping = input_list$map, random = NULL, rep = obj$rep,
                                    sd_rep = list(par.fixed = obj$env$last.par.best, par.random = NULL), n_sims = 1, newton_loops = 3, perfect_data = TRUE, what = "rec_pop_prop"))
  # the last year's recruits are barely seen
  expect_equal(as.numeric(array(res$rec_pop_prop, dim = c(3, n_yrs))[,2:(n_yrs - 2)]), as.numeric(obj$rep$rec_pop_prop[,2:(n_yrs - 2)]), tolerance = 0.02)

})

test_that("a joint self test integrates the deviations out and draws its own", {

  sigma <- 0.4
  input_list <- split_input(list(sigma_rec_pop_prop_spec = "fix"))
  input_list$par$ln_sigma_rec_pop_prop[] <- log(sigma)
  for(name in setdiff(names(input_list$par), "ln_global_R0")) input_list$map[[name]] <- factor(rep(NA, length(input_list$par[[name]]))) # one thing to estimate
  input_list$map$rec_pop_prop_devs <- factor(input_list$data$map_rec_pop_prop_devs)
  fit <- quiet(fit_model(input_list$data, input_list$par, input_list$map, random = "rec_pop_prop_devs", do_optim = FALSE, silent = TRUE))
  sd_rep <- quiet(RTMB::sdreport(fit, getJointPrecision = TRUE))
  sd_rep$jointPrecision <- Matrix::forceSymmetric(methods::as(100 * Matrix::Diagonal(length(fit$env$last.par.best)), "generalMatrix")) # these are not estimates, so give the draws a spread

  set.seed(6)
  n_sims <- 20
  sim_path <- tempfile(fileext = ".rds")
  quiet(simulation_self_test(data = fit$data, parameters = fit$parameters, mapping = fit$mapping, random = "rec_pop_prop_devs", rep = fit$rep, sd_rep = sd_rep,
                             obj = fit, n_sims = n_sims, newton_loops = 0, what = "SSB", what_par = "ln_global_R0", sim_type = "joint", output_path = sim_path))
  om <- readRDS(sim_path)
  expect_equal(dim(om$rec_pop_prop_devs), c(2, dim(om$Rec)[3], n_sims))
  expect_equal(stats::sd(om$rec_pop_prop_devs[,1:n_yrs,]), sigma, tolerance = 0.1)
  for(sim in 1:n_sims) {
    Rec <- om$Rec[,1,1:n_yrs,sim]
    expect_equal(sweep(Rec, 2, colSums(Rec), "/"), split_by_hand(om$rec_pop_prop_devs[,1:n_yrs,sim]), tolerance = 1e-8)
  } # end sim loop

})
