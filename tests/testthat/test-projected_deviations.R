# Every kind of yearly deviation in the projected years (n_proj_yrs_devs > 0), other than growth (test-growth_devs_projected_years.R).
# The fitted years (1e-8) and the integrated likelihood (1e-6) are those of the same model without projected years, each projected
# deviation follows from the last fitted one (1e-6), a closed loop is the same from either fit (1e-10), and projected movement
# is compared with survivors by hand (1e-10).

library(SPoRC)
library(testthat)

n_proj <- 3
dev_dims <- list(n_regions = 2, n_sexes = 1, n_fish_fleets = 1, n_yrs = 6, n_ages = 5)

# correlations and sds the deviations are given, on the scale each is estimated on
rho <- 0.6
rho_input <- atanh(rho)
sigma <- 0.2

# the deviations, the setup that turns them on, and the values of their process
dev_cases <- list(
  recruitment_iid = list(
    par = "ln_RecDevs",
    form = "iid",
    setup = list(rec = list(RecDevs_model = "iid")),
    process = list(ln_sigmaR = log(sigma))
  ),
  recruitment_ar1 = list(
    par = "ln_RecDevs",
    form = "ar1",
    setup = list(rec = list(RecDevs_model = "ar1")),
    process = list(ln_sigmaR = log(sigma), RecDevs_rho = rho_input)
  ),
  recruitment_dsem = list( # the same ar1 written as an arrow, whose variance grows from the first year
    par = "ln_RecDevs",
    form = "ar1",
    setup = list(rec = list(RecDevs_model = "dsem", sigmaR_spec = "fix")),
    dsem_process = "rec"
  ),
  fishery_selectivity_rw = list(
    par = "ln_fishsel_devs",
    form = "rw",
    setup = list(fishsel = list(cont_tv_fish_sel = "rw_Fleet_1", fishsel_pe_pars_spec = "fix", fish_sel_devs_spec = "est_all")),
    process = list(fishsel_pe_pars = log(sigma))
  ),
  survey_selectivity_iid = list(
    par = "ln_srvsel_devs",
    form = "iid",
    setup = list(srvsel = list(cont_tv_srv_sel = "iid_Fleet_1", srvsel_pe_pars_spec = "fix", srv_sel_devs_spec = "est_all")),
    process = list(srvsel_pe_pars = log(sigma))
  ),
  selectivity_surface = list( # divided by its mean over the fitted years
    par = "ln_fishsel_devs",
    form = "ar1",
    setup = list(fishsel = list(cont_tv_fish_sel = "2dar1_Fleet_1", fishsel_pe_pars_spec = "fix", fish_sel_devs_spec = "est_all")),
    process = list(fishsel_pe_pars = array(rep(c(rho_input, rho_input, 0, log(sigma)), each = 2), dim = c(2, 4, 1, 1))) # over bins, years and cohorts, and the sd
  ),
  selectivity_bins_rw = list(
    par = "ln_fishsel_bin_devs",
    form = "rw",
    setup = list(fishsel = list(fish_sel_bin_dev_bins = list(1:2), cont_tv_fishsel_bin_devs = "rw")),
    process = list(fishsel_bin_devs_pe_pars = log(sigma))
  ),
  fishery_catchability_ar1 = list(
    par = "ln_fish_q_devs",
    form = "ar1",
    setup = list(fishsel = list(fish_q_model = "ar1")),
    process = list(ln_sigma_fish_q = log(sigma), fish_q_rho = rho_input)
  ),
  survey_catchability_rw = list(
    par = "ln_srv_q_devs",
    form = "rw",
    setup = list(srvsel = list(srv_q_model = "rw")),
    process = list(ln_sigma_srv_q = log(sigma))
  ),
  movement_ar1 = list(
    par = "move_devs",
    form = "ar1",
    setup = list(move = list(use_fixed_movement = 0, Fixed_Movement = NA, move_year_re = "ar1")),
    process = list(move_pe_pars = array(rep(c(log(sigma), 0, rho_input), each = 2), dim = c(2, 1, 3)))
  )
)

# a model with one kind of deviation, whose fitted years have the same deviations with and without projected years
dev_input <- function(case, n_proj_yrs_devs, projected = 0) {

  build <- sweep_input
  body(build) <- do.call(substitute, list(body(build), list(Setup_Mod_Dim = bquote(function(...) Setup_Mod_Dim(..., n_proj_yrs_devs = .(n_proj_yrs_devs))))))
  input_list <- suppressWarnings(suppressMessages(do.call(build, c(list(dims = dev_dims), case$setup))))
  for(name in names(case$process)) input_list$par[[name]][] <- case$process[[name]]
  if(!is.null(case$dsem_process)) {
    series <- dsem_series(input_list, case$dsem_process)
    arrows <- c(paste0(series, " -> ", series, ", 1, NA, ", rho), paste0(series, " <-> ", series, ", 0, NA, ", sigma))
    input_list <- suppressWarnings(suppressMessages(Setup_Mod_DSEM(input_list, arrows, NULL)))
  }

  # year is the dimension the projected years extend
  devs <- input_list$par[[case$par]]
  year_dim <- which(dim(devs) == dev_dims$n_yrs + n_proj_yrs_devs)[1]
  year <- slice.index(devs, year_dim)
  set.seed(3)
  devs[year <= dev_dims$n_yrs] <- stats::rnorm(sum(year <= dev_dims$n_yrs), mean = 0.2, sd = 0.1)
  devs[year > dev_dims$n_yrs] <- projected
  devs[is.na(input_list$map[[case$par]])] <- 0
  input_list$par[[case$par]] <- devs

  return(list(input_list = input_list, year = year))

}

test_that("projected deviations follow from the last fitted year and leave the fitted years alone", {

  for(name in names(dev_cases)) {

    # the deviations integrated out, with and without projected years
    case <- dev_cases[[name]]
    likelihood <- numeric(0)
    devs <- list()
    for(n_proj_yrs_devs in c(0, n_proj)) {
      model <- dev_input(case, n_proj_yrs_devs)
      obj <- suppressWarnings(suppressMessages(fit_model(model$input_list$data, model$input_list$par, model$input_list$map, random = case$par, do_optim = FALSE, silent = TRUE)))
      other_penalty <- if(case$par == "ln_RecDevs") 0 else sum(obj$rep$Rec_nLL) # recruitment is only integrated in its own case
      likelihood <- c(likelihood, as.numeric(obj$fn(obj$par)) - other_penalty)
      devs[[length(devs) + 1]] <- obj$env$parList(par = obj$env$last.par)[[case$par]]
    } # end n_proj_yrs_devs loop
    fitted <- model$year <= dev_dims$n_yrs
    expect_true(all(is.finite(likelihood)), info = name)
    expect_lt(abs(likelihood[2] - likelihood[1]), 1e-6) # of about a million
    expect_equal(as.vector(devs[[2]][fitted]), as.vector(devs[[1]]), tolerance = 1e-8, info = name)

    # nothing is observed past the fit, so each year is what the process expects from the year before
    is_est <- !is.na(model$input_list$map[[case$par]])
    center <- rep(0, dev_dims$n_yrs + n_proj)
    if(case$par == "ln_RecDevs") { # minus half the variance, so that mean recruitment stays R0
      variance <- if(case$form == "ar1") sigma^2 / (1 - rho^2) else sigma^2
      if(!is.null(case$dsem_process)) variance <- variance * (1 - rho^(2 * seq_along(center)))
      center <- center - variance / 2
    }
    for(y in dev_dims$n_yrs + 1:n_proj) {
      expect_identical(is_est[model$year == y], is_est[model$year == dev_dims$n_yrs], info = name)
      before <- devs[[2]][model$year == y - 1 & is_est]
      expected <- switch(case$form,
        iid = rep(center[y], length(before)),
        rw = before,
        ar1 = center[y] + rho * (before - center[y - 1])
      )
      expect_equal(devs[[2]][model$year == y & is_est], expected, tolerance = 1e-6, info = paste(name, "year", y))
    } # end y loop

  } # end name loop

})

# Closed Loop ------------------------------------------------------------------

# the operating model over the fitted years and four more, fished at the same F
closed_loop <- function(model, n_sims = 1) {
  fit <- evaluate_input(model$input_list)
  sim_list <- suppressWarnings(suppressMessages(condition_closed_loop_simulations(
    closed_loop_yrs = 4,
    n_sims = n_sims,
    data = fit$data,
    parameters = fit$parameters,
    mapping = fit$mapping,
    sd_rep = list(par.fixed = fit$par, par.random = NULL),
    rep = fit$rep,
    random = NULL
  )))
  sim_list$Fmort[,dev_dims$n_yrs + 1:4,,,] <- 0.1
  set.seed(9)
  sim_env <- suppressMessages(Setup_sim_env(sim_list))
  for(sim in 1:n_sims) for(y in 1:sim_list$n_yrs) run_annual_cycle(y, sim, sim_env)
  return(list(fit = fit, sim_env = sim_env))
}

test_that("a closed loop is the same whether or not the fit has projected years", {

  for(name in names(dev_cases)) {

    # the projected deviations are far from the fitted ones, so a closed loop reading them would show
    case <- dev_cases[[name]]
    without <- closed_loop(dev_input(case, n_proj_yrs_devs = 0))$sim_env
    with_projected <- closed_loop(dev_input(case, n_proj_yrs_devs = n_proj, projected = 1.5))$sim_env
    expect_true(all(without$SSB > 0), info = name)
    for(quantity in c("NAA", "SSB", "Rec", "fish_sel", "srv_sel", "fish_q", "srv_q", "Movement", "TrueCatch", "ObsFishIdx", "ObsSrvIdx")) {
      expect_equal(with_projected[[quantity]], without[[quantity]], tolerance = 1e-10, info = paste(name, quantity))
    } # end quantity loop

  } # end name loop

})

test_that("a closed loop keeps the fit's selectivity surface in the fitted years", {

  # the surface is divided by its mean over the fitted years, which a closed loop has to keep in every replicate
  surface <- list(
    par = "ln_fishsel_devs",
    setup = list(fishsel = list(
      cont_tv_fish_sel = "2dar1_Fleet_1",
      fishsel_pe_pars_spec = "fix",
      fish_sel_devs_spec = "est_all",
      fish_sel_mean_std = "all_years"
    )),
    process = list(fishsel_pe_pars = array(rep(c(rho_input, rho_input, 0, log(sigma)), each = 2), dim = c(2, 4, 1, 1)))
  )
  loop <- closed_loop(dev_input(surface, n_proj_yrs_devs = n_proj, projected = 0.3), n_sims = 3)
  fitted_yrs <- 1:dev_dims$n_yrs
  for(sim in 1:3) {
    expect_equal(as.vector(loop$sim_env$fish_sel[,,fitted_yrs,,,,,sim]), as.vector(loop$fit$rep$fish_sel[,,fitted_yrs,,,,]), tolerance = 1e-12, info = paste("replicate", sim))
  } # end sim loop
  expect_gt(max(abs(loop$sim_env$fish_sel[,,dev_dims$n_yrs + 1:4,,,,,1] - loop$sim_env$fish_sel[,,dev_dims$n_yrs + 1:4,,,,,2])), 0.01) # drawn after them

})

test_that("a closed loop draws movement deviations that differ by age and sex as well as year", {

  for(move_age_re in c("iid", "ar1")) {
    input_list <- suppressMessages(sweep_input(
      dims = utils::modifyList(dev_dims, list(n_sexes = 2)),
      move = list(use_fixed_movement = 0, Fixed_Movement = NA, move_year_re = "ar1", move_age_re = move_age_re, move_sex_re = "iid")
    ))
    input_list$par$move_pe_pars[,,1] <- log(sigma)
    loop <- closed_loop(list(input_list = input_list))
    drawn <- loop$sim_env$move_devs[1,1,1,dev_dims$n_yrs + 1:4,1,2:3,,1] # by year, age and sex
    expect_equal(length(unique(as.vector(drawn))), length(drawn), info = move_age_re)
  } # end move_age_re loop

})

# Projected Movement -----------------------------------------------------------

test_that("fixed movement stays as given when a model has projected years", {

  # the share staying put falls with age and rises by year
  Fixed_Movement <- array(0, dim = c(1, 2, 2, dev_dims$n_yrs, 1, dev_dims$n_ages, 1)) # population, from, to, year, season, age, sex
  for(y in 1:dev_dims$n_yrs) {
    for(a in 1:dev_dims$n_ages) {
      stay <- 0.9 - 0.1 * a + 0.02 * y
      for(r in 1:2) {
        Fixed_Movement[1,r,r,y,1,a,1] <- stay
        Fixed_Movement[1,r,3 - r,y,1,a,1] <- 1 - stay
      } # end r loop
    } # end a loop
  } # end y loop

  fixed <- list(par = "ln_RecDevs", setup = list(move = list(use_fixed_movement = 1, Fixed_Movement = Fixed_Movement)))
  Movement <- suppressMessages(evaluate_input(dev_input(fixed, n_proj_yrs_devs = n_proj)$input_list))$rep$Movement
  expect_equal(as.vector(Movement[,,,1:dev_dims$n_yrs,,,]), as.vector(Fixed_Movement))
  for(y in dev_dims$n_yrs + 1:n_proj) expect_equal(as.vector(Movement[,,,y,,,]), as.vector(Fixed_Movement[,,,dev_dims$n_yrs,,,]), info = paste("year", y)) # as in the last fitted year

})

test_that("each projected year moves fish with that year's movement", {

  n_proj_yrs <- n_proj + 1 # the first replays the last fitted year
  input_list <- dev_input(dev_cases$movement_ar1, n_proj_yrs_devs = n_proj)$input_list
  set.seed(5)
  input_list$par$move_devs[] <- stats::rnorm(length(input_list$par$move_devs), mean = 0, sd = 0.8)

  for(move_opt in c("average", "propagate")) {
    projected <- suppressMessages(Setup_Mod_Projection(input_list, n_proj_yrs = n_proj_yrs, f_opt = "terminal", move_opt = move_opt))
    rep <- evaluate_input(projected)$rep
    last_yr <- dev_dims$n_yrs
    for(y in 1:n_proj) {
      movement_yr <- if(move_opt == "propagate") last_yr + y else last_yr
      for(a in 1:(dev_dims$n_ages - 2)) {
        total_mortality <- rep$natmort[1,,last_yr,1,a,1] + rep$Fmort[,last_yr,1,1] * rep$fish_sel[1,,last_yr,1,a,1,1]
        survivors <- rep$proj_NAA[1,,y,1,a,1] * exp(-total_mortality)
        moved <- as.vector(survivors %*% rep$Movement[1,,,movement_yr,1,a + 1,1]) # from region by to region
        expect_equal(as.vector(rep$proj_NAA[1,,y + 1,1,a + 1,1]), moved, tolerance = 1e-10, info = paste(move_opt, "year", y, "age", a))
      } # end a loop
    } # end y loop
  } # end move_opt loop
  expect_gt(max(abs(rep$Movement[,,,last_yr + 1,,,] - rep$Movement[,,,last_yr,,,])), 0.05) # each year's movement is its own

})

test_that("movement covariates given for the projected years leave the fitted years alone", {

  # preference for a region follows a covariate, straight or through a spline, that goes on rising after the fit
  n_yrs <- dev_dims$n_yrs
  warm_by_year <- c(seq(0.5, 1, length.out = n_yrs), 1.4, 1.8, 2.2)
  movement_with <- function(preference_formula, warm_by_year, n_proj_yrs_devs) {
    covariates <- expand.grid(pop = 1, regions = 1:2, years = seq_along(warm_by_year), seas = 1, ages = 1:dev_dims$n_ages, sexes = 1)
    covariates$warm <- warm_by_year[covariates$years]
    covariates <- covariates[!is.na(covariates$warm),]
    setup <- list(move = list(use_fixed_movement = 0, Fixed_Movement = NA, move_type = "ctmc", ctmc_move_dat = covariates, adjacency_mat = 1 - diag(2),
                              diffusion_formula = ~ 1, preference_formula = preference_formula, ctmc_diffusion_bounds = "softplus"))
    input_list <- dev_input(list(par = "ln_RecDevs", setup = setup), n_proj_yrs_devs = n_proj_yrs_devs)$input_list
    input_list$par$move_preference_pars[] <- 0.6 * (-1)^seq_along(input_list$par$move_preference_pars)
    suppressMessages(evaluate_input(input_list))$rep
  }

  for(form in c("straight", "spline")) {
    preference_formula <- if(form == "straight") ~ 0 + factor(regions):warm else ~ 0 + factor(regions):splines::ns(warm, df = 2)
    fitted_only <- movement_with(preference_formula, warm_by_year[1:n_yrs], n_proj_yrs_devs = 0)
    with_projected <- movement_with(preference_formula, warm_by_year, n_proj_yrs_devs = n_proj)
    expect_equal(as.vector(with_projected$Movement[,,,1:n_yrs,,,]), as.vector(fitted_only$Movement), tolerance = 1e-10, info = form)
    expect_equal(with_projected$SSB, fitted_only$SSB, tolerance = 1e-10, info = form)
    for(k in 1:n_proj) expect_gt(max(abs(with_projected$Movement[,,,n_yrs + k,,,] - with_projected$Movement[,,,n_yrs + k - 1,,,])), 0.001) # each has its own
  } # end form loop

  # a projected year moves fish as a fitted year with its covariate would
  as_fitted <- movement_with(~ 0 + factor(regions):warm, c(warm_by_year[2:n_yrs], 1.4), n_proj_yrs_devs = 0)
  projected <- movement_with(~ 0 + factor(regions):warm, warm_by_year, n_proj_yrs_devs = n_proj)
  expect_equal(projected$Movement[,,,n_yrs + 1,,,], as_fitted$Movement[,,,n_yrs,,,], tolerance = 1e-10)

  # a projected year cannot be skipped
  expect_error(movement_with(~ 0 + factor(regions):warm, replace(warm_by_year, n_yrs + 2, NA), n_proj_yrs_devs = n_proj), paste("no rows for year\\(s\\)", n_yrs + 2))

})

# Plots ------------------------------------------------------------------------

test_that("selectivity and movement are plotted for the last fitted year", {

  fit <- evaluate_input(dev_input(dev_cases$movement_ar1, n_proj_yrs_devs = n_proj)$input_list)
  selex_plot <- get_selex_plot(rep = list(fit$rep), model_names = "model")
  biological_plot <- get_biological_plot(data = list(fit$data), rep = list(fit$rep), model_names = "model")
  expect_equal(unique(selex_plot[[1]]$data$Year), dev_dims$n_yrs)
  expect_equal(unique(selex_plot[[2]]$data$Year), dev_dims$n_yrs)
  expect_equal(unique(biological_plot[[1]][[1]]$data$Year), dev_dims$n_yrs)

})

test_that("weights, maps and penalties that leave a projected year with nothing to read are said or fixed", {

  build <- function(fishsel = list()) dev_input(list(par = "ln_RecDevs", setup = list(fishsel = fishsel)), n_proj_yrs_devs = n_proj)$input_list
  walk <- list(cont_tv_fish_sel = "rw_Fleet_1", fishsel_pe_pars_spec = "fix", fish_sel_devs_spec = "est_all")
  yrs_ahead <- dev_dims$n_yrs + seq_len(n_proj)

  # a missing weight stops only where the projection reads it
  input_list <- build()
  input_list$data$WAA_fish[,,dev_dims$n_yrs - 1,,,,] <- NA
  expect_no_error(Setup_Mod_Projection(input_list, n_proj_yrs = 2, rec_opt = "mean"))
  expect_error(evaluate_input(Setup_Mod_Projection(input_list, n_proj_yrs = 2, n_avg_yrs = 2, rec_opt = "mean")), "WAA_fish has missing values")

  # freeing the last recruitment deviations changes the fit
  dims_only <- sweep_input(dims = dev_dims, stop_after = "dim")
  dims_only$data$n_proj_yrs_devs <- n_proj
  expect_warning(Setup_Mod_Rec(dims_only, rec_model = "mean_rec", ln_global_R0 = log(1e6), dont_est_recdev_last = 1), "Setting dont_est_recdev_last to 0")

  # without a penalty nothing informs a projected deviation, so it is fixed
  estimated <- function(input_list) !is.na(array(input_list$map$ln_fishsel_devs, dim = dim(input_list$par$ln_fishsel_devs)))
  expect_true(all(estimated(build(fishsel = walk))[,yrs_ahead,1:2,1,1]))
  no_penalty <- build(fishsel = c(walk, list(fishsel_pe_wt = 0)))
  expect_false(any(estimated(no_penalty)[,yrs_ahead,,,]))
  expect_true(all(estimated(no_penalty)[,2:dev_dims$n_yrs,1:2,1,1]))

})
