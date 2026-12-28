# Long projections have to settle at the equilibrium the reference points describe. Fished at F40 the spawning biomass
# ends at B40 and unfished it ends at B0, with numbers at age equal to recruits times survival (1e-6), whichever process
# the projected deviations follow. Fished at Fmsy along a stock-recruitment curve it ends at Bmsy, in one region and in
# connected ones (1e-6), where the catch is highest (F within 0.1 percent). Fish get heavier over the fitted years there,
# and the curve is still that of the first year. Deviations that have returned to their mean leave nothing behind (1e-6).

library(SPoRC)
library(testthat)

n_yrs <- 22
n_proj_yrs <- 151 # long enough for every cohort and deviation in the fitted years to be gone
n_ahead <- n_proj_yrs - 1
natmort <- 0.2 # the sweep model's natural mortality
sigma <- 0.6
rho <- 0.8

# the sweep model with projected deviations
equil_input <- function(bias_correct_pe = "rec", dims = list(), ...) {
  build <- sweep_input
  body(build) <- do.call(substitute, list(body(build), list(Setup_Mod_Dim = bquote(function(...) Setup_Mod_Dim(..., n_proj_yrs_devs = .(n_ahead), bias_correct_pe = .(bias_correct_pe))))))
  dims <- utils::modifyList(list(n_regions = 1, n_sexes = 1, n_fish_fleets = 1, n_seas = 1, n_yrs = n_yrs, n_ages = 8), dims)
  suppressWarnings(suppressMessages(build(dims = dims, ...)))
}

# the report of a projection far past the fit
project_far <- function(input_list, ...) {
  input_list <- suppressWarnings(suppressMessages(Setup_Mod_Projection(input_list, n_proj_yrs = n_proj_yrs, ...)))
  suppressWarnings(suppressMessages(evaluate_input(input_list)))$rep
}

# two regions, where more fish move to region 2 than leave it
to_region_2 <- function(n_sexes, n_seas) {
  Fixed_Movement <- array(0, dim = c(1, 2, 2, n_yrs, n_seas, 8, n_sexes))
  Fixed_Movement[1,1,1,,,,] <- 0.7
  Fixed_Movement[1,1,2,,,,] <- 0.3
  Fixed_Movement[1,2,1,,,,] <- 0.1
  Fixed_Movement[1,2,2,,,,] <- 0.9
  return(Fixed_Movement)
}

# fish that get heavier over the fitted years, to twice their weight, while the curve comes from the first year (SR_ref_yr)
heavier_by_year <- function(input_list) {
  for(y in 1:n_yrs) input_list$data$WAA[,,y,,,] <- input_list$data$WAA[,,y,,,] * (1 + (y - 1) / (n_yrs - 1))
  return(input_list)
}

# a model with one recruitment history, whichever way its deviations are centered, and the projected deviations at
# their most likely values
rec_input <- function(RecDevs_model, bias_correct_pe = "rec", RecDevs_pen_center = "fixed") {

  input_list <- equil_input(bias_correct_pe, rec = list(RecDevs_model = RecDevs_model, RecDevs_pen_center = RecDevs_pen_center))
  input_list$par$ln_sigmaR[] <- log(sigma)
  if(RecDevs_model == "ar1") input_list$par$RecDevs_rho[] <- atanh(rho)

  # what the deviations are centered on
  variance <- if(RecDevs_model == "ar1") sigma^2 / (1 - rho^2) else sigma^2
  is_centered <- bias_correct_pe == "rec" && RecDevs_model != "rw" && RecDevs_pen_center == "fixed"
  center <- if(is_centered) -variance / 2 else 0

  # the fitted years, with R0 and the initial ages offsetting the center
  set.seed(8)
  devs <- stats::rnorm(n = n_yrs, mean = 0, sd = sigma)
  input_list$par$ln_global_R0[] <- input_list$par$ln_global_R0 - center
  input_list$par$ln_InitDevs[] <- center
  input_list$par$ln_RecDevs[1,1,1:n_yrs] <- center + devs

  # the projected years
  ahead <- 1:n_ahead
  projected <- rep(center, n_ahead)
  if(RecDevs_pen_center == "own_mean") projected <- rep(mean(devs), n_ahead)
  if(RecDevs_model == "ar1") projected <- center + rho^ahead * devs[n_yrs]
  if(RecDevs_model == "rw") projected <- rep(devs[n_yrs], n_ahead)
  input_list$par$ln_RecDevs[1,1,n_yrs + ahead] <- projected

  return(input_list)

}

test_that("a long projection settles at B40, B0 and mean recruitment under every recruitment process", {

  cases <- list(
    c("iid", "none", "fixed"),
    c("iid", "rec", "fixed"),
    c("iid", "rec", "own_mean"),
    c("ar1", "none", "fixed"),
    c("ar1", "rec", "fixed"),
    c("rw", "rec", "fixed")
  )
  survival <- exp(-natmort * 0:7)
  survival[8] <- survival[8] / (1 - exp(-natmort)) # plus group

  projected <- list()
  for(case in cases) {

    name <- paste(case, collapse = " ")
    input_list <- rec_input(RecDevs_model = case[1], bias_correct_pe = case[2], RecDevs_pen_center = case[3])
    fished <- project_far(input_list, f_opt = "refpt", refpt_what = "SPR", SPR_x = 0.4)
    unfished <- project_far(input_list, f_opt = "input", f_input = array(0, dim = c(1, n_proj_yrs)))

    # the projected deviations are where a fit would put them
    obj <- suppressWarnings(suppressMessages(evaluate_input(input_list)))
    slope <- obj$gr(obj$par)[names(obj$par) == "ln_RecDevs"]
    expect_lt(max(abs(slope[n_yrs + 1:n_ahead])), 1e-10)

    # recruitment returns to its mean, other than a random walk, which stays at the last recruitment
    mean_rec <- mean(fished$Rec[1,1,1:(n_yrs - 1)])
    settled_rec <- if(case[1] == "rw") fished$Rec[1,1,n_yrs] else mean_rec
    expect_equal(fished$proj_NAA[1,1,n_proj_yrs,1,1,1], settled_rec, tolerance = 1e-6, info = name)
    if(case[1] != "ar1") expect_equal(fished$proj_NAA[1,1,2:n_proj_yrs,1,1,1], rep(settled_rec, n_ahead), tolerance = 1e-6, info = name)

    # and the stock to its equilibrium
    b40 <- sum(fished$proj_b_ref_pt)
    expect_equal(fished$proj_SSB[1,1,n_proj_yrs], b40 * settled_rec / mean_rec, tolerance = 1e-6, info = name)
    expect_equal(unfished$proj_SSB[1,1,n_proj_yrs], b40 / 0.4 * settled_rec / mean_rec, tolerance = 1e-6, info = name)
    expect_equal(as.numeric(unfished$proj_NAA[1,1,n_proj_yrs,1,,1]), settled_rec * survival, tolerance = 1e-6, info = name)

    projected[[name]] <- fished$proj_NAA

  } # end case loop

  # one recruitment history has one projection, however its deviations are centered
  expect_equal(projected[["iid rec fixed"]], projected[["iid none fixed"]], tolerance = 1e-8)
  expect_equal(projected[["iid rec own_mean"]], projected[["iid none fixed"]], tolerance = 1e-8)
  expect_equal(projected[["ar1 rec fixed"]], projected[["ar1 none fixed"]], tolerance = 1e-8)

})

test_that("autocorrelated recruitment is projected at the mean of its simulated futures", {

  input_list <- rec_input(RecDevs_model = "ar1")
  devs <- input_list$par$ln_RecDevs[1,1,]
  variance <- sigma^2 / (1 - rho^2)
  center <- -variance / 2

  # recruitment averages R0, which is its mean over many years under the correction. a projection multiplies either that
  # mean or a stock-recruitment curve, which the deviations are measured from already
  R0 <- 100
  Rec <- array(R0, dim = c(1, 1, n_yrs))
  Rec[1,1,n_yrs] <- R0 * exp(devs[n_yrs])
  proj_args <- list(rec_opt = 1, n_proj_yrs = 7, rec_yrs = 1:(n_yrs - 1), Rec = Rec, bias_ramp = rep(1, n_yrs + n_ahead),
                    dsem_margvar_grid = NULL, data = input_list$data, pars = input_list$par)
  on_mean <- do.call(get_proj_rec_devs, proj_args)
  on_curve <- do.call(get_proj_rec_devs, c(proj_args, on_curve = TRUE))

  # futures from the last deviation
  set.seed(4)
  n_sims <- 2e5
  sim_dev <- rep(devs[n_yrs], n_sims)
  for(k in 1:6) {
    sim_dev <- center + rho * (sim_dev - center) + stats::rnorm(n = n_sims, mean = 0, sd = sigma)
    expect_equal(on_mean[1,1,k + 1], mean(exp(sim_dev)), tolerance = 0.02)
    expect_equal(on_curve[1,1,k + 1], mean(exp(sim_dev)), tolerance = 0.02)
  } # end k loop

})

test_that("a list from before the recruitment options existed projects as independent deviations", {

  input_list <- rec_input(RecDevs_model = "iid")
  older <- input_list
  older$data[c("RecDevs_model", "RecDevs_pen_center", "map_ln_RecDevs")] <- NULL
  expect_equal(
    project_far(older, f_opt = "refpt", refpt_what = "SPR", SPR_x = 0.4)$proj_NAA,
    project_far(input_list, f_opt = "refpt", refpt_what = "SPR", SPR_x = 0.4)$proj_NAA,
    tolerance = 1e-12
  )

})

test_that("recruitment linked to a dsem projects as the built in process with the same arrows", {

  arrows <- list(
    iid = paste0("rec <-> rec, 0, NA, ", sigma),
    ar1 = c(paste0("rec -> rec, 1, NA, ", rho), paste0("rec <-> rec, 0, NA, ", sigma)),
    rw = c("rec -> rec, 1, NA, 1", paste0("rec <-> rec, 0, NA, ", sigma))
  )
  for(RecDevs_model in names(arrows)) {
    built_in <- rec_input(RecDevs_model = RecDevs_model)
    linked <- equil_input(rec = list(RecDevs_model = "dsem"))
    linked <- suppressWarnings(suppressMessages(Setup_Mod_DSEM(linked, arrows[[RecDevs_model]], NULL)))
    for(par in c("ln_RecDevs", "ln_global_R0", "ln_InitDevs", "ln_sigmaR")) linked$par[[par]][] <- built_in$par[[par]]

    # as arrows a walk is corrected for its variance too, which grows by sigma^2 a year
    if(RecDevs_model == "rw") {
      linked$par$ln_RecDevs[1,1,n_yrs + 1:n_ahead] <- built_in$par$ln_RecDevs[1,1,n_yrs] - 0.5 * sigma^2 * 1:n_ahead
      obj <- suppressWarnings(suppressMessages(evaluate_input(linked)))
      expect_lt(max(abs(obj$gr(obj$par)[names(obj$par) == "ln_RecDevs"][n_yrs + 1:n_ahead])), 1e-8) # their most likely values
    }
    expect_equal(project_far(linked, f_opt = "refpt", refpt_what = "SPR", SPR_x = 0.4)$proj_NAA,
                 project_far(built_in, f_opt = "refpt", refpt_what = "SPR", SPR_x = 0.4)$proj_NAA, tolerance = 1e-6, info = RecDevs_model)
  } # end RecDevs_model loop

})

test_that("recruitment that follows a covariate is projected at the mean of its futures", {

  # an ar1 covariate with a variance of one, known in the fitted years
  n_yrs <- 40
  effect <- 0.5
  rho_x <- 0.6
  sigma_x <- sqrt(1 - rho_x^2)
  sigma <- 0.4
  set.seed(1)
  input_list <- equil_input(dims = list(n_yrs = n_yrs), rec = list(RecDevs_model = "dsem"))
  arrows <- c(paste0("x -> rec, 0, NA, ", effect), paste0("x -> x, 1, NA, ", rho_x), paste0("x <-> x, 0, NA, ", sigma_x), paste0("rec <-> rec, 0, NA, ", sigma))
  covariate <- data.frame(year = input_list$data$years, x = stats::rnorm(n_yrs))
  input_list <- suppressWarnings(suppressMessages(Setup_Mod_DSEM(input_list, arrows, covariate)))
  data <- input_list$data
  pars <- input_list$par

  # variance of the deviations given the covariate, which spreads past the fit
  k <- 1:n_ahead
  variance <- effect^2 * (1 - rho_x^(2 * k)) + sigma^2
  dsem_margvar_grid <- array(0, dim = dim(pars$dsem_x))
  dsem_margvar_grid[,data$dsem_link_col[1]] <- c(rep(sigma^2, n_yrs), variance)

  # many histories, with R0 of one
  error <- array(0, dim = c(100, 5))
  for(i in 1:nrow(error)) {
    x <- stats::rnorm(1)
    for(y in 2:n_yrs) x[y] <- rho_x * x[y - 1] + stats::rnorm(1, mean = 0, sd = sigma_x)
    devs <- effect * x - 0.5 * sigma^2 + stats::rnorm(n_yrs, mean = 0, sd = sigma)
    expected_dev <- effect * rho_x^k * x[n_yrs]
    pars$ln_RecDevs[1,1,] <- c(devs, expected_dev - 0.5 * variance)
    rec_devs <- get_proj_rec_devs(rec_opt = 1, n_proj_yrs = 6, rec_yrs = 1:n_yrs, Rec = array(exp(devs), dim = c(1, 1, n_yrs)), bias_ramp = rep(1, n_yrs + n_ahead),
                                  dsem_margvar_grid = dsem_margvar_grid, data = data, pars = pars)[1,1,-1]
    futures <- exp(expected_dev + 0.5 * effect^2 * (1 - rho_x^(2 * k)))[1:5] # recruitment averaged over them
    error[i,] <- log(rec_devs * mean(exp(devs)) / futures)
  } # end i loop
  expect_lt(max(abs(colMeans(error))), 0.02)

})

test_that("regions connected by movement each settle at their own B40, with two sexes and seasons", {

  dims <- list(n_regions = 2, n_sexes = 2, n_seas = 2)
  input_list <- equil_input(dims = dims, move = list(Fixed_Movement = to_region_2(n_sexes = 2, n_seas = 2)))
  input_list$par$ln_sigmaR[] <- log(sigma)
  set.seed(8)
  input_list$par$ln_RecDevs[1,,1:n_yrs] <- stats::rnorm(n = 2 * n_yrs, mean = -sigma^2 / 2, sd = sigma)
  input_list$par$ln_RecDevs[1,,n_yrs + 1:n_ahead] <- -sigma^2 / 2

  rep <- project_far(input_list, f_opt = "refpt", refpt_type = "multi_region", refpt_what = "global_SPR", SPR_x = 0.4)
  expect_equal(rep$proj_SSB[1,,n_proj_yrs], as.numeric(rep$proj_b_ref_pt[1,]), tolerance = 1e-6)
  expect_equal(rep$proj_NAA[1,,n_proj_yrs,,,], rep$proj_NAA[1,,n_proj_yrs - 1,,,], tolerance = 1e-8)

})

test_that("fished at Fmsy along the curve, every region settles at its own Bmsy", {

  # each reference point assumes density dependence of one kind, over the whole stock or within a region
  regions <- list(n_regions = 2, n_sexes = 2, n_seas = 2)
  moving <- list(Fixed_Movement = to_region_2(n_sexes = 2, n_seas = 2))
  cases <- list(
    MSY = list(dims = list(), rec_dd = "global", move = list(), refpt_type = "single_region"),
    global_MSY = list(dims = regions, rec_dd = "global", move = moving, refpt_type = "multi_region"),
    local_MSY = list(dims = regions, rec_dd = "local", move = moving, refpt_type = "multi_region")
  )
  for(rec_model in c("bh_rec", "ricker_rec")) {
    for(what in names(cases)) {

      # the fitted years have deviations, and the projected ones are at their mean
      input_list <- equil_input(dims = cases[[what]]$dims, rec = list(rec_model = rec_model, rec_dd = cases[[what]]$rec_dd, h_spec = "fix"), move = cases[[what]]$move)
      input_list <- heavier_by_year(input_list)
      input_list$par$steepness_h[] <- stats::qlogis((0.7 - 0.2) / 0.8) # steepness of 0.7
      input_list$par$ln_sigmaR[] <- log(sigma)
      set.seed(8)
      input_list$par$ln_RecDevs[,,1:n_yrs] <- stats::rnorm(n = length(input_list$par$ln_RecDevs[,,1:n_yrs]), mean = -sigma^2 / 2, sd = sigma)
      input_list$par$ln_RecDevs[,,n_yrs + 1:n_ahead] <- -sigma^2 / 2

      name <- paste(rec_model, what)
      refpt_type <- cases[[what]]$refpt_type
      fished <- project_far(input_list, f_opt = "refpt", refpt_type = refpt_type, refpt_what = what)
      expect_equal(as.numeric(fished$proj_SSB[1,,n_proj_yrs]), as.numeric(fished$proj_b_ref_pt[1,]), tolerance = 1e-6, info = name)
      expect_lt(sum(fished$proj_b_ref_pt), 0.6 * sum(fished$proj_virgin_b_ref_pt))

      # unfished it returns to its unfished biomass
      n_regions <- input_list$data$n_regions
      unfished <- project_far(input_list, f_opt = "input", f_input = array(0, dim = c(n_regions, n_proj_yrs)), recruitment_opt = rec_model)
      expect_equal(as.numeric(unfished$proj_SSB[1,,n_proj_yrs]), as.numeric(fished$proj_virgin_b_ref_pt[1,]), tolerance = 1e-6, info = name)

      # mean recruitment settles elsewhere, so the curve is what brings it to Bmsy
      if(n_regions == 1) {
        on_mean <- project_far(input_list, f_opt = "refpt", refpt_type = refpt_type, refpt_what = what, recruitment_opt = "mean_rec")
        expect_gt(abs(sum(on_mean$proj_SSB[1,,n_proj_yrs]) / sum(fished$proj_b_ref_pt) - 1), 0.01)
      }

    } # end what loop
  } # end rec_model loop

})

test_that("the catch settles at its highest when fished at Fmsy", {

  # regions with their own weights, and populations with their own recruitment, straying and share of recruits by region
  one_pop <- list(n_regions = 2)
  one_region <- list(n_pop = 2, natal_region = c(1, 1))
  two_pops <- list(n_regions = 2, n_pop = 2, natal_region = c(1, 2))
  moving <- list(Fixed_Movement = to_region_2(n_sexes = 1, n_seas = 1))
  moving_pops <- list(Fixed_Movement = array(rep(moving$Fixed_Movement, each = 2), dim = c(2, 2, 2, n_yrs, 1, 8, 1)))
  cases <- list(
    global = list(what = "global_MSY", rec_model = "bh_rec", rec_dd = "global", dims = one_pop, move = moving),
    local = list(what = "local_MSY", rec_model = "bh_rec", rec_dd = "local", dims = one_pop, move = moving),
    local_steep = list(what = "local_MSY", rec_model = "ricker_rec", rec_dd = "local", dims = one_pop, move = moving, steepness = 0.9),
    straying = list(what = "MSY", rec_model = "ricker_rec", rec_dd = "local", dims = one_region, move = list()),
    local_pops = list(what = "local_MSY", rec_model = "bh_rec", rec_dd = "local", dims = two_pops, move = moving_pops),
    fleets = list(what = "MSY", rec_model = "bh_rec", rec_dd = "global", dims = list(n_sexes = 2, n_fish_fleets = 2, n_seas = 2), move = list()),
    moving_fleets = list(what = "global_MSY", rec_model = "bh_rec", rec_dd = "global", dims = c(one_pop, list(n_sexes = 2, n_fish_fleets = 2, n_seas = 2)), move = list(Fixed_Movement = to_region_2(n_sexes = 2, n_seas = 2)))
  )
  for(name in names(cases)) {

    case <- cases[[name]]
    steepness <- if(is.null(case$steepness)) 0.7 else case$steepness
    input_list <- suppressWarnings(suppressMessages(sweep_input(
      dims = utils::modifyList(list(n_regions = 1, n_sexes = 1, n_fish_fleets = 1, n_seas = 1, n_yrs = n_yrs, n_ages = 8), case$dims),
      rec = list(rec_model = case$rec_model, rec_dd = case$rec_dd, h_spec = "fix"),
      move = case$move
    )))
    input_list$par$steepness_h[] <- stats::qlogis((steepness - 0.2) / 0.8)
    n_pop <- input_list$data$n_pop
    n_regions <- input_list$data$n_regions
    if(n_regions == 2) { # fish weigh less in region 2
      input_list$data$WAA[,2,,,,] <- 0.7 * input_list$data$WAA[,2,,,,]
      input_list$data$WAA_fish[,2,,,,,] <- 0.7 * input_list$data$WAA_fish[,2,,,,,]
    }
    if(input_list$data$n_fish_fleets == 2) { # fleets and sexes with weights of their own, the second fleet's young fish light
      for(a in 1:8) input_list$data$WAA_fish[,,,,a,,2] <- input_list$data$WAA_fish[,,,,a,,2] * (a / 8)
      input_list$data$WAA_fish[,,,,,2,] <- 0.6 * input_list$data$WAA_fish[,,,,,2,]
    }
    input_list <- heavier_by_year(input_list)
    if(n_pop == 2) { # a third as many recruits in population 2
      input_list$par$ln_global_R0[2,] <- input_list$par$ln_global_R0[1,] + log(1 / 3)
      input_list$data$use_fixed_stray_rate <- 1
      input_list$data$fixed_stray_rate[1,] <- 0.1
      input_list$data$fixed_stray_rate[2,] <- 0.25
      if(n_regions == 2) input_list$par$rec_region_prop_pars[] <- log(c(3 / 7, 7 / 3)) # 70 percent of recruits in the natal region
    }
    fit <- suppressWarnings(evaluate_input(input_list))
    refpts <- Get_Reference_Points(data = fit$data, rep = fit$rep, type = if(n_regions == 1) "single_region" else "multi_region", what = case$what)

    # where a long projection along the curve ends at a constant F
    inputs <- build_projection_inputs(data = fit$data, rep = fit$rep, refpts = refpts, n_proj_yrs = 151, recruitment_opt = case$rec_model)
    settle_at <- function(log_change) {
      inputs$f_ref_pt[] <- refpts$f_ref_pt * exp(log_change)
      out <- do.call(Do_Population_Projection, c(inputs, list(fmort_opt = "Input")))
      list(SSB = as.numeric(out$proj_SSB[,,150]), catch = sum(out$proj_Catch[,,150,,]))
    }
    at_Fmsy <- settle_at(rep(0, n_regions))
    expect_equal(at_Fmsy$SSB, as.numeric(refpts$b_ref_pt), tolerance = 1e-6, info = name)
    MSY <- if(case$what == "local_MSY") refpts$obj$rep$Yield_total else sum(refpts$obj$rep$Yield)
    expect_equal(at_Fmsy$catch, MSY, tolerance = 1e-6, info = name)

    # the catch after fishing a little less and a little more, whose peak is at Fmsy
    changes <- if(case$what == "local_MSY") diag(n_regions) else matrix(1, 1, n_regions) # one region at a time, or all together
    for(k in 1:nrow(changes)) {
      less <- settle_at(-0.02 * changes[k,])$catch
      more <- settle_at(0.02 * changes[k,])$catch
      expect_lt(max(less, more), at_Fmsy$catch)
      expect_lt(abs(0.02 * (less - more) / (2 * (less + more - 2 * at_Fmsy$catch))), 0.001) # peak of the curve through the three
    } # end k loop

  } # end name loop

})

test_that("a state on numbers at age settles at B40 with its innovations at their centers", {

  sigma_naa <- 0.4
  for(bias_correct_pe in c("rec", "all")) {
    for(NAA_re in c("iid", "2dar1")) {

      # the state starts at the deterministic numbers, so its fitted innovations are zero
      deterministic <- suppressWarnings(suppressMessages(evaluate_input(equil_input(bias_correct_pe))))$rep$NAA
      seed <- log(array(deterministic[,,1:n_yrs,,,], dim = c(1, 1, n_yrs, 1, 8, 1)))
      input_list <- equil_input(bias_correct_pe, biol = list(NAA_re = NAA_re, NAA_sigma_spec = "fix", ln_NAA = seed))
      input_list$par$ln_sigmaNAA[] <- log(sigma_naa)
      input_list$par$ln_RecDevs[1,1,n_yrs + 1:n_ahead] <- -exp(input_list$par$ln_sigmaR[2,1,1])^2 / 2

      # projected innovations at their most likely values, which go from zero to what the state is centered on
      rho_year <- if(NAA_re == "2dar1") rho else 0
      rho_age <- if(NAA_re == "2dar1") 0.3 else 0
      if(NAA_re == "2dar1") input_list$par$NAA_pe_pars[1,1,1:2,1] <- atanh(c(rho_age, rho_year))
      center <- if(bias_correct_pe == "all") -0.5 * sigma_naa^2 / ((1 - rho_age^2) * (1 - rho_year^2)) else 0
      for(a in input_list$data$naa_re_ages) input_list$par$ln_NAA[1,1,n_yrs + 1:n_ahead,1,a,1] <- center * (1 - rho_year^(1:n_ahead))
      obj <- suppressWarnings(suppressMessages(evaluate_input(input_list)))
      is_projected <- slice.index(input_list$par$ln_NAA, 3) > n_yrs
      slope <- obj$gr(obj$par)[names(obj$par) == "ln_NAA"][is_projected[!is.na(input_list$map$ln_NAA)]]
      expect_lt(max(abs(slope)), 1e-8)

      # an innovation at its center leaves the numbers it multiplies at their mean, so the stock settles where it does
      # without the state. independent innovations are there from the first projected year
      name <- paste(NAA_re, bias_correct_pe)
      with_state <- project_far(input_list, f_opt = "refpt", refpt_what = "SPR", SPR_x = 0.4)
      without_state <- project_far(input_list, f_opt = "refpt", refpt_what = "SPR", SPR_x = 0.4, naa_opt = "terminal")
      yrs <- if(NAA_re == "iid") 1:n_proj_yrs else n_proj_yrs
      expect_equal(with_state$proj_SSB[1,1,n_proj_yrs], sum(with_state$proj_b_ref_pt), tolerance = 1e-6, info = name)
      expect_equal(with_state$proj_NAA[1,1,yrs,1,,1], without_state$proj_NAA[1,1,yrs,1,,1], tolerance = 1e-6, info = name)

    } # end NAA_re loop
  } # end bias_correct_pe loop

})

test_that("deviations in growth, selectivity and movement leave nothing behind, and a random walk stays at the last year", {

  n_ahead <- 30 # enough at the high fishing mortality below
  build_len <- function(...) suppressWarnings(suppressMessages(ret_len_input(biol = list(...), n_proj_yrs_devs = n_ahead)))
  build_age <- function(...) {
    build <- sweep_input
    body(build) <- do.call(substitute, list(body(build), list(Setup_Mod_Dim = bquote(function(...) Setup_Mod_Dim(..., n_proj_yrs_devs = .(n_ahead))))))
    suppressWarnings(suppressMessages(build(dims = list(n_regions = 2, n_sexes = 1, n_fish_fleets = 1, n_yrs = 6, n_ages = 5), ...)))
  }

  # the deviations, their model, what the projection takes from the projected years, and the share of a deviation left
  # after a year (none if independent, all of it under a random walk)
  growth_opts <- list(growth_opt = "propagate", sel_opt = "propagate")
  cases <- list(
    growth_rw = list(par = "ln_growth_devs", input = build_len(growth_tv_model = c(L2 = "rw"), growth_tv_sigma_spec = "fix"), opts = growth_opts, left = 1),
    growth_surface = list(par = "ln_growth_semipar_devs", input = build_len(growth_semipar = "2dar1"), opts = growth_opts, left = 0.6),
    selectivity_iid = list(
      par = "ln_fishsel_devs",
      input = build_age(fishsel = list(cont_tv_fish_sel = "iid_Fleet_1", fishsel_pe_pars_spec = "fix", fish_sel_devs_spec = "est_all")),
      opts = list(sel_opt = "propagate"),
      left = 0
    ),
    selectivity_rw = list(
      par = "ln_fishsel_devs",
      input = build_age(fishsel = list(cont_tv_fish_sel = "rw_Fleet_1", fishsel_pe_pars_spec = "fix", fish_sel_devs_spec = "est_all")),
      opts = list(sel_opt = "propagate"),
      left = 1
    ),
    movement_ar1 = list(
      par = "move_devs",
      input = build_age(move = list(use_fixed_movement = 0, Fixed_Movement = NA, move_year_re = "ar1")),
      opts = list(move_opt = "propagate"),
      left = 0.6
    )
  )

  for(name in names(cases)) {

    # the same deviations in every fitted year, and what is left of them in each projected year
    par <- cases[[name]]$par
    with_devs <- without_devs <- cases[[name]]$input
    n_fit_yrs <- length(with_devs$data$years)
    n_regions <- with_devs$data$n_regions
    devs <- with_devs$par[[par]]
    year <- slice.index(devs, which(dim(devs) == n_fit_yrs + n_ahead)[1])
    set.seed(2)
    fitted_devs <- stats::rnorm(n = sum(year == 1), mean = 0.3, sd = 0.2)
    for(y in 1:(n_fit_yrs + n_ahead)) devs[year == y] <- fitted_devs * cases[[name]]$left^max(y - n_fit_yrs, 0)
    devs[is.na(with_devs$map[[par]])] <- 0
    with_devs$par[[par]] <- devs
    without_devs$par[[par]][] <- 0

    # spawning biomass at the end of a long projection at one fishing mortality
    settled_ssb <- function(input_list, opts) {
      args <- list(input_list = input_list, n_proj_yrs = n_ahead + 1, f_opt = "input", f_input = array(0.6, dim = c(n_regions, n_ahead + 1)))
      input_list <- suppressWarnings(suppressMessages(do.call(Setup_Mod_Projection, c(args, opts))))
      suppressWarnings(suppressMessages(evaluate_input(input_list)))$rep$proj_SSB[1,,n_ahead + 1]
    }
    projected <- settled_ssb(with_devs, cases[[name]]$opts)
    at_last_year <- settled_ssb(with_devs, list(n_avg_yrs = 1))
    at_no_devs <- settled_ssb(without_devs, cases[[name]]$opts)
    expect_equal(projected, if(cases[[name]]$left == 1) at_last_year else at_no_devs, tolerance = 1e-6, info = name)
    expect_gt(max(abs(at_last_year / at_no_devs - 1)), 1e-3) # the two would be told apart

  } # end name loop

})
