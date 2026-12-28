# Growth deviations when the model has projected years (n_proj_yrs_devs > 0), under growth by year and growth followed by
# cohort. The fitted years have to match the same model without projected years (1e-12), the penalties match densities by
# hand (1e-10), the projected deviations follow from the last fitted ones (1e-6), and the operating model grows fish as the
# fit does (1e-10).

library(SPoRC)
library(testthat)

# Setup ----------------------------------------------------------------------

n_proj <- 3

# two regions and sexes with deviations on L1, L2 and K, or on mean length at each age. the fitted years have the same
# deviations with and without projected years, and the projected years have larger ones, so reading those would show
growth_devs_input <- function(n_proj_yrs_devs, growth_tv_type, growth_tv_model = "none", growth_semipar = "none") {

  d <- ret_len
  input_list <- suppressWarnings(suppressMessages(ret_len_input(
    biol = list(
      growth_tv_type = growth_tv_type,
      growth_tv_model = c(L1 = growth_tv_model, L2 = growth_tv_model, K = growth_tv_model),
      growth_semipar = growth_semipar
    ),
    n_proj_yrs_devs = n_proj_yrs_devs
  )))

  # each region, parameter and sex has its own sd
  for(r in 1:d$n_regions) {
    for(k in 1:3) {
      for(s in 1:d$n_sexes) {
        input_list$par$growth_pe_pars[1,r,k,s,1] <- log(0.08 + 0.02 * r + 0.01 * k + 0.03 * s)
      } # end s loop
    } # end k loop
  } # end r loop

  set.seed(1)
  fitted_devs <- stats::rnorm(d$n_regions * d$n_yrs * 3 * d$n_sexes, mean = 0, sd = 0.1)
  fitted_surface <- stats::rnorm(d$n_regions * d$n_yrs * d$n_ages * d$n_sexes, mean = 0, sd = 0.05)
  projected_devs <- stats::rnorm(d$n_regions * n_proj_yrs_devs * 3 * d$n_sexes, mean = 0, sd = 0.3)
  projected_surface <- stats::rnorm(d$n_regions * n_proj_yrs_devs * d$n_ages * d$n_sexes, mean = 0, sd = 0.15)
  if(growth_tv_model != "none") {
    input_list$par$ln_growth_devs[,,1:d$n_yrs,1:3,] <- fitted_devs
    input_list$par$ln_growth_devs[,,d$n_yrs + seq_len(n_proj_yrs_devs),1:3,] <- projected_devs
  }
  if(growth_semipar != "none") {
    input_list$par$ln_growth_semipar_devs[,,1:d$n_yrs,,] <- fitted_surface
    input_list$par$ln_growth_semipar_devs[,,d$n_yrs + seq_len(n_proj_yrs_devs),,] <- projected_surface
  }
  return(input_list)

}

# what each form expects of one region and sex's surface [year, age] after its first year, from the year before and, for
# the 3D forms, the younger age
surface_expected <- function(devs, pe_pars, growth_semipar) {
  expected <- array(0, dim = dim(devs)) # iid
  for(y in 2:nrow(devs)) {
    if(growth_semipar == "rw") expected[y,] <- devs[y - 1,]
    if(growth_semipar == "2dar1") expected[y,] <- tanh(pe_pars[2]) * devs[y - 1,]
    if(growth_semipar %in% c("3dmarg", "3dcond")) {
      for(a in 1:ncol(devs)) {
        expected[y,a] <- pe_pars[2] * devs[y - 1,a]
        if(a > 1) expected[y,a] <- expected[y,a] + pe_pars[1] * devs[y,a - 1] + pe_pars[3] * devs[y - 1,a - 1]
      } # end a loop
    }
  } # end y loop
  return(expected)
}

# log density of one region and sex's surface [year, age], from each form's definition
surface_log_density <- function(devs, pe_pars, growth_semipar) {

  n_yrs <- nrow(devs)
  n_ages <- ncol(devs)
  expected <- surface_expected(devs, pe_pars, growth_semipar)

  # each age has its own sd, and a walk's first year its own
  if(growth_semipar %in% c("iid", "rw")) {
    dev_sd <- matrix(exp(pe_pars[1:n_ages]), nrow = n_yrs, ncol = n_ages, byrow = TRUE)
    if(growth_semipar == "rw") dev_sd[1,] <- 5
    return(sum(stats::dnorm(devs, mean = expected, sd = dev_sd, log = TRUE)))
  }

  # one variance around the neighboring cells, where the first year only has the younger age
  if(growth_semipar == "3dcond") {
    expected[1,-1] <- pe_pars[1] * devs[1,-n_ages]
    return(sum(stats::dnorm(devs, mean = expected, sd = sqrt(exp(pe_pars[4])), log = TRUE)))
  }

  # an ar1 over ages by an ar1 over years
  if(growth_semipar == "2dar1") {
    rho_age <- tanh(pe_pars[1])
    rho_year <- tanh(pe_pars[2])
    marginal_sd <- exp(pe_pars[4]) / sqrt(1 - rho_age^2) / sqrt(1 - rho_year^2)
    correlation <- kronecker(rho_age^abs(outer(1:n_ages, 1:n_ages, "-")), rho_year^abs(outer(1:n_yrs, 1:n_yrs, "-")))
    covariance <- marginal_sd^2 * correlation
    log_determinant <- as.numeric(determinant(covariance)$modulus)
    devs <- as.vector(devs)
    return(-0.5 * (length(devs) * log(2 * pi) + log_determinant + sum(devs * solve(covariance, devs))))
  }

}

# a report entry over only the years the model without projected years has
in_fitted_years <- function(entry, reference) {
  if(is.null(dim(reference))) return(entry[seq_along(reference)])
  longer_dim <- which(dim(entry) != dim(reference))
  if(length(longer_dim) == 0) return(as.vector(entry))
  return(entry[slice.index(entry, longer_dim) <= dim(reference)[longer_dim]])
}

# Growth in the fitted years ---------------------------------------------------

test_that("each fitted year grows at its own deviations when there are projected years", {

  d <- ret_len
  for(growth_tv_type in c("curve", "cohort")) {

    input_list <- growth_devs_input(n_proj_yrs_devs = n_proj, growth_tv_type = growth_tv_type, growth_tv_model = "iid")
    expect_equal(dim(input_list$par$ln_growth_devs)[3], d$n_yrs + n_proj)
    rep <- evaluate_input(input_list)$rep

    for(r in 1:d$n_regions) {
      for(y in 1:d$n_yrs) {
        for(s in 1:d$n_sexes) {
          by_hand <- exp(input_list$par$ln_growth_pars[1,r,s,] + input_list$par$ln_growth_devs[1,r,y,,s])
          expect_equal(as.vector(rep$growth_pars_y[1,r,y,1:5,s]), by_hand, tolerance = 1e-12,
                       info = paste(growth_tv_type, "region", r, "year", y, "sex", s))
        } # end s loop
      } # end y loop
    } # end r loop

  } # end growth_tv_type loop

})

test_that("asking for projected years changes nothing in the fitted years", {

  for(growth_tv_type in c("curve", "cohort")) {

    without <- evaluate_input(growth_devs_input(n_proj_yrs_devs = 0, growth_tv_type = growth_tv_type, growth_tv_model = "iid"))$rep
    with <- evaluate_input(growth_devs_input(n_proj_yrs_devs = n_proj, growth_tv_type = growth_tv_type, growth_tv_model = "iid"))$rep

    # the projected years add their own densities to these two, checked below
    entries <- setdiff(names(without), c("growth_tv_nLL", "jnLL"))
    expect_gt(length(entries), 100)
    expect_true(all(c("mean_LAA_fish", "WAA", "SizeAgeTrans_fish", "NAA", "SSB", "PredCatch", "Catch_nLL", "FishLenComps_nLL") %in% entries))
    for(entry in entries) {
      expect_equal(in_fitted_years(with[[entry]], without[[entry]]), as.vector(without[[entry]]), tolerance = 1e-12,
                   info = paste(growth_tv_type, entry))
    } # end entry loop

    # the joint likelihood only gains the densities of the projected recruitment and growth deviations
    penalties_with <- sum(with$Rec_nLL) + with$growth_tv_nLL
    penalties_without <- sum(without$Rec_nLL) + without$growth_tv_nLL
    expect_equal(with$jnLL - penalties_with, without$jnLL - penalties_without, tolerance = 1e-12, info = growth_tv_type)

  } # end growth_tv_type loop

})

# Penalties --------------------------------------------------------------------

test_that("the penalty on the growth parameters covers the fitted and the projected years", {

  d <- ret_len
  for(growth_tv_type in c("curve", "cohort")) {
    for(growth_tv_model in c("iid", "rw")) {

      input_list <- growth_devs_input(n_proj_yrs_devs = n_proj, growth_tv_type = growth_tv_type, growth_tv_model = growth_tv_model)
      by_hand <- 0
      for(r in 1:d$n_regions) {
        for(k in 1:3) {
          for(s in 1:d$n_sexes) {
            devs <- input_list$par$ln_growth_devs[1,r,,k,s]
            dev_sd <- exp(input_list$par$growth_pe_pars[1,r,k,s,1])
            if(growth_tv_model == "iid") log_density <- stats::dnorm(devs, mean = 0, sd = dev_sd, log = TRUE)
            if(growth_tv_model == "rw") log_density <- c(stats::dnorm(devs[1], mean = 0, sd = 5, log = TRUE), stats::dnorm(diff(devs), mean = 0, sd = dev_sd, log = TRUE))
            expect_length(log_density, d$n_yrs + n_proj)
            by_hand <- by_hand - sum(log_density)
          } # end s loop
        } # end k loop
      } # end r loop
      expect_equal(as.numeric(evaluate_input(input_list)$rep$growth_tv_nLL), by_hand, tolerance = 1e-10, info = paste(growth_tv_type, growth_tv_model))

    } # end growth_tv_model loop
  } # end growth_tv_type loop

})

test_that("the penalty on the growth surface covers the fitted and the projected years", {

  d <- ret_len
  for(growth_tv_type in c("curve", "cohort")) {
    for(growth_semipar in c("iid", "rw", "3dcond", "2dar1")) {

      input_list <- growth_devs_input(n_proj_yrs_devs = n_proj, growth_tv_type = growth_tv_type, growth_semipar = growth_semipar)
      expect_false(anyNA(input_list$data$map_ln_growth_semipar_devs)) # every year is estimated
      by_hand <- 0
      for(r in 1:d$n_regions) {
        for(s in 1:d$n_sexes) {
          by_hand <- by_hand - surface_log_density(
            devs = input_list$par$ln_growth_semipar_devs[1,r,,,s],
            pe_pars = input_list$par$growth_pe_pars[1,r,,s,2],
            growth_semipar = growth_semipar
          )
        } # end s loop
      } # end r loop
      expect_equal(as.numeric(evaluate_input(input_list)$rep$growth_semipar_nLL), by_hand, tolerance = 1e-10, info = paste(growth_tv_type, growth_semipar))

    } # end growth_semipar loop
  } # end growth_tv_type loop

})

test_that("a list made before the growth surface was projected keeps its penalty", {

  # its projected years were left out of the map, and its penalty covers the fitted years only
  d <- ret_len
  for(growth_semipar in c("iid", "3dcond", "2dar1")) {
    input_list <- growth_devs_input(n_proj_yrs_devs = n_proj, growth_tv_type = "curve", growth_semipar = growth_semipar)
    is_projected <- slice.index(input_list$par$ln_growth_semipar_devs, 3) > d$n_yrs
    input_list$par$ln_growth_semipar_devs[is_projected] <- 0
    input_list$data$map_ln_growth_semipar_devs[is_projected] <- NA
    input_list$map$ln_growth_semipar_devs <- factor(replace(as.vector(input_list$data$map_ln_growth_semipar_devs), is_projected, NA))
    by_hand <- 0
    for(r in 1:d$n_regions) {
      for(s in 1:d$n_sexes) {
        by_hand <- by_hand - surface_log_density(
          devs = input_list$par$ln_growth_semipar_devs[1,r,1:d$n_yrs,,s],
          pe_pars = input_list$par$growth_pe_pars[1,r,,s,2],
          growth_semipar = growth_semipar
        )
      } # end s loop
    } # end r loop
    expect_equal(as.numeric(evaluate_input(input_list)$rep$growth_semipar_nLL), by_hand, tolerance = 1e-10, info = growth_semipar)
  } # end growth_semipar loop

})

test_that("growth followed by cohort needs a reference year of the curve from before it starts", {

  with_curve <- function(SR_ref_yr, growth_tv_type = "cohort", ...) {
    suppressWarnings(suppressMessages(ret_len_input(
      rec = list(rec_model = "bh_rec", h_spec = "fix", SR_ref_yr = SR_ref_yr),
      biol = list(growth_tv_type = growth_tv_type, growth_tv_model = c(L1 = "none", L2 = "none", K = "iid"), ...),
      waa_selected = 0
    )))
  }
  expect_error(evaluate_input(with_curve(SR_ref_yr = ret_len$n_yrs)), "growth_tv_type = 'curve'")
  expect_true(is.finite(evaluate_input(with_curve(SR_ref_yr = 1))$rep$jnLL))

  # weights given as data are there from the start, so the curve can read any year
  WAA <- array(0, dim = c(1, ret_len$n_regions, ret_len$n_yrs, ret_len$n_seas, ret_len$n_ages, ret_len$n_sexes))
  for(y in 1:ret_len$n_yrs) for(a in 1:ret_len$n_ages) WAA[,,y,,a,] <- (0.5 + 0.1 * y) * a^1.2
  weights <- list(waa_model = "data", WAA = WAA, WAA_fish = array(WAA, dim = c(dim(WAA), ret_len$n_fleets)), WAA_srv = array(WAA, dim = c(dim(WAA), 1)))
  Rec <- lapply(c("cohort", "curve"), function(growth_tv_type) {
    input_list <- do.call(with_curve, c(list(SR_ref_yr = ret_len$n_yrs, growth_tv_type = growth_tv_type), weights))
    input_list$par$ln_F_mean[] <- -30 # with no fishing the two differ in nothing the curve reads
    evaluate_input(input_list)$rep$Rec
  })
  expect_equal(Rec[[1]], Rec[[2]], tolerance = 1e-9)

})

# Integrated deviations ----------------------------------------------------------

test_that("integrating over the deviations gives the same likelihood with and without projected years", {

  # deviations on the growth parameters under both growth types, and every form of the surface
  cases <- rbind(
    expand.grid(growth_tv_type = c("curve", "cohort"), growth_tv_model = c("iid", "rw"), growth_semipar = "none", stringsAsFactors = FALSE),
    expand.grid(growth_tv_type = "curve", growth_tv_model = "none", growth_semipar = c("iid", "rw", "3dmarg", "3dcond", "2dar1"), stringsAsFactors = FALSE)
  )
  for(case in seq_len(nrow(cases))) {

    where <- paste(cases[case,], collapse = " ")
    growth_semipar <- cases$growth_semipar[case]
    random <- if(growth_semipar == "none") "ln_growth_devs" else "ln_growth_semipar_devs"
    marginal <- numeric(0)
    for(n_proj_yrs_devs in c(0, n_proj)) {
      input_list <- growth_devs_input(
        n_proj_yrs_devs = n_proj_yrs_devs,
        growth_tv_type = cases$growth_tv_type[case],
        growth_tv_model = cases$growth_tv_model[case],
        growth_semipar = growth_semipar
      )
      obj <- suppressWarnings(suppressMessages(fit_model(input_list$data, input_list$par, input_list$map, random = random, do_optim = FALSE, silent = TRUE)))
      marginal <- c(marginal, as.numeric(obj$fn(obj$par)) - sum(obj$rep$Rec_nLL)) # recruitment is not integrated here
    } # end n_proj_yrs_devs loop
    expect_true(all(is.finite(marginal)), info = where)
    expect_lt(abs(marginal[2] - marginal[1]), 1e-5) # the same value, not only the same to a share of it
    if(growth_semipar == "none") next

    # nothing is observed past the fit, so the projected deviations are what the form expects from the years before
    d <- ret_len
    past_fit <- d$n_yrs + 1:n_proj
    devs <- obj$env$parList(par = obj$env$last.par)$ln_growth_semipar_devs
    rep <- obj$report(obj$env$last.par)
    input_list$par$ln_growth_semipar_devs[] <- 0
    curve_length <- evaluate_input(input_list)$rep$mean_LAA_spawn # mean length at age without deviations
    for(r in 1:d$n_regions) {
      for(s in 1:d$n_sexes) {
        expected <- surface_expected(devs[1,r,,,s], input_list$par$growth_pe_pars[1,r,,s,2], growth_semipar)
        expect_equal(devs[1,r,past_fit,,s], expected[past_fit,], tolerance = 1e-6, info = where)
        expect_equal(as.vector(rep$mean_LAA_spawn[1,r,past_fit,1,,s]), as.vector(curve_length[1,r,past_fit,1,,s] * exp(expected[past_fit,])), tolerance = 1e-6, info = where)
      } # end s loop
    } # end r loop
    if(growth_semipar != "iid") expect_gt(max(abs(devs[,,past_fit,,])), 0.001) # and they are not zero

  } # end case loop

})

test_that("a growth surface given to the dsem has the same density over the projected years", {

  d <- ret_len
  input_list <- growth_devs_input(n_proj_yrs_devs = n_proj, growth_tv_type = "curve", growth_semipar = "iid")
  built_in <- evaluate_input(input_list)$rep

  # the same iid deviations as one arrow per age, region and sex
  arrows <- character(0)
  for(r in 1:d$n_regions) {
    for(a in 1:d$n_ages) {
      for(s in 1:d$n_sexes) {
        series <- paste0("growth_semipar_Pop_1_Region_", r, "_Age_", a, "_Sex_", s)
        arrows <- c(arrows, paste0(series, " <-> ", series, ", 0, sd_", r, "_", a, "_", s, ", ", exp(input_list$par$growth_pe_pars[1,r,a,s,2])))
      } # end s loop
    } # end a loop
  } # end r loop
  linked <- suppressMessages(Setup_Mod_DSEM(input_list, arrows, dsem_data = NULL, dsem_processes = "growth_semipar"))
  through_dsem <- evaluate_input(linked)$rep
  expect_equal(as.numeric(through_dsem$growth_semipar_nLL), 0)
  expect_equal(as.numeric(through_dsem$dsem_nLL), as.numeric(built_in$growth_semipar_nLL), tolerance = 1e-10)
  expect_equal(through_dsem$jnLL, built_in$jnLL, tolerance = 1e-10)

})

# Operating model ----------------------------------------------------------------

test_that("the operating model grows fish as a fit with projected years does", {

  d <- ret_len
  fit <- evaluate_input(growth_devs_input(n_proj_yrs_devs = n_proj, growth_tv_type = "cohort", growth_tv_model = "iid"))
  sim_list <- suppressWarnings(suppressMessages(condition_closed_loop_simulations(
    closed_loop_yrs = 2,
    n_sims = 1,
    data = fit$data,
    parameters = fit$parameters,
    mapping = fit$mapping,
    sd_rep = list(par.fixed = fit$par, par.random = NULL),
    rep = fit$rep,
    random = NULL
  )))
  sim_env <- suppressMessages(Setup_sim_env(sim_list))
  for(y in 1:d$n_yrs) run_annual_cycle(y, 1, sim_env)
  expect_equal(as.vector(sim_env$NAA[,,1:d$n_yrs,,,,1]), as.vector(fit$rep$NAA[,,1:d$n_yrs,,,]), tolerance = 1e-10)
  expect_equal(as.vector(sim_env$WAA[,,1:d$n_yrs,,,,1]), as.vector(fit$rep$WAA), tolerance = 1e-10)
  expect_equal(as.vector(sim_env$SizeAgeTrans_fish[,,1:d$n_yrs,,,,,,1]), as.vector(fit$rep$SizeAgeTrans_fish), tolerance = 1e-10)

})

test_that("a closed loop draws the same growth deviations whether or not the fit has projected years", {

  d <- ret_len
  n_closed_loop_yrs <- 5
  past_fit <- d$n_yrs + 1:n_closed_loop_yrs
  forms <- list(
    list(growth_semipar = "3dcond"),
    list(growth_semipar = "2dar1"),
    list(growth_semipar = "iid"),
    list(growth_tv_model = "iid"),
    list(growth_tv_model = "rw")
  )
  for(form in forms) {

    info <- paste(names(form), form)
    drawn <- list()
    for(n_proj_yrs_devs in c(0, n_proj)) {
      fit <- evaluate_input(do.call(growth_devs_input, c(list(n_proj_yrs_devs = n_proj_yrs_devs, growth_tv_type = "curve"), form)))
      sim_list <- suppressWarnings(suppressMessages(condition_closed_loop_simulations(
        closed_loop_yrs = n_closed_loop_yrs,
        n_sims = 1,
        data = fit$data,
        parameters = fit$parameters,
        mapping = fit$mapping,
        sd_rep = list(par.fixed = fit$par, par.random = NULL),
        rep = fit$rep,
        random = NULL
      )))
      set.seed(3)
      sim_env <- suppressMessages(Setup_sim_env(sim_list))
      drawn[[length(drawn) + 1]] <- if(names(form) == "growth_semipar") sim_env$ln_growth_semipar_devs else sim_env$ln_growth_devs[,,,1:3,,,drop = FALSE] # the first three are on L1, L2 and K
    } # end n_proj_yrs_devs loop

    expect_true(all(drawn[[2]][,,past_fit,,,] != 0), info = info)
    expect_equal(drawn[[2]], drawn[[1]], tolerance = 1e-10, info = info)

  } # end form loop

})
