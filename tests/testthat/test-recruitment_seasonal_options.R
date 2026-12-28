# Seasonal proportions of recruitment that vary by year, recruits that settle partway through a season, and several populations
# on one stock-recruitment curve. Each is checked against its definition by hand (1e-10), against the model it reduces to
# (1e-10), and in the operating model against the estimation model (1e-8).

library(SPoRC)
library(testthat)

n_yrs <- seas_rec_cfg$n_yrs
n_seas <- seas_rec_cfg$n_seas
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
rep_of <- function(input_list) quiet(evaluate_input(input_list))$rep

test_that("proportions given by year are the proportions each year's recruits enter at", {

  props <- seas_rec_props_by_yr()
  rep <- rep_of(seas_rec_input(rec = list(fixed_rec_seas_prop = props)))
  expect_equal(rep$rec_seas_prop, props)
  constant <- rep_of(seas_rec_input())
  expect_equal(constant$rec_seas_prop, seas_rec_cfg$props) # two dimensional when every year is the same

  # recruits in the first season, and the ones added in the second after a season of mortality
  for(p in 1:2) {
    for(y in 2:n_yrs) {
      expect_equal(rep$NAA[p,,y,1,1,1], rep$Rec[p,,y] * props[p,y,1], tolerance = 1e-10)
      survivors <- rep$NAA[p,,y,1,1,1] * exp(-rep$ZAA[p,,y,1,1,1])
      expect_equal(rep$NAA[p,,y,2,1,1], survivors + rep$Rec[p,,y] * props[p,y,2], tolerance = 1e-10)
    } # end y loop
  } # end p loop

  # one mix in every year is the model without years
  same <- array(0, dim = dim(props))
  for(y in 1:n_yrs) same[,y,] <- seas_rec_cfg$props
  by_yr <- rep_of(seas_rec_input(rec = list(fixed_rec_seas_prop = same)))
  by_seas <- rep_of(seas_rec_input())
  expect_equal(by_yr$jnLL, by_seas$jnLL, tolerance = 1e-12)
  expect_equal(by_yr$NAA, by_seas$NAA, tolerance = 1e-12)

})

test_that("deviations change the proportions as defined, and their penalty is the density by hand", {

  sigma <- 0.3
  rho <- 0.6
  for(model in c("iid", "rw", "ar1")) {

    input_list <- seas_rec_input(rec = list(rec_seas_prop_model = model))
    input_list$par$ln_sigma_rec_seas_prop[] <- log(sigma)
    if(model == "ar1") input_list$par$rec_seas_prop_rho[] <- atanh(rho)
    devs <- input_list$par$rec_seas_prop_devs
    rep <- rep_of(input_list)

    nLL <- 0
    for(p in 1:2) {
      for(y in 1:n_yrs) {
        prop <- seas_rec_cfg$props[p,] * exp(c(0, devs[p,y,]))
        expect_equal(rep$rec_seas_prop[p,y,], prop / sum(prop), tolerance = 1e-12)
      } # end y loop
      for(k in 1:(n_seas - 1)) {
        x <- devs[p,,k]
        if(model == "iid") nLL <- nLL - sum(stats::dnorm(x, 0, sigma, log = TRUE))
        if(model == "rw") nLL <- nLL - sum(stats::dnorm(diff(c(0, x)), 0, sigma, log = TRUE))
        if(model == "ar1") nLL <- nLL - stats::dnorm(x[1], 0, sigma / sqrt(1 - rho^2), log = TRUE) - sum(stats::dnorm(x[-1], rho * x[-n_yrs], sigma, log = TRUE))
      } # end k loop
    } # end p loop
    expect_equal(sum(rep$rec_prop_nLL), nLL, tolerance = 1e-10, info = model)

    # the same model given those proportions, apart from the penalty
    given <- rep_of(seas_rec_input(rec = list(fixed_rec_seas_prop = rep$rec_seas_prop)))
    expect_equal(given$NAA, rep$NAA, tolerance = 1e-12)

  } # end model loop

})

test_that("a season without recruits has no deviation, and deviations are shared or left out as asked", {

  props <- matrix(c(0, 0.6, 0.4, 0.5, 0.5, 0), nrow = 2, byrow = TRUE)
  map <- array(as.integer(seas_rec_input(rec = list(fixed_rec_seas_prop = props, rec_seas_prop_model = "iid"))$map$rec_seas_prop_devs), dim = c(2, n_yrs, 2))
  expect_true(all(is.na(map[1,,1]))) # the first season with recruits in population 1
  expect_false(any(is.na(map[1,,2])))
  expect_false(any(is.na(map[2,,1])))
  expect_true(all(is.na(map[2,,2]))) # no recruits there

  map <- array(as.integer(seas_rec_input(rec = list(rec_seas_prop_model = 2, rec_seas_prop_devs_spec = "est_shared_pop", rec_seas_prop_dev_yrs = 3:9))$map$rec_seas_prop_devs), dim = c(2, n_yrs, 2))
  expect_equal(map[1,,], map[2,,])
  expect_equal(which(!is.na(map[1,,1])), 3:9)

})

test_that("recruits that settle partway through a season are the right number at settlement", {

  settle_frac <- seas_rec_cfg$settle_frac
  input_list <- seas_rec_input(rec = list(rec_settle_frac = settle_frac))
  input_list$par$ln_F_mean[] <- -50 # natural mortality alone before settlement
  rep <- rep_of(input_list)
  M <- 0.2 # the sweep model's natural mortality
  for(p in 1:2) {
    at_settlement <- rep$NAA[p,,2:n_yrs,1,1,1] * exp(-M * input_list$data$seasdur[1] * settle_frac[p,1])
    expect_equal(at_settlement, rep$Rec[p,,2:n_yrs] * seas_rec_cfg$props[p,1], tolerance = 1e-10)
  } # end p loop

  # zeros are the start of every season
  at_start <- rep_of(seas_rec_input(rec = list(rec_settle_frac = matrix(0, 2, 3))))
  expect_equal(at_start$jnLL, rep_of(seas_rec_input())$jnLL, tolerance = 1e-12)

})

test_that("identical populations on one curve are one population, whatever their proportions", {

  props <- seas_rec_cfg$props[c(1, 1),]
  for(rec_model in c("bh_rec", "ricker_rec")) {
    both <- seas_rec_input(rec = list(rec_model = rec_model, rec_dd = "global", rec_pop_prop = seas_rec_cfg$rec_pop_prop, fixed_rec_seas_prop = props), dims = list(n_regions = 1, natal_region = c(1, 1)))
    one <- seas_rec_input(n_pop = 1, rec = list(rec_model = rec_model), dims = list(n_regions = 1))
    fit_both <- quiet(evaluate_input(both))
    fit_one <- quiet(evaluate_input(one))
    expect_equal(apply(fit_both$rep$NAA, 3:6, sum), apply(fit_one$rep$NAA, 3:6, sum), tolerance = 1e-10, info = rec_model)
    expect_equal(fit_both$rep$NAA[1,1,,,,], seas_rec_cfg$rec_pop_prop[1] * fit_one$rep$NAA[1,1,,,,], tolerance = 1e-10, info = rec_model)

    # the reference points too
    for(what in c("SPR", "MSY")) {
      rp_both <- quiet(Get_Reference_Points(data = fit_both$data, rep = fit_both$rep, SPR_x = 0.4, type = "single_region", what = what))
      rp_one <- quiet(Get_Reference_Points(data = fit_one$data, rep = fit_one$rep, SPR_x = 0.4, type = "single_region", what = what))
      expect_equal(as.numeric(rp_both$f_ref_pt), as.numeric(rp_one$f_ref_pt), tolerance = 1e-6, info = paste(rec_model, what))
      expect_equal(sum(rp_both$b_ref_pt), sum(rp_one$b_ref_pt), tolerance = 1e-6, info = paste(rec_model, what))
      expect_equal(sum(rp_both$virgin_b_ref_pt), sum(rp_one$virgin_b_ref_pt), tolerance = 1e-6, info = paste(rec_model, what))
    } # end what loop
  } # end rec_model loop

})

test_that("the operating model has the estimation model's numbers under every option", {

  one_curve <- list(rec_dd = "global", rec_pop_prop = seas_rec_cfg$rec_pop_prop)
  cases <- list(
    by_year = list(fixed_rec_seas_prop = seas_rec_props_by_yr()),
    iid = list(rec_seas_prop_model = "iid"),
    partway = list(rec_settle_frac = seas_rec_cfg$settle_frac),
    one_curve = one_curve,
    one_ricker = c(one_curve, list(rec_model = "ricker_rec")),
    all = c(one_curve, list(rec_seas_prop_model = "ar1", rec_settle_frac = seas_rec_cfg$settle_frac))
  )
  for(name in names(cases)) {
    diffs <- lockstep_diffs(lockstep_om(seas_rec_input(rec = cases[[name]])))
    diffs <- diffs[!is.na(diffs)]
    expect_true(length(diffs) > 8, info = name)
    expect_lt(max(diffs), 1e-8, label = paste(name, names(diffs)[which.max(diffs)]))
  } # end name loop

})

test_that("combinations the model cannot take are refused", {

  refuse <- function(rec, message, n_pop = 2) expect_error(seas_rec_input(n_pop = n_pop, rec = rec), message)
  refuse(list(rec_dd = "global"), "rec_pop_prop")
  refuse(list(rec_dd = "global", rec_pop_prop = c(0.5, 0.6)), "rec_pop_prop")
  refuse(list(rec_pop_prop = c(0.5, 0.5)), "rec_pop_prop")
  refuse(list(rec_settle_frac = matrix(1, 2, 3)), "rec_settle_frac")
  refuse(list(rec_settle_frac = 0.5), "rec_settle_frac")
  refuse(list(fixed_rec_seas_prop = seas_rec_props_by_yr(), rec_seas_prop_model = "iid"), "already given by year")
  refuse(list(fixed_rec_seas_prop = seas_rec_props_by_yr(n_yrs = 5)), "fixed_rec_seas_prop")
  refuse(list(rec_seas_prop_model = "weekly"), "rec_seas_prop_model")
  refuse(list(rec_seas_prop_model = "iid", fixed_rec_seas_prop = matrix(c(1, 0, 0), 2, 3, byrow = TRUE)), "more than one season")

})

test_that("the penalty and the prior on proportions by population are in the total, and the arrays are labeled", {

  # a dirichlet prior on the proportions, with the jacobian of its logit when asked
  alpha <- c(3, 5)
  prop <- seas_rec_cfg$rec_pop_prop
  one_curve <- list(rec_dd = "global", rec_pop_prop = prop, rec_pop_prop_spec = "est", rec_seas_prop_model = "iid")
  off <- quiet(evaluate_input(seas_rec_input(rec = one_curve)))
  input_list <- seas_rec_input(rec = c(one_curve, list(use_rec_pop_prop_prior = 1, rec_pop_prop_prior = alpha)))
  on <- quiet(evaluate_input(input_list))
  prior <- -(lgamma(sum(alpha)) - sum(lgamma(alpha)) + sum((alpha - 1) * log(prop)))
  expect_equal(on$rep$jnLL - off$rep$jnLL, prior, tolerance = 1e-8)
  input_list$data$prior_jacobian <- 1
  expect_equal(quiet(evaluate_input(input_list))$rep$jnLL - on$rep$jnLL, -sum(log(prop)), tolerance = 1e-8) # d p2 / d logit is p1 p2

  expect_jnLL_decomposes(on)

  # by year and by season
  labeled <- quiet(label_dims(on$rep, on$data))
  expect_equal(names(dimnames(labeled$rec_seas_prop)), c("Pop", "Year", "Seas"))
  by_year <- quiet(evaluate_input(seas_rec_input(rec = list(fixed_rec_seas_prop = seas_rec_props_by_yr()))))
  labeled <- quiet(label_dims(by_year$data, by_year$data))
  expect_equal(dim(labeled$fixed_rec_seas_prop), c(2, n_yrs, n_seas))
  expect_equal(names(dimnames(labeled$fixed_rec_seas_prop)), c("Pop", "Year", "Seas"))

})

test_that("the prior on the seasonal proportions reads them before their yearly deviations", {

  estimated <- list(use_fixed_rec_seas_prop = 0, rec_seas_prop_spec = NULL, rec_seas_prop_model = "iid")
  prior <- data.frame(pop = 1:2)
  prior$alpha <- list(c(4, 3, 2), c(2, 5, 3))
  off <- seas_rec_input(rec = estimated)
  on <- seas_rec_input(rec = c(estimated, list(use_rec_seas_prop_prior = 1, rec_seas_prop_prior = prior)))
  for(p in 1:2) {
    logits <- log(seas_rec_cfg$props[p,-1] / seas_rec_cfg$props[p,1])
    off$par$rec_seas_prop_pars[p,] <- logits
    on$par$rec_seas_prop_pars[p,] <- logits
  } # end p loop
  rep_off <- rep_of(off)
  rep_on <- rep_of(on)

  nLL <- 0
  for(p in 1:2) nLL <- nLL - lgamma(sum(prior$alpha[[p]])) + sum(lgamma(prior$alpha[[p]])) - sum((prior$alpha[[p]] - 1) * log(seas_rec_cfg$props[p,]))
  expect_equal(rep_on$jnLL - rep_off$jnLL, nLL, tolerance = 1e-8)

  # and they come back out of the yearly ones, which the operating model draws from
  expect_equal(dim(rep_on$rec_seas_prop), c(2, n_yrs, n_seas))
  expect_equal(remove_rec_seas_prop_devs(rep_on$rec_seas_prop, on$par$rec_seas_prop_devs), seas_rec_cfg$props, tolerance = 1e-12)

})
