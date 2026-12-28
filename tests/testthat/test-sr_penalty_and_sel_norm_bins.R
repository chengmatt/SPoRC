# Two settings together, a stock-recruit curve fit as a penalty on the recruitment residual rather
# than generating recruitment, and the bins the log-scale non-parametric selectivity averages over.
# Both default to the earlier behavior, so the defaults are checked alongside the new paths.

library(SPoRC)
library(testthat)

test_that("get_sr_penalty is a normal density on the log residual over the named years", {

  set.seed(1)
  Rec <- array(exp(rnorm(12)), dim = c(1, 1, 12))
  SR_pred <- array(exp(rnorm(12)), dim = c(1, 1, 12))
  sigma <- 0.4

  all_yrs <- SPoRC:::get_sr_penalty(Rec, SR_pred, sigma)
  expect_equal(as.vector(all_yrs),
               -dnorm(log(as.vector(Rec)) - log(as.vector(SR_pred)), 0, sigma, log = TRUE))

  # Years outside the window contribute nothing at all, rather than contributing
  # a residual that happens to be small.
  win <- 3:9
  part <- SPoRC:::get_sr_penalty(Rec, SR_pred, sigma, yrs = win)
  expect_equal(as.vector(part)[-win], rep(0, 12 - length(win)))
  expect_equal(as.vector(part)[win], as.vector(all_yrs)[win])

})

test_that("a region a population never recruits to adds nothing to the recruitment penalties", {

  set.seed(1)
  Rec <- array(exp(rnorm(24)), dim = c(2, 2, 6))
  SR_pred <- array(exp(rnorm(24)), dim = c(2, 2, 6))
  Rec[1,2,] <- SR_pred[1,2,] <- 0

  penalties <- list(level = function(Rec, SR_pred) get_rec_level_penalty(Rec, sigma = 0.4), curve = function(Rec, SR_pred) get_sr_penalty(Rec, SR_pred, sigma = 0.4))
  for(name in names(penalties)) {
    all_cells <- penalties[[name]](Rec, SR_pred)
    expect_equal(all_cells[1,2,], rep(0, 6), info = name)
    expect_equal(all_cells[1,1,], penalties[[name]](Rec[1,1,,drop = FALSE], SR_pred[1,1,,drop = FALSE])[1,1,], info = name)
    expect_equal(all_cells[2,,], penalties[[name]](Rec[2,,,drop = FALSE], SR_pred[2,,,drop = FALSE])[1,,], info = name)
  } # end name loop

})

test_that("Setup_Mod_Rec encodes sr_R0_spec and maps ln_sr_R0 to match", {

  base <- Setup_Mod_Dim(
    years = 1:20,
    ages = 1:10,
    lens = NA,
    n_regions = 1,
    n_sexes = 1,
    n_fish_fleets = 1,
    n_srv_fleets = 1,
    n_seas = 1,
    n_pop = 1,
    natal_region = 1,
    verbose = FALSE
  )
  rec <- function(...) suppressWarnings(Setup_Mod_Rec(
    input_list = base,
    rec_model = "mean_rec",
    rec_lag = 1,
    SR_ref_yr = 1,
    init_age_strc = 1,
    equil_init_age_strc = 2,
    t_spawn = 0,
    ...
  ))

  # ln_sr_R0 is only ever in the parameter vector when the curve has a scale of
  # its own; under the other settings it is mapped off so it cannot move.
  shared <- rec(sr_penalty = "bh", sr_pen_sigma = 0.5, sr_R0_spec = "shared", use_rinit = 0)
  expect_equal(shared$data$sr_R0_spec, 0)
  expect_true(all(is.na(shared$map$ln_sr_R0)))

  est <- rec(sr_penalty = "bh", sr_pen_sigma = 0.5, sr_R0_spec = "est", use_rinit = 0)
  expect_equal(est$data$sr_R0_spec, 1)
  expect_false(any(is.na(est$map$ln_sr_R0)))

  rinit <- rec(sr_penalty = "bh", sr_pen_sigma = 0.5, sr_R0_spec = "rinit", use_rinit = 1)
  expect_equal(rinit$data$sr_R0_spec, 2)
  expect_true(all(is.na(rinit$map$ln_sr_R0)))

  # No curve at all leaves the penalty off and steepness unreachable.
  none <- rec(use_rinit = 0)
  expect_equal(none$data$sr_penalty, 0)
  expect_true(all(is.na(none$map$steepness_h)))

})

test_that("Setup_Mod_Rec rejects a penalty that would be counted twice or has no scale", {

  base <- Setup_Mod_Dim(
    years = 1:20,
    ages = 1:10,
    lens = NA,
    n_regions = 1,
    n_sexes = 1,
    n_fish_fleets = 1,
    n_srv_fleets = 1,
    n_seas = 1,
    n_pop = 1,
    natal_region = 1,
    verbose = FALSE
  )

  # Under bh_rec the deviation is already the residual, so penalizing it as well
  # would penalize the same quantity twice.
  expect_error(
    suppressWarnings(Setup_Mod_Rec(
      base,
      rec_model = "bh_rec",
      rec_lag = 1,
      SR_ref_yr = 1,
      sr_penalty = "bh",
      sr_pen_sigma = 0.5,
      init_age_strc = 1,
      equil_init_age_strc = 2,
      t_spawn = 0,
      use_rinit = 0
    )),
    "only valid with rec_model")

  # "rinit" takes the curve's scale from a parameter that use_rinit = 0 leaves out.
  expect_error(
    suppressWarnings(Setup_Mod_Rec(
      base,
      rec_model = "mean_rec",
      rec_lag = 1,
      SR_ref_yr = 1,
      sr_penalty = "bh",
      sr_pen_sigma = 0.5,
      sr_R0_spec = "rinit",
      init_age_strc = 1,
      equil_init_age_strc = 2,
      t_spawn = 0,
      use_rinit = 0
    )),
    "needs use_rinit = 1")

  expect_error(
    suppressWarnings(Setup_Mod_Rec(
      base,
      rec_model = "mean_rec",
      rec_lag = 1,
      SR_ref_yr = 1,
      sr_penalty = "bh",
      sr_pen_sigma = 0.5,
      sr_R0_spec = "average",
      init_age_strc = 1,
      equil_init_age_strc = 2,
      t_spawn = 0,
      use_rinit = 0
    )),
    "shared, est, or rinit")

})

test_that("sel_norm_bins sets which bins the nonparlog standardization averages over", {

  pars <- c(-1.2, -0.4, 0.1, 0.5, 0.7, 0.75, 0.7, 0.6, 0.4, 0.2)
  bins <- seq_along(pars)
  sel <- function(nb) SPoRC:::Get_Selex(
    Selex_Model = 9,
    TimeVary_Model = 0,
    pars = pars,
    ln_seldevs = NULL,
    Region = 1,
    Year = 1,
    Bin = bins,
    Sex = 1,
    sel_norm_bins = nb
  )

  # Not supplying a window averages over every bin, which is the behavior the
  # argument replaced.
  expect_equal(as.vector(sel(NULL)), exp(pars) / mean(exp(pars)))
  expect_equal(mean(as.vector(sel(NULL))), 1)
  expect_equal(as.vector(sel(integer(0))), as.vector(sel(NULL)))
  expect_equal(as.vector(sel(bins)), as.vector(sel(NULL)))

  # A window makes the mean one over that window, not over the whole range, and
  # every bin is rescaled by the same constant.
  win <- 4:8
  s <- as.vector(sel(win))
  expect_equal(mean(s[win]), 1)
  expect_false(isTRUE(all.equal(mean(s), 1)))
  expect_equal(s / as.vector(sel(NULL)), rep(s[1] / as.vector(sel(NULL))[1], length(bins)))

})

test_that("a non-parametric fleet reads one parameter per bin when another fleet has more", {

  pars <- c(-1.2, -0.4, 0.1, 0.5, 0.7)
  for(form in c(5, 9, 10)) {
    sel <- function(pars) Get_Selex(Selex_Model = form, TimeVary_Model = 0, pars = pars, ln_seldevs = NULL, Region = 1, Year = 1, Bin = 1:5, Sex = 1)
    expect_equal(sel(c(pars, 0, 0)), sel(pars), info = paste("form", form))
  } # end form loop

})

test_that("sel_norm_bins defaults to every bin through the setup functions", {

  il <- Setup_Mod_Dim(
    years = 1:5,
    ages = 1:8,
    lens = NA,
    n_regions = 1,
    n_sexes = 1,
    n_fish_fleets = 1,
    n_srv_fleets = 1,
    n_seas = 1,
    n_pop = 1,
    natal_region = 1,
    verbose = FALSE
  )
  il <- SPoRC:::setup_sel_norm_bins(il, NULL, prefix = "srv", n_fleets = 1, bins = 8)
  expect_equal(dim(il$data$srv_sel_norm_bins), c(8L, 1L))
  expect_true(all(il$data$srv_sel_norm_bins == 1))

  il <- SPoRC:::setup_sel_norm_bins(il, list(3:6), prefix = "fish", n_fleets = 1, bins = 8)
  expect_equal(which(il$data$fish_sel_norm_bins[, 1] == 1), 3:6)

  expect_error(SPoRC:::setup_sel_norm_bins(il, list(3:20), prefix = "fish", n_fleets = 1, bins = 8),
               "outside 1:8")
  expect_error(SPoRC:::setup_sel_norm_bins(il, list(integer(0)), prefix = "fish", n_fleets = 1, bins = 8),
               "at least one bin")
  expect_error(SPoRC:::setup_sel_norm_bins(il, list(1:3, 1:3), prefix = "fish", n_fleets = 1, bins = 8),
               "one element per fleet")

})

test_that("a recruitment deviation shared over populations or regions is penalized once", {

  # one residual, given to two populations and three regions
  set.seed(2)
  resid <- stats::rnorm(8, sd = 0.5)
  dims <- c(2, 3, 8)
  Rec <- SR_pred <- array(0, dim = dims)
  for(p in 1:2) {
    for(r in 1:3) {
      SR_pred[p,r,] <- p * r
      Rec[p,r,] <- p * r * exp(resid)
    } # end r loop
  } # end p loop
  once <- -stats::dnorm(resid, 0, 0.4, log = TRUE)
  id_all <- array(rep(1:8, each = 6), dim = dims) # everyone shares
  id_region <- array(rep(1:16, each = 3), dim = c(3, 2, 8)) # regions share within a population
  id_region <- aperm(id_region, c(2, 1, 3))

  pen <- function(...) apply(get_sr_penalty(Rec, SR_pred, 0.4, ...), 3, sum)
  expect_equal(pen(), 6 * once) # nothing shared
  expect_equal(pen(rec_dev_id = id_all), once)
  expect_equal(pen(rec_dev_id = id_region), 2 * once)
  expect_equal(pen(rec_dev_id = array(NA, dim = dims)), 6 * once) # fixed deviations are not split

  # years after the last deviation share as the last one does
  expect_equal(pen(rec_dev_id = id_all[,,1:6]), once)

  # cells without recruits do not take part of the penalty
  Rec[2,3,] <- SR_pred[2,3,] <- 0
  expect_equal(pen(rec_dev_id = id_all), once)

})

test_that("in a model, the penalty of a shared deviation does not depend on how many populations share it", {

  sr_input <- function(...) {
    rec <- utils::modifyList(list(rec_model = "mean_rec", sr_penalty = "bh", sr_pen_sigma = 0.5, rec_dd = "global", rec_pop_prop = c(0.3, 0.7),
                                  InitDevs_spec = "est_shared_pop_r"), list(...))
    input_list <- seas_rec_input(rec = rec, dims = list(n_regions = 1, natal_region = c(1, 1)))
    set.seed(3)
    year_devs <- stats::rnorm(seas_rec_cfg$n_yrs, sd = 0.3)
    for(p in 1:2) input_list$par$ln_RecDevs[p,1,] <- year_devs
    return(input_list)
  }
  by_hand <- function(rep, yrs) {
    resid <- log(colSums(rep$Rec[,1,yrs])) - log(colSums(rep$SR_pred[,1,yrs])) # both populations are on one curve
    return(-sum(stats::dnorm(resid, 0, 0.5, log = TRUE)))
  }
  yrs <- 2:seas_rec_cfg$n_yrs # the first has no spawning biomass behind it

  shared <- suppressWarnings(suppressMessages(evaluate_input(sr_input(RecDevs_spec = "est_shared_pop_r"))))
  by_pop <- suppressWarnings(suppressMessages(evaluate_input(sr_input(RecDevs_spec = "est_shared_r"))))
  expect_equal(sum(shared$rep$SR_pen_nLL), by_hand(shared$rep, yrs), tolerance = 1e-10)
  expect_equal(sum(by_pop$rep$SR_pen_nLL), 2 * by_hand(by_pop$rep, yrs), tolerance = 1e-10) # a deviation for each
  expect_jnLL_decomposes(shared)

  # still once with yearly population proportions, and in years left out of the deviation penalty
  split <- sr_input(RecDevs_spec = "est_shared_pop_r", rec_pop_prop_model = "iid", dont_pen_recdev_first = 3)
  split$par$rec_pop_prop_devs[] <- stats::rnorm(seas_rec_cfg$n_yrs, sd = 0.5)
  split_rep <- suppressWarnings(suppressMessages(evaluate_input(split)))$rep
  expect_equal(sum(split_rep$SR_pen_nLL), by_hand(split_rep, yrs), tolerance = 1e-10)

  # a peel keeps it for the years it keeps
  peel <- SPoRC:::truncate_yr(3, split$data, split$par, split$map)
  peel_rep <- suppressWarnings(suppressMessages(fit_model(peel$retro_data, peel$retro_parameters, peel$retro_mapping, do_optim = FALSE, silent = TRUE)))$rep
  expect_equal(sum(peel_rep$SR_pen_nLL), by_hand(peel_rep, 2:(seas_rec_cfg$n_yrs - 3)), tolerance = 1e-10)

  # so does the penalty on the level of recruitment, over some of the years
  level <- seas_rec_input(rec = list(Use_rec_level_pen = 1, rec_level_pen_yrs = 3:seas_rec_cfg$n_yrs))
  peel <- SPoRC:::truncate_yr(3, level$data, level$par, level$map)
  peel_rep <- suppressWarnings(suppressMessages(fit_model(peel$retro_data, peel$retro_parameters, peel$retro_mapping, do_optim = FALSE, silent = TRUE)))$rep
  expect_equal(which(apply(peel_rep$Rec_level_nLL != 0, 3, any)), 3:(seas_rec_cfg$n_yrs - 3))

})
