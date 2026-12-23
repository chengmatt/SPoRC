# Semi-parametric selectivity left unscaled (*_sel_mean_std = "none"), i.e. the logistic times exp(deviation), where the default
# also divides by the mean over all years and ages. Without the mean, years more than one apart are not linked.

library(SPoRC)
library(testthat)

n_yrs <- 10
n_ages <- 6

# single region and sex, with the same semi-parametric process for a fishery and a survey fleet
mean_std_input <- function(form = "2dar1", fishsel = list(), srvsel = list(), dims = list()) {
  fishsel_base <- list(cont_tv_fish_sel = paste0(form, "_Fleet_1"), fishsel_pe_pars_spec = "fix", fish_sel_devs_spec = "est_all")
  srvsel_base <- list(cont_tv_srv_sel = paste0(form, "_Fleet_1"), srvsel_pe_pars_spec = "fix", srv_sel_devs_spec = "est_all")
  dims_base <- list(n_regions = 1, n_sexes = 1, n_fish_fleets = 1, n_srv_fleets = 1, n_yrs = n_yrs, n_ages = n_ages)
  suppressMessages(suppressWarnings(sweep_input(
    dims = utils::modifyList(dims_base, dims),
    fishsel = utils::modifyList(fishsel_base, fishsel),
    srvsel = utils::modifyList(srvsel_base, srvsel)
  )))
}

mean_std_fit <- function(il, ...) suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE, ...)))

# the same deviations for every model
set_devs <- function(il) {
  set.seed(4)
  il$par$ln_fishsel_devs[] <- stats::rnorm(length(il$par$ln_fishsel_devs), 0, 0.3)
  il$par$ln_srvsel_devs[] <- stats::rnorm(length(il$par$ln_srvsel_devs), 0, 0.3)
  il
}

test_that("turned off, selectivity is the logistic times the deviations, and dividing by its mean gives the default", {

  for(form in c("2dar1", "3dcond", "3dmarg")) {

    off <- set_devs(mean_std_input(form, fishsel = list(fish_sel_mean_std = "none"), srvsel = list(srv_sel_mean_std = "none")))
    on <- set_devs(mean_std_input(form))
    expect_equal(c(off$data$fish_sel_mean_std, off$data$srv_sel_mean_std), c(0, 0))
    expect_equal(c(on$data$fish_sel_mean_std, on$data$ret_sel_mean_std, on$data$srv_sel_mean_std), c(1, 1, 1))

    rep_off <- mean_std_fit(off)$rep
    rep_on <- mean_std_fit(on)$rep

    # by hand
    for(type in c("fish", "srv")) {
      sel_pars <- exp(off$par[[paste0(type, "_fixed_sel_pars")]][1,1:2,1,1,1]) # a50, k
      devs <- off$par[[paste0("ln_", type, "sel_devs")]][1,,,1,1]
      by_hand <- array(0, dim = c(n_yrs, n_ages))
      for(y in 1:n_yrs) for(a in 1:n_ages) by_hand[y,a] <- 1 / (1 + exp(-sel_pars[2] * (a - sel_pars[1]))) * exp(devs[y,a])

      sel_off <- rep_off[[paste0(type, "_sel")]][1,1,1:n_yrs,1,,1,1]
      sel_on <- rep_on[[paste0(type, "_sel")]][1,1,1:n_yrs,1,,1,1]
      expect_equal(sel_off, by_hand, tolerance = 1e-12, label = paste(form, type, "selectivity"))
      expect_equal(sel_on, by_hand / mean(by_hand), tolerance = 1e-12, label = paste(form, type, "scaled selectivity"))
      expect_gt(abs(mean(by_hand) - 1), 0.05) # scaling would show
    } # end type loop

  } # end form loop

})

test_that("names and integer codes build the same model", {

  # mget() keeps the arguments as given in the config, so only what the model reads is compared
  for(option in list(list(name = "none", code = 0), list(name = "all_years", code = 1))) {
    by_name <- mean_std_input(fishsel = list(cont_tv_ret_sel = "2dar1_Fleet_1", retsel_pe_pars_spec = "fix", ret_sel_devs_spec = "est_all", use_fixed_ret_sel = 0,
                                             ret_fixed_sel_pars_spec = "est_all", fish_sel_mean_std = option$name, ret_sel_mean_std = option$name),
                              srvsel = list(srv_sel_mean_std = option$name))
    by_code <- mean_std_input(fishsel = list(cont_tv_ret_sel = "2dar1_Fleet_1", retsel_pe_pars_spec = "fix", ret_sel_devs_spec = "est_all", use_fixed_ret_sel = 0,
                                             ret_fixed_sel_pars_spec = "est_all", fish_sel_mean_std = option$code, ret_sel_mean_std = option$code),
                              srvsel = list(srv_sel_mean_std = option$code))
    expect_identical(by_name$data, by_code$data)
    expect_identical(by_name$par, by_code$par)
    expect_identical(by_name$map, by_code$map)
    expect_identical(c(by_name$data$fish_sel_mean_std, by_name$data$ret_sel_mean_std, by_name$data$srv_sel_mean_std), rep(option$code, 3))
  } # end option loop

  # each fleet takes its own
  two_fleets <- mean_std_input(srvsel = list(cont_tv_srv_sel = paste0("2dar1_Fleet_", 1:2), srvsel_pe_pars_spec = rep("fix", 2), srv_sel_devs_spec = rep("est_all", 2),
                                             srv_sel_mean_std = c("none", "all_years")), dims = list(n_srv_fleets = 2))
  expect_identical(two_fleets$data$srv_sel_mean_std, c(0, 1))

})

test_that("an input list without the switch is scaled as before", {
  il <- set_devs(mean_std_input())
  older <- il
  older$data[c("fish_sel_mean_std", "ret_sel_mean_std", "srv_sel_mean_std")] <- NULL
  expect_equal(mean_std_fit(older)$rep$jnLL, mean_std_fit(il)$rep$jnLL, tolerance = 0)
})

test_that("survey selectivity deviations are only linked to the next year without the mean", {

  largest_gap <- function(il) {
    il$par$srvsel_pe_pars[1,1:2,1,1] <- 0.5 # correlated over ages and years
    obj <- mean_std_fit(il, random = "ln_srvsel_devs")
    H <- as(Matrix::tril(obj$env$spHess(obj$env$par, random = TRUE)), "TsparseMatrix")
    dev_yr <- rep(1:n_yrs, each = n_ages) # deviations run over ages, then years
    max(abs(dev_yr[H@i + 1] - dev_yr[H@j + 1]))
  }

  expect_equal(largest_gap(set_devs(mean_std_input())), n_yrs - 1)
  expect_equal(largest_gap(set_devs(mean_std_input(srvsel = list(srv_sel_mean_std = "none")))), 1)

})

test_that("the same data are fit equally well when catchability takes up the mean", {
  # dividing survey selectivity by its mean only changes the index, by the same multiplier every year
  on <- set_devs(mean_std_input())
  off <- set_devs(mean_std_input(srvsel = list(srv_sel_mean_std = "none")))
  rep_off <- mean_std_fit(off)$rep
  off$par$ln_srv_q[] <- off$par$ln_srv_q - log(mean(rep_off$srv_sel[1,1,1:n_yrs,1,,1,1]))
  expect_equal(mean_std_fit(off)$rep$SrvIdx_nLL, mean_std_fit(on)$rep$SrvIdx_nLL, tolerance = 1e-10)
})

test_that("only semi-parametric fleets can be left unscaled", {

  expect_error(mean_std_input("iid", fishsel = list(fish_sel_mean_std = "none")), "fish_sel_mean_std is none for fishery fleet 1, but only semi-parametric")
  expect_error(mean_std_input("none", srvsel = list(srv_sel_mean_std = "none")), "srv_sel_mean_std is none for survey fleet 1, but only semi-parametric")
  expect_error(mean_std_input(fishsel = list(ret_sel_mean_std = "none")), "ret_sel_mean_std is none for retained fishery fleet 1")
  expect_error(mean_std_input(srvsel = list(srv_sel_mean_std = 2)), "srv_sel_mean_std was given code 2")
  expect_error(mean_std_input(srvsel = list(srv_sel_mean_std = "all")), "srv_sel_mean_std is not correctly specified")
  expect_error(mean_std_input(srvsel = list(srv_sel_mean_std = c("none", "all_years"))), "srv_sel_mean_std")
  expect_error(mean_std_input(srvsel = list(srv_sel_mean_std = "none", srv_sel_model = "nonpar_Fleet_1", srv_sel_nonpar_est_bins = list(list(as.list(1:n_ages))))),
               "nonpar selectivity is always standardized")

})

test_that("a scale offset between sexes can be used once the mean is not divided out", {

  two_sex <- list(n_sexes = 2)
  expect_error(mean_std_input(srvsel = list(srv_sel_sex_offset = "scale"), dims = two_sex), "mean-standardized")
  il <- mean_std_input(srvsel = list(srv_sel_sex_offset = "scale", srv_sel_mean_std = "none"), dims = two_sex)

  no_offset <- mean_std_fit(il)$rep$srv_sel[1,1,1:n_yrs,1,,2,1]
  il$par$ln_srvsel_sex_scale[1,1,2,1] <- log(0.6)
  expect_equal(mean_std_fit(il)$rep$srv_sel[1,1,1:n_yrs,1,,2,1], 0.6 * no_offset, tolerance = 1e-12)

})

test_that("retention and selectivity at length can be left unscaled", {

  il <- suppressWarnings(suppressMessages(objective_setup_input(
    n_lens = 12,
    fishsel = list(
      fish_selex_type = "length", cont_tv_fish_sel = "2dar1_Fleet_1", fishsel_pe_pars_spec = "fix", fish_sel_devs_spec = "est_all", fish_sel_mean_std = "none",
      use_fixed_ret_sel = 0, ret_fixed_sel_pars_spec = "est_all", cont_tv_ret_sel = "2dar1_Fleet_1", retsel_pe_pars_spec = "fix", ret_sel_devs_spec = "est_all", ret_sel_mean_std = "none"
    ))))
  set.seed(8)
  il$par$ln_fishsel_devs[] <- stats::rnorm(length(il$par$ln_fishsel_devs), 0, 0.3)
  il$par$ln_retsel_devs[] <- stats::rnorm(length(il$par$ln_retsel_devs), 0, 0.3)
  off <- mean_std_fit(il)$rep
  il$data$fish_sel_mean_std <- 1
  il$data$ret_sel_mean_std <- 1
  on <- mean_std_fit(il)$rep

  expect_equal(on$fish_sel_l, off$fish_sel_l / mean(off$fish_sel_l), tolerance = 1e-12)
  expect_gt(abs(mean(off$fish_sel_l) - 1), 0.05)
  ret_off <- off$ret_sel[1,1,,1,,1,1]
  expect_equal(on$ret_sel[1,1,,1,,1,1], ret_off / mean(ret_off), tolerance = 1e-12)
  expect_gt(abs(mean(ret_off) - 1), 0.05)

})

test_that("the operating model draws unscaled selectivity in the fitted and closed loop years", {

  il <- suppressWarnings(suppressMessages(objective_setup_input(
    fishsel = list(cont_tv_fish_sel = "2dar1_Fleet_1", fishsel_pe_pars_spec = "fix", fish_sel_devs_spec = "est_all", fish_sel_mean_std = "none")
  )))
  il$par$fishsel_pe_pars[1,,,1] <- c(0.5, 0.5, 0, log(0.3))
  set.seed(9)
  il$par$ln_fishsel_devs[] <- stats::rnorm(length(il$par$ln_fishsel_devs), 0, 0.2)
  obj <- mean_std_fit(il, random = "ln_fishsel_devs")
  n_fit <- length(il$data$years)

  closed_loop <- suppressWarnings(suppressMessages(condition_closed_loop_simulations(
    closed_loop_yrs = 3,
    n_sims = 2,
    obj$data,
    obj$parameters,
    obj$mapping,
    sd_rep = list(par.fixed = obj$par, par.random = obj$env$par[obj$env$random]),
    rep = obj$rep,
    random = "ln_fishsel_devs"
  )))
  set.seed(21)
  sim_env <- suppressMessages(Setup_sim_env(closed_loop))

  # the fitted years are the fit's, and each closed loop year is the logistic times its own draws
  sel_pars <- exp(il$par$fish_fixed_sel_pars[1,1:2,1,1,1])
  ages <- seq_along(il$data$ages)
  for(sim in 1:2) {
    expect_equal(as.vector(sim_env$fish_sel[1,1,1:n_fit,1,,1,1,sim]), as.vector(obj$rep$fish_sel[1,1,1:n_fit,1,,1,1]), tolerance = 1e-12)
    for(j in 1:3) {
      drawn <- sim_env$ln_fishsel_devs_proj[1,j,,1,1,sim]
      expect_gt(stats::sd(drawn), 0)
      expect_equal(sim_env$fish_sel[1,1,n_fit + j,1,,1,1,sim], 1 / (1 + exp(-sel_pars[2] * (ages - sel_pars[1]))) * exp(drawn), tolerance = 1e-12)
    } # end j loop
  } # end sim loop

})

test_that("a retrospective peel keeps the switch", {
  il <- set_devs(mean_std_input(fishsel = list(fish_sel_mean_std = "none"), srvsel = list(srv_sel_mean_std = "none")))
  peel <- suppressWarnings(suppressMessages(SPoRC:::truncate_yr(j = 2, data = il$data, parameters = il$par, mapping = il$map)))
  expect_equal(peel$retro_data$srv_sel_mean_std, 0)
  peel_sel <- suppressWarnings(fit_model(peel$retro_data, peel$retro_parameters, peel$retro_mapping, do_optim = FALSE, silent = TRUE))$rep$srv_sel
  # without the mean, dropping the last years leaves selectivity in the earlier ones as it was
  expect_equal(peel_sel[1,1,1:(n_yrs - 2),1,,1,1], mean_std_fit(il)$rep$srv_sel[1,1,1:(n_yrs - 2),1,,1,1], tolerance = 1e-12)
})
