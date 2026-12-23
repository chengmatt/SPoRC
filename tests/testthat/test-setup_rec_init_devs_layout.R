# The initial abundance options in Setup_Mod_Rec, i.e. InitDevs_type, InitDevs_ages and Use_InitDevs_pen,
# and the older equil_init_age_strc and init_age_devs_shared they replace. Each new form builds the
# same model as its older form, and the two defects fixed alongside them stay fixed, i.e. "equil" with a
# shared InitDevs_spec estimated one parameter, and the shared ages penalty read the shared values as
# age positions.

library(SPoRC)
library(testthat)

# one region and one sex, 7 ages so 6 initial ages
init_dims <- list(n_regions = 1, n_sexes = 1, n_fish_fleets = 1)
build_init <- function(rec, dims = init_dims) suppressWarnings(suppressMessages(sweep_input(dims = dims, rec = rec)))
model_parts <- function(il) list(data = il$data, par = il$par, map = il$map)

test_that("each new initial abundance option builds the same model as its older form", {

  pairs <- list(
    equil = list(list(InitDevs_type = "equil"), list(equil_init_age_strc = "equil")),
    devs = list(list(InitDevs_type = "devs"), list()),
    devs_code = list(list(InitDevs_type = 1), list()),
    all = list(list(InitDevs_ages = "all"), list(equil_init_age_strc = "stoch_all")),
    shared = list(list(InitDevs_ages = c(NA, 1, 1, 2, 2, 3)),
                  list(equil_init_age_strc = "stoch_shared_ages", init_age_devs_shared = c(NA, 1, 1, 2, 2, 3))),
    all_no_pen = list(list(InitDevs_ages = "all", Use_InitDevs_pen = 0), list(equil_init_age_strc = "stoch_all_no_pen")),
    free = list(list(InitDevs_type = "free"), list(init_age_strc = "free", equil_init_age_strc = "stoch_all_no_pen")),
    free_pen = list(list(InitDevs_type = "free", Use_InitDevs_pen = 1), list(init_age_strc = "free", equil_init_age_strc = "stoch_all")),
    free_by_init_strc = list(list(init_age_strc = "free", InitDevs_ages = "all"),
                             list(init_age_strc = "free", equil_init_age_strc = "stoch_all_no_pen"))
  )

  for(name in names(pairs)) {
    new_il <- build_init(pairs[[name]][[1]])
    old_il <- build_init(pairs[[name]][[2]])
    expect_identical(model_parts(new_il), model_parts(old_il), label = name)
  } # end name loop

  # and across regions, under a shared InitDevs_spec
  dims3 <- list(n_regions = 3, n_sexes = 2, n_fish_fleets = 1)
  new_il <- build_init(list(InitDevs_ages = c(1, 2, 3, 4, 4, 4), InitDevs_spec = "est_shared_r"), dims3)
  old_il <- build_init(list(equil_init_age_strc = "stoch_shared_ages", init_age_devs_shared = c(1, 2, 3, 4, 4, 4),
                            InitDevs_spec = "est_shared_r"), dims3)
  expect_identical(model_parts(new_il), model_parts(old_il))

})

test_that("the defaults fill in from InitDevs_type", {

  devs <- build_init(list(InitDevs_type = "devs"))
  expect_equal(devs$data$equil_init_age_strc, 1) # no plus group
  expect_equal(devs$data$Use_InitDevs_pen, 1)

  free <- build_init(list(InitDevs_type = "free"))
  expect_equal(free$data$init_age_strc, 4)
  expect_equal(free$data$equil_init_age_strc, 4) # every age, no penalty
  expect_equal(free$data$Use_InitDevs_pen, 0)

  # the older form records whether its code penalizes anything
  expect_equal(build_init(list(equil_init_age_strc = "stoch_all"))$data$Use_InitDevs_pen, 1)
  expect_equal(build_init(list(equil_init_age_strc = "stoch_all_no_pen"))$data$Use_InitDevs_pen, 0)

})

test_that("equil with a shared InitDevs_spec estimates no initial deviations", {

  dims3 <- list(n_regions = 3, n_sexes = 1, n_fish_fleets = 1)
  for(spec in c("est_shared_r", "est_shared_pop_r")) {
    old_il <- build_init(list(equil_init_age_strc = "equil", InitDevs_spec = spec), dims3)
    new_il <- build_init(list(InitDevs_type = "equil", InitDevs_spec = spec), dims3)
    expect_true(all(is.na(old_il$map$ln_InitDevs)), label = paste("older form,", spec))
    expect_true(all(is.na(new_il$map$ln_InitDevs)), label = paste("new form,", spec))
    expect_true(all(old_il$par$ln_InitDevs == 0))
  } # end spec loop

})

test_that("a shared age is penalized once, at its first age", {

  shared <- c(1, 1, 2, 2, 3, 3)
  il <- build_init(list(InitDevs_ages = shared))
  map <- array(as.integer(il$map$ln_InitDevs), dim = dim(il$par$ln_InitDevs))
  devs <- array(0.5, dim = dim(il$par$ln_InitDevs))

  pen <- SPoRC:::get_init_devs_penalty(
    n_pop = 1, n_regions = 1, n_ages = 7, rec_region_prop_spec = 0, rec_region_prop = matrix(1),
    equil_init_age_strc = il$data$equil_init_age_strc, ln_InitDevs = devs, init_age_devs_shared = shared,
    ln_sigmaR = array(0, dim = c(2, 1, 1)), bias_ramp = 0, init_devs_pen_use = il$data$init_devs_pen_use,
    map_ln_InitDevs = map
  )
  one_dev <- -stats::dnorm(0.5, 0, 1, log = TRUE) # sigma 1, and no bias ramp, so centered on zero

  # every shared age penalized once at its first age, and nothing at its later ages
  expect_equal(pen$Init_Rec_nLL[1,1,,1], c(one_dev, 0, one_dev, 0, one_dev, 0))

  # a leading NA moves the first ages along without leaving the last shared age out
  shared_na <- c(NA, 1, 2, 3, 3, 3)
  il_na <- build_init(list(InitDevs_ages = shared_na))
  pen_na <- SPoRC:::get_init_devs_penalty(
    n_pop = 1, n_regions = 1, n_ages = 7, rec_region_prop_spec = 0, rec_region_prop = matrix(1),
    equil_init_age_strc = 3, ln_InitDevs = devs, init_age_devs_shared = shared_na,
    ln_sigmaR = array(0, dim = c(2, 1, 1)), bias_ramp = 0, init_devs_pen_use = il_na$data$init_devs_pen_use,
    map_ln_InitDevs = array(as.integer(il_na$map$ln_InitDevs), dim = dim(il_na$par$ln_InitDevs))
  )
  expect_equal(pen_na$Init_Rec_nLL[1,1,,1], c(0, one_dev, one_dev, one_dev, 0, 0))

})

test_that("Use_InitDevs_pen = 0 estimates the deviations without penalizing them", {

  for(ages in list("no_plus", c(1, 1, 2, 2, 3, 3))) {
    il_pen <- build_init(list(InitDevs_ages = ages))
    il_no_pen <- build_init(list(InitDevs_ages = ages, Use_InitDevs_pen = 0))
    expect_identical(il_pen$map$ln_InitDevs, il_no_pen$map$ln_InitDevs) # same parameters

    obj_pen <- suppressMessages(fit_model(il_pen$data, il_pen$par, il_pen$map, do_optim = FALSE, silent = TRUE))
    obj_no_pen <- suppressMessages(fit_model(il_no_pen$data, il_no_pen$par, il_no_pen$map, do_optim = FALSE, silent = TRUE))
    set.seed(1)
    par_draw <- obj_pen$par + stats::rnorm(length(obj_pen$par), 0, 0.2)
    expect_gt(sum(obj_pen$report(par_draw)$Init_Rec_nLL), 0)
    expect_equal(sum(obj_no_pen$report(par_draw)$Init_Rec_nLL), 0)
  } # end ages loop

})

test_that("the initial abundance options stop on combinations that cannot work", {

  # 'free' has no equilibrium, so an age without a deviation would be one fish
  expect_error(build_init(list(InitDevs_type = "free", InitDevs_ages = "no_plus")), "InitDevs_ages = 'no_plus' would fix it at one fish")
  expect_error(build_init(list(InitDevs_type = "free", InitDevs_ages = c(NA, 1, 2, 3, 4, 5))), "an NA in InitDevs_ages")

  # 'equil' estimates nothing for the ages or the penalty to act on
  expect_error(build_init(list(InitDevs_type = "equil", InitDevs_ages = "all")), "InitDevs_type = 'equil' estimates no initial deviations")
  expect_error(build_init(list(InitDevs_type = "equil", Use_InitDevs_pen = 1)), "InitDevs_type = 'equil' estimates no initial deviations")

  # one form or the other
  expect_error(build_init(list(InitDevs_type = "devs", equil_init_age_strc = "stoch_all")), "Give one form or the other")
  expect_error(build_init(list(InitDevs_ages = "all", init_age_devs_shared = 1:6)), "Give one form or the other")
  expect_error(build_init(list(init_age_strc = "free", InitDevs_type = "devs")), "older form of InitDevs_type = 'free'")

  # values
  expect_error(build_init(list(InitDevs_type = "deviations")), "InitDevs_type must be 'equil', 'devs' or 'free'")
  expect_error(build_init(list(InitDevs_type = 5)), "InitDevs_type was given code 5")
  expect_error(build_init(list(InitDevs_ages = "plus")), "InitDevs_ages must be 'all', 'no_plus'")
  expect_error(build_init(list(InitDevs_ages = 1:3)), "InitDevs_ages must have length n_ages - 1 = 6 but has length 3")
  expect_error(build_init(list(InitDevs_ages = c(0, 1, 2, 3, 4, 5))), "must be positive integers")
  expect_error(build_init(list(InitDevs_ages = "all", Use_InitDevs_pen = 2)), "Use_InitDevs_pen must be 0 or 1")

})

test_that("the self test draws no initial deviations the fit leaves unpenalized, and shares draws across shared ages", {

  il <- build_init(list(InitDevs_ages = c(1, 2, 3, 3, 3, 3)))
  obj <- suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE))
  rep <- obj$report(obj$env$last.par.best)
  pars <- il$par
  pars$ln_InitDevs[] <- 0.3 # the fit's values, which an unpenalized deviation keeps

  # a shared age's later ages take the draw made at its first age
  set.seed(2)
  devs <- init_devs_past_fit(obj$data, pars, rep)
  expect_true(all(devs[1,1,3:6,1] == devs[1,1,3,1]))
  expect_false(devs[1,1,3,1] == 0.3)

  # nothing penalized, nothing drawn
  data_no_pen <- obj$data
  data_no_pen$Use_InitDevs_pen <- 0
  expect_identical(init_devs_past_fit(data_no_pen, pars, rep), pars$ln_InitDevs)

})
