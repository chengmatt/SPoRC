# move_steps splits seasons into steps, each with its own CTMC rates. The steps from their lengths, the setup that repeats ctmc_move_dat for each step, Get_Movement's step rates, and a whole model
# where steps with the same rates give the unsplit model's likelihood.

library(SPoRC)
library(testthat)

month_days <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31) # calendar months
pcod_months <- c(31, 28, 32.25, 28.75, 31, 30, 31, 31, 30, 31, 30, 31) # months, March running to season A's end at day 91.25

test_that("make_move_steps splits Pcod's two seasons into months, and cuts plain months where season A ends", {
  st <- SPoRC:::make_move_steps(pcod_months, c(0.25, 0.75))
  expect_equal(st$end - st$start, pcod_months / 365)
  expect_equal(st$seas, rep(1:2, c(3, 9)))
  expect_equal(st$end[3], 0.25)
  expect_equal(as.vector(tapply(st$len, st$seas, sum)), c(1, 1))
  expect_equal(st$len, (st$end - st$start) / c(0.25, 0.75)[st$seas]) # a step's proportion of its season is its length over the season's
  expect_equal(st$doy, (st$start + st$end) / 2)
  plain <- SPoRC:::make_move_steps(month_days, c(0.25, 0.75))
  expect_equal((plain$end - plain$start)[3:5] * 365, c(31, 1.25, 28.75)) # 1 April's first day and a quarter is the end of season A
})

test_that("make_move_steps takes any lengths in any unit, and cuts a step where a season ends", {
  seasdur <- c(0.25, 0.75)
  for(ms in list(rep(1, 52), rep(1, 365), rep(1, 24), rep(0.5, 730), c(100, 0.25, 164.75, 100))) {
    st <- SPoRC:::make_move_steps(ms, seasdur)
    expect_equal(st$start, c(0, st$end[-nrow(st)]), info = length(ms)) # the steps tile the year
    expect_equal(sum(st$end - st$start), 1)
    expect_equal(as.vector(tapply(st$len, st$seas, sum)), c(1, 1))
    expect_true(all(st$end <= 0.25 + 1e-10 | st$start >= 0.25 - 1e-10)) # no step spans the end of season A
  } # end ms loop
  expect_equal(nrow(SPoRC:::make_move_steps(rep(1, 52), seasdur)), 52) # season A ends with week 13
  expect_equal(nrow(SPoRC:::make_move_steps(rep(1, 365), seasdur)), 366) # 1 April's cut at day 91.25
  expect_equal(SPoRC:::make_move_steps(month_days, seasdur), SPoRC:::make_move_steps(month_days * 24, seasdur)) # days or hours
  cut <- SPoRC:::make_move_steps(rep(1, 5), c(0.5, 0.5))
  expect_equal(cut$end - cut$start, c(0.2, 0.2, 0.1, 0.1, 0.2, 0.2))
  expect_equal(SPoRC:::make_move_steps(c(31, 28), 1)$seas, c(1, 1)) # one season
  for(bad in list(7, -3, c(10, -3), c(10, NA), "fortnight")) expect_error(SPoRC:::make_move_steps(bad, 1), "move_steps must be")
})

# a three region, two season CTMC stratum set, and its Get_Movement arguments
step_args <- function() {
  n_regions <- 3; n_seas <- 2; n_yrs <- 3; n_ages <- 4
  list(move_type = 1, do_recruits_move = 0, n_pop = 1, n_regions = n_regions, n_yrs = n_yrs, n_proj_yrs_devs = 0,
       n_ages = n_ages, n_sexes = 1, n_seas = n_seas, move_pars = NULL,
       move_devs = array(0, c(1, n_regions, 1, n_yrs, n_seas, n_ages, 1)), use_fixed_movement = 0,
       diffusion_formula = ~ 1, log_move_diffusion_pars = log(0.3), area_r = rep(1, n_regions),
       adjacency_mat = matrix(c(0, 1, 0, 1, 0, 1, 0, 1, 0), 3, byrow = TRUE),
       ctmc_diffusion_bounds = "sg", seasdur = c(0.25, 0.75), ctmc_scale_by_seasdur = 1)
}
step_dat <- function(steps = NULL) {
  dat <- expand.grid(pop = 1, regions = 1:3, years = 1:3, seas = 1:2, ages = 1:4, sexes = 1)
  if (is.null(steps)) return(dat)
  merge(dat, steps[, c("step", "seas", "doy")], by = "seas")
}

test_that("steps whose rates do not change over the year give the unsplit seasons", {
  steps <- SPoRC:::make_move_steps(pcod_months, c(0.25, 0.75))
  a <- do.call(SPoRC:::Get_Movement, c(step_args(), list(ctmc_move_dat = step_dat(), preference_formula = ~ 0 + factor(regions),
                                                         move_preference_pars = c(0.5, -0.2, 0.1))))
  b <- do.call(SPoRC:::Get_Movement, c(step_args(), list(ctmc_move_dat = step_dat(steps), preference_formula = ~ 0 + factor(regions),
                                                         move_preference_pars = c(0.5, -0.2, 0.1), move_step_dat = steps)))
  expect_equal(a$move_steps, list(seas = 1:2, len = c(1, 1), Mrate = a$Mrate)) # without a split each season is one step
  expect_equal(b$Movement, a$Movement, tolerance = 1e-12)
  expect_equal(b$Mrate, a$Mrate, tolerance = 1e-12)
  for (k in 1:12) expect_equal(as.vector(b$move_steps$Mrate[, , , , k, , ]), as.vector(a$Mrate[, , , , steps$seas[k], , ]), tolerance = 1e-12)
})

test_that("with day of year terms, Mrate is the steps' average and Movement their product in order", {
  steps <- SPoRC:::make_move_steps(pcod_months, c(0.25, 0.75))
  pp <- c(0.5, -0.2, 0.1, 0.3, -0.1, 0.2, 0.05, 0.4, -0.3)
  res <- do.call(SPoRC:::Get_Movement, c(step_args(), list(ctmc_move_dat = step_dat(steps),
                                                           preference_formula = ~ 0 + factor(regions) + factor(regions):(cospi(2 * doy) + sinpi(2 * doy)),
                                                           move_preference_pars = pp, move_step_dat = steps)))
  expect_equal(res$move_pen, sum(pp^2))
  for (sea in 1:2) {
    k <- which(steps$seas == sea)
    Q_k <- lapply(k, function(j) res$move_steps$Mrate[1, , , 2, j, 3, 1])
    expect_equal(as.vector(res$Mrate[1, , , 2, sea, 3, 1]), as.vector(Reduce(`+`, Map(`*`, Q_k, steps$len[k]))), tolerance = 1e-12)
    M_k <- Map(function(Q, l) as.matrix(Matrix::expm(Q * c(0.25, 0.75)[sea] * l)), Q_k, steps$len[k]) # [from, to], expm of the transpose
    expect_equal(as.vector(res$Movement[1, , , 2, sea, 3, 1]), as.vector(Reduce(`%*%`, M_k)), tolerance = 1e-10)
  }
  expect_gt(max(abs(diff(res$move_steps$Mrate[1, 1, 2, 2, , 3, 1]))), 1e-3) # the rates do change over the year
  expect_equal(as.vector(res$move_steps$Mrate[1, , , 2, , 1, 1]), rep(0, 3 * 3 * 12)) # recruits do not move
})

test_that("shorter steps settle on movement whose rates change continuously over the year", {
  pp <- c(0.5, -0.2, 0.1, 1.3, -0.8, 0.9, 0.6, 1.4, -1.3) # strong turns
  year_move <- function(ms) {
    steps <- SPoRC:::make_move_steps(ms, c(0.25, 0.75))
    res <- do.call(SPoRC:::Get_Movement, c(step_args(), list(ctmc_move_dat = step_dat(steps),
                                                             preference_formula = ~ 0 + factor(regions) + factor(regions):(cospi(2 * doy) + sinpi(2 * doy)),
                                                             move_preference_pars = pp, move_step_dat = steps)))
    res$Movement[1, , , 2, 1, 3, 1] %*% res$Movement[1, , , 2, 2, 3, 1] # the year is season A, then B
  }
  fine <- year_move(rep(1, 768))
  err <- sapply(c(24, 48, 96, 192), function(n) max(abs(year_move(rep(1, n)) - fine)))
  expect_true(all(err[1:3] / err[2:4] > 3.5)) # halving the step about quarters the error, since each step's rates are those at its middle
  expect_lt(max(abs(year_move(rep(1, 365)) - fine)), 1e-5)
  uneven <- year_move(c(100, 0.25, 164.75, 100)) # uneven lengths, one of a quarter day, still a year of movement
  expect_equal(as.vector(rowSums(uneven)), rep(1, 3))
  expect_true(all(uneven >= 0))
})

test_that("a whole model with uneven, fractional steps: same rates give the unsplit model, turning rates the right gradient", {
  om <- suppressWarnings(suppressMessages(build_om(2)))
  uneven_steps <- c(rep(15.2, 23), 15.4) # days, about half a month each
  plain <- pin_at_truth(build_em(om, 2), TRUE_LOG_THETA)
  uneven <- pin_at_truth(build_em(om, 2, move_extra = list(move_steps = uneven_steps)), TRUE_LOG_THETA)
  expect_equal(nrow(uneven$data$move_step_dat), 24)
  obj_plain <- fit_model(plain$data, plain$par, plain$map, random = NULL, silent = TRUE, do_optim = FALSE)
  obj_uneven <- fit_model(uneven$data, uneven$par, uneven$map, random = NULL, silent = TRUE, do_optim = FALSE)
  expect_equal(obj_uneven$fn(obj_uneven$par), obj_plain$fn(obj_plain$par), tolerance = 1e-10)
  expect_equal(as.vector(obj_uneven$gr(obj_uneven$par)), as.vector(obj_plain$gr(obj_plain$par)), tolerance = 1e-8)

  turning <- pin_at_truth(build_em(om, 2, move_extra = list(move_steps = uneven_steps, preference_formula = ~ 0 + factor(regions):(cospi(2 * doy) + sinpi(2 * doy)),
                                                              ctmc_diffusion_bounds = "sg")), TRUE_LOG_THETA)
  turning$par$move_preference_pars[] <- c(0.4, -0.2, 0.1, 0.3, -0.3, 0.2)
  turning$map$move_preference_pars <- factor(seq_along(turning$par$move_preference_pars))
  obj <- fit_model(turning$data, turning$par, turning$map, random = NULL, silent = TRUE, do_optim = FALSE)
  p0 <- obj$par
  k <- which(names(p0) == "move_preference_pars")[5]
  h <- 1e-3
  fd <- (obj$fn(replace(p0, k, p0[k] + h)) - obj$fn(replace(p0, k, p0[k] - h))) / (2 * h)
  expect_equal(as.vector(obj$gr(p0))[k], fd, tolerance = 1e-5)
})

test_that("Setup_Mod_Movement repeats ctmc_move_dat for each step and refuses steps without a CTMC", {
  om <- build_om(2)
  em <- build_em(om, 2, move_extra = list(move_steps = month_days, preference_formula = ~ 0 + factor(regions):(cospi(2 * doy) + sinpi(2 * doy))))
  expect_equal(nrow(em$data$move_step_dat), 12)
  expect_true(all(c("step", "doy") %in% names(em$data$ctmc_move_dat)))
  expect_equal(nrow(em$data$ctmc_move_dat), N_REGIONS * N_YRS * N_AGES * 12)
  expect_length(em$par$move_preference_pars, 2 * N_REGIONS)
  expect_error(build_em(om, 2, move_extra = list(move_steps = month_days, move_type = 0)), "move_type = 1")
})

test_that("a whole model with month steps at the same rates gives the unsplit likelihood", {
  om <- build_om(2)
  plain <- pin_at_truth(build_em(om, 2), TRUE_LOG_THETA)
  stepped <- pin_at_truth(build_em(om, 2, move_extra = list(move_steps = month_days)), TRUE_LOG_THETA)
  obj_plain <- fit_model(plain$data, plain$par, plain$map, random = NULL, silent = TRUE, do_optim = FALSE)
  obj_stepped <- fit_model(stepped$data, stepped$par, stepped$map, random = NULL, silent = TRUE, do_optim = FALSE)
  expect_equal(obj_stepped$fn(obj_stepped$par), obj_plain$fn(obj_plain$par), tolerance = 1e-10)
  expect_equal(obj_stepped$gr(obj_stepped$par), obj_plain$gr(obj_plain$par), tolerance = 1e-8) # the gradient too, through each step's rates
  rep_stepped <- obj_stepped$report(obj_stepped$par)
  expect_equal(unname(dim(rep_stepped$Mrate_step)[5]), 12)
  expect_equal(rep_stepped$SSB, obj_plain$report(obj_plain$par)$SSB, tolerance = 1e-10)

  # a preference that turns over the year moves the fit off the unsplit one
  turning <- pin_at_truth(build_em(om, 2, move_extra = list(move_steps = month_days, preference_formula = ~ 0 + factor(regions):(cospi(2 * doy) + sinpi(2 * doy)),
                                                              ctmc_diffusion_bounds = "sg")), TRUE_LOG_THETA)
  turning$par$move_preference_pars[] <- c(0.4, -0.2, 0.1, 0.3, -0.3, 0.2)
  obj_turning <- fit_model(turning$data, turning$par, turning$map, random = NULL, silent = TRUE, do_optim = FALSE)
  expect_gt(abs(obj_turning$fn(obj_turning$par) - obj_plain$fn(obj_plain$par)), 1e-3)

  # the gradient through the turning preferences matches a finite difference
  turning$map$move_preference_pars <- factor(seq_along(turning$par$move_preference_pars))
  obj_free <- fit_model(turning$data, turning$par, turning$map, random = NULL, silent = TRUE, do_optim = FALSE)
  p0 <- obj_free$par
  k <- which(names(p0) == "move_preference_pars")[4] # region 1's cos turn
  h <- 1e-3 # smaller steps pick up the objective's own ~1e-9 noise
  fd <- (obj_free$fn(replace(p0, k, p0[k] + h)) - obj_free$fn(replace(p0, k, p0[k] - h))) / (2 * h)
  expect_equal(as.vector(obj_free$gr(p0))[k], fd, tolerance = 1e-5)
})
