# prior_jacobian = 1 adds the log-Jacobian of each transformation to its natural-scale prior. Each term is
# checked against the stated prior's own distribution, by integrating the prior over the estimated parameter.

# density of a prior as a function of the one estimated parameter it reads, for stats::integrate
density_over <- function(nll_fn) {
  function(theta_vec) {
    dens <- numeric(length(theta_vec))
    for(i in seq_along(theta_vec)) dens[i] <- exp(-as.numeric(nll_fn(theta_vec[i])))
    dens
  }
}

selex_rows <- data.frame(region = 1, fleet = 1, block = 1, sex = 1, par = 1, mu = 6, sd = 2, type = "par_normal")
selex_nll <- function(log_par, prior_jacobian) {
  SPoRC:::get_selex_prior(selex_prior = selex_rows, fixed_sel_pars = array(log_par, dim = c(1, 1, 1, 1, 1)), sel = NULL, sel_l = NULL,
                          selex_type = 0, sel_blocks = array(1, dim = c(1, 3, 1)), prior_jacobian = prior_jacobian)
}

h_rows <- data.frame(pop = 1, region = 1, mu = 0.7, sd = 0.1)
h_nll <- function(steepness_h, prior_jacobian) {
  SPoRC:::get_steepness_prior(h_prior = h_rows, h_trans = array(0.2 + 0.8 * stats::plogis(steepness_h), dim = c(1, 1)), prior_jacobian = prior_jacobian)
}

stray_rows <- data.frame(pop = 1, block = 1, mu = 0.1, sd = 0.05)
stray_nll <- function(stray_rate_par, prior_jacobian) {
  SPoRC:::get_recruitment_proportion_priors(use_rec_region_prop_prior = 0, rec_region_prop_prior = NULL, rec_region_prop = NULL,
                                            use_rec_seas_prop_prior = 0, use_fixed_rec_seas_prop = 0, rec_seas_prop_prior = NULL,
                                            rec_seas_prop = NULL, rec_lag = 1, spawn_seas = 1, n_seas = 1,
                                            use_stray_rate_prior = 1, stray_rate_prior = stray_rows,
                                            stray_rate_pars = array(stray_rate_par, dim = c(1, 1)), prior_jacobian = prior_jacobian)
}

tag_rows <- function(type) data.frame(region = 1, block = 1, fleet = 1, type = type, mu = 0.4, sd = 0.1)
tag_nll <- function(reporting_par, prior_jacobian, type = 1) {
  SPoRC:::get_tagrep_prior(conv_tag_fishrep_prior = tag_rows(type), conv_tag_fish_reporting_pars = array(reporting_par, dim = c(1, 1, 1)),
                           prior_jacobian = prior_jacobian)
}

# recruitment apportionment over regions, from the multinomial logit the objective uses
region_prop <- function(logits) exp(c(0, logits)) / sum(exp(c(0, logits)))
region_nll <- function(logits, alpha, prior_jacobian) {
  SPoRC:::get_recruitment_proportion_priors(use_rec_region_prop_prior = 1, rec_region_prop_prior = data.frame(pop = 1, alpha = I(list(alpha))),
                                            rec_region_prop = matrix(region_prop(logits), nrow = 1),
                                            use_rec_seas_prop_prior = 0, use_fixed_rec_seas_prop = 0, rec_seas_prop_prior = NULL,
                                            rec_seas_prop = NULL, rec_lag = 1, spawn_seas = 1, n_seas = 1,
                                            use_stray_rate_prior = 0, stray_rate_prior = NULL, stray_rate_pars = NULL, prior_jacobian = prior_jacobian)
}

test_that("the switch is off by default and adds the log-Jacobian written by hand", {
  expect_equal(as.numeric(selex_nll(log(4), 1) - selex_nll(log(4), 0)), -log(4), tolerance = 1e-12)
  expect_identical(SPoRC:::get_selex_prior(selex_rows, array(log(4), dim = c(1, 1, 1, 1, 1)), NULL, NULL, 0, array(1, dim = c(1, 3, 1))), selex_nll(log(4), 0))

  h <- 0.2 + 0.8 * stats::plogis(0.3)
  expect_equal(as.numeric(h_nll(0.3, 1) - h_nll(0.3, 0)), -log(0.8 * stats::plogis(0.3) * (1 - stats::plogis(0.3))), tolerance = 1e-12)
  expect_identical(SPoRC:::get_steepness_prior(h_rows, array(h, dim = c(1, 1))), h_nll(0.3, 0))

  expect_equal(as.numeric(stray_nll(-1.5, 1) - stray_nll(-1.5, 0)), -log((1 - 2e-4) * stats::plogis(-1.5) * (1 - stats::plogis(-1.5))), tolerance = 1e-12)

  for(type in c(0, 1)) {
    expect_equal(as.numeric(tag_nll(0.6, 1, type) - tag_nll(0.6, 0, type)), -log(stats::plogis(0.6) * (1 - stats::plogis(0.6))), tolerance = 1e-12)
    expect_identical(SPoRC:::get_tagrep_prior(tag_rows(type), array(0.6, dim = c(1, 1, 1))), tag_nll(0.6, 0, type))
  } # end type loop

  logits <- c(0.4, -0.7)
  expect_equal(as.numeric(region_nll(logits, c(2, 3, 4), 1) - region_nll(logits, c(2, 3, 4), 0)), -sum(log(region_prop(logits))), tolerance = 1e-12)
})

test_that("with the Jacobian a par_normal row integrates to the stated normal over the log parameter", {
  for(upper in c(3, 6, 9)) {
    stated <- stats::pnorm(upper, 6, 2) - stats::pnorm(0, 6, 2) # the parameter is positive, so the normal below zero is never reached
    with_jacobian <- stats::integrate(density_over(function(x) selex_nll(x, 1)), lower = -Inf, upper = log(upper), rel.tol = 1e-10)$value
    expect_equal(with_jacobian, stated, tolerance = 1e-6)
  } # end upper loop
  # without it the same integral is of p(x) / x, not of the stated prior
  without_jacobian <- stats::integrate(density_over(function(x) selex_nll(x, 0)), lower = log(1e-3), upper = log(6), rel.tol = 1e-10)$value
  expect_gt(abs(without_jacobian - (stats::pnorm(6, 6, 2) - stats::pnorm(1e-3, 6, 2))), 0.01)
})

test_that("with the Jacobian the steepness prior integrates to the stated scaled beta over the logit", {
  shape <- SPoRC:::get_beta_scaled_pars(low = 0.2, high = 1, mu = 0.7, sigma = 0.1)
  for(upper in c(0.5, 0.7, 0.9)) {
    # the prior is written on (h - 0.2) / 0.8 without the 1 / 0.8, so over h it integrates to 0.8 times the beta
    stated <- 0.8 * stats::pbeta((upper - 0.2) / 0.8, shape[1], shape[2])
    with_jacobian <- stats::integrate(density_over(function(x) h_nll(x, 1)), lower = -Inf, upper = stats::qlogis((upper - 0.2) / 0.8), rel.tol = 1e-10)$value
    expect_equal(with_jacobian, stated, tolerance = 1e-6)
  } # end upper loop
})

test_that("with the Jacobian the stray rate and tag reporting priors integrate to the stated betas over the logit", {
  conc <- 0.1 * 0.9 / 0.05^2 - 1
  for(upper in c(0.05, 0.1, 0.2)) {
    stated <- stats::pbeta(upper, 0.1 * conc, 0.9 * conc) - stats::pbeta(1e-4, 0.1 * conc, 0.9 * conc) # the rate is scaled to start at 1e-4
    with_jacobian <- stats::integrate(density_over(function(x) stray_nll(x, 1)), lower = -Inf, upper = stats::qlogis((upper - 1e-4) / (1 - 2e-4)), rel.tol = 1e-10)$value
    expect_equal(with_jacobian, stated, tolerance = 1e-6)
  } # end upper loop

  conc <- 0.4 * 0.6 / 0.1^2 - 1
  for(upper in c(0.2, 0.4, 0.6)) {
    with_jacobian <- stats::integrate(density_over(function(x) tag_nll(x, 1, type = 1)), lower = -Inf, upper = stats::qlogis(upper), rel.tol = 1e-10)$value
    expect_equal(with_jacobian, stats::pbeta(upper, 0.4 * conc, 0.6 * conc), tolerance = 1e-6)

    # the symmetric beta is not normalized, so its reference is the same kernel integrated over the rate itself
    stated <- stats::integrate(function(p) SPoRC:::dbeta_symmetric(p_val = p, p_ub = 1, p_lb = 0, p_prsd = 0.1, log = FALSE), lower = 0, upper = upper, rel.tol = 1e-10)$value
    with_jacobian <- stats::integrate(density_over(function(x) tag_nll(x, 1, type = 0)), lower = -Inf, upper = stats::qlogis(upper), rel.tol = 1e-10)$value
    expect_equal(with_jacobian, stated, tolerance = 1e-6)
  } # end upper loop
})

test_that("with the Jacobian a Dirichlet row integrates to the stated Dirichlet over the logits", {
  # two regions is a beta on the second region's share
  for(upper in c(0.3, 0.5, 0.8)) {
    with_jacobian <- stats::integrate(density_over(function(x) region_nll(x, c(2, 5), 1)), lower = -Inf, upper = stats::qlogis(upper), rel.tol = 1e-10)$value
    expect_equal(with_jacobian, stats::pbeta(upper, 5, 2), tolerance = 1e-6)
  } # end upper loop

  # three regions, over both logits, with total mass one, and the mean share of each region is alpha / sum(alpha).
  # logits past 30 either way hold no mass and overflow the transformation
  alpha <- c(2, 3, 4)
  moment <- function(weight_fn) {
    inner <- function(logit_1) {
      stats::integrate(density_over(function(logit_2) region_nll(c(logit_1, logit_2), alpha, 1) - log(weight_fn(region_prop(c(logit_1, logit_2))))),
                       lower = -30, upper = 30, rel.tol = 1e-8)$value
    }
    stats::integrate(function(logit_1_vec) {
      out <- numeric(length(logit_1_vec))
      for(i in seq_along(logit_1_vec)) out[i] <- inner(logit_1_vec[i])
      out
    }, lower = -30, upper = 30, rel.tol = 1e-8)$value
  }
  expect_equal(moment(function(prop) 1), 1, tolerance = 1e-5)
  for(r in 1:3) expect_equal(moment(function(prop) prop[r]), alpha[r] / sum(alpha), tolerance = 1e-5)
})

test_that("the movement prior takes the multinomial logit Jacobian when unstructured and none under CTMC", {
  move_rows <- data.frame(pop = 1, region_from = 2, year = 1, seas = 1, age = 1, sex = 1, alpha = I(list(c(2, 3, 4))))
  Movement <- array(0, dim = c(1, 3, 3, 1, 1, 1, 1))
  Movement[1,1,,1,1,1,1] <- c(0.8, 0.1, 0.1)
  Movement[1,2,,1,1,1,1] <- c(0.2, 0.5, 0.3)
  Movement[1,3,,1,1,1,1] <- c(0.3, 0.3, 0.4)
  off <- SPoRC:::get_movement_dirichlet_prior(Movement_prior = move_rows, Movement = Movement, Mrate = NULL)
  on <- SPoRC:::get_movement_dirichlet_prior(Movement_prior = move_rows, Movement = Movement, Mrate = NULL, prior_jacobian = 1)
  expect_equal(as.numeric(on - off), -sum(log(c(0.2, 0.5, 0.3))), tolerance = 1e-12)

  # a generator whose rows sum to zero, in the row layout Mrate is stored in
  Mrate <- array(0, dim = c(1, 3, 3, 1, 1, 1, 1))
  Mrate[1,,,1,1,1,1] <- rbind(c(-0.3, 0.2, 0.1), c(0.1, -0.4, 0.3), c(0.2, 0.2, -0.4))
  off <- SPoRC:::get_movement_dirichlet_prior(Movement_prior = move_rows, Movement = Movement, Mrate = Mrate)
  on <- SPoRC:::get_movement_dirichlet_prior(Movement_prior = move_rows, Movement = Movement, Mrate = Mrate, prior_jacobian = 1)
  expect_identical(on, off)
})

test_that("Setup_Mod_Dim stores the switch, defaults it to zero and refuses anything else", {
  build <- function(...) {
    suppressMessages(Setup_Mod_Dim(years = 1:5, ages = 1:4, lens = NA, n_regions = 1, n_sexes = 1, n_fish_fleets = 1, n_srv_fleets = 1, ...))
  }
  expect_identical(build()$data$prior_jacobian, 0)
  expect_identical(build(prior_jacobian = 1)$data$prior_jacobian, 1)
  expect_error(build(prior_jacobian = 2), "prior_jacobian must be 0 or 1")
})

test_that("a model adds the terms to the components its priors report, and an input list without the switch reads as off", {
  il <- suppressMessages(sweep_input(
    dims = list(n_regions = 3, n_sexes = 1, n_fish_fleets = 1, n_srv_fleets = 1),
    rec = list(Use_h_prior = 1, h_prior = data.frame(pop = 1, region = 1:3, mu = 0.7, sd = 0.1),
               use_rec_region_prop_prior = 1, rec_region_prop_prior = data.frame(pop = 1, alpha = I(list(c(2, 3, 4))))),
    move = list(use_fixed_movement = 0, Use_Movement_Prior = 1,
                Movement_prior = expand.grid(pop = 1, region_from = 1:3, year = 1, seas = 1, age = 2, sex = 1, alpha = I(list(c(2, 2, 2))))),
    fishsel = list(Use_fish_selex_prior = 1, fish_selex_prior = selex_rows)
  ))
  il$par$fish_fixed_sel_pars[1,1,1,1,1] <- log(4)
  il$par$steepness_h[] <- c(0.4, -0.2, 1.1)
  il$map$steepness_h <- factor(1:3) # mean recruitment leaves steepness fixed, and a fixed parameter adds no term
  il$par$rec_region_prop_pars[] <- c(0.3, -0.5)
  il$par$move_pars[] <- seq(-0.6, 0.6, length.out = length(il$par$move_pars))

  report <- function(data) suppressWarnings(fit_model(data, il$par, il$map, do_optim = FALSE, silent = TRUE))$rep
  off <- report(il$data)
  data_on <- il$data
  data_on$prior_jacobian <- 1
  on <- report(data_on)

  sel_term <- log(4)
  h_term <- sum(log(off$h_trans - 0.2) + log(1 - off$h_trans) - log(0.8))
  rec_term <- sum(log(off$rec_region_prop[1,]))
  move_term <- 0
  for(r in 1:3) move_term <- move_term + sum(log(off$Movement[1,r,,1,1,2,1]))

  expect_equal(on$sel_nLL - off$sel_nLL, -sel_term, tolerance = 1e-10)
  expect_equal(sum(on$h_nLL) - sum(off$h_nLL), -h_term, tolerance = 1e-10)
  expect_equal(sum(on$rec_prop_nLL) - sum(off$rec_prop_nLL), -rec_term, tolerance = 1e-10)
  expect_equal(sum(on$Movement_nLL) - sum(off$Movement_nLL), -move_term, tolerance = 1e-10)
  expect_equal(on$jnLL - off$jnLL, -(sel_term + h_term + rec_term + move_term), tolerance = 1e-10)

  # an input list built before the switch existed has no prior_jacobian
  data_old <- il$data
  data_old$prior_jacobian <- NULL
  expect_identical(report(data_old)$jnLL, off$jnLL)
})

test_that("a self test that centers its priors on the truth leaves no gradient there with the Jacobian on", {
  slope <- function(nll_fn, at) (as.numeric(nll_fn(at + 1e-5)) - as.numeric(nll_fn(at - 1e-5))) / 2e-5

  # tag reporting, a mean and sd beta moved to a reporting rate of 0.3
  moved <- SPoRC:::beta_mode_at(mu = 0.4, sd = 0.1, x = 0.3, prior_jacobian = 1)
  moved_rows <- data.frame(region = 1, block = 1, fleet = 1, type = 1, mu = moved[1], sd = moved[2])
  moved_nll <- function(reporting_par) SPoRC:::get_tagrep_prior(moved_rows, array(reporting_par, dim = c(1, 1, 1)), prior_jacobian = 1)
  expect_equal(slope(moved_nll, stats::qlogis(0.3)), 0, tolerance = 1e-6)

  # recruitment apportionment, a Dirichlet moved to the shares two logits give
  logits <- c(0.4, -0.7)
  moved_alpha <- SPoRC:::dirichlet_mode_at(alpha = c(2, 3, 4), frac = region_prop(logits), prior_jacobian = 1)
  expect_equal(sum(moved_alpha), 9)
  for(k in 1:2) {
    step <- c(0, 0)
    step[k] <- 1
    expect_equal(slope(function(x) region_nll(logits + (x - logits[k]) * step, moved_alpha, 1), logits[k]), 0, tolerance = 1e-6)
  } # end k loop

  # a par_normal selectivity row, through the function the self test calls
  data <- list(Use_fish_selex_prior = 1, fish_selex_prior = selex_rows, prior_jacobian = 1)
  pars <- list(fish_fixed_sel_pars = array(log(4), dim = c(1, 1, 1, 1, 1)))
  moved_selex <- SPoRC:::self_test_priors(data = data, prior_means = "truth", pars = pars, rep = list())$fish_selex_prior
  moved_nll <- function(log_par) SPoRC:::get_selex_prior(moved_selex, array(log_par, dim = c(1, 1, 1, 1, 1)), NULL, NULL, 0, array(1, dim = c(1, 3, 1)), prior_jacobian = 1)
  expect_equal(slope(moved_nll, log(4)), 0, tolerance = 1e-6)

  # with the switch off the helpers put the mode where they did before
  expect_identical(SPoRC:::dirichlet_mode_at(c(2, 3, 4), region_prop(logits)), 1 + (9 - 3) * region_prop(logits))
})

test_that("with a destination fixed out, the Dirichlet row integrates to the stated prior on the proportions left", {
  # three regions, the third fixed out at a logit of -50, so Dirichlet(3, 3, 1) is a beta(3, 3) on the second region's proportion
  move_rows <- data.frame(pop = 1, region_from = 1, year = 1, seas = 1, age = 1, sex = 1, alpha = I(list(c(3, 3, 1))))
  move_nll <- function(logit_2, jacobian_props) {
    Movement <- array(0, dim = c(1, 3, 3, 1, 1, 1, 1))
    logits <- c(0, logit_2, -50)
    Movement[1,1,,1,1,1,1] <- exp(logits) / sum(exp(logits))
    SPoRC:::get_movement_dirichlet_prior(Movement_prior = move_rows, Movement = Movement, Mrate = NULL, prior_jacobian = 1, jacobian_props = jacobian_props)
  }
  free_logit <- list(c(0, 1, 0))
  total <- stats::integrate(density_over(function(x) move_nll(x, free_logit)), lower = -40, upper = 40, rel.tol = 1e-10)$value
  for(upper in c(0.3, 0.5, 0.8)) {
    below <- stats::integrate(density_over(function(x) move_nll(x, free_logit)), lower = -40, upper = stats::qlogis(upper), rel.tol = 1e-10)$value
    expect_equal(below / total, stats::pbeta(upper, 3, 3), tolerance = 1e-6)
  } # end upper loop

  # taking the fixed region's proportion into the jacobian adds one to the first region's alpha. that proportion's log
  # puts the density near 1e-22, so the integral needs no absolute tolerance
  total_whole <- stats::integrate(density_over(function(x) move_nll(x, NULL)), lower = -40, upper = 40, rel.tol = 1e-10, abs.tol = 0)$value
  below_whole <- stats::integrate(density_over(function(x) move_nll(x, NULL)), lower = -40, upper = 0, rel.tol = 1e-10, abs.tol = 0)$value
  expect_equal(below_whole / total_whole, stats::pbeta(0.5, 3, 4), tolerance = 1e-6)
})

test_that("a model reads the map: a shared parameter adds its term once and a fixed destination adds none", {
  il <- suppressMessages(sweep_input(
    dims = list(n_regions = 3, n_sexes = 1, n_fish_fleets = 1, n_srv_fleets = 1),
    rec = list(Use_h_prior = 1, h_prior = data.frame(pop = 1, region = 1:3, mu = 0.7, sd = 0.1)),
    move = list(use_fixed_movement = 0, Use_Movement_Prior = 1,
                Movement_prior = expand.grid(pop = 1, region_from = 1:3, year = 1, seas = 1, age = 2, sex = 1, alpha = I(list(c(2, 2, 2)))))
  ))

  # one steepness shared over the three regions
  il$par$steepness_h[] <- 0.4
  il$map$steepness_h <- factor(c(1, 1, 1))

  # destination three fixed out of region one, in every year, season, age and sex
  il$par$move_pars[] <- seq(-0.6, 0.6, length.out = length(il$par$move_pars))
  move_map <- array(as.numeric(il$map$move_pars), dim = dim(il$par$move_pars))
  move_map[1,1,2,,,,] <- NA
  il$map$move_pars <- factor(move_map)
  il$par$move_pars[1,1,2,,,,] <- -50

  # two movement rows on the same logits, the second adds none
  expect_identical(SPoRC:::get_first_row_on_par(list(c(NA, 1, NA), c(NA, 1, NA), c(NA, NA, NA))), c(1, 0, 0))

  report <- function(data) suppressWarnings(fit_model(data, il$par, il$map, do_optim = FALSE, silent = TRUE))$rep
  off <- report(il$data)
  data_on <- il$data
  data_on$prior_jacobian <- 1
  on <- report(data_on)

  h_term <- log(off$h_trans[1,1] - 0.2) + log(1 - off$h_trans[1,1]) - log(0.8) # once, not three times
  move_frac <- as.numeric(off$Movement[1,1,,1,1,2,1])
  move_term <- log(move_frac[2]) + log(move_frac[1] + move_frac[3]) # region one's row, its third logit fixed
  for(r in 2:3) move_term <- move_term + sum(log(off$Movement[1,r,,1,1,2,1]))

  expect_equal(sum(on$h_nLL) - sum(off$h_nLL), -h_term, tolerance = 1e-10)
  expect_equal(sum(on$Movement_nLL) - sum(off$Movement_nLL), -move_term, tolerance = 1e-10)
})
