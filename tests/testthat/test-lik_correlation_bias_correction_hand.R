# Likelihoods with a correlation or a lognormal bias correction, against a multivariate normal written out by hand
# (1e-8), i.e. the logistic normal with a positive correlation across bins and across sexes, the at-age block correlated
# over years and ages, and the index residual likelihood with the bias correction on.

library(SPoRC)
library(testthat)

# Setup ----------------------------------------------------------------------

# log density of a multivariate normal, from its covariance
hand_mvn_logdens <- function(x, mu, Sigma) {
  resid <- x - mu
  as.numeric(-0.5 * (length(x) * log(2 * pi) + determinant(Sigma, logarithm = TRUE)$modulus + t(resid) %*% solve(Sigma) %*% resid))
}

# correlation falling off with distance
hand_ar1 <- function(n, rho) rho^abs(outer(1:n, 1:n, "-"))

# the log ratio of every bin against the last
hand_log_ratio <- function(x) log(x[-length(x)] / x[length(x)])

# Tests ----------------------------------------------------------------------

test_that("the logistic normal correlated across bins uses a positive correlation for a positive parameter", {

  n_bins <- 5
  obs <- c(0.10, 0.25, 0.30, 0.20, 0.15)
  pred <- c(0.15, 0.20, 0.25, 0.25, 0.15)
  sigma <- 0.6
  corr_par <- 0.7 # unconstrained, so the correlation is tanh(0.7) = 0.604
  rho <- tanh(corr_par)

  # variance sigma^2 / (1 - rho^2) and correlation rho^lag, over every bin but the last
  Sigma <- (hand_ar1(n_bins, rho) * sigma^2 / (1 - rho^2))[1:(n_bins - 1), 1:(n_bins - 1)]
  by_hand <- -hand_mvn_logdens(hand_log_ratio(obs), hand_log_ratio(pred), Sigma)

  # aggregated over regions and sexes
  aggregated <- SPoRC:::Get_Comp_Likelihoods(Exp = pred, Obs = obs, ISS = 50, Wt_Mltnml = 1, ln_theta_agg = log(sigma), ln_theta = 0,
                                             LN_corr_pars = 0, LN_corr_pars_agg = corr_par, Comp_Type = 0, Likelihood_Type = 3,
                                             n_regions = 1, n_model_bins = n_bins, n_obs_bins = n_bins, n_sexes = 1, age_or_len = 1,
                                             AgeingError = NA, use = 1, addtocomp = 0)
  expect_equal(as.numeric(aggregated[1,1]), by_hand, tolerance = 1e-8)

  # split by region and sex
  split <- SPoRC:::Get_Comp_Likelihoods(Exp = pred, Obs = obs, ISS = 50, Wt_Mltnml = 1, ln_theta_agg = 0, ln_theta = log(sigma),
                                        LN_corr_pars = array(c(corr_par, 0, 0), dim = c(1, 1, 3)), LN_corr_pars_agg = 0, Comp_Type = 1, Likelihood_Type = 3,
                                        n_regions = 1, n_model_bins = n_bins, n_obs_bins = n_bins, n_sexes = 1, age_or_len = 1,
                                        AgeingError = NA, use = 1, addtocomp = 0)
  expect_equal(as.numeric(split[1,1]), by_hand, tolerance = 1e-8)

  # a negative correlation of the same size gives a different value, so the sign is seen
  Sigma_negative <- (hand_ar1(n_bins, -rho) * sigma^2 / (1 - rho^2))[1:(n_bins - 1), 1:(n_bins - 1)]
  expect_gt(abs(by_hand + hand_mvn_logdens(hand_log_ratio(obs), hand_log_ratio(pred), Sigma_negative)), 0.1)

})

test_that("the logistic normal joint by sex is correlated across bins within a sex and evenly across sexes", {

  n_bins <- 3
  obs <- matrix(c(0.10, 0.20, 0.15, 0.25, 0.20, 0.10), nrow = n_bins) # [bin, sex]
  pred <- matrix(c(0.15, 0.15, 0.20, 0.20, 0.20, 0.10), nrow = n_bins)
  sigma <- 0.5
  corr_par_bin <- 0.6
  corr_par_sex <- 0.3
  rho_bin <- tanh(corr_par_bin)
  rho_sex <- tanh(corr_par_sex)

  # the stack runs bin fastest then sex, so the sexes are the outer block
  sex_corr <- matrix(c(1, rho_sex, rho_sex, 1), nrow = 2)
  Sigma <- kronecker(sex_corr, hand_ar1(n_bins, rho_bin)) * sigma^2 / (1 - rho_sex^2) / (1 - rho_bin^2)
  Sigma <- Sigma[1:5, 1:5]
  by_hand <- -hand_mvn_logdens(hand_log_ratio(as.vector(obs)), hand_log_ratio(as.vector(pred)), Sigma)

  joint <- SPoRC:::Get_Comp_Likelihoods(Exp = array(pred, dim = c(1, n_bins, 2)), Obs = array(obs, dim = c(1, n_bins, 2)),
                                        ISS = c(50, 50), Wt_Mltnml = c(1, 1), ln_theta_agg = 0, ln_theta = rep(log(sigma), 2),
                                        LN_corr_pars = array(c(corr_par_bin, 0, corr_par_sex, 0, 0, 0), dim = c(1, 2, 3)), LN_corr_pars_agg = 0,
                                        Comp_Type = 2, Likelihood_Type = 4, n_regions = 1, n_model_bins = n_bins, n_obs_bins = n_bins, n_sexes = 2,
                                        age_or_len = 1, AgeingError = NA, use = 1, addtocomp = 0)
  expect_equal(as.numeric(joint[1,1]), by_hand, tolerance = 1e-8)
  expect_equal(as.numeric(joint[1,2]), 0) # the whole stack is stored on the first sex

})

test_that("an at-age block correlated over years and ages is one multivariate normal over the years and ages observed", {

  n_years <- 5
  n_ages <- 4
  obs_years <- 2:4 # the survey aged its catch in three of the five years
  obs_ages <- 2:3 # and only two of the four ages
  set.seed(12)
  srv_at_age <- array(stats::runif(n_years * n_ages, 50, 400), dim = c(1, 1, n_years, 1, n_ages, 1, 1)) # [pop, region, year, season, age, sex, fleet]
  sigma_age <- c(0.2, 0.3, 0.4, 0.5)
  trans_rho_age <- 0.5
  trans_rho_year <- -0.4

  use <- array(0, dim = c(1, n_years, 1, n_ages, 1, 1)) # [region, year, season, age, sex, fleet]
  use[1,obs_years,1,obs_ages,1,1] <- 1
  obs <- array(stats::runif(n_years * n_ages, 50, 400), dim = dim(use))

  run_block <- function(bias_correct_oe) {
    SPoRC:::get_at_age_source_nLL(obs_t = log(obs[use == 1]), use = use, ln_sigma = array(log(sigma_age), dim = c(n_ages, 1, 1)),
                                  source = "survey", pop = FALSE, arrays = list(SrvIAA = srv_at_age), like_type = 0, const = 0,
                                  corr_type = 3, trans_rho = array(trans_rho_age, dim = c(1, 1, 1)), trans_rho_year = array(trans_rho_year, dim = c(1, 1, 1)),
                                  aa_type = 1, bias_correct_oe = bias_correct_oe)
  }

  # residuals over sd [year, age], with correlation rho_age^lag times rho_year^lag and year running fastest
  hand_block <- function(bias_correct_oe) {
    sigma <- matrix(rep(sigma_age[obs_ages], each = length(obs_years)), nrow = length(obs_years))
    pred_log <- log(srv_at_age[1,1,obs_years,1,obs_ages,1,1])
    if(bias_correct_oe == 1) pred_log <- pred_log - 0.5 * sigma^2
    z <- (log(obs[1,obs_years,1,obs_ages,1,1]) - pred_log) / sigma
    corr <- kronecker(hand_ar1(length(obs_ages), tanh(trans_rho_age)), hand_ar1(length(obs_years), tanh(trans_rho_year)))
    -hand_mvn_logdens(as.vector(z), rep(0, length(z)), corr) + sum(log(sigma))
  }

  for(bias_correct_oe in c(0, 1)) {
    fitted <- run_block(bias_correct_oe)
    # the whole block is stored on its first year and age
    expect_equal(as.numeric(fitted$nLL[1,2,1,2,1,1]), hand_block(bias_correct_oe), tolerance = 1e-8, label = paste("bias correction", bias_correct_oe))
    expect_equal(sum(as.numeric(fitted$nLL)), hand_block(bias_correct_oe), tolerance = 1e-8)
    expect_equal(as.numeric(fitted$pred[1,obs_years,1,obs_ages,1,1]), as.numeric(srv_at_age[1,1,obs_years,1,obs_ages,1,1]), tolerance = 1e-12)
    expect_true(all(as.numeric(fitted$pred[1,c(1, 5),1,,1,1]) == 0)) # nothing predicted in the years not aged
  } # end bias_correct_oe loop

  # the correction moves the value, so leaving it off would show
  expect_gt(abs(hand_block(1) - hand_block(0)), 0.05)

})

test_that("the index residual likelihood takes half the variance off the log prediction when bias corrected", {

  # predicted index [pop, region, year, season, fleet] and its standard deviation [region, year, season, fleet]
  pred <- array(c(120, 80, 150, 60, 200, 90), dim = c(1, 2, 3, 1, 1))
  sd <- array(c(0.2, 0.35, 0.25, 0.4, 0.3, 0.45), dim = c(2, 3, 1, 1))
  obs_map <- cbind(c(1, 2, 2), c(1, 2, 3), c(1, 1, 1), c(1, 1, 1)) # region, year, season and fleet of each observation
  obs <- c(110, 70, 100)
  const <- 1e-3

  for(bias_correct_oe in c(0, 1)) {
    fitted <- SPoRC:::eval_index_osa_nLL(nLL_arr = array(0, dim = c(2, 3, 1, 1)), obs_vec = log(obs + const), obs_map = obs_map, Pred = pred, SD = sd,
                                         seas_Type = 0, const = const, pop = FALSE, bias_correct_oe = bias_correct_oe)
    for(i in 1:3) {
      r <- obs_map[i,1]
      y <- obs_map[i,2]
      by_hand <- -stats::dnorm(log(obs[i] + const), mean = log(pred[1,r,y,1,1] + const) - bias_correct_oe * 0.5 * sd[r,y,1,1]^2, sd = sd[r,y,1,1], log = TRUE)
      expect_equal(as.numeric(fitted[r,y,1,1]), by_hand, tolerance = 1e-10, label = sprintf("observation %d, bias correction %d", i, bias_correct_oe))
    } # end i loop
    expect_equal(sum(as.numeric(fitted) != 0), 3) # nothing outside the three observed cells
  } # end bias_correct_oe loop

  # the same with a population dim on the observations and standard deviations
  sd_pop <- array(sd, dim = c(1, 2, 3, 1, 1))
  fitted_pop <- SPoRC:::eval_index_osa_nLL(nLL_arr = array(0, dim = c(1, 2, 3, 1, 1)), obs_vec = log(obs + const), obs_map = cbind(1, obs_map), Pred = pred, SD = sd_pop,
                                           seas_Type = 0, const = const, pop = TRUE, bias_correct_oe = 1)
  by_hand <- -stats::dnorm(log(obs[2] + const), mean = log(pred[1,2,2,1,1] + const) - 0.5 * sd[2,2,1,1]^2, sd = sd[2,2,1,1], log = TRUE)
  expect_equal(as.numeric(fitted_pop[1,2,2,1,1]), by_hand, tolerance = 1e-10)

})
