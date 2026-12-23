# A dsem set up from scratch for simulation, two settings a draw depends on (exact), i.e. a tweedie covariate with no
# power given takes 1.5, and the years marked as known are every observed covariate year and none of a
# deviation series linked from its first year.

library(SPoRC)
library(testthat)

# Setup ----------------------------------------------------------------------

# a one region, one fleet operating model with the survey catchability left for a dsem to write
dsem_defaults_om <- function(n_sims = 1, n_yrs = 12, n_ages = 6) {

  logistic <- function(slope, infl) 1 / (1 + exp(-slope * ((1:n_ages) - infl)))
  yearly <- function(at_age, dims) replicate(n_sims, array(rep(at_age, each = n_yrs), dim = dims))

  sim_list <- Setup_Sim_Dim(n_sims = n_sims, n_yrs = n_yrs, n_regions = 1, n_ages = n_ages, n_lens = NULL,
                            n_sexes = 1, n_fish_fleets = 1, n_srv_fleets = 1, n_pop = 1)
  sim_list <- Setup_Sim_Containers(sim_list)
  sim_list <- Setup_Sim_Fishing(sim_list, fish_sel_input = yearly(logistic(3, 3), c(1, 1, n_yrs, 1, n_ages, 1, 1)),
                                ln_sigmaC = array(log(0.02), dim = c(1, n_yrs, 1, 1)),
                                ObsFishIdx_SE = array(0.2, dim = c(1, n_yrs, 1, 1)),
                                ISS_FishAgeComps = array(200, dim = c(1, n_yrs, 1, 1, 1, n_sims)))
  sim_list <- Setup_Sim_Survey(sim_list, srv_sel_input = yearly(logistic(1, 2), c(1, 1, n_yrs, 1, n_ages, 1, 1)),
                               ObsSrvIdx_SE = array(0.2, dim = c(1, n_yrs, 1, 1)),
                               ISS_SrvAgeComps = array(200, dim = c(1, n_yrs, 1, 1, 1, n_sims)))
  sim_list <- suppressWarnings(Setup_Sim_Biologicals(sim_list,
                                                     natmort_input = replicate(n_sims, array(0.3, dim = c(1, 1, n_yrs, n_ages, 1))),
                                                     WAA_input = yearly(5 * logistic(3, 2), c(1, 1, n_yrs, 1, n_ages, 1)),
                                                     WAA_fish_input = yearly(5 * logistic(3, 2), c(1, 1, n_yrs, 1, n_ages, 1, 1)),
                                                     WAA_srv_input = yearly(5 * logistic(3, 2), c(1, 1, n_yrs, 1, n_ages, 1, 1)),
                                                     MatAA_input = yearly(logistic(3, 2), c(1, 1, n_yrs, 1, n_ages, 1))))
  sim_list <- Setup_Sim_Tagging(sim_list, use_conv_fish_tagging = 0)
  sim_list$Movement <- array(1, dim = c(1, 1, 1, n_yrs, 1, n_ages, 1, n_sims))
  sim_list <- Setup_Sim_Rec(sim_list, R0_input = replicate(n_sims, array(5, dim = c(1, 1, n_yrs))),
                            rinit_input = array(2, dim = c(1, 1, n_sims)), use_rinit = 1,
                            ln_sigmaR = array(log(0.6), dim = c(2, 1, 1)), recruitment_opt = "mean_rec", init_age_strc = 1,
                            ln_InitDevs_input = array(0, dim = c(1, 1, n_ages - 1, 1, n_sims)))
  Setup_Sim_q_devs(sim_list = sim_list, srv_q_model = "dsem")
}

# two covariates, each following itself a year back, the first one moving survey catchability
dsem_defaults_arrows <- c("env -> env, 1, rho_env", "env <-> env, 0, sd_env",
                          "rain -> rain, 1, rho_rain", "rain <-> rain, 0, sd_rain",
                          "env -> srv_q, 0, b_env", "srv_q <-> srv_q, 0, sd_q")
dsem_defaults_values <- c(rho_env = 0.6, sd_env = 1, rho_rain = 0.3, sd_rain = 0.5, b_env = 0.3, sd_q = 0.15)

# Tests ----------------------------------------------------------------------

test_that("a tweedie covariate with no power given takes 1.5, and a given power is kept", {

  n_yrs <- 12
  sim_list <- Setup_Sim_DSEM(dsem_defaults_om(n_yrs = n_yrs), dsem_arrows = dsem_defaults_arrows, dsem_values = dsem_defaults_values, dsem_processes = "srv_q",
                             dsem_cov_mu = c(env = 1, rain = 2), dsem_cov_obs_sd = c(env = 1.2, rain = 0.8),
                             dsem_cov_family = c(env = "tweedie", rain = "tweedie"), dsem_cov_tweedie_p = c(env = 1.2, rain = NA))

  # the power is stored as the logit of the power less one
  expect_equal(1 + stats::plogis(sim_list$logit_dsem_tweedie_p), c(1.2, 1.5), tolerance = 1e-12)

  # no powers given at all
  no_powers <- Setup_Sim_DSEM(dsem_defaults_om(n_yrs = n_yrs), dsem_arrows = dsem_defaults_arrows, dsem_values = dsem_defaults_values, dsem_processes = "srv_q",
                              dsem_cov_mu = c(env = 1, rain = 2), dsem_cov_obs_sd = c(env = 1.2, rain = 0.8), dsem_cov_family = c(env = "tweedie", rain = "tweedie"))
  expect_equal(1 + stats::plogis(no_powers$logit_dsem_tweedie_p), c(1.5, 1.5), tolerance = 1e-12)

  # a power at the edge of the range is refused
  expect_error(Setup_Sim_DSEM(dsem_defaults_om(n_yrs = n_yrs), dsem_arrows = dsem_defaults_arrows, dsem_values = dsem_defaults_values, dsem_processes = "srv_q",
                              dsem_cov_mu = c(env = 1, rain = 2), dsem_cov_obs_sd = c(env = 1.2, rain = 0.8),
                              dsem_cov_family = c(env = "tweedie", rain = "tweedie"), dsem_cov_tweedie_p = c(env = 2, rain = 1.5)),
               "strictly between 1 and 2")

})

test_that("observed covariate years are marked as known and a series linked from year 1 has none", {

  n_yrs <- 12
  sim_list <- Setup_Sim_DSEM(dsem_defaults_om(n_yrs = n_yrs), dsem_arrows = dsem_defaults_arrows, dsem_values = dsem_defaults_values, dsem_processes = "srv_q",
                             dsem_cov_mu = c(env = 1, rain = 2), dsem_cov_obs_sd = c(env = 0.3, rain = 0.2))

  variables <- sim_list$dsem_model$variables
  expect_equal(dim(sim_list$dsem_x_known), c(n_yrs, 3))

  # both covariates are observed every year from scratch
  expect_true(all(sim_list$dsem_x_known[,match(c("env", "rain"), variables)]))

  # the catchability series is linked in every year, the first included, so no year of it is known
  expect_equal(min(sim_list$dsem_link_row[[1]]), 1)
  expect_false(any(sim_list$dsem_x_known[,match("srv_q", variables)]))

})
