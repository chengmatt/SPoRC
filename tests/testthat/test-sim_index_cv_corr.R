# Multivariate normal survey and fishery indices given a coefficient of variation and correlation.
#
# The sd follows the true index, except in years with a covariance, which keep their own sd. Every pair of years has
# the same correlation, so error carries over from the conditioning to the projection years.

data("dusky_rtmb_model")

n_hist <- length(dusky_rtmb_model$data$years)
n_proj <- 4
use_yrs <- which(dusky_rtmb_model$data$UseSrvIdx[1,,1,1] == 1) # years in the covariance
hist_sd <- seq(500, 2000, length.out = length(use_yrs))
hist_cov <- diag(hist_sd^2)

# condition on the dusky fit, with an mvn survey index
condition_mvn <- function(n_sims, srv_cov = list(hist_cov), ...) {
  m <- dusky_rtmb_model
  m$data$SrvIdx_LikeType <- 2
  m$data$SrvIdx_Cov <- srv_cov
  condition_closed_loop_simulations(closed_loop_yrs = n_proj, n_sims = n_sims, m$data, m$parameters, m$mapping,
                                    sd_rep = m$sdrep, rep = m$rep, random = NULL, ...)
}


test_that("sd follows the true index in projection years, and correlation is shared by all years", {
  sim_list <- condition_mvn(1, SrvIdx_CV = 0.2, SrvIdx_Corr = 0.4)
  sim_env <- Setup_sim_env(sim_list)
  parent.env(sim_env) <- asNamespace("SPoRC")
  true_idx <- 10000 * 1:(n_hist + n_proj)

  # draw many replicates of the shared and independent errors directly
  set.seed(1)
  n_reps <- 5000
  std_errors <- array(0, dim = c(4, n_reps)) # year, replicate
  yrs <- c(use_yrs[1:2], n_hist + 1:2)
  shared <- rnorm(n_reps)
  for(i in 1:4) {
    idx_sd <- SPoRC:::get_idx_cv_sd(sim_list$srv_idx_mvn[[1]], 1, yrs[i], 1, 0.2, true_idx[yrs[i]])
    expect_equal(idx_sd, if(i <= 2) hist_sd[i] else 0.2 * true_idx[yrs[i]])
    for(k in 1:n_reps) {
      obs_idx <- SPoRC:::draw_index_obs(true_idx[yrs[i]], NA, 2, d = idx_sd, lambda = sqrt(0.4), u = shared[k])
      std_errors[i,k] <- (obs_idx - true_idx[yrs[i]]) / idx_sd
    } # end k loop
  } # end i loop
  corr <- cor(t(std_errors))
  expect_equal(apply(std_errors, 1, sd), rep(1, 4), tolerance = 0.05)
  expect_equal(corr[lower.tri(corr)], rep(0.4, 6), tolerance = 0.1)
})

test_that("the simulated index has the cv, and the em gets matching standard errors", {
  set.seed(1)
  om <- Simulate_Pop_Static(condition_mvn(15, SrvIdx_CV = 0.2, SrvIdx_Corr = 0))
  proj_yrs <- n_hist + 1:n_proj
  expect_equal(sd(om$ObsSrvIdx[1,proj_yrs,1,1,] / om$TrueSrvIdx[1,proj_yrs,1,1,] - 1), 0.2, tolerance = 0.3)

  sim_data <- simulation_data_to_SPoRC(om, n_hist + n_proj, 1)
  expect_equal(sim_data$ObsSrvIdx_SE[1,use_yrs,1,1], hist_sd)
  expect_equal(sim_data$ObsSrvIdx_SE[1,proj_yrs,1,1], 0.2 * sim_data$ObsSrvIdx[1,proj_yrs,1,1])
})

test_that("the annual cycle runs from a script, where only exported functions are found", {
  # tests can see internal functions, so the loop is run from the global environment instead
  script_env <- new.env(parent = globalenv())
  script_env$sim_list <- condition_mvn(1, SrvIdx_CV = 0.2, SrvIdx_Corr = 0.4)
  evalq({
    sim_env <- SPoRC::Setup_sim_env(sim_list)
    for(y in 1:sim_env$n_yrs) SPoRC::run_annual_cycle(y, 1, sim_env)
  }, script_env)
  expect_true(all(is.finite(script_env$sim_env$SSB)))
  expect_true(all(is.finite(script_env$sim_env$ObsSrvIdx[1,n_hist + 1:n_proj,1,1,1])))
})

test_that("a covariance is not needed with a cv, and errors are caught", {
  expect_null(condition_mvn(1, NULL, SrvIdx_CV = 0.2, SrvIdx_Corr = 0.4)$srv_idx_mvn[[1]])
  expect_error(condition_mvn(1, NULL), "covariance")
  expect_error(condition_mvn(1, SrvIdx_CV = 0.2), "both be supplied")
  expect_error(condition_mvn(1, SrvIdx_CV = 0.2, SrvIdx_Corr = 1), "less than 1")
  expect_error(condition_mvn(1, SrvIdx_LikeType = 0, SrvIdx_CV = 0.2, SrvIdx_Corr = 0.4), "not mvn")
})

test_that("the em builds its covariance from the standard errors and correlation", {
  om <- selftest_make_om(SrvIdx_LikeType = "mvn", SrvIdx_CV = 0.15, SrvIdx_Corr = 0.3)
  sim_data <- simulation_data_to_SPoRC(sim_env = om, y = selftest_cfg$n_yrs, sim = 1)
  sim_data$UseSrvIdx[1,3,1,1] <- 0 # a year without a survey has no row
  input_list <- selftest_build_input(sim_data, SrvIdx_LikeType = "mvn", SrvIdx_Corr = 0.3)
  idx_se <- 0.15 * sim_data$ObsSrvIdx[1,-3,1,1]
  expect_equal(sqrt(diag(input_list$data$SrvIdx_Cov[[1]])), idx_se)
  corr <- cov2cor(input_list$data$SrvIdx_Cov[[1]])
  expect_equal(range(corr[lower.tri(corr)]), c(0.3, 0.3))
  expect_error(selftest_build_input(sim_data, SrvIdx_LikeType = "lognormal", SrvIdx_Corr = 0.3), "not mvn")
  expect_error(selftest_build_input(sim_data, SrvIdx_LikeType = "mvn", SrvIdx_Corr = 0.3, SrvIdx_Cov = list(diag(2))), "not both")
})

test_that("an em with a correlation recovers SSB and catchability", {
  om <- selftest_make_om(SrvIdx_LikeType = "mvn", SrvIdx_CV = 0.15, SrvIdx_Corr = 0.3)
  sim_data <- simulation_data_to_SPoRC(sim_env = om, y = selftest_cfg$n_yrs, sim = 1)
  out <- selftest_run(selftest_build_input(sim_data, SrvIdx_LikeType = "mvn", SrvIdx_Corr = 0.3), what = c("SSB", "srv_q"), seed = 102)
  expect_lt(abs(out$summ$SSB[["median_RE"]]), 0.025)
  expect_lt(abs(out$summ$srv_q[["median_RE"]]), 0.05)
})

# Fishery index --------------------------------------------------------------

# condition on the dusky fit, with an mvn fishery index in the same years as the survey
condition_mvn_fish <- function(n_sims, fish_cov = list(hist_cov), ...) {
  m <- dusky_rtmb_model
  m$data$FishIdx_LikeType <- 2
  m$data$FishIdx_Cov <- fish_cov
  m$data$UseFishIdx[1,use_yrs,1,1] <- 1
  m$data$fish_idx_type[] <- 1 # biomass, since dusky has no fishery index
  condition_closed_loop_simulations(closed_loop_yrs = n_proj, n_sims = n_sims, m$data, m$parameters, m$mapping,
                                    sd_rep = m$sdrep, rep = m$rep, random = NULL, ...)
}

test_that("the fishery index has the cv, correlation, and standard errors asked for", {
  set.seed(1)
  om <- Simulate_Pop_Static(condition_mvn_fish(60, NULL, FishIdx_CV = 0.2, FishIdx_Corr = 0.6))
  std_errors <- om$ObsFishIdx[1,,1,1,] / om$TrueFishIdx[1,,1,1,] - 1 # year, replicate
  corr <- cor(t(std_errors))
  expect_equal(mean(apply(std_errors, 1, sd)), 0.2, tolerance = 0.1)
  expect_equal(mean(corr[lower.tri(corr)]), 0.6, tolerance = 0.2)

  sim_data <- simulation_data_to_SPoRC(om, n_hist + n_proj, 1)
  expect_equal(sim_data$ObsFishIdx_SE[1,,1,1], 0.2 * sim_data$ObsFishIdx[1,,1,1])
})

test_that("fishery index years in a covariance keep their own sd, and the survey index is left alone", {
  om <- Simulate_Pop_Static(condition_mvn_fish(1, FishIdx_CV = 0.2, FishIdx_Corr = 0.4))
  sim_data <- simulation_data_to_SPoRC(om, n_hist + n_proj, 1)
  proj_yrs <- n_hist + 1:n_proj
  expect_equal(sim_data$ObsFishIdx_SE[1,use_yrs,1,1], hist_sd)
  expect_equal(sim_data$ObsFishIdx_SE[1,proj_yrs,1,1], 0.2 * sim_data$ObsFishIdx[1,proj_yrs,1,1])
  expect_equal(sim_data$ObsSrvIdx_SE[1,,1,1], om$ObsSrvIdx_SE[1,,1,1])
})

test_that("the annual cycle runs from a script with a fishery index cv", {
  script_env <- new.env(parent = globalenv())
  script_env$sim_list <- condition_mvn_fish(1, NULL, FishIdx_CV = 0.2, FishIdx_Corr = 0.4)
  evalq({
    sim_env <- SPoRC::Setup_sim_env(sim_list)
    for(y in 1:sim_env$n_yrs) SPoRC::run_annual_cycle(y, 1, sim_env)
  }, script_env)
  expect_true(all(is.finite(script_env$sim_env$ObsFishIdx[1,n_hist + 1:n_proj,1,1,1])))
})

test_that("fishery index errors are caught, and name the fishery arguments", {
  expect_error(condition_mvn_fish(1, NULL), "covariance")
  expect_error(condition_mvn_fish(1, FishIdx_CV = 0.2), "FishIdx_CV and FishIdx_Corr must both be supplied")
  expect_error(condition_mvn_fish(1, FishIdx_CV = 0.2, FishIdx_Corr = 1), "FishIdx_Corr for fleet 1")
  expect_error(condition_mvn_fish(1, FishIdx_LikeType = 0, FishIdx_CV = 0.2, FishIdx_Corr = 0.4), "not mvn")
})

test_that("the em builds a fishery index covariance from the correlation, and recovers SSB and catchability", {
  om <- selftest_make_om(FishIdx_LikeType = "mvn", FishIdx_CV = 0.15, FishIdx_Corr = 0.3)
  sim_data <- simulation_data_to_SPoRC(sim_env = om, y = selftest_cfg$n_yrs, sim = 1)
  expect_error(selftest_build_input(sim_data, FishIdx_LikeType = "lognormal", FishIdx_Corr = 0.3), "not mvn")
  expect_error(selftest_build_input(sim_data, FishIdx_LikeType = "mvn", FishIdx_Corr = 0.3, FishIdx_Cov = list(diag(2))), "not both")

  input_list <- selftest_build_input(sim_data, FishIdx_LikeType = "mvn", FishIdx_Corr = 0.3)
  fish_cov <- input_list$data$FishIdx_Cov[[1]]
  corr <- cov2cor(fish_cov)
  expect_equal(sqrt(diag(fish_cov)), 0.15 * sim_data$ObsFishIdx[1,,1,1])
  expect_equal(range(corr[lower.tri(corr)]), c(0.3, 0.3))

  out <- selftest_run(input_list, what = c("SSB", "fish_q"), seed = 102)
  expect_lt(abs(out$summ$SSB[["median_RE"]]), 0.025)
  expect_lt(abs(out$summ$fish_q[["median_RE"]]), 0.05)
})
