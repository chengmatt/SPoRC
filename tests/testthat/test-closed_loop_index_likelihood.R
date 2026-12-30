# Closed-loop conditioning draws each index under the likelihood the assessment fit it with.
#
# A normal or multivariate normal index reports its error on the arithmetic scale, so drawing it as lognormal
# reads an sd in index units as a log scale sd. Here, one index is switched to each likelihood by hand.

data("dusky_rtmb_model")

n_hist <- length(dusky_rtmb_model$data$years)
n_proj <- 4
use_yrs <- which(dusky_rtmb_model$data$UseSrvIdx[1,,1,1] == 1) # years in the covariance
n_obs <- length(use_yrs)
idx_sd <- 0.1 * mean(dusky_rtmb_model$data$ObsSrvIdx[1,use_yrs,1,1]) # arithmetic scale

# constant sd and correlation
make_cov <- function(n, corr = 0.5) idx_sd^2 * (corr + (1 - corr) * diag(n))

# condition on the dusky fit, with its survey index switched to a given likelihood
condition_idx_like <- function(like_type, cov_list = NULL, n_sims = 15, ...) {
  m <- dusky_rtmb_model
  m$data$SrvIdx_LikeType <- like_type
  m$data$SrvIdx_Cov <- cov_list
  m$data$ObsSrvIdx_SE[] <- idx_sd
  m$data$Wt_SrvIdx[] <- 1 # a weight rescales the standard error
  condition_closed_loop_simulations(closed_loop_yrs = n_proj, n_sims = n_sims, m$data, m$parameters, m$mapping,
                                    sd_rep = m$sdrep, rep = m$rep, random = NULL, ...)
}

# year by simulation index errors
idx_errors <- function(sim_list) {
  set.seed(1)
  om <- Simulate_Pop_Static(sim_list)
  return(om$ObsSrvIdx[1,,1,1,] - om$TrueSrvIdx[1,,1,1,])
}


test_that("a normal index is drawn on the arithmetic scale in every year", {
  sim_list <- condition_idx_like(1)
  errors <- idx_errors(sim_list)
  expect_equal(as.numeric(sim_list$SrvIdx_LikeType), 1)
  expect_equal(sd(errors[use_yrs,]), idx_sd, tolerance = 0.2)
  expect_equal(sd(errors[n_hist + 1:n_proj,]), idx_sd, tolerance = 0.35)
})

test_that("an mvn index keeps the fit's covariance, and its mean sd and loading in the projection years", {
  cov_mat <- make_cov(n_obs)
  sim_list <- condition_idx_like(2, list(cov_mat))
  mvn <- sim_list$srv_idx_mvn[[1]]
  expect_equal(mvn$chol_lower %*% t(mvn$chol_lower), cov_mat)
  expect_equal(mvn$row[1,use_yrs,1], 1:n_obs)
  expect_equal(mvn$d_mean, idx_sd)

  # arithmetic scale errors in both periods
  errors <- idx_errors(sim_list)
  expect_true(all(is.finite(errors[c(use_yrs, n_hist + 1:n_proj),])))
  expect_lt(max(abs(errors[c(use_yrs, n_hist + 1:n_proj),])), 6 * idx_sd)
})

test_that("a covariance supplied over the projection years covers them", {
  use_ext <- array(0, dim = c(1, n_hist + n_proj, 1, 1)) # region, year, season, fleet
  use_ext[1,c(use_yrs, n_hist + 1:n_proj),1,1] <- 1
  cov_ext <- make_cov(n_obs + n_proj)
  sim_list <- condition_idx_like(2, list(make_cov(n_obs)), n_sims = 1, SrvIdx_Cov = list(cov_ext), UseSrvIdx = use_ext)
  mvn <- sim_list$srv_idx_mvn[[1]]
  expect_equal(mvn$chol_lower %*% t(mvn$chol_lower), cov_ext)
  expect_equal(mvn$row[1,n_hist + 1:n_proj,1], n_obs + 1:n_proj)
})

test_that("a fit without a stored index likelihood is still drawn as lognormal", {
  expect_equal(as.numeric(condition_idx_like(NULL, n_sims = 1)$SrvIdx_LikeType), 0)
})
