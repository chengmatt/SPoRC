# Checks that OSA residuals have the right statistical properties, i.e. a large outlier in an index comes
# back at its full size, and compositions with random effects match numerical integration and are standard normal.
# Also checks that lognormal and normal index fleets in one model each get their own exact residuals.

library(SPoRC)
library(testthat)

test_that("an outlier in an index is not cut off", {

  skip_on_cran()

  # the CAAL self test's operating model, with one survey year well above the rest
  om <- suppressMessages(caal_make_om(seed = 77))
  sim_data <- suppressMessages(simulation_data_to_SPoRC(sim_env = om, y = caal_cfg$n_yrs, sim = 1))
  input <- caal_build_input(sim_data, use_caal = FALSE)
  input$data$ObsSrvIdx[1, 15, 1, 1] <- input$data$ObsSrvIdx[1, 15, 1, 1] * exp(0.7)

  # without random effects a residual is the log difference over its standard error
  fit <- suppressWarnings(fit_model(input$data, input$par, input$map, random = NULL, silent = TRUE))
  resid <- suppressWarnings(get_osa(model = fit, data = fit$data, index_source = "SrvIdx"))$res$resid
  exact <- (log(as.vector(input$data$ObsSrvIdx)) - log(as.vector(fit$rep$PredSrvIdx))) / as.vector(input$data$ObsSrvIdx_SE)
  expect_gt(exact[15], 6)
  expect_equal(resid, exact, tolerance = 1e-4) # oneStepGeneric gives 3.7 for the outlier

  # with random recruitment deviations, against a method that finds the mean and sd another way
  fit_re <- suppressWarnings(fit_model(input$data, input$par, input$map, random = "ln_RecDevs", silent = TRUE))
  resid_re <- suppressWarnings(get_osa(model = fit_re, data = fit_re$data, index_source = "SrvIdx"))$res$resid
  gaussian_re <- suppressWarnings(get_osa(model = fit_re, data = fit_re$data, index_source = "SrvIdx",
                                          osa_method = "oneStepGaussian"))$res$resid
  expect_gt(resid_re[15], 6)
  expect_equal(resid_re, gaussian_re, tolerance = 1e-2)

})

test_that("compositions with random effects match numerical integration and are standard normal", {

  skip_on_cran()

  n_bins <- 6
  n_fish <- 20
  theta <- 0.7
  sigma_u <- 0.5
  mean_props <- c(0.30, 0.25, 0.18, 0.12, 0.09, 0.06)
  bin_effect <- c(1, 0.6, 0.2, -0.2, -0.6, -1)

  # the random effect moves fish from the last bins to the first
  get_props <- function(u) {
    props <- mean_props * exp(u * bin_effect)
    props / sum(props)
  }

  draw_comp <- function(props, like) {
    if(like == "dirichlet_multinomial") {
      gammas <- stats::rgamma(n_bins, props * theta * n_fish)
      props <- gammas / sum(gammas)
    }
    as.numeric(stats::rmultinom(1, n_fish, props))
  }

  # residuals at the true parameters, with the random effect independent by year or a random walk
  get_residuals <- function(comps, like, random_walk, seed) {
    n_yrs <- ncol(comps)
    dat <- list(obs = as.vector(comps))
    f <- function(par) {
      RTMB::getAll(dat, par)
      obs <- RTMB::OBS(obs)
      devs <- if(random_walk) c(u[1], u[-1] - u[-n_yrs]) else u
      nll <- -sum(RTMB::dnorm(devs, 0, sigma_u, log = TRUE))
      for(y in 1:n_yrs) {
        obs_y <- obs[(y - 1) * n_bins + 1:n_bins]
        props <- get_props(u[y])
        if(like == "multinomial") nll <- nll - dmultinom_osa(obs_y, props)
        if(like == "dirichlet_multinomial") nll <- nll - ddirmult_osa(obs_y, props * theta * n_fish)
      } # end y loop
      nll
    }
    obj <- RTMB::MakeADFun(f, list(u = rep(0, n_yrs)), random = "u", silent = TRUE)
    RTMB::oneStepPredict(obj, observation.name = "obs", method = "oneStepGeneric", discrete = TRUE,
                         discreteSupport = 0:n_fish, subset = which(rep(1:n_bins, n_yrs) != n_bins),
                         seed = seed, trace = FALSE)
  }

  # probability of each count in a bin given the earlier bins, with the random effect summed over a fine grid
  u_grid <- seq(-4, 4, length.out = 801)
  grid_props <- sapply(u_grid, get_props)
  exact_cdf <- function(comp, like) {
    weights <- stats::dnorm(u_grid, 0, sigma_u)
    weights <- weights / sum(weights)
    fish_left <- n_fish
    cdf <- rep(1, n_bins - 1)
    for(a in 1:(n_bins - 1)) {
      if(fish_left == 0) break
      count_probs <- matrix(0, fish_left + 1, length(u_grid))
      for(g in seq_along(u_grid)) {
        this_bin <- grid_props[a, g]
        later_bins <- sum(grid_props[(a + 1):n_bins, g])
        if(like == "multinomial") {
          count_probs[, g] <- stats::dbinom(0:fish_left, fish_left, this_bin / (this_bin + later_bins))
        } else {
          shape1 <- this_bin * theta * n_fish
          shape2 <- later_bins * theta * n_fish
          count_probs[, g] <- exp(lchoose(fish_left, 0:fish_left) + lbeta(0:fish_left + shape1, fish_left:0 + shape2) -
                                    lbeta(shape1, shape2))
        }
      } # end g loop
      cdf[a] <- sum((count_probs %*% weights)[1:(comp[a] + 1)])
      weights <- weights * count_probs[comp[a] + 1, ]
      weights <- weights / sum(weights)
      fish_left <- fish_left - comp[a]
    } # end a loop
    cdf
  }

  for(like in c("multinomial", "dirichlet_multinomial")) {

    # the Laplace approximation is close to exact here
    set.seed(11)
    comps <- sapply(stats::rnorm(6, 0, sigma_u), function(u) draw_comp(get_props(u), like))
    osa <- get_residuals(comps, like, random_walk = FALSE, seed = 5)
    expect_equal(osa$Fx, as.vector(apply(comps, 2, exact_cdf, like = like)), tolerance = 5e-3, label = like)

    # a new random walk and new data in each replicate, 400 residuals in all
    resid <- numeric(0)
    for(rep_i in 1:8) {
      set.seed(1000 + rep_i)
      u_true <- cumsum(stats::rnorm(10, 0, sigma_u))
      comps <- sapply(u_true, function(u) draw_comp(get_props(u), like))
      resid <- c(resid, get_residuals(comps, like, random_walk = TRUE, seed = 7000 + rep_i)$residual)
    } # end rep_i loop
    expect_true(all(is.finite(resid)), label = like)
    expect_lt(abs(mean(resid)), 0.15, label = paste(like, "mean"))
    expect_lt(abs(stats::sd(resid) - 1), 0.12, label = paste(like, "sd"))
    expect_gt(stats::ks.test(resid, "pnorm")$p.value, 0.01, label = paste(like, "normality"))

  } # end like loop

})

test_that("lognormal and normal index fleets each get their own exact residuals", {

  skip_on_cran()

  # two surveys kept to the years they share, so a mix up between fleets would not change the number of rows
  data("sgl_rg_bsai_pop_data", package = "SPoRC", envir = environment())
  input <- seed_bsai_pop_mle(build_bsai_pop_input(sgl_rg_bsai_pop_data), sgl_rg_bsai_pop_data)
  use_dim <- dim(input$data$UseSrvIdx)
  both_yrs <- which(input$data$UseSrvIdx[1, , 1, 1] == 1 & input$data$UseSrvIdx[1, , 1, 2] == 1)
  input$data$UseSrvIdx[] <- 0
  input$data$UseSrvIdx[1, both_yrs, 1, 1:2] <- 1

  # a normal's standard error is on the scale of the index, and a multivariate normal's is in its covariance
  make_data <- function(like_type) {
    data <- input$data
    data$SrvIdx_LikeType <- like_type
    data$SrvIdx_Cov <- vector("list", 2)
    for(f in which(like_type != 0)) {
      data$ObsSrvIdx_SE[, , , f] <- data$ObsSrvIdx_SE[, , , f] * data$ObsSrvIdx[, , , f]
      if(like_type[f] == 2) data$SrvIdx_Cov[[f]] <- diag(data$ObsSrvIdx_SE[1, both_yrs, 1, f]^2)
    } # end f loop
    data
  }

  fit <- function(data) suppressWarnings(fit_model(data, input$par, input$map, do_optim = FALSE, silent = TRUE))

  # without random effects a residual is the difference from the prediction over its standard error
  get_exact <- function(model, data, f, normal) {
    obs <- data$ObsSrvIdx[1, both_yrs, 1, f]
    pred <- array(model$rep$PredSrvIdx, dim = use_dim)[1, both_yrs, 1, f]
    se <- data$ObsSrvIdx_SE[1, both_yrs, 1, f]
    if(normal) (obs - pred) / se else (log(obs) - log(pred)) / se
  }

  # every mix of lognormal and normal
  for(like_type in list(c(0, 0), c(1, 0), c(0, 1), c(1, 1))) {
    data <- make_data(like_type)
    model <- fit(data)
    expect_no_warning(res <- get_osa(model = model, data = model$data, index_source = "SrvIdx")$res)
    expect_equal(res$fleet, rep(c("1", "2"), each = length(both_yrs)))
    expect_equal(res$year, rep(data$years[both_yrs], 2))
    for(f in 1:2) {
      expect_equal(res$resid[res$fleet == f], get_exact(model, data, f, normal = like_type[f] == 1), tolerance = 1e-6)
    } # end f loop
  } # end like_type loop

  # a multivariate normal fleet has none, so it is left out and the other keeps its own
  data <- make_data(c(2, 1))
  model <- fit(data)
  expect_warning(res <- get_osa(model = model, data = model$data, index_source = "SrvIdx")$res,
                 "Leaving out fleet\\(s\\) 1\\.")
  expect_equal(res$fleet, rep("2", length(both_yrs)))
  expect_equal(res$resid, get_exact(model, data, 2, normal = TRUE), tolerance = 1e-6)

  data <- make_data(c(2, 2))
  model <- fit(data)
  expect_warning(none <- get_osa(model = model, data = model$data, index_source = "SrvIdx"), "returning NULL")
  expect_null(none)

  # population-specific indices, where a multivariate normal fleet is fit as a lognormal
  data <- make_data(c(1, 0))
  data$SrvIdx_LikeType[2] <- 2
  data$UseSrvIdx_pop <- array(data$UseSrvIdx, dim = c(1, use_dim))
  data$ObsSrvIdx_pop <- array(data$ObsSrvIdx, dim = c(1, use_dim))
  data$ObsSrvIdx_pop_SE <- array(data$ObsSrvIdx_SE, dim = c(1, use_dim))
  data$UseSrvIdx[] <- 0
  model <- fit(data)
  res <- get_osa(model = model, data = model$data, index_source = "SrvIdx", pop = TRUE)$res
  expect_equal(res$fleet, rep(c("1", "2"), each = length(both_yrs)))
  expect_equal(res$resid, c(get_exact(model, data, 1, normal = TRUE), get_exact(model, data, 2, normal = FALSE)), tolerance = 1e-6)

})
