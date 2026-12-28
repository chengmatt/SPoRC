# Checks dsem_total_effect against dsem::total_effect, against effects worked out by hand, and its
# standard errors against numerical derivatives and a fitted model.

test_that("pulse and press effects match dsem::total_effect", {

  skip_if_not_installed("dsem")

  n_lags <- 6

  for(case_name in names(dsem_test_cases)) {

    case <- dsem_test_cases[[case_name]]
    dsem_model <- read_dsem_arrows(case$arrows, case$variables)
    dsem_beta <- unname(case$values[dsem_model$beta_names])
    ln_dsem_sd <- log(unname(case$values[dsem_model$ln_sd_names]))

    # the same arrows in dsem, built without fitting and given the same values
    y_na <- stats::ts(matrix(0, 12, length(case$variables), dimnames = list(NULL, case$variables)))
    fit <- dsem::dsem(sem = case$arrows,
                      tsdata = y_na,
                      control = dsem::dsem_control(run_model = FALSE, quiet = TRUE, gmrf_parameterization = "full"))
    ram <- dsem::make_dsem_ram(case$arrows, times = 1:12, variables = case$variables, quiet = TRUE)
    fit$internal$parhat <- fit$obj$env$parList()
    fit$internal$parhat$beta_z <- unname(case$values[unique(stats::na.omit(ifelse(ram$model$parameter > 0, ram$model$name, NA)))])
    if(!is.null(fit$internal$parhat$beta)) fit$internal$parhat$beta <- fit$internal$parhat$beta_z

    for(type in c("pulse", "press")) {

      ours <- get_dsem_total_effect(dsem_beta = dsem_beta, ln_dsem_sd = ln_dsem_sd, dsem_model = dsem_model, n_lags = n_lags, type = type)
      theirs <- dsem::total_effect(fit, n_lags = n_lags, type = type)

      expect_equal(ours$lag, theirs$lag, label = paste(case_name, type, "lag"))
      expect_equal(ours$to, as.character(theirs$to), label = paste(case_name, type, "to"))
      expect_equal(ours$from, as.character(theirs$from), label = paste(case_name, type, "from"))
      expect_equal(ours$total_effect, theirs$total_effect, tolerance = 1e-12, label = paste(case_name, type, "total"))
      expect_equal(ours$direct_effect, theirs$direct_effect, tolerance = 1e-12, label = paste(case_name, type, "direct"))

    } # end type loop
  } # end case_name loop

})

test_that("an indirect path and an autoregressive path give the effects worked out by hand", {

  # x reaches rec a year late through y, and rec keeps half of itself each year
  dsem_model <- read_dsem_arrows(c("x -> y, 1, b_xy", "y -> rec, 1, b_yr", "rec -> rec, 1, rho"), c("x", "y", "rec"))
  values <- c(b_xy = 0.8, b_yr = 0.5, rho = 0.5)
  dsem_beta <- unname(values[dsem_model$beta_names])

  pulse <- get_dsem_total_effect(dsem_beta = dsem_beta, ln_dsem_sd = rep(0, 3), dsem_model = dsem_model, n_lags = 5, type = "pulse")
  x_to_rec <- pulse[pulse$from == "x" & pulse$to == "rec", ]
  expect_equal(x_to_rec$total_effect, c(0, 0, 0.4, 0.2, 0.1)) # nothing until lag 2, then halving
  expect_equal(x_to_rec$direct_effect, rep(0, 5)) # no arrow from x to rec
  expect_true(all(is.na(pulse$total_effect_se))) # no covariance given

  press <- get_dsem_total_effect(dsem_beta = dsem_beta, ln_dsem_sd = rep(0, 3), dsem_model = dsem_model, n_lags = 80, type = "press")
  long_term <- press$total_effect[press$from == "x" & press$to == "rec" & press$lag == 79]
  expect_equal(long_term, 0.8 * 0.5 / (1 - 0.5), tolerance = 1e-10)

})

test_that("standard errors match numerical derivatives, with a loop, a shared and a fixed arrow", {

  dsem_model <- read_dsem_arrows(c("a -> b, 0, p1", "b -> a, 0, p2", "a -> a, 1, r", "b -> b, 1, r", "a -> b, 2, NA, 0.3"), c("a", "b"))
  values <- c(p1 = 0.5, p2 = -0.3, r = 0.4)
  dsem_beta <- unname(values[dsem_model$beta_names])
  root_cov <- matrix(c(0.10, 0.02, -0.01, 0, 0.08, 0.03, 0, 0, 0.05), 3, 3)
  beta_cov <- root_cov %*% t(root_cov)

  for(type in c("pulse", "press")) {

    ours <- get_dsem_total_effect(dsem_beta = dsem_beta, ln_dsem_sd = rep(0, 2), dsem_model = dsem_model, n_lags = 6, type = type, beta_cov = beta_cov)

    # central differences, one coefficient at a time
    step <- 1e-5
    deriv_mat <- matrix(0, nrow(ours), length(dsem_beta))
    for(b in seq_along(dsem_beta)) {
      beta_up <- beta_down <- dsem_beta
      beta_up[b] <- beta_up[b] + step
      beta_down[b] <- beta_down[b] - step
      up <- get_dsem_total_effect(dsem_beta = beta_up, ln_dsem_sd = rep(0, 2), dsem_model = dsem_model, n_lags = 6, type = type)
      down <- get_dsem_total_effect(dsem_beta = beta_down, ln_dsem_sd = rep(0, 2), dsem_model = dsem_model, n_lags = 6, type = type)
      deriv_mat[,b] <- (up$total_effect - down$total_effect) / (2 * step)
    } # end b loop

    expect_equal(ours$total_effect_se, sqrt(diag(deriv_mat %*% beta_cov %*% t(deriv_mat))), tolerance = 1e-7, label = type)

  } # end type loop

})

test_that("a fitted model gives its own path and standard error back at lag zero", {

  input_list <- suppressMessages(sweep_input())
  years <- input_list$data$years
  set.seed(5)
  cov_df <- data.frame(year = years, env = as.vector(scale(stats::rnorm(length(years)))))
  rec_series <- dsem_series(input_list, "rec", region = 2)
  dsem_list <- suppressMessages(Setup_Mod_DSEM(input_list = input_list,
                                               dsem_arrows = c(sprintf("env -> %s, 0, b_env, 0.3", rec_series), sprintf("%s <-> %s, 0, NA, 0.5", rec_series, rec_series)),
                                               dsem_data = cov_df,
                                               dsem_processes = "rec"))
  fit <- fit_model(dsem_list$data, dsem_list$par, dsem_list$map, random = NULL, do_optim = FALSE, silent = TRUE)
  fit$fn(fit$par) # sets last.par.best

  # a made up covariance, so the test does not wait on a fit
  n_fixed <- length(fit$par)
  sd_rep <- list(cov.fixed = diag(seq_len(n_fixed) / 100, n_fixed))
  rownames(sd_rep$cov.fixed) <- names(fit$par)
  beta_row <- which(names(fit$par) == "dsem_beta")
  expect_length(beta_row, 1)

  effects <- dsem_total_effect(x = fit, n_lags = 3, type = "pulse", sd_rep = sd_rep)
  env_to_rec <- effects[effects$from == "env" & effects$to == rec_series, ]
  expect_equal(env_to_rec$total_effect, c(0.3, 0, 0))
  expect_equal(env_to_rec$total_effect_se, c(sqrt(beta_row / 100), 0, 0))

  expect_error(dsem_total_effect(x = fit, n_lags = 0), "whole number")
  expect_error(dsem_total_effect(x = fit, type = "step"), "pulse")
  expect_error(dsem_total_effect(x = list()), "fitted with a dsem")

})

test_that("a path that changes by year and a negative lag are refused", {

  moderated <- read_dsem_arrows(c("env -> rec, 0, slope", "slope -> slope, 1, NA, 1"), c("env", "slope", "rec"))
  expect_error(get_dsem_total_effect(dsem_beta = numeric(0), ln_dsem_sd = rep(0, 3), dsem_model = moderated, n_lags = 3, type = "pulse"), "changes by year")

  lead <- read_dsem_arrows("a -> b, -1, p", c("a", "b"))
  expect_error(get_dsem_total_effect(dsem_beta = 0.5, ln_dsem_sd = rep(0, 2), dsem_model = lead, n_lags = 3, type = "pulse"), "negative lag")

})
