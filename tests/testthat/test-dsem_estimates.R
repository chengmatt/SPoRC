# Checks dsem_estimates, where each arrow should get its own estimate and standard error, and a list of
# fits, such as the peels of a retrospective, should stack into one table.

data("dusky_rtmb_model")

test_that("each arrow gets its own estimate and standard error, for one fit and for retrospective peels", {

  base <- list(data = dusky_rtmb_model$data, par = dusky_rtmb_model$parameters, map = dusky_rtmb_model$mapping, verbose = FALSE, store_config = FALSE)
  rec_list <- suppressMessages(Setup_Mod_Rec(input_list = base,
                                             do_rec_bias_ramp = 0,
                                             sigmaR_switch = 1,
                                             ln_sigmaR = array(-0.1068576, dim = c(2, base$data$n_pop, base$data$n_regions)),
                                             rec_model = "mean_rec",
                                             init_age_strc = 1,
                                             ln_global_R0 = log(2.7),
                                             t_spawn = base$data$t_spawn,
                                             RecDevs_model = "dsem"))
  set.seed(3)
  cov_df <- data.frame(year = base$data$years, env = as.vector(scale(stats::rnorm(length(base$data$years)))))
  dsem_list <- suppressMessages(Setup_Mod_DSEM(input_list = rec_list,
                                               dsem_arrows = c("env -> rec, 0, b_env, 0.1", "env -> env, 1, NA, 0.2", "env <-> env, 0, sd_env, 1", "rec <-> rec, 0, NA, 0.9"),
                                               dsem_data = cov_df))
  retro <- suppressMessages(do_retrospective(n_retro = 1,
                                             data = dsem_list$data,
                                             parameters = dsem_list$par,
                                             mapping = dsem_list$map,
                                             random = NULL,
                                             do_par = FALSE,
                                             n_cores = 1,
                                             newton_loops = 1,
                                             do_sdrep = TRUE,
                                             return_models = TRUE))

  full_fit <- retro$retro_models$peel_0
  one <- dsem_estimates(full_fit)
  fixed <- summary(full_fit$sd_rep, "fixed")

  expect_equal(one$arrow, c("env -> rec", "env -> env", "env <-> env", "rec <-> rec"))
  expect_equal(one$name, c("b_env", NA, "sd_env", NA))
  expect_equal(one$estimate, unname(c(fixed["dsem_beta","Estimate"], 0.2, exp(fixed["ln_dsem_sd","Estimate"]), 0.9)))
  expect_equal(one$se, unname(c(fixed["dsem_beta","Std. Error"], NA, exp(fixed["ln_dsem_sd","Estimate"]) * fixed["ln_dsem_sd","Std. Error"], NA)))
  expect_equal(one$z_value, c(one$estimate[1] / one$se[1], NA, NA, NA)) # no test for an sd or a fixed arrow

  # peels stack, and each peel has its own estimate
  peels <- dsem_estimates(retro$retro_models)
  expect_equal(unique(peels$model), c("peel_0", "peel_1"))
  expect_equal(peels$estimate[peels$model == "peel_0"], one$estimate)
  expect_false(isTRUE(all.equal(peels$estimate[1], peels$estimate[5])))
  expect_true(all(is.finite(peels$se[peels$name %in% c("b_env", "sd_env")])))

  # the total effect at lag zero is the path itself, standard error included
  effects <- dsem_total_effect(x = full_fit, n_lags = 1)
  env_to_rec <- effects[effects$from == "env" & effects$to == "rec", ]
  expect_equal(c(env_to_rec$total_effect, env_to_rec$total_effect_se), c(one$estimate[1], one$se[1]))

  expect_error(dsem_estimates(dusky_rtmb_model), "fitted with a dsem")

})
