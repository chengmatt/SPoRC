# Extracted from test-diag_postfit_dusky.R:135

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "SPoRC", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
library(SPoRC)
library(testthat)
data("sgl_rg_dusky_data")
data("dusky_rtmb_model")

# test -------------------------------------------------------------------------
data <- dusky_rtmb_model$data
parameters <- dusky_rtmb_model$parameters
mapping <- dusky_rtmb_model$mapping
test_that("post_optim_sanity_checks runs", {
    optim_checks <- post_optim_sanity_checks(dusky_rtmb_model$sdrep, dusky_rtmb_model$rep)
    expect_type(optim_checks, "logical")
  })
test_that("get_par_est_info runs", {
    par_info <- get_par_est_info(parameters, mapping, dusky_rtmb_model$sdrep)
    expect_type(par_info, "list")
  })
test_that("marg_AIC runs", {
    aic_val <- marg_AIC(dusky_rtmb_model$optim)
    expect_type(aic_val, "double")
  })
test_that("get_optim_param_list runs", {
    optim_param_list <- get_optim_param_list(parameters, mapping, dusky_rtmb_model$sdrep, NULL)
    expect_type(optim_param_list, "list")
  })
test_that("get_idx_fits_plot, theme_sablefish, do_runs_test, get_idx_fits, and get_comp_prop runs", {
    idx_fits <- get_idx_fits_plot(list(data), list(dusky_rtmb_model$rep), 'Dusky Model') + theme_sablefish()
    comp_fits <- get_comp_prop(
      data,
      dusky_rtmb_model$rep,
      age_labels = 1:27,
      len_labels = data$lens,
      year_labels = data$years
    )
    idx_fits_df <- get_idx_fits(data, dusky_rtmb_model$rep, data$years)
    resids <- do_runs_test(idx_fits_df$resid)
    expect_type(idx_fits, "object")
    expect_type(comp_fits, "list")
    expect_type(idx_fits_df, "list")
    expect_type(resids, "list")
  })
test_that("plot_all_basic runs", {
    expect_no_error(
      suppressWarnings(
        plot_all_basic(list(data), list(dusky_rtmb_model$rep),
                       list(dusky_rtmb_model$sdrep),
                       'Dusky', out_path = tempdir())
      )
    )
  })
test_that("do_retrospective, get_retrospective_plot, and truncate_yr runs", {
    retro <- do_retrospective(
      data,
      parameters,
      mapping,
      do_par = FALSE,
      random = NULL,
      n_retro = 1,
      newton_loops = 1,
      return_models = TRUE
    )
    retro_par <- do_retrospective(
      data,
      parameters,
      mapping,
      do_par = FALSE,
      random = NULL,
      n_retro = 1,
      newton_loops = 1,
      n_cores = 1,
      return_models = TRUE
    )
    retro_plot <- get_retrospective_plot(retro$retro_df, 4)
    trunc_retro <- SPoRC:::truncate_yr(0, data, parameters, mapping)

    expect_type(retro, "list")
    expect_type(retro_par, "list")
    expect_type(retro_plot, "list")
    expect_type(trunc_retro, "list")
  })
test_that("Get_Reference_Points runs", {
    rp <- Get_Reference_Points(
      data = data,
      rep = dusky_rtmb_model$rep,
      SPR_x = 0.4,
      what = 'SPR',
      type = 'single_region'
    )
    expect_type(rp, "list")
  })
test_that("do_likelihood_profile runs", {
    lp <- do_likelihood_profile(
      data,
      parameters,
      mapping,
      NULL,
      what = 'ln_global_R0',
      min_val = 1,
      max_val = 3,
      inc = 1
    )
    lp_par  <- do_likelihood_profile(
      data,
      parameters,
      mapping,
      NULL,
      what = 'ln_global_R0',
      min_val = 1,
      max_val = 3,
      inc = 1,
      do_par = TRUE,
      n_cores = 3
    )
    expect_type(lp, "list")
    expect_type(lp_par, "list")

  })
