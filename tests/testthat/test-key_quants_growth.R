# get_key_quants gives the reference points and catch advice of the projection inside the model (1e-6) when growth gives the
# weights and the keys that selectivity by length goes through. Growth is by curve or followed by cohort, recruitment at its
# mean or along a curve, and the demographics are propagated or averaged over one or two years.

library(SPoRC)
library(testthat)

n_proj_yrs <- 4
region_catch <- function(rep) apply(rep$proj_Catch[,,2,,,drop = FALSE], 2, sum) # the first year past the fit

# growth and selectivity by length change every year, in the fit and past it
growth_input <- function(growth_tv_type, rec_model) {
  input_list <- suppressWarnings(suppressMessages(ret_len_input(
    rec = list(rec_model = rec_model, rec_dd = if(rec_model == "mean_rec") NULL else "local", h_spec = if(rec_model == "mean_rec") NULL else "fix"),
    biol = list(growth_tv_model = c(L1 = "iid", L2 = "iid", K = "iid"), growth_tv_type = growth_tv_type),
    fishsel = list(
      cont_tv_fish_sel = c("iid_Fleet_1", "iid_Fleet_2"),
      use_fixed_fish_sel = c(0, 0),
      fish_fixed_sel_pars_spec = c("est_all", "est_all"),
      fishsel_pe_pars_spec = c("fix", "fix"),
      fish_sel_devs_spec = c("est_all", "est_all")
    ),
    n_proj_yrs_devs = n_proj_yrs - 1
  )))
  input_list$par$fish_fixed_sel_pars[,1,,,] <- log(30) # length at 50% selection, and the slope
  input_list$par$fish_fixed_sel_pars[,2,,,] <- log(0.15)
  set.seed(3)
  input_list$par$ln_growth_devs[] <- stats::rnorm(n = length(input_list$par$ln_growth_devs), mean = 0, sd = 0.15)
  input_list$par$ln_fishsel_devs[] <- stats::rnorm(n = length(input_list$par$ln_fishsel_devs), mean = 0, sd = 0.15)
  return(input_list)
}

test_that("the table's catch advice is the projection's inside the model, however growth is taken", {

  cases <- list(
    list(growth_tv_type = "curve", option = "propagate", n_avg_yrs = 1),
    list(growth_tv_type = "curve", option = "average", n_avg_yrs = 2),
    list(growth_tv_type = "cohort", option = "propagate", n_avg_yrs = 1),
    list(growth_tv_type = "cohort", option = "average", n_avg_yrs = 2)
  )
  for(rec_model in c("mean_rec", "bh_rec")) {

    advice <- list()
    what <- if(rec_model == "mean_rec") "global_SPR" else "local_MSY"
    for(case in cases) {

      name <- paste(rec_model, case$growth_tv_type, case$option)
      input_list <- growth_input(growth_tv_type = case$growth_tv_type, rec_model = rec_model)
      projected <- suppressMessages(Setup_Mod_Projection(
        input_list = input_list,
        n_proj_yrs = n_proj_yrs,
        f_opt = "refpt",
        refpt_type = "multi_region",
        refpt_what = what,
        SPR_x = 0.4,
        hcr_function = hcr_threshold,
        n_avg_yrs = case$n_avg_yrs,
        rec_opt = "mean",
        sel_opt = case$option,
        growth_opt = case$option
      ))
      model <- suppressWarnings(suppressMessages(evaluate_input(projected)))

      key_quants <- suppressMessages(get_key_quants(
        data = list(model$data),
        rep = list(model$rep),
        pars = list(projected$par),
        reference_points_opt = list(SPR_x = 0.4, sex_ratio_f = array(0.5, dim = c(1, 2)), calc_rec_st_yr = 1, rec_age = 1, type = "multi_region", what = what),
        proj_model_opt = list(
          n_proj_yrs = n_proj_yrs,
          n_avg_yrs = case$n_avg_yrs,
          HCR_function = hcr_threshold,
          recruitment_opt = rec_model,
          fmort_opt = "HCR",
          sel_opt = case$option,
          growth_opt = case$option
        ),
        model_names = name
      ))[[1]]

      expect_equal(key_quants$F_Ref_Pt, as.numeric(model$rep$proj_f_ref_pt), tolerance = 1e-4, info = name) # rounded in the table
      expect_equal(key_quants$Catch_Advice, region_catch(model$rep), tolerance = 1e-6, info = name)
      advice[[name]] <- key_quants$Catch_Advice

    } # end case loop

    # the four differ, so taking growth another way would show
    advice <- do.call(rbind, advice)
    expect_gt(min(stats::dist(advice[,1] / mean(advice[,1]))), 1e-3)

  } # end rec_model loop

  # growth by cohort is projected from the fit's parameters
  model$data$proj_n_yrs <- 0
  expect_error(suppressMessages(get_key_quants(
    data = list(model$data),
    rep = list(model$rep),
    reference_points_opt = list(SPR_x = 0.4, sex_ratio_f = array(0.5, dim = c(1, 2)), calc_rec_st_yr = 1, rec_age = 1, type = "multi_region", what = "global_SPR"),
    proj_model_opt = list(n_proj_yrs = n_proj_yrs, n_avg_yrs = 1, HCR_function = hcr_threshold, recruitment_opt = "mean_rec", fmort_opt = "HCR", growth_opt = "propagate"),
    model_names = "cohort"
  )), "give pars")

})
