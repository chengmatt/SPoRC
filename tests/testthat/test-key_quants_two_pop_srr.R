# get_key_quants projects a model with two populations, and under a stock-recruit curve. The two populations
# give the in-model projection's catch advice and spawning biomass (1e-6); the Beverton-Holt and Ricker cases
# give what Do_Population_Projection gives on the same inputs, and differ from mean recruitment.

library(SPoRC)
library(testthat)

n_proj_yrs <- 4

test_that("two populations give the in-model projection's catch advice and spawning biomass", {

  il <- suppressWarnings(suppressMessages(sweep_input(dims = list(n_pop = 2, natal_region = c(1, 2), n_regions = 2,
                                                                  n_sexes = 1, n_fish_fleets = 1),
                                                      rec = list(rec_dd = "local")))) # several populations need local density dependence
  n_regions <- il$data$n_regions
  obj0 <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))
  sex_ratio_f <- array(0.5, dim = c(2, n_regions))
  rp <- Get_Reference_Points(data = obj0$data, rep = obj0$rep, SPR_x = 0.4, t_spawn = obj0$data$t_spawn, sex_ratio_f = sex_ratio_f,
                             type = "multi_region", what = "independent_SPR")

  # the same projection inside the model, fishing at the reference point every year
  ip <- Setup_Mod_Projection(il, n_proj_yrs = n_proj_yrs, f_opt = "input",
                             f_input = array(as.numeric(rp$f_ref_pt), dim = c(n_regions, n_proj_yrs)), rec_opt = "mean")
  obj <- suppressWarnings(suppressMessages(fit_model(ip$data, ip$par, ip$map, do_optim = FALSE, silent = TRUE)))

  refpt_opt <- list(SPR_x = 0.4, sex_ratio_f = sex_ratio_f, calc_rec_st_yr = 1, rec_age = 1, type = "multi_region", what = "independent_SPR")
  proj_opt <- list(n_proj_yrs = n_proj_yrs, n_avg_yrs = 1, HCR_function = hcr_threshold, recruitment_opt = "mean_rec", fmort_opt = "Input")
  kq <- suppressWarnings(suppressMessages(get_key_quants(data = list(obj$data), rep = list(obj$rep), reference_points_opt = refpt_opt,
                                                         proj_model_opt = proj_opt, model_names = "two_pop")))[[1]]

  expect_equal(sum(kq$Catch_Advice), sum(obj$rep$proj_Catch[,,2,,]), tolerance = 1e-6)
  expect_equal(sum(kq$Terminal_SSB), sum(obj$rep$proj_SSB[,,1]), tolerance = 1e-6)

})

test_that("Beverton-Holt and Ricker projections give Do_Population_Projection's catch advice", {

  advice <- list()
  for(rec_model in c("bh_rec", "ricker_rec")) {

    il <- suppressWarnings(suppressMessages(sweep_input(dims = list(n_regions = 1, n_sexes = 1, n_fish_fleets = 1),
                                                        rec = list(rec_model = rec_model, h_spec = "fix"))))
    obj <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))
    t_spawn <- obj$data$t_spawn
    sex_ratio_f <- array(0.5, dim = c(1, 1))
    rp <- Get_Reference_Points(data = obj$data, rep = obj$rep, SPR_x = 0.4, t_spawn = t_spawn, sex_ratio_f = sex_ratio_f,
                               type = "single_region", what = "SPR")

    refpt_opt <- list(SPR_x = 0.4, sex_ratio_f = sex_ratio_f, calc_rec_st_yr = 1, rec_age = 1, type = "single_region", what = "SPR")
    for(recruitment_opt in c(rec_model, "mean_rec")) {
      proj_opt <- list(n_proj_yrs = n_proj_yrs, n_avg_yrs = 1, HCR_function = hcr_threshold, recruitment_opt = recruitment_opt, fmort_opt = "Input")
      kq <- suppressWarnings(suppressMessages(get_key_quants(data = list(obj$data), rep = list(obj$rep), reference_points_opt = refpt_opt,
                                                             proj_model_opt = proj_opt, model_names = rec_model)))[[1]]
      advice[[paste(rec_model, recruitment_opt)]] <- kq$Catch_Advice
    } # end recruitment_opt loop

    # the same projection run directly, from the stock-recruit inputs the archived builder makes
    inputs <- build_projection_inputs(data = obj$data, rep = obj$rep, refpts = rp, n_proj_yrs = n_proj_yrs, n_avg_yrs = 1,
                                      t_spawn = t_spawn, recruitment_opt = rec_model)
    out <- do.call(Do_Population_Projection, c(inputs, list(HCR_function = hcr_threshold, fmort_opt = "Input")))
    expect_equal(advice[[paste(rec_model, rec_model)]], sum(out$proj_Catch[,,2,,]), tolerance = 1e-6, label = rec_model)

    # the curve reached the projection
    expect_false(isTRUE(all.equal(advice[[paste(rec_model, rec_model)]], advice[[paste(rec_model, "mean_rec")]], tolerance = 1e-4)),
                 label = rec_model)

  } # end rec_model loop

})
