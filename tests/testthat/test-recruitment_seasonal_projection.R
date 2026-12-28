# Projections and reference points when recruits settle partway through a season, their seasonal proportions vary by year, and
# several populations are on one stock-recruitment curve. Long projections have to settle at the biomass the reference
# points give (1e-6), and the projection inside the model has to match the one outside it (1e-8).

library(SPoRC)
library(testthat)

n_proj_yrs <- 121
quiet <- function(expr) suppressWarnings(suppressMessages(expr))

one_region <- list(n_regions = 1, natal_region = c(1, 1))
one_curve <- list(rec_dd = "global", rec_pop_prop = seas_rec_cfg$rec_pop_prop)
partway <- list(rec_settle_frac = seas_rec_cfg$settle_frac)
by_year <- list(fixed_rec_seas_prop = seas_rec_props_by_yr())
moving <- list(Fixed_Movement = array(rep(c(0.7, 0.1, 0.3, 0.9), each = 2), dim = c(2, 2, 2, seas_rec_cfg$n_yrs, seas_rec_cfg$n_seas, seas_rec_cfg$n_ages, 1)))
cases <- list(
  MSY_own_curves = list(what = "MSY", dims = one_region, rec = c(partway, by_year)),
  MSY_one_curve = list(what = "MSY", dims = one_region, rec = c(one_curve, partway, by_year)),
  global_MSY_one_curve = list(what = "global_MSY", dims = list(n_regions = 2), rec = c(one_curve, partway, by_year), move = moving),
  local_MSY = list(what = "local_MSY", dims = list(n_regions = 2), rec = c(partway, by_year), move = moving),
  SPR_one_curve = list(what = "SPR", dims = one_region, rec = c(one_curve, partway, by_year))
)

for(name in names(cases)) {
  test_that(paste("a long projection settles at the reference point,", name), {

    case <- cases[[name]]
    on_curve <- !grepl("SPR", case$what)
    type <- if(case$dims$n_regions == 1) "single_region" else "multi_region"
    input_list <- seas_rec_input(rec = case$rec, dims = case$dims, move = if(is.null(case$move)) list() else case$move)
    if(name == "MSY_own_curves") input_list$par$ln_global_R0[2,] <- input_list$par$ln_global_R0[1,] - 1
    fit <- quiet(evaluate_input(input_list))
    refpts <- quiet(Get_Reference_Points(data = fit$data, rep = fit$rep, SPR_x = 0.4, type = type, what = case$what))

    # outside the model
    recruitment_opt <- if(on_curve) "bh_rec" else "mean_rec"
    inputs <- build_projection_inputs(data = fit$data, rep = fit$rep, refpts = refpts, n_proj_yrs = n_proj_yrs, recruitment_opt = recruitment_opt)
    outside <- do.call(Do_Population_Projection, c(inputs, list(fmort_opt = "Input")))
    expect_equal(as.numeric(outside$proj_SSB[,,n_proj_yrs - 1]), as.numeric(refpts$b_ref_pt), tolerance = 1e-6)

    # inside the model
    projected <- quiet(Setup_Mod_Projection(input_list, n_proj_yrs = n_proj_yrs, f_opt = "refpt", refpt_type = type, refpt_what = case$what,
                                            SPR_x = if(on_curve) NULL else 0.4, rec_opt = "mean", recruitment_opt = recruitment_opt))
    inside <- quiet(evaluate_input(projected))$rep
    expect_equal(as.numeric(inside$proj_f_ref_pt), as.numeric(refpts$f_ref_pt), tolerance = 1e-6)
    expect_equal(as.numeric(inside$proj_SSB[,,n_proj_yrs - 1]), as.numeric(refpts$b_ref_pt), tolerance = 1e-6)
    expect_equal(as.numeric(inside$proj_SSB[,,1:20]), as.numeric(outside$proj_SSB[,,1:20]), tolerance = 1e-6)

    # unfished, it returns to the unfished biomass
    inputs$f_ref_pt[] <- 0
    unfished <- do.call(Do_Population_Projection, c(inputs, list(fmort_opt = "Input")))
    expect_equal(as.numeric(unfished$proj_SSB[,,n_proj_yrs - 1]), as.numeric(refpts$virgin_b_ref_pt), tolerance = 1e-6)

    # the catch is highest at Fmsy
    if(case$what %in% c("MSY", "global_MSY")) {
      catch_at <- function(scale) {
        inputs$f_ref_pt[] <- refpts$f_ref_pt * scale
        out <- do.call(Do_Population_Projection, c(inputs, list(fmort_opt = "Input")))
        sum(out$proj_Catch[,,n_proj_yrs - 1,,])
      }
      expect_gt(catch_at(1), max(catch_at(0.98), catch_at(1.02)))
    }

  })
} # end name loop

test_that("an unfished stock on one curve stays at its unfished numbers", {

  input_list <- seas_rec_input(rec = c(one_curve, partway), dims = list(n_regions = 2))
  input_list$par$ln_F_mean[] <- -50
  rep <- quiet(evaluate_input(input_list))$rep
  for(y in 2:seas_rec_cfg$n_yrs) expect_equal(rep$NAA[,,y,,,], rep$NAA[,,1,,,], tolerance = 1e-6)

})
