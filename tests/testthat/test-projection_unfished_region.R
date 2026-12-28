# F is split among seasons and fleets as each region was last fished, and discards die at the rate they did then. Both are
# those of the last year with F above 0 (by hand), and a region closed in the last year is projected and has the reference
# points it would have if that year had been fished as the year before was (1e-8), inside the model and outside it. A region
# that was never fished stays unfished under the global reference points, and an F, a catch or another reference point asked
# for there stops.

library(SPoRC)
library(testthat)

n_yrs <- 6
n_proj_yrs <- 4
dims <- list(n_regions = 2, n_sexes = 1, n_fish_fleets = 2, n_seas = 2, n_yrs = n_yrs, n_ages = 5)

# two regions, seasons and fleets, where region 2 is not fished in the closed years and young fish are discarded
closed_input <- function(closed_yrs) {
  UseCatch <- array(1, dim = c(2, n_yrs, 2, 2))
  UseCatch[2,closed_yrs,,] <- 0
  input_list <- suppressWarnings(suppressMessages(sweep_input(dims = dims, catch = list(UseCatch = UseCatch, ObsCatch = 1e4 * UseCatch))))
  set.seed(1)
  input_list$par$ln_F_devs[] <- stats::rnorm(n = length(input_list$par$ln_F_devs), mean = 0, sd = 0.4) # every year, season and fleet has its own F
  input_list$data$use_fixed_ret_sel[] <- 1
  for(a in 1:dims$n_ages) input_list$data$ret_sel_input[,,,,a,,] <- c(0.1, 0.4, 0.8, 1, 1)[a] # share kept
  input_list$par$logit_dmr_mean[] <- stats::qlogis(c(0.3, 0.5, 0.4, 0.8, 0.2, 0.6, 0.7, 0.9)) # by region, season and fleet
  return(input_list)
}

project <- function(input_list, ...) {
  projected <- suppressWarnings(suppressMessages(Setup_Mod_Projection(input_list, n_proj_yrs = n_proj_yrs, rec_opt = "mean", ...)))
  suppressWarnings(suppressMessages(evaluate_input(projected)))$rep
}

test_that("the split of F is that of the last year each region was fished", {

  Fmort <- array(0, dim = c(3, 4, 2, 2)) # region, year, season, fleet
  Fmort[1,,,] <- 1:16
  Fmort[2,1:2,,] <- c(0.1, 0.2, 0.3, 0.1, 0.2, 0.4, 0.1, 0.3)
  F_split <- get_F_split(Fmort)$F_split

  expect_equal(F_split[1,,], matrix(c(4, 8, 12, 16) / 40, nrow = 2)) # the last year
  expect_equal(F_split[2,,], matrix(c(0.2, 0.1, 0.4, 0.3), nrow = 2)) # year 2, the last with any fishing
  expect_equal(F_split[3,,], matrix(0, nrow = 2, ncol = 2)) # never fished

  expect_equal(get_F_split(Fmort, what = "global_SPR")$F_split, F_split)
  expect_error(get_F_split(Fmort, what = "independent_SPR"), "region 3 was never fished")
  expect_error(get_F_split(array(0, dim = c(2, 4, 1, 1)), what = "global_SPR"), "never fished")

})

test_that("discards die at the rate of the last year each region was fished", {

  Fmort <- dmr <- array(0, dim = c(3, 4, 2, 2)) # region, year, season, fleet
  Fmort[1,,,] <- 1
  Fmort[2,1:2,,] <- 1
  dmr[1:2,,,] <- seq(0.02, 0.64, length.out = 32) * (Fmort[1:2,,,] > 0) # none where a fleet did not fish, as in the model
  last_dmr <- get_F_split(Fmort, dmr = dmr)$dmr

  expect_equal(last_dmr[1,,], dmr[1,4,,])
  expect_equal(last_dmr[2,,], dmr[2,2,,]) # year 2, the last with any fishing
  expect_equal(last_dmr[3,,], matrix(0, nrow = 2, ncol = 2))
  expect_equal(get_F_split(Fmort)$dmr, array(0, dim = c(3, 2, 2))) # none given

})

test_that("a region closed in the last year is projected and has reference points", {

  input_list <- closed_input(closed_yrs = n_yrs)
  fit <- suppressWarnings(suppressMessages(evaluate_input(input_list)))
  expect_equal(sum(fit$rep$Fmort[2,n_yrs,,]), 0)
  last_split <- fit$rep$Fmort[2,n_yrs - 1,,] / sum(fit$rep$Fmort[2,n_yrs - 1,,])

  # the same report with region 2 fished in the last year too, in the same shares and with the same discard mortality
  fished_rep <- fit$rep
  fished_rep$Fmort[2,n_yrs,,] <- 0.3 * last_split
  fished_rep$dmr[2,n_yrs,,] <- fit$rep$dmr[2,n_yrs - 1,,]
  expect_true(all(fished_rep$dmr[2,n_yrs,,] > 0) && all(fit$rep$dmr[2,n_yrs,,] == 0))
  for(what in c("independent_SPR", "global_SPR")) {
    closed <- Get_Reference_Points(data = fit$data, rep = fit$rep, SPR_x = 0.4, sex_ratio_f = array(0.5, dim = c(1, 2)), type = "multi_region", what = what)
    fished <- Get_Reference_Points(data = fit$data, rep = fished_rep, SPR_x = 0.4, sex_ratio_f = array(0.5, dim = c(1, 2)), type = "multi_region", what = what)
    expect_true(all(closed$f_ref_pt > 0))
    expect_equal(closed$f_ref_pt, fished$f_ref_pt, tolerance = 1e-8)

    # inside the model, where the region opens again
    rep <- project(input_list, f_opt = "refpt", refpt_type = "multi_region", refpt_what = what, SPR_x = 0.4)
    expect_equal(as.numeric(rep$proj_f_ref_pt), as.numeric(closed$f_ref_pt), tolerance = 1e-6)
    expect_equal(sum(rep$proj_Catch[,2,1,,]), 0)
    expect_true(all(rep$proj_Catch[,2,2:n_proj_yrs,,] > 0))
  } # end what loop

  # catch asked for there is taken, by the fleets and seasons that last fished it
  rep <- project(input_list, f_opt = "terminal", catch_input = array(500, dim = c(2, n_proj_yrs)))
  expect_equal(apply(rep$proj_Catch[,,2:n_proj_yrs,,,drop = FALSE], 2:3, sum), array(500, dim = c(2, n_proj_yrs - 1)), tolerance = 1e-6)

})

test_that("a region that was never fished stays unfished, and says so when asked to fish", {

  input_list <- closed_input(closed_yrs = 1:n_yrs)
  rep <- project(input_list, f_opt = "refpt", refpt_type = "multi_region", refpt_what = "global_SPR", SPR_x = 0.4)
  expect_gt(rep$proj_f_ref_pt[1], 0)
  expect_equal(rep$proj_f_ref_pt[2], 0)
  expect_equal(sum(rep$proj_Catch[,2,,,]), 0)
  expect_true(all(is.finite(rep$proj_SSB)) && all(rep$proj_SSB > 0))

  expect_error(project(input_list, f_opt = "refpt", refpt_type = "multi_region", refpt_what = "independent_SPR", SPR_x = 0.4), "region 2 was never fished")
  expect_error(project(input_list, f_opt = "input", f_input = array(0.1, dim = c(2, n_proj_yrs))), "F is above 0 in region 2")
  expect_error(project(input_list, f_opt = "terminal", catch_input = array(500, dim = c(2, n_proj_yrs))), "catch in region 2")

})

# inputs of a projection outside the model, with the retention and discard mortality of the last year
outside_inputs <- function(fit, refpts) {
  c(build_projection_inputs(data = fit$data, rep = fit$rep, refpts = refpts, n_proj_yrs = n_proj_yrs),
    list(fmort_opt = "Input", ret_sel = fit$rep$ret_sel[,,rep(n_yrs, n_proj_yrs),,,,,drop = FALSE], dmr = fit$rep$dmr[,n_yrs,,]))
}

test_that("a projection outside the model runs after a closure with the split of F from the reference points", {

  fit <- suppressWarnings(suppressMessages(evaluate_input(closed_input(closed_yrs = n_yrs))))
  refpts <- Get_Reference_Points(data = fit$data, rep = fit$rep, SPR_x = 0.4, sex_ratio_f = array(0.5, dim = c(1, 2)), type = "multi_region", what = "global_SPR")
  expect_equal(refpts$F_split, get_F_split(fit$rep$Fmort)$F_split)

  inputs <- outside_inputs(fit, refpts)
  inputs$F_split <- NULL
  expect_error(do.call(Do_Population_Projection, inputs), "region 2")
  inputs$F_split <- refpts$F_split
  reopened <- do.call(Do_Population_Projection, inputs)
  expect_equal(sum(reopened$proj_Catch[,2,1,,]), 0)
  for(y in 2:n_proj_yrs) expect_equal(reopened$proj_F[2,y], refpts$f_ref_pt[2], tolerance = 1e-10)

})

test_that("weights and maturity can be missing where nothing reads them", {

  # the second fleet does not fish in season 1, and only spawning females are asked for their maturity
  input_list <- closed_input(closed_yrs = integer(0))
  input_list$data$UseCatch[,,1,2] <- 0
  project_f40 <- function(input_list) project(input_list, f_opt = "refpt", refpt_type = "multi_region", refpt_what = "global_SPR", SPR_x = 0.4)
  given <- project_f40(input_list)
  input_list$data$WAA_fish[,,,1,,,2] <- NA
  input_list$data$MatAA[,,,setdiff(1:2, input_list$data$spawn_seas),,] <- NA
  missing <- project_f40(input_list)
  for(quantity in c("proj_f_ref_pt", "proj_SSB", "proj_Total_Biom", "proj_Catch")) expect_equal(missing[[quantity]], given[[quantity]], info = quantity)

  # it stops where a fleet fishes or fish spawn
  input_list$data$WAA_fish[,,n_yrs,2,,,2] <- NA
  expect_error(project_f40(input_list), "WAA_fish has missing values")
  input_list$data$MatAA[,,n_yrs,,,] <- NA
  expect_error(project_f40(input_list), "MatAA has missing values")

  # MSY reads fishery weights for its yield, so spawning weights only count while fish spawn
  two_sexes <- suppressMessages(sweep_input(dims = list(n_regions = 2, n_sexes = 2, n_fish_fleets = 1, n_seas = 2, n_yrs = n_yrs), rec = list(rec_model = "bh_rec", rec_dd = "local", h_spec = "fix")))
  setup_msy <- function(input_list) Setup_Mod_Projection(input_list, n_proj_yrs = n_proj_yrs, rec_opt = "mean", f_opt = "refpt", refpt_type = "multi_region", refpt_what = "local_MSY")
  project_msy <- function(input_list) suppressWarnings(suppressMessages(evaluate_input(setup_msy(input_list))))$rep
  given <- project_msy(two_sexes)
  two_sexes$data$WAA[,,,setdiff(1:2, two_sexes$data$spawn_seas),,] <- NA
  missing <- project_msy(two_sexes)
  for(quantity in c("proj_f_ref_pt", "proj_b_ref_pt", "proj_SSB", "proj_Catch")) expect_equal(missing[[quantity]], given[[quantity]], info = quantity)
  two_sexes$data$WAA_fish[,,n_yrs,,,2,] <- NA # males are landed too
  expect_error(project_msy(two_sexes), "WAA_fish has missing values")

})

test_that("one population along a curve needs no stray rate by year", {

  input_list <- suppressMessages(sweep_input(dims = list(n_regions = 1, n_sexes = 1, n_fish_fleets = 1, n_yrs = n_yrs), rec = list(rec_model = "bh_rec", h_spec = "fix")))
  fit <- suppressWarnings(suppressMessages(evaluate_input(input_list)))
  refpts <- Get_Reference_Points(data = fit$data, rep = fit$rep, sex_ratio_f = array(0.5, dim = c(1, 1)), type = "single_region", what = "MSY")
  inputs <- build_projection_inputs(data = fit$data, rep = fit$rep, refpts = refpts, n_proj_yrs = n_proj_yrs, recruitment_opt = "bh_rec")
  by_year <- do.call(Do_Population_Projection, c(inputs, list(fmort_opt = "Input")))
  inputs$stray_rate <- 0
  expect_equal(do.call(Do_Population_Projection, c(inputs, list(fmort_opt = "Input")))$proj_SSB, by_year$proj_SSB)

})

test_that("a rule has to return one F, and hcr_threshold needs a biomass to compare with", {

  fit <- suppressWarnings(suppressMessages(evaluate_input(closed_input(closed_yrs = NULL))))
  refpts <- suppressWarnings(Get_Reference_Points(data = fit$data, rep = fit$rep, SPR_x = 0.4, type = "multi_region", what = "independent_SPR", sex_ratio_f = array(0.5, dim = c(1, 2))))
  with_rule <- function(HCR_function, refpts, fmort_opt = "HCR") {
    inputs <- outside_inputs(fit, refpts)
    inputs$fmort_opt <- fmort_opt
    do.call(Do_Population_Projection, c(inputs, list(HCR_function = HCR_function)))
  }
  expect_error(with_rule(function(x, frp, brp) c(frp, frp), refpts), "should return one F")
  expect_error(with_rule(function(x, frp, brp) NA, refpts), "should return one F")

  # a region where nothing spawns has no reference point of its own, but the whole stock has one
  refpts$b_ref_pt[1,2] <- 0
  expect_error(with_rule(hcr_threshold, refpts), "hcr_scope = 'global'")
  expect_true(all(is.finite(with_rule(hcr_threshold, refpts, fmort_opt = "HCR_global")$proj_F)))

})

test_that("the first projection year is the terminal year whatever split of F is given", {

  input_list <- closed_input(closed_yrs = integer(0))
  fit <- suppressWarnings(suppressMessages(evaluate_input(input_list)))
  refpts <- Get_Reference_Points(data = fit$data, rep = fit$rep, SPR_x = 0.4, sex_ratio_f = array(0.5, dim = c(1, 2)), type = "multi_region", what = "global_SPR")
  inputs <- outside_inputs(fit, refpts)
  inputs$F_split <- NULL
  as_fished <- do.call(Do_Population_Projection, inputs)
  inputs$F_split <- refpts$F_split[,2:1,2:1] # seasons and fleets swapped
  swapped <- do.call(Do_Population_Projection, inputs)

  expect_equal(as_fished$proj_Catch[,,1,,], fit$rep$PredCatch[,,n_yrs,,], tolerance = 1e-10)
  expect_equal(swapped$proj_Catch[,,1,,], as_fished$proj_Catch[,,1,,])
  expect_equal(swapped$proj_NAA[,,2,1,,], as_fished$proj_NAA[,,2,1,,]) # what enters year 2
  expect_gt(max(abs(swapped$proj_Catch[,,2,,] / as_fished$proj_Catch[,,2,,] - 1)), 0.1)

})
