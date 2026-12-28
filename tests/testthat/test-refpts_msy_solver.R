# How MSY reference points are searched for. A stock with nothing left still has an equilibrium recruitment, and one that
# lasts is never lost. local_MSY is each region's own MSY (1e-5) with no movement, whatever the search passes through, and
# with movement among regions that are the same. global_MSY reads the steepness that the model's curve reads under global
# density dependence (1e-8). A reference F that rises without end is set to the same value inside the model and outside it,
# a stock that can no longer replace itself has reference points of zero, and MSY stops where only discard fleets fish.

library(SPoRC)
library(testthat)

# two regions along a Ricker curve, with the regions connected or not
msy_input <- function(rec, move) {
  suppressWarnings(suppressMessages(sweep_input(
    dims = list(n_regions = 2, n_sexes = 1, n_fish_fleets = 1, n_seas = 1, n_yrs = 5, n_ages = 6),
    rec = c(list(rec_model = "ricker_rec", h_spec = "fix"), rec),
    move = move
  )))
}

refpts <- function(data, rep, what) {
  suppressWarnings(Get_Reference_Points(data = data, rep = rep, type = "multi_region", what = what, sex_ratio_f = array(0.5, dim = c(1, 2))))
}

test_that("recruitment is solved for a stock with nothing left", {

  for(rec_model in 1:2) {
    solved <- solve_equil_rec(SB_per_rec = diag(c(1e-18, 2)), S0 = c(10, 10), R0 = c(5, 5), h = c(0.7, 0.8), rec_model = rec_model, newton_steps = 12)
    expect_lt(solved$Req[1], 1e-6) # region 1 is fished out

    # region 2's own equilibrium, the spawning biomass per recruit times recruitment that the curve gives back
    expect_equal(solved$Req[2], equil_rec_ssb(S = 2 * solved$Req[2], S0 = 10, R0 = 5, h = 0.8, rec_model = rec_model), tolerance = 1e-8)
    expect_gt(solved$Req[2], 1)
  } # end rec_model loop

})

test_that("a stock that lasts is not lost, however few recruits some regions have", {

  # a stock lasts when one recruit leaves more than one at low numbers, the largest eigenvalue below
  set.seed(1)
  wrong <- c()
  for(i in 1:400) {
    n_regions <- sample(2:5, 1)
    R0 <- exp(rnorm(n_regions, 0, 2))
    h <- runif(n_regions, 0.22, 0.98)
    unfished <- matrix(rexp(n_regions^2), n_regions, n_regions) + diag(runif(1, 0, 10), n_regions)
    S0 <- as.vector(unfished %*% R0)
    SB_per_rec <- unfished * exp(-runif(1, 0, 8) * runif(n_regions)) # what fishing leaves
    lasts <- max(Mod(eigen(R0 / S0 * 4 * h / (1 - h) * SB_per_rec, only.values = TRUE)$values))
    if(abs(lasts - 1) < 0.02) next
    for(rec_model in 1:2) {
      Req <- solve_equil_rec(SB_per_rec, S0, R0, h, rec_model, newton_steps = 6)$Req
      from_curve <- equil_rec_ssb(as.vector(SB_per_rec %*% Req), S0, R0, h, rec_model)
      right <- if(lasts > 1) max(Req / R0) > 1e-4 && max(abs(Req / from_curve - 1)) < 1e-6 else max(Req / R0) < 1e-4
      if(!isTRUE(right)) wrong <- c(wrong, i)
    } # end rec_model loop
  } # end i loop
  expect_equal(length(wrong), 0, info = paste("cases", paste(wrong, collapse = " ")))

})

test_that("local_MSY of regions that are the same is each region's own MSY, however fish move", {

  # fish mature later than the fishery takes them and spawn partway through the year, so one region fished too hard ends the stock
  Fixed_Movement <- array(0.2, dim = c(1, 2, 2, 5, 1, 6, 1)) # from region, to region
  for(r in 1:2) Fixed_Movement[1,r,r,,,,] <- 0.8
  input_list <- msy_input(rec = list(rec_dd = "local", t_spawn = 0.4), move = list(use_fixed_movement = 1, Fixed_Movement = Fixed_Movement, do_recruits_move = 0))
  input_list$par$steepness_h[] <- stats::qlogis((0.6 - 0.2) / 0.8)
  input_list$par$fish_fixed_sel_pars[] <- log(3) # half selected at age 3
  for(a in 1:6) input_list$data$MatAA[,,,,a,] <- stats::plogis(1.5 * (a - 4))
  projected <- suppressMessages(Setup_Mod_Projection(input_list, n_proj_yrs = 3, rec_opt = "mean", f_opt = "refpt", refpt_type = "multi_region", refpt_what = "local_MSY", sex_ratio_f = array(0.5, dim = c(1, 2))))
  fit <- suppressWarnings(suppressMessages(evaluate_input(projected)))
  own <- refpts(fit$data, fit$rep, "independent_MSY")
  local <- refpts(fit$data, fit$rep, "local_MSY")
  expect_equal(as.vector(local$f_ref_pt), as.vector(own$f_ref_pt), tolerance = 1e-5)
  expect_equal(as.vector(local$b_ref_pt), as.vector(own$b_ref_pt), tolerance = 1e-5)
  expect_equal(as.vector(fit$rep$proj_f_ref_pt), as.vector(own$f_ref_pt), tolerance = 1e-5)

})

test_that("with no movement local_MSY is each region's own MSY", {

  input_list <- msy_input(rec = list(rec_dd = "local"), move = list(use_fixed_movement = 1, Fixed_Movement = NA, do_recruits_move = 0))
  fit <- suppressWarnings(suppressMessages(evaluate_input(input_list)))

  # region 1 is far less productive, so an F that suits region 2 fishes it out
  steepness <- list(c(0.498, 0.907), c(0.45, 0.9))
  natmort <- list(c(0.276, 0.392), c(0.15, 0.45))
  for(i in 1:2) {
    fit$rep$h_trans[] <- steepness[[i]]
    for(r in 1:2) fit$rep$natmort[1,r,,,,] <- natmort[[i]][r]
    own <- refpts(fit$data, fit$rep, "independent_MSY")
    local <- refpts(fit$data, fit$rep, "local_MSY")
    expect_equal(as.vector(local$f_ref_pt), as.vector(own$f_ref_pt), tolerance = 1e-5, info = paste("case", i))
    expect_equal(as.vector(local$b_ref_pt), as.vector(own$b_ref_pt), tolerance = 1e-5, info = paste("case", i))
  } # end i loop

})

test_that("global_MSY reads the steepness of the model's curve", {

  # only the first region's is read under global density dependence
  input_list <- msy_input(rec = list(rec_dd = "global", RecDevs_spec = "est_shared_r"), move = list())
  steepness <- function(h) stats::qlogis((h - 0.2) / 0.8)
  one_value <- input_list
  one_value$par$steepness_h[] <- steepness(0.8)
  two_values <- input_list
  two_values$par$steepness_h[] <- steepness(c(0.8, 0.5))

  f_ref_pt <- list()
  for(name in c("one_value", "two_values")) {
    projected <- suppressMessages(Setup_Mod_Projection(get(name), n_proj_yrs = 2, rec_opt = "mean", f_opt = "refpt", refpt_type = "multi_region", refpt_what = "global_MSY"))
    fit <- suppressWarnings(suppressMessages(evaluate_input(projected)))
    f_ref_pt[[name]] <- c(refpts(fit$data, fit$rep, "global_MSY")$f_ref_pt, fit$rep$proj_f_ref_pt)
  } # end name loop
  expect_equal(fit$rep$h_trans[1,], c(0.8, 0.5), tolerance = 1e-6)
  expect_equal(f_ref_pt$two_values, f_ref_pt$one_value, tolerance = 1e-8)

})

test_that("a reference F that rises without end is set to the largest F, inside the model and outside", {

  # region 2 has no recruits of its own, and its fish never return or gain weight, so every one that reaches it is best caught
  # at once. with no movement it has no fish at all
  for(connected in c(TRUE, FALSE)) {
    Fixed_Movement <- array(0, dim = c(1, 2, 2, 5, 1, 6, 1)) # from region, to region
    Fixed_Movement[1,1,1,,,,] <- if(connected) 0.7 else 1
    Fixed_Movement[1,1,2,,,,] <- 1 - Fixed_Movement[1,1,1,,,,]
    Fixed_Movement[1,2,2,,,,] <- 1
    input_list <- msy_input(rec = list(rec_dd = "local"), move = list(use_fixed_movement = 1, Fixed_Movement = Fixed_Movement, do_recruits_move = 0))
    input_list$par$rec_region_prop_pars[] <- -50
    input_list$data$WAA[] <- input_list$data$WAA_fish[] <- 1
    projected <- suppressMessages(Setup_Mod_Projection(input_list, n_proj_yrs = 3, rec_opt = "mean", f_opt = "refpt", refpt_type = "multi_region", refpt_what = "local_MSY"))
    fit <- suppressWarnings(suppressMessages(evaluate_input(projected)))
    outside <- refpts(fit$data, fit$rep, "local_MSY")
    expect_equal(as.vector(fit$rep$proj_f_ref_pt), as.vector(outside$f_ref_pt), tolerance = 1e-6, info = paste("connected", connected))
    expect_equal(as.vector(fit$rep$proj_b_ref_pt), as.vector(outside$b_ref_pt), tolerance = 1e-6, info = paste("connected", connected))
    expect_equal(outside$f_ref_pt[2], max_ref_F)
    expect_true(all(is.finite(fit$rep$proj_SSB)))
  } # end connected loop

  # nor does an SPR below that of the ages the fishery never takes have an F
  fit$data$MatAA[] <- 1
  fit$rep$fish_sel[] <- 0
  fit$rep$fish_sel[,,,,6,,] <- 1
  expect_warning(low <- Get_Reference_Points(data = fit$data, rep = fit$rep, type = "multi_region", what = "independent_SPR", SPR_x = 0.01, sex_ratio_f = array(0.5, dim = c(1, 2))), "the largest allowed")
  expect_equal(as.vector(low$f_ref_pt), rep(max_ref_F, 2))

})

test_that("the search finds the higher of two peaks", {

  # catch of two populations, where one is fished out at an F of 1 and the other peaks at 1.7
  catch <- function(log_F) exp(log_F) * exp(-exp(log_F) / 1.7) + exp(log_F) * max(0, 1 - exp(log_F))
  found <- search_log_F(function(log_F) -catch(log_F), log(0.1))
  highest <- stats::optimize(catch, log(c(0.1, 1)), maximum = TRUE, tol = 1e-10)$maximum
  expect_equal(exp(found$par), exp(highest), tolerance = 1e-5)
  expect_gt(catch(found$par), catch(log(1.7)))

})

test_that("a stock that can no longer replace itself along its curve has no MSY, inside the model and outside", {

  # weight in the last year is a tenth of that in the year of the curve, where 4h / (1 - h) times it has to be above 1
  for(rec_model in c("bh_rec", "ricker_rec")) {
    input_list <- suppressWarnings(suppressMessages(sweep_input(
      dims = list(n_regions = 1, n_sexes = 1, n_fish_fleets = 1, n_seas = 1, n_yrs = 5, n_ages = 6),
      rec = list(rec_model = rec_model, h_spec = "fix")
    )))
    input_list$par$steepness_h[] <- stats::qlogis((0.35 - 0.2) / 0.8) # steepness of 0.35
    input_list$data$WAA[,,5,,,] <- 0.1 * input_list$data$WAA[,,5,,,]
    fit <- suppressWarnings(suppressMessages(evaluate_input(input_list)))
    expect_warning(outside <- Get_Reference_Points(data = fit$data, rep = fit$rep, type = "single_region", what = "MSY"), "cannot replace itself")
    inside <- suppressWarnings(suppressMessages(evaluate_input(
      Setup_Mod_Projection(input_list, n_proj_yrs = 2, f_opt = "refpt", refpt_type = "single_region", refpt_what = "MSY", rec_opt = "mean")
    )))$rep
    expect_lt(max(outside$f_ref_pt, inside$proj_f_ref_pt), 1e-6)
    expect_equal(c(outside$b_ref_pt, outside$virgin_b_ref_pt, inside$proj_b_ref_pt, inside$proj_virgin_b_ref_pt), rep(0, 4), tolerance = 1e-12)
  } # end rec_model loop

})

test_that("MSY needs a fleet that lands its catch", {

  Fmort <- array(0.1, dim = c(2, 3, 1, 2)) # two regions and fleets, the second fleet a discard fleet
  Fmort[2,,,1] <- 0
  expect_error(get_F_split(Fmort, what = "independent_MSY", is_discard_fleet = c(0, 1)), "only discard fleets were last fished in region 2")
  for(what in c("global_MSY", "local_MSY")) expect_equal(get_F_split(Fmort, what = what, is_discard_fleet = c(0, 1)), get_F_split(Fmort)) # region 1 lands its catch
  expect_equal(get_F_split(Fmort, what = "independent_SPR", is_discard_fleet = c(0, 1)), get_F_split(Fmort))

})
