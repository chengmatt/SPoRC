# An operating model built without a fit gets complete natal homing in Setup_sim_env, as Setup_Mod_Rec assumes,
# so true reference points in the closed loop no longer stop on the missing spawning movement. Checked exactly.

library(SPoRC)
library(testthat)

# single region, single sex, mean recruitment, built by hand
build_hand_om <- function(n_sims = 2, n_yrs = 30) {

  sim_list <- Setup_Sim_Dim(n_sims = n_sims,
                            n_yrs = n_yrs,
                            n_regions = 1,
                            n_ages = 10,
                            n_lens = NULL,
                            n_sexes = 1,
                            n_fish_fleets = 1,
                            n_srv_fleets = 1,
                            n_pop = 1)
  sim_list <- Setup_Sim_Containers(sim_list)
  n_ages <- sim_list$n_ages
  logist <- function(slope, a50) 1 / (1 + exp(-slope * ((1:n_ages) - a50)))

  # fishing up and back down, logistic selectivity at age 3
  Fmort_input <- array(0, dim = c(1, n_yrs, 1, 1, n_sims))
  Fmort_input[1,,1,1,] <- c(seq(0.05, 0.4, length.out = 15), seq(0.4, 0.1, length.out = n_yrs - 15))
  sim_list <- Setup_Sim_Fishing(sim_list = sim_list,
                                Fmort_input = Fmort_input,
                                fish_sel_input = replicate(n = n_sims, array(rep(logist(3, 3), each = n_yrs), dim = c(1, 1, n_yrs, 1, n_ages, 1, 1))))
  sim_list <- Setup_Sim_Survey(sim_list = sim_list,
                               srv_sel_input = replicate(n = n_sims, array(rep(logist(1, 3), each = n_yrs), dim = c(1, 1, n_yrs, 1, n_ages, 1, 1))))

  # flat natural mortality, logistic weight and maturity
  waa <- array(rep(5 * logist(3, 3), each = n_yrs), dim = c(1, 1, n_yrs, 1, n_ages, 1))
  sim_list <- suppressWarnings(Setup_Sim_Biologicals(sim_list = sim_list,
                                                     natmort_input = replicate(n = n_sims, array(0.3, dim = c(1, 1, n_yrs, n_ages, 1))),
                                                     WAA_input = replicate(n = n_sims, waa),
                                                     WAA_fish_input = replicate(n = n_sims, array(waa, dim = c(dim(waa), 1))),
                                                     WAA_srv_input = replicate(n = n_sims, array(waa, dim = c(dim(waa), 1))),
                                                     MatAA_input = replicate(n = n_sims, array(rep(logist(3, 3), each = n_yrs), dim = c(1, 1, n_yrs, 1, n_ages, 1)))))

  # no tags, no movement, mean recruitment
  sim_list <- Setup_Sim_Tagging(sim_list = sim_list, use_conv_fish_tagging = 0)
  sim_list$Movement <- array(1, dim = c(1, 1, 1, n_yrs, 1, n_ages, 1, n_sims))
  sim_list <- Setup_Sim_Rec(sim_list = sim_list,
                            R0_input = replicate(n = n_sims, array(5, dim = c(1, 1, n_yrs))),
                            ln_sigmaR = array(log(1), dim = c(2, 1, 1)),
                            recruitment_opt = "mean_rec",
                            init_age_strc = 1)

  sim_list
}

# complete natal homing written out from its definition
natal_homing_array <- function(sim_list) {
  spawn_move <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_regions, sim_list$n_yrs, sim_list$n_ages, sim_list$n_sexes, sim_list$n_sims))
  for(p in 1:sim_list$n_pop) spawn_move[p, , sim_list$natal_region[p], , , , ] <- 1
  spawn_move
}

rp_opt <- list(n_avg_yrs = 1, SPR_x = 0.4, calc_rec_st_yr = 1, rec_age = 1, type = "single_region", what = "SPR")

test_that("true reference points on a hand built operating model match those with natal homing given", {

  sim_list <- build_hand_om()
  hand_list <- sim_list
  hand_list$sgl_seas_spawning_movement <- natal_homing_array(sim_list)

  sim_env <- suppressMessages(Setup_sim_env(sim_list))
  hand_env <- suppressMessages(Setup_sim_env(hand_list))
  expect_identical(sim_env$sgl_seas_spawning_movement, hand_env$sgl_seas_spawning_movement)

  rp_default <- get_closed_loop_reference_points(use_true_values = TRUE, sim_env = sim_env, y = 30, sim = 1,
                                                 reference_points_opt = rp_opt, n_proj_yrs = 4)
  rp_hand <- get_closed_loop_reference_points(use_true_values = TRUE, sim_env = hand_env, y = 30, sim = 1,
                                              reference_points_opt = rp_opt, n_proj_yrs = 4)
  expect_identical(rp_default, rp_hand)
  expect_true(all(is.finite(rp_default$f_ref_pt)) && all(rp_default$f_ref_pt > 0))

})

test_that("two populations spawn only in their natal regions, and a given movement is kept", {

  sim_list <- Setup_Sim_Dim(n_sims = 2, n_yrs = 5, n_regions = 3, n_ages = 4, n_lens = NULL, n_sexes = 2,
                            n_fish_fleets = 1, n_srv_fleets = 1, n_pop = 2, natal_region = c(3, 1))
  sim_list <- Setup_Sim_Containers(sim_list)
  sim_env <- suppressMessages(Setup_sim_env(sim_list))
  spawn_move <- sim_env$sgl_seas_spawning_movement

  expect_identical(spawn_move, natal_homing_array(sim_list))
  expect_equal(apply(spawn_move, c(1, 2, 4, 5, 6, 7), sum), array(1, dim = c(2, 3, 5, 4, 2, 2))) # every region's fish spawn somewhere
  expect_true(all(spawn_move[1, , 1:2, , , , ] == 0) && all(spawn_move[2, , 2:3, , , , ] == 0)) # and nowhere but the natal region

  # straying to the neighboring region, given by the user, is left alone
  given <- natal_homing_array(sim_list)
  given[1, , 3, , , , ] <- 0.8
  given[1, , 2, , , , ] <- 0.2
  sim_list$sgl_seas_spawning_movement <- given
  expect_identical(suppressMessages(Setup_sim_env(sim_list))$sgl_seas_spawning_movement, given)

})
