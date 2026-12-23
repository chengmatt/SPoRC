# Movement deviations in the operating model when both movement pairs share one process error, where each pair still
# takes its own draw at the shared sd (within 10 pct over 400 replicates), and movement is rebuilt from the draw of
# both pairs (1e-12).

library(SPoRC)
library(testthat)

test_that("pairs sharing a process error each take their own draw", {

  dims <- list(n_regions = 2, n_fish_fleets = 1, n_srv_fleets = 1, n_sexes = 1)
  il <- suppressMessages(sweep_input(dims = dims, move = list(use_fixed_movement = 0, Fixed_Movement = NA, move_year_re = "iid", move_pe_spec = "est_shared")))
  expect_equal(il$data$move_pe_block, c(1, 1)) # one process error for the two pairs

  shared_sd <- 0.3
  truth <- il$par
  truth$move_devs[] <- 0
  truth$move_pe_pars[] <- 0
  truth$move_pe_pars[,,1] <- log(shared_sd)
  mean_movement <- suppressWarnings(fit_model(il$data, truth, il$map, random = NULL, do_optim = FALSE, silent = TRUE))$rep$Movement

  n_yrs <- length(il$data$years)
  n_ages <- length(il$data$ages)
  n_sims <- 400
  sim_list <- list(n_pop = 1, n_regions = 2, n_yrs = n_yrs, n_seas = 1, n_ages = n_ages, n_sexes = 1, n_sims = n_sims,
                   Movement = replicate(n_sims, mean_movement), move_timing = 0, expm_nsub = 0)
  sim_list <- Setup_Sim_Movement(sim_list, il$data, truth)
  set.seed(8)
  sim_env <- Setup_sim_env(sim_list)
  devs <- sim_env$move_devs # [pop, from, to, year, season, age, sex, replicate]

  # each pair's year series at the shared sd, at an age that moves
  move_pairs <- il$data$move_pairs
  for(j in 1:nrow(move_pairs)) {
    pair_devs <- devs[1,move_pairs[j,1],move_pairs[j,2],,1,3,1,]
    expect_equal(stats::sd(as.vector(pair_devs)), shared_sd, tolerance = 0.1, label = sprintf("sd of pair %d", j))
  } # end j loop

  # the two pairs are separate draws
  pair_1 <- as.vector(devs[1,move_pairs[1,1],move_pairs[1,2],,1,3,1,])
  pair_2 <- as.vector(devs[1,move_pairs[2,1],move_pairs[2,2],,1,3,1,])
  expect_lt(abs(stats::cor(pair_1, pair_2)), 0.1)

  # movement rebuilt from a replicate's draw is Get_Movement at that draw, with both pairs moved off the mean
  devs_rep1 <- array(devs[,,,,,,,1], dim = dim(truth$move_devs))
  args <- sim_list$move_args
  args$move_devs <- devs_rep1
  by_hand <- do.call(Get_Movement, args)$Movement
  expect_equal(as.numeric(sim_env$Movement[,,,,,,,1]), as.numeric(by_hand), tolerance = 1e-12)
  for(r in 1:2) expect_gt(max(abs(sim_env$Movement[1,r,,,1,3,1,1] - mean_movement[1,r,,,1,3,1])), 1e-3)

})
