# use_spawning_movement turns the spawning movement on in a seasonal model with more than one population, where each
# population's fish are counted at its natal region before spawning biomass, without being moved. It defaults to
# the old rule (on with one season only) and refuses one population. With it on, spawning biomass is the hand
# calculation in every year, an unfished model stays at equilibrium, and the operating model counts spawners the
# same way (1e-8), whether the self test builds it or Setup_Sim_Rec does.

library(SPoRC)
library(testthat)

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# Setup ----------------------------------------------------------------------

# two populations, one born in each region, under Beverton-Holt recruitment by population in a seasonal model
spawn_move_input <- function(use_spawning_movement = 1,
                             n_seas = 2,
                             homing = 0.6,
                             stay = 1,
                             natmort_by_region = c(0.2, 0.2),
                             spawn_seas = 2,
                             t_spawn = 0,
                             move_timing = 0,
                             fished = TRUE,
                             stop_after = NULL) {

  n_pop <- 2
  n_regions <- 2
  n_yrs <- 13
  n_ages <- 7
  spawn_seas <- min(spawn_seas, n_seas)

  natmort <- array(0, dim = c(n_pop, n_regions, n_yrs, n_ages, 1))
  for(r in 1:n_regions) natmort[,r,,,] <- natmort_by_region[r] # per year

  # spawning movement [pop, from, to, year, age, sex], where a share of the fish outside the natal region are counted there
  spawn_move <- array(0, dim = c(n_pop, n_regions, n_regions, n_yrs, n_ages, 1))
  for(p in 1:n_pop) {
    spawn_move[p,p,p,,,] <- 1
    spawn_move[p,3 - p,p,,,] <- homing
    spawn_move[p,3 - p,3 - p,,,] <- 1 - homing
  } # end p loop

  # movement [pop, from, to, year, season, age, sex], where a share of the fish stay in their region each season
  move <- array(0, dim = c(n_pop, n_regions, n_regions, n_yrs, n_seas, n_ages, 1))
  for(r in 1:n_regions) {
    move[,r,r,,,,] <- stay
    move[,r,3 - r,,,,] <- 1 - stay
  } # end r loop

  sweep_input(
    dims = list(n_pop = n_pop, natal_region = c(1, 2), n_regions = n_regions, n_sexes = 1, n_fish_fleets = 1,
                n_yrs = n_yrs, n_ages = n_ages, n_seas = n_seas),
    rec = list(
      rec_model = "bh_rec",
      rec_dd = "local", # one curve per population
      h_spec = "fix",
      init_age_strc = 2, # the equilibrium with movement at every age
      spawn_seas = spawn_seas,
      t_spawn = t_spawn,
      sgl_seas_spawning_movement = spawn_move,
      use_spawning_movement = use_spawning_movement
    ),
    biol = list(Fixed_natmort = natmort),
    move = list(Fixed_Movement = move, move_timing = move_timing),
    catch = if(fished) list() else list(UseCatch = array(0, dim = c(n_regions, n_yrs, n_seas, 1))), # no catch fit, so F is zero
    stop_after = stop_after
  )
}

# two populations, one born in each region, in an operating model built without a fit; ... goes to Setup_Sim_Rec
scratch_om_input <- function(n_seas = 2, homing = 0.6, ...) {

  n_sims <- 1
  n_yrs <- 12
  n_ages <- 6
  n_pop <- 2
  n_regions <- 2
  logist <- function(slope, a50) 1 / (1 + exp(-slope * ((1:n_ages) - a50)))
  by_age <- function(v) array(rep(v, each = n_pop * n_regions * n_yrs * n_seas), dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, 1))

  sim_list <- Setup_Sim_Dim(n_sims = n_sims, n_yrs = n_yrs, n_regions = n_regions, n_ages = n_ages, n_lens = NULL, n_sexes = 1,
                            n_fish_fleets = 1, n_srv_fleets = 1, n_seas = n_seas, n_pop = n_pop, natal_region = c(1, 2))
  sim_list <- Setup_Sim_Containers(sim_list)
  sim_list <- Setup_Sim_Fishing(sim_list = sim_list,
                                Fmort_input = array(0.1, dim = c(n_regions, n_yrs, n_seas, 1, n_sims)),
                                fish_sel_input = replicate(n = n_sims, array(by_age(logist(2, 3)), dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, 1, 1))))
  sim_list <- Setup_Sim_Survey(sim_list = sim_list,
                               srv_sel_input = replicate(n = n_sims, array(by_age(logist(1, 2)), dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, 1, 1))))
  waa <- by_age(5 * logist(2, 3))
  sim_list <- suppressWarnings(Setup_Sim_Biologicals(sim_list = sim_list,
                                                     natmort_input = replicate(n = n_sims, array(0.2, dim = c(n_pop, n_regions, n_yrs, n_ages, 1))),
                                                     WAA_input = replicate(n = n_sims, waa),
                                                     WAA_fish_input = replicate(n = n_sims, array(waa, dim = c(dim(waa), 1))),
                                                     WAA_srv_input = replicate(n = n_sims, array(waa, dim = c(dim(waa), 1))),
                                                     MatAA_input = replicate(n = n_sims, by_age(logist(2, 3)))))
  sim_list <- Setup_Sim_Tagging(sim_list = sim_list, use_conv_fish_tagging = 0)

  # no movement; recruits enter both regions, so each population has fish outside its natal region
  move <- array(0, dim = c(n_pop, n_regions, n_regions, n_yrs, n_seas, n_ages, 1, n_sims))
  for(r in 1:n_regions) move[,r,r,,,,,] <- 1
  sim_list$Movement <- move

  # spawning movement [pop, from, to, year, age, sex, sim], where a share of the fish outside the natal region are counted there
  spawn_move <- array(0, dim = c(n_pop, n_regions, n_regions, n_yrs, n_ages, 1, n_sims))
  for(p in 1:n_pop) {
    spawn_move[p,p,p,,,,] <- 1
    spawn_move[p,3 - p,p,,,,] <- homing
    spawn_move[p,3 - p,3 - p,,,,] <- 1 - homing
  } # end p loop

  Setup_Sim_Rec(sim_list = sim_list,
                R0_input = array(5, dim = c(n_pop, n_regions, n_yrs, n_sims)),
                ln_sigmaR = array(log(0.3), dim = c(2, n_pop, n_regions)),
                rec_dd = "local", # one curve per population
                spawn_seas = n_seas,
                t_spawn = 0,
                sgl_seas_spawning_movement_input = spawn_move,
                ...)
}

# Tests ----------------------------------------------------------------------

test_that("the switch defaults to spawning movement with one season only and refuses one population", {

  # default is off with seasons, on with one season
  expect_equal(quiet(spawn_move_input(use_spawning_movement = NULL, stop_after = "rec"))$data$use_spawning_movement, 0)
  expect_equal(quiet(spawn_move_input(use_spawning_movement = NULL, n_seas = 1, stop_after = "rec"))$data$use_spawning_movement, 1)
  expect_equal(quiet(spawn_move_input(use_spawning_movement = TRUE, stop_after = "rec"))$data$use_spawning_movement, 1)

  # values it refuses
  expect_error(quiet(spawn_move_input(use_spawning_movement = 2, stop_after = "rec")), "must be 0 or 1")
  expect_error(quiet(sweep_input(dims = list(n_regions = 1, n_seas = 2, n_sexes = 1), rec = list(use_spawning_movement = 1), stop_after = "rec")),
               "more than one population")

  # a list built before the switch existed applies the movement with one season only
  expect_true(spawn_move_on(NULL, n_pop = 2, n_seas = 1))
  expect_false(spawn_move_on(NULL, n_pop = 2, n_seas = 4))
  expect_true(spawn_move_on(1, n_pop = 2, n_seas = 4))
  expect_false(spawn_move_on(1, n_pop = 1, n_seas = 4))

  # and the objective runs such a list as it ran before, off with seasons and on with one season
  for(n_seas in c(2, 1)) {
    il <- quiet(spawn_move_input(use_spawning_movement = NULL, n_seas = n_seas))
    rep_now <- quiet(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE))$rep
    il$data$use_spawning_movement <- NULL
    rep_old <- quiet(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE))$rep
    expect_identical(rep_old$SSB, rep_now$SSB, label = paste("SSB,", n_seas, "seasons"))
    expect_identical(rep_old$jnLL, rep_now$jnLL, label = paste("objective,", n_seas, "seasons"))
  } # end n_seas loop

})

test_that("with the switch on, a seasonal model counts each population's spawners at its natal region", {

  il <- quiet(spawn_move_input(use_spawning_movement = 1))
  rep_on <- quiet(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE))$rep
  il$data$use_spawning_movement <- 0
  rep_off <- quiet(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE))$rep

  # spawning biomass in the spawning season from each model's own numbers, by hand (t_spawn = 0, one sex halves it)
  for(y in 1:13) {
    for(p in 1:2) {
      spawn_wt <- il$data$WAA[p,1,y,2,,1] * il$data$MatAA[p,1,y,2,,1] # same in both regions
      spawners_on <- 0.5 * as.vector(rep_on$NAA[p,,y,2,,1] %*% spawn_wt) # by region
      spawners_off <- 0.5 * as.vector(rep_off$NAA[p,,y,2,,1] %*% spawn_wt)
      expect_gt(min(spawners_on), 0) # fish in both regions, so the homing has something to move
      expect_equal(rep_on$SSB[p,p,y], spawners_on[p] + 0.6 * spawners_on[3 - p], tolerance = 1e-10) # natal region
      expect_equal(rep_on$SSB[p,3 - p,y], 0.4 * spawners_on[3 - p], tolerance = 1e-10) # the fish that stay away
      expect_equal(rep_off$SSB[p,,y], spawners_off, tolerance = 1e-10) # off, so counted where they are
    } # end p loop
  } # end y loop

})

test_that("an unfished seasonal model with the switch on stays at equilibrium", {

  # fish mix between regions every season, mortality differs by region and spawning is part way through the season
  for(move_timing in c(0, 1)) {
    il <- quiet(spawn_move_input(stay = 0.7, natmort_by_region = c(0.15, 0.35), t_spawn = 0.4, move_timing = move_timing, fished = FALSE))
    rep <- quiet(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE))$rep
    expect_equal(max(rep$Fmort), 0) # refuse a fished run, which would not be at equilibrium
    SSB <- apply(rep$SSB, c(1, 3), sum)
    Rec <- apply(rep$Rec, c(1, 3), sum)
    expect_lt(max(abs(SSB / SSB[,1] - 1)), 1e-8, label = paste("SSB, move_timing", move_timing))
    expect_lt(max(abs(Rec / as.numeric(rep$R0) - 1)), 1e-8, label = paste("Rec, move_timing", move_timing))
  } # end move_timing loop

})

test_that("the operating model counts spawners as the estimation model does with the switch on", {

  run <- lockstep_om(quiet(spawn_move_input(stay = 0.8, t_spawn = 0.4)))
  expect_equal(run$sim_list$use_spawning_movement, 1) # the switch reached the operating model
  diffs <- lockstep_diffs(run)
  diffs <- diffs[!is.na(diffs)]
  expect_lt(max(diffs), 1e-8, label = names(diffs)[which.max(diffs)])

})

test_that("an operating model built from scratch takes the switch and the movement from Setup_Sim_Rec", {

  # default is off with seasons, on with one season, and the values it refuses
  expect_equal(quiet(scratch_om_input())$use_spawning_movement, 0)
  expect_equal(quiet(scratch_om_input(n_seas = 1))$use_spawning_movement, 1)
  sim_list <- quiet(scratch_om_input(use_spawning_movement = 1))
  expect_error(Setup_Sim_Rec(sim_list = sim_list, rec_dd = "local", use_spawning_movement = 2), "must be 0 or 1")
  one_pop <- Setup_Sim_Dim(n_sims = 1, n_yrs = 5, n_regions = 2, n_ages = 4, n_lens = NULL, n_sexes = 1,
                           n_fish_fleets = 1, n_srv_fleets = 1, n_seas = 2, n_pop = 1)
  expect_error(Setup_Sim_Rec(sim_list = one_pop, use_spawning_movement = 1), "more than one population")
  bad <- sim_list$sgl_seas_spawning_movement
  bad[1,2,1,,,,] <- 0.9 # those rows now sum to 1.3
  expect_error(Setup_Sim_Rec(sim_list = sim_list, rec_dd = "local", sgl_seas_spawning_movement_input = bad), "do not sum to 1")
  expect_error(Setup_Sim_Rec(sim_list = sim_list, rec_dd = "local", sgl_seas_spawning_movement_input = bad[,,,1:5,,,,drop = FALSE]), "must be")

  # spawning biomass in the spawning season from the operating model's own numbers, by hand (t_spawn = 0, one sex halves it)
  set.seed(1)
  om_on <- quiet(Simulate_Pop_Static(sim_list))
  om_off <- quiet(Simulate_Pop_Static(quiet(scratch_om_input(use_spawning_movement = 0))))
  for(y in 1:12) {
    for(p in 1:2) {
      spawn_wt <- om_on$WAA[p,1,y,2,,1,1] * om_on$MatAA[p,1,y,2,,1,1] # same in both regions
      spawners_on <- 0.5 * as.vector(om_on$NAA[p,,y,2,,1,1] %*% spawn_wt) # by region
      spawners_off <- 0.5 * as.vector(om_off$NAA[p,,y,2,,1,1] %*% spawn_wt)
      expect_gt(min(spawners_on), 0) # fish in both regions, so the homing has something to move
      expect_equal(om_on$SSB[p,p,y,1], spawners_on[p] + 0.6 * spawners_on[3 - p], tolerance = 1e-10) # natal region
      expect_equal(om_on$SSB[p,3 - p,y,1], 0.4 * spawners_on[3 - p], tolerance = 1e-10) # the fish that stay away
      expect_equal(om_off$SSB[p,,y,1], spawners_off, tolerance = 1e-10) # off, so counted where they are
    } # end p loop
  } # end y loop

})
