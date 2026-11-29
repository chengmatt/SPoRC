# A model that lets selectivity or catchability change over time, given the same value in every year, is the
# model with one constant value (1e-10). A value changed in one time block reaches that block's years only,
# and catchability in a block multiplies the index in those years.

# Setup ----------------------------------------------------------------------

blocks_n_regions <- 2
blocks_n_yrs <- 11
blocks_n_ages <- 7

# selectivity and catchability on the log scale, the same for every region
blocks_fish_sel_pars <- rbind(c(log(2.5), log(1.2)), c(log(4), log(0.8))) # a row per fishery fleet
blocks_srv_sel_pars <- c(log(2), log(1.4))
blocks_fish_q <- c(0.4, 1.3)
blocks_srv_q <- 0.7

# sweep model with two fishery fleets and a survey, with or without time blocks
blocks_input <- function(use_blocks) {

  dims <- list(n_regions = blocks_n_regions, n_sexes = 1, n_fish_fleets = 2, n_yrs = blocks_n_yrs, n_ages = blocks_n_ages)

  if(!use_blocks) il <- suppressWarnings(suppressMessages(sweep_input(dims = dims)))

  # fleet 1 changes selectivity in year 5, fleet 2 catchability in year 7, the survey both, in years 4 and 9
  if(use_blocks) il <- suppressWarnings(suppressMessages(sweep_input(
    dims = dims,
    fishsel = list(
      fish_sel_blocks = c("Block_1_Year_1-4_Fleet_1", "Block_2_Year_5-terminal_Fleet_1", "none_Fleet_2"),
      fish_q_blocks = c("none_Fleet_1", "Block_1_Year_1-6_Fleet_2", "Block_2_Year_7-terminal_Fleet_2")
    ),
    srvsel = list(
      srv_sel_blocks = c("Block_1_Year_1-3_Fleet_1", "Block_2_Year_4-terminal_Fleet_1"),
      srv_q_blocks = c("Block_1_Year_1-8_Fleet_1", "Block_2_Year_9-terminal_Fleet_1")
    )
  )))

  # every block of a fleet starts at that fleet's one value
  for(f in 1:2) {
    for(par_idx in 1:2) il$par$fish_fixed_sel_pars[,par_idx,,,f] <- blocks_fish_sel_pars[f, par_idx]
    il$par$ln_fish_q[,,f] <- log(blocks_fish_q[f])
  } # end f loop
  for(par_idx in 1:2) il$par$srv_fixed_sel_pars[,par_idx,,,1] <- blocks_srv_sel_pars[par_idx]
  il$par$ln_srv_q[] <- log(blocks_srv_q)

  il
}

blocks_report <- function(il) {
  suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep
}

# the constant model and the blocked one at equal values, run once for all tests
blocks_constant_il <- blocks_input(use_blocks = FALSE)
blocks_blocked_il <- blocks_input(use_blocks = TRUE)
blocks_constant <- blocks_report(blocks_constant_il)
blocks_blocked <- blocks_report(blocks_blocked_il)

# Tests ----------------------------------------------------------------------

test_that("time blocks given the same selectivity and catchability are the model with no blocks", {

  # the blocked model has a second block of parameters to give values to
  expect_equal(dim(blocks_constant_il$par$fish_fixed_sel_pars)[3], 1)
  expect_equal(dim(blocks_blocked_il$par$fish_fixed_sel_pars)[3], 2)
  expect_equal(dim(blocks_blocked_il$par$ln_fish_q)[2], 2)
  expect_equal(dim(blocks_blocked_il$par$srv_fixed_sel_pars)[3], 2)
  expect_equal(dim(blocks_blocked_il$par$ln_srv_q)[2], 2)

  # everything the two models report agrees, likelihoods included
  expect_setequal(names(blocks_blocked), names(blocks_constant))
  for(quant_name in names(blocks_constant)) {
    expect_equal(blocks_blocked[[quant_name]], blocks_constant[[quant_name]], tolerance = 1e-10, label = paste(quant_name, "with blocks at equal values"))
  } # end quant_name loop

})

test_that("selectivity changed in a block changes that fleet's curve in the block's years only", {

  il <- blocks_blocked_il
  il$par$fish_fixed_sel_pars[,1,2,,1] <- log(4.5) # fleet 1, second block, from year 5
  il$par$srv_fixed_sel_pars[,1,2,,1] <- log(3.5) # survey, second block, from year 4
  changed <- blocks_report(il)

  # fleet 1 keeps its curve through year 4 and has a new one after, fleet 2 keeps its curve throughout
  expect_equal(changed$fish_sel[,,1:4,,,,1], blocks_blocked$fish_sel[,,1:4,,,,1], tolerance = 1e-12)
  expect_equal(changed$fish_sel[,,,,,,2], blocks_blocked$fish_sel[,,,,,,2], tolerance = 1e-12)
  for(y in 5:blocks_n_yrs) {
    expect_gt(max(abs(changed$fish_sel[,,y,,,,1] - blocks_blocked$fish_sel[,,y,,,,1])), 0.05, label = sprintf("change in fleet 1 selectivity in year %d", y))
    expect_equal(changed$fish_sel[,,y,,,,1], changed$fish_sel[,,5,,,,1], tolerance = 1e-12)
  } # end y loop

  # the survey through year 3
  expect_equal(changed$srv_sel[,,1:3,,,,1], blocks_blocked$srv_sel[,,1:3,,,,1], tolerance = 1e-12)
  for(y in 4:blocks_n_yrs) {
    expect_gt(max(abs(changed$srv_sel[,,y,,,,1] - blocks_blocked$srv_sel[,,y,,,,1])), 0.05, label = sprintf("change in survey selectivity in year %d", y))
  } # end y loop

  # the population is the same until the fishery's new curve takes its first catch
  expect_equal(changed$NAA[,,1:5,,,], blocks_blocked$NAA[,,1:5,,,], tolerance = 1e-12)
  expect_gt(max(abs(changed$NAA[,,6,,,] / blocks_blocked$NAA[,,6,,,] - 1)), 1e-4)

})

test_that("catchability in a block multiplies the index in the block's years and no others", {

  q_multiplier <- 1.6
  il <- blocks_blocked_il
  il$par$ln_fish_q[,2,2] <- il$par$ln_fish_q[,2,2] + log(q_multiplier) # fleet 2, second block, from year 7
  il$par$ln_srv_q[,2,1] <- il$par$ln_srv_q[,2,1] + log(q_multiplier) # survey, second block, from year 9
  changed <- blocks_report(il)

  # catchability does not reach the population
  expect_equal(changed$NAA, blocks_blocked$NAA, tolerance = 1e-12)

  # fishery index of fleet 2 by year, and of fleet 1, which has one catchability throughout
  fish_idx_ratio <- changed$PredFishIdx[1,,,1,2] / blocks_blocked$PredFishIdx[1,,,1,2]
  expect_equal(dim(fish_idx_ratio), c(blocks_n_regions, blocks_n_yrs))
  expect_equal(fish_idx_ratio[,1:6], array(data = 1, dim = c(blocks_n_regions, 6)), tolerance = 1e-10)
  expect_equal(fish_idx_ratio[,7:blocks_n_yrs], array(data = q_multiplier, dim = c(blocks_n_regions, blocks_n_yrs - 6)), tolerance = 1e-10)
  expect_equal(changed$PredFishIdx[1,,,1,1], blocks_blocked$PredFishIdx[1,,,1,1], tolerance = 1e-12)

  # survey index by year
  srv_idx_ratio <- changed$PredSrvIdx[1,,,1,1] / blocks_blocked$PredSrvIdx[1,,,1,1]
  expect_equal(dim(srv_idx_ratio), c(blocks_n_regions, blocks_n_yrs))
  expect_equal(srv_idx_ratio[,1:8], array(data = 1, dim = c(blocks_n_regions, 8)), tolerance = 1e-10)
  expect_equal(srv_idx_ratio[,9:blocks_n_yrs], array(data = q_multiplier, dim = c(blocks_n_regions, blocks_n_yrs - 8)), tolerance = 1e-10)

})

test_that("the survey index is that year's catchability times the selected numbers alive at the survey", {

  # survey catchability 0.7 through year 8 and 1.2 after
  il <- blocks_blocked_il
  il$par$ln_srv_q[,2,1] <- log(1.2)
  rep <- blocks_report(il)
  srv_q_by_year <- c(rep(0.7, 8), rep(1.2, blocks_n_yrs - 8))
  expect_equal(as.numeric(il$data$srv_idx_type), 0) # an index in numbers

  for(r in 1:blocks_n_regions) {
    for(y in 1:blocks_n_yrs) {

      # numbers at age that survive to the survey's point in the year, times selectivity
      selected_numbers <- 0
      for(a in 1:blocks_n_ages) {
        alive_at_survey <- rep$NAA[1,r,y,1,a,1] * exp(-il$data$t_srv[r,1,1] * rep$ZAA[1,r,y,1,a,1])
        selected_numbers <- selected_numbers + alive_at_survey * rep$srv_sel[1,r,y,1,a,1,1]
      } # end a loop

      expect_equal(rep$PredSrvIdx[1,r,y,1,1], srv_q_by_year[y] * selected_numbers, tolerance = 1e-10,
                   label = sprintf("survey index, region %d year %d", r, y))

    } # end y loop
  } # end r loop

})

test_that("selectivity and catchability deviations of zero are the constant model, apart from their own penalties", {

  il <- suppressWarnings(suppressMessages(sweep_input(
    dims = list(n_regions = blocks_n_regions, n_sexes = 1, n_fish_fleets = 2, n_yrs = blocks_n_yrs, n_ages = blocks_n_ages),
    fishsel = list(
      cont_tv_fish_sel = c("iid_Fleet_1", "none_Fleet_2"),
      fish_sel_devs_spec = c("est_all", "est_all"),
      fishsel_pe_pars_spec = c("est_all", "est_all"),
      fish_q_model = c("none", "iid")
    ),
    srvsel = list(srv_q_model = "iid")
  )))

  for(f in 1:2) {
    for(par_idx in 1:2) il$par$fish_fixed_sel_pars[,par_idx,,,f] <- blocks_fish_sel_pars[f, par_idx]
    il$par$ln_fish_q[,,f] <- log(blocks_fish_q[f])
  } # end f loop
  for(par_idx in 1:2) il$par$srv_fixed_sel_pars[,par_idx,,,1] <- blocks_srv_sel_pars[par_idx]
  il$par$ln_srv_q[] <- log(blocks_srv_q)

  # the deviations start at zero
  expect_equal(range(il$par$ln_fishsel_devs), c(0, 0))
  expect_equal(range(il$par$ln_fish_q_devs), c(0, 0))
  expect_equal(range(il$par$ln_srv_q_devs), c(0, 0))
  at_zero <- blocks_report(il)

  # a deviation at zero still has a density, so those three terms and their sum are set aside
  own_penalties <- c("sel_nLL", "fish_q_nLL", "srv_q_nLL", "jnLL")
  expect_setequal(names(at_zero), names(blocks_constant))
  for(quant_name in setdiff(names(blocks_constant), own_penalties)) {
    expect_equal(at_zero[[quant_name]], blocks_constant[[quant_name]], tolerance = 1e-10, label = paste(quant_name, "with deviations at zero"))
  } # end quant_name loop
  expect_equal(at_zero$jnLL - blocks_constant$jnLL,
               (at_zero$sel_nLL - blocks_constant$sel_nLL) + (at_zero$fish_q_nLL - blocks_constant$fish_q_nLL) + (at_zero$srv_q_nLL - blocks_constant$srv_q_nLL),
               tolerance = 1e-8)

  # and a deviation away from zero moves its own year
  il$par$ln_srv_q_devs[,4,1] <- 0.3
  moved <- blocks_report(il)
  srv_q_ratio <- moved$srv_q[,,1] / at_zero$srv_q[,,1]
  expect_equal(srv_q_ratio[,4], rep(exp(0.3), blocks_n_regions), tolerance = 1e-10)
  expect_equal(srv_q_ratio[,-4], array(data = 1, dim = c(blocks_n_regions, blocks_n_yrs - 1)), tolerance = 1e-10)

})
