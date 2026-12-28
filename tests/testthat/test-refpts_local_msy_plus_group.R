# Local MSY quantities for two populations with a plus group. The same stock written with 6 ages and with 9 ages,
# where ages 7 to 9 are copies of age 6, gives the same spawning biomass per recruit, equilibrium recruitment and
# yield (1e-10). Two seasons, either spawning season, each movement timing, and movement, mortality, weight and
# selectivity that differ between the last two distinct ages, so the age before the plus group has to be read as itself.

library(SPoRC)
library(testthat)

# Setup ----------------------------------------------------------------------

# the data list the local MSY solver reads, two populations in two regions and two seasons. ages past the sixth
# repeat the sixth
plus_group_data <- function(n_ages, move_timing, spawn_seas) {

  n_pop <- 2
  n_regions <- 2
  n_seas <- 2
  seasdur <- rep(1 / n_seas, n_seas)
  distinct_age <- pmin(1:n_ages, 6)

  natmort <- WAA <- MatAA <- array(0, dim = c(n_pop, n_regions, n_seas, n_ages))
  fish_sel <- array(0, dim = c(n_pop, n_regions, n_seas, n_ages, 1))
  Movement <- Mrate <- array(0, dim = c(n_pop, n_regions, n_regions, n_seas, n_ages)) # [pop, from, to, season, age]

  for(p in 1:n_pop) {
    for(a in 1:n_ages) {

      b <- distinct_age[a]
      for(r in 1:n_regions) {
        natmort[p,r,,a] <- c(0.2, 0.35)[r] * c(1, 1.1)[p] * c(1.5, 1.2, 1, 0.9, 0.8, 0.7)[b] # per year
        WAA[p,r,,a] <- c(0.3, 0.8, 1.4, 2.0, 2.5, 2.9)[b] * c(1, 0.95)[r] # kg
        MatAA[p,r,,a] <- c(0, 0.1, 0.5, 0.9, 1, 1)[b]
        fish_sel[p,r,,a,1] <- c(0.1, 0.4, 0.8, 1, 1, 0.9)[b]
      } # end r loop

      # rates of leaving each region per year, rows summing to zero, and the fractions they give over a season
      leave <- c(0.2 + 0.1 * b, 0.9 - 0.08 * b) * c(1, 0.8)[p]
      rates <- matrix(c(-leave[1], leave[1], leave[2], -leave[2]), nrow = 2, byrow = TRUE)
      for(seas in 1:n_seas) {
        Mrate[p,,,seas,a] <- rates
        Movement[p,,,seas,a] <- t(as.matrix(Matrix::expm(t(rates) * seasdur[seas])))
      } # end seas loop

    } # end a loop
  } # end p loop

  rec_seas_prop <- matrix(0, nrow = n_pop, ncol = n_seas)
  rec_seas_prop[,spawn_seas] <- 1

  data_list <- list(rec_model = 1, t_spawn = 0.3, n_seas = n_seas, seasdur = seasdur, spawn_seas = spawn_seas,
       n_pop = n_pop, n_ages = n_ages, n_regions = n_regions,
       F_fract_flt = array(c(0.6, 0.5, 0.4, 0.5), dim = c(n_regions, n_seas, 1)), # share of the annual F by season
       dmr = array(0, dim = c(n_regions, n_seas, 1)), fish_sel = fish_sel, ret_sel = array(1, dim = dim(fish_sel)),
       natmort = natmort, WAA = WAA, MatAA = MatAA, Movement = Movement, Mrate = Mrate, move_timing = move_timing, expm_nsub = 0,
       is_discard_fleet = array(0, dim = 1), do_recruits_move = 0,
       rec_region_prop = matrix(c(0.7, 0.2, 0.3, 0.8), nrow = 2), sex_ratio_f = matrix(0.5, nrow = 2, ncol = 2), rec_seas_prop = rec_seas_prop,
       h = matrix(c(0.7, 0.8), nrow = 2, ncol = 2), R0 = c(1e6, 6e5), stray_rate = c(0.1, 0.2), newton_steps = 6,
       natal_region = c(1, 2), n_pop_in_region = c(1, 1),
       sgl_seas_spawning_movement = array(rep(diag(2), each = n_pop), dim = c(n_pop, n_regions, n_regions, n_ages)))
  with_landings_inputs(data_list)
}

# Tests ----------------------------------------------------------------------

test_that("a plus group at age 6 gives what three more identical ages give", {

  log_F <- log(c(0.15, 0.25)) # fishing mortality by region

  for(move_timing in c(0, 1, 2)) {
    for(spawn_seas in c(1, 2)) {

      six_ages <- SPoRC:::local_Fmsy_multipop_quantities(log_F, plus_group_data(n_ages = 6, move_timing = move_timing, spawn_seas = spawn_seas))
      nine_ages <- SPoRC:::local_Fmsy_multipop_quantities(log_F, plus_group_data(n_ages = 9, move_timing = move_timing, spawn_seas = spawn_seas))
      label <- sprintf("move_timing %d, spawning in season %d", move_timing, spawn_seas)

      for(quantity in c("SBPR_unfished", "SBPR_fished", "SB0", "SB", "Req_o", "Yield_pr", "Yield_total")) {
        expect_equal(as.numeric(six_ages[[quantity]]), as.numeric(nine_ages[[quantity]]), tolerance = 1e-10, label = paste0(quantity, ", ", label))
      } # end quantity loop

      # fishing takes spawning biomass per recruit well below unfished, and both regions yield
      expect_lt(max(as.numeric(six_ages$SBPR_fished) / as.numeric(six_ages$SBPR_unfished)), 0.7)
      expect_gt(min(as.numeric(six_ages$Yield_pr)), 0)

    } # end spawn_seas loop
  } # end move_timing loop

})

test_that("the movement timing and the spawning season each change the answer", {

  log_F <- log(c(0.15, 0.25))
  yield <- function(move_timing, spawn_seas) {
    as.numeric(SPoRC:::local_Fmsy_multipop_quantities(log_F, plus_group_data(n_ages = 6, move_timing = move_timing, spawn_seas = spawn_seas))$Yield_total)
  }

  # so the settings above are not six copies of one case
  expect_gt(abs(yield(2, 2) / yield(0, 2) - 1), 1e-4)
  expect_gt(abs(yield(2, 2) / yield(2, 1) - 1), 1e-3)

})
