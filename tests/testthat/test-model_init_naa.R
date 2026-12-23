# The initial age structure by iterating the annual cycle (init_age_strc 0), where enough passes reach the unfished ages
# worked by hand, and one pass does not. Every option against a long run is in test-init_naa_brute_force.R.

library(testthat)
library(RTMB)

# Unfished, One Population, Region, Sex and Season ---------------------------
make_unfished_single <- function(n_ages = 4, M = 0.2, R0 = 1000) {
  n_pop <- 1
  n_regions <- 1
  n_sexes <- 1
  n_seas <- 1
  n_fish_fleets <- 1

  list(
    n_regions = n_regions,
    n_pop = n_pop,
    n_sexes = n_sexes,
    n_ages = n_ages,
    n_seas = n_seas,
    n_fish_fleets = n_fish_fleets,
    seasdur = 1,
    rec_seas_prop = matrix(1, nrow = n_pop, ncol = n_seas),
    natmort = array(M, dim = c(n_pop, n_regions, n_seas, n_ages, n_sexes)),
    init_F = array(0, dim = c(n_regions, n_seas, n_fish_fleets)),
    dmr = array(0, dim = c(n_regions, n_seas, n_fish_fleets)),
    fish_sel = array(0.5, dim = c(n_pop, n_regions, n_seas, n_ages, n_sexes, n_fish_fleets)),
    ret_sel = array(1, dim = c(n_pop, n_regions, n_seas, n_ages, n_sexes, n_fish_fleets)),
    R0_r = matrix(R0, nrow = n_pop, ncol = n_regions),
    sexratio = array(1, dim = c(n_pop, n_regions, n_sexes)),
    Movement = array(1, dim = c(n_pop, n_regions, n_regions, n_seas, n_ages, n_sexes)),
    do_recruits_move = 0,
    ln_InitDevs = array(0, dim = c(n_pop, n_regions, n_ages - 1))
  )
}

expected_unfished_naa <- function(n_ages, M, R0) {
  naa <- numeric(n_ages)
  naa[1] <- R0
  for (a in 2:(n_ages - 1)) naa[a] <- R0 * exp(-M * (a - 1))
  naa[n_ages] <- naa[n_ages - 1] * exp(-M) / (1 - exp(-M))
  naa
}

test_that("iterating settles on the scalar solution given enough passes", {

  d <- make_unfished_single(n_ages = 4, M = 0.2, R0 = 1000)
  out <- Get_Init_NAA(
    init_age_strc = 0,
    init_iter = 50,
    n_regions = d$n_regions,
    n_pop = d$n_pop,
    n_sexes = d$n_sexes,
    n_ages = d$n_ages,
    n_seas = d$n_seas,
    n_fish_fleets = d$n_fish_fleets,
    seasdur = d$seasdur,
    rec_seas_prop = d$rec_seas_prop,
    natmort = d$natmort,
    init_F = d$init_F,
    dmr = d$dmr,
    fish_sel = d$fish_sel,
    ret_sel = d$ret_sel,
    R0_r = d$R0_r,
    sexratio = d$sexratio,
    Movement = d$Movement,
    do_recruits_move = d$do_recruits_move,
    ln_InitDevs = d$ln_InitDevs
  )

  expected <- expected_unfished_naa(4, 0.2, 1000)
  expect_equal(as.numeric(out[1, 1, , 1]), expected, tolerance = 1e-4)
})

test_that("too few passes have not converged, which is what makes the test above mean something", {

  d <- make_unfished_single(n_ages = 4, M = 0.2, R0 = 1000)
  out <- Get_Init_NAA(
    init_age_strc = 0,
    init_iter = 1,
    n_regions = d$n_regions,
    n_pop = d$n_pop,
    n_sexes = d$n_sexes,
    n_ages = d$n_ages,
    n_seas = d$n_seas,
    n_fish_fleets = d$n_fish_fleets,
    seasdur = d$seasdur,
    rec_seas_prop = d$rec_seas_prop,
    natmort = d$natmort,
    init_F = d$init_F,
    dmr = d$dmr,
    fish_sel = d$fish_sel,
    ret_sel = d$ret_sel,
    R0_r = d$R0_r,
    sexratio = d$sexratio,
    Movement = d$Movement,
    do_recruits_move = d$do_recruits_move,
    ln_InitDevs = d$ln_InitDevs
  )

  expected <- expected_unfished_naa(4, 0.2, 1000)
  # after one iteration the plus group especially has not converged
  expect_false(isTRUE(all.equal(as.numeric(out[1, 1, , 1]), expected, tolerance = 1e-4)))
})
