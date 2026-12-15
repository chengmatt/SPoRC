# Seasonal recruitment proportions shared across populations.
#
# Under rec_seas_prop_spec = "est_shared_pop", each season gets its own parameter and every
# population uses it. The counter was never advanced, so every season once shared parameter 1.

library(SPoRC)
library(testthat)

make_il <- function(n_pop = 2, n_seas = 4, rec_lag = 1, spawn_seas = 1) {
  list(
    data = list(
      n_pop = n_pop,
      n_seas = n_seas,
      use_fixed_rec_seas_prop = 0,
      rec_lag = rec_lag,
      spawn_seas = spawn_seas
    ),
    par = list(rec_seas_prop_pars = array(0, dim = c(n_pop, n_seas - 1))), # last season is the remainder
    map = list()
  )
}

test_that("est_shared_pop gives one parameter per season, shared by every population", {

  il <- SPoRC:::do_rec_seas_prop_mapping(make_il(n_pop = 2, n_seas = 4), "est_shared_pop")
  map_vals <- matrix(as.integer(as.character(il$map$rec_seas_prop_pars)), nrow = 2)

  expect_equal(map_vals[1, ], c(1, 2, 3)) # one parameter per season
  expect_equal(map_vals[2, ], map_vals[1, ]) # second population reuses the first's
  expect_equal(nlevels(il$map$rec_seas_prop_pars), 3)

})

test_that("est_shared_pop estimates fewer parameters than estimating all", {

  shared <- SPoRC:::do_rec_seas_prop_mapping(make_il(n_pop = 3, n_seas = 4), "est_shared_pop")
  all_est <- SPoRC:::do_rec_seas_prop_mapping(make_il(n_pop = 3, n_seas = 4), NULL)

  expect_equal(nlevels(shared$map$rec_seas_prop_pars), 3) # n_seas - 1
  expect_equal(nlevels(all_est$map$rec_seas_prop_pars), 3 * 3) # n_pop * (n_seas - 1)

})

test_that("est_shared_pop still fixes the seasons before spawning under age-0 recruitment", {

  il <- SPoRC:::do_rec_seas_prop_mapping(make_il(n_pop = 2, n_seas = 4, rec_lag = 0, spawn_seas = 3), "est_shared_pop")
  map_vals <- matrix(as.integer(as.character(il$map$rec_seas_prop_pars)), nrow = 2)

  # spawning in season 3 leaves 2 seasons for recruits, so only the first column is free
  expect_equal(map_vals[1, ], c(1, NA, NA))
  expect_equal(map_vals[2, ], c(1, NA, NA))

})
