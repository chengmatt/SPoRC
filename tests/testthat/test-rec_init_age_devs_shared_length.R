# Setup_Mod_Rec under equil_init_age_strc = "stoch_shared_ages" stops with its own message, naming the length
# init_age_devs_shared needs, when the vector is the wrong length.

library(SPoRC)
library(testthat)

test_that("a wrong-length init_age_devs_shared stops with the length it needs", {

  il <- suppressWarnings(suppressMessages(sweep_input(dims = list(n_regions = 1, n_sexes = 1, n_fish_fleets = 1), stop_after = "dim")))
  n_ages <- length(il$data$ages)
  expect_error(
    suppressWarnings(suppressMessages(sweep_input(dims = list(n_regions = 1, n_sexes = 1, n_fish_fleets = 1),
                                                  rec = list(equil_init_age_strc = "stoch_shared_ages", init_age_devs_shared = 1:2)))),
    paste0("init_age_devs_shared must have length n_ages - 1 = ", n_ages - 1, " but has length 2"),
    fixed = TRUE
  )

})
