# Checks that a categorical option given as its integer code builds the same model as its name,
# and that an unknown code stops with the option's name.

test_that("names and integer codes build the same model", {

  # one option from each setup stage, as name and as code
  # (rw recruitment warns about sigmaR and R0, which is not what this checks)
  by_name <- suppressWarnings(sweep_input(
    rec = list(RecDevs_model = "rw"),
    biol = list(growth_cv_type = "age", NAA_re = "iid"),
    catch = list(Fdev_model = "ar1"),
    fishidx = list(fish_idx_type = rep("abd", 5), FishAgeComps_LikeType = rep("Dirichlet-Multinomial", 5)),
    srvidx = list(srv_idx_type = "abd"),
    fishsel = list(fish_q_type = rep("geo", 5))
  ))
  by_code <- suppressWarnings(sweep_input(
    rec = list(RecDevs_model = 2),
    biol = list(growth_cv_type = 1, NAA_re = 1),
    catch = list(Fdev_model = 3),
    fishidx = list(fish_idx_type = rep(0, 5), FishAgeComps_LikeType = rep(1, 5)),
    srvidx = list(srv_idx_type = 0),
    fishsel = list(fish_q_type = rep(2, 5))
  ))

  expect_identical(by_name$data, by_code$data)
  expect_identical(by_name$par, by_code$par)
  expect_identical(by_name$map, by_code$map)
})

test_that("move_type and move_timing take names", {

  by_name <- sweep_input(move = list(move_timing = "mortality_first"))
  by_code <- sweep_input(move = list(move_timing = 1))
  expect_identical(by_name$data, by_code$data)
  expect_identical(by_name$data$move_timing, 1)
})

test_that("an unknown code names the option", {

  expect_error(suppressWarnings(sweep_input(catch = list(Fdev_model = 7))), "Fdev_model was given code 7")
  expect_error(suppressWarnings(sweep_input(biol = list(growth_model = 4))), "growth_model was given code 4")
})
