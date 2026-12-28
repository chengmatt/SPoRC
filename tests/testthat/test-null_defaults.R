# Inputs that are not given default to NULL. Leaving one out, passing NULL and passing NA (the older default) all build
# the same input list, and an input that is needed but left NULL is still refused.

# Setup ----------------------------------------------------------------------

# passes one value to every argument whose default was NA
null_default_input <- function(value, dims = list()) {
  sweep_input(
    dims = dims,
    rec = list(bias_year = value, sgl_seas_spawning_movement = value),
    biol = list(M_prior = value, SizeAgeTrans = value),
    move = list(Fixed_Movement = value),
    tag = list(conv_tagged_fish = value, obs_conv_tag_fish_recap = value, conv_fish_tag_like = value),
    fishsel = list(fish_q_prior = value, fish_q_rw_init_sigma = value),
    srvsel = list(srv_q_prior = value, srv_q_rw_init_sigma = value)
  )
}

# Tests ----------------------------------------------------------------------

test_that("leaving an input NULL builds the same input list as passing NA", {

  for(n_regions in 1:2) {
    dims <- list(n_regions = n_regions, n_fish_fleets = 1)
    with_na <- suppressMessages(suppressWarnings(null_default_input(NA, dims)))
    with_null <- suppressMessages(suppressWarnings(null_default_input(NULL, dims))) # modifyList drops a NULL, so this is the default

    expect_identical(with_null$data, with_na$data)
    expect_identical(with_null$par, with_na$par)
    expect_identical(with_null$map, with_na$map)
  } # end n_regions loop

})

test_that("an explicit NULL is stored as NA rather than dropped from the data list", {

  dims <- list(n_regions = 2, n_fish_fleets = 1)
  il <- suppressMessages(suppressWarnings(sweep_input(dims = dims, stop_after = "biol")))
  move_na <- suppressMessages(Setup_Mod_Movement(il, use_fixed_movement = 1, Fixed_Movement = NA))
  move_null <- suppressMessages(Setup_Mod_Movement(il, use_fixed_movement = 1, Fixed_Movement = NULL))
  expect_identical(move_null$data, move_na$data)
  expect_equal(move_null$data$Fixed_Movement[1,,,1,1,1,1], diag(2)) # no movement

  tag_null <- suppressMessages(Setup_Mod_Tagging(move_null, conv_tagged_fish = NULL, obs_conv_tag_fish_recap = NULL, conv_fish_tag_like = NULL))
  expect_true("conv_tagged_fish" %in% names(tag_null$data))
  expect_true(is.na(tag_null$data$conv_tagged_fish))
  expect_equal(tag_null$data$conv_fish_tag_like, 999) # no tag likelihood

})

test_that("an input that is needed but left NULL is refused", {

  il <- suppressMessages(suppressWarnings(sweep_input(dims = list(n_regions = 1, n_fish_fleets = 1), stop_after = "move")))
  expect_error(suppressMessages(Setup_Mod_Tagging(il, use_conv_fish_tagging = 1, conv_tag_max_liberty = 5)),
               "No data is provided for conv_tagged_fish")
  expect_error(suppressMessages(Setup_Mod_Tagging(il, use_conv_fish_tagging = 1, conv_tag_max_liberty = 5, conv_tagged_fish = 1)),
               "No data is provided for obs_conv_tag_fish_recap")
  expect_error(suppressMessages(suppressWarnings(sweep_input(biol = list(Use_M_prior = 1), stop_after = "biol"))),
               "M_prior is missing required columns")
  expect_error(suppressMessages(suppressWarnings(sweep_input(biol = list(fit_lengths = 1), stop_after = "biol"))), "SizeAgeTrans")
  expect_error(suppressMessages(suppressWarnings(sweep_input(fishsel = list(Use_fish_q_prior = 1), stop_after = "fishsel"))),
               "fish_q_prior is missing required columns")

})

test_that("the bias ramp is refused without all four breakpoints", {

  ramp_input <- function(...) suppressMessages(suppressWarnings(sweep_input(rec = list(...), stop_after = "rec")))
  expect_error(ramp_input(do_rec_bias_ramp = 1), "needs bias_year")
  expect_error(ramp_input(do_rec_bias_ramp = 1, bias_year = NA), "needs bias_year")
  expect_error(ramp_input(do_rec_bias_ramp = 1, bias_year = c(2, 5, 9)), "needs bias_year")
  expect_error(ramp_input(do_rec_bias_ramp = 1, bias_year = c(2, 5, NA, 12)), "needs bias_year")

  expect_equal(ramp_input(do_rec_bias_ramp = 1, bias_year = c(2, 5, 9, 12))$data$bias_year, c(2, 5, 9, 12))
  expect_no_error(ramp_input(do_rec_bias_ramp = 0)) # not needed when the ramp is off

})

test_that("the catchability penalty reads NULL as a walk that starts at zero", {

  ln_q_devs <- array(c(0.2, 0.1, -0.3, 0.4), dim = c(1, 4, 1))
  penalty <- function(...) Get_annual_dev_PE_nLL(ln_q_devs, ln_sigma = matrix(log(0.3)), dev_rho = matrix(0), dev_model = 3,
                                                 map_devs = array(1:4, dim = c(1, 4, 1)), ...)
  by_hand <- -sum(dnorm(c(0.2, diff(ln_q_devs[1,,1])), 0, 0.3, log = TRUE))
  expect_equal(penalty(), by_hand)
  expect_identical(penalty(rw_init_sigma = NULL), penalty(rw_init_sigma = NA))

})
