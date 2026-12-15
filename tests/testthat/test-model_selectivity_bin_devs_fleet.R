# Bin-override deviations read the fleet being built.
#
# ln_*sel_bin_devs is [region, year, bin, sex, fleet]. Get_Selex_Array once passed the whole array
# to Get_Selex, which reads fleet 1, so every fleet took fleet 1's overrides.

library(SPoRC)
library(testthat)

test_that("each fleet's overridden bins take that fleet's own deviations", {

  # dimensions
  n_ages <- 6
  n_yrs <- 3
  n_fleets <- 2

  # logistic selectivity for both fleets, one block
  sel_blocks <- array(1, dim = c(1, n_yrs, n_fleets))
  sel_model <- array(0, dim = c(1, n_yrs, n_fleets))
  fixed_sel_pars <- array(0, dim = c(1, 2, 1, 1, n_fleets)) # region, par, block, sex, fleet
  fixed_sel_pars[1, , 1, 1, 1] <- c(log(3), log(1.2))
  fixed_sel_pars[1, , 1, 1, 2] <- c(log(4), log(0.8))

  # both fleets override the first two ages, with different values by fleet
  bin_dev_bins <- matrix(0, nrow = n_ages, ncol = n_fleets)
  bin_dev_bins[1:2, ] <- 1
  bin_devs <- array(0, dim = c(1, n_yrs, n_ages, 1, n_fleets))
  bin_devs[1, , 1:2, 1, 1] <- log(0.1) # fleet 1
  bin_devs[1, , 1:2, 1, 2] <- log(0.6) # fleet 2

  out <- SPoRC:::Get_Selex_Array(
    selex_type = 0, # age-based
    bins = 1:n_ages,
    sel_blocks = sel_blocks,
    sel_model = sel_model,
    fixed_sel_pars = fixed_sel_pars,
    cont_tv_sel = array(0, dim = c(1, n_fleets)), # no time variation
    ln_seldevs = array(0, dim = c(1, n_yrs, n_ages, 1, n_fleets)),
    use_fixed_sel = c(0, 0),
    sel_input = NULL, # only read for fixed selectivity
    bicubic_Wbin = array(0, dim = c(1, 1, 1, 1, n_fleets)),
    bicubic_Wyr = array(0, dim = c(1, 1, 1, 1, n_fleets)),
    bicubic_binnodes = array(0, dim = c(1, n_yrs, n_fleets)),
    bicubic_yrnodes = array(0, dim = c(1, n_yrs, n_fleets)),
    n_pop = 1,
    n_regions = 1,
    n_yrs = n_yrs,
    n_proj_yrs_devs = 0,
    n_seas = 1,
    n_ages = n_ages,
    n_lens = 1,
    n_sexes = 1,
    n_fleets = n_fleets,
    bin_devs = bin_devs,
    bin_dev_bins = bin_dev_bins
  )

  for(y in 1:n_yrs) {
    expect_equal(out$sel[1, 1, y, 1, 1:2, 1, 1], c(0.1, 0.1), tolerance = 1e-12) # fleet 1
    expect_equal(out$sel[1, 1, y, 1, 1:2, 1, 2], c(0.6, 0.6), tolerance = 1e-12) # fleet 2
  } # end y loop

  # bins that are not overridden keep each fleet's own logistic curve
  expect_false(isTRUE(all.equal(out$sel[1, 1, 1, 1, 3:n_ages, 1, 1], out$sel[1, 1, 1, 1, 3:n_ages, 1, 2])))

})
