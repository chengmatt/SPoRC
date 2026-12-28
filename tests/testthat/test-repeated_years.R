# Years with the same selectivity curve and the same growth are computed once and copied. The answer has to be the
# one from computing every year, and a year that differs in any way has to be kept separate.

library(SPoRC)
library(testthat)

# estimated selectivity and retention at length, with fleet 1 in two blocks when asked
repeated_years_sel <- function(blocks = paste0("none_Fleet_", 1:2), ...) {
  utils::modifyList(list(
    use_fixed_fish_sel = c(0, 0),
    fish_fixed_sel_pars_spec = rep("est_all", 2),
    fish_sel_blocks = blocks,
    cont_tv_fish_sel = paste0("none_Fleet_", 1:2),
    use_fixed_ret_sel = c(0, 0),
    ret_sel_model = paste0("logist1_Fleet_", 1:2),
    ret_fixed_sel_pars_spec = rep("est_all", 2)
  ), list(...))
}
two_blocks <- c("Block_1_Year_1-3_Fleet_1", "Block_2_Year_4-terminal_Fleet_1", "none_Fleet_2")

test_that("copying repeated years gives the model that computes every year", {

  evaluate <- function() {
    input_list <- suppressWarnings(suppressMessages(ret_len_input(
      fishsel = repeated_years_sel(blocks = two_blocks),
      srvsel = list(srv_selex_type = "length"),
      n_yrs = 6,
      n_proj_yrs_devs = 2
    )))
    # half selected at 35 cm in the first block and 50 cm in the second, inside the length bins
    for(pars in c("fish_fixed_sel_pars", "ret_fixed_sel_pars", "srv_fixed_sel_pars")) {
      input_list$par[[pars]][,1,,,] <- log(35)
      input_list$par[[pars]][,2,,,] <- log(0.15)
      if(dim(input_list$par[[pars]])[3] > 1) input_list$par[[pars]][,1,2,,] <- log(50)
    } # end pars loop
    obj <- fit_model(input_list$data, input_list$par, input_list$map, random = NULL, do_optim = FALSE, silent = TRUE)
    par <- obj$par + 0.03 * sin(seq_along(obj$par))
    list(nLL = obj$fn(par), gradient = as.vector(obj$gr(par)), rep = obj$report(par))
  }

  copied <- evaluate()

  # every year its own, which is how the model was computed before
  own_year <- function(dims) aperm(array(seq_len(dims[2]), dim = dims[c(2, 1, 3)]), c(2, 1, 3))
  local_mocked_bindings(
    get_sel_same_yr = function(n_regions, n_yrs, n_proj_yrs_devs, n_fleets, ...) own_year(c(n_regions, n_yrs + n_proj_yrs_devs, n_fleets)),
    get_age_sel_same_yr = function(key_same_yr, sel_same_yr, ret_same_yr = NULL) own_year(dim(sel_same_yr)),
    .package = "SPoRC"
  )
  computed <- evaluate()

  expect_true(is.finite(copied$nLL))
  expect_identical(copied$nLL, computed$nLL)
  expect_equal(copied$gradient, computed$gradient, tolerance = 1e-12)
  expect_identical(copied$rep, computed$rep)

  # the two blocks differ, so the copy did not run across them
  expect_equal(copied$rep$fish_sel[1,1,1,1,,1,1], copied$rep$fish_sel[1,1,3,1,,1,1])
  expect_gt(max(abs(copied$rep$fish_sel[1,1,3,1,,1,1] - copied$rep$fish_sel[1,1,4,1,,1,1])), 0.05)
})

test_that("a selectivity curve repeats only within a block with nothing varying by year", {

  same_yr <- function(cont = 0, fixed = 0, model = 0, bin_dev_bins = NULL, nselbins = NULL) {
    SPoRC:::get_sel_same_yr(
      sel_blocks = array(c(1, 1, 2, 2, 1), dim = c(1, 5, 1)),
      sel_model = array(model, dim = c(1, 5, 1)),
      cont_tv_sel = array(cont, dim = c(1, 1)),
      use_fixed_sel = fixed,
      bin_dev_bins = bin_dev_bins,
      nselbins = nselbins,
      n_regions = 1,
      n_yrs = 5,
      n_proj_yrs_devs = 2,
      n_fleets = 1
    )[1,,1]
  }

  # projected years take the last year's block
  expect_equal(same_yr(), c(1, 1, 3, 3, 1, 1, 1))

  expect_equal(same_yr(cont = 1), 1:7) # deviations
  expect_equal(same_yr(fixed = 1), 1:7) # input by year
  expect_equal(same_yr(model = 8), 1:7) # spline over years
  expect_equal(same_yr(bin_dev_bins = matrix(c(0, 1), nrow = 2, ncol = 1)), 1:7) # bins replaced by deviations
  expect_equal(same_yr(nselbins = array(c(4, 5, 4, 4, 4), dim = c(1, 5, 1))), c(1, 2, 3, 3, 1, 1, 1)) # plateau bin
})

test_that("size at age repeats under constant growth, and data are compared", {

  expect_equal(SPoRC:::get_key_same_yr(1, TRUE, NULL, NULL, 4), rep(1, 4))
  expect_equal(SPoRC:::get_key_same_yr(1, FALSE, NULL, NULL, 4), 1:4)

  key <- array(0.5, dim = c(1, 1, 4, 1, 2, 3, 1)) # years 1 and 3 the same, as are 2 and 4
  key[,,c(2, 4),,1,2,] <- 0.7
  expect_equal(SPoRC:::get_key_same_yr(0, FALSE, key, NULL, 4), c(1, 2, 1, 2))
  expect_equal(SPoRC:::get_key_same_yr(0, FALSE, NULL, array(key, dim = c(dim(key), 1)), 4), c(1, 2, 1, 2))

  # both have to repeat, and retention too when it is by length
  sel_same_yr <- array(c(1, 1, 1, 1), dim = c(1, 4, 1))
  ret_same_yr <- array(c(1, 2, 1, 2), dim = c(1, 4, 1))
  expect_equal(SPoRC:::get_age_sel_same_yr(c(1, 1, 3, 3), sel_same_yr)[1,,1], c(1, 1, 3, 3))
  expect_equal(SPoRC:::get_age_sel_same_yr(rep(1, 4), sel_same_yr, ret_same_yr)[1,,1], c(1, 2, 1, 2))
})
