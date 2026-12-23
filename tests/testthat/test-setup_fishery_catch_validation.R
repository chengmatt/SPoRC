# Estimating discard mortality deviations without a penalty warns, and fixing them with one is an
# error, since a fixed deviation has nothing for the penalty to act on.

library(SPoRC)
library(testthat)

# The Deviation Setting against the Penalty ----------------------------------

# Minimal input_list accepted by Setup_Mod_Catch_and_F, where only the dimensions and
# the catch arrays are needed to reach the validation block and the mapping calls.
make_catch_input_list <- function(n_pop = 1, n_regions = 1, n_yrs = 3, n_seas = 1, n_fish_fleets = 1) {
  list(
    data = list(
      n_pop = n_pop,
      n_regions = n_regions,
      years = 1:n_yrs,
      n_seas = n_seas,
      n_fish_fleets = n_fish_fleets
    ),
    par = list(),
    map = list(),
    verbose = FALSE,
    store_config = FALSE
  )
}

# the setup call raises several unrelated warnings about fixed parameters with no starting
# values, so every warning is collected rather than relying on the order they arrive in
collect_warnings <- function(expr) {
  warns <- character(0)
  withCallingHandlers(
    force(expr),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  warns
}

run_setup <- function(dmr_dev_spec, Use_dmr_pen, n_yrs = 3) {
  il <- make_catch_input_list(n_yrs = n_yrs)
  dims <- c(il$data$n_regions, n_yrs, il$data$n_seas, il$data$n_fish_fleets)
  Setup_Mod_Catch_and_F(
    input_list = il,
    ObsCatch = array(100, dim = dims),
    UseCatch = array(1, dim = dims),
    Use_dmr_pen = Use_dmr_pen,
    dmr_dev_spec = dmr_dev_spec
  )
}

dmr_pen_msg <- "dmr_dev_spec is 'est_all' but Use_dmr_pen is 0"

test_that("estimating dmr deviations with no penalty warns", {
  warns <- collect_warnings(run_setup(dmr_dev_spec = "est_all", Use_dmr_pen = 0))
  expect_true(any(grepl(dmr_pen_msg, warns, fixed = TRUE)))
})

test_that("estimating dmr deviations with a penalty does not warn", {
  warns <- collect_warnings(run_setup(dmr_dev_spec = "est_all", Use_dmr_pen = 1))
  expect_false(any(grepl(dmr_pen_msg, warns, fixed = TRUE)))
})

test_that("fixed dmr deviations with no penalty does not warn", {
  warns <- collect_warnings(run_setup(dmr_dev_spec = "fix", Use_dmr_pen = 0))
  expect_false(any(grepl(dmr_pen_msg, warns, fixed = TRUE)))
})

test_that("fixed dmr deviations with a penalty is an error", {
  expect_error(suppressWarnings(run_setup(dmr_dev_spec = "fix", Use_dmr_pen = 1)),
               "Cannot apply a penalty on deviations that are not estimated")
})

test_that("'est' is not an accepted dmr_dev_spec", {
  # the estimating setting is named "est_all", so checking for "est" would be dead code
  expect_error(suppressWarnings(run_setup(dmr_dev_spec = "est", Use_dmr_pen = 0)),
               "dmr_dev_spec 'est' not recognized")
})

# Observations behind Each Observation Error ----------------------------------

# catch and discards for two populations with one region, season and fleet. each n_obs argument is the
# number of years with data. population one always has data in every year
run_sigma_setup <- function(n_obs_catch = 10,
                            n_obs_catch_pop = 10,
                            n_obs_discard = 10,
                            n_obs_discard_pop = 10,
                            sigmaC_spec = "fix",
                            sigmaC_pop_spec = "fix",
                            sigmaD_spec = "fix",
                            sigmaD_pop_spec = "fix"
                            ) {

  # dimensions
  n_pop <- 2
  n_yrs <- 10
  input_list <- make_catch_input_list(n_pop = n_pop, n_yrs = n_yrs)

  # years with data
  UseCatch <- array(0, dim = c(1, n_yrs, 1, 1))
  UseDiscard <- array(0, dim = c(1, n_yrs, 1, 1))
  UseCatch[1,seq_len(n_obs_catch),1,1] <- 1
  UseDiscard[1,seq_len(n_obs_discard),1,1] <- 1

  # years with population-specific data
  UseCatch_pop <- array(0, dim = c(n_pop, 1, n_yrs, 1, 1))
  UseDiscard_pop <- array(0, dim = c(n_pop, 1, n_yrs, 1, 1))
  UseCatch_pop[1,1,,1,1] <- 1
  UseDiscard_pop[1,1,,1,1] <- 1
  UseCatch_pop[2,1,seq_len(n_obs_catch_pop),1,1] <- 1
  UseDiscard_pop[2,1,seq_len(n_obs_discard_pop),1,1] <- 1

  # setup catch
  input_list <- Setup_Mod_Catch_and_F(
    input_list = input_list,
    ObsCatch = array(100, dim = c(1, n_yrs, 1, 1)),
    UseCatch = UseCatch,
    ObsCatch_pop = 50 * UseCatch_pop,
    UseCatch_pop = UseCatch_pop,
    ObsDiscard = 0.1 * UseDiscard,
    UseDiscard = UseDiscard,
    ObsDiscard_pop = 0.1 * UseDiscard_pop,
    UseDiscard_pop = UseDiscard_pop,
    sigmaC_spec = sigmaC_spec,
    sigmaC_pop_spec = sigmaC_pop_spec,
    sigmaD_spec = sigmaD_spec,
    sigmaD_pop_spec = sigmaD_pop_spec
  )

  return(input_list)

} # end function

test_that("an estimated sigmaC needs enough observations behind it", {

  # zero or one observation cannot inform a standard deviation
  expect_error(suppressWarnings(run_sigma_setup(n_obs_catch = 0, sigmaC_spec = "est_shared_r_y_seas_f")),
               "^sigmaC is specified as .* 1 of them are informed by fewer than 2")
  expect_error(suppressWarnings(run_sigma_setup(n_obs_catch = 1, sigmaC_spec = "est_shared_r_y_seas_f")),
               "^sigmaC is specified as .* 1 of them are informed by fewer than 2")

  # three observations can estimate it, but poorly
  few_warnings <- collect_warnings(run_sigma_setup(n_obs_catch = 3, sigmaC_spec = "est_shared_r_y_seas_f"))
  expect_true(any(grepl("^sigmaC is specified as .* fewer than 5 observations", few_warnings)))

  # nothing to flag when every year is observed
  all_warnings <- collect_warnings(out <- run_sigma_setup(n_obs_catch = 10, sigmaC_spec = "est_shared_r_y_seas_f"))
  expect_false(any(grepl("fewer than|Could not check", all_warnings)))
  expect_equal(nlevels(out$map$ln_sigmaC), 1)

})

test_that("an estimated sigmaC_pop needs enough observations behind it", {

  # zero or one observation cannot inform a standard deviation
  expect_error(suppressWarnings(run_sigma_setup(n_obs_catch_pop = 0, sigmaC_pop_spec = "est_shared_r_y_seas_f")),
               "^sigmaC_pop is specified as .* 1 of them are informed by fewer than 2")
  expect_error(suppressWarnings(run_sigma_setup(n_obs_catch_pop = 1, sigmaC_pop_spec = "est_shared_r_y_seas_f")),
               "^sigmaC_pop is specified as .* 1 of them are informed by fewer than 2")

  # three observations can estimate it, but poorly
  few_warnings <- collect_warnings(run_sigma_setup(n_obs_catch_pop = 3, sigmaC_pop_spec = "est_shared_r_y_seas_f"))
  expect_true(any(grepl("^sigmaC_pop is specified as .* fewer than 5 observations", few_warnings)))

  # nothing to flag when every year is observed
  all_warnings <- collect_warnings(out <- run_sigma_setup(n_obs_catch_pop = 10, sigmaC_pop_spec = "est_shared_r_y_seas_f"))
  expect_false(any(grepl("fewer than|Could not check", all_warnings)))
  expect_equal(nlevels(out$map$ln_sigmaC_pop), 2)  # one per population

})

test_that("an estimated sigmaD needs enough observations behind it", {

  # zero or one observation cannot inform a standard deviation
  expect_error(suppressWarnings(run_sigma_setup(n_obs_discard = 0, sigmaD_spec = "est_shared_r_y_seas_f")),
               "^sigmaD is specified as .* 1 of them are informed by fewer than 2")
  expect_error(suppressWarnings(run_sigma_setup(n_obs_discard = 1, sigmaD_spec = "est_shared_r_y_seas_f")),
               "^sigmaD is specified as .* 1 of them are informed by fewer than 2")

  # three observations can estimate it, but poorly
  few_warnings <- collect_warnings(run_sigma_setup(n_obs_discard = 3, sigmaD_spec = "est_shared_r_y_seas_f"))
  expect_true(any(grepl("^sigmaD is specified as .* fewer than 5 observations", few_warnings)))

  # nothing to flag when every year is observed
  all_warnings <- collect_warnings(out <- run_sigma_setup(n_obs_discard = 10, sigmaD_spec = "est_shared_r_y_seas_f"))
  expect_false(any(grepl("fewer than|Could not check", all_warnings)))
  expect_equal(nlevels(out$map$ln_sigmaD), 1)

})

test_that("an estimated sigmaD_pop needs enough observations behind it", {

  # zero or one observation cannot inform a standard deviation
  expect_error(suppressWarnings(run_sigma_setup(n_obs_discard_pop = 0, sigmaD_pop_spec = "est_shared_r_y_seas_f")),
               "^sigmaD_pop is specified as .* 1 of them are informed by fewer than 2")
  expect_error(suppressWarnings(run_sigma_setup(n_obs_discard_pop = 1, sigmaD_pop_spec = "est_shared_r_y_seas_f")),
               "^sigmaD_pop is specified as .* 1 of them are informed by fewer than 2")

  # three observations can estimate it, but poorly
  few_warnings <- collect_warnings(run_sigma_setup(n_obs_discard_pop = 3, sigmaD_pop_spec = "est_shared_r_y_seas_f"))
  expect_true(any(grepl("^sigmaD_pop is specified as .* fewer than 5 observations", few_warnings)))

  # nothing to flag when every year is observed
  all_warnings <- collect_warnings(out <- run_sigma_setup(n_obs_discard_pop = 10, sigmaD_pop_spec = "est_shared_r_y_seas_f"))
  expect_false(any(grepl("fewer than|Could not check", all_warnings)))
  expect_equal(nlevels(out$map$ln_sigmaD_pop), 2)  # one per population

})
