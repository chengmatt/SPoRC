# State-space numbers at age with two sexes, where at every state year, age and sex the numbers are the state, and the
# recorded factor is the state over the deterministic prediction (1e-10), for the second sex as well as the first.

# Setup ----------------------------------------------------------------------

# the sweep model with an independent state on ages 2 and older, the state moved off the prediction by known amounts
naa_two_sex_run <- function() {

  dims <- list(n_regions = 1, n_sexes = 2, n_fish_fleets = 1, n_seas = 1, n_yrs = 12, n_ages = 6)

  # a deterministic pass seeds the state over the years
  il0 <- suppressWarnings(suppressMessages(sweep_input(dims = dims)))
  rep0 <- suppressWarnings(suppressMessages(fit_model(il0$data, il0$par, il0$map, do_optim = FALSE, silent = TRUE)))$rep
  seed <- log(array(rep0$NAA[,,1:dims$n_yrs,1,,], dim = c(1, 1, dims$n_yrs, 1, dims$n_ages, 2)))
  il <- suppressWarnings(suppressMessages(sweep_input(dims = dims, biol = list(NAA_re = "iid", NAA_sigma_spec = "fix", M_spec = "fix", ln_NAA = seed))))

  # a different shift in every year, age and sex
  set.seed(3)
  il$par$ln_NAA <- il$par$ln_NAA + array(stats::rnorm(length(il$par$ln_NAA), 0, 0.2), dim = dim(il$par$ln_NAA))

  rep <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep
  list(il = il, rep = rep)
}

# Tests ----------------------------------------------------------------------

test_that("both sexes take their own state and record their own factor", {

  run <- naa_two_sex_run()
  rep <- run$rep
  ln_NAA <- run$il$par$ln_NAA
  state_yrs <- run$il$data$naa_re_yrs
  state_ages <- run$il$data$naa_re_ages

  for(s in 1:2) {

    state <- exp(ln_NAA[1,1,state_yrs,1,state_ages,s])
    predicted <- rep$NAA_pred[1,1,state_yrs,1,state_ages,s]

    expect_equal(rep$NAA[1,1,state_yrs,1,state_ages,s], state, tolerance = 1e-10, label = sprintf("numbers at age, sex %d", s))
    expect_equal(rep$NAA_scalar[1,1,state_yrs,1,state_ages,s], state / predicted, tolerance = 1e-10, label = sprintf("state factor, sex %d", s))

    # the state sits well off the prediction, so a sex left on the prediction would show
    expect_gt(max(abs(log(state / predicted))), 0.2)

  } # end s loop

  # the two sexes were moved by different amounts
  expect_gt(max(abs(rep$NAA_scalar[1,1,state_yrs,1,state_ages,1] / rep$NAA_scalar[1,1,state_yrs,1,state_ages,2] - 1)), 0.1)

})
