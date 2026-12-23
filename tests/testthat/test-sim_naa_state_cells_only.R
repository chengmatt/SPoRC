# The operating model given a fit's numbers-at-age state reproduces the fit (1e-10) when the state covers only some
# ages or every season, i.e. numbers at age, their prediction, spawning biomass and catch. Cells outside the state hold
# the starting value of ln_NAA, which is not their prediction, so reading an innovation there would show.

library(SPoRC)
library(testthat)

# Setup ----------------------------------------------------------------------

# the sweep model with an independent state, its state cells moved off the deterministic numbers by known amounts
naa_cells_run <- function(n_seas, biol_extra) {

  dims <- list(n_regions = 1, n_sexes = 1, n_fish_fleets = 1, n_seas = n_seas, n_yrs = 10, n_ages = 6)
  il <- suppressWarnings(suppressMessages(sweep_input(dims = dims, biol = utils::modifyList(list(NAA_re = "iid", NAA_sigma_spec = "fix", M_spec = "fix"), biol_extra))))

  # only the state cells are moved. every other cell of ln_NAA keeps the setup's starting value
  rep_det <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep
  state_yrs <- il$data$naa_re_yrs
  state_seas <- il$data$naa_re_seas
  state_ages <- il$data$naa_re_ages
  set.seed(3)
  il$par$ln_NAA[1,1,state_yrs,state_seas,state_ages,1] <- log(rep_det$NAA[1,1,state_yrs,state_seas,state_ages,1]) +
    stats::rnorm(length(state_yrs) * length(state_seas) * length(state_ages), 0, 0.1)

  lockstep_om(il)
}

# Tests ----------------------------------------------------------------------

test_that("the operating model reads innovations only where the fit applies the state", {

  configs <- list(
    list(n_seas = 1, biol_extra = list(), label = "one season, ages 2 and older"),
    list(n_seas = 1, biol_extra = list(NAA_re_ages = 3:6), label = "one season, ages 3 and older"),
    list(n_seas = 2, biol_extra = list(), label = "two seasons, state in season 1"),
    list(n_seas = 2, biol_extra = list(NAA_re_seasons = "all"), label = "two seasons, state in both"),
    list(n_seas = 2, biol_extra = list(NAA_re_seasons = "all", NAA_re_ages = 3:6), label = "two seasons, state in both, ages 3 and older")
  )

  for(cfg in configs) {

    run <- naa_cells_run(cfg$n_seas, cfg$biol_extra)
    om <- run$om
    rep <- run$rep
    data <- run$il$data
    n_yrs <- length(data$years)

    diffs <- lockstep_diffs(run)
    expect_lt(diffs[["NAA"]], 1e-10, label = paste("numbers at age,", cfg$label))
    expect_lt(diffs[["SSB"]], 1e-10, label = paste("spawning biomass,", cfg$label))
    expect_lt(diffs[["Catch"]], 1e-10, label = paste("catch,", cfg$label))

    # the prediction the state is measured against, in every season the state sits in
    om_pred <- array(om$NAA_pred[1,1,data$naa_re_yrs,data$naa_re_seas,data$naa_re_ages,1,1], dim = c(length(data$naa_re_yrs), length(data$naa_re_seas), length(data$naa_re_ages)))
    em_pred <- array(rep$NAA_pred[1,1,data$naa_re_yrs,data$naa_re_seas,data$naa_re_ages,1], dim = dim(om_pred))
    expect_equal(om_pred, em_pred, tolerance = 1e-10, label = paste("predicted numbers at age,", cfg$label))

    # ages outside the state stay on their prediction in the fit, though ln_NAA there is far from it
    outside_ages <- setdiff(2:6, data$naa_re_ages)
    if(length(outside_ages) > 0) {
      expect_gt(max(abs(run$il$par$ln_NAA[1,1,n_yrs,1,outside_ages,1] - log(rep$NAA[1,1,n_yrs,1,outside_ages,1]))), 0.05)
    }

    # the state sits off the prediction, so a state left out would show
    expect_gt(max(abs(log(rep$NAA_scalar[1,1,data$naa_re_yrs,data$naa_re_seas,data$naa_re_ages,1]))), 0.1)

  } # end cfg loop

})
