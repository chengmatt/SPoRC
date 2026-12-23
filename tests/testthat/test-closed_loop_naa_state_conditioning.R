# Conditioning a closed loop on a fit with a state on the numbers at age, where, given the fit's random effects, the
# operating model is handed each state cell's innovation, the fitted state over its prediction on the log scale
# (1e-12). Without them nothing is handed over and a warning says the conditioning years will draw their own.

library(SPoRC)
library(testthat)

test_that("the fit's state innovations are handed to the operating model only when its random effects are given", {

  dims <- list(n_regions = 1, n_sexes = 1, n_fish_fleets = 1, n_seas = 1, n_yrs = 8, n_ages = 6)
  il <- suppressWarnings(suppressMessages(sweep_input(dims = dims, biol = list(NAA_re = "iid", NAA_sigma_spec = "fix", M_spec = "fix"))))
  obj <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, random = "ln_NAA", do_optim = FALSE, silent = TRUE)))

  # the report and parameters with the state at its inner mode
  full <- obj$env$last.par.best
  is_random <- seq_along(full) %in% obj$env$random
  rep <- obj$report(full)
  pars <- obj$env$parList(par = full)
  state_yrs <- il$data$naa_re_yrs
  state_ages <- il$data$naa_re_ages

  condition <- function(par_random) {
    warnings_seen <- character(0)
    closed_loop <- withCallingHandlers(
      suppressMessages(condition_closed_loop_simulations(closed_loop_yrs = 2, n_sims = 2, il$data, pars, il$map,
                                                         sd_rep = list(par.fixed = full[!is_random], par.random = par_random),
                                                         rep = rep, random = "ln_NAA")),
      warning = function(w) {
        warnings_seen <<- c(warnings_seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    list(closed_loop = closed_loop, warnings_seen = warnings_seen)
  }

  # with the random effects, this is the innovation of every state cell, the same in both replicates
  with_re <- condition(full[is_random])
  eta <- with_re$closed_loop$naa_eta_input # [pop, region, fitted year, season, age, sex, replicate]
  expect_equal(dim(eta), c(1, 1, dims$n_yrs, 1, dims$n_ages, 1, 2))
  by_hand <- pars$ln_NAA[1,1,state_yrs,1,state_ages,1] - log(rep$NAA_pred[1,1,state_yrs,1,state_ages,1])
  for(sim in 1:2) expect_equal(eta[1,1,state_yrs,1,state_ages,1,sim], by_hand, tolerance = 1e-12, label = sprintf("state innovations, replicate %d", sim))
  expect_gt(max(abs(by_hand)), 0.1) # the state sits off its prediction
  expect_false(any(grepl("draw their own", with_re$warnings_seen)))

  # without them, there is nothing to read, and the user is told
  without_re <- condition(NULL)
  expect_null(without_re$closed_loop$naa_eta_input)
  expect_true(any(grepl("draw their own", without_re$warnings_seen)))

})
