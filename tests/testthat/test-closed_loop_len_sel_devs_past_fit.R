# Fishery selectivity at length with iid deviations, drawn in the years a closed loop runs past the fit, where the
# selectivity at age in a closed loop year is the estimation model's at that year's drawn deviations (1e-12),
# found by placing them in the model's first year, since an iid year depends on its own deviations alone.

library(SPoRC)
library(testthat)

test_that("selectivity at length in a closed loop year is the estimation model's at the drawn deviations", {

  il <- suppressWarnings(suppressMessages(objective_setup_input(
    n_lens = 12,
    fishsel = list(fish_selex_type = "length", cont_tv_fish_sel = "iid_Fleet_1", fishsel_pe_pars_spec = "fix", fish_sel_devs_spec = "est_all")
  )))
  il$par$fishsel_pe_pars[1,1:2,,1] <- log(0.25)
  obj <- suppressWarnings(fit_model(il$data, il$par, il$map, random = "ln_fishsel_devs", do_optim = FALSE, silent = TRUE))
  n_fit <- length(il$data$years)
  n_closed_loop_yrs <- 3

  closed_loop <- suppressWarnings(suppressMessages(condition_closed_loop_simulations(
    closed_loop_yrs = n_closed_loop_yrs,
    n_sims = 2,
    obj$data,
    obj$parameters,
    obj$mapping,
    sd_rep = list(par.fixed = obj$par, par.random = obj$env$par[obj$env$random]),
    rep = obj$rep,
    random = "ln_fishsel_devs"
  )))
  set.seed(21)
  sim_env <- suppressMessages(Setup_sim_env(closed_loop))
  drawn <- sim_env$ln_fishsel_devs_proj # [region, closed loop year, slot, sex, fleet, replicate]
  expect_equal(dim(drawn)[2], n_closed_loop_yrs)

  largest_move <- 0 # how far a closed loop year's selectivity sits from the last fitted year's
  for(sim in 1:2) {
    for(j in 1:n_closed_loop_yrs) {

      # the estimation model with this closed loop year's deviations in its first year
      pars <- obj$env$parList(par = obj$env$par)
      pars$ln_fishsel_devs[1,1,,1,1] <- drawn[1,j,,1,1,sim]
      em_sel <- suppressWarnings(fit_model(il$data, pars, il$map, random = "ln_fishsel_devs", do_optim = FALSE, silent = TRUE))$rep$fish_sel[1,1,1,1,,1,1]

      om_sel <- sim_env$fish_sel[1,1,n_fit + j,1,,1,1,sim]
      expect_equal(om_sel, em_sel, tolerance = 1e-12, label = sprintf("selectivity at age, closed loop year %d replicate %d", j, sim))

      largest_move <- max(largest_move, max(abs(om_sel - obj$rep$fish_sel[1,1,n_fit,1,,1,1])))

    } # end j loop
  } # end sim loop

  # the draws moved selectivity off the last fitted year's, so years left at the fit would show
  expect_gt(largest_move, 0.05)

  # the fitted years are the fit's
  expect_equal(as.vector(sim_env$fish_sel[1,1,1:n_fit,1,,1,1,2]), as.vector(obj$rep$fish_sel[1,1,1:n_fit,1,,1,1]), tolerance = 1e-12)

})
