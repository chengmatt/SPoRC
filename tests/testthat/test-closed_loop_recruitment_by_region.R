# The unfished recruitment a closed loop operating model is conditioned on, by region, i.e. the fit's unfished
# recruitment times the region's share of recruits (1e-10), in every fitted and closed loop year and replicate.

library(SPoRC)
library(testthat)

test_that("unfished and initial recruitment are split over regions by the fit's recruitment shares", {

  model <- suppressWarnings(suppressMessages(fitted_small_model(nr = 2, nx = 1)))
  il <- model$il
  il$par$rec_region_prop_pars[] <- 0.7 # an uneven split, a third of recruits to region 1
  rep <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep

  n_closed_loop_yrs <- 3
  n_sims <- 2
  closed_loop <- suppressWarnings(suppressMessages(condition_closed_loop_simulations(
    closed_loop_yrs = n_closed_loop_yrs,
    n_sims = n_sims,
    il$data,
    il$par,
    il$map,
    sd_rep = model$sdrep,
    rep = rep,
    random = NULL
  )))

  n_yrs <- length(il$data$years) + n_closed_loop_yrs
  expect_equal(dim(closed_loop$R0), c(1, 2, n_yrs, n_sims))

  # the shares are uneven, so a share applied the wrong way round or left off would show
  expect_gt(abs(rep$rec_region_prop[1,1] - 0.5), 0.1)
  expect_equal(sum(rep$rec_region_prop[1,]), 1, tolerance = 1e-12)

  for(r in 1:2) {
    by_hand <- rep$R0[1] * rep$rec_region_prop[1,r]
    for(sim in 1:n_sims) {
      expect_equal(closed_loop$R0[1,r,,sim], rep(by_hand, n_yrs), tolerance = 1e-10, label = sprintf("unfished recruitment, region %d replicate %d", r, sim))
      expect_equal(closed_loop$rinit[1,r,sim], rep$rinit[1] * rep$rec_region_prop[1,r], tolerance = 1e-10, label = sprintf("initial recruitment, region %d replicate %d", r, sim))
    } # end sim loop
  } # end r loop

  # summed over regions it is the fit's unfished recruitment
  expect_equal(sum(closed_loop$R0[1,,n_yrs,1]), as.numeric(rep$R0[1]), tolerance = 1e-10)

})
