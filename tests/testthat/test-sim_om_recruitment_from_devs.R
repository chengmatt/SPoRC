# The operating model working out recruitment itself from the estimation model's deviations, where a self test
# hands it the fitted recruitment, so recruitment, numbers at age and spawning biomass are the estimation model's
# (1e-10), under Beverton-Holt and mean recruitment, with one or two regions, seasons and sexes.

library(SPoRC)
library(testthat)

# Setup ----------------------------------------------------------------------

# the sweep model at nonzero recruitment and initial age deviations, and at uneven recruitment by region
om_rec_input <- function(n_regions, n_seas, n_sexes, rec_model) {

  il <- suppressWarnings(suppressMessages(sweep_input(
    dims = list(n_regions = n_regions, n_sexes = n_sexes, n_fish_fleets = 1, n_seas = n_seas),
    rec = list(rec_model = rec_model, h_spec = "fix")
  )))

  set.seed(9)
  il$par$ln_InitDevs[] <- stats::rnorm(length(il$par$ln_InitDevs), 0, 0.3)
  il$par$ln_RecDevs[] <- stats::rnorm(length(il$par$ln_RecDevs), 0, 0.4)
  if(length(il$par$rec_region_prop_pars) > 0) il$par$rec_region_prop_pars[] <- seq(-0.6, 0.4, length.out = length(il$par$rec_region_prop_pars))

  il
}

# largest relative difference over the cells the estimation model has fish in
om_rec_rel_diff <- function(om_values, em_values) {
  has_fish <- em_values != 0
  max(abs(om_values[has_fish] / em_values[has_fish] - 1))
}

# Tests ----------------------------------------------------------------------

test_that("the operating model's own recruitment and initial ages are the estimation model's", {

  configs <- list(
    list(n_regions = 1, n_seas = 1, n_sexes = 1, rec_model = "bh_rec"),
    list(n_regions = 1, n_seas = 1, n_sexes = 1, rec_model = "mean_rec"),
    list(n_regions = 1, n_seas = 1, n_sexes = 2, rec_model = "bh_rec"),
    list(n_regions = 2, n_seas = 2, n_sexes = 2, rec_model = "bh_rec")
  )

  for(cfg in configs) {

    il <- om_rec_input(cfg$n_regions, cfg$n_seas, cfg$n_sexes, cfg$rec_model)
    run <- lockstep_om(il)
    n_yrs <- length(il$data$years)
    label <- sprintf("%s, %d regions, %d seasons, %d sexes", cfg$rec_model, cfg$n_regions, cfg$n_seas, cfg$n_sexes)

    # take the fitted recruitment away and give the deviations, so the operating model works recruitment out
    sim_list <- run$sim_list
    expect_false(is.null(sim_list$Rec_input), label = paste("the self test hands over recruitment,", label))
    sim_list$Rec_input <- NULL
    sim_list$ln_RecDevs_input <- array(il$par$ln_RecDevs[,,1:n_yrs], dim = c(dim(il$par$ln_RecDevs)[1:2], n_yrs, 1))
    om <- suppressWarnings(suppressMessages(Simulate_Pop_Static(sim_list)))

    expect_lt(om_rec_rel_diff(om$Rec[,,1:n_yrs,1], run$rep$Rec[,,1:n_yrs]), 1e-10, label = paste("recruitment,", label))
    expect_lt(om_rec_rel_diff(om$NAA[,,1:n_yrs,,,,1], run$rep$NAA[,,1:n_yrs,,,]), 1e-10, label = paste("numbers at age,", label))
    expect_lt(om_rec_rel_diff(om$SSB[,,1:n_yrs,1], run$rep$SSB[,,1:n_yrs]), 1e-10, label = paste("spawning biomass,", label))

    # the deviations move recruitment well away from the curve, so reading them wrongly would show
    expect_gt(stats::sd(log(as.numeric(run$rep$Rec[1,1,1:n_yrs]))), 0.2)

  } # end cfg loop

})
