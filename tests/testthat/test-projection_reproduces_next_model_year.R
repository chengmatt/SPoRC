# A projection started from year 11 of a 12 year model, given year 12's fishing mortality and the model's own
# stock recruitment curve, reproduces the model's year 12 (1e-10), i.e. numbers at age in every season, spawning biomass
# and catch, with two regions, one or two seasons, either spawning season, and recruitment at age 0 or a year later.

library(SPoRC)
library(testthat)

# Setup ----------------------------------------------------------------------

# the two region Beverton-Holt sweep model at nonzero recruitment deviations, with year 12's deviation at zero
next_year_model <- function(n_seas, rec_lag, spawn_seas, do_recruits_move) {

  n_yrs <- 12
  n_ages <- 6
  n_regions <- 2

  MatAA <- array(0, dim = c(1, n_regions, n_yrs, n_seas, n_ages, 1))
  for(a in 1:n_ages) MatAA[,,,,a,] <- 1 / (1 + exp(-(a - 3)))
  if(rec_lag == 0) MatAA[,,,,1,] <- 0 # recruits of the year cannot be mature

  # movement fractions [from, to], where 30% of region 1 moves to region 2 each season and 20% comes back
  Fixed_Movement <- array(0, dim = c(1, n_regions, n_regions, n_yrs, n_seas, n_ages, 1))
  for(y in 1:n_yrs) for(seas in 1:n_seas) for(a in 1:n_ages) Fixed_Movement[1,,,y,seas,a,1] <- matrix(c(0.7, 0.3, 0.2, 0.8), nrow = 2, byrow = TRUE)

  rec <- list(rec_model = "bh_rec", h_spec = "fix", rec_lag = rec_lag, t_spawn = 0.4)
  if(n_seas > 1) rec$spawn_seas <- spawn_seas

  il <- suppressWarnings(suppressMessages(sweep_input(
    dims = list(n_regions = n_regions, n_sexes = 1, n_fish_fleets = 1, n_yrs = n_yrs, n_ages = n_ages, n_seas = n_seas),
    rec = rec,
    biol = list(MatAA = MatAA),
    move = list(Fixed_Movement = Fixed_Movement, do_recruits_move = do_recruits_move)
  )))

  set.seed(2)
  il$par$ln_RecDevs[,,1:(n_yrs - 1)] <- stats::rnorm(length(il$par$ln_RecDevs[,,1:(n_yrs - 1)]), 0, 0.3)
  il$par$rec_region_prop_pars[] <- 0.8 # 31% of recruits to region 1, so moved recruits would show
  il$data$bias_correct_pe <- 0 # the projection's curve has no correction either

  rep <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep
  list(data = il$data, rep = rep, n_yrs = n_yrs)
}

# Tests ----------------------------------------------------------------------

test_that("the projection's second year is the model's own next year", {

  configs <- list(
    list(n_seas = 1, rec_lag = 1, spawn_seas = 1, do_recruits_move = 0),
    list(n_seas = 2, rec_lag = 1, spawn_seas = 1, do_recruits_move = 0), # spawning before the last season
    list(n_seas = 2, rec_lag = 1, spawn_seas = 2, do_recruits_move = 1),
    list(n_seas = 1, rec_lag = 0, spawn_seas = 1, do_recruits_move = 0), # recruits at age 0 that stay where they are born
    list(n_seas = 1, rec_lag = 0, spawn_seas = 1, do_recruits_move = 1),
    list(n_seas = 2, rec_lag = 0, spawn_seas = 1, do_recruits_move = 0)
  )

  for(cfg in configs) {

    model <- next_year_model(cfg$n_seas, cfg$rec_lag, cfg$spawn_seas, cfg$do_recruits_move)
    rep <- model$rep
    n_yrs <- model$n_yrs
    label <- sprintf("%d seasons, rec_lag %d, spawning in season %d, recruits move %d", cfg$n_seas, cfg$rec_lag, cfg$spawn_seas, cfg$do_recruits_move)

    # the projection starts from year 11, and is given year 12's annual F by region
    data_to_11 <- model$data
    data_to_11$years <- 1:(n_yrs - 1)
    year_12_F <- list(f_ref_pt = apply(rep$Fmort[,n_yrs,,,drop = FALSE], 1, sum), b_ref_pt = array(1, dim = c(1, 2)))
    inputs <- build_projection_inputs(data = data_to_11, rep = rep, refpts = year_12_F, n_proj_yrs = 2, recruitment_opt = "bh_rec")
    proj <- suppressWarnings(do.call(Do_Population_Projection, c(inputs, list(fmort_opt = "Input"))))

    # projection year 1 replays year 11
    expect_equal(proj$proj_SSB[1,,1], rep$SSB[1,,n_yrs - 1], tolerance = 1e-10, label = paste("year 11 spawning biomass,", label))

    # projection year 2 is year 12
    expect_equal(proj$proj_SSB[1,,2], rep$SSB[1,,n_yrs], tolerance = 1e-10, label = paste("year 12 spawning biomass,", label))
    expect_equal(array(proj$proj_NAA[1,,2,,,1], dim = c(2, cfg$n_seas, 6)), array(rep$NAA[1,,n_yrs,,,1], dim = c(2, cfg$n_seas, 6)),
                 tolerance = 1e-10, label = paste("year 12 numbers at age,", label))
    expect_equal(as.numeric(proj$proj_Catch[1,,2,,1]), as.numeric(rep$PredCatch[1,,n_yrs,,1]), tolerance = 1e-10, label = paste("year 12 catch,", label))

    # year 12's recruits by region, read in the last season so every season's share is in
    recruits_region_1 <- rep$NAA[1,1,n_yrs,cfg$n_seas,1,1] / sum(rep$NAA[1,,n_yrs,cfg$n_seas,1,1])
    if(cfg$do_recruits_move == 0 && cfg$n_seas == 1) expect_equal(recruits_region_1, rep$rec_region_prop[1,1], tolerance = 1e-10, label = paste("recruits stay where they are born,", label))

    # the two regions differ and the stock is not at rest, so a year or region read wrongly would show
    expect_gt(abs(rep$SSB[1,1,n_yrs] / rep$SSB[1,2,n_yrs] - 1), 0.05)
    expect_gt(abs(rep$SSB[1,1,n_yrs] / rep$SSB[1,1,n_yrs - 1] - 1), 1e-4)

  } # end cfg loop

})
