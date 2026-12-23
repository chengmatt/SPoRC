# Steepness and the recruitment lag, read off the fitted model's own recruitment (1e-10). A spawning biomass at
# 0.2 of unfished gives h times R0, one at unfished gives R0, and a change to spawning biomass in a year first
# reaches recruitment rec_lag years on. Unfished spawning biomass is a hand sum under age-varying mortality.

# Setup ----------------------------------------------------------------------

rec_lag_n_yrs <- 12
rec_lag_n_ages <- 7
rec_lag_natmort_at_age <- c(0.45, 0.38, 0.31, 0.25, 0.2, 0.16, 0.13) # per year, a different value at every age

# sweep model with one region, sex and fleet, maturity in one year multiplied by a chosen factor
rec_lag_input <- function(rec_lag, rec_model = "bh_rec", maturity_multiplier = 1, maturity_year = 1) {

  n_yrs <- rec_lag_n_yrs
  n_ages <- rec_lag_n_ages

  MatAA <- array(data = 0, dim = c(1, 1, n_yrs, 1, n_ages, 1))
  for(a in 1:n_ages) MatAA[,,,,a,] <- 1 / (1 + exp(-(a - 3)))
  if(rec_lag == 0) MatAA[,,,,1,] <- 0 # recruits of the year cannot be mature

  Fixed_natmort <- array(data = 0, dim = c(1, 1, n_yrs, n_ages, 1))
  for(a in 1:n_ages) Fixed_natmort[,,,a,] <- rec_lag_natmort_at_age[a]

  rec_args <- list(rec_model = rec_model, rec_lag = rec_lag)
  if(rec_model != "mean_rec") rec_args$h_spec <- "fix" # steepness kept at the value set below

  il <- suppressWarnings(suppressMessages(sweep_input(
    dims = list(n_regions = 1, n_sexes = 1, n_fish_fleets = 1, n_yrs = n_yrs, n_ages = n_ages),
    rec = rec_args,
    biol = list(MatAA = MatAA, Fixed_natmort = Fixed_natmort)
  )))

  il$par$steepness_h[] <- 1.1 # away from the starting value, about 0.8 on the natural scale

  # maturity changes spawning biomass in its own year and nothing else of that year
  il$data$MatAA[,,maturity_year,,,] <- il$data$MatAA[,,maturity_year,,,] * maturity_multiplier
  il
}

rec_lag_report <- function(...) {
  il <- rec_lag_input(...)
  suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep
}

# unfished spawning biomass summed by hand, with R0 recruits dying at natural mortality, the last age a plus group
rec_lag_unfished_ssb <- function(il) {

  n_ages <- rec_lag_n_ages
  R0 <- as.numeric(exp(il$par$ln_global_R0))

  unfished_naa <- rep(0, n_ages)
  unfished_naa[1] <- R0
  for(a in 2:n_ages) unfished_naa[a] <- unfished_naa[a - 1] * exp(-rec_lag_natmort_at_age[a - 1])
  unfished_naa[n_ages] <- unfished_naa[n_ages] / (1 - exp(-rec_lag_natmort_at_age[n_ages])) # plus group

  unfished_ssb <- 0
  for(a in 1:n_ages) unfished_ssb <- unfished_ssb + unfished_naa[a] * il$data$WAA[1,1,1,1,a,1] * il$data$MatAA[1,1,1,1,a,1]
  unfished_ssb * 0.5 # one sex in the model, so half the stock is female
}

# Tests ----------------------------------------------------------------------

test_that("the model starts at the unfished spawning biomass summed by hand under age-varying mortality", {

  il <- rec_lag_input(rec_lag = 1)
  rep <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep

  expect_equal(dim(rep$SSB), c(1, 1, rec_lag_n_yrs))
  expect_equal(rep$SSB[1,1,1], rec_lag_unfished_ssb(il), tolerance = 1e-10)

})

test_that("recruitment is h R0 from a spawning biomass at 0.2 of unfished, and R0 from the unfished one", {

  spawn_year <- 6 # past the reference year, so the unfished biomass keeps year one's maturity
  il <- rec_lag_input(rec_lag = 1)
  base <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep

  R0 <- as.numeric(exp(il$par$ln_global_R0))
  h <- as.numeric(base$h_trans)
  unfished_ssb <- rec_lag_unfished_ssb(il)

  # fishing has moved the stock off both targets, so neither is met without the maturity change
  expect_gt(abs(base$SSB[1,1,spawn_year] / unfished_ssb - 0.2), 0.05)
  expect_gt(abs(base$SSB[1,1,spawn_year] / unfished_ssb - 1), 0.05)
  expect_gt(h, 0.7)
  expect_lt(h, 0.9)

  # maturity that puts the year's spawning biomass at 0.2 of unfished
  at_fifth <- rec_lag_report(rec_lag = 1, maturity_multiplier = 0.2 * unfished_ssb / base$SSB[1,1,spawn_year], maturity_year = spawn_year)
  expect_equal(at_fifth$SSB[1,1,spawn_year], 0.2 * unfished_ssb, tolerance = 1e-10)
  expect_equal(at_fifth$Rec[1,1,spawn_year + 1], h * R0, tolerance = 1e-10)

  # and at unfished
  at_unfished <- rec_lag_report(rec_lag = 1, maturity_multiplier = unfished_ssb / base$SSB[1,1,spawn_year], maturity_year = spawn_year)
  expect_equal(at_unfished$SSB[1,1,spawn_year], unfished_ssb, tolerance = 1e-10)
  expect_equal(at_unfished$Rec[1,1,spawn_year + 1], R0, tolerance = 1e-10)

  # the Ricker curve passes through R0 at unfished too, and at 0.2 of unfished gives 0.2 (4h / (1 - h))^0.8 R0
  il_ricker <- rec_lag_input(rec_lag = 1, rec_model = "ricker_rec")
  base_ricker <- suppressWarnings(suppressMessages(fit_model(il_ricker$data, il_ricker$par, il_ricker$map, do_optim = FALSE, silent = TRUE)))$rep
  ricker_fifth <- rec_lag_report(rec_lag = 1, rec_model = "ricker_rec", maturity_year = spawn_year,
                                 maturity_multiplier = 0.2 * unfished_ssb / base_ricker$SSB[1,1,spawn_year])
  ricker_unfished <- rec_lag_report(rec_lag = 1, rec_model = "ricker_rec", maturity_year = spawn_year,
                                    maturity_multiplier = unfished_ssb / base_ricker$SSB[1,1,spawn_year])
  expect_equal(ricker_fifth$SSB[1,1,spawn_year], 0.2 * unfished_ssb, tolerance = 1e-10)
  expect_equal(ricker_fifth$Rec[1,1,spawn_year + 1], 0.2 * (4 * h / (1 - h))^0.8 * R0, tolerance = 1e-10)
  expect_equal(ricker_unfished$Rec[1,1,spawn_year + 1], R0, tolerance = 1e-10)

})

test_that("a change to spawning biomass in a year first reaches recruitment rec_lag years on", {

  n_yrs <- rec_lag_n_yrs
  spawn_year <- 6

  for(rec_lag in c(0, 1, 2, 3)) {

    base <- rec_lag_report(rec_lag = rec_lag)
    halved <- rec_lag_report(rec_lag = rec_lag, maturity_multiplier = 0.5, maturity_year = spawn_year)
    label <- sprintf("rec_lag %d", rec_lag)

    # spawning biomass halves in the year whose maturity halved, and no earlier year moves
    expect_equal(halved$SSB[1,1,spawn_year], 0.5 * base$SSB[1,1,spawn_year], tolerance = 1e-10, label = paste("spawning biomass that year,", label))
    expect_equal(halved$SSB[1,1,1:(spawn_year - 1)], base$SSB[1,1,1:(spawn_year - 1)], tolerance = 1e-12, label = paste("earlier spawning biomass,", label))

    # recruitment is untouched until rec_lag years on, and moves in that year
    first_year <- spawn_year + rec_lag
    expect_equal(halved$Rec[1,1,1:(first_year - 1)], base$Rec[1,1,1:(first_year - 1)], tolerance = 1e-12, label = paste("recruitment before the lag,", label))
    expect_gt(abs(halved$Rec[1,1,first_year] / base$Rec[1,1,first_year] - 1), 0.01, label = paste("change in recruitment at the lag,", label))

    # with no feedback inside the lag, the years between still have their old recruitment
    if(rec_lag > 1) {
      between <- (first_year + 1):min(n_yrs, first_year + rec_lag - 1)
      expect_equal(halved$Rec[1,1,between], base$Rec[1,1,between], tolerance = 1e-12, label = paste("recruitment between the lags,", label))
    }

  } # end rec_lag loop

})

test_that("mean recruitment does not answer spawning biomass at any lag", {

  spawn_year <- 6

  for(rec_lag in c(0, 1, 2)) {

    base <- rec_lag_report(rec_lag = rec_lag, rec_model = "mean_rec")
    halved <- rec_lag_report(rec_lag = rec_lag, rec_model = "mean_rec", maturity_multiplier = 0.5, maturity_year = spawn_year)

    expect_equal(halved$SSB[1,1,spawn_year], 0.5 * base$SSB[1,1,spawn_year], tolerance = 1e-10)
    expect_equal(halved$Rec, base$Rec, tolerance = 1e-12, label = sprintf("recruitment under mean recruitment, rec_lag %d", rec_lag))
    expect_equal(halved$NAA, base$NAA, tolerance = 1e-12, label = sprintf("numbers at age under mean recruitment, rec_lag %d", rec_lag))

  } # end rec_lag loop

})
