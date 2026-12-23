# Multiplying unfished recruitment by k multiplies numbers, biomass, catch and indices by k and leaves every
# ratio alone (1e-10), i.e. depletion, selectivity, fishing mortality and the composition likelihoods.
# Fishing mortality is a parameter here, so a larger stock is fished at the same rate.

# Setup ----------------------------------------------------------------------

# report from the sweep model at a chosen unfished recruitment and steepness
scale_R0_report <- function(rec_model, R0_multiplier = 1, steepness_h = 0) {

  n_regions <- 3
  n_yrs <- 11
  n_ages <- 7
  n_sexes <- 2
  n_fish_fleets <- 2

  rec_args <- list(rec_model = rec_model)
  if(rec_model != "mean_rec") rec_args$h_spec <- "fix" # steepness kept at its starting value

  il <- suppressWarnings(suppressMessages(sweep_input(
    dims = list(n_regions = n_regions, n_sexes = n_sexes, n_fish_fleets = n_fish_fleets, n_yrs = n_yrs, n_ages = n_ages),
    rec = rec_args
  )))

  # recruitment and initial age deviations away from zero, so every year and age has its own number
  set.seed(11)
  il$par$ln_RecDevs[] <- stats::rnorm(n = length(il$par$ln_RecDevs), mean = 0, sd = 0.3)
  il$par$ln_InitDevs[] <- stats::rnorm(n = length(il$par$ln_InitDevs), mean = 0, sd = 0.3)

  # fleets fished at different rates, so a fleet read in the wrong place moves the catch
  il$par$ln_F_mean[,,1] <- log(0.08)
  il$par$ln_F_mean[,,2] <- log(0.21)

  il$par$ln_global_R0 <- il$par$ln_global_R0 + log(R0_multiplier)
  il$par$steepness_h[] <- steepness_h

  suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep
}

# quantities in numbers or weight, which follow the size of the stock
scale_R0_absolute <- c("NAA", "NAA0", "SSB", "Total_Biom", "Dynamic_SSB0", "Aggregated_SSB", "Rec",
                       "CAA", "PredCatch", "PredFishIdx", "PredSrvIdx", "SrvIAA")

# rates and likelihoods of proportions, which do not
scale_R0_relative <- c("Fmort", "ZAA", "fish_sel", "srv_sel", "FishAgeComps_nLL", "SrvAgeComps_nLL", "Fmort_nLL", "Rec_nLL")

# each recruitment model at the starting unfished recruitment and at k times it, run once for all tests
scale_R0_multiplier <- 3.7
scale_R0_rec_models <- c("mean_rec", "bh_rec", "ricker_rec")
scale_R0_base <- list()
scale_R0_larger <- list()
for(rec_model in scale_R0_rec_models) {
  scale_R0_base[[rec_model]] <- scale_R0_report(rec_model = rec_model)
  scale_R0_larger[[rec_model]] <- scale_R0_report(rec_model = rec_model, R0_multiplier = scale_R0_multiplier)
} # end rec_model loop

# Tests ----------------------------------------------------------------------

test_that("a stock k times as large has k times the numbers, biomass, catch and indices", {

  for(rec_model in scale_R0_rec_models) {

    base <- scale_R0_base[[rec_model]]
    larger <- scale_R0_larger[[rec_model]]

    for(quant_name in scale_R0_absolute) {
      expect_equal(dim(larger[[quant_name]]), dim(base[[quant_name]]))
      # numbers at age have no recruits in the year after the last, and nothing else is zero
      expect_gt(mean(base[[quant_name]] > 0), 0.9, label = paste("share of", quant_name, "above zero,", rec_model))
      expect_equal(larger[[quant_name]], base[[quant_name]] * scale_R0_multiplier, tolerance = 1e-10,
                   label = paste(quant_name, "of the larger stock,", rec_model))
    } # end quant_name loop

  } # end rec_model loop

})

test_that("a stock k times as large is as depleted, and is fished and fit to its compositions the same", {

  for(rec_model in scale_R0_rec_models) {

    base <- scale_R0_base[[rec_model]]
    larger <- scale_R0_larger[[rec_model]]

    # depletion against the unfished stock of the same year, by region and for the stock as a whole
    expect_equal(larger$SSB / larger$Dynamic_SSB0, base$SSB / base$Dynamic_SSB0, tolerance = 1e-10,
                 label = paste("depletion by region,", rec_model))
    expect_equal(larger$Aggregated_SSB / larger$Dynamic_Aggregated_SSB0, base$Aggregated_SSB / base$Dynamic_Aggregated_SSB0,
                 tolerance = 1e-10, label = paste("depletion of the whole stock,", rec_model))

    # fishing has to have depleted the stock, or equal depletion says nothing
    expect_lt(min(base$SSB / base$Dynamic_SSB0), 0.9)

    for(quant_name in scale_R0_relative) {
      expect_equal(dim(larger[[quant_name]]), dim(base[[quant_name]]))
      expect_equal(larger[[quant_name]], base[[quant_name]], tolerance = 1e-10,
                   label = paste(quant_name, "of the larger stock,", rec_model))
    } # end quant_name loop

  } # end rec_model loop

})

test_that("a catchability k times smaller gives the larger stock the index likelihood of the smaller one", {

  # an index is q times the stock, so q / k on a stock k times as large predicts the same index
  n_yrs <- 11
  n_ages <- 7
  R0_multiplier <- 3.7

  il <- suppressWarnings(suppressMessages(sweep_input(
    dims = list(n_regions = 1, n_sexes = 1, n_fish_fleets = 1, n_yrs = n_yrs, n_ages = n_ages)
  )))
  base <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep

  il$par$ln_global_R0 <- il$par$ln_global_R0 + log(R0_multiplier)
  larger <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep

  il$par$ln_srv_q[] <- il$par$ln_srv_q - log(R0_multiplier)
  il$par$ln_fish_q[] <- il$par$ln_fish_q - log(R0_multiplier)
  rescaled <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep

  # the index likelihoods move with the stock, and come back with the catchability
  expect_gt(max(abs(larger$SrvIdx_nLL - base$SrvIdx_nLL)), 1e-3)
  expect_gt(max(abs(larger$FishIdx_nLL - base$FishIdx_nLL)), 1e-3)
  expect_equal(rescaled$PredSrvIdx, base$PredSrvIdx, tolerance = 1e-10)
  expect_equal(rescaled$PredFishIdx, base$PredFishIdx, tolerance = 1e-10)
  expect_equal(rescaled$SrvIdx_nLL, base$SrvIdx_nLL, tolerance = 1e-10)
  expect_equal(rescaled$FishIdx_nLL, base$FishIdx_nLL, tolerance = 1e-10)

})

test_that("these checks notice a change that is not a change of scale", {

  # steepness changes how recruitment answers depletion, so numbers stop being a multiple and depletion moves
  base <- scale_R0_base[["bh_rec"]]
  steeper <- scale_R0_report(rec_model = "bh_rec", R0_multiplier = scale_R0_multiplier, steepness_h = 2)

  expect_false(isTRUE(all.equal(steeper$NAA, base$NAA * scale_R0_multiplier, tolerance = 1e-6)))
  expect_false(isTRUE(all.equal(steeper$SSB / steeper$Dynamic_SSB0, base$SSB / base$Dynamic_SSB0, tolerance = 1e-6)))

})
