# The derived quantities reported with uncertainty (log spawning biomass, recruitment, total biomass and the
# unfished series) each have a standard error, are the log of the reported array in the report's order (1e-8),
# and end in the last data year. Fitted on dusky, with the order checked on a three-region model.

library(SPoRC)
library(testthat)
data("dusky_rtmb_model")

# Setup ----------------------------------------------------------------------

# constant the objective adds before taking logs, so a zero cannot reach the log
derived_log_const <- 1e-5

derived_fit <- suppressMessages(fit_model(
  dusky_rtmb_model$data,
  dusky_rtmb_model$parameters,
  dusky_rtmb_model$mapping,
  newton_loops = 1,
  silent = TRUE,
  do_sdrep = TRUE
))

# three regions with different weight at age, evaluated at its starting values, for the order of the values
derived_region_fit <- local({

  n_regions <- 3
  il <- suppressWarnings(suppressMessages(sweep_input(
    dims = list(n_regions = n_regions, n_sexes = 2, n_fish_fleets = 2, n_yrs = 11, n_ages = 7)
  )))

  set.seed(71)
  il$par$ln_RecDevs[] <- stats::rnorm(n = length(il$par$ln_RecDevs), mean = 0, sd = 0.3)
  for(r in 1:n_regions) il$data$WAA[,r,,,,] <- il$data$WAA[,r,,,,] * (0.6 + 0.3 * r) # heavier fish in later regions

  suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))
})

# Tests ----------------------------------------------------------------------

test_that("every derived quantity reported with uncertainty has a finite, positive standard error", {

  sd_rep <- derived_fit$sd_rep
  expect_true(sd_rep$pdHess)

  derived_names <- unique(names(sd_rep$value))
  expect_true(all(c("log_SSB", "log_Rec", "log_Total_Biom", "log_Dynamic_SSB0", "log_Aggregated_SSB") %in% derived_names))
  expect_equal(length(sd_rep$sd), length(sd_rep$value))

  for(derived_name in derived_names) {

    reported <- derived_fit$rep[[sub(pattern = "^log_", replacement = "", x = derived_name)]]
    std_errors <- sd_rep$sd[names(sd_rep$value) == derived_name]

    # one standard error for every value of the reported array
    expect_false(is.null(reported), label = paste("no reported array behind", derived_name))
    expect_equal(length(std_errors), length(reported), label = paste("number of standard errors for", derived_name))
    expect_true(all(is.finite(std_errors)), label = paste("standard errors of", derived_name, "are finite"))
    expect_true(all(std_errors > 0), label = paste("standard errors of", derived_name, "are above zero"))

  } # end derived_name loop

})

test_that("each is the log of the reported array, value for value in the report's order", {

  # the fitted model, at its estimates
  sd_rep <- derived_fit$sd_rep
  for(derived_name in unique(names(sd_rep$value))) {
    reported <- derived_fit$rep[[sub(pattern = "^log_", replacement = "", x = derived_name)]]
    estimates <- sd_rep$value[names(sd_rep$value) == derived_name]
    expect_equal(as.numeric(exp(estimates) - derived_log_const), as.numeric(reported), tolerance = 1e-8, label = paste(derived_name, "on dusky"))
  } # end derived_name loop

  # three regions that differ, where values read out of order would land in the wrong region
  region_rep <- derived_region_fit$rep
  region_values <- RTMB::sdreport(derived_region_fit, ignore.parm.uncertainty = TRUE)$value
  expect_gt(abs(region_rep$SSB[1,3,5] / region_rep$SSB[1,1,5] - 1), 0.1)
  expect_gt(abs(region_rep$SSB[1,1,9] / region_rep$SSB[1,1,5] - 1), 0.01)

  for(derived_name in unique(names(region_values))) {
    reported <- region_rep[[sub(pattern = "^log_", replacement = "", x = derived_name)]]
    estimates <- region_values[names(region_values) == derived_name]
    expect_equal(length(estimates), length(reported))
    expect_equal(as.numeric(exp(estimates) - derived_log_const), as.numeric(reported), tolerance = 1e-8, label = paste(derived_name, "with three regions"))
  } # end derived_name loop

  # region by year for spawning biomass, so the fourth value is region one in year two
  log_SSB <- region_values[names(region_values) == "log_SSB"]
  expect_equal(as.numeric(exp(log_SSB[4]) - derived_log_const), region_rep$SSB[1,1,2], tolerance = 1e-8)
  expect_false(isTRUE(all.equal(as.numeric(exp(log_SSB[4]) - derived_log_const), region_rep$SSB[1,2,1], tolerance = 1e-6)))

})

test_that("the last spawning biomass, recruitment and total biomass are the last data year's", {

  data <- derived_fit$data
  rep <- derived_fit$rep
  sd_rep <- derived_fit$sd_rep
  n_yrs <- length(data$years)
  n_ages <- length(data$ages)

  # a value per data year, where numbers at age run one year past the data
  expect_equal(sum(names(sd_rep$value) == "log_SSB"), n_yrs)
  expect_equal(sum(names(sd_rep$value) == "log_Rec"), n_yrs)
  expect_equal(dim(rep$NAA)[3], n_yrs + 1)

  # spawning biomass summed by hand from a year's numbers at age, with one sex, spawning at the start of the year
  expect_equal(data$n_sexes, 1)
  expect_equal(as.numeric(data$t_spawn), 0)
  ssb_by_hand <- function(naa_year, biology_year) {
    ssb <- 0
    for(a in 1:n_ages) ssb <- ssb + rep$NAA[1,1,naa_year,1,a,1] * data$WAA[1,1,biology_year,1,a,1] * data$MatAA[1,1,biology_year,1,a,1]
    ssb * 0.5 # half the stock is female
  }

  # the last estimate is the last data year's, and not the year after or the year before
  last_log_SSB <- utils::tail(sd_rep$value[names(sd_rep$value) == "log_SSB"], n = 1)
  last_SSB <- as.numeric(exp(last_log_SSB) - derived_log_const)
  expect_equal(last_SSB, ssb_by_hand(naa_year = n_yrs, biology_year = n_yrs), tolerance = 1e-8)
  expect_gt(abs(last_SSB / ssb_by_hand(naa_year = n_yrs + 1, biology_year = n_yrs) - 1), 1e-3)
  expect_gt(abs(last_SSB / ssb_by_hand(naa_year = n_yrs - 1, biology_year = n_yrs - 1) - 1), 1e-3)

  # recruitment is the first age in that year's numbers
  last_log_Rec <- utils::tail(sd_rep$value[names(sd_rep$value) == "log_Rec"], n = 1)
  expect_equal(as.numeric(exp(last_log_Rec) - derived_log_const), rep$NAA[1,1,n_yrs,1,1,1], tolerance = 1e-8)

  # and the labeled series ends on the last year of data
  ssb_series <- as.data.frame(derived_fit, what = "SSB")
  expect_equal(nrow(ssb_series), n_yrs)
  expect_equal(as.numeric(as.character(ssb_series$Year[nrow(ssb_series)])), max(data$years))
  expect_equal(ssb_series$value[nrow(ssb_series)], last_SSB, tolerance = 1e-8)

})

test_that("with one region the stock total has the region's estimate and standard error", {

  sd_rep <- derived_fit$sd_rep
  expect_equal(derived_fit$data$n_regions, 1)

  expect_equal(as.numeric(sd_rep$value[names(sd_rep$value) == "log_Aggregated_SSB"]),
               as.numeric(sd_rep$value[names(sd_rep$value) == "log_SSB"]), tolerance = 1e-10)
  expect_equal(as.numeric(sd_rep$sd[names(sd_rep$value) == "log_Aggregated_SSB"]),
               as.numeric(sd_rep$sd[names(sd_rep$value) == "log_SSB"]), tolerance = 1e-8)
  expect_equal(as.numeric(sd_rep$sd[names(sd_rep$value) == "log_Dynamic_Aggregated_SSB0"]),
               as.numeric(sd_rep$sd[names(sd_rep$value) == "log_Dynamic_SSB0"]), tolerance = 1e-8)

  # total biomass and spawning biomass are different quantities with different uncertainty
  expect_false(isTRUE(all.equal(as.numeric(sd_rep$sd[names(sd_rep$value) == "log_Total_Biom"]),
                                as.numeric(sd_rep$sd[names(sd_rep$value) == "log_SSB"]), tolerance = 1e-4)))

})
