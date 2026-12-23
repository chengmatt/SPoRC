# Retention and discard mortality at their limits give models that are already known (1e-10), where everything
# retained is the model with no discards, every discard dying is that model's population with its catch split
# into retained and discarded, and no discard dying is the model fished at the retained share of F.

# Setup ----------------------------------------------------------------------

retention_n_regions <- 2
retention_n_yrs <- 11
retention_n_ages <- 7

# sweep model with a fixed retention at age and one discard mortality for every fleet
retention_report <- function(retention_at_age = rep(1, retention_n_ages), logit_dmr = 0, F_multiplier = 1) {

  il <- suppressWarnings(suppressMessages(sweep_input(
    dims = list(n_regions = retention_n_regions, n_sexes = 1, n_fish_fleets = 2, n_yrs = retention_n_yrs, n_ages = retention_n_ages)
  )))

  # fleets fished at different rates
  il$par$ln_F_mean[,,1] <- log(0.09 * F_multiplier)
  il$par$ln_F_mean[,,2] <- log(0.22 * F_multiplier)

  for(a in 1:retention_n_ages) il$data$ret_sel_input[,,,,a,,] <- retention_at_age[a] # share of the catch at age kept
  il$par$logit_dmr_mean[] <- logit_dmr # discard mortality, logit scale

  suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep
}

# a logit of 40 is a discard mortality of one to machine precision, and of minus 40 a mortality of zero
retention_all_die <- 40
retention_none_die <- -40

# everything retained, the model the others reduce to
retention_base <- retention_report()

# Tests ----------------------------------------------------------------------

test_that("with everything retained there are no discards, whatever the discard mortality", {

  base <- retention_base
  expect_equal(range(base$ret_sel), c(1, 1))
  expect_equal(range(base$DAA), c(0, 0))
  expect_equal(range(base$disc_FAA), c(0, 0))
  expect_equal(base$ret_FAA, base$tot_FAA, tolerance = 1e-12)

  for(logit_dmr in c(retention_none_die, 1.3, retention_all_die)) {

    other_dmr <- retention_report(logit_dmr = logit_dmr)
    expect_equal(as.numeric(other_dmr$dmr[1,1,1,1]), stats::plogis(logit_dmr), tolerance = 1e-12)

    # only the discard mortality itself differs
    for(quant_name in setdiff(names(base), "dmr")) {
      expect_equal(other_dmr[[quant_name]], base[[quant_name]], tolerance = 1e-12,
                   label = sprintf("%s at a discard mortality logit of %g", quant_name, logit_dmr))
    } # end quant_name loop

  } # end logit_dmr loop

})

test_that("when every discard dies the population is the fully retained one, and its catch splits into retained and discarded", {

  retention_at_age <- c(0.1, 0.3, 0.5, 0.7, 0.85, 0.95, 1)
  base <- retention_base
  all_die <- retention_report(retention_at_age = retention_at_age, logit_dmr = retention_all_die)

  # a fish caught dies either way, so the population cannot tell retention from discarding
  expect_equal(all_die$tot_FAA, base$tot_FAA, tolerance = 1e-10)
  expect_equal(all_die$NAA, base$NAA, tolerance = 1e-10)
  expect_equal(all_die$SSB, base$SSB, tolerance = 1e-10)

  # retained and discarded catch at age are the retained share and the rest of the fully retained catch
  expect_equal(dim(all_die$CAA), c(1, retention_n_regions, retention_n_yrs, 1, retention_n_ages, 1, 2))
  expect_equal(all_die$CAA + all_die$DAA, base$CAA, tolerance = 1e-10)
  for(a in 1:retention_n_ages) {
    expect_equal(all_die$CAA[,,,,a,,], base$CAA[,,,,a,,] * retention_at_age[a], tolerance = 1e-10, label = sprintf("retained catch at age %d", a))
    expect_equal(all_die$DAA[,,,,a,,], base$CAA[,,,,a,,] * (1 - retention_at_age[a]), tolerance = 1e-10, label = sprintf("discarded catch at age %d", a))
  } # end a loop

})

test_that("when no discard dies the stock is fished at the retained share of F", {

  retained_share <- 0.6
  none_die <- retention_report(retention_at_age = rep(retained_share, retention_n_ages), logit_dmr = retention_none_die)
  fished_less <- retention_report(F_multiplier = retained_share)

  # discards go back alive, so only the retained share of F removes fish
  expect_equal(none_die$tot_FAA, fished_less$tot_FAA, tolerance = 1e-10)
  expect_equal(none_die$NAA, fished_less$NAA, tolerance = 1e-10)
  expect_equal(none_die$CAA, fished_less$CAA, tolerance = 1e-10)
  expect_equal(none_die$PredCatch, fished_less$PredCatch, tolerance = 1e-10)
  expect_lt(max(none_die$DAA), 1e-10 * max(none_die$CAA)) # no dead discards

  # and it is a different stock from the one fished at the full rate
  expect_gt(sum(none_die$NAA[,,retention_n_yrs,,,]) / sum(retention_base$NAA[,,retention_n_yrs,,,]), 1.02)

})

test_that("a discard mortality between zero and one leaves a stock between the two", {

  retention_at_age <- rep(0.6, retention_n_ages)
  none_die <- retention_report(retention_at_age = retention_at_age, logit_dmr = retention_none_die)
  half_die <- retention_report(retention_at_age = retention_at_age, logit_dmr = 0)
  all_die <- retention_report(retention_at_age = retention_at_age, logit_dmr = retention_all_die)

  expect_equal(as.numeric(half_die$dmr[1,1,1,1]), 0.5, tolerance = 1e-12)

  # total F at age is retained F plus the share of discards that die
  expect_equal(half_die$tot_FAA, half_die$ret_FAA + half_die$disc_FAA, tolerance = 1e-12)
  expect_equal(half_die$disc_FAA, half_die$ret_FAA * (1 - 0.6) / 0.6 * 0.5, tolerance = 1e-10)

  # more discards dying leaves fewer fish in the last year
  last_year_numbers <- c(sum(none_die$NAA[,,retention_n_yrs,,,]), sum(half_die$NAA[,,retention_n_yrs,,,]), sum(all_die$NAA[,,retention_n_yrs,,,]))
  expect_gt(last_year_numbers[1], last_year_numbers[2] * 1.01)
  expect_gt(last_year_numbers[2], last_year_numbers[3] * 1.01)

})
