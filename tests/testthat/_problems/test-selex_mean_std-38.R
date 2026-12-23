# Extracted from test-selex_mean_std.R:38

# prequel ----------------------------------------------------------------------
library(SPoRC)
library(testthat)
n_yrs <- 10
n_ages <- 6
mean_std_input <- function(form = "2dar1", fishsel = list(), srvsel = list(), dims = list()) {
  fishsel_base <- list(cont_tv_fish_sel = paste0(form, "_Fleet_1"), fishsel_pe_pars_spec = "fix", fish_sel_devs_spec = "est_all")
  srvsel_base <- list(cont_tv_srv_sel = paste0(form, "_Fleet_1"), srvsel_pe_pars_spec = "fix", srv_sel_devs_spec = "est_all")
  dims_base <- list(n_regions = 1, n_sexes = 1, n_fish_fleets = 1, n_srv_fleets = 1, n_yrs = n_yrs, n_ages = n_ages)
  suppressMessages(suppressWarnings(sweep_input(
    dims = utils::modifyList(dims_base, dims),
    fishsel = utils::modifyList(fishsel_base, fishsel),
    srvsel = utils::modifyList(srvsel_base, srvsel)
  )))
}
mean_std_fit <- function(il, ...) suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE, ...)))
set_devs <- function(il) {
  set.seed(4)
  il$par$ln_fishsel_devs[] <- stats::rnorm(length(il$par$ln_fishsel_devs), 0, 0.3)
  il$par$ln_srvsel_devs[] <- stats::rnorm(length(il$par$ln_srvsel_devs), 0, 0.3)
  il
}

# test -------------------------------------------------------------------------
for(form in c("2dar1", "3dcond", "3dmarg")) {

    off <- set_devs(mean_std_input(form, fishsel = list(fish_sel_mean_std = "none"), srvsel = list(srv_sel_mean_std = "none")))
    on <- set_devs(mean_std_input(form))
    expect_equal(c(off$data$fish_sel_mean_std, off$data$srv_sel_mean_std), c(0, 0))
    expect_equal(c(on$data$fish_sel_mean_std, on$data$ret_sel_mean_std, on$data$srv_sel_mean_std), c(1, 1, 1))

    rep_off <- mean_std_fit(off)$rep
    rep_on <- mean_std_fit(on)$rep

    # by hand
    for(type in c("fish", "srv")) {
      sel_pars <- exp(off$par[[paste0(type, "_fixed_sel_pars")]][1,1:2,1,1,1]) # a50, k
      devs <- off$par[[paste0("ln_", type, "sel_devs")]][1,,,1,1]
      by_hand <- array(0, dim = c(n_yrs, n_ages))
      for(y in 1:n_yrs) for(a in 1:n_ages) by_hand[y,a] <- 1 / (1 + exp(-sel_pars[2] * (a - sel_pars[1]))) * exp(devs[y,a])

      sel_off <- rep_off[[paste0(type, "_sel")]][1,1,1:n_yrs,1,,1,1]
      sel_on <- rep_on[[paste0(type, "_sel")]][1,1,1:n_yrs,1,,1,1]
      expect_equal(sel_off, by_hand, tolerance = 1e-12, label = paste(form, type, "selectivity"))
      expect_equal(sel_on, by_hand / mean(by_hand), tolerance = 1e-12, label = paste(form, type, "scaled selectivity"))
      expect_gt(abs(mean(by_hand) - 1), 0.05) # scaling would show
    } # end type loop

  }
