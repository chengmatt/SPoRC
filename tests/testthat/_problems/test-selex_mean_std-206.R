# Extracted from test-selex_mean_std.R:206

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
il <- set_devs(mean_std_input(fishsel = list(fish_sel_mean_std = "none"), srvsel = list(srv_sel_mean_std = "none")))
peel <- suppressWarnings(suppressMessages(SPoRC:::truncate_yr(j = 2, data = il$data, parameters = il$par, mapping = il$map)))
expect_equal(peel$retro_data$srv_sel_mean_std, 0)
