# Extracted from test-selex_mean_std.R:81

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
for(option in list(list(name = "none", code = 0), list(name = "all_years", code = 1))) {
    by_name <- mean_std_input(fishsel = list(cont_tv_ret_sel = "2dar1_Fleet_1", retsel_pe_pars_spec = "fix", ret_sel_devs_spec = "est_all", use_fixed_ret_sel = 0,
                                             ret_fixed_sel_pars_spec = "est_all", fish_sel_mean_std = option$name, ret_sel_mean_std = option$name),
                              srvsel = list(srv_sel_mean_std = option$name))
    by_code <- mean_std_input(fishsel = list(cont_tv_ret_sel = "2dar1_Fleet_1", retsel_pe_pars_spec = "fix", ret_sel_devs_spec = "est_all", use_fixed_ret_sel = 0,
                                             ret_fixed_sel_pars_spec = "est_all", fish_sel_mean_std = option$code, ret_sel_mean_std = option$code),
                              srvsel = list(srv_sel_mean_std = option$code))
    expect_identical(by_name$data, by_code$data)
    expect_identical(by_name$par, by_code$par)
    expect_identical(by_name$map, by_code$map)
    expect_identical(c(by_name$data$fish_sel_mean_std, by_name$data$ret_sel_mean_std, by_name$data$srv_sel_mean_std), rep(option$code, 3))
  }
two_fleets <- mean_std_input(srvsel = list(cont_tv_srv_sel = paste0("2dar1_Fleet_", 1:2), srvsel_pe_pars_spec = rep("fix", 2), srv_sel_devs_spec = rep("est_all", 2),
                                             srv_sel_mean_std = c("none", "all_years")), dims = list(n_srv_fleets = 2))
expect_identical(two_fleets$data$srv_sel_mean_std, c(0, 1))
