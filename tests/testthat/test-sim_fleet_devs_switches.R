# Which fleet deviations the operating model draws (exact), i.e. F and discard mortality only when the fit integrates
# them out or F_devs_draw = "all" asks for them, never when their penalty is off or centered, and nothing at all
# when no deviation is estimated.

library(SPoRC)
library(testthat)

# Setup ----------------------------------------------------------------------

# only the settings the switches read, i.e. F and discard mortality deviations estimated under their penalties, no
# time-varying selectivity
fleet_switch_data <- function(...) {
  data <- list(
    Use_F_pen = 1, Wt_F = 1, Fdev_pen_center = 0,
    map_ln_F_devs = array(1:6, dim = c(1, 6, 1, 1)), # [region, year, season, fleet]
    Use_dmr_pen = 1, Wt_D = 1,
    map_logit_dmr_devs = array(1:6, dim = c(1, 6, 1, 1)),
    cont_tv_fish_sel = matrix(0, 1, 1), cont_tv_ret_sel = matrix(0, 1, 1), cont_tv_srv_sel = matrix(0, 1, 1)
  )
  changes <- list(...)
  data[names(changes)] <- changes
  data
}

fleet_switch_pars <- list(ln_F_mean = array(log(0.1), dim = c(1, 1, 1)), ln_F_devs = array(0, dim = c(1, 6, 1, 1)), ln_sigmaF = array(log(0.3), dim = c(1, 1, 1)))

# which of F and discard mortality are drawn, or NULL when the list comes back unchanged
fleet_switch_on <- function(data, random, F_devs_draw) {
  sim_list <- suppressMessages(Setup_Sim_Fleet_Devs(sim_list = list(n_sims = 1), data = data, pars = fleet_switch_pars, random = random, F_devs_draw = F_devs_draw))
  if(is.null(sim_list$fleet_devs_on)) return(NULL)
  unname(sim_list$fleet_devs_on[c("F", "dmr")])
}

# Tests ----------------------------------------------------------------------

test_that("F and discard mortality deviations are drawn when integrated out or asked for", {

  data <- fleet_switch_data()

  # kept as fixed effects and not asked for, so nothing is drawn and the list is unchanged
  expect_null(fleet_switch_on(data, random = NULL, F_devs_draw = "random"))

  # each is drawn when the fit integrates it out
  expect_equal(fleet_switch_on(data, random = "ln_F_devs", F_devs_draw = "random"), c(TRUE, FALSE))
  expect_equal(fleet_switch_on(data, random = "logit_dmr_devs", F_devs_draw = "random"), c(FALSE, TRUE))
  expect_equal(fleet_switch_on(data, random = c("ln_F_devs", "logit_dmr_devs"), F_devs_draw = "random"), c(TRUE, TRUE))

  # "all" draws both though neither is a random effect, and one that is integrated out stays on
  expect_equal(fleet_switch_on(data, random = NULL, F_devs_draw = "all"), c(TRUE, TRUE))
  expect_equal(fleet_switch_on(data, random = "ln_F_devs", F_devs_draw = "all"), c(TRUE, TRUE))

  # the data and parameters the draw reads are stored
  sim_list <- Setup_Sim_Fleet_Devs(sim_list = list(n_sims = 1), data = data, pars = fleet_switch_pars, random = "ln_F_devs")
  expect_equal(sim_list$fleet_dev_data, data)
  expect_equal(names(sim_list$fleet_dev_pars[[1]]), c("ln_F_mean", "ln_F_devs", "ln_sigmaF"))

})

test_that("a deviation with no penalty to draw from, or none estimated, keeps the fit's values", {

  # the discard mortality penalty off, or at zero weight
  expect_equal(fleet_switch_on(fleet_switch_data(Use_dmr_pen = 0), random = NULL, F_devs_draw = "all"), c(TRUE, FALSE))
  expect_equal(fleet_switch_on(fleet_switch_data(Wt_D = 0), random = "logit_dmr_devs", F_devs_draw = "all"), c(TRUE, FALSE))
  expect_message(Setup_Sim_Fleet_Devs(list(n_sims = 1), fleet_switch_data(Use_dmr_pen = 0), fleet_switch_pars, F_devs_draw = "all"), "logit_dmr_devs would be drawn")

  # the F penalty off, at zero weight, or centered on the deviations' own mean
  expect_equal(fleet_switch_on(fleet_switch_data(Use_F_pen = 0), random = "ln_F_devs", F_devs_draw = "all"), c(FALSE, TRUE))
  expect_equal(fleet_switch_on(fleet_switch_data(Wt_F = 0), random = NULL, F_devs_draw = "all"), c(FALSE, TRUE))
  expect_equal(fleet_switch_on(fleet_switch_data(Fdev_pen_center = 1), random = NULL, F_devs_draw = "all"), c(FALSE, TRUE))
  expect_message(Setup_Sim_Fleet_Devs(list(n_sims = 1), fleet_switch_data(Fdev_pen_center = 1), fleet_switch_pars, F_devs_draw = "all"), "centered")

  # no deviation estimated
  none_estimated <- array(NA, dim = c(1, 6, 1, 1))
  expect_equal(fleet_switch_on(fleet_switch_data(map_logit_dmr_devs = none_estimated), random = "logit_dmr_devs", F_devs_draw = "all"), c(TRUE, FALSE))
  expect_null(fleet_switch_on(fleet_switch_data(map_ln_F_devs = none_estimated, map_logit_dmr_devs = none_estimated), random = c("ln_F_devs", "logit_dmr_devs"), F_devs_draw = "all"))

})
