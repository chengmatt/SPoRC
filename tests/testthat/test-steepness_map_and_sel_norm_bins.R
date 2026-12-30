# Whether steepness is estimated under each recruitment model, and the bins the log-scale
# non-parametric selectivity averages over, with its default.

library(SPoRC)
library(testthat)

test_that("steepness is off under mean recruitment and estimated under a curve", {

  base <- Setup_Mod_Dim(
    years = 1:20,
    ages = 1:10,
    lens = NA,
    n_regions = 1,
    n_sexes = 1,
    n_fish_fleets = 1,
    n_srv_fleets = 1,
    n_seas = 1,
    n_pop = 1,
    natal_region = 1,
    verbose = FALSE
  )
  for(rec_model in c("mean_rec", "bh_rec", "ricker_rec")) {
    input_list <- suppressWarnings(Setup_Mod_Rec(
      input_list = base,
      rec_model = rec_model,
      rec_lag = 1,
      SR_ref_yr = 1,
      h_spec = "est_shared_pop_r",
      init_age_strc = 1,
      equil_init_age_strc = 2,
      t_spawn = 0,
      use_rinit = 0
    ))
    expect_equal(all(is.na(input_list$map$steepness_h)), rec_model == "mean_rec", info = rec_model)
  } # end rec_model loop

})

test_that("sel_norm_bins sets which bins the nonparlog standardization averages over", {

  pars <- c(-1.2, -0.4, 0.1, 0.5, 0.7, 0.75, 0.7, 0.6, 0.4, 0.2)
  bins <- seq_along(pars)
  sel <- function(nb) SPoRC:::Get_Selex(
    Selex_Model = 9,
    TimeVary_Model = 0,
    pars = pars,
    ln_seldevs = NULL,
    Region = 1,
    Year = 1,
    Bin = bins,
    Sex = 1,
    sel_norm_bins = nb
  )

  # Not supplying a window averages over every bin, which is the behavior the
  # argument replaced.
  expect_equal(as.vector(sel(NULL)), exp(pars) / mean(exp(pars)))
  expect_equal(mean(as.vector(sel(NULL))), 1)
  expect_equal(as.vector(sel(integer(0))), as.vector(sel(NULL)))
  expect_equal(as.vector(sel(bins)), as.vector(sel(NULL)))

  # A window makes the mean one over that window, not over the whole range, and
  # every bin is rescaled by the same constant.
  win <- 4:8
  s <- as.vector(sel(win))
  expect_equal(mean(s[win]), 1)
  expect_false(isTRUE(all.equal(mean(s), 1)))
  expect_equal(s / as.vector(sel(NULL)), rep(s[1] / as.vector(sel(NULL))[1], length(bins)))

})

test_that("a non-parametric fleet reads one parameter per bin when another fleet has more", {

  pars <- c(-1.2, -0.4, 0.1, 0.5, 0.7)
  for(form in c(5, 9, 10)) {
    sel <- function(pars) Get_Selex(Selex_Model = form, TimeVary_Model = 0, pars = pars, ln_seldevs = NULL, Region = 1, Year = 1, Bin = 1:5, Sex = 1)
    expect_equal(sel(c(pars, 0, 0)), sel(pars), info = paste("form", form))
  } # end form loop

})

test_that("sel_norm_bins defaults to every bin through the setup functions", {

  il <- Setup_Mod_Dim(
    years = 1:5,
    ages = 1:8,
    lens = NA,
    n_regions = 1,
    n_sexes = 1,
    n_fish_fleets = 1,
    n_srv_fleets = 1,
    n_seas = 1,
    n_pop = 1,
    natal_region = 1,
    verbose = FALSE
  )
  il <- SPoRC:::setup_sel_norm_bins(il, NULL, prefix = "srv", n_fleets = 1, bins = 8)
  expect_equal(dim(il$data$srv_sel_norm_bins), c(8L, 1L))
  expect_true(all(il$data$srv_sel_norm_bins == 1))

  il <- SPoRC:::setup_sel_norm_bins(il, list(3:6), prefix = "fish", n_fleets = 1, bins = 8)
  expect_equal(which(il$data$fish_sel_norm_bins[, 1] == 1), 3:6)

  expect_error(SPoRC:::setup_sel_norm_bins(il, list(3:20), prefix = "fish", n_fleets = 1, bins = 8),
               "outside 1:8")
  expect_error(SPoRC:::setup_sel_norm_bins(il, list(integer(0)), prefix = "fish", n_fleets = 1, bins = 8),
               "at least one bin")
  expect_error(SPoRC:::setup_sel_norm_bins(il, list(1:3, 1:3), prefix = "fish", n_fleets = 1, bins = 8),
               "one element per fleet")

})
