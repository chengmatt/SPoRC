# Semi-parametric fishery selectivity with two populations and two seasons, where averaged over years and ages it is 1
# in each region (1e-10), and every population and season holds the same values, since the deviations are by region.

library(SPoRC)
library(testthat)

test_that("semi-parametric selectivity is scaled to a mean of 1 for every population and season", {

  for(form in "3dmarg") { # every semi-parametric form is scaled by the same lines

    il <- suppressWarnings(suppressMessages(sweep_input(
      dims = list(n_pop = 2, n_regions = 2, natal_region = c(1, 2), n_sexes = 1, n_fish_fleets = 1, n_seas = 2, n_yrs = 6),
      rec = list(rec_dd = "local"),
      fishsel = list(cont_tv_fish_sel = paste0(form, "_Fleet_1"), fish_sel_devs_spec = "est_all", fishsel_pe_pars_spec = "fix")
    )))

    set.seed(5)
    il$par$ln_fishsel_devs[] <- stats::rnorm(length(il$par$ln_fishsel_devs), 0, 0.3)
    fish_sel <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep$fish_sel # [pop, region, year, season, age, sex, fleet]

    for(p in 1:2) {
      for(r in 1:2) {
        for(seas in 1:2) {
          expect_equal(mean(fish_sel[p,r,,seas,,1,1]), 1, tolerance = 1e-10, label = sprintf("%s, mean selectivity of population %d region %d season %d", form, p, r, seas))
        } # end seas loop
        expect_equal(fish_sel[p,r,,2,,1,1], fish_sel[p,r,,1,,1,1], tolerance = 1e-12, label = sprintf("%s, season 2 of population %d region %d", form, p, r))
      } # end r loop
    } # end p loop
    expect_equal(fish_sel[2,,,,,1,1], fish_sel[1,,,,,1,1], tolerance = 1e-12, label = paste(form, "population 2"))

    # the deviations move selectivity from year to year, and differently in the two regions
    expect_gt(stats::sd(fish_sel[1,1,,1,3,1,1]), 0.1)
    expect_gt(max(abs(fish_sel[1,1,,1,,1,1] - fish_sel[1,2,,1,,1,1])), 0.1)

  } # end form loop

})
