# Years past the data, for projected deviations or for the projection itself, leave every data year as it was
# (1e-12 at fixed parameters, 1e-8 refit on dusky). The objective grows by the penalty on the projected
# recruitment deviations alone, and the projection's first year is the last data year.

library(SPoRC)
library(testthat)
data("sgl_rg_dusky_data")

# Setup ----------------------------------------------------------------------

proj_n_regions <- 3
proj_n_yrs <- 11
proj_n_ages <- 7
proj_n_devs_yrs <- 5 # years of deviations past the data
proj_n_proj_yrs <- 6 # the last data year and the five after it
proj_sigmaR <- 0.6

# sweep_input and the dusky build, with years of projected deviations asked of Setup_Mod_Dim
proj_devs_dim_call <- list(Setup_Mod_Dim = bquote(function(...) Setup_Mod_Dim(..., n_proj_yrs_devs = .(proj_n_devs_yrs))))
sweep_input_proj_devs <- sweep_input
body(sweep_input_proj_devs) <- do.call(substitute, list(body(sweep_input_proj_devs), proj_devs_dim_call))
dusky_input_proj_devs <- build_goa_dusky_input
body(dusky_input_proj_devs) <- do.call(substitute, list(body(dusky_input_proj_devs), proj_devs_dim_call))

# three regions and two sexes, with recruitment that differs by region and year
proj_input <- function(with_proj_devs) {

  dims <- list(n_regions = proj_n_regions, n_sexes = 2, n_fish_fleets = 2, n_yrs = proj_n_yrs, n_ages = proj_n_ages)
  if(with_proj_devs) il <- suppressWarnings(suppressMessages(sweep_input_proj_devs(dims = dims)))
  if(!with_proj_devs) il <- suppressWarnings(suppressMessages(sweep_input(dims = dims)))

  set.seed(61)
  il$par$ln_RecDevs[1,,1:proj_n_yrs] <- stats::rnorm(n = proj_n_regions * proj_n_yrs, mean = 0, sd = 0.3)
  il$par$ln_sigmaR[] <- log(proj_sigmaR)

  # fleets fished at different rates
  il$par$ln_F_mean[,,1] <- log(0.08)
  il$par$ln_F_mean[,,2] <- log(0.21)

  il
}

proj_report <- function(il) {
  suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep
}

# dims of an array, or the length of a vector
proj_size <- function(reported) {
  if(is.null(dim(reported))) return(length(reported))
  dim(reported)
}

# the model on its data years alone, and with deviation years past them, run once for all tests
proj_plain_il <- proj_input(with_proj_devs = FALSE)
proj_devs_il <- proj_input(with_proj_devs = TRUE)
proj_plain <- proj_report(proj_plain_il)
proj_devs <- proj_report(proj_devs_il)

# and the second of those projected at the terminal F, deviations in the projected years at zero
proj_terminal_F <- proj_report(suppressMessages(Setup_Mod_Projection(proj_devs_il, n_proj_yrs = proj_n_proj_yrs, f_opt = "terminal")))

# reported arrays that run over the deviation years as well
proj_longer_in_years <- c("Movement", "fish_sel", "ret_sel", "srv_sel", "ln_RecDevs", "move_devs", "ln_fishsel_devs", "ln_srvsel_devs", "Rec_nLL", "bias_ramp")

# Tests ----------------------------------------------------------------------

test_that("years of projected deviations lengthen the arrays over years and change no data year", {

  data_yrs <- 1:proj_n_yrs
  expect_equal(dim(proj_plain_il$par$ln_RecDevs), c(1, proj_n_regions, proj_n_yrs))
  expect_equal(dim(proj_devs_il$par$ln_RecDevs), c(1, proj_n_regions, proj_n_yrs + proj_n_devs_yrs))
  expect_setequal(names(proj_devs), names(proj_plain))

  # which reported quantities changed size, and that no other did
  changed_size <- character(0)
  for(quant_name in names(proj_plain)) {
    if(!identical(proj_size(proj_devs[[quant_name]]), proj_size(proj_plain[[quant_name]]))) changed_size <- c(changed_size, quant_name)
  } # end quant_name loop
  expect_setequal(changed_size, proj_longer_in_years)

  # numbers at age still stop one year past the data
  expect_equal(dim(proj_devs$NAA)[3], proj_n_yrs + 1)

  # every quantity of the same size is the same, apart from the objective, which has the new penalty in it
  for(quant_name in setdiff(names(proj_plain), c(proj_longer_in_years, "jnLL"))) {
    expect_equal(proj_devs[[quant_name]], proj_plain[[quant_name]], tolerance = 1e-12, label = paste(quant_name, "with deviation years"))
  } # end quant_name loop

  # and the longer ones are the same over the data years
  expect_equal(proj_devs$Movement[,,,data_yrs,,,], proj_plain$Movement[,,,data_yrs,,,], tolerance = 1e-12)
  expect_equal(proj_devs$fish_sel[,,data_yrs,,,,], proj_plain$fish_sel[,,data_yrs,,,,], tolerance = 1e-12)
  expect_equal(proj_devs$ret_sel[,,data_yrs,,,,], proj_plain$ret_sel[,,data_yrs,,,,], tolerance = 1e-12)
  expect_equal(proj_devs$srv_sel[,,data_yrs,,,,], proj_plain$srv_sel[,,data_yrs,,,,], tolerance = 1e-12)
  expect_equal(proj_devs$ln_RecDevs[,,data_yrs], proj_plain$ln_RecDevs[,,data_yrs], tolerance = 1e-12)
  expect_equal(proj_devs$Rec_nLL[,,data_yrs], proj_plain$Rec_nLL[,,data_yrs], tolerance = 1e-12)
  expect_equal(proj_devs$bias_ramp[data_yrs], proj_plain$bias_ramp, tolerance = 1e-12)

})

test_that("the objective grows by the penalty on the projected recruitment deviations and nothing else", {

  devs_yrs <- proj_n_yrs + 1:proj_n_devs_yrs

  # a deviation of zero under the full bias correction, for each region and projected year
  penalty_at_zero <- -stats::dnorm(x = 0, mean = -proj_sigmaR^2 / 2, sd = proj_sigmaR, log = TRUE)
  expect_equal(proj_devs$Rec_nLL[1,,devs_yrs], array(data = penalty_at_zero, dim = c(proj_n_regions, proj_n_devs_yrs)), tolerance = 1e-10)
  expect_equal(proj_devs$jnLL - proj_plain$jnLL, proj_n_regions * proj_n_devs_yrs * penalty_at_zero, tolerance = 1e-8)

  # deviations away from zero in the projected years
  il <- proj_devs_il
  set.seed(67)
  il$par$ln_RecDevs[1,,devs_yrs] <- stats::rnorm(n = proj_n_regions * proj_n_devs_yrs, mean = 0, sd = 0.4)
  moved <- proj_report(il)

  # move their own penalty, the objective by as much, and no data year
  for(quant_name in setdiff(names(proj_devs), c("ln_RecDevs", "Rec_nLL", "jnLL"))) {
    expect_equal(moved[[quant_name]], proj_devs[[quant_name]], tolerance = 1e-12, label = paste(quant_name, "with projected deviations away from zero"))
  } # end quant_name loop
  expect_equal(moved$Rec_nLL[,,1:proj_n_yrs], proj_devs$Rec_nLL[,,1:proj_n_yrs], tolerance = 1e-12)
  expect_true(all(moved$Rec_nLL[1,,devs_yrs] != proj_devs$Rec_nLL[1,,devs_yrs]))
  expect_equal(moved$jnLL - proj_devs$jnLL, sum(moved$Rec_nLL[1,,devs_yrs]) - sum(proj_devs$Rec_nLL[1,,devs_yrs]), tolerance = 1e-8)

})

test_that("a projection inside the model adds its own quantities and changes no other", {

  no_fishing <- array(data = 0, dim = c(proj_n_regions, proj_n_proj_yrs))
  at_terminal_F <- proj_terminal_F
  at_no_fishing <- proj_report(suppressMessages(Setup_Mod_Projection(proj_devs_il, n_proj_yrs = proj_n_proj_yrs, f_opt = "input", f_input = no_fishing)))

  # recruitment at its mean needs no deviation years, so this one starts from the model on its data years alone
  at_mean_rec <- proj_report(suppressMessages(Setup_Mod_Projection(proj_plain_il, n_proj_yrs = proj_n_proj_yrs, f_opt = "terminal", rec_opt = "mean")))

  # everything new is named as the projection's
  new_names <- setdiff(names(at_terminal_F), names(proj_devs))
  expect_true(all(c("proj_NAA", "proj_SSB", "proj_Catch", "proj_F", "proj_Total_Biom") %in% new_names))
  expect_true(all(grepl(pattern = "^proj_", x = new_names)))
  expect_setequal(setdiff(names(at_mean_rec), names(proj_plain)), new_names)

  # and everything the model reported before, the objective included, is as it was
  for(quant_name in names(proj_devs)) {
    expect_equal(at_terminal_F[[quant_name]], proj_devs[[quant_name]], tolerance = 1e-12, label = paste(quant_name, "projected at the terminal F"))
    expect_equal(at_no_fishing[[quant_name]], proj_devs[[quant_name]], tolerance = 1e-12, label = paste(quant_name, "projected with no fishing"))
    expect_equal(at_mean_rec[[quant_name]], proj_plain[[quant_name]], tolerance = 1e-12, label = paste(quant_name, "projected at mean recruitment"))
  } # end quant_name loop

  # the two projections are not the same projection, since with no fishing the stock ends well above
  expect_equal(dim(at_terminal_F$proj_SSB), c(1, proj_n_regions, proj_n_proj_yrs))
  expect_true(all(at_no_fishing$proj_SSB[1,,proj_n_proj_yrs] > 1.3 * at_terminal_F$proj_SSB[1,,proj_n_proj_yrs]))

})

test_that("the projection's first year is the last data year, and a projected deviation scales its own year's recruits", {

  at_zero <- proj_terminal_F

  expect_equal(dim(at_zero$proj_NAA), c(1, proj_n_regions, proj_n_proj_yrs + 1, 1, proj_n_ages, 2))
  expect_equal(at_zero$proj_NAA[,,1,,,], at_zero$NAA[,,proj_n_yrs,,,], tolerance = 1e-12)
  expect_equal(at_zero$proj_SSB[1,,1], at_zero$SSB[1,,proj_n_yrs], tolerance = 1e-12)
  expect_equal(at_zero$proj_Total_Biom[1,,1], at_zero$Total_Biom[1,,proj_n_yrs], tolerance = 1e-12)

  # a deviation in the third year past the data, in region 2
  il <- proj_devs_il
  il$par$ln_RecDevs[1,2,proj_n_yrs + 3] <- 0.5
  one_dev <- proj_report(suppressMessages(Setup_Mod_Projection(il, n_proj_yrs = proj_n_proj_yrs, f_opt = "terminal")))

  # the projection's year 1 is the last data year, so the third year past the data is its year 4
  recruit_ratio <- one_dev$proj_NAA[1,,1:proj_n_proj_yrs,1,1,1] / at_zero$proj_NAA[1,,1:proj_n_proj_yrs,1,1,1]
  expected_ratio <- array(data = 1, dim = c(proj_n_regions, proj_n_proj_yrs))
  expected_ratio[2,4] <- exp(0.5)
  expect_equal(recruit_ratio, expected_ratio, tolerance = 1e-10)

  # and no data year changes
  expect_equal(one_dev$NAA, at_zero$NAA, tolerance = 1e-12)
  expect_equal(one_dev$SSB, at_zero$SSB, tolerance = 1e-12)

})

test_that("refit on dusky with projection years, the estimates in the data years are the same", {

  in_plain <- build_goa_dusky_input(sgl_rg_dusky_data)
  in_proj <- suppressMessages(Setup_Mod_Projection(dusky_input_proj_devs(sgl_rg_dusky_data), n_proj_yrs = proj_n_proj_yrs, f_opt = "terminal"))
  fit_plain <- fit_model(in_plain$data, in_plain$par, in_plain$map, newton_loops = 2, silent = TRUE)
  fit_proj <- fit_model(in_proj$data, in_proj$par, in_proj$map, newton_loops = 2, silent = TRUE)

  n_yrs <- length(in_plain$data$years)
  devs_yrs <- n_yrs + 1:proj_n_devs_yrs

  # the fit with projection years estimates the projected deviations as well
  expect_equal(length(fit_proj$par), length(fit_plain$par) + proj_n_devs_yrs)
  expect_false(is.null(fit_proj$rep$proj_SSB))

  # the stock in the data years
  expect_equal(fit_proj$rep$SSB, fit_plain$rep$SSB, tolerance = 1e-8)
  expect_equal(fit_proj$rep$Rec, fit_plain$rep$Rec, tolerance = 1e-8)
  expect_equal(fit_proj$rep$NAA, fit_plain$rep$NAA, tolerance = 1e-8)
  expect_equal(fit_proj$rep$Fmort, fit_plain$rep$Fmort, tolerance = 1e-8)

  # every likelihood component of the data
  for(nLL_name in c("Catch_nLL", "FishIdx_nLL", "SrvIdx_nLL", "FishAgeComps_nLL", "SrvAgeComps_nLL", "FishLenComps_nLL", "SrvLenComps_nLL")) {
    expect_equal(fit_proj$rep[[nLL_name]], fit_plain$rep[[nLL_name]], tolerance = 1e-8, label = paste(nLL_name, "on dusky with projection years"))
  } # end nLL_name loop

  # and the objective differs by the penalty on the projected deviations
  expect_equal(fit_proj$optim$objective - fit_plain$optim$objective, sum(fit_proj$rep$Rec_nLL[1,1,devs_yrs]), tolerance = 1e-6)

})
