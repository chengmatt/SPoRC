# Checks a numbers at age process error written in arrows with no covariate, where the iid arrows give the native iid
# penalty's joint density (1e-8), an estimated sd has the native gradient, the age, year and cohort arrows give the
# native 3dcond penalty, and the 2dar1 arrows parse and evaluate.

data("sgl_rg_dusky_data")

naa_series <- function(a) sprintf("NAA_Pop_1_Region_1_Seas_1_Age_%d_Sex_1", a)
naa_arrows <- function(structure, ages) {
  sd_lines <- paste0(naa_series(ages), " <-> ", naa_series(ages), ", 0, sd_naa")
  year_lines <- paste0(naa_series(ages), " -> ", naa_series(ages), ", 1, rho_yr")
  age_lines <- paste0(naa_series(ages[-1] - 1), " -> ", naa_series(ages[-1]), ", 0, rho_age")
  cohort_lines <- paste0(naa_series(ages[-1] - 1), " -> ", naa_series(ages[-1]), ", 1, rho_cohort")
  paste(switch(structure, iid = sd_lines, "2dar1" = c(year_lines, age_lines, cohort_lines, sd_lines)))
}

test_that("iid arrows with no covariate reproduce the native iid penalty", {

  build_naa <- build_goa_dusky_input
  body(build_naa) <- do.call(substitute, list(body(build_naa), list(Setup_Mod_Biologicals = quote(function(...) Setup_Mod_Biologicals(..., NAA_re = "iid", NAA_re_ages = 5:9, NAA_sigma_spec = "fix")))))
  il <- suppressMessages(build_naa(sgl_rg_dusky_data))
  n_yrs <- length(il$data$years)
  ages <- 2:6 # age indices of the state
  base_rep <- fit_model(il$data, il$par, il$map, random = NULL, do_optim = FALSE, silent = TRUE)$rep
  set.seed(2)
  il$par$ln_NAA[] <- log(base_rep$NAA[,,1:n_yrs,,,]) + rnorm(length(il$par$ln_NAA), 0, 0.2) # a state off its prediction
  native <- fit_model(il$data, il$par, il$map, random = NULL, do_optim = FALSE, silent = TRUE)

  # the whole process error model is the arrows, with no data frame, no covariate column in the grid
  d <- suppressMessages(Setup_Mod_DSEM(il, hold_arrows(naa_arrows("iid", ages), c(sd_naa = 0.3)), dsem_data = NULL, dsem_processes = "NAA"))
  expect_equal(ncol(d$data$dsem_cov_obs), 0L)
  expect_length(d$par$ln_dsem_obs_sd, 0)
  expect_equal(d$data$dsem_var_names, naa_series(ages))
  expect_equal(sum(!is.na(d$map$dsem_x)), 0L) # every grid cell is a linked deviation or a fixed leading row

  # the year-one rows are not state cells, so they sit fixed at the mean and have no density
  via_arrows <- fit_model(d$data, d$par, d$map, random = NULL, do_optim = FALSE, silent = TRUE)
  expect_equal(via_arrows$fn(via_arrows$par), native$fn(native$par), tolerance = 1e-8)
  expect_equal(via_arrows$rep$NAA_state_nLL, 0, tolerance = 1e-12) # the native penalty is off for every state cell
  expect_equal(via_arrows$rep$dsem_nLL, native$rep$NAA_state_nLL, tolerance = 1e-8)
  expect_equal(sum(is.na(via_arrows$data$map_ln_NAA[,,2:n_yrs,1,ages,1])), (n_yrs - 1) * length(ages))

  # a data frame with no covariate column is still refused, and a covariate can be added on top
  expect_error(Setup_Mod_DSEM(il, naa_arrows("iid", ages), data.frame(year = il$data$years), dsem_processes = "NAA"), "no covariate columns")

})

test_that("the 2dar1 arrows parse with three correlations and evaluate", {

  build_naa <- build_goa_dusky_input
  body(build_naa) <- do.call(substitute, list(body(build_naa), list(Setup_Mod_Biologicals = quote(function(...) Setup_Mod_Biologicals(..., NAA_re = "iid", NAA_re_ages = 5:9, NAA_sigma_spec = "fix")))))
  il <- suppressMessages(build_naa(sgl_rg_dusky_data))
  ages <- 2:6

  expect_equal(read_dsem_arrows(naa_arrows("2dar1", ages), naa_series(ages))$beta_names, c("rho_yr", "rho_age", "rho_cohort"))
  d <- suppressMessages(Setup_Mod_DSEM(il, hold_arrows(naa_arrows("2dar1", ages), c(rho_yr = 0.6, rho_age = 0.4, rho_cohort = -0.24)),
                                       dsem_data = NULL, dsem_processes = "NAA"))
  expect_length(d$data$dsem_model$beta_names, 0) # fixed in the arrows, so no coefficient parameter is left
  expect_equal(d$data$dsem_model$ln_sd_names, "sd_naa")
  expect_equal(nrow(d$data$dsem_model$arrows), 3 * length(ages) - 2 + length(ages))
  obj <- fit_model(d$data, d$par, d$map, random = NULL, do_optim = FALSE, silent = TRUE)
  expect_true(is.finite(obj$fn(obj$par)))
  expect_true(is.finite(obj$rep$dsem_nLL))

})

# the state on ages 5 to 9 under a native penalty and under arrows, both off the prediction by the same amount
naa_pair <- function(NAA_re, structure) {
  build_naa <- build_goa_dusky_input
  body(build_naa) <- do.call(substitute, list(body(build_naa), list(Setup_Mod_Biologicals = bquote(function(...) Setup_Mod_Biologicals(..., NAA_re = .(NAA_re), NAA_re_ages = 5:9, NAA_sigma_spec = "est")))))
  native <- suppressMessages(build_naa(sgl_rg_dusky_data))
  body(build_naa) <- do.call(substitute, list(body(build_goa_dusky_input), list(Setup_Mod_Biologicals = quote(function(...) Setup_Mod_Biologicals(..., NAA_re = "dsem", NAA_re_ages = 5:9, NAA_sigma_spec = "fix")))))
  arrows <- suppressMessages(build_naa(sgl_rg_dusky_data))
  base_rep <- fit_model(native$data, native$par, native$map, random = NULL, do_optim = FALSE, silent = TRUE)$rep
  set.seed(3)
  native$par$ln_NAA[] <- log(base_rep$NAA[,,1:length(native$data$years),,,]) + rnorm(length(native$par$ln_NAA), 0, 0.2)
  arrows$par$ln_NAA[] <- native$par$ln_NAA
  arrows <- suppressMessages(Setup_Mod_DSEM(arrows, naa_arrows(structure, 2:6), dsem_data = NULL))
  list(native = native, arrows = arrows)
}

test_that("an estimated sd is not pulled down by the year before the state starts", {

  pair <- naa_pair("iid", "iid")
  pair$native$par$ln_sigmaNAA[] <- log(0.25)
  pair$arrows$par$ln_dsem_sd[] <- log(0.25)
  native <- fit_model(pair$native$data, pair$native$par, pair$native$map, random = NULL, do_optim = FALSE, silent = TRUE)
  arrows <- fit_model(pair$arrows$data, pair$arrows$par, pair$arrows$map, random = NULL, do_optim = FALSE, silent = TRUE)
  expect_equal(arrows$fn(arrows$par), native$fn(native$par), tolerance = 1e-8)

  # a constant would leave this alone. each year-one cell counted as a zero would add one to it
  native_gr <- native$gr(native$par)[names(native$par) == "ln_sigmaNAA"]
  arrows_gr <- arrows$gr(arrows$par)[names(arrows$par) == "ln_dsem_sd"]
  expect_equal(arrows_gr, native_gr, tolerance = 1e-6)

})

test_that("age, year and cohort arrows give the native 3dcond penalty", {

  rho <- c(age = 0.3, year = 0.4, cohort = 0.15)
  pair <- naa_pair("3dcond", "2dar1") # the 2dar1 lines hold all three paths, each with its own coefficient
  pair$native$par$ln_sigmaNAA[] <- log(0.25)
  pair$native$par$NAA_pe_pars[] <- atanh(rho) # one population, region and sex
  pair$arrows$par$ln_dsem_sd[] <- log(0.25)
  pair$arrows$par$dsem_beta[] <- rho[c("year", "age", "cohort")] # the order the lines name them
  expect_equal(pair$arrows$data$dsem_model$beta_names, c("rho_yr", "rho_age", "rho_cohort"))

  native <- fit_model(pair$native$data, pair$native$par, pair$native$map, random = NULL, do_optim = FALSE, silent = TRUE)
  arrows <- fit_model(pair$arrows$data, pair$arrows$par, pair$arrows$map, random = NULL, do_optim = FALSE, silent = TRUE)
  expect_equal(arrows$rep$dsem_nLL, sum(native$rep$NAA_state_nLL), tolerance = 1e-8)
  expect_equal(arrows$gr(arrows$par)[names(arrows$par) == "ln_dsem_sd"],
               native$gr(native$par)[names(native$par) == "ln_sigmaNAA"], tolerance = 1e-6)

})
