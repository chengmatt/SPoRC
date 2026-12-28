# The projection inside the objective on a state-space numbers at age fit. With n_proj_yrs_devs the state
# runs over the projection years as innovations, so their standard error is the process sd (1e-3), the
# projected numbers' variance grows by exactly that much (5%), year one starts from the terminal state, and
# the internal projection matches the post hoc one with naa_devs (1e-8), or without them under naa_opt terminal.

library(SPoRC)
library(testthat)

n_proj_yrs <- 6
naa_dims <- list(n_regions = 1, n_sexes = 1, n_fish_fleets = 1, n_seas = 1, n_yrs = 22, n_ages = 8)
n_yrs <- naa_dims$n_yrs
sigma_naa <- 0.1 # process sd kept fixed below. at the setup's 0.3 this toy has an unidentified direction

# the sweep model with five projected deviation years
build <- sweep_input
body(build) <- do.call(substitute, list(body(build), list(Setup_Mod_Dim = quote(function(...) Setup_Mod_Dim(..., n_proj_yrs_devs = 5)))))

# a deterministic pass seeds the state over the fitted years
il0 <- build(dims = naa_dims)
obj0 <- fit_model(il0$data, il0$par, il0$map, do_optim = FALSE, silent = TRUE)
seed <- log(array(obj0$report(obj0$par)$NAA[,,1:n_yrs,1,,], dim = c(1, 1, n_yrs, 1, naa_dims$n_ages, 1)))
il <- build(dims = naa_dims, biol = list(NAA_re = "iid", NAA_sigma_spec = "fix", M_spec = "fix", ln_NAA = seed))
il$par$ln_sigmaNAA[] <- log(sigma_naa) # the setup does not read a starting value for it

post_hoc_inputs <- function(fit) {
  f_term <- sum(fit$rep$Fmort[1,n_yrs,,])
  build_projection_inputs(data = fit$data, rep = fit$rep, refpts = list(f_ref_pt = f_term, b_ref_pt = array(1, dim = c(1, 1))), n_proj_yrs = n_proj_yrs, t_spawn = 0)
}

test_that("the state is allocated and mapped over the projection years, seeded at zero there", {

  expect_equal(dim(il$par$ln_NAA)[3], n_yrs + 5)
  expect_equal(dim(il$data$naa_sigma_blocks)[3], n_yrs + 5)
  expect_equal(il$data$naa_re_yrs, 2:(n_yrs + 5))
  map_naa <- array(il$map$ln_NAA, dim = dim(il$par$ln_NAA))
  expect_true(all(!is.na(map_naa[1,1,n_yrs + 1:5,1,il$data$naa_re_ages,1])))
  expect_true(all(il$par$ln_NAA[1,1,n_yrs + 1:5,,,] == 0))
  expect_equal(il$par$ln_NAA[1,1,1:n_yrs,,,], seed[1,1,,,,])

})

test_that("the projected innovations have the process sd, and the projection takes them with their uncertainty", {

  ip <- Setup_Mod_Projection(il, n_proj_yrs = n_proj_yrs, f_opt = "terminal")
  fit <- fit_model(ip$data, ip$par, ip$map, random = "ln_NAA", newton_loops = 1, silent = TRUE)
  sdr <- RTMB::sdreport(fit)
  se_of <- function(name) as.numeric(sdr$sd[names(sdr$value) == name])
  pars <- fit$env$parList(par = fit$env$last.par.best)
  state_ages <- ip$data$naa_re_ages

  # with no data and no bias correction the projected innovations sit at zero with the process sd
  proj_cells <- pars$ln_NAA[1,1,n_yrs + 1:5,1,state_ages,1]
  expect_true(all(abs(proj_cells) < 1e-6))
  sd_random <- summary(sdr, "random")
  ln_naa_rows <- which(rownames(sd_random) == "ln_NAA")
  est_cells <- which(!is.na(array(ip$map$ln_NAA, dim = dim(ip$par$ln_NAA))))
  proj_rows <- ln_naa_rows[arrayInd(est_cells, dim(ip$par$ln_NAA))[,3] > n_yrs] # the estimated cells past the fitted years, in array order
  expect_equal(length(proj_rows), 5 * length(state_ages))
  expect_equal(unname(sd_random[proj_rows, "Std. Error"]), rep(sigma_naa, length(proj_rows)), tolerance = 1e-3)

  # year one replays the terminal year, so its standard error is the terminal one
  se_ssb <- se_of("log_proj_SSB")
  expect_equal(se_ssb[1], sdr$sd[names(sdr$value) == "log_SSB"][n_yrs], tolerance = 1e-8)
  expect_true(all(diff(se_ssb) > 0))

  # the numbers at age the projection starts from are the state
  state_terminal <- exp(pars$ln_NAA[1,1,n_yrs,1,,1])
  expect_equal(as.numeric(fit$rep$proj_NAA[1,1,1,1,state_ages,1]), as.numeric(state_terminal[state_ages]), tolerance = 1e-10)

  # the same fit with the projected state cells kept fixed, so year two's numbers at a state age then differ in
  # variance by exactly the process variance, since the innovation is independent of everything else
  il_fixed <- il
  map_fixed <- array(il$map$ln_NAA, dim = dim(il$par$ln_NAA))
  map_fixed[,,n_yrs + 1:5,,,] <- NA
  il_fixed$map$ln_NAA <- factor(map_fixed)
  il_fixed$data$map_ln_NAA <- array(as.numeric(il_fixed$map$ln_NAA), dim = dim(map_fixed))
  il_fixed$data$naa_re_yrs <- il$data$naa_re_yrs[il$data$naa_re_yrs <= n_yrs]
  il_fixed$data$n_est_naa_re <- length(il_fixed$data$naa_re_yrs) * length(state_ages)
  ip_fixed <- Setup_Mod_Projection(il_fixed, n_proj_yrs = n_proj_yrs, f_opt = "terminal")
  fit_fixed <- fit_model(ip_fixed$data, ip_fixed$par, ip_fixed$map, random = "ln_NAA", newton_loops = 1, silent = TRUE)
  sdr_fixed <- RTMB::sdreport(fit_fixed)
  # the marginal likelihood is unchanged, compared at one point since both optimizations stop on a flat surface
  expect_equal(as.numeric(fit_fixed$fn(fit$optim$par)), fit$optim$objective, tolerance = 1e-8)

  naa_se <- array(se_of("log_proj_NAA"), dim = c(1, 1, n_proj_yrs, 1, naa_dims$n_ages, 1))
  naa_se_fixed <- array(as.numeric(sdr_fixed$sd[names(sdr_fixed$value) == "log_proj_NAA"]), dim = c(1, 1, n_proj_yrs, 1, naa_dims$n_ages, 1))
  a <- state_ages[2]
  expect_equal(naa_se[1,1,2,1,a,1]^2 - naa_se_fixed[1,1,2,1,a,1]^2, sigma_naa^2, tolerance = 0.05)
  # projected SSB compared at one point too, fit_fixed's own optimum can sit far along the flat surface
  invisible(fit_fixed$fn(fit$env$last.par.best[fit$env$lfixed()]))
  expect_equal(as.numeric(fit$rep$proj_SSB[1,1,]), as.numeric(fit_fixed$report(fit_fixed$env$last.par)$proj_SSB[1,1,]), tolerance = 1e-8)

  # the post hoc projection with the fit's innovations passed as naa_devs, and its recruitment deviations measured
  # from their center, minus half their variance under the default correction
  rec_devs <- array(1, dim = c(1, 1, n_proj_yrs))
  rec_devs[1,1,2:n_proj_yrs] <- exp(pars$ln_RecDevs[1,1,n_yrs + 1:(n_proj_yrs - 1)] + exp(pars$ln_sigmaR[2,1,1])^2 / 2)
  naa_devs <- array(1, dim = c(1, 1, n_proj_yrs, 1, naa_dims$n_ages, 1))
  for(k in 1:(n_proj_yrs - 1)) naa_devs[1,1,k + 1,1,state_ages,1] <- exp(pars$ln_NAA[1,1,n_yrs + k,1,state_ages,1])
  ext <- do.call(Do_Population_Projection, c(post_hoc_inputs(fit), list(fmort_opt = "Input", rec_devs = rec_devs, naa_devs = naa_devs)))
  expect_equal(as.numeric(fit$rep$proj_SSB[1,1,]), as.numeric(ext$proj_SSB[1,1,]), tolerance = 1e-8)
  expect_equal(as.numeric(fit$rep$proj_NAA), as.numeric(ext$proj_NAA), tolerance = 1e-8)

  # the terminal state advanced with no innovations is the post hoc projection without naa_devs
  ip_term <- Setup_Mod_Projection(il, n_proj_yrs = n_proj_yrs, f_opt = "terminal", naa_opt = "terminal")
  fit_term <- fit_model(ip_term$data, fit$env$parList(par = fit$env$last.par.best), ip_term$map, random = "ln_NAA", do_optim = FALSE, silent = TRUE)
  ext_term <- do.call(Do_Population_Projection, c(post_hoc_inputs(fit_term), list(fmort_opt = "Input", rec_devs = rec_devs)))
  expect_equal(as.numeric(fit_term$rep$proj_NAA), as.numeric(ext_term$proj_NAA), tolerance = 1e-8) # equal to the propagated run here, since iid innovations with no data sit at zero

})

test_that("naa_devs move the post hoc projection where the state applies and nowhere else", {

  ip <- Setup_Mod_Projection(il, n_proj_yrs = n_proj_yrs, f_opt = "terminal")
  fit <- fit_model(ip$data, ip$par, ip$map, random = "ln_NAA", newton_loops = 1, silent = TRUE)
  inputs <- post_hoc_inputs(fit)
  plain <- do.call(Do_Population_Projection, c(inputs, list(fmort_opt = "Input")))

  # a doubling of age three at the start of year two
  naa_devs <- array(1, dim = c(1, 1, n_proj_yrs, 1, naa_dims$n_ages, 1))
  naa_devs[1,1,2,1,3,1] <- 2
  bumped <- do.call(Do_Population_Projection, c(inputs, list(fmort_opt = "Input", naa_devs = naa_devs)))
  expect_equal(bumped$proj_NAA[1,1,2,1,3,1], 2 * plain$proj_NAA[1,1,2,1,3,1], tolerance = 1e-10)
  expect_equal(as.numeric(bumped$proj_NAA[1,1,1,1,,1]), as.numeric(plain$proj_NAA[1,1,1,1,,1]), tolerance = 1e-10)
  expect_equal(as.numeric(bumped$proj_NAA[1,1,2,1,-3,1]), as.numeric(plain$proj_NAA[1,1,2,1,-3,1]), tolerance = 1e-10)
  expect_gt(bumped$proj_SSB[1,1,2], plain$proj_SSB[1,1,2])

  expect_error(do.call(Do_Population_Projection, c(inputs, list(fmort_opt = "Input", naa_devs = naa_devs[,,1:2,,,,drop = FALSE]))), "naa_devs should be dimensioned")

})

test_that("a state is projected at its mean whatever its correlation", {

  # variance of each projected innovation once the fitted years are known, relative to its long-term variance, from the
  # recursion that defines the 3d form (younger age, year before, and both, on cells ordered by age within year)
  n_ages <- 5 # ages with a state
  n_state_yrs <- 10
  n_ahead <- 5
  rho <- c(0.3, 0.3, 0.3)
  before <- matrix(0, nrow = n_ages * n_state_yrs, ncol = n_ages * n_state_yrs)
  cell <- function(a, y) (y - 1) * n_ages + a
  for(y in 1:n_state_yrs) {
    for(a in 1:n_ages) {
      if(a > 1) before[cell(a, y),cell(a - 1, y)] <- rho[1]
      if(y > 1) before[cell(a, y),cell(a, y - 1)] <- rho[2]
      if(a > 1 && y > 1) before[cell(a, y),cell(a - 1, y - 1)] <- rho[3]
    } # end a loop
  } # end y loop
  effect <- solve(diag(nrow(before)) - before) # of each cell's own noise on every cell
  noise <- rep(0, nrow(before))
  for(n in seq_along(noise)) noise[n] <- 1 - sum(effect[n,seq_len(n - 1)]^2 * noise[seq_len(n - 1)]) # every cell has a variance of one
  projected <- cell(1, n_state_yrs - n_ahead + 1):cell(n_ages, n_state_yrs)
  left_3d <- matrix(as.vector(effect[projected,projected]^2 %*% noise[projected]), nrow = n_ages)
  left_ar1 <- matrix(1 - 0.6^(2 * 1:n_ahead), nrow = n_ages, ncol = n_ahead, byrow = TRUE)

  forms <- list("2dar1" = list(pe_pars = atanh(c(0.3, 0.6, 0)), variance = 1 / ((1 - 0.3^2) * (1 - 0.6^2)), left = left_ar1),
                "3dmarg" = list(pe_pars = atanh(rho), variance = 1, left = left_3d))
  for(NAA_re in names(forms)) {
    form <- forms[[NAA_re]]
    input_list <- suppressWarnings(suppressMessages(build(
      dims = replace(replace(naa_dims, "n_yrs", n_state_yrs + 1 - n_ahead), "n_ages", n_ages + 1), # no state at the first age or in the first year
      biol = list(NAA_re = NAA_re, NAA_sigma_spec = "fix")
    )))
    input_list$data$bias_correct_pe <- 2 # "all"
    for(k in 1:3) input_list$par$NAA_pe_pars[,,k,] <- form$pe_pars[k]
    naa_devs <- get_proj_naa_devs(naa_opt = 1, n_proj_yrs = n_ahead + 1, data = input_list$data, pars = input_list$par)
    long_term <- exp(2 * input_list$par$ln_sigmaNAA[1]) * form$variance
    expect_equal(t(naa_devs[1,1,1 + 1:n_ahead,1,input_list$data$naa_re_ages,1]), exp(0.5 * long_term * form$left), tolerance = 1e-10, info = NAA_re)
  } # end NAA_re loop

})

test_that("a state with only some of its ages linked to a dsem is projected at every age", {

  state_ages <- 3:5
  input_list <- build(dims = naa_dims, biol = list(NAA_re = "iid", NAA_sigma_spec = "fix", M_spec = "fix", NAA_re_ages = state_ages, ln_NAA = seed))
  series <- dsem_series(input_list, "NAA")[1] # age 3
  linked <- suppressWarnings(suppressMessages(Setup_Mod_DSEM(input_list, c(paste0(series, " -> ", series, ", 1, NA, 0.6"), paste0(series, " <-> ", series, ", 0, NA, 0.2")), NULL, dsem_processes = "NAA")))
  linked$par$ln_NAA[1,1,n_yrs + 1:5,1,state_ages,1] <- 0.5
  project <- function(naa_opt) suppressMessages(evaluate_input(Setup_Mod_Projection(linked, n_proj_yrs = n_proj_yrs, f_opt = "terminal", rec_opt = "mean", naa_opt = naa_opt)))$rep
  with_state <- project("propagate")
  expect_true(is.finite(with_state$jnLL))
  expect_equal(with_state$proj_NAA[1,1,2,1,,1] / project("terminal")$proj_NAA[1,1,2,1,,1], ifelse(1:naa_dims$n_ages %in% state_ages, exp(0.5), 1), tolerance = 1e-10)

})
