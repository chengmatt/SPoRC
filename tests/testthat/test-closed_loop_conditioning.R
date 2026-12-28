# Closed-loop conditioning against the assessment it is conditioned on.
#
# condition_closed_loop_simulations extends a fitted assessment forward and replicates it, and everything
# downstream inherits it. A silent error here gives advice computed from a stock that was not assessed.
#
# What can be checked without the right answer is that conditioning preserves what it was given, so the
# historical period is the assessment, the projection extends it, and deterministic replicates agree.

data("dusky_rtmb_model")

closed_loop_cfg <- list(closed_loop_yrs = 5, n_sims = 3)

conditioned_loop <- local({
  cached <- NULL
  function() {
    if(!is.null(cached)) return(cached)
    m <- dusky_rtmb_model
    cached <<- condition_closed_loop_simulations(
      closed_loop_yrs = closed_loop_cfg$closed_loop_yrs,
      n_sims = closed_loop_cfg$n_sims,
      m$data,
      m$parameters,
      m$mapping,
      sd_rep = m$sdrep,
      rep = m$rep,
      random = NULL
    )
    cached
  }
})

#' One simulation's part of a conditioned array over chosen years
#'
#' Conditioned arrays run with year third and simulation last whatever sits between, so both
#' are read by position rather than by spelling out each array's shape.
#'
#' @keywords internal
cl_slice <- function(arr, yrs, sim) {
  idx <- rep(list(bquote()), length(dim(arr)))
  idx[[3]] <- yrs
  idx[[length(dim(arr))]] <- sim
  do.call(`[`, c(list(arr), idx, list(drop = TRUE)))
}

n_hist <- function() length(dusky_rtmb_model$data$years)


test_that("conditioning extends the time series by the closed-loop years", {
  cl <- conditioned_loop()
  want <- n_hist() + closed_loop_cfg$closed_loop_yrs

  # every conditioned array holds the extended length on its year dim
  for(quant_name in c("WAA", "MatAA", "natmort", "R0", "h", "sexratio")) {
    expect_equal(dim(cl[[quant_name]])[3], want, label = sprintf("year extent of %s", quant_name))
  }
  # movement has a second region dim, so its year sits one place later (its dims are named, pop, from, to, years, ...)
  expect_equal(unname(dim(cl$Movement)[4]), want)
  # and the simulation count on its last
  for(quant_name in c("WAA", "MatAA", "natmort")) {
    expect_equal(dim(cl[[quant_name]])[length(dim(cl[[quant_name]]))], closed_loop_cfg$n_sims,
                 label = sprintf("simulation extent of %s", quant_name))
  }
})


test_that("the historical period of the operating model is the assessment", {
  # the years the assessment covers are reused rather than projected, so if conditioning
  # moves them the operating model is a different stock from the one that was fitted
  cl <- conditioned_loop()
  m <- dusky_rtmb_model
  hist <- seq_len(n_hist())

  for(quant_name in c("WAA", "MatAA", "WAA_fish", "WAA_srv")) {
    expect_equal(as.vector(cl_slice(cl[[quant_name]], hist, 1)), as.vector(m$data[[quant_name]]),
                 tolerance = 1e-12, label = sprintf("%s over the historical period", quant_name))
  }
  # natural mortality is estimated rather than supplied, so the assessment's own
  # reported values are what conditioning has to reproduce
  expect_equal(as.vector(cl_slice(cl$natmort, hist, 1)), as.vector(m$rep$natmort),
               tolerance = 1e-12)
})


test_that("projected years repeat the terminal year", {
  # an input is extended past the assessment by holding the last year, and repeating the
  # first year or averaging instead changes what the management procedure is tested against
  cl <- conditioned_loop()
  NH <- n_hist()
  CL <- closed_loop_cfg$closed_loop_yrs

  for(quant_name in c("WAA", "MatAA", "natmort", "WAA_fish")) {
    expect_equal(as.vector(cl_slice(cl[[quant_name]], (NH + 1):(NH + CL), 1)),
                 as.vector(cl_slice(cl[[quant_name]], rep(NH, CL), 1)), tolerance = 1e-12,
                 label = sprintf("%s in the projected years", quant_name))
  }
})


test_that("replicates share the conditioning they are not meant to differ in", {
  # replicates differ in the data they draw, not in their biology, so a replicate whose
  # weight at age or mortality differs is a different operating model
  cl <- conditioned_loop()
  hist <- seq_len(n_hist())

  for(s in 2:closed_loop_cfg$n_sims) {
    for(quant_name in c("WAA", "MatAA", "natmort")) {
      expect_equal(as.vector(cl_slice(cl[[quant_name]], hist, s)),
                   as.vector(cl_slice(cl[[quant_name]], hist, 1)), tolerance = 1e-12,
                   label = sprintf("%s, simulation %d against simulation 1", quant_name, s))
    }
  }
})


test_that("these checks are reading arrays that actually vary", {
  # every comparison above is an equality, so at least one array has to vary across ages
  # and years or they would hold against almost any conditioning
  cl <- conditioned_loop()
  waa <- cl_slice(cl$WAA, seq_len(n_hist()), 1)

  expect_gt(diff(range(waa)) / max(abs(waa)), 0.5)
  expect_gt(length(unique(as.vector(round(waa, 8)))), 5)
})


# The checks above run on the packaged dusky model, which has one population, one region, one
# sex and no at-age data, so the spatial, sexed and at-age paths are reached below instead.

cl_dims <- list(
  list(nr = 1, nx = 1, label = "1 region, 1 sex"),
  list(nr = 2, nx = 1, label = "2 regions, 1 sex"),
  list(nr = 1, nx = 2, label = "1 region, 2 sexes"),
  list(nr = 2, nx = 2, label = "2 regions, 2 sexes")
)

#' Condition a closed loop on a freshly fitted model of chosen dimensions
#'
#' @keywords internal
condition_at_dims <- function(nr, nx, closed_loop_yrs = 3, n_sims = 2, np = 1) {
  m <- fitted_small_model(nr = nr, nx = nx, np = np)
  cl <- condition_closed_loop_simulations(
    closed_loop_yrs = closed_loop_yrs,
    n_sims = n_sims,
    m$il$data,
    m$il$par,
    m$il$map,
    sd_rep = m$sdrep,
    rep = m$fit$rep,
    random = NULL
  )
  list(
    cl = cl,
    il = m$il,
    fit = m$fit,
    n_hist = length(m$il$data$years),
    closed_loop_yrs = closed_loop_yrs
  )
}


test_that("conditioning works across regions and sexes", {
  # The one model that ships fitted is single-region and single-sex, so every
  # spatial and sexed path through conditioning was previously unreached.
  for(d in cl_dims) {
    out <- expect_no_error(condition_at_dims(d$nr, d$nx))
    want <- out$n_hist + out$closed_loop_yrs

    expect_equal(dim(out$cl$WAA)[3], want, label = sprintf("year extent, %s", d$label))
    expect_equal(dim(out$cl$WAA)[2], d$nr, label = sprintf("region extent, %s", d$label))
    expect_equal(dim(out$cl$WAA)[6], d$nx, label = sprintf("sex extent, %s", d$label))
  }
})


test_that("the historical period survives conditioning at every dimension", {
  # The same claim the dusky checks make, asked of the spatial and sexed paths.
  for(d in cl_dims) {
    out <- condition_at_dims(d$nr, d$nx)
    hist <- seq_len(out$n_hist)

    for(quant_name in c("WAA", "MatAA")) {
      expect_equal(as.vector(cl_slice(out$cl[[quant_name]], hist, 1)),
                   as.vector(out$il$data[[quant_name]]), tolerance = 1e-12,
                   label = sprintf("%s over history, %s", quant_name, d$label))
    }
  }
})


test_that("the at-age data sources are extended over the closed-loop years", {
  # the at-age arrays go through extend_years like every other year-dimensioned input.
  #
  # they run region by year by season by age by sex by fleet with no simulation dimension,
  # so here the year is second rather than third
  out <- condition_at_dims(2, 2)
  want <- out$n_hist + out$closed_loop_yrs

  for(quant_name in c("UseCatchAA", "UseDiscardAA", "UseSrvIdxAA",
              "ObsCatchAA_SE", "ObsDiscardAA_SE", "ObsSrvIdxAA_SE")) {
    arr <- out$cl[[quant_name]]
    expect_false(is.null(arr), label = sprintf("%s is present after conditioning", quant_name))
    if(is.null(arr)) next
    expect_equal(dim(arr)[2], want, label = sprintf("year extent of %s", quant_name))
  }
})


# With every at-age flag at zero, holding the last year and filling with zeros give the same
# array, so the extension rule cannot be seen at all. These switch the flags on.

aa_dims <- list(
  list(nr = 1, nx = 1, label = "1 region, 1 sex"),
  list(nr = 2, nx = 1, label = "2 regions, 1 sex"),
  list(nr = 2, nx = 2, label = "2 regions, 2 sexes")
)

#' Condition and run a closed loop on a model with at-age catch
#'
#' @keywords internal
run_at_age_loop <- function(nr, nx, closed_loop_yrs = 3, n_sims = 2, seed = 11) {
  m <- fitted_at_age_model(nr = nr, nx = nx)
  set.seed(seed)
  cl <- condition_closed_loop_simulations(
    closed_loop_yrs = closed_loop_yrs,
    n_sims = n_sims,
    m$il$data,
    m$il$par,
    m$il$map,
    sd_rep = m$sdrep,
    rep = m$fit$rep,
    random = NULL
  )
  sim_env <- Setup_sim_env(cl)
  for(s in seq_len(sim_env$n_sims)) {
    for(y in seq_len(sim_env$n_yrs)) run_annual_cycle(y, s, sim_env)
  }
  list(cl = cl, sim_env = sim_env, m = m, closed_loop_yrs = closed_loop_yrs)
}


test_that("at-age observation flags are reused, not zeroed", {
  # the projected years keep observing whatever the terminal year observed, which is only
  # visible on a model that observes at age
  for(d in aa_dims) {
    out <- run_at_age_loop(d$nr, d$nx)
    NY <- out$m$n_yrs
    CL <- out$closed_loop_yrs
    u <- out$cl$UseCatchAA

    per_year <- d$nr * out$m$n_ages * d$nx
    expect_equal(sum(u[, seq_len(NY), , , , , drop = FALSE]), per_year * NY,
                 label = sprintf("historical at-age flags, %s", d$label))
    expect_equal(sum(u[, (NY + 1):(NY + CL), , , , , drop = FALSE]), per_year * CL,
                 label = sprintf("projected at-age flags, %s", d$label))
  }
})


test_that("the operating model draws at-age observations across regions and sexes", {
  # the right shapes are one thing, observations actually drawn into them another, and only
  # the second says the at-age path runs at these dimensions
  for(d in aa_dims) {
    out <- run_at_age_loop(d$nr, d$nx)
    NY <- out$m$n_yrs
    drawn <- out$sim_env$ObsCatchAA[, seq_len(NY), , , , , 1, drop = FALSE]

    expect_equal(sum(is.finite(drawn) & drawn != 0), d$nr * NY * out$m$n_ages * d$nx,
                 label = sprintf("at-age observations drawn over the burn-in, %s", d$label))
  }
})


test_that("the projection years are unfished until a management procedure sets them", {
  # run_annual_cycle advances the population, and the fishing mortality after
  # feedback_start_yr comes from the management procedure the caller supplies around it.
  #
  # feedback_start_yr is itself still fished at the conditioned rate, being the last year
  # reused, and the procedure sets the year after it onwards
  out <- run_at_age_loop(1, 1)
  fmort <- out$sim_env$Fmort[1, , 1, 1, 1]
  start <- out$sim_env$feedback_start_yr

  expect_true(all(fmort[seq_len(start)] > 0),
              label = "conditioned years, up to and including feedback_start_yr, are fished")
  expect_true(all(fmort[(start + 1):length(fmort)] == 0),
              label = "years after feedback_start_yr are unfished without a management procedure")
})


test_that("conditioning works for more than one population", {
  # every packaged dataset is one population and the worked example does not evaluate its
  # fit, so this is the only place a closed loop is conditioned on natal homing
  for(cfg in list(list(np = 2, nr = 1), list(np = 2, nr = 2))) {
    out <- expect_no_error(condition_at_dims(cfg$nr, 1, np = cfg$np))
    want <- out$n_hist + out$closed_loop_yrs

    expect_equal(dim(out$cl$WAA)[1], cfg$np,
                 label = sprintf("population extent, %d populations", cfg$np))
    expect_equal(dim(out$cl$WAA)[3], want,
                 label = sprintf("year extent, %d populations", cfg$np))
  }
})


test_that("a multi-population closed loop runs its annual cycle", {
  # the right shapes are one thing, the population actually stepping forward through every
  # year and replicate another
  m <- fitted_small_model(nr = 2, nx = 1, np = 2)
  cl <- condition_closed_loop_simulations(
    closed_loop_yrs = 3,
    n_sims = 2,
    m$il$data,
    m$il$par,
    m$il$map,
    sd_rep = m$sdrep,
    rep = m$fit$rep,
    random = NULL
  )
  sim_env <- Setup_sim_env(cl)

  for(s in seq_len(sim_env$n_sims)) {
    for(y in seq_len(sim_env$n_yrs)) {
      expect_no_error(run_annual_cycle(y, s, sim_env),
                      message = sprintf("annual cycle, simulation %d year %d", s, y))
    }
  }
})


# State-space numbers at age through the closed loop -------------------------
#
# The closed loop calls Setup_sim_env once and then drives run_annual_cycle itself, so nothing
# drawn inside Simulate_Pop_Static reaches it.
#
# These check that the two drivers agree, and that a loop conditioned on a fitted state-space
# model projects with the process error it estimated.

naa_cl_fit <- local({
  cached <- NULL
  function() {
    if(!is.null(cached)) return(cached)
    om <- naaom_make_om(NAA_re = "2dar1", sigmaNAA = 0.30, rho_age = 0.5, rho_year = 0.4, seed = 808)
    il <- naaom_build_em(naaom_om_data(om), NAA_re = "2dar1")
    fit <- suppressWarnings(fit_model(il$data, il$par, il$map, random = "ln_NAA", silent = TRUE))
    cached <<- list(il = il, fit = fit, sdr = suppressWarnings(RTMB::sdreport(fit)))
    cached
  }
})

naa_cl_condition <- function(proj_yrs = 6, n_sims = 2) {
  d <- naa_cl_fit()
  condition_closed_loop_simulations(
    closed_loop_yrs = proj_yrs,
    n_sims = n_sims,
    data = d$il$data,
    parameters = d$il$par,
    mapping = d$il$map,
    sd_rep = d$sdr,
    rep = d$fit$rep,
    random = "ln_NAA"
  )
}

test_that("both simulation drivers produce the same operating model", {
  # the innovations are drawn once per replicate inside the annual cycle, so both drivers
  # reach them at the same point in the random draws and stay comparable
  b <- body(naaom_make_om)
  b[[length(b)]] <- quote(sim_list)
  make_list <- naaom_make_om
  body(make_list) <- b
  sl <- make_list(NAA_re = "2dar1", sigmaNAA = 0.25)

  set.seed(1)
  static <- Simulate_Pop_Static(sim_list = sl)
  set.seed(1)
  sim_env <- Setup_sim_env(sl)
  for(y in 1:sim_env$n_yrs) run_annual_cycle(y = y, sim = 1, sim_env = sim_env)

  expect_equal(sim_env$naa_eta_all, static$naa_eta)
  expect_equal(sim_env$SSB, static$SSB)
  expect_gt(stats::sd(static$naa_eta), 0)
})

test_that("conditioning keeps the fitted state and extends it over the projection", {
  d <- naa_cl_fit()
  cl <- naa_cl_condition(proj_yrs = 6)
  n_hist <- length(d$il$data$years)

  expect_equal(cl$NAA_re, d$il$data$NAA_re)
  expect_equal(cl$n_yrs, n_hist + 6)

  # the blocked standard deviations are gathered through their blocks the way the objective
  # gathers them, then kept at the terminal year over the projection
  expect_equal(dim(cl$sigmaNAA)[3], cl$n_yrs)
  fitted_sd <- exp(naaom_fixed(d$fit, "ln_sigmaNAA"))
  expect_equal(as.vector(cl$sigmaNAA[1, 1, n_hist, 1, 1, 1]), as.vector(fitted_sd), tolerance = 1e-8)
  expect_equal(cl$sigmaNAA[1, 1, cl$n_yrs, 1, 1, 1], cl$sigmaNAA[1, 1, n_hist, 1, 1, 1])

  # the correlations come back on the natural scale, not the unconstrained one
  expect_true(all(abs(cl$naa_rho) < 1))
  expect_gt(cl$naa_rho[["age"]], 0)
  expect_gt(cl$naa_rho[["year"]], 0)

  # the active years run on through the projection, since the operating model keeps generating process
  # error in the future rather than stopping where the data stop
  expect_equal(max(cl$naa_re_yrs), cl$n_yrs)
  expect_equal(min(cl$naa_re_yrs), min(d$il$data$naa_re_yrs))
  expect_equal(cl$naa_re_ages, d$il$data$naa_re_ages)
})

test_that("the conditioned operating model generates process error over the projection years", {
  d <- naa_cl_fit()
  cl <- naa_cl_condition(proj_yrs = 6)
  n_hist <- length(d$il$data$years)

  set.seed(2)
  sim_env <- Setup_sim_env(cl)
  for(y in 1:sim_env$n_yrs) run_annual_cycle(y = y, sim = 1, sim_env = sim_env)

  eta <- sim_env$naa_eta_all[1, 1, , 1, , 1, 1]
  ages <- cl$naa_re_ages
  proj <- eta[(n_hist + 1):cl$n_yrs, ages]
  expect_true(all(is.finite(proj)))
  expect_gt(stats::sd(proj), 0)
  # and at the same magnitude as the historical period rather than tapering off
  expect_equal(stats::sd(proj), stats::sd(eta[2:n_hist, ages]), tolerance = 0.4)
  # year one and age one stay deterministic, in the projection as in the past
  expect_equal(max(abs(eta[, 1])), 0)
  expect_equal(max(abs(eta[1, ])), 0)
})

test_that("a fit without the state conditions to an operating model without it", {
  # without this a closed loop would project deterministically whatever the assessment had
  # estimated, with no sign that the process error had been dropped
  cl <- conditioned_loop()
  expect_equal(cl$NAA_re, 0)
  expect_equal(cl$sigmaNAA, 0)
  expect_equal(cl$naa_re_yrs, integer(0))

  sim_env <- Setup_sim_env(cl)
  expect_equal(dim(sim_env$naa_eta_all)[3], cl$n_yrs)
  run_annual_cycle(y = 1, sim = 1, sim_env = sim_env)
  expect_equal(max(abs(sim_env$naa_eta_all)), 0)
})

# Against the fit --------------------------------------------------------------

# a closed loop run over the fitted years and two more, from a model that mixes two regions
loop_from_input <- function(input_list) {
  fit <- suppressWarnings(suppressMessages(evaluate_input(input_list)))
  sim_list <- suppressWarnings(suppressMessages(condition_closed_loop_simulations(
    closed_loop_yrs = 2,
    n_sims = 1,
    data = fit$data,
    parameters = fit$parameters,
    mapping = fit$mapping,
    sd_rep = list(par.fixed = fit$par, par.random = NULL),
    rep = fit$rep,
    random = NULL
  )))
  sim_env <- suppressMessages(Setup_sim_env(sim_list))
  for(y in 1:sim_list$n_yrs) run_annual_cycle(y, 1, sim_env)
  list(fit = fit, sim_env = sim_env)
}

test_that("a closed loop of two populations strays at the fitted rates", {

  # rates that change by year, for fish that spawn where they are
  n_yrs <- 6
  input_list <- suppressMessages(sweep_input(
    dims = list(n_regions = 2, n_pop = 2, natal_region = c(1, 2), n_yrs = n_yrs, n_fish_fleets = 1, n_sexes = 1),
    rec = list(rec_model = "bh_rec", rec_dd = "local", h_spec = "fix", use_spawning_movement = 0, fixed_stray_rate = outer(c(0.05, 0.1), 1:n_yrs)),
    move = list(use_fixed_movement = 0, Fixed_Movement = NA)
  ))
  input_list$par$steepness_h[] <- stats::qlogis(0.6)
  loop <- loop_from_input(input_list)

  # the last fitted year's rate stays past the fit
  expect_equal(loop$sim_env$stray_rate[,1:n_yrs,1], loop$fit$rep$stray_rate)
  expect_equal(loop$sim_env$stray_rate[,n_yrs + 1:2,1], loop$fit$rep$stray_rate[,c(n_yrs, n_yrs)])
  for(quantity in c("SSB", "Rec")) expect_equal(loop$sim_env[[quantity]][,,1:n_yrs,1], loop$fit$rep[[quantity]], tolerance = 1e-10, info = quantity)
  expect_equal(loop$sim_env$eff_SSB[,1:n_yrs,1], loop$fit$rep$eff_SSB, tolerance = 1e-10)

})

test_that("a closed loop's reference points at the last fitted year are the fit's", {

  # the operating model is the fit there, so its true values and the fit give the same reference points
  n_yrs <- 6
  cases <- list(c("mean_rec", "local"), c("bh_rec", "local"), c("ricker_rec", "local"), c("bh_rec", "global"))
  for(case in cases) {
    rec_model <- case[1]
    rec_dd <- case[2]
    has_curve <- rec_model != "mean_rec"
    input_list <- suppressMessages(sweep_input(
      dims = list(n_regions = 2, n_yrs = n_yrs, n_fish_fleets = 1),
      rec = list(rec_model = rec_model, rec_dd = rec_dd, h_spec = if(has_curve) "fix" else NULL, RecDevs_spec = if(rec_dd == "global") "est_shared_r" else NULL, SR_ref_yr = 3),
      move = list(use_fixed_movement = 0, Fixed_Movement = NA)
    ))
    if(has_curve) input_list$par$steepness_h[] <- stats::qlogis(c(0.6, 0.4)) # by region
    for(y in 1:n_yrs) input_list$data$WAA[,,y,,,] <- input_list$data$WAA[,,y,,,] * (1 + y / n_yrs) # fish get heavier, and the curve is year 3's
    loop <- loop_from_input(input_list)

    for(what in c("independent_SPR", "global_SPR", if(has_curve) c("independent_MSY", "global_MSY", "local_MSY"))) {
      from_fit <- suppressWarnings(Get_Reference_Points(
        data = loop$fit$data,
        rep = loop$fit$rep,
        SPR_x = 0.4,
        sex_ratio_f = array(loop$fit$rep$sexratio[,,n_yrs,1], dim = c(1, 2)),
        type = "multi_region",
        what = what
      ))
      for(use_true_values in c(TRUE, FALSE)) {
        in_loop <- suppressWarnings(get_closed_loop_reference_points(
          use_true_values = use_true_values,
          sim_env = loop$sim_env,
          asmt_data = loop$fit$data,
          asmt_rep = loop$fit$rep,
          y = n_yrs,
          sim = 1,
          reference_points_opt = list(n_avg_yrs = 1, SPR_x = 0.4, type = "multi_region", what = what),
          n_proj_yrs = 1
        ))
        info <- paste(rec_model, rec_dd, what, "from true values:", use_true_values)
        expect_equal(as.vector(in_loop$f_ref_pt[,1]), as.vector(from_fit$f_ref_pt), tolerance = 1e-6, info = info)
        expect_equal(as.vector(in_loop$b_ref_pt[,,1]), as.vector(from_fit$b_ref_pt), tolerance = 1e-6, info = info)
      } # end use_true_values loop
    } # end what loop
  } # end case loop

})

test_that("recruitment past the fit is shared and centered as in the fit", {

  # one level per year over the regions, one level per region and year, and a penalty on the deviations' own mean
  sigma <- 0.5
  forms <- list(
    shared = list(RecDevs_spec = "est_shared_r"),
    by_region = list(),
    own_mean = list(RecDevs_pen_center = "own_mean")
  )
  for(name in names(forms)) {
    input_list <- suppressMessages(sweep_input(dims = list(n_regions = 3, n_yrs = 6, n_sexes = 1), rec = forms[[name]]))
    input_list$par$ln_sigmaR[] <- log(sigma)
    set.seed(2)
    by_year <- stats::rnorm(n = 6, mean = 0.4, sd = sigma)
    for(r in 1:3) input_list$par$ln_RecDevs[1,r,1:6] <- by_year + if(name == "shared") 0 else 0.3 * r
    sim_env <- loop_from_input(input_list)$sim_env
    devs <- sim_env$ln_RecDevs[1,,7:8,1]
    draws <- sim_env$rec_devs_z[1,,7:8,1]
    if(name == "shared") for(r in 1:3) draws[r,] <- sim_env$rec_devs_z[1,1,7:8,1]
    center <- if(name == "own_mean") mean(by_year) + 0.3 * 1:3 else rep(-sigma^2 / 2, 3)
    expect_equal(devs, center + sigma * draws, tolerance = 1e-10, info = name)
  } # end name loop

})

test_that("a closed region leaves the samples of the other regions alone", {

  # one region is closed past the fit, and sample sizes there follow fishing mortality
  input_list <- suppressMessages(sweep_input(dims = list(n_regions = 2, n_yrs = 6, n_sexes = 1, n_fish_fleets = 2)))
  fit <- suppressWarnings(suppressMessages(evaluate_input(input_list)))
  sim_list <- suppressWarnings(suppressMessages(condition_closed_loop_simulations(
    closed_loop_yrs = 2,
    n_sims = 1,
    data = fit$data,
    parameters = fit$parameters,
    mapping = fit$mapping,
    sd_rep = list(par.fixed = fit$par, par.random = NULL),
    rep = fit$rep,
    random = NULL,
    ISS_FishAgeComps_fill = "F_pattern"
  )))
  run_closed <- function(closed) {
    sim_env <- suppressMessages(Setup_sim_env(sim_list))
    sim_env$Fmort[,7:8,,,] <- 0.1
    sim_env$Fmort[closed,7:8,,,] <- 0
    for(y in 1:8) run_annual_cycle(y, 1, sim_env)
    return(sim_env)
  }
  by_year <- run_closed(1)$ISS_FishAgeComps[2,,1,1,,1] # the same in every fitted year, for both fleets
  expect_true(all(by_year[1:6,] > 0))
  expect_equal(by_year[7:8,], by_year[1:2,])

  # compositions summed over regions are drawn while either region is fished
  sim_env <- run_closed(2)
  drawn <- apply(sim_env$ObsFishAgeComps[1,,1,,1,,1], c(1, 3), sum) # fish aged by year and fleet
  expect_equal(drawn, floor(sim_env$ISS_FishAgeComps[1,,1,1,,1]))

})

test_that("a population that lives only in a closed region has no compositions drawn", {

  # each population stays in its own region, and the second region is closed past the fit
  input_list <- suppressMessages(sweep_input(
    dims = list(n_regions = 2, n_pop = 2, natal_region = c(1, 2), n_yrs = 6, n_fish_fleets = 1, n_sexes = 1),
    rec = list(rec_dd = "local", rec_region_prop_spec = "no_dispersal", InitDevs_spec = "est_shared_r", RecDevs_spec = "est_shared_r"),
    move = list(use_fixed_movement = 1, Fixed_Movement = NA)
  ))
  fit <- suppressWarnings(suppressMessages(evaluate_input(input_list)))
  sim_list <- suppressWarnings(suppressMessages(condition_closed_loop_simulations(
    closed_loop_yrs = 2,
    n_sims = 1,
    data = fit$data,
    parameters = fit$parameters,
    mapping = fit$mapping,
    sd_rep = list(par.fixed = fit$par, par.random = NULL),
    rep = fit$rep,
    random = NULL
  )))
  for(type in 0:1) { # summed over regions, and by region
    sim_env <- suppressMessages(Setup_sim_env(sim_list))
    sim_env$Fmort[1,7:8,,,] <- 0.1
    sim_env$Fmort[2,7:8,,,] <- 0
    sim_env$FishAgeComps_pop_Type[] <- type
    sim_env$comp_fishage_pop_like[] <- 0
    sim_env$ISS_FishAgeComps_pop[] <- 40
    for(y in 1:8) run_annual_cycle(y, 1, sim_env)
    aged <- apply(sim_env$ObsFishAgeComps_pop[,,7:8,1,,1,1,1], c(1, 3), sum) # fish aged by population and year
    expect_equal(aged, cbind(c(40, 0), c(40, 0)), info = paste("type", type))
  } # end type loop

})
