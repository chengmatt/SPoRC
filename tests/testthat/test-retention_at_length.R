# Fleets that both select and retain by length. The fish such a fleet takes of an age are not the average fish of that
# age, so landings and discards are compared with sums written out length by length (1e-10), in the model and the simulator.

library(SPoRC)
library(testthat)

# The Model ------------------------------------------------------------------

test_that("a fleet that takes and keeps only long fish throws none back", {

  # 1 in 10 fish of the age is long. the fleet takes only long fish and keeps all of them, so it lands 1 in 10,
  # where average selectivity times average retention would land 1 in 100 and throw back 9 in 100
  key <- matrix(c(0.9, 0.1), nrow = 2) # [length, age]
  taken <- as.vector(c(0, 1) %*% key)
  kept <- SPoRC:::get_ret_at_age(key, ret_l = c(0, 1), sel_l = c(0, 1))
  expect_equal(taken * kept, 0.1, tolerance = 1e-12)
  expect_equal(taken * (1 - kept), 0, tolerance = 1e-12)

  # selectivity at age takes the average fish of the age, so the plain average is right
  expect_equal(SPoRC:::get_ret_at_age(key, ret_l = c(0, 1)), 0.1, tolerance = 1e-12)

  # an age the fleet takes none of has the plain average as well
  expect_equal(SPoRC:::get_ret_at_age(key, ret_l = c(0.2, 0.7), sel_l = c(0, 0)), 0.25, tolerance = 1e-12)

})

test_that("landed and discarded fishing mortality at age are sums over length", {

  # growth that is the same curve every year, then growth followed by cohort, which builds its keys inside the population loop
  for(growth_tv_type in c("curve", "cohort")) {
    rep <- ret_len_evaluate(biol = list(growth_tv_type = growth_tv_type))$rep
    by_hand <- ret_len_by_hand(rep)
    expect_equal(array(rep$ret_FAA, dim = dim(by_hand$ret_FAA)), by_hand$ret_FAA, tolerance = 1e-10, info = growth_tv_type)
    expect_equal(array(rep$disc_FAA, dim = dim(by_hand$disc_FAA)), by_hand$disc_FAA, tolerance = 1e-10, info = growth_tv_type)
  } # end growth_tv_type loop

  # the product of the averages is a long way off here, so the comparison means something
  key <- rep$SizeAgeTrans_fish[1,1,1,1,,,1,1]
  averages <- as.vector(rep$fish_sel_l[1,1,,1,1] %*% key) * as.vector(rep$ret_sel_l[1,1,,1,1] %*% key)
  expect_gt(max(abs(rep$Fmort[1,1,1,1] * averages / by_hand$ret_FAA[1,1,1,1,,1,1] - 1)), 0.2)

})

test_that("catch at age adds up to catch at length when compositions are selected at length", {

  rep <- ret_len_evaluate()$rep
  for(f in 1:ret_len$n_fleets) {
    expect_equal(apply(rep$CAL[1,,,,,,f], c(1, 2, 3, 5), sum), apply(rep$CAA[1,,,,,,f], c(1, 2, 3, 5), sum), tolerance = 1e-10, info = paste("landed, fleet", f))
    expect_equal(apply(rep$DAL[1,,,,,,f], c(1, 2, 3, 5), sum), apply(rep$DAA[1,,,,,,f], c(1, 2, 3, 5), sum), tolerance = 1e-10, info = paste("discarded, fleet", f))
  } # end f loop

})

test_that("landed and discarded biomass weigh the fish kept and the fish thrown back", {

  for(units in c("biom", "biom_frac")) {

    model <- ret_len_evaluate(catch = list(discard_units = rep(units, ret_len$n_fleets)))
    rep <- model$rep
    by_hand <- ret_len_by_hand(rep)
    landed <- over_ages(by_hand$landed_weight)
    discards <- over_ages(by_hand$discard_weight)
    if(units == "biom_frac") discards <- discards / (landed + discards)

    expect_equal(array(rep$PredCatch, dim = dim(landed)), landed, tolerance = 1e-10, info = units)
    expect_equal(array(rep$PredDiscard, dim = dim(discards)), discards, tolerance = 1e-10, info = units)

    # the likelihood reads the same discards
    sigma <- exp(model$env$parList()$ln_sigmaD)
    shift <- 0.5 * model$data$bias_correct_oe * sigma^2 # lognormal bias correction
    expect_equal(as.vector(rep$Discard_nLL), as.vector(-stats::dnorm(log(5), log(discards[1,,,,]) - shift, sigma, log = TRUE)), tolerance = 1e-10, info = units)

  } # end units loop

  # a fish that is kept is heavier than one of its age that is thrown back
  expect_true(all(rep$WAA_fish > rep$WAA_disc))

})

test_that("discards at age in biomass weigh the fish thrown back", {

  d <- ret_len
  at_age <- c(d$n_regions, d$n_yrs, d$n_seas, d$n_ages, d$n_sexes, d$n_fleets)
  rep <- ret_len_evaluate(catch = list(
    ObsDiscard = NULL,
    UseDiscard = NULL,
    ObsDiscardAA = array(1, dim = at_age),
    UseDiscardAA = array(1, dim = at_age),
    DiscardAA_Type = "spltRspltS",
    sigmaDAA_spec = "fix"
  ))$rep
  expect_equal(as.vector(rep$PredDiscardAA), as.vector(ret_len_by_hand(rep)$discard_weight[1,,,,,,]), tolerance = 1e-10)

})

test_that("landed and discarded fish weigh the population mean unless the fleet weighs by length", {

  rep <- ret_len_evaluate(waa_selected = 0)$rep
  by_hand <- ret_len_by_hand(rep)
  expect_null(rep$WAA_disc)
  expect_equal(array(rep$PredCatch, dim = dim(over_ages(by_hand$landed_number))), over_ages(by_hand$landed_number * as.vector(rep$WAA_fish)), tolerance = 1e-10)
  expect_equal(array(rep$PredDiscard, dim = dim(over_ages(by_hand$discard_number))), over_ages(by_hand$discard_number * as.vector(rep$WAA_fish)), tolerance = 1e-10)

})

test_that("slopes are finite and right when both curves are estimated", {

  fleets <- 1:ret_len$n_fleets
  model <- ret_len_evaluate(fishsel = list(
    use_fixed_fish_sel = rep(0, ret_len$n_fleets),
    fish_fixed_sel_pars_spec = rep("est_all", ret_len$n_fleets),
    fish_sel_input = NULL,
    use_fixed_ret_sel = rep(0, ret_len$n_fleets),
    ret_sel_model = paste0("logist1_Fleet_", fleets),
    ret_fixed_sel_pars_spec = rep("est_all", ret_len$n_fleets),
    ret_sel_input = NULL
  ))
  by_hand <- ret_len_by_hand(model$rep)
  expect_equal(array(model$rep$ret_FAA, dim = dim(by_hand$ret_FAA)), by_hand$ret_FAA, tolerance = 1e-10)

  slopes <- as.vector(model$gr(model$par))
  by_steps <- numeric(length(model$par))
  for(i in seq_along(model$par)) {
    up <- down <- model$par
    up[i] <- up[i] + 1e-4
    down[i] <- down[i] - 1e-4
    by_steps[i] <- (model$fn(up) - model$fn(down)) / 2e-4
  } # end i loop
  expect_true(all(is.finite(slopes)))
  expect_equal(slopes, by_steps, tolerance = 1e-5)

  # an age the fleet takes none of still has finite slopes
  key <- matrix(c(0.9, 0.1, 0, 0, 0.4, 0.6), nrow = 3)
  tape <- RTMB::MakeTape(function(x) SPoRC:::get_ret_at_age(key, ret_l = RTMB::plogis(x[1] + x[2] * (1:3)), sel_l = c(0, 0, 1) * RTMB::plogis(x[3])), c(-1, 0.5, 0.2))
  expect_true(all(is.finite(tape$jacobian(c(-1, 0.5, 0.2)))))

})

# The Simulator --------------------------------------------------------------

# both curves estimated and varying by year, for the fleets the simulator redraws
ret_len_varying <- function(vary_fish = TRUE, vary_ret = TRUE) {
  fleets <- seq_len(ret_len$n_fleets)
  n_fleets <- ret_len$n_fleets
  fishsel <- list(
    use_fixed_fish_sel = rep(0, n_fleets),
    fish_fixed_sel_pars_spec = rep("est_all", n_fleets),
    fish_sel_input = NULL,
    use_fixed_ret_sel = rep(0, n_fleets),
    ret_sel_model = paste0("logist1_Fleet_", fleets),
    ret_fixed_sel_pars_spec = rep("est_all", n_fleets),
    ret_sel_input = NULL
  )
  if(vary_fish) {
    fishsel$cont_tv_fish_sel <- paste0("iid_Fleet_", fleets)
    fishsel$fishsel_pe_pars_spec <- rep("fix", n_fleets)
    fishsel$fish_sel_devs_spec <- rep("est_all", n_fleets)
  }
  if(vary_ret) {
    fishsel$cont_tv_ret_sel <- paste0("iid_Fleet_", fleets)
    fishsel$retsel_pe_pars_spec <- rep("fix", n_fleets)
    fishsel$ret_sel_devs_spec <- rep("est_all", n_fleets)
  }
  return(fishsel)
}

# curves partway up the lengths the fleets meet, with yearly deviations large enough to move them
ret_len_at_values <- function(input_list) {
  input_list$par$fish_fixed_sel_pars[,1,,,] <- log(30)
  input_list$par$fish_fixed_sel_pars[,2,,,] <- log(0.15)
  input_list$par$ret_fixed_sel_pars[,1,,,] <- log(42)
  input_list$par$ret_fixed_sel_pars[,2,,,] <- log(0.2)
  input_list$par$fishsel_pe_pars[] <- log(0.2)
  input_list$par$retsel_pe_pars[] <- log(0.2)
  return(input_list)
}

test_that("the simulator lands and throws back what the sums over length say, as the model does", {

  # discards in biomass and as a share of the biomass caught, by season and as one total a year
  for(units in c("biom", "biom_frac")) {
    for(seas_type in c("spltSeas", "aggSeas")) {

      info <- paste(units, seas_type)
      use_discard <- array(1, dim = c(ret_len$n_regions, ret_len$n_yrs, ret_len$n_seas, ret_len$n_fleets))
      if(seas_type == "aggSeas") use_discard[,,-1,] <- 0 # a year total sits in one season
      run <- lockstep_om(ret_len_input(catch = list(
        discard_units = rep(units, ret_len$n_fleets),
        Discard_seas_Type = rep(seas_type, ret_len$n_fleets),
        UseDiscard = use_discard
      )))
      by_hand <- ret_len_by_hand(run$rep)
      landed <- over_ages(by_hand$landed_weight)[1,,,,]
      discards <- over_ages(by_hand$discard_weight)[1,,,,]
      if(seas_type == "aggSeas") {
        landed <- apply(landed, c(1, 2, 4), sum)
        discards <- apply(discards, c(1, 2, 4), sum)
      }

      om <- run$om
      expect_equal(as.vector(om$CAA), as.vector(by_hand$landed_number), tolerance = 1e-10, info = info)
      expect_equal(as.vector(om$TrueCatch), as.vector(over_ages(by_hand$landed_weight)), tolerance = 1e-10, info = info)
      true_discard <- if(seas_type == "aggSeas") om$TrueDiscard[,,1,,1] else om$TrueDiscard[,,,,1]
      if(units == "biom_frac") discards <- discards / (landed + discards)
      expect_equal(as.vector(true_discard), as.vector(discards), tolerance = 1e-10, info = info)

      # every state and data source is the model's prediction
      expect_lt(max(lockstep_diffs(run), na.rm = TRUE), 1e-8)

    } # end seas_type loop
  } # end units loop

})

test_that("the simulator's discards at age in biomass weigh the fish thrown back", {

  d <- ret_len
  at_age <- c(d$n_regions, d$n_yrs, d$n_seas, d$n_ages, d$n_sexes, d$n_fleets)
  run <- lockstep_om(ret_len_input(catch = list(
    ObsDiscard = NULL,
    UseDiscard = NULL,
    ObsDiscardAA = array(1, dim = at_age),
    UseDiscardAA = array(1, dim = at_age),
    DiscardAA_Type = "spltRspltS",
    sigmaDAA_spec = "fix"
  )))
  expect_equal(as.vector(run$om$TrueDiscardAA), as.vector(ret_len_by_hand(run$rep)$discard_weight), tolerance = 1e-10)

})

test_that("redrawing either curve changes the share retained and both weights as the model would", {

  for(vary in list(c(TRUE, TRUE), c(TRUE, FALSE), c(FALSE, TRUE))) {

    info <- paste("selectivity varies", vary[1], "retention varies", vary[2])
    input_list <- ret_len_at_values(ret_len_input(fishsel = ret_len_varying(vary_fish = vary[1], vary_ret = vary[2]), comps_sel = "age"))
    run <- lockstep_om(input_list, random = c("ln_fishsel_devs", "ln_retsel_devs")[vary])
    run$sim_list$n_cond_yrs <- 0 # every year is drawn
    set.seed(8)
    sim_env <- suppressMessages(Setup_sim_env(run$sim_list))

    # the model at the drawn deviations
    if(vary[1]) input_list$par$ln_fishsel_devs[] <- sim_env$ln_fishsel_devs[,,,,,1]
    if(vary[2]) input_list$par$ln_retsel_devs[] <- sim_env$ln_retsel_devs[,,,,,1]
    rep <- fit_model(input_list$data, input_list$par, input_list$map, random = NULL, do_optim = FALSE, silent = TRUE)$rep
    for(name in c("fish_sel", "ret_sel", "WAA_fish", "WAA_disc")) {
      expect_length(rep[[name]], length(rep$fish_sel)) # a missing array would match a missing array
      expect_equal(as.vector(sim_env[[name]]), as.vector(rep[[name]]), tolerance = 1e-12, info = paste(info, name))
    } # end name loop
    expect_gt(max(abs(rep$ret_sel - run$rep$ret_sel)), 0.05) # and the draw moved the share retained

  } # end vary loop

  # both curves have to be there to redraw one
  run$sim_list$fish_sel_l <- NULL
  expect_error(suppressMessages(Setup_sim_env(run$sim_list)), "needs both curves")

})

test_that("growth drawn by the simulator changes the share retained and both weights as the model would", {

  input_list <- ret_len_input(biol = list(growth_tv_model = c(L2 = "iid"), growth_tv_sigma_spec = "fix"))
  input_list$par$growth_pe_pars[] <- log(0.1)
  run <- lockstep_om(input_list, random = "ln_growth_devs")
  run$sim_list$n_cond_yrs <- 0
  set.seed(9)
  sim_env <- suppressMessages(Setup_sim_env(run$sim_list))
  input_list$par$ln_growth_devs[] <- sim_env$ln_growth_devs[,,,,,1]
  rep <- fit_model(input_list$data, input_list$par, input_list$map, random = NULL, do_optim = FALSE, silent = TRUE)$rep
  for(name in c("fish_sel", "ret_sel", "WAA_fish", "WAA_disc")) {
    expect_length(rep[[name]], length(rep$fish_sel))
    expect_equal(as.vector(sim_env[[name]]), as.vector(rep[[name]]), tolerance = 1e-12, info = name)
  } # end name loop
  expect_gt(max(abs(rep$ret_sel - run$rep$ret_sel)), 0.01)

})

test_that("a closed loop keeps landing and discarding by length past the fit", {

  d <- ret_len
  n_proj <- 2
  model <- ret_len_evaluate()
  sim_list <- suppressWarnings(suppressMessages(condition_closed_loop_simulations(
    closed_loop_yrs = n_proj,
    n_sims = 1,
    data = model$data,
    parameters = model$parameters,
    mapping = model$mapping,
    sd_rep = list(par.fixed = model$par, par.random = NULL),
    rep = model$rep,
    random = NULL
  )))
  sim_list$Fmort[,d$n_yrs + 1:n_proj,,,] <- 0.2 # zero past the fit until it is set
  sim_env <- suppressMessages(Setup_sim_env(sim_list))
  for(y in 1:sim_list$n_yrs) run_annual_cycle(y, 1, sim_env)

  # the fitted years are the model's, and the last of them stands in for every year after it
  for(name in c("ret_sel", "WAA_fish", "WAA_disc")) {
    fit_array <- array(model$rep[[name]], dim = c(1, d$n_regions, d$n_yrs, d$n_seas, d$n_ages, d$n_sexes, d$n_fleets))
    for(y in 1:sim_list$n_yrs) {
      expect_equal(as.vector(sim_env[[name]][,,y,,,,,1]), as.vector(fit_array[,,min(y, d$n_yrs),,,,]), tolerance = 1e-12, info = paste(name, "year", y))
    } # end y loop
  } # end name loop

  # landings and discards of the last year past the fit, from its own numbers and the last fitted curves
  y <- sim_list$n_yrs
  at_age <- c(1, d$n_regions, 1, d$n_seas, d$n_ages, d$n_sexes)
  last_year <- list(
    Fmort = array(sim_env$Fmort[,y,,,1], dim = c(d$n_regions, 1, d$n_seas, d$n_fleets)),
    dmr = array(sim_env$dmr[,y,,,1], dim = c(d$n_regions, 1, d$n_seas, d$n_fleets)),
    NAA = array(sim_env$NAA[,,y,,,,1], dim = at_age),
    ZAA = array(sim_env$ZAA[,,y,,,,1], dim = at_age),
    SizeAgeTrans_fish = model$rep$SizeAgeTrans_fish[,,d$n_yrs,,,,,,drop = FALSE],
    fish_sel_l = model$rep$fish_sel_l[,d$n_yrs,,,,drop = FALSE],
    ret_sel_l = model$rep$ret_sel_l[,d$n_yrs,,,,drop = FALSE]
  )
  by_hand <- ret_len_by_hand(last_year, yrs = 1)
  expect_equal(as.vector(sim_env$TrueCatch[,y,,,1]), as.vector(over_ages(by_hand$landed_weight)), tolerance = 1e-10)
  expect_equal(as.vector(sim_env$TrueDiscard[,y,,,1]), as.vector(over_ages(by_hand$discard_weight)), tolerance = 1e-10)

})
