# A fit projected at its last year's fishing mortality, with every process taken from its projected years, is the same model
# run for those years with the same deviations and fishing mortality. Numbers at age, spawning and total biomass and catch
# match in every year (1e-10) with recruitment, selectivity, retention, movement, growth (by curve, surface or cohort) and
# the state on numbers at age varying by year, for each stock-recruitment curve and lag, with seasons, two populations, time
# blocks, and a region that was not fished in the last year.

library(SPoRC)
library(testthat)

n_fit_yrs <- 7
n_ahead <- 3 # years after the fit

# Setups ---------------------------------------------------------------------

# Each setup changes the arguments of the setup functions, where an argument with a year dimension is a function of the
# number of years. varies names the processes that have to change after the fit.

# selectivity, retention and movement that vary by year, which most setups share
varying <- list(
  fishsel = list(
    cont_tv_fish_sel = "rw_Fleet_1",
    fishsel_pe_pars_spec = "fix",
    fish_sel_devs_spec = "est_all",
    cont_tv_ret_sel = "iid_Fleet_1",
    retsel_pe_pars_spec = "fix",
    ret_sel_devs_spec = "est_all",
    ret_fixed_sel_pars_spec = "est_all",
    use_fixed_ret_sel = 0
  ),
  move = list(
    use_fixed_movement = 0,
    Fixed_Movement = NA,
    move_year_re = "ar1",
    move_age_re = "iid"
  )
)
with_varying <- function(...) list(stages = c(varying, list(...)), varies = c("fish_sel", "ret_sel", "Movement"))

# movement as rates, in four steps a season
movement_rates <- function(n_yrs) {
  list(
    use_fixed_movement = 0,
    Fixed_Movement = NA,
    move_type = "ctmc",
    ctmc_move_dat = expand.grid(pop = 1, regions = 1:2, years = 1:n_yrs, seas = 1, ages = 1:5, sexes = 1:2),
    adjacency_mat = 1 - diag(2),
    diffusion_formula = ~ 1,
    preference_formula = ~ 0 + factor(regions),
    move_timing = "simultaneous",
    move_steps = rep(1, 4),
    move_year_re = "iid"
  )
}

# recruits at age 0 do not spawn
mature_from_age_1 <- function(n_yrs) {
  MatAA <- array(0, dim = c(1, 2, n_yrs, 1, 5, 2))
  for(a in 2:5) MatAA[,,,,a,] <- stats::plogis(a - 3)
  return(list(MatAA = MatAA))
}

# two populations whose stray rates, and the share of each that goes home to spawn, change until the last fitted year
two_populations <- function(n_yrs) {
  spawning_movement <- array(0, dim = c(2, 2, 2, n_yrs, 5, 2)) # population, from, to, year, age, sex
  for(p in 1:2) {
    for(y in 1:n_yrs) {
      goes_home <- 0.3 + 0.05 * min(y, n_fit_yrs)
      spawning_movement[p,p,p,y,,] <- 1
      spawning_movement[p,3 - p,p,y,,] <- goes_home
      spawning_movement[p,3 - p,3 - p,y,,] <- 1 - goes_home
    } # end y loop
  } # end p loop
  list(
    rec_model = "bh_rec",
    rec_dd = "local",
    h_spec = "fix",
    init_age_strc = 2,
    t_spawn = 0.3,
    sgl_seas_spawning_movement = spawning_movement,
    use_spawning_movement = 1,
    fixed_stray_rate = outer(c(0.05, 0.1), pmin(1:n_yrs, n_fit_yrs))
  )
}

# region 2 is not fished from the last fitted year on
region_2_closed <- function(n_yrs) {
  UseCatch <- array(1, dim = c(2, n_yrs, 1, 1))
  UseCatch[2,n_fit_yrs:n_yrs,,] <- 0
  list(UseCatch = UseCatch, ObsCatch = 1e4 * UseCatch)
}

# time blocks that change in year 5
blocks <- c("Block_1_Year_1-4", "Block_2_Year_5-terminal")

setups <- list(
  recruitment = with_varying(rec = list(RecDevs_model = "ar1")),
  selectivity_surfaces = list( # not divided by their mean, which is over more fitted years in the longer model
    stages = list(fishsel = utils::modifyList(varying$fishsel, list(
      cont_tv_fish_sel = "2dar1_Fleet_1",
      fish_sel_mean_std = "none",
      cont_tv_ret_sel = "3dcond_Fleet_1",
      ret_sel_mean_std = "none"
    ))),
    varies = c("fish_sel", "ret_sel")
  ),
  selectivity_bins = list(
    stages = list(fishsel = list(fish_sel_bin_dev_bins = list(1:2), cont_tv_fishsel_bin_devs = "rw")),
    varies = "fish_sel"
  ),
  movement_rates = list(stages = list(move = movement_rates), varies = "Movement"),
  seasons = with_varying(dims = list(n_seas = 3), rec = list(spawn_seas = 2, t_spawn = 0.4)),
  recruits_at_age_0 = with_varying(rec = list(rec_model = "bh_rec", h_spec = "fix", rec_dd = "global", rec_lag = 0), biol = mature_from_age_1),
  recruits_from_2_years_back = with_varying(rec = list(rec_model = "bh_rec", h_spec = "fix", rec_dd = "local", rec_lag = 2)),
  recruits_from_3_years_back = with_varying(rec = list(rec_model = "ricker_rec", h_spec = "fix", rec_dd = "global", rec_lag = 3)),
  two_populations = with_varying(dims = list(n_pop = 2, natal_region = c(1, 2)), rec = two_populations),
  time_blocks = list(
    stages = list(
      biol = function(n_yrs) list(M_spec = "est_ln_M", Fixed_natmort = NULL, M_yearblk_spec = list(1:4, 5:n_yrs)),
      move = function(n_yrs) list(use_fixed_movement = 0, Fixed_Movement = NA, Movement_yearblk_spec = list(1:4, 5:n_yrs)),
      rec = list(rec_model = "bh_rec", h_spec = "fix", R0_blocks = paste0(blocks, "_Pop_1"), R0_ref_block = 2)
    ),
    varies = character(0)
  ),
  region_not_fished = with_varying(catch = region_2_closed)
)

# growth, with selectivity and retention by length that vary by year too
length_selectivity <- list(
  cont_tv_fish_sel = c("rw_Fleet_1", "rw_Fleet_2"),
  use_fixed_fish_sel = c(0, 0),
  fish_fixed_sel_pars_spec = c("est_all", "est_all"),
  fishsel_pe_pars_spec = c("fix", "fix"),
  fish_sel_devs_spec = c("est_all", "est_all"),
  cont_tv_ret_sel = c("iid_Fleet_1", "iid_Fleet_2"),
  use_fixed_ret_sel = c(0, 0),
  ret_fixed_sel_pars_spec = c("est_all", "est_all"),
  retsel_pe_pars_spec = c("fix", "fix"),
  ret_sel_devs_spec = c("est_all", "est_all")
)
with_growth <- function(...) list(stages = list(biol = list(...), fishsel = length_selectivity), varies = c("fish_sel", "ret_sel", "WAA", "WAA_fish"))
growth_setups <- list(
  growth_curve = with_growth(growth_tv_model = c(L1 = "iid", L2 = "iid", K = "iid")),
  growth_surface = with_growth(growth_semipar = "2dar1"),
  growth_cohort = with_growth(growth_tv_model = c(L1 = "iid", L2 = "rw", K = "iid"), growth_tv_type = "cohort"),
  growth_cohort_surface = with_growth(growth_semipar = "iid", growth_tv_type = "cohort")
)
# along a curve, whose unfished biomass reads the first year's weights
growth_setups$growth_cohort_curve <- growth_setups$growth_cohort
growth_setups$growth_cohort_curve$stages$rec <- list(rec_model = "bh_rec", h_spec = "fix")

# Models ---------------------------------------------------------------------

# a setup over n_yrs fitted years, with n_proj_yrs_devs more years of deviations
build_model <- function(setup, n_yrs, n_proj_yrs_devs, by_length = FALSE) {

  args <- setup$stages
  for(stage in names(args)) if(is.function(args[[stage]])) args[[stage]] <- args[[stage]](n_yrs)

  if(by_length) {
    input_list <- suppressWarnings(suppressMessages(do.call(ret_len_input, c(list(n_yrs = n_yrs, n_proj_yrs_devs = n_proj_yrs_devs), args))))
    input_list$par$fish_fixed_sel_pars[,1,,,] <- log(30) # length at 50% selection, and the slope
    input_list$par$fish_fixed_sel_pars[,2,,,] <- log(0.15)
    input_list$par$ret_fixed_sel_pars[,1,,,] <- log(40)
    input_list$par$ret_fixed_sel_pars[,2,,,] <- log(0.15)
    return(input_list)
  }

  build <- sweep_input
  body(build) <- do.call(substitute, list(body(build), list(Setup_Mod_Dim = bquote(function(...) Setup_Mod_Dim(..., n_proj_yrs_devs = .(n_proj_yrs_devs))))))
  args$dims <- utils::modifyList(list(n_regions = 2, n_sexes = 2, n_fish_fleets = 1, n_yrs = n_yrs, n_ages = 5), as.list(args$dims))
  suppressWarnings(suppressMessages(do.call(build, args)))

}

# a draw for each deviation and time block that is estimated
draw_parameters <- function(input_list) {
  drawn <- c("ln_RecDevs", "ln_fishsel_devs", "ln_retsel_devs", "ln_fishsel_bin_devs", "move_devs", "ln_growth_devs", "ln_growth_semipar_devs", "ln_global_R0", "ln_M", "move_pars")
  set.seed(1)
  for(name in intersect(drawn, names(input_list$par))) {
    values <- input_list$par[[name]]
    shared <- if(is.null(input_list$map[[name]])) seq_along(values) else as.integer(input_list$map[[name]]) # cells with one value
    is_est <- !is.na(shared)
    draws <- stats::rnorm(n = max(0, shared, na.rm = TRUE), mean = 0, sd = 0.2)
    input_list$par[[name]][is_est] <- values[is_est] + draws[shared[is_est]]
  } # end name loop
  input_list$par$ln_RecDevs[,,3] <- 0 # so that mean recruitment over year 3 is R0
  input_list$data$bias_correct_pe <- 0
  return(input_list)
}

# the same parameters for the longer model, where anything the projection keeps as it was stays at the last fitted year
match_parameters <- function(short, long) {
  for(name in names(short$par)) {
    values <- as.array(short$par[[name]])
    long_dim <- dim(as.array(long$par[[name]]))
    cells <- rep(list(TRUE), length(long_dim))
    year_dim <- which(dim(values) != long_dim)
    if(length(year_dim) == 1) cells[[year_dim]] <- pmin(seq_len(long_dim[year_dim]), n_fit_yrs)
    long$par[[name]][] <- do.call("[", c(list(values), cells, list(drop = FALSE)))
  } # end name loop
  long$data$bias_correct_pe <- 0
  return(long)
}

# the report of a projection at the last year's fishing mortality, with every process taken from its projected years
project <- function(input_list, by_length = FALSE) {
  projected <- suppressWarnings(suppressMessages(Setup_Mod_Projection(
    input_list = input_list,
    n_proj_yrs = n_ahead + 1,
    f_opt = "terminal",
    sel_opt = "propagate",
    move_opt = "propagate",
    growth_opt = if(by_length) "propagate" else "average",
    rec_opt = "propagate",
    recruitment_opt = input_list$data$rec_model,
    calc_rec_yrs = 3
  )))
  suppressWarnings(suppressMessages(evaluate_input(projected)))$rep
}

# projection year 1 is the last fitted year
expect_same_years <- function(projected, longer, info) {
  proj_yrs <- 1:(n_ahead + 1)
  yrs <- n_fit_yrs + 0:n_ahead
  expect_equal(projected$NAA[,,1:n_fit_yrs,,,], longer$NAA[,,1:n_fit_yrs,,,], tolerance = 1e-10, info = info)
  expect_equal(projected$proj_NAA[,,proj_yrs,,,], longer$NAA[,,yrs,,,], tolerance = 1e-10, info = info)
  expect_equal(projected$proj_SSB[,,proj_yrs], longer$SSB[,,yrs], tolerance = 1e-10, info = info)
  expect_equal(projected$proj_Total_Biom[,,proj_yrs], longer$Total_Biom[,,yrs], tolerance = 1e-10, info = info)
  expect_equal(projected$proj_Catch[,,proj_yrs,,], longer$PredCatch[,,yrs,,], tolerance = 1e-10, info = info)
}

# Tests ----------------------------------------------------------------------

test_that("a projection with every process varying by year is the same model run longer", {

  for(name in c(names(setups), names(growth_setups))) {

    by_length <- name %in% names(growth_setups)
    setup <- c(setups, growth_setups)[[name]]
    short <- draw_parameters(build_model(setup, n_yrs = n_fit_yrs, n_proj_yrs_devs = n_ahead, by_length = by_length))
    long <- match_parameters(short, build_model(setup, n_yrs = n_fit_yrs + n_ahead, n_proj_yrs_devs = 0, by_length = by_length))
    longer <- suppressWarnings(suppressMessages(evaluate_input(long)))$rep
    expect_same_years(project(short, by_length = by_length), longer, info = name)

    # the processes do change after the fit, so a projection that kept them as they were would show
    for(quantity in setup$varies) {
      year <- slice.index(longer[[quantity]], if(quantity == "Movement") 4 else 3)
      change <- longer[[quantity]][year == n_fit_yrs + n_ahead] / longer[[quantity]][year == n_fit_yrs] - 1
      expect_gt(max(abs(change), na.rm = TRUE), 0.01, label = paste("the change in", quantity, "under", name)) # nothing over nothing is NaN
    } # end quantity loop

  } # end name loop

})

test_that("a projection from the average of recent years still starts from the last fitted year itself", {

  # two populations with every process varying by year, so an averaged last year would leave different survivors
  short <- draw_parameters(build_model(setups$two_populations, n_yrs = n_fit_yrs, n_proj_yrs_devs = 0))
  projected <- list()
  for(n_avg_yrs in c(1, 4)) {
    input_list <- suppressMessages(Setup_Mod_Projection(
      input_list = short,
      n_proj_yrs = n_ahead + 1,
      f_opt = "terminal",
      n_avg_yrs = n_avg_yrs,
      rec_opt = "mean",
      calc_rec_yrs = 3
    ))
    rep <- suppressWarnings(suppressMessages(evaluate_input(input_list)))$rep
    info <- paste("averaged over", n_avg_yrs)
    expect_equal(rep$proj_SSB[,,1], rep$SSB[,,n_fit_yrs], tolerance = 1e-10, info = info)
    expect_equal(rep$proj_Catch[,,1,,], rep$PredCatch[,,n_fit_yrs,,], tolerance = 1e-10, info = info)
    survivors <- apply(rep$NAA[,,n_fit_yrs + 1,1,-1,], c(1,3,4), sum) # over regions, since they have yet to move, and without recruits
    expect_equal(apply(rep$proj_NAA[,,2,1,-1,], c(1,3,4), sum), survivors, tolerance = 1e-10, info = info)
    projected[[info]] <- rep$proj_SSB
  } # end n_avg_yrs loop
  expect_gt(max(abs(projected[[2]][,,2:3] / projected[[1]][,,2:3] - 1)), 0.01) # the average is used after it

})

test_that("a projection takes the innovations of a state on numbers at age as the same model run longer does", {

  state <- function(NAA_re) c(varying, list(biol = list(NAA_re = NAA_re, NAA_sigma_spec = "fix")))
  short <- draw_parameters(build_model(list(stages = state("2dar1")), n_yrs = n_fit_yrs, n_proj_yrs_devs = n_ahead))
  long <- match_parameters(short, build_model(list(stages = state("2dar1")), n_yrs = n_fit_yrs + n_ahead, n_proj_yrs_devs = 0))

  # a state away from its prediction in the fitted years, and innovations after them
  ahead <- n_fit_yrs + 1:n_ahead
  is_est <- !is.na(short$map$ln_NAA)
  set.seed(2)
  short$par$ln_NAA[is_est] <- short$par$ln_NAA[is_est] + stats::rnorm(n = sum(is_est), mean = 0, sd = 0.2)
  long$par$ln_NAA[,,1:n_fit_yrs,,,] <- short$par$ln_NAA[,,1:n_fit_yrs,,,]

  # the longer model's state is what it predicts times the innovation, one year at a time
  for(y in ahead) {
    predicted <- suppressWarnings(suppressMessages(evaluate_input(long)))$rep$NAA_pred[,,y,1,,]
    long$par$ln_NAA[,,y,1,,] <- log(predicted) + short$par$ln_NAA[,,y,1,,]
  } # end y loop
  projected <- project(short)
  expect_same_years(projected, suppressWarnings(suppressMessages(evaluate_input(long)))$rep, info = "2dar1")

  # innovations that follow a dsem's arrows are taken the same way
  linked <- draw_parameters(build_model(list(stages = state("dsem")), n_yrs = n_fit_yrs, n_proj_yrs_devs = n_ahead))
  series <- dsem_series(linked, "NAA")
  linked <- suppressWarnings(suppressMessages(Setup_Mod_DSEM(linked, paste0(series, " <-> ", series, ", 0, NA, 0.2"), NULL)))
  linked$par$ln_NAA[,,1:n_fit_yrs,,,] <- short$par$ln_NAA[,,1:n_fit_yrs,,,]
  for(s in seq_along(linked$data$dsem_link_col)) {
    cell <- linked$data$dsem_link_idx[[s]] # population, region, year, season, age, sex
    linked$par$dsem_x[ahead,linked$data$dsem_link_col[s]] <- short$par$ln_NAA[cell[1],cell[2],ahead,cell[4],cell[5],cell[6]]
  } # end s loop
  expect_equal(project(linked)$proj_NAA, projected$proj_NAA, tolerance = 1e-10)

})
