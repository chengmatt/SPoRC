# The order fleets are entered in does not change the model (1e-10). Three fishery fleets and two surveys,
# each with its own data, selectivity, catchability and fishing mortality, are entered in two orders, and the
# population and the joint likelihood agree, and each fleet's own outputs follow it to its new position.

# Setup ----------------------------------------------------------------------

fleet_order_n_regions <- 2
fleet_order_n_yrs <- 11
fleet_order_n_ages <- 7

# sweep model with fishery fleets A, B, C and surveys A, B entered in a chosen order
fleet_order_input <- function(fish_order, srv_order) {

  n_regions <- fleet_order_n_regions
  n_yrs <- fleet_order_n_yrs
  n_ages <- fleet_order_n_ages
  n_fish_fleets <- 3
  n_srv_fleets <- 2

  # what each fishery fleet is, whatever position it is entered in
  fish_sel_model <- c("logist1", "gamma", "logist1")
  fish_idx_type <- c("biom", "abd", "biom")
  fish_sel_pars <- rbind(c(log(2.5), log(1.2)), c(log(4), log(1.5)), c(log(3.5), log(0.8))) # log scale, a row per fleet
  fish_F_mean <- c(0.06, 0.15, 0.24)
  fish_q <- c(0.4, 1.3, 2.2)

  # and each survey
  srv_idx_type <- c("abd", "biom")
  srv_sel_pars <- rbind(c(log(2), log(1.4)), c(log(3), log(0.9)))
  srv_q <- c(0.7, 1.9)

  # observations drawn once by fleet, so a fleet keeps its data in either order
  set.seed(53)
  ObsCatch_by_fleet <- array(data = stats::runif(n = n_regions * n_yrs * n_fish_fleets, min = 5e3, max = 2e4), dim = c(n_regions, n_yrs, 1, n_fish_fleets))
  ObsFishIdx_by_fleet <- array(data = stats::runif(n = n_regions * n_yrs * n_fish_fleets, min = 5e4, max = 2e5), dim = c(n_regions, n_yrs, 1, n_fish_fleets))
  ObsFishAge_by_fleet <- array(data = stats::runif(n = n_regions * n_yrs * n_ages * n_fish_fleets, min = 0.5, max = 2), dim = c(n_regions, n_yrs, 1, n_ages, 1, n_fish_fleets))
  ISS_FishAge_by_fleet <- array(data = stats::runif(n = n_regions * n_yrs * n_fish_fleets, min = 20, max = 200), dim = c(n_regions, n_yrs, 1, 1, n_fish_fleets))
  ObsSrvIdx_by_fleet <- array(data = stats::runif(n = n_regions * n_yrs * n_srv_fleets, min = 5e4, max = 2e5), dim = c(n_regions, n_yrs, 1, n_srv_fleets))
  ObsSrvAge_by_fleet <- array(data = stats::runif(n = n_regions * n_yrs * n_ages * n_srv_fleets, min = 0.5, max = 2), dim = c(n_regions, n_yrs, 1, n_ages, 1, n_srv_fleets))
  F_devs_by_fleet <- array(data = stats::rnorm(n = n_regions * n_yrs * n_fish_fleets, mean = 0, sd = 0.2), dim = c(n_regions, n_yrs, 1, n_fish_fleets))

  il <- suppressWarnings(suppressMessages(sweep_input(
    dims = list(n_regions = n_regions, n_sexes = 1, n_fish_fleets = n_fish_fleets, n_srv_fleets = n_srv_fleets, n_yrs = n_yrs, n_ages = n_ages),
    catch = list(ObsCatch = ObsCatch_by_fleet[,,,fish_order, drop = FALSE]),
    fishidx = list(
      ObsFishIdx = ObsFishIdx_by_fleet[,,,fish_order, drop = FALSE],
      ObsFishAgeComps = ObsFishAge_by_fleet[,,,,,fish_order, drop = FALSE],
      ISS_FishAgeComps = ISS_FishAge_by_fleet[,,,,fish_order, drop = FALSE],
      fish_idx_type = fish_idx_type[fish_order]
    ),
    srvidx = list(
      ObsSrvIdx = ObsSrvIdx_by_fleet[,,,srv_order, drop = FALSE],
      ObsSrvAgeComps = ObsSrvAge_by_fleet[,,,,,srv_order, drop = FALSE],
      srv_idx_type = srv_idx_type[srv_order]
    ),
    fishsel = list(fish_sel_model = paste0(fish_sel_model[fish_order], "_Fleet_", 1:n_fish_fleets)),
    srvsel = list(srv_sel_model = paste0("logist1_Fleet_", 1:n_srv_fleets))
  )))

  # parameters follow their fleet to the position it was entered in
  for(position in 1:n_fish_fleets) {
    fleet <- fish_order[position]
    il$par$ln_F_mean[,,position] <- log(fish_F_mean[fleet])
    il$par$ln_F_devs[,,,position] <- F_devs_by_fleet[,,,fleet]
    il$par$ln_fish_q[,,position] <- log(fish_q[fleet])
    for(par_idx in 1:2) il$par$fish_fixed_sel_pars[,par_idx,,,position] <- fish_sel_pars[fleet, par_idx]
  } # end position loop

  for(position in 1:n_srv_fleets) {
    fleet <- srv_order[position]
    il$par$ln_srv_q[,,position] <- log(srv_q[fleet])
    for(par_idx in 1:2) il$par$srv_fixed_sel_pars[,par_idx,,,position] <- srv_sel_pars[fleet, par_idx]
  } # end position loop

  il
}

fleet_order_report <- function(fish_order, srv_order) {
  il <- fleet_order_input(fish_order = fish_order, srv_order = srv_order)
  suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep
}

# an array with its last dim, the fleets, put back in the order A, B, C
fleet_order_restore <- function(reported, entered_order) {
  by_position <- matrix(data = reported, ncol = length(entered_order)) # a column per fleet position
  by_fleet <- by_position
  for(position in seq_along(entered_order)) by_fleet[, entered_order[position]] <- by_position[, position]
  array(data = by_fleet, dim = dim(reported))
}

# fleets as listed, and with each list rotated so no fleet keeps its position
fleet_order_fish <- c(2, 3, 1)
fleet_order_srv <- c(2, 1)
fleet_order_base <- fleet_order_report(fish_order = c(1, 2, 3), srv_order = c(1, 2))
fleet_order_moved <- fleet_order_report(fish_order = fleet_order_fish, srv_order = fleet_order_srv)

# reported by fishery fleet and by survey, the fleet being the last dim of each
fleet_order_by_fish <- c("Fmort", "fish_sel", "fish_q", "CAA", "PredCatch", "PredFishIdx", "tot_FAA",
                         "Catch_nLL", "FishIdx_nLL", "FishAgeComps_nLL", "Fmort_nLL")
fleet_order_by_srv <- c("srv_sel", "srv_q", "SrvIAA", "PredSrvIdx", "SrvIdx_nLL", "SrvAgeComps_nLL")

# Tests ----------------------------------------------------------------------

test_that("the population and the joint likelihood do not depend on the order fleets are entered in", {

  base <- fleet_order_base
  moved <- fleet_order_moved

  for(quant_name in c("NAA", "ZAA", "SSB", "Total_Biom", "Rec", "Dynamic_SSB0")) {
    expect_equal(dim(moved[[quant_name]]), dim(base[[quant_name]]))
    expect_equal(moved[[quant_name]], base[[quant_name]], tolerance = 1e-10, label = paste(quant_name, "with the fleets reordered"))
  } # end quant_name loop

  expect_equal(moved$jnLL, base$jnLL, tolerance = 1e-10)

})

test_that("each fishery fleet's selectivity, catch, index and likelihoods follow it to its new position", {

  base <- fleet_order_base
  moved <- fleet_order_moved

  for(quant_name in fleet_order_by_fish) {
    expect_equal(dim(moved[[quant_name]]), dim(base[[quant_name]]))
    expect_equal(dim(base[[quant_name]])[length(dim(base[[quant_name]]))], 3, label = paste("fleets in the last dim of", quant_name))
    expect_equal(fleet_order_restore(reported = moved[[quant_name]], entered_order = fleet_order_fish), base[[quant_name]],
                 tolerance = 1e-10, label = paste(quant_name, "put back in the first order"))
  } # end quant_name loop

})

test_that("each survey's selectivity, index and likelihoods follow it to its new position", {

  base <- fleet_order_base
  moved <- fleet_order_moved

  for(quant_name in fleet_order_by_srv) {
    expect_equal(dim(moved[[quant_name]]), dim(base[[quant_name]]))
    expect_equal(dim(base[[quant_name]])[length(dim(base[[quant_name]]))], 2, label = paste("surveys in the last dim of", quant_name))
    expect_equal(fleet_order_restore(reported = moved[[quant_name]], entered_order = fleet_order_srv), base[[quant_name]],
                 tolerance = 1e-10, label = paste(quant_name, "put back in the first order"))
  } # end quant_name loop

})

test_that("the fleets differ, so an output left in its old position would not match", {

  base <- fleet_order_base
  moved <- fleet_order_moved

  # compared position for position, without putting the fleets back, every fleet output disagrees
  for(quant_name in c(fleet_order_by_fish, fleet_order_by_srv)) {
    expect_false(isTRUE(all.equal(moved[[quant_name]], base[[quant_name]], tolerance = 1e-6)),
                 label = paste(quant_name, "agrees position for position"))
  } # end quant_name loop

})
