# The order regions are entered in does not change the model, since each region keeps its numbers, catch, indices and
# likelihoods wherever it sits, and the objective is the same (1e-10). The same for the sexes, apart from spawning
# biomass, which is of whichever sex is entered first.

# Setup ----------------------------------------------------------------------

order_n_regions <- 3
order_n_yrs <- 11
order_n_ages <- 7
order_n_fish_fleets <- 2

# what each region and sex is given, by its own number whatever position it is entered in
order_movement <- rbind(c(0.7, 0.2, 0.1), c(0.05, 0.8, 0.15), c(0.3, 0.1, 0.6)) # a row per region left, a column per region reached
order_region_rec_share <- c(0.5, 0.3, 0.2)
order_sex_rec_share <- c(0.45, 0.55)
order_region_M <- c(0.16, 0.22, 0.3)
order_sex_M_multiplier <- c(1, 1.25)
order_region_weight_multiplier <- c(0.8, 1, 1.3)
order_sex_weight_multiplier <- c(1, 0.75)
order_sex_maturity_multiplier <- c(1, 0.85)
order_region_F <- rbind(c(0.05, 0.12), c(0.09, 0.2), c(0.14, 0.07)) # a row per region, a column per fishery fleet

# deviations and data by region, year, age, sex and fleet, drawn once
set.seed(97)
order_rec_devs <- array(
  data = stats::rnorm(n = order_n_regions * order_n_yrs, mean = 0, sd = 0.3),
  dim = c(order_n_regions, order_n_yrs)
)
order_init_devs <- array(
  data = stats::rnorm(n = order_n_regions * (order_n_ages - 1) * 2, mean = 0, sd = 0.2),
  dim = c(order_n_regions, order_n_ages - 1, 2)
)
order_F_devs <- array(
  data = stats::rnorm(n = order_n_regions * order_n_yrs * order_n_fish_fleets, mean = 0, sd = 0.15),
  dim = c(order_n_regions, order_n_yrs, order_n_fish_fleets)
)
order_obs_catch <- array(
  data = stats::runif(n = order_n_regions * order_n_yrs * order_n_fish_fleets, min = 5e3, max = 2e4),
  dim = c(order_n_regions, order_n_yrs, order_n_fish_fleets)
)
order_obs_fish_idx <- array(
  data = stats::runif(n = order_n_regions * order_n_yrs * order_n_fish_fleets, min = 5e4, max = 2e5),
  dim = c(order_n_regions, order_n_yrs, order_n_fish_fleets)
)
order_obs_srv_idx <- array(
  data = stats::runif(n = order_n_regions * order_n_yrs, min = 5e4, max = 2e5),
  dim = c(order_n_regions, order_n_yrs)
)
order_obs_fish_ages <- array(
  data = stats::runif(n = order_n_regions * order_n_yrs * order_n_ages * 2 * order_n_fish_fleets, min = 0.5, max = 2),
  dim = c(order_n_regions, order_n_yrs, order_n_ages, 2, order_n_fish_fleets)
)
order_obs_srv_ages <- array(
  data = stats::runif(n = order_n_regions * order_n_yrs * order_n_ages * 2, min = 0.5, max = 2),
  dim = c(order_n_regions, order_n_yrs, order_n_ages, 2)
)

# sweep model with the regions and sexes entered in a chosen order
order_input <- function(region_order = c(1, 2, 3), sex_order = c(1, 2)) {

  n_regions <- order_n_regions
  n_yrs <- order_n_yrs
  n_fish_fleets <- order_n_fish_fleets

  il <- suppressWarnings(suppressMessages(sweep_input(
    dims = list(n_regions = n_regions, n_sexes = 2, n_fish_fleets = n_fish_fleets, n_yrs = n_yrs, n_ages = order_n_ages),
    fishidx = list(FishAgeComps_Type = c("spltRspltS_Year_1-terminal_Fleet_1", "spltRspltS_Year_1-terminal_Fleet_2")),
    srvidx = list(SrvAgeComps_Type = "spltRspltS_Year_1-terminal_Fleet_1")
  )))

  for(r in 1:n_regions) {

    region <- region_order[r] # the region entered in position r

    # recruitment, movement out of the region and the survey
    il$par$ln_RecDevs[1,r,] <- order_rec_devs[region,]
    for(r_to in 1:n_regions) il$data$Fixed_Movement[1,r,r_to,,,,] <- order_movement[region, region_order[r_to]]
    il$par$ln_srv_q[r,1,1] <- log(0.5 + 0.3 * region)
    il$data$ObsSrvIdx[r,,1,1] <- order_obs_srv_idx[region,]

    # fishing
    for(f in 1:n_fish_fleets) {
      il$par$ln_F_mean[r,1,f] <- log(order_region_F[region,f])
      il$par$ln_F_devs[r,,1,f] <- order_F_devs[region,,f]
      il$par$ln_fish_q[r,1,f] <- log(0.3 + 0.2 * region + 0.5 * f)
      il$data$ObsCatch[r,,1,f] <- order_obs_catch[region,,f]
      il$data$ObsFishIdx[r,,1,f] <- order_obs_fish_idx[region,,f]
    } # end f loop

    for(s in 1:2) {

      sex <- sex_order[s] # the sex entered in position s

      # biology
      il$data$Fixed_natmort[1,r,,,,s] <- order_region_M[region] * order_sex_M_multiplier[sex]
      il$data$WAA[1,r,,,,s] <- il$data$WAA[1,r,,,,s] * order_region_weight_multiplier[region] * order_sex_weight_multiplier[sex]
      il$data$WAA_fish[1,r,,,,s,] <- il$data$WAA_fish[1,r,,,,s,] * order_region_weight_multiplier[region] * order_sex_weight_multiplier[sex]
      il$data$WAA_srv[1,r,,,,s,] <- il$data$WAA_srv[1,r,,,,s,] * order_region_weight_multiplier[region] * order_sex_weight_multiplier[sex]
      il$data$MatAA[1,r,,,,s] <- il$data$MatAA[1,r,,,,s] * order_sex_maturity_multiplier[sex]
      il$par$ln_InitDevs[1,r,,s] <- order_init_devs[region,,sex]

      # survey selectivity and ages
      il$par$srv_fixed_sel_pars[r,1,1,s,1] <- log(1.5 + 0.4 * region + 0.3 * sex)
      il$par$srv_fixed_sel_pars[r,2,1,s,1] <- log(1.2)
      for(y in 1:n_yrs) il$data$ObsSrvAgeComps[r,y,1,,s,1] <- order_obs_srv_ages[region,y,,sex] / sum(order_obs_srv_ages[region,y,,sex])

      # fishery selectivity and ages
      for(f in 1:n_fish_fleets) {
        il$par$fish_fixed_sel_pars[r,1,1,s,f] <- log(2 + 0.5 * region + 0.4 * sex + 0.6 * f)
        il$par$fish_fixed_sel_pars[r,2,1,s,f] <- log(0.8 + 0.2 * region)
        for(y in 1:n_yrs) il$data$ObsFishAgeComps[r,y,1,,s,f] <- order_obs_fish_ages[region,y,,sex,f] / sum(order_obs_fish_ages[region,y,,sex,f])
      } # end f loop

    } # end s loop
  } # end r loop

  # share of recruits by region, as log ratios to the region entered first, and the share that is the sex entered first
  for(r in 2:n_regions) il$par$rec_region_prop_pars[1,r - 1] <- log(order_region_rec_share[region_order[r]] / order_region_rec_share[region_order[1]])
  il$par$sexratio_pars[] <- stats::qlogis(order_sex_rec_share[sex_order[1]])

  il
}

order_report <- function(il) {
  suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep
}

# a reported array with its regions (or sexes) put back in their own order, along each dim that is one
order_restore <- function(reported, entered_order, order_dims) {
  index <- vector(mode = "list", length = length(dim(reported)))
  for(d in seq_along(dim(reported))) index[[d]] <- seq_len(dim(reported)[d])
  for(d in order_dims) index[[d]] <- order(entered_order) # where each region or sex was entered
  restored <- do.call(what = "[", args = c(list(reported), index, list(drop = FALSE)))
  dimnames(restored) <- NULL # movement is reported with region and sex labels, which would follow the positions
  restored
}

# a reported array as first entered, without its labels
order_as_entered <- function(reported) {
  dimnames(reported) <- NULL
  reported
}

# which dim of each reported quantity is region (movement has the region left and the region reached), and which is sex
order_region_dims <- list(
  NAA = 2, ZAA = 2, natmort = 2, SSB = 2, Total_Biom = 2, Rec = 2, Dynamic_SSB0 = 2, rec_region_prop = 2, Movement = c(2, 3),
  fish_sel = 2, srv_sel = 2, CAA = 2, SrvIAA = 2, PredCatch = 2, PredFishIdx = 2, PredSrvIdx = 2,
  Fmort = 1, fish_q = 1, srv_q = 1, Catch_nLL = 1, FishIdx_nLL = 1, SrvIdx_nLL = 1, FishAgeComps_nLL = 1, SrvAgeComps_nLL = 1
)
order_sex_dims <- list(
  NAA = 6, ZAA = 6, natmort = 6, Movement = 7, fish_sel = 6, srv_sel = 6, CAA = 6, SrvIAA = 6, FishAgeComps_nLL = 4, SrvAgeComps_nLL = 4
)

# quantities with no sex dim that do not depend on which sex spawns
order_summed_over_sexes <- c("Total_Biom", "Rec", "rec_region_prop", "PredCatch", "PredFishIdx", "PredSrvIdx", "Fmort", "fish_q", "srv_q",
                             "Catch_nLL", "FishIdx_nLL", "SrvIdx_nLL")

order_base_il <- order_input()
order_base <- order_report(order_base_il)

# and with the regions, then the sexes, entered in another order
order_regions_312 <- order_report(order_input(region_order = c(3, 1, 2)))
order_sexes_21 <- order_report(order_input(sex_order = c(2, 1)))

# Tests ----------------------------------------------------------------------

test_that("regions entered in another order are the same model, region for region", {

  region_order <- c(3, 1, 2)
  reordered <- order_regions_312

  for(quant_name in names(order_region_dims)) {

    # the dims named are regions
    region_dims <- order_region_dims[[quant_name]]
    expect_false(is.null(order_base[[quant_name]]), label = paste(quant_name, "is reported"))
    expect_equal(as.numeric(dim(order_base[[quant_name]])[region_dims]), rep(order_n_regions, length(region_dims)), label = paste("region dims of", quant_name))

    restored <- order_restore(reported = reordered[[quant_name]], entered_order = region_order, order_dims = region_dims)
    expect_equal(restored, order_as_entered(order_base[[quant_name]]), tolerance = 1e-10, label = paste(quant_name, "with regions entered as 3, 1, 2"))

  } # end quant_name loop

  # the stock total and the objective have no region to follow
  expect_equal(reordered$Aggregated_SSB, order_base$Aggregated_SSB, tolerance = 1e-10)
  expect_equal(reordered$jnLL, order_base$jnLL, tolerance = 1e-10)

})

test_that("the regions differ, so position for position the two orders disagree", {

  reordered <- order_regions_312

  for(quant_name in c("NAA", "SSB", "Rec", "PredCatch", "PredSrvIdx", "Fmort", "Movement", "FishAgeComps_nLL")) {
    expect_false(isTRUE(all.equal(order_as_entered(reordered[[quant_name]]), order_as_entered(order_base[[quant_name]]), tolerance = 1e-3)),
                 label = paste(quant_name, "the same position for position"))
  } # end quant_name loop

  # each region keeps the movement, recruits and fishing it was given
  expect_equal(as.numeric(order_base$Movement[1,,,4,1,3,1]), as.numeric(order_movement), tolerance = 1e-12)
  expect_equal(as.numeric(order_base$rec_region_prop), order_region_rec_share, tolerance = 1e-12)
  expect_equal(as.numeric(reordered$rec_region_prop), order_region_rec_share[c(3, 1, 2)], tolerance = 1e-12)
  expect_equal(order_base$Fmort[,4,1,], order_region_F * exp(order_F_devs[,4,]), tolerance = 1e-12)

})

test_that("the sexes entered in the other order are the same model, sex for sex", {

  sex_order <- c(2, 1)
  swapped <- order_sexes_21

  for(quant_name in names(order_sex_dims)) {
    sex_dim <- order_sex_dims[[quant_name]]
    expect_equal(as.numeric(dim(order_base[[quant_name]])[sex_dim]), 2, label = paste("sex dim of", quant_name))
    restored <- order_restore(reported = swapped[[quant_name]], entered_order = sex_order, order_dims = sex_dim)
    expect_equal(restored, order_as_entered(order_base[[quant_name]]), tolerance = 1e-10, label = paste(quant_name, "with the sexes entered as 2, 1"))
  } # end quant_name loop

  # what is summed over the sexes, and the objective
  for(quant_name in order_summed_over_sexes) {
    expect_equal(swapped[[quant_name]], order_base[[quant_name]], tolerance = 1e-10, label = paste(quant_name, "with the sexes entered as 2, 1"))
  } # end quant_name loop
  expect_equal(swapped$jnLL, order_base$jnLL, tolerance = 1e-10)

  # the sexes differ, so position for position the numbers disagree
  expect_false(isTRUE(all.equal(swapped$NAA, order_base$NAA, tolerance = 1e-3)))
  expect_equal(range(order_base$sexratio[1,,,1]), rep(order_sex_rec_share[1], 2), tolerance = 1e-12)
  expect_equal(range(swapped$sexratio[1,,,1]), rep(order_sex_rec_share[2], 2), tolerance = 1e-12)

})

test_that("spawning biomass is of whichever sex is entered first", {

  il <- order_base_il
  swapped <- order_sexes_21
  expect_equal(as.numeric(il$data$t_spawn), 0) # spawning at the start of the year

  # mature biomass of the second sex of the model as first entered, summed by hand from its numbers at age
  for(r in 1:order_n_regions) {
    for(y in 1:order_n_yrs) {
      second_sex_biomass <- 0
      for(a in 1:order_n_ages) second_sex_biomass <- second_sex_biomass + order_base$NAA[1,r,y,1,a,2] * il$data$WAA[1,r,y,1,a,2] * il$data$MatAA[1,r,y,1,a,2]
      expect_equal(swapped$SSB[1,r,y], second_sex_biomass, tolerance = 1e-10, label = sprintf("spawning biomass of the sex entered first, region %d year %d", r, y))
    } # end y loop
  } # end r loop

  # which is not the first sex's
  expect_true(all(abs(swapped$SSB / order_base$SSB - 1) > 0.05))

})

test_that("regions and sexes both entered in another order are still the same model", {

  region_order <- c(2, 3, 1)
  sex_order <- c(2, 1)
  reordered <- order_report(order_input(region_order = region_order, sex_order = sex_order))

  for(quant_name in names(order_sex_dims)) {
    restored <- order_restore(reported = reordered[[quant_name]], entered_order = region_order, order_dims = order_region_dims[[quant_name]])
    restored <- order_restore(reported = restored, entered_order = sex_order, order_dims = order_sex_dims[[quant_name]])
    expect_equal(restored, order_as_entered(order_base[[quant_name]]), tolerance = 1e-10, label = paste(quant_name, "with regions entered as 2, 3, 1 and sexes as 2, 1"))
  } # end quant_name loop

  for(quant_name in order_summed_over_sexes) {
    restored <- order_restore(reported = reordered[[quant_name]], entered_order = region_order, order_dims = order_region_dims[[quant_name]])
    expect_equal(restored, order_as_entered(order_base[[quant_name]]), tolerance = 1e-10, label = paste(quant_name, "with regions entered as 2, 3, 1 and sexes as 2, 1"))
  } # end quant_name loop

  expect_equal(reordered$jnLL, order_base$jnLL, tolerance = 1e-10)

})
