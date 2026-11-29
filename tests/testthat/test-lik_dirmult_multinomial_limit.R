# The Dirichlet-multinomial fit through the whole model tends to stats::dmultinom of the counts as theta
# grows (1e-4 at ln theta 14, the gap closing as 1 / theta), sits a constant away from the multinomial
# option whatever the parameters, and each region and fleet reads its own theta.

# Setup ----------------------------------------------------------------------

dirmult_n_regions <- 2
dirmult_n_yrs <- 11
dirmult_n_ages <- 7
dirmult_n_fish_fleets <- 2

# sweep model with ages fit by region as whole fish counted at age, under a chosen likelihood
dirmult_input <- function(like_type) {

  n_regions <- dirmult_n_regions
  n_yrs <- dirmult_n_yrs
  n_ages <- dirmult_n_ages
  n_fish_fleets <- dirmult_n_fish_fleets

  il <- suppressWarnings(suppressMessages(sweep_input(
    dims = list(n_regions = n_regions, n_sexes = 1, n_fish_fleets = n_fish_fleets, n_yrs = n_yrs, n_ages = n_ages),
    fishidx = list(
      FishAgeComps_Type = c("spltRspltS_Year_1-terminal_Fleet_1", "spltRspltS_Year_1-terminal_Fleet_2"),
      FishAgeComps_LikeType = c(like_type, like_type)
    ),
    srvidx = list(
      SrvAgeComps_Type = "spltRspltS_Year_1-terminal_Fleet_1",
      SrvAgeComps_LikeType = like_type
    )
  )))

  # at least one fish in every age, so the proportions times the sample size are whole counts
  set.seed(37)
  for(r in 1:n_regions) {
    for(y in 1:n_yrs) {

      for(f in 1:n_fish_fleets) {
        fish_counts <- 1 + as.numeric(stats::rmultinom(n = 1, size = 50 + 15 * f + y, prob = stats::runif(n = n_ages, min = 0.5, max = 2)))
        il$data$ObsFishAgeComps[r,y,1,,1,f] <- fish_counts / sum(fish_counts)
        il$data$ISS_FishAgeComps[r,y,1,1,f] <- sum(fish_counts)
      } # end f loop

      srv_counts <- 1 + as.numeric(stats::rmultinom(n = 1, size = 40 + y, prob = stats::runif(n = n_ages, min = 0.5, max = 2)))
      il$data$ObsSrvAgeComps[r,y,1,,1,1] <- srv_counts / sum(srv_counts)
      il$data$ISS_SrvAgeComps[r,y,1,1,1] <- sum(srv_counts)

    } # end y loop
  } # end r loop

  il$data$addtocomp <- 0 # no small constant on the proportions, so the density is of the counts alone

  # fleets fished at different rates
  il$par$ln_F_mean[,,1] <- log(0.09)
  il$par$ln_F_mean[,,2] <- log(0.22)

  il
}

dirmult_report <- function(il, ln_theta) {
  if(!is.null(ln_theta)) {
    il$par$ln_FishAge_theta[] <- ln_theta
    il$par$ln_SrvAge_theta[] <- ln_theta
  }
  suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep
}

# multinomial log density of each fishery sample, from stats::dmultinom at the predicted proportions
dirmult_fish_log_density <- function(il, rep) {
  log_density <- array(data = 0, dim = c(dirmult_n_regions, dirmult_n_yrs, dirmult_n_fish_fleets))
  for(r in 1:dirmult_n_regions) {
    for(y in 1:dirmult_n_yrs) {
      for(f in 1:dirmult_n_fish_fleets) {
        counts <- round(il$data$ObsFishAgeComps[r,y,1,,1,f] * il$data$ISS_FishAgeComps[r,y,1,1,f])
        pred_prop <- rep$CAA[1,r,y,1,,1,f] / sum(rep$CAA[1,r,y,1,,1,f])
        log_density[r,y,f] <- stats::dmultinom(x = counts, prob = pred_prop, log = TRUE)
      } # end f loop
    } # end y loop
  } # end r loop
  log_density
}

# and of each survey sample
dirmult_srv_log_density <- function(il, rep) {
  log_density <- array(data = 0, dim = c(dirmult_n_regions, dirmult_n_yrs))
  for(r in 1:dirmult_n_regions) {
    for(y in 1:dirmult_n_yrs) {
      counts <- round(il$data$ObsSrvAgeComps[r,y,1,,1,1] * il$data$ISS_SrvAgeComps[r,y,1,1,1])
      pred_prop <- rep$SrvIAA[1,r,y,1,,1,1] / sum(rep$SrvIAA[1,r,y,1,,1,1])
      log_density[r,y] <- stats::dmultinom(x = counts, prob = pred_prop, log = TRUE)
    } # end y loop
  } # end r loop
  log_density
}

# large enough that the gap to the multinomial is under 1e-4 of the likelihood, fit well or badly
dirmult_large_ln_theta <- 14

dirmult_il <- dirmult_input(like_type = "Dirichlet-Multinomial")
dirmult_large_theta <- dirmult_report(il = dirmult_il, ln_theta = dirmult_large_ln_theta)

# Tests ----------------------------------------------------------------------

test_that("a Dirichlet-multinomial with a large theta is the multinomial density of the counts", {

  il <- dirmult_il
  rep <- dirmult_large_theta

  # the samples are whole counts
  counts <- il$data$ObsFishAgeComps[2,5,1,,1,2] * il$data$ISS_FishAgeComps[2,5,1,1,2]
  expect_equal(counts, round(counts), tolerance = 1e-10)

  expect_equal(dim(rep$FishAgeComps_nLL), c(dirmult_n_regions, dirmult_n_yrs, 1, 1, dirmult_n_fish_fleets))
  expect_equal(rep$FishAgeComps_nLL[,,1,1,], -dirmult_fish_log_density(il = il, rep = rep), tolerance = 1e-4)

  expect_equal(dim(rep$SrvAgeComps_nLL), c(dirmult_n_regions, dirmult_n_yrs, 1, 1, 1))
  expect_equal(rep$SrvAgeComps_nLL[,,1,1,1], -dirmult_srv_log_density(il = il, rep = rep), tolerance = 1e-4)

})

test_that("the gap to the multinomial closes in proportion to 1 / theta, and is wide at a small theta", {

  il <- dirmult_il
  multinomial_nLL <- -sum(dirmult_fish_log_density(il = il, rep = dirmult_large_theta)) # predictions do not depend on theta

  gap <- rep(0, 3)
  ln_theta <- c(0, 8, 10)
  for(i in 1:3) gap[i] <- sum(dirmult_report(il = il, ln_theta = ln_theta[i])$FishAgeComps_nLL) - multinomial_nLL

  # theta larger by exp(2) leaves a gap smaller by exp(2)
  expect_equal(gap[2] / gap[3], exp(2), tolerance = 0.01)

  # at theta of one the likelihood is far from the multinomial, so the limit above is not met by any theta
  expect_gt(abs(gap[1]), 1)

})

test_that("at a large theta it differs from the multinomial option by the same amount whatever the parameters", {

  # the multinomial option is measured from a perfect fit, so the two differ by the density at a perfect fit
  il_dirmult <- dirmult_il
  il_multinomial <- dirmult_input(like_type = "Multinomial")

  perfect_fit <- 0
  for(r in 1:dirmult_n_regions) {
    for(y in 1:dirmult_n_yrs) {
      for(f in 1:dirmult_n_fish_fleets) {
        counts <- round(il_dirmult$data$ObsFishAgeComps[r,y,1,,1,f] * il_dirmult$data$ISS_FishAgeComps[r,y,1,1,f])
        perfect_fit <- perfect_fit + stats::dmultinom(x = counts, prob = counts / sum(counts), log = TRUE)
      } # end f loop
    } # end y loop
  } # end r loop

  # at the starting fishing mortality, and at one that predicts different ages in the catch
  difference <- rep(0, 2)
  multinomial_total <- rep(0, 2)
  F_multiplier <- c(1, 3)
  for(i in 1:2) {
    il_dirmult$par$ln_F_mean[] <- dirmult_il$par$ln_F_mean + log(F_multiplier[i])
    il_multinomial$par$ln_F_mean[] <- dirmult_il$par$ln_F_mean + log(F_multiplier[i])
    multinomial_total[i] <- sum(dirmult_report(il = il_multinomial, ln_theta = NULL)$FishAgeComps_nLL)
    difference[i] <- sum(dirmult_report(il = il_dirmult, ln_theta = dirmult_large_ln_theta)$FishAgeComps_nLL) - multinomial_total[i]
  } # end i loop

  expect_gt(abs(multinomial_total[2] - multinomial_total[1]), 1) # the fit to the ages did change
  expect_equal(difference[1], -perfect_fit, tolerance = 1e-4)
  expect_equal(difference[2], -perfect_fit, tolerance = 1e-4)

})

test_that("each region and fleet reads its own theta", {

  il <- dirmult_il
  il$par$ln_FishAge_theta[] <- 1
  il$par$ln_SrvAge_theta[] <- 1
  base <- dirmult_report(il = il, ln_theta = NULL)

  expect_equal(dim(il$par$ln_FishAge_theta), c(dirmult_n_regions, 1, dirmult_n_fish_fleets))

  for(r in 1:dirmult_n_regions) {
    for(f in 1:dirmult_n_fish_fleets) {

      il_one <- il
      il_one$par$ln_FishAge_theta[r,1,f] <- 2
      one_theta <- dirmult_report(il = il_one, ln_theta = NULL)

      # every year of that region and fleet moves, and no other sample does
      moved <- one_theta$FishAgeComps_nLL[,,1,1,] != base$FishAgeComps_nLL[,,1,1,]
      expected_moved <- array(data = FALSE, dim = c(dirmult_n_regions, dirmult_n_yrs, dirmult_n_fish_fleets))
      expected_moved[r,,f] <- TRUE
      expect_equal(moved, expected_moved, label = sprintf("samples moved by the theta of region %d fleet %d", r, f))
      expect_equal(one_theta$SrvAgeComps_nLL, base$SrvAgeComps_nLL, tolerance = 1e-12)

    } # end f loop
  } # end r loop

  # and the survey's theta moves the survey alone
  il_srv <- il
  il_srv$par$ln_SrvAge_theta[2,1,1] <- 2
  srv_theta <- dirmult_report(il = il_srv, ln_theta = NULL)
  expect_equal(srv_theta$FishAgeComps_nLL, base$FishAgeComps_nLL, tolerance = 1e-12)
  expect_equal(srv_theta$SrvAgeComps_nLL[1,,1,1,1], base$SrvAgeComps_nLL[1,,1,1,1], tolerance = 1e-12)
  expect_true(all(srv_theta$SrvAgeComps_nLL[2,,1,1,1] != base$SrvAgeComps_nLL[2,,1,1,1]))

})
