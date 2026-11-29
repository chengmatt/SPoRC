# One year of one data source taken out lowers that source's likelihood by the log density of the values
# taken out (stats::dnorm on the log scale, stats::dmultinom for compositions, 1e-8) and moves nothing else.
# A catch recorded and switched off is a closure, which is a different model, and is checked apart.

# Setup ----------------------------------------------------------------------

missing_year_n_regions <- 2
missing_year_n_yrs <- 11
missing_year_n_ages <- 7

# sweep model with compositions fit by region, every observation different from its neighbors
missing_year_input <- function() {

  n_regions <- missing_year_n_regions
  n_yrs <- missing_year_n_yrs
  n_ages <- missing_year_n_ages
  n_fish_fleets <- 2

  il <- suppressWarnings(suppressMessages(sweep_input(
    dims = list(n_regions = n_regions, n_sexes = 1, n_fish_fleets = n_fish_fleets, n_yrs = n_yrs, n_ages = n_ages),
    fishidx = list(FishAgeComps_Type = c("spltRspltS_Year_1-terminal_Fleet_1", "spltRspltS_Year_1-terminal_Fleet_2")),
    srvidx = list(SrvAgeComps_Type = "spltRspltS_Year_1-terminal_Fleet_1")
  )))

  set.seed(29)
  il$data$ObsCatch[] <- stats::runif(n = length(il$data$ObsCatch), min = 5e3, max = 2e4)
  il$data$ObsFishIdx[] <- stats::runif(n = length(il$data$ObsFishIdx), min = 5e4, max = 2e5)
  il$data$ObsSrvIdx[] <- stats::runif(n = length(il$data$ObsSrvIdx), min = 5e4, max = 2e5)
  il$data$ObsFishIdx_SE[] <- stats::runif(n = length(il$data$ObsFishIdx_SE), min = 0.1, max = 0.4)
  il$data$ObsSrvIdx_SE[] <- stats::runif(n = length(il$data$ObsSrvIdx_SE), min = 0.1, max = 0.4)
  il$par$ln_sigmaC[] <- log(stats::runif(n = length(il$par$ln_sigmaC), min = 0.05, max = 0.2))

  # compositions as whole fish counted at age, at least one in every age, so stats::dmultinom can read them
  for(r in 1:n_regions) {
    for(y in 1:n_yrs) {

      for(f in 1:n_fish_fleets) {
        fish_counts <- 1 + as.numeric(stats::rmultinom(n = 1, size = 60 + 10 * f + y, prob = stats::runif(n = n_ages, min = 0.5, max = 2)))
        il$data$ObsFishAgeComps[r,y,1,,1,f] <- fish_counts / sum(fish_counts)
        il$data$ISS_FishAgeComps[r,y,1,1,f] <- sum(fish_counts)
      } # end f loop

      srv_counts <- 1 + as.numeric(stats::rmultinom(n = 1, size = 40 + y, prob = stats::runif(n = n_ages, min = 0.5, max = 2)))
      il$data$ObsSrvAgeComps[r,y,1,,1,1] <- srv_counts / sum(srv_counts)
      il$data$ISS_SrvAgeComps[r,y,1,1,1] <- sum(srv_counts)

    } # end y loop
  } # end r loop

  # no small constants added to observations or predictions, so the densities below are the whole likelihood
  il$data$addtocomp <- 0
  il$data$addtofishidx <- 0
  il$data$addtosrvidx <- 0

  il
}

missing_year_report <- function(il) {
  suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep
}

# base model, run once for all tests
missing_year_il <- missing_year_input()
missing_year_base <- missing_year_report(missing_year_il)

# only one cell of one likelihood moves, to zero, by the density given, and the joint likelihood falls by as much
expect_only_own_component_moves <- function(base, dropped, own_name, own_cell, log_density) {

  nLL_names <- setdiff(grep("_nLL$", names(base), value = TRUE), "jnLL")
  expect_true(own_name %in% nLL_names)

  # every other likelihood, and the population behind them
  for(nLL_name in setdiff(nLL_names, own_name)) {
    expect_equal(dropped[[nLL_name]], base[[nLL_name]], tolerance = 1e-12, label = paste(nLL_name, "with a year of", own_name, "taken out"))
  } # end nLL_name loop
  expect_equal(dropped$NAA, base$NAA, tolerance = 1e-12)
  expect_equal(dropped$SSB, base$SSB, tolerance = 1e-12)

  # its own likelihood, cell by cell
  expect_equal(dim(dropped[[own_name]]), dim(base[[own_name]]))
  changed <- which(dropped[[own_name]] != base[[own_name]])
  expect_equal(changed, own_cell, label = paste("cell of", own_name, "that moved"))
  expect_equal(dropped[[own_name]][own_cell], 0)

  # the cell taken out was the log density of its observations, and was not zero
  expect_gt(abs(log_density), 1e-3)
  expect_equal(base[[own_name]][own_cell], -log_density, tolerance = 1e-8, label = paste("the", own_name, "taken out"))
  expect_equal(base$jnLL - dropped$jnLL, -log_density, tolerance = 1e-8, label = paste("fall in jnLL from", own_name))
}

# Tests ----------------------------------------------------------------------

test_that("a missing catch takes out its own lognormal density and the fleet still fishes", {

  r <- 2; y <- 5; f <- 2
  il <- missing_year_il
  base <- missing_year_base

  il$data$ObsCatch[r,y,1,f] <- NA # not recorded, as opposed to recorded and not fit
  il$data$UseCatch[r,y,1,f] <- 0
  dropped <- missing_year_report(il)

  log_density <- stats::dnorm(x = log(missing_year_il$data$ObsCatch[r,y,1,f]), mean = log(base$PredCatch[1,r,y,1,f]),
                              sd = exp(il$par$ln_sigmaC[r,y,1,f]), log = TRUE)
  cells <- arrayInd(seq_along(base$Catch_nLL), dim(base$Catch_nLL))
  own_cell <- which(cells[,1] == r & cells[,2] == y & cells[,4] == f)

  expect_only_own_component_moves(base = base, dropped = dropped, own_name = "Catch_nLL", own_cell = own_cell, log_density = log_density)
  expect_equal(dropped$Fmort, base$Fmort, tolerance = 1e-12)

})

test_that("a catch recorded and switched off closes the fleet that year, which moves the population", {

  r <- 2; y <- 5; f <- 2
  il <- missing_year_il
  base <- missing_year_base

  il$data$UseCatch[r,y,1,f] <- 0 # the catch stays recorded
  closed <- missing_year_report(il)

  # that fleet does not fish in that region and year, and fishes as before everywhere else
  expect_equal(closed$Fmort[r,y,1,f], 0)
  expect_gt(base$Fmort[r,y,1,f], 0)
  not_closed <- closed$Fmort
  not_closed[r,y,1,f] <- base$Fmort[r,y,1,f]
  expect_equal(not_closed, base$Fmort, tolerance = 1e-12)

  # numbers are the same up to that year and higher after it
  expect_equal(closed$NAA[,,1:y,,,], base$NAA[,,1:y,,,], tolerance = 1e-12)
  expect_gt(sum(closed$NAA[,,y + 1,,,]), sum(base$NAA[,,y + 1,,,]))

})

test_that("a missing fishery index takes out its own lognormal density and nothing else", {

  r <- 2; y <- 5; f <- 2
  il <- missing_year_il
  base <- missing_year_base

  il$data$UseFishIdx[r,y,1,f] <- 0
  dropped <- missing_year_report(il)

  log_density <- stats::dnorm(x = log(il$data$ObsFishIdx[r,y,1,f]), mean = log(base$PredFishIdx[1,r,y,1,f]),
                              sd = il$data$ObsFishIdx_SE[r,y,1,f], log = TRUE)
  cells <- arrayInd(seq_along(base$FishIdx_nLL), dim(base$FishIdx_nLL))
  own_cell <- which(cells[,1] == r & cells[,2] == y & cells[,4] == f)

  expect_only_own_component_moves(base = base, dropped = dropped, own_name = "FishIdx_nLL", own_cell = own_cell, log_density = log_density)

})

test_that("a missing survey index takes out its own lognormal density and nothing else", {

  r <- 1; y <- 8
  il <- missing_year_il
  base <- missing_year_base

  il$data$UseSrvIdx[r,y,1,1] <- 0
  dropped <- missing_year_report(il)

  log_density <- stats::dnorm(x = log(il$data$ObsSrvIdx[r,y,1,1]), mean = log(base$PredSrvIdx[1,r,y,1,1]),
                              sd = il$data$ObsSrvIdx_SE[r,y,1,1], log = TRUE)
  cells <- arrayInd(seq_along(base$SrvIdx_nLL), dim(base$SrvIdx_nLL))
  own_cell <- which(cells[,1] == r & cells[,2] == y)

  expect_only_own_component_moves(base = base, dropped = dropped, own_name = "SrvIdx_nLL", own_cell = own_cell, log_density = log_density)

})

test_that("missing fishery ages take out their multinomial density, measured from a perfect fit", {

  r <- 2; y <- 5; f <- 2
  il <- missing_year_il
  base <- missing_year_base

  il$data$UseFishAgeComps[r,y,1,f] <- 0
  dropped <- missing_year_report(il)

  # fish counted at age, and the catch at age the model predicts them from
  counts <- round(il$data$ObsFishAgeComps[r,y,1,,1,f] * il$data$ISS_FishAgeComps[r,y,1,1,f])
  expect_equal(counts / sum(counts), il$data$ObsFishAgeComps[r,y,1,,1,f], tolerance = 1e-12)
  pred_prop <- base$CAA[1,r,y,1,,1,f] / sum(base$CAA[1,r,y,1,,1,f])

  # the likelihood is zero when the predicted proportions are the observed ones
  log_density <- stats::dmultinom(x = counts, prob = pred_prop, log = TRUE) - stats::dmultinom(x = counts, prob = counts / sum(counts), log = TRUE)
  cells <- arrayInd(seq_along(base$FishAgeComps_nLL), dim(base$FishAgeComps_nLL))
  own_cell <- which(cells[,1] == r & cells[,2] == y & cells[,5] == f)

  expect_only_own_component_moves(base = base, dropped = dropped, own_name = "FishAgeComps_nLL", own_cell = own_cell, log_density = log_density)

})

test_that("missing survey ages take out their multinomial density, measured from a perfect fit", {

  r <- 1; y <- 8
  il <- missing_year_il
  base <- missing_year_base

  il$data$UseSrvAgeComps[r,y,1,1] <- 0
  dropped <- missing_year_report(il)

  # fish counted at age, and the survey numbers at age the model predicts them from
  counts <- round(il$data$ObsSrvAgeComps[r,y,1,,1,1] * il$data$ISS_SrvAgeComps[r,y,1,1,1])
  expect_equal(counts / sum(counts), il$data$ObsSrvAgeComps[r,y,1,,1,1], tolerance = 1e-12)
  pred_prop <- base$SrvIAA[1,r,y,1,,1,1] / sum(base$SrvIAA[1,r,y,1,,1,1])

  log_density <- stats::dmultinom(x = counts, prob = pred_prop, log = TRUE) - stats::dmultinom(x = counts, prob = counts / sum(counts), log = TRUE)
  cells <- arrayInd(seq_along(base$SrvAgeComps_nLL), dim(base$SrvAgeComps_nLL))
  own_cell <- which(cells[,1] == r & cells[,2] == y)

  expect_only_own_component_moves(base = base, dropped = dropped, own_name = "SrvAgeComps_nLL", own_cell = own_cell, log_density = log_density)

})

test_that("the densities above are read at the right year, region and fleet", {

  # the same density from a neighboring year, region or fleet is not the one taken out
  r <- 2; y <- 5; f <- 2
  il <- missing_year_il
  base <- missing_year_base
  taken_out <- base$FishIdx_nLL[r,y,1,f]

  for(other in list(c(r, y + 1, f), c(1, y, f), c(r, y, 1))) {
    other_density <- stats::dnorm(x = log(il$data$ObsFishIdx[other[1],other[2],1,other[3]]),
                                  mean = log(base$PredFishIdx[1,other[1],other[2],1,other[3]]),
                                  sd = il$data$ObsFishIdx_SE[other[1],other[2],1,other[3]], log = TRUE)
    expect_gt(abs(taken_out + other_density), 1e-3)
  } # end other loop

})
