# The input sample size the operating model gives a new year from that year's fishing mortality, against the rule
# written out by hand (1e-12), i.e. scaled between the smallest and largest past sample size by F over the largest past F,
# capped at the largest, the smallest at F of zero, the past mean when no past year was fished, and zero with no past.

library(SPoRC)
library(testthat)

# Setup ----------------------------------------------------------------------

# two regions, four past years and the new year 5, one season, one sex, two fleets, one replicate
iss_hand <- list(
  # past sample sizes [region, year, fleet], where region 1 fleet 2 was never sampled, and one year is missing a sample
  ISS = array(c(120, 0,   # year 1: regions 1 and 2, fleet 1
                200, 80,  # year 2
                0,   60,  # year 3: region 1 not sampled
                160, 100, # year 4
                0, 30, 0, 50, 0, 40, 0, 20), # fleet 2, years 1 to 4: region 1 never sampled
              dim = c(2, 4, 2)),
  # past fishing mortality [region, year, fleet], where region 2 fleet 2 was never fished
  Fmort = array(c(0.10, 0.20, # year 1: regions 1 and 2, fleet 1
                  0.30, 0.25, # year 2
                  0.20, 0.15, # year 3
                  0.40, 0.05, # year 4
                  0.10, 0, 0.10, 0, 0.10, 0, 0.10, 0),
                dim = c(2, 4, 2))
)

# the function's arrays [region, year, season, sex, fleet, replicate] with the new year's F in year 5
iss_hand_predict <- function(F_new) {
  ISS_FishComps <- array(0, dim = c(2, 5, 1, 1, 2, 1))
  Fmort <- array(0, dim = c(2, 5, 1, 2, 1))
  ISS_FishComps[,1:4,1,1,,1] <- iss_hand$ISS
  Fmort[,1:4,1,,1] <- iss_hand$Fmort
  Fmort[,5,1,,1] <- F_new # [region, fleet]
  SPoRC:::predict_sim_fish_iss_fmort(ISS_FishComps = ISS_FishComps, Fmort = Fmort, y = 5, seas = 1, sim = 1)
}

# the rule for one region and fleet, from its past years with a sample
iss_hand_calc <- function(r, f, F_new) {
  sampled <- which(iss_hand$ISS[r,,f] > 0)
  if(length(sampled) == 0) return(0) # never sampled
  past_iss <- iss_hand$ISS[r,sampled,f]
  largest_F <- max(iss_hand$Fmort[r,sampled,f])
  if(largest_F <= 0) return(mean(past_iss)) # never fished in a sampled year, so nothing to scale by
  min(past_iss) + min(F_new / largest_F, 1) * (max(past_iss) - min(past_iss))
}

# Tests ----------------------------------------------------------------------

test_that("the new year's sample size is scaled by its F between the smallest and largest past sample sizes", {

  # the new year's F [region, fleet], at half the largest past F, above it, and in fleets with no history to scale by
  F_new <- matrix(c(0.15, 0.60, 0.20, 0.30), nrow = 2)
  predicted <- iss_hand_predict(F_new)

  for(r in 1:2) {
    for(f in 1:2) {
      expect_equal(predicted[r,5,1,1,f], iss_hand_calc(r, f, F_new[r,f]), tolerance = 1e-12, label = sprintf("region %d fleet %d", r, f))
    } # end f loop
  } # end r loop

  # region 1 fleet 1 is sampled in years 1, 2 and 4 at 120, 200 and 160, and fished hardest in year 4 at 0.40
  expect_equal(predicted[1,5,1,1,1], 120 + 0.15 / 0.40 * (200 - 120), tolerance = 1e-12)
  # region 2 fleet 1 has F above every past year's, so the largest past sample size
  expect_equal(predicted[2,5,1,1,1], 100, tolerance = 1e-12)
  # region 1 fleet 2 was never sampled, and region 2 fleet 2 was sampled but never fished
  expect_equal(predicted[1,5,1,1,2], 0)
  expect_equal(predicted[2,5,1,1,2], mean(c(30, 50, 40, 20)), tolerance = 1e-12)

  # the past years are returned as they were
  expect_equal(predicted[,1:4,1,1,], iss_hand$ISS, tolerance = 1e-12)

})

test_that("a new year with no fishing gets the smallest past sample size", {

  predicted <- iss_hand_predict(matrix(0, nrow = 2, ncol = 2))
  expect_equal(predicted[1,5,1,1,1], 120, tolerance = 1e-12)
  expect_equal(predicted[2,5,1,1,1], 60, tolerance = 1e-12)

})
