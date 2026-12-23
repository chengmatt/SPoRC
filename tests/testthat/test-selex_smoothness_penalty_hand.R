# Each term of the selectivity smoothness penalty against the sum written out by hand (1e-10), i.e. curvature and first
# differences across bins and across years, the dome penalty, mean centering, a bin range, a reference for the first
# year, weights by year, and the smallest number of bins or years each term can be taken over.

library(SPoRC)
library(testthat)

# Setup ----------------------------------------------------------------------

# selectivity [1, year, bin, sex, 1] with a different value in every cell, for 3 years, 4 bins, 2 sexes
smooth_hand_sel <- array(0, dim = c(1, 3, 4, 2, 1))
for(y in 1:3) {
  for(b in 1:4) {
    for(s in 1:2) smooth_hand_sel[1,y,b,s,1] <- c(0.15, 0.55, 0.95, 0.70)[b] * c(1, 0.9, 1.15)[y] * c(1, 0.8)[s]
  } # end s loop
} # end y loop
smooth_hand_log <- log(smooth_hand_sel[1,,,,1]) # [year, bin, sex]

# Tests ----------------------------------------------------------------------

test_that("the bin curvature and bin difference terms match the hand sums, down to the fewest bins each takes", {

  # curvature across bins, divided by the number of bins
  by_hand <- 0
  for(s in 1:2) for(y in 1:3) for(b in 2:3) by_hand <- by_hand - 2 / 4 * (smooth_hand_log[y,b + 1,s] - 2 * smooth_hand_log[y,b,s] + smooth_hand_log[y,b - 1,s])^2
  expect_equal(SPoRC:::Get_Selex_Smoothness_Penalty(smooth_hand_sel, wt_bin_curve = 2), by_hand, tolerance = 1e-10)

  # first difference across bins
  by_hand <- 0
  for(s in 1:2) for(y in 1:3) for(b in 1:3) by_hand <- by_hand - 3 / 4 * (smooth_hand_log[y,b,s] - smooth_hand_log[y,b + 1,s])^2
  expect_equal(SPoRC:::Get_Selex_Smoothness_Penalty(smooth_hand_sel, wt_bin_diff = 3), by_hand, tolerance = 1e-10)

  # not divided by the number of bins when asked
  expect_equal(SPoRC:::Get_Selex_Smoothness_Penalty(smooth_hand_sel, wt_bin_diff = 3, normalize = FALSE), by_hand * 4, tolerance = 1e-10)

  # a range of two bins, 2 and 3, so one difference per year and sex, and no curvature to take
  by_hand <- 0
  for(s in 1:2) for(y in 1:3) by_hand <- by_hand - 3 / 2 * (smooth_hand_log[y,2,s] - smooth_hand_log[y,3,s])^2
  expect_equal(SPoRC:::Get_Selex_Smoothness_Penalty(smooth_hand_sel, wt_bin_diff = 3, bin_range = c(2, 3)), by_hand, tolerance = 1e-10)
  expect_lt(by_hand, -0.1)
  expect_equal(SPoRC:::Get_Selex_Smoothness_Penalty(smooth_hand_sel, wt_bin_curve = 2, bin_range = c(2, 3)), 0)

  # three bins is the fewest with a curvature, so one per year and sex
  by_hand <- 0
  for(s in 1:2) for(y in 1:3) by_hand <- by_hand - 2 / 3 * (smooth_hand_log[y,4,s] - 2 * smooth_hand_log[y,3,s] + smooth_hand_log[y,2,s])^2
  expect_equal(SPoRC:::Get_Selex_Smoothness_Penalty(smooth_hand_sel, wt_bin_curve = 2, bin_range = c(2, 4)), by_hand, tolerance = 1e-10)

})

test_that("the year difference and year curvature terms match the hand sums", {

  # first difference across years from year 2 on, divided by the number of years
  by_hand <- 0
  for(s in 1:2) for(b in 1:4) for(y in 2:3) by_hand <- by_hand - 5 / 3 * (smooth_hand_log[y,b,s] - smooth_hand_log[y - 1,b,s])^2
  expect_equal(SPoRC:::Get_Selex_Smoothness_Penalty(smooth_hand_sel, wt_yr_diff = 5), by_hand, tolerance = 1e-10)

  # with a reference the first year is pulled toward it on the log scale, and the later years step as before
  reference <- log(c(0.2, 0.5, 0.9, 0.8))
  for(s in 1:2) for(b in 1:4) by_hand <- by_hand - 5 / 3 * (smooth_hand_log[1,b,s] - reference[b])^2
  expect_equal(SPoRC:::Get_Selex_Smoothness_Penalty(smooth_hand_sel, wt_yr_diff = 5, yr_diff_ref = reference), by_hand, tolerance = 1e-10)

  # a weight by year, with year 2 off, so only the step into year 3 counts
  by_hand <- 0
  for(s in 1:2) for(b in 1:4) by_hand <- by_hand - 5 / 3 * (smooth_hand_log[3,b,s] - smooth_hand_log[2,b,s])^2
  expect_equal(SPoRC:::Get_Selex_Smoothness_Penalty(smooth_hand_sel, wt_yr_diff = c(5, 0, 5)), by_hand, tolerance = 1e-10)

  # curvature across years, at year 2 alone with three years
  by_hand <- 0
  for(s in 1:2) for(b in 1:4) by_hand <- by_hand - 7 / 3 * (smooth_hand_log[3,b,s] - 2 * smooth_hand_log[2,b,s] + smooth_hand_log[1,b,s])^2
  expect_equal(SPoRC:::Get_Selex_Smoothness_Penalty(smooth_hand_sel, wt_yr_curve = 7), by_hand, tolerance = 1e-10)

  # two years have a difference and no curvature
  two_years <- smooth_hand_sel[,1:2,,,, drop = FALSE]
  by_hand <- 0
  for(s in 1:2) for(b in 1:4) by_hand <- by_hand - 5 / 2 * (smooth_hand_log[2,b,s] - smooth_hand_log[1,b,s])^2
  expect_equal(SPoRC:::Get_Selex_Smoothness_Penalty(two_years, wt_yr_diff = 5), by_hand, tolerance = 1e-10)
  expect_equal(SPoRC:::Get_Selex_Smoothness_Penalty(two_years, wt_yr_curve = 7), 0)

})

test_that("the dome and mean centering terms match the hand sums", {

  # only a fall from one bin to the next is penalized, here from bin 3 to bin 4, and it is not divided by the bins
  by_hand <- 0
  for(s in 1:2) for(y in 1:3) for(b in 1:3) by_hand <- by_hand - 4 * max(smooth_hand_log[y,b,s] - smooth_hand_log[y,b + 1,s], 0)^2
  expect_equal(SPoRC:::Get_Selex_Smoothness_Penalty(smooth_hand_sel, wt_dome = 4), by_hand, tolerance = 1e-10)
  only_fall <- 0
  for(s in 1:2) for(y in 1:3) only_fall <- only_fall - 4 * (smooth_hand_log[y,3,s] - smooth_hand_log[y,4,s])^2
  expect_equal(by_hand, only_fall, tolerance = 1e-12)

  # the mean log selectivity of each year and sex, squared
  by_hand <- 0
  for(s in 1:2) for(y in 1:3) by_hand <- by_hand - 6 * mean(smooth_hand_log[y,,s])^2
  expect_equal(SPoRC:::Get_Selex_Smoothness_Penalty(smooth_hand_sel, wt_mean_center = 6), by_hand, tolerance = 1e-10)

  # no weights, no penalty
  expect_equal(SPoRC:::Get_Selex_Smoothness_Penalty(smooth_hand_sel), 0)

})
