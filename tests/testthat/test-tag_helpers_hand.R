# Small pieces of the tag model against what they should return, listed by hand, i.e. which recapture events are fit,
# which cohorts are at liberty in a season, and which cohorts share a shedding rate.

library(SPoRC)
library(testthat)

test_that("the recapture events fit start in the release season and after the mixing period", {

  # one cohort released in region 2, year 3, season 2 of 3, followed for two years of a five year model
  release <- matrix(c(2, 3, 2), nrow = 1)

  # a mixing period of one season, so the release season itself is fit
  grid <- SPoRC:::tag_grid(n_conv_tag_cohorts = 1, conv_tag_release_indicator = release, conv_tag_max_liberty = 2, n_yrs = 5, n_seas = 3,
                           conv_tag_mixing_period = 1)
  expect_equal(grid$ry, c(1, 1, 2, 2, 2))
  expect_equal(grid$rseas, c(2, 3, 1, 2, 3))
  expect_true(all(grid$tr == 2 & grid$ty == 3 & grid$tseas == 2))

  # a mixing period of two seasons drops the release season, and three drops the season after it too
  grid <- SPoRC:::tag_grid(1, release, 2, 5, 3, conv_tag_mixing_period = 2)
  expect_equal(paste(grid$ry, grid$rseas), c("1 3", "2 1", "2 2", "2 3"))
  grid <- SPoRC:::tag_grid(1, release, 2, 5, 3, conv_tag_mixing_period = 3)
  expect_equal(paste(grid$ry, grid$rseas), c("2 1", "2 2", "2 3"))

  # a cohort released in the last model year is followed for that year alone
  grid <- SPoRC:::tag_grid(1, matrix(c(1, 5, 1), nrow = 1), 2, 5, 3, conv_tag_mixing_period = 1)
  expect_equal(paste(grid$ry, grid$rseas), c("1 1", "1 2", "1 3"))

})

test_that("a cohort is at liberty from its release season until its years followed run out", {

  # cohorts released in year 2 season 1, year 2 season 3 and year 4 season 2, each followed for two years
  release <- rbind(c(1, 2, 1), c(1, 2, 3), c(2, 4, 2))

  expect_equal(SPoRC:::get_tag_cohorts_at_liberty(y = 1, rseas = 3, release, conv_tag_max_liberty = 2), integer(0))
  expect_equal(SPoRC:::get_tag_cohorts_at_liberty(y = 2, rseas = 1, release, conv_tag_max_liberty = 2), 1)
  expect_equal(SPoRC:::get_tag_cohorts_at_liberty(y = 2, rseas = 2, release, conv_tag_max_liberty = 2), 1)
  expect_equal(SPoRC:::get_tag_cohorts_at_liberty(y = 2, rseas = 3, release, conv_tag_max_liberty = 2), c(1, 2)) # released this season
  expect_equal(SPoRC:::get_tag_cohorts_at_liberty(y = 3, rseas = 1, release, conv_tag_max_liberty = 2), c(1, 2)) # second and last year
  expect_equal(SPoRC:::get_tag_cohorts_at_liberty(y = 4, rseas = 1, release, conv_tag_max_liberty = 2), integer(0)) # 1 and 2 are done, 3 not out yet
  expect_equal(SPoRC:::get_tag_cohorts_at_liberty(y = 4, rseas = 2, release, conv_tag_max_liberty = 2), 3)

})

test_that("cohorts share a shedding group only through one estimated parameter or one fixed value", {

  # cohorts 1, 2 and 6 are fixed, 3 and 4 share an estimated parameter, 5 has its own
  shed_map <- c(NA, NA, 1, 1, 2, NA)
  ln_shed <- log(c(0.10, 0.10, 0.30, 0.30, 0.30, 0.20))

  # 1 and 2 are fixed at the same value; 6 is fixed at another; 5 is estimated apart from 3 and 4 though it starts
  # at the same value
  expect_equal(SPoRC:::get_tag_shed_group(shed_map, ln_shed), c(1, 1, 3, 3, 5, 6))

  # an estimated cohort is never grouped with a fixed one at the same value
  expect_equal(SPoRC:::get_tag_shed_group(c(NA, 1), log(c(0.10, 0.10))), c(1, 2))

  # with no map every cohort is its own group
  expect_equal(SPoRC:::get_tag_shed_group(NULL, ln_shed), 1:6)

})
