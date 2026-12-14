# simulation_data_to_SPoRC with y before the last release keeps only the cohorts released by y, and their tag
# arrays are the operating model's own slices of those cohorts, cell for cell.

library(SPoRC)
library(testthat)

test_that("tag arrays keep the cohorts released by y, unscrambled", {

  om <- suppressWarnings(suppressMessages(build_om(move_timing = 0)))
  y <- 10
  sim_data <- simulation_data_to_SPoRC(sim_env = om, y = y, sim = 1)

  keep <- which(om$conv_tag_release_indicator[,2] <= y) # releases in years 1 to y
  expect_lt(length(keep), nrow(om$conv_tag_release_indicator)) # some cohorts are dropped, or the check says nothing
  expect_equal(sim_data$n_tag_cohorts, length(keep))
  expect_equal(nrow(sim_data$conv_tag_release_indicator), length(keep))

  # every array is the operating model's, cut to the kept cohorts and the one replicate
  recap_om <- om$obs_conv_tag_fish_recap[,,keep,,,,,,1, drop = FALSE]
  tagged_om <- om$conv_tagged_fish[keep,,,,1, drop = FALSE]
  tagged_attr_om <- om$conv_tagged_fish_attr[keep,,,,1, drop = FALSE]
  expect_equal(dim(sim_data$obs_conv_tag_fish_recap), dim(recap_om)[-9])
  expect_equal(dim(sim_data$conv_tagged_fish), dim(tagged_om)[-5])
  expect_equal(dim(sim_data$conv_tagged_fish_attr), dim(tagged_attr_om)[-5])
  expect_identical(as.vector(sim_data$obs_conv_tag_fish_recap), as.vector(recap_om))
  expect_identical(as.vector(sim_data$conv_tagged_fish), as.vector(tagged_om))
  expect_identical(as.vector(sim_data$conv_tagged_fish_attr), as.vector(tagged_attr_om))

  # the full series keeps every cohort, as before
  sim_full <- simulation_data_to_SPoRC(sim_env = om, y = om$n_years, sim = 1)
  expect_equal(sim_full$n_tag_cohorts, nrow(om$conv_tag_release_indicator))
  expect_identical(as.vector(sim_full$obs_conv_tag_fish_recap), as.vector(om$obs_conv_tag_fish_recap[,,,,,,,,1]))

})
