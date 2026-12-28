# Retrospective peels keep the right tag cohorts, with everything recorded for each cohort

library(SPoRC)
library(testthat)

# three release events, none in the last year
tag_cohort_input <- function() {
  releases <- as.matrix(data.frame(regions = c(1, 2, 2), tag_years = c(1, 3, 6), tag_seas = c(1, 1, 1)))
  recaps <- array(1, dim = c(4, 1, 3, 1, 2, 5, 1, 1)) # liberty, season, cohort, population, region, age, sex, fleet
  suppressWarnings(suppressMessages(sweep_input(
    dims = list(n_yrs = 7, n_ages = 5, n_regions = 2, n_sexes = 1, n_fish_fleets = 1, n_srv_fleets = 1, n_seas = 1, n_pop = 1),
    tag = list(
      use_conv_fish_tagging = 1,
      conv_tag_release_indicator = releases,
      conv_tag_max_liberty = 4,
      conv_tagged_fish = array(100 * 1:3, dim = c(3, 1, 5, 1)),
      obs_conv_tag_fish_recap = recaps,
      conv_fish_tag_like = "Poisson",
      conv_tag_mixing_period = 0,
      init_conv_tag_mort_spec = "fix",
      conv_tag_shed_spec = "fix",
      conv_tag_t_tagging = c(0.5, 0.7, 0.9),
      ln_init_conv_tag_mort = log(0.05),
      ln_conv_tag_shed = log(0.03)
    ),
    wt = list(Wt_Tagging = 1)
  )))
}

test_that("a peel keeps the tagging time and tag loss of its cohorts when releases are not in year order", {
  il <- tag_cohort_input()
  il$par$ln_conv_tag_shed <- log(c(0.1, 0.2, 0.3))
  il$map$ln_conv_tag_shed <- factor(1:3)
  il$data <- keep_tag_cohorts(il$data, c(3, 1, 2)) # the last release year first
  expect_equal(il$data$conv_tagged_fish[,1,1,1], c(300, 100, 200))

  peel <- suppressWarnings(truncate_yr(j = 2, data = il$data, parameters = il$par, mapping = il$map))
  expect_equal(peel$retro_data$conv_tagged_fish[,1,1,1], c(100, 200))
  expect_equal(peel$retro_data$conv_tag_t_tagging, c(0.5, 0.7))
  expect_equal(peel$retro_parameters$ln_conv_tag_shed, log(c(0.2, 0.3)))
  expect_length(peel$retro_mapping$ln_conv_tag_shed, 2)
})

test_that("a tag data lag with no releases in the lagged years keeps every cohort", {
  il <- tag_cohort_input()
  n_yrs <- length(il$data$years)
  released <- il$data$conv_tag_release_indicator[,2]

  retro <- suppressWarnings(suppressMessages(do_retrospective(
    n_retro = 1, data = il$data, parameters = il$par, mapping = il$map, random = NULL, do_par = FALSE,
    n_cores = 1, newton_loops = 0, conv_tag_datalag = 1, return_models = TRUE
  )))
  models <- if(is.null(retro$models)) retro[[2]] else retro$models
  for(j in 0:1) {
    left <- sum(released <= n_yrs - j - 1) # not in the peel's last year
    expect_equal(models[[j + 1]]$data$n_conv_tag_cohorts, left)
    expect_true(all(is.finite(models[[j + 1]]$rep$conv_fish_tag_nLL)))
  } # end j loop
  expect_equal(sum(released <= n_yrs - 1), 3) # no release in the last year, so nothing is lost at the first peel
})
