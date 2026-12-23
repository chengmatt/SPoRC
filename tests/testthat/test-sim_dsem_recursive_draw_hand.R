# The dsem series drawn year by year in the operating model, against the same recursion written out by hand for
# two series (1e-12), where each series is its mean, plus every path's coefficient times the source's deviation from its
# own mean in the year the path reads, plus an innovation. The hand version takes the same random numbers.

library(SPoRC)
library(testthat)

# Setup ----------------------------------------------------------------------

# series 1 follows itself a year back. series 2 follows series 1 in the same year and itself two years back
dsem_hand <- list(
  dsem_model = list(
    variables = c("temperature", "rec_dev"),
    series_order = c(1, 2),
    arrows = data.frame(type = c("path", "path", "path", "sd", "sd"),
                        from_idx = c(1, 1, 2, 1, 2),
                        to_idx = c(1, 2, 2, 1, 2),
                        lag = c(1, 0, 2, 0, 0),
                        mod_idx = c(0, 0, 0, 0, 0))
  ),
  arrow_value = c(0.6, 0.5, 0.3, 0.4, 0.2), # the three path coefficients, then the two innovation sds
  n_yrs = 7,
  n_sims = 3
)
# the means change by year, so reading the wrong year's mean would show
dsem_hand$mu_grid <- cbind(seq(2.0, 3.2, length.out = dsem_hand$n_yrs), seq(-1.0, 0.2, length.out = dsem_hand$n_yrs))

# the recursion for these two series, drawing in the function's order, i.e. by year, series 1 then series 2
dsem_hand_recursion <- function(n_cond, x_known) {
  mu <- dsem_hand$mu_grid
  x <- array(0, dim = c(dsem_hand$n_yrs, 2, dsem_hand$n_sims))
  if(n_cond > 0) for(sim in 1:dsem_hand$n_sims) x[1:n_cond,,sim] <- x_known[1:n_cond,]
  for(yr in 1:dsem_hand$n_yrs) {
    if(yr <= n_cond) next
    temperature <- rep(mu[yr,1], dsem_hand$n_sims)
    if(yr > 1) temperature <- temperature + 0.6 * (x[yr - 1,1,] - mu[yr - 1,1])
    x[yr,1,] <- temperature + stats::rnorm(dsem_hand$n_sims, 0, 0.4)
    rec_dev <- rep(mu[yr,2], dsem_hand$n_sims) + 0.5 * (x[yr,1,] - mu[yr,1])
    if(yr > 2) rec_dev <- rec_dev + 0.3 * (x[yr - 2,2,] - mu[yr - 2,2])
    x[yr,2,] <- rec_dev + stats::rnorm(dsem_hand$n_sims, 0, 0.2)
  } # end yr loop
  x
}

# Tests ----------------------------------------------------------------------

test_that("series drawn from the first year follow the recursion, skipping paths that read before year 1", {

  set.seed(31)
  drawn <- SPoRC:::draw_dsem_recursive(dsem_model = dsem_hand$dsem_model, arrow_value = dsem_hand$arrow_value, mu_grid = dsem_hand$mu_grid,
                                       n_sims = dsem_hand$n_sims, n_cond = 0)
  set.seed(31)
  by_hand <- dsem_hand_recursion(n_cond = 0, x_known = NULL)

  expect_equal(dim(drawn), c(dsem_hand$n_yrs, 2, dsem_hand$n_sims))
  expect_equal(drawn, by_hand, tolerance = 1e-12)

  # the replicates differ, and the series sit near their means rather than near zero
  expect_gt(stats::sd(drawn[dsem_hand$n_yrs,1,]), 0)
  expect_lt(max(abs(drawn[,1,] - dsem_hand$mu_grid[,1])), 3)
  expect_gt(mean(drawn[,1,]), 1.5)

})

test_that("years given as known are kept, and the drawn years continue from them", {

  x_known <- cbind(c(2.5, 1.8, 0, 0, 0, 0, 0), c(-0.4, -1.3, 0, 0, 0, 0, 0)) # the first two years of each series
  set.seed(7)
  drawn <- SPoRC:::draw_dsem_recursive(dsem_model = dsem_hand$dsem_model, arrow_value = dsem_hand$arrow_value, mu_grid = dsem_hand$mu_grid,
                                       n_sims = dsem_hand$n_sims, n_cond = 2, x_known = x_known)
  set.seed(7)
  by_hand <- dsem_hand_recursion(n_cond = 2, x_known = x_known)

  expect_equal(drawn, by_hand, tolerance = 1e-12)
  for(sim in 1:dsem_hand$n_sims) expect_equal(drawn[1:2,,sim], x_known[1:2,])

  # year 3 of series 1 by hand, i.e. its mean, plus 0.6 of year 2's distance from year 2's mean, plus the innovation
  set.seed(7)
  innovation <- stats::rnorm(dsem_hand$n_sims, 0, 0.4)
  expect_equal(drawn[3,1,], 2.4 + 0.6 * (1.8 - 2.2) + innovation, tolerance = 1e-12)

})

test_that("a path whose coefficient is another series reads that series in the same year", {

  # series 2's path from series 1 now takes series 3 as its coefficient, and series 3 is drawn first
  moderated <- dsem_hand$dsem_model
  moderated$variables <- c("temperature", "rec_dev", "strength")
  moderated$series_order <- c(3, 1, 2)
  moderated$arrows <- data.frame(type = c("path", "path", "sd", "sd", "sd"),
                                 from_idx = c(1, 1, 1, 2, 3),
                                 to_idx = c(1, 2, 1, 2, 3),
                                 lag = c(1, 1, 0, 0, 0),
                                 mod_idx = c(0, 3, 0, 0, 0))
  arrow_value <- c(0.6, NA, 0.4, 0.2, 0.1)
  mu_grid <- cbind(dsem_hand$mu_grid, 0.5)

  set.seed(18)
  drawn <- SPoRC:::draw_dsem_recursive(dsem_model = moderated, arrow_value = arrow_value, mu_grid = mu_grid, n_sims = dsem_hand$n_sims, n_cond = 0)

  set.seed(18)
  x <- array(0, dim = c(dsem_hand$n_yrs, 3, dsem_hand$n_sims))
  for(yr in 1:dsem_hand$n_yrs) {
    x[yr,3,] <- 0.5 + stats::rnorm(dsem_hand$n_sims, 0, 0.1)
    temperature <- rep(mu_grid[yr,1], dsem_hand$n_sims)
    if(yr > 1) temperature <- temperature + 0.6 * (x[yr - 1,1,] - mu_grid[yr - 1,1])
    x[yr,1,] <- temperature + stats::rnorm(dsem_hand$n_sims, 0, 0.4)
    rec_dev <- rep(mu_grid[yr,2], dsem_hand$n_sims)
    if(yr > 1) rec_dev <- rec_dev + x[yr,3,] * (x[yr - 1,1,] - mu_grid[yr - 1,1]) # this year's strength, last year's temperature
    x[yr,2,] <- rec_dev + stats::rnorm(dsem_hand$n_sims, 0, 0.2)
  } # end yr loop

  expect_equal(drawn, x, tolerance = 1e-12)

})

test_that("paths that cannot be drawn forward in time are refused", {

  backward <- dsem_hand$dsem_model
  backward$arrows$lag[1] <- -1
  expect_error(SPoRC:::draw_dsem_recursive(dsem_model = backward, arrow_value = dsem_hand$arrow_value, mu_grid = dsem_hand$mu_grid, n_sims = 2),
               "later year")

  looped <- dsem_hand$dsem_model
  looped$series_order <- NULL
  expect_error(SPoRC:::draw_dsem_recursive(dsem_model = looped, arrow_value = dsem_hand$arrow_value, mu_grid = dsem_hand$mu_grid, n_sims = 2),
               "loop")

})
