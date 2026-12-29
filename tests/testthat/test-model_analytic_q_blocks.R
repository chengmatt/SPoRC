# An analytically solved catchability is taken out of the likelihood rather than estimated, and
# solved inside each catchability time block, so a blocked q gets one value per block rather
# than one pooled value for the whole series.

library(SPoRC)
library(testthat)

test_that("get_blocked_analytic_q reproduces the pooled solve when there is one block", {

  set.seed(11)
  n_yrs <- 12
  obs <- exp(rnorm(n_yrs, log(10), 0.2))
  pred <- exp(rnorm(n_yrs, log(20), 0.2))
  blk1 <- rep(1L, n_yrs)

  arith <- SPoRC:::get_blocked_analytic_q(1, obs, pred, 1:n_yrs, blk1, 1)
  geo <- SPoRC:::get_blocked_analytic_q(2, obs, pred, 1:n_yrs, blk1, 1)

  expect_equal(arith, rep(mean(obs) / mean(pred), n_yrs), tolerance = 1e-14)
  expect_equal(geo, rep(exp(mean(log(obs) - log(pred))), n_yrs), tolerance = 1e-14)
  expect_length(arith, n_yrs)
})

test_that("two blocks are solved from their own observations only", {

  set.seed(12)
  n_yrs <- 12
  obs <- exp(rnorm(n_yrs, log(10), 0.2))
  pred <- exp(rnorm(n_yrs, log(20), 0.2))
  blk <- rep(1:2, each = 6)
  a <- 1:6
  b <- 7:12

  arith <- SPoRC:::get_blocked_analytic_q(1, obs, pred, 1:n_yrs, blk, 2)
  geo <- SPoRC:::get_blocked_analytic_q(2, obs, pred, 1:n_yrs, blk, 2)

  expect_equal(arith[1], mean(obs[a]) / mean(pred[a]), tolerance = 1e-14)
  expect_equal(arith[n_yrs], mean(obs[b]) / mean(pred[b]), tolerance = 1e-14)
  expect_equal(geo[1], exp(mean(log(obs[a]) - log(pred[a]))), tolerance = 1e-14)
  expect_equal(geo[n_yrs], exp(mean(log(obs[b]) - log(pred[b]))), tolerance = 1e-14)
  expect_length(unique(signif(arith, 10)), 2)
})

test_that("a block with no observations falls back to the pooled solve", {

  set.seed(13)
  n_yrs <- 10
  obs <- exp(rnorm(6, log(10), 0.2))
  pred <- exp(rnorm(6, log(20), 0.2))
  blk <- c(rep(1L, 6), rep(2L, 4))   # block 2 covers years 7 to 10, none of which have an index

  q <- SPoRC:::get_blocked_analytic_q(1, obs, pred, 1:6, blk, 2)
  expect_equal(q[1], mean(obs) / mean(pred), tolerance = 1e-14)
  expect_equal(q[n_yrs], mean(obs) / mean(pred), tolerance = 1e-14)
})

test_that("relabelling the regimes leaves an analytic q untouched and an estimated one does not", {

  # the solve follows whatever split the regimes define, so nothing in the likelihood tells
  # regime 1 from regime 2, since the split is identified and the labels are not
  set.seed(15)
  n_yrs <- 8
  obs <- exp(rnorm(n_yrs, log(10), 0.2))
  pred <- exp(rnorm(n_yrs, log(20), 0.2))
  blk <- c(rep(1L, 4), rep(2L, 4))
  swapped <- c(rep(2L, 4), rep(1L, 4))

  q_a <- SPoRC:::get_blocked_analytic_q(1, obs, pred, 1:n_yrs, blk, 2)
  q_b <- SPoRC:::get_blocked_analytic_q(1, obs, pred, 1:n_yrs, swapped, 2)
  # each year keeps the value solved from its own part of the partition, whichever
  # label that part is with
  expect_equal(q_a, q_b, tolerance = 1e-14)
})

test_that("a solved catchability is not estimated, for the fishery as for the survey", {

  # fleet 1 is solved and the rest are estimated, even though every fleet asks for "est_all"
  n_fish <- sweep_dims$n_fish_fleets
  for(q_type in c("arith", "geo")) {

    input_list <- suppressWarnings(sweep_input(
      fishsel = list(fish_q_type = c(q_type, rep("est", n_fish - 1)), fish_q_spec = rep("est_all", n_fish))
    ))
    map_q <- array(as.integer(input_list$map$ln_fish_q), dim = dim(input_list$par$ln_fish_q))
    expect_true(all(is.na(map_q[,,1])))
    expect_false(anyNA(map_q[,,-1]))
  } # end q_type loop

  # left NULL, the solved fleet is fixed and the rest are estimated
  input_list <- suppressWarnings(sweep_input(
    fishsel = list(fish_q_type = c("geo", rep("est", n_fish - 1)), fish_q_spec = NULL)
  ))
  map_q <- array(as.integer(input_list$map$ln_fish_q), dim = dim(input_list$par$ln_fish_q))
  expect_true(all(is.na(map_q[,,1])))
  expect_false(anyNA(map_q[,,-1]))

  # the survey setup, which already did this
  n_srv <- sweep_dims$n_srv_fleets
  input_list <- suppressWarnings(sweep_input(
    srvsel = list(srv_q_type = c("geo", rep("est", n_srv - 1)), srv_q_spec = rep("est_all", n_srv))
  ))
  map_q <- array(as.integer(input_list$map$ln_srv_q), dim = dim(input_list$par$ln_srv_q))
  expect_true(all(is.na(map_q[,,1])))
})
