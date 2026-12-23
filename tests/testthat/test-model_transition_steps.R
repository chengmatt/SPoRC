# Seasons split into steps, each with its own movement rates, where one step is the unsplit season,
# equal rates in every step are too, the steps go in time order, and the season-integrated
# abundance and the survey, spawning and tag release times cut the steps where they should.

library(SPoRC)
library(testthat)

rand_Q <- function(n, lo = 0.05, hi = 0.8) {
  Q <- matrix(stats::runif(n * n, lo, hi), n, n)
  diag(Q) <- 0
  diag(Q) <- -rowSums(Q)
  Q
}

test_that("one step is the unsplit season, exactly", {
  set.seed(31)
  n <- 3
  Q <- rand_Q(n)
  Z <- stats::runif(n, 0.05, 0.5)
  for (dur in c(1, 0.25, 0.75)) {
    expect_identical(build_seas_operator(NULL, Z, array(Q, c(n, n, 1)), dur, move_timing = 2, len = 1),
                     build_seas_operator(NULL, Z, Q, dur, move_timing = 2))
    expect_identical(SPoRC:::seas_operator_and_integral(Z, array(Q, c(n, n, 1)), dur, len = 1),
                     SPoRC:::seas_operator_and_integral(Z, Q, dur))
  }
})

test_that("a season split into steps at the same rates is the unsplit season", {
  set.seed(32)
  n <- 4
  Q <- rand_Q(n)
  Z <- stats::runif(n, 0.05, 0.5)
  N <- stats::runif(n, 50, 500)
  dur <- 0.75
  Q_steps <- array(c(Q, Q, Q), c(n, n, 3)) # [from, to, step]
  len <- c(0.2, 0.5, 0.3)
  a <- SPoRC:::seas_operator_and_integral(Z, Q, dur)
  b <- SPoRC:::seas_operator_and_integral(Z, Q_steps, dur, len = len)
  expect_equal(b$T, a$T, tolerance = 1e-12)
  expect_equal(b$Integral, a$Integral, tolerance = 1e-12)
  expect_equal(build_seas_operator(NULL, Z, Q_steps, dur, move_timing = 2, len = len), a$T, tolerance = 1e-12)
  expect_equal(SPoRC:::survey_state(N, NULL, Z, Q_steps, dur, 0.4, move_timing = 2, len = len),
               SPoRC:::survey_state(N, NULL, Z, Q, dur, 0.4, move_timing = 2), tolerance = 1e-12)
  expect_equal(SPoRC:::survey_state(N, NULL, Z, Q_steps, dur, c(0, 0.15, 0.6, 1), move_timing = 2, len = len),
               SPoRC:::survey_state(N, NULL, Z, Q, dur, c(0, 0.15, 0.6, 1), move_timing = 2), tolerance = 1e-12)
  home <- diag(n)[c(2, 2, 3, 4), ]
  expect_equal(SPoRC:::spawn_state(N, NULL, Z, Q_steps, dur, 0.55, move_timing = 2, spawn_move = home, len = len),
               SPoRC:::spawn_state(N, NULL, Z, Q, dur, 0.55, move_timing = 2, spawn_move = home), tolerance = 1e-12)
})

test_that("the steps go in time order", {
  # first 1 to 2, then 2 to 3, both fast, so fish starting in 1 end in 3 only in that order
  n <- 3
  Q12 <- matrix(0, n, n); Q12[1, 2] <- 50; diag(Q12) <- -rowSums(Q12)
  Q23 <- matrix(0, n, n); Q23[2, 3] <- 50; diag(Q23) <- -rowSums(Q23)
  Z <- rep(0, n)
  ahead <- as.vector(c(1, 0, 0) %*% build_seas_operator(NULL, Z, array(c(Q12, Q23), c(n, n, 2)), 1, move_timing = 2, len = c(0.5, 0.5)))
  behind <- as.vector(c(1, 0, 0) %*% build_seas_operator(NULL, Z, array(c(Q23, Q12), c(n, n, 2)), 1, move_timing = 2, len = c(0.5, 0.5)))
  expect_gt(ahead[3], 0.99)
  expect_gt(behind[2], 0.99)
})

test_that("the integral over steps with different rates matches a fine sum", {
  set.seed(33)
  n <- 3
  Q_steps <- array(c(rand_Q(n), rand_Q(n), rand_Q(n)), c(n, n, 3))
  len <- c(0.3, 0.3, 0.4)
  Z <- stats::runif(n, 0.1, 0.6)
  N <- stats::runif(n, 50, 500)
  dur <- 0.75
  fused <- SPoRC:::seas_operator_and_integral(Z, Q_steps, dur, len = len)

  # midpoint sum of the numbers over the season, stepping each step's own rates
  n_fine <- 3000
  tau <- (seq_len(n_fine) - 0.5) / n_fine
  total <- rep(0, n)
  for (tt in tau) {
    N_t <- SPoRC:::survey_state(N, NULL, Z, Q_steps, dur, tt, move_timing = 2, len = len)
    total <- total + N_t / n_fine
  }
  expect_equal(as.vector(fused$Integral %*% N), total, tolerance = 1e-6)
  expect_equal(as.vector(t(N) %*% fused$T), SPoRC:::survey_state(N, NULL, Z, Q_steps, dur, 1, move_timing = 2, len = len), tolerance = 1e-12)
})

test_that("a tag released partway through a season moves at the steps after its release", {
  # a tag released 70% of the way through a season split in halves takes only the second step, for all its time at
  # liberty is the season's part before release then that part is the whole season
  set.seed(35)
  n <- 3
  Q1 <- rand_Q(n)
  Q2 <- rand_Q(n)
  Z_season <- stats::runif(n, 0.1, 0.6)
  dur <- 0.75
  frac <- 0.3 # share of the season at liberty
  tag_T <- SPoRC:::seas_operator_and_integral(Z_season * frac, Q2, dur * frac)$T
  before <- SPoRC:::seas_operator_and_integral(Z_season * (1 - frac), array(c(Q1, Q2), c(n, n, 2)), dur * (1 - frac),
                                               len = c(0.5, 0.2) / (1 - frac))$T
  whole <- SPoRC:::seas_operator_and_integral(Z_season, array(c(Q1, Q2), c(n, n, 2)), dur, len = c(0.5, 0.5))$T
  expect_equal(before %*% tag_T, whole, tolerance = 1e-12)
})
