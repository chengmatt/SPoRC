# The matrix exponential takes a dense matrix as it is given. It is checked here against the same matrix made
# sparse first, with plain numbers and on a tape, and the seasonal operator is checked against its closed form.

library(testthat)

test_that("the matrix exponential of a dense matrix matches the sparse route and the diagonal case", {

  set.seed(103)
  n_regions <- 5
  rate <- matrix(runif(n_regions^2, 0, 0.4), nrow = n_regions, ncol = n_regions)
  diag(rate) <- 0
  diag(rate) <- -colSums(rate) - runif(n_regions, 0.05, 0.4) # movement out of each region and mortality

  # a general, a symmetric and a diagonal matrix, each against Matrix::expm of its sparse form
  for(A in list(rate, (rate + t(rate)) / 2, diag(diag(rate)))) {
    expect_equal(dim(SPoRC:::mat_exp(A)), dim(A))
    expect_equal(SPoRC:::mat_exp(A), as.matrix(Matrix::expm(methods::as(A, "sparseMatrix"))), tolerance = 1e-14, ignore_attr = TRUE)
  }
  expect_equal(SPoRC:::mat_exp(diag(diag(rate))), diag(exp(diag(rate))), tolerance = 1e-14)

  # a sparse matrix still goes through, and one region is the scalar exponential
  expect_equal(SPoRC:::mat_exp(methods::as(rate, "sparseMatrix")), SPoRC:::mat_exp(rate), tolerance = 1e-14, ignore_attr = TRUE)
  expect_equal(as.numeric(SPoRC:::mat_exp(matrix(-0.3, nrow = 1, ncol = 1))), exp(-0.3), tolerance = 1e-14)

  # on a tape, dense and sparse inputs agree in value and in derivative
  tape <- RTMB::MakeTape(function(x) {
    dense_exp <- SPoRC:::mat_exp(rate * x)
    sparse_exp <- SPoRC:::mat_exp(methods::as(rate * x, "sparseMatrix"))
    c(as.vector(dense_exp), as.vector(sparse_exp))
  }, 0.8)
  vals <- tape(0.8)
  jac <- tape$jacobian(0.8)
  dense_cells <- 1:n_regions^2
  sparse_cells <- n_regions^2 + 1:n_regions^2
  expect_equal(vals[dense_cells], vals[sparse_cells], tolerance = 1e-14)
  expect_equal(vals[dense_cells], as.vector(SPoRC:::mat_exp(rate * 0.8)), tolerance = 1e-12)
  expect_equal(jac[dense_cells, 1], jac[sparse_cells, 1], tolerance = 1e-14)

  # the derivative against a central difference on plain numbers
  step <- 1e-5
  finite_diff <- as.vector(SPoRC:::mat_exp(rate * (0.8 + step)) - SPoRC:::mat_exp(rate * (0.8 - step))) / (2 * step)
  expect_equal(jac[dense_cells, 1], finite_diff, tolerance = 1e-7)

})

test_that("the seasonal operator and its integral match their closed form, for one step and for two", {

  # two regions, where the integral of exp(A t) over a step has a closed form through the inverse of A
  Z <- c(0.2, 0.5)
  Q_1 <- matrix(c(-0.3, 0.3,
                  0.1, -0.1), nrow = 2, ncol = 2, byrow = TRUE) # [from, to]
  A_1 <- t(Q_1) * 0.7 - diag(Z)
  exp_A_1 <- as.matrix(Matrix::expm(A_1))
  out <- SPoRC:::seas_operator_and_integral(Z = Z, Q = Q_1, dur = 0.7)
  expect_equal(out$T, t(exp_A_1), tolerance = 1e-13, ignore_attr = TRUE)
  expect_equal(out$Integral, solve(A_1) %*% (exp_A_1 - diag(2)), tolerance = 1e-13, ignore_attr = TRUE)
  expect_true(is.numeric(out$T) && is.numeric(out$Integral)) # plain numbers in, plain numbers out
  expect_equal(dim(out$T), c(2, 2))
  expect_equal(dim(out$Integral), c(2, 2))

  # two steps of unequal length, each with its own rates. the second starts from where the first ends, and a
  # step's integral counts for its share of the season
  Q_2 <- matrix(c(-0.05, 0.05,
                  0.4, -0.4), nrow = 2, ncol = 2, byrow = TRUE) # [from, to]
  len <- c(0.4, 0.6)
  step_1 <- (t(Q_1) * 0.7 - diag(Z)) * len[1]
  step_2 <- (t(Q_2) * 0.7 - diag(Z)) * len[2]
  exp_1 <- as.matrix(Matrix::expm(step_1))
  exp_2 <- as.matrix(Matrix::expm(step_2))
  int_1 <- solve(step_1) %*% (exp_1 - diag(2))
  int_2 <- solve(step_2) %*% (exp_2 - diag(2))
  out_steps <- SPoRC:::seas_operator_and_integral(Z = Z, Q = array(c(Q_1, Q_2), dim = c(2, 2, 2)), dur = 0.7, len = len)
  expect_equal(out_steps$T, t(exp_2 %*% exp_1), tolerance = 1e-13, ignore_attr = TRUE)
  expect_equal(out_steps$Integral, len[1] * int_1 + len[2] * int_2 %*% exp_1, tolerance = 1e-13, ignore_attr = TRUE)

})
