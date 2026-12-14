# rmvnorm_prec takes a precision as a base matrix or a Matrix object, dense or sparse. A dense one
# once gave wrong draws without an error, because the solves inside need a sparse factor.

library(SPoRC)
library(testthat)

# a small covariance with unequal variances and correlation between parameters
rmvnorm_test_cov <- function() {
  set.seed(1)
  X <- matrix(rnorm(200 * 5), 200) %*% diag(c(1, 2, 5, 0.1, 3))
  crossprod(X) / 200
}

test_that("every form of the same precision gives the same draws", {

  prec <- solve(rmvnorm_test_cov())
  forms <- list(
    base = prec,
    dense_symmetric = Matrix::forceSymmetric(prec),
    sparse_symmetric = methods::as(Matrix::forceSymmetric(prec), "CsparseMatrix"),
    sparse_general = methods::as(methods::as(prec, "CsparseMatrix"), "generalMatrix")
  )

  draws <- list()
  for(form in names(forms)) {
    set.seed(2)
    draws[[form]] <- rmvnorm_prec(1:5, forms[[form]], n_sims = 10)
  } # end form loop

  for(form in names(forms)[-1]) expect_identical(draws[[form]], draws$base, label = form)
})

test_that("draws from a dense precision have the mean and covariance it was built from", {

  cov_mat <- rmvnorm_test_cov()
  set.seed(3)
  draws <- rmvnorm_prec(1:5, solve(cov_mat), n_sims = 1e5)

  # sampling error from 1e5 draws is under one percent here, so two percent is a clear miss
  expect_lt(norm(cov(t(draws)) - cov_mat, "F") / norm(cov_mat, "F"), 0.02)
  expect_lt(max(abs(rowMeans(draws) - 1:5) / sqrt(diag(cov_mat))), 0.02)
})
