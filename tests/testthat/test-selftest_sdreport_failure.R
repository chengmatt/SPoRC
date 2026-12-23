# simulation_self_test(do_sdrep = TRUE) keeps one sdreport slot per replicate, where a failed sdreport and a failed refit
# are NA there, and the replicates around them keep theirs.

library(SPoRC)
library(testthat)

test_that("a failed sdreport or refit is NA in sd_rep, which keeps one slot per replicate", {

  il <- suppressWarnings(suppressMessages(sweep_input(dims = list(n_regions = 1, n_sexes = 1, n_fish_fleets = 1))))
  obj <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))
  self_test <- function() {
    suppressWarnings(suppressMessages(simulation_self_test(data = obj$data, parameters = il$par, mapping = il$map, random = NULL,
                                                           rep = obj$rep, sd_rep = list(par.fixed = obj$par, par.random = NULL),
                                                           n_sims = 3, newton_loops = 0, what = "SSB", do_sdrep = TRUE)))
  }

  # the second sdreport fails, the others return a stand-in
  calls <- new.env()
  calls$n <- 0
  res <- testthat::with_mocked_bindings(
    sdreport = function(obj, ...) {
      calls$n <- calls$n + 1
      if(calls$n == 2) stop("sdreport failed")
      list(pdHess = TRUE)
    },
    self_test(),
    .package = "RTMB"
  )
  expect_length(res$sd_rep, 3)
  expect_true(is.na(res$sd_rep[[2]]))
  expect_identical(res$sd_rep[[1]], list(pdHess = TRUE))
  expect_identical(res$sd_rep[[3]], list(pdHess = TRUE))

  # the third refit fails, so its sdreport is never run and its slot is NA
  real_fit_model <- SPoRC::fit_model
  calls$n <- 0
  res <- testthat::with_mocked_bindings(
    fit_model = function(...) {
      calls$n <- calls$n + 1
      if(calls$n == 3) stop("refit failed")
      real_fit_model(...)
    },
    testthat::with_mocked_bindings(sdreport = function(obj, ...) list(pdHess = TRUE), self_test(), .package = "RTMB"),
    .package = "SPoRC"
  )
  expect_length(res$sd_rep, 3)
  expect_true(is.na(res$sd_rep[[3]]))
  expect_identical(res$sd_rep[[1]], list(pdHess = TRUE))
  expect_true(all(is.na(res$SSB[,,,3])))

})
