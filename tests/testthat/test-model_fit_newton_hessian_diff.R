# Checks fit_model(newton_hessian = "diff"), which differences the exact gradient for the Hessian of each Newton step. It should
# reach the same optimum as the exact Hessian, and return a Hessian close to it for sdreport.

library(testthat)
library(SPoRC)
data("dusky_rtmb_model")

data <- dusky_rtmb_model$data
parameters <- dusky_rtmb_model$parameters
mapping <- dusky_rtmb_model$mapping

test_that("newton_hessian = 'diff' reaches the exact-Hessian optimum and returns its Hessian", {

  # a loose nlminb, so the Newton steps have something to do
  loose <- list(iter.max = 1e5, eval.max = 1e5, rel.tol = 1e-8)
  none <- fit_model(data, parameters, mapping, newton_loops = 0, nlminb_control = loose, silent = TRUE)
  exact <- fit_model(data, parameters, mapping, newton_loops = 3, nlminb_control = loose, silent = TRUE)
  diff <- fit_model(data, parameters, mapping, newton_loops = 3, newton_hessian = "diff", nlminb_control = loose, silent = TRUE)

  expect_lt(max(abs(diff$optim$gradient)), max(abs(none$optim$gradient)))
  expect_lt(max(abs(diff$optim$gradient)), 1e-4)
  expect_equal(diff$optim$objective, exact$optim$objective, tolerance = 1e-8)
  expect_equal(unname(diff$optim$par), unname(exact$optim$par), tolerance = 1e-5)
  expect_equal(dim(diff$hessian), rep(length(diff$par), 2))
  expect_equal(unname(diff$hessian), unname(as.matrix(diff$he(diff$optim$par))), tolerance = 1e-3)

})

test_that("newton_hessian takes only 'exact' or 'diff'", {

  expect_error(fit_model(data, parameters, mapping, newton_hessian = "tape", silent = TRUE), "'exact' or 'diff'")
  expect_error(fit_model(data, parameters, mapping, newton_hessian = c("exact", "diff"), silent = TRUE), "'exact' or 'diff'")

})
