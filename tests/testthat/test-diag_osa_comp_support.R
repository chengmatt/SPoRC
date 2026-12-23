# Internal composition residuals sweep every count a bin can hold, which runs to the composition's total and not
# to the largest observed count. Past the fish left in a bin the density has to stay finite, or a model with
# random effects returns NaN residuals.

library(SPoRC)
library(testthat)

test_that("the counts swept run to the largest composition total", {

  # two regions split by sex, packed region within bin as the objective packs them, so the elements of one
  # composition are not next to each other
  obs <- c(5, 1, 3, 0, 2, 7)
  group <- rep(c("region 1", "region 2"), times = 3)
  expect_equal(osa_count_support(obs, group), 0:10) # totals of 10 and 8, and the largest count is 7

})

test_that("length composition residuals are exact without random effects and finite with them", {

  skip_on_cran()

  # the CAAL self test's operating model, with small length samples in two years
  om <- caal_make_om()
  sim_data <- simulation_data_to_SPoRC(sim_env = om, y = caal_cfg$n_yrs, sim = 1)
  input <- caal_build_input(sim_data, osa = TRUE, use_caal = FALSE)
  used_yrs <- c(10, 20)
  input$data$UseFishLenComps[] <- 0
  input$data$UseFishLenComps[, used_yrs, , ] <- 1
  input$data$ISS_FishLenComps[] <- 15
  n_lens <- caal_cfg$n_lens

  # without random effects, each residual lies in its exact interval under the fitted conditional binomial
  pen <- suppressWarnings(fit_model(input$data, input$par, input$map, random = NULL, silent = TRUE))
  r_pen <- get_osa(model = pen, data = pen$data, comp_source = "FishLen")$res$resid
  props <- get_comp_prop(pen$data, pen$rep, age_labels = 1:caal_cfg$n_ages, len_labels = pen$data$lens,
                         year_labels = pen$data$years)
  counts <- pen$env$obs[["ObsFishLenComps_osa_discrete"]]
  lower <- upper <- NULL
  for(j in seq_along(used_yrs)) {
    x <- counts[(j - 1) * n_lens + 1:n_lens]
    pred <- props$Pred_FishLen_mat[1, used_yrs[j], 1, , 1, 1]
    for(a in 1:(n_lens - 1)) {
      trials <- sum(x) - sum(x[seq_len(a - 1)])
      q <- pred[a] / sum(pred[a:n_lens])
      lower <- c(lower, stats::qnorm(stats::pbinom(x[a] - 1, trials, q)))
      upper <- c(upper, stats::qnorm(stats::pbinom(x[a], trials, q)))
    } # end a loop
  } # end j loop
  expect_length(r_pen, length(used_yrs) * (n_lens - 1))
  expect_true(all(r_pen >= lower - 1e-6 & r_pen <= upper + 1e-6)) # 3 of 22 fall outside with the range cut at the largest count

  # the default without random effects is the cdf method, which gives oneStepGeneric's residuals over every count
  r_generic <- get_osa(model = pen, data = pen$data, comp_source = "FishLen", osa_method = "oneStepGeneric")$res$resid
  expect_equal(r_pen, r_generic, tolerance = 1e-8)

  # with random recruitment deviations, a count past the fish left in a bin does not give NaN
  re <- suppressWarnings(fit_model(input$data, input$par, input$map, random = "ln_RecDevs", silent = TRUE))
  r_re <- get_osa(model = re, data = re$data, comp_source = "FishLen")$res$resid
  expect_length(r_re, length(used_yrs) * (n_lens - 1))
  expect_true(all(is.finite(r_re))) # 7 of 22 are NaN with a -Inf density

})
