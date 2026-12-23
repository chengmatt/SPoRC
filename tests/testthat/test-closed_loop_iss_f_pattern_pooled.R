# F_pattern input sample sizes for the fishery age and length compositions in a closed loop, where the conditioning
# years keep the sample sizes they were given, the last one included, and each closed loop year is set from its F
# by the rule (1e-10).

library(SPoRC)
library(testthat)
data("dusky_rtmb_model")

test_that("sample sizes are predicted from the first closed loop year on, and never in a conditioning year", {

  model <- dusky_rtmb_model
  closed_loop_yrs <- 4
  n_hist <- length(model$data$years)
  hist_yrs <- seq_len(n_hist)
  proj_yrs <- n_hist + seq_len(closed_loop_yrs)

  closed_loop <- suppressWarnings(suppressMessages(condition_closed_loop_simulations(
    closed_loop_yrs = closed_loop_yrs,
    n_sims = 2,
    model$data,
    model$parameters,
    model$mapping,
    sd_rep = model$sdrep,
    rep = model$rep,
    random = NULL,
    ISS_FishAgeComps_fill = "F_pattern",
    ISS_FishLenComps_fill = "F_pattern"
  )))

  # conditioning sample sizes running from 20 to 50, the last year at neither end
  iss_hist <- 20 + 5 * (hist_yrs %% 7)
  closed_loop$ISS_FishAgeComps[1,hist_yrs,1,1,1,] <- iss_hist
  closed_loop$ISS_FishLenComps[1,hist_yrs,1,1,1,] <- iss_hist

  set.seed(3)
  sim_env <- Setup_sim_env(closed_loop)
  sim_env$Fmort[1,proj_yrs,1,1,] <- c(0.01, 0.03, 0.2, 0.06) # in place of a management procedure; 0.2 is above every earlier F
  for(sim in seq_len(sim_env$n_sims)) {
    for(y in seq_len(sim_env$n_yrs)) run_annual_cycle(y, sim, sim_env)
  } # end sim loop

  # the rule is between the smallest and largest earlier sample size, by F over the largest earlier F, capped at one
  fmort <- sim_env$Fmort[1,,1,1,1]
  by_hand <- rep(NA, closed_loop_yrs)
  for(i in seq_len(closed_loop_yrs)) {
    y <- proj_yrs[i]
    by_hand[i] <- 20 + min(fmort[y] / max(fmort[1:(y - 1)]), 1) * (50 - 20)
  } # end i loop
  expect_gt(length(unique(round(by_hand, 6))), 2) # differs by year, so a constant fill cannot match

  for(sim in seq_len(sim_env$n_sims)) {
    label <- sprintf("replicate %d", sim)
    expect_equal(sim_env$ISS_FishAgeComps[1,proj_yrs,1,1,1,sim], by_hand, tolerance = 1e-10, label = paste("closed loop age sample sizes,", label))
    expect_equal(sim_env$ISS_FishLenComps[1,proj_yrs,1,1,1,sim], by_hand, tolerance = 1e-10, label = paste("closed loop length sample sizes,", label))
    expect_equal(sim_env$ISS_FishAgeComps[1,hist_yrs,1,1,1,sim], iss_hist, tolerance = 1e-12, label = paste("conditioning age sample sizes,", label))
    expect_equal(sim_env$ISS_FishLenComps[1,hist_yrs,1,1,1,sim], iss_hist, tolerance = 1e-12, label = paste("conditioning length sample sizes,", label))
  } # end sim loop

  # the last conditioning year's sample size is not what the rule would give it, so a prediction there would show
  last_by_rule <- 20 + min(fmort[n_hist] / max(fmort[1:(n_hist - 1)]), 1) * (50 - 20)
  expect_gt(abs(last_by_rule - iss_hist[n_hist]), 1)

})
