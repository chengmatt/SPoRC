# The population-specific catch and fishery index likelihoods, cell by cell against a lognormal written out by
# hand (1e-8), with the lognormal bias correction off and on, and with an observed index of zero, where the small
# constant inside the log is all that is left.

library(SPoRC)
library(testthat)

test_that("population-specific catch and index cells are the hand lognormal, with and without the bias correction", {

  il <- suppressWarnings(suppressMessages(pop_sources_input())) # two populations in two regions, ten years
  sigma_catch <- 0.3
  il$par$ln_sigmaC_pop[] <- log(sigma_catch)
  il$data$ObsFishIdx_pop[2,1,3,1,1] <- 0 # one observed index of zero
  const <- il$data$addtofishidx

  nLL_by_correction <- list()

  for(bias_correct_oe in c(0, 1)) {

    il$data$bias_correct_oe <- bias_correct_oe
    rep <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep
    nLL_by_correction[[bias_correct_oe + 1]] <- rep$Catch_pop_nLL

    for(p in 1:2) {
      for(r in 1:2) {
        for(y in c(1, 3, 10)) {

          label <- sprintf("population %d region %d year %d, bias correction %d", p, r, y, bias_correct_oe)

          # catch is the observed log catch about the predicted, less half the variance when corrected
          catch_by_hand <- -stats::dnorm(log(il$data$ObsCatch_pop[p,r,y,1,1]),
                                         mean = log(rep$PredCatch[p,r,y,1,1]) - bias_correct_oe * 0.5 * sigma_catch^2,
                                         sd = sigma_catch, log = TRUE)
          expect_equal(rep$Catch_pop_nLL[p,r,y,1,1], catch_by_hand, tolerance = 1e-8, label = paste("catch,", label))

          # index is the same with the small constant added to both sides inside the log
          index_sd <- il$data$ObsFishIdx_pop_SE[p,r,y,1,1]
          index_by_hand <- -stats::dnorm(log(il$data$ObsFishIdx_pop[p,r,y,1,1] + const),
                                         mean = log(rep$PredFishIdx[p,r,y,1,1] + const) - bias_correct_oe * 0.5 * index_sd^2,
                                         sd = index_sd, log = TRUE)
          expect_equal(rep$FishIdx_pop_nLL[p,r,y,1,1], index_by_hand, tolerance = 1e-8, label = paste("fishery index,", label))

        } # end y loop
      } # end r loop
    } # end p loop

    # the zero index is finite, and is the cell checked at population 2, region 1, year 3 above
    expect_true(is.finite(rep$FishIdx_pop_nLL[2,1,3,1,1]))

  } # end bias_correct_oe loop

  # the correction moves the catch likelihood, so half the variance left off or misread would show
  expect_gt(max(abs(nLL_by_correction[[1]] - nLL_by_correction[[2]])), 0.1)

})
