# The penalty on iid growth deviations with two populations in two regions, i.e. the sum over every population and
# region of the normal density of its deviations at its own sd, by hand (1e-8). Each population and region has a
# different sd, so one left out or read at another's sd would show.

library(SPoRC)
library(testthat)

# Setup ----------------------------------------------------------------------

# the sweep model with length bins and growth estimated inside the model, K varying by year
growth_two_pop_input <- function() {

  n_pop <- 2
  n_regions <- 2
  n_ages <- 6
  n_yrs <- 8
  len_lower <- seq(10, 75, by = 5) # cm
  n_lens <- length(len_lower)

  # the sweep builds without length bins and with weight at age as data, so both stages are given what growth needs
  with_lens <- function(...) {
    given <- list(...)
    given$lens <- len_lower
    do.call(SPoRC::Setup_Mod_Dim, given)
  }
  weight_from_growth <- function(...) {
    given <- list(...)
    given[c("WAA", "WAA_fish", "WAA_srv")] <- list(NULL)
    do.call(SPoRC::Setup_Mod_Biologicals, given)
  }
  build <- sweep_input
  body(build) <- do.call(substitute, list(body(build), list(Setup_Mod_Dim = with_lens, Setup_Mod_Biologicals = weight_from_growth)))

  suppressWarnings(suppressMessages(build(
    dims = list(n_pop = n_pop, n_regions = n_regions, natal_region = 1:2, n_sexes = 1, n_fish_fleets = 1, n_yrs = n_yrs, n_ages = n_ages),
    rec = list(rec_dd = "local"),
    biol = list(fit_lengths = 1, SizeAgeTrans = NA, growth_model = "vb_schnute", growth_spec = "fix",
                ln_growth_pars = array(rep(log(c(15, 60, 0.25, 0.12, 0.08)), each = n_pop * n_regions), dim = c(n_pop, n_regions, 1, 5)),
                growth_A1 = 1, growth_A2 = n_ages, growth_len_lower = len_lower, growth_plus_group = "curve",
                waa_model = "wt_len", wt_len_pars = c(1e-5, 3), growth_tv_model = c(K = "iid"), growth_tv_sigma_spec = "fix"),
    fishidx = list(ObsFishLenComps = array(0, dim = c(n_regions, n_yrs, 1, n_lens, 1, 1))),
    srvidx = list(ObsSrvLenComps = array(0, dim = c(n_regions, n_yrs, 1, n_lens, 1, 1)))
  )))
}

# Tests ----------------------------------------------------------------------

test_that("the growth deviation penalty is summed over both populations and both regions", {

  il <- growth_two_pop_input()
  varying <- which(il$data$growth_tv_model > 0) # the growth parameter with deviations, K
  expect_equal(dim(il$par$ln_growth_devs), c(2, 2, 8, 5, 1)) # [pop, region, year, parameter, sex]

  dev_sd <- matrix(c(0.10, 0.20, 0.15, 0.25), nrow = 2) # [pop, region]
  set.seed(1)
  il$par$ln_growth_devs[] <- stats::rnorm(length(il$par$ln_growth_devs), 0, 0.1)
  il$par$growth_pe_pars[] <- 0
  for(p in 1:2) for(r in 1:2) il$par$growth_pe_pars[p,r,varying,,1] <- log(dev_sd[p,r])

  rep <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep

  by_hand <- matrix(0, nrow = 2, ncol = 2) # [pop, region]
  for(p in 1:2) {
    for(r in 1:2) {
      estimated <- !is.na(il$data$map_ln_growth_devs[p,r,,varying,1])
      expect_equal(sum(estimated), 8) # every year of every population and region has a deviation
      by_hand[p,r] <- -sum(stats::dnorm(il$par$ln_growth_devs[p,r,estimated,varying,1], mean = 0, sd = dev_sd[p,r], log = TRUE))
    } # end r loop
  } # end p loop

  expect_equal(as.numeric(rep$growth_tv_nLL), sum(by_hand), tolerance = 1e-8)

  # neither population's share is small, so one left out would show
  expect_gt(min(abs(rowSums(by_hand))), 1)

  # and the deviations reach each population's own weight at age
  expect_gt(max(abs(rep$WAA[1,1,,1,4,1] / rep$WAA[2,1,,1,4,1] - 1)), 0.01)

})
