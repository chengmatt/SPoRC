# Growth that starts when each population settles, with parameters shared by groups of populations. Sizes are checked
# against the growth curve at the age since settlement (1e-10), and the operating model against the model.

library(SPoRC)
library(testthat)

quiet <- function(expr) suppressWarnings(suppressMessages(expr))
n_ages <- 6
n_yrs <- 5
len_lower <- seq(from = 10, by = 5, length.out = 12)
n_lens <- length(len_lower)
growth <- c(L1 = 20, L2 = 60, K = 0.3)

# four populations, two growth groups that each settle in January and July
growth_input <- function(biol = list(), srvsel = list(), rec = list()) {
  d <- list(n_pop = 4, n_regions = 1, n_yrs = n_yrs, n_ages = n_ages, n_seas = 2, n_sexes = 1, n_fish_fleets = 1, n_srv_fleets = 1, natal_region = rep(1, 4), lens = len_lower + 2.5)
  ln_growth_pars <- array(0, dim = c(4, 1, 1, 5))
  for(p in 1:4) ln_growth_pars[p,1,1,] <- log(c(growth, 0.15, 0.1))
  quiet(sweep_input(
    dims = d,
    rec = utils::modifyList(list(rec_model = "mean_rec", rec_dd = "local", ln_global_R0 = rep(log(100), 4), fixed_rec_seas_prop = rbind(c(1, 0), c(0, 1), c(1, 0), c(0, 1)), use_fixed_rec_seas_prop = 1), rec),
    biol = utils::modifyList(list(fit_lengths = 1, growth_model = "vb_schnute", growth_spec = "est_all", ln_growth_pars = ln_growth_pars,
                                  growth_A1 = 1, growth_A2 = 5, growth_len_lower = len_lower, waa_model = "wt_len", wt_len_pars = c(1e-5, 3)), biol),
    fishidx = list(ObsFishLenComps = array(0, dim = c(1, n_yrs, 2, n_lens, 1, 1))),
    srvidx = list(ObsSrvLenComps = array(1 / n_lens, dim = c(1, n_yrs, 2, n_lens, 1, 1)), UseSrvLenComps = array(1, dim = c(1, n_yrs, 2, 1)), ISS_SrvLenComps = array(50, dim = c(1, n_yrs, 2, 1, 1)),
                  SrvLenComps_LikeType = "Multinomial", SrvLenComps_Type = "agg_Year_1-terminal_Fleet_1"),
    srvsel = srvsel
  ))
}

test_that("fish are the size the curve gives at their age since settlement", {

  settle_time <- c(0, 0.5, 0, 0.5)
  rep <- quiet(evaluate_input(growth_input(biol = list(growth_settle_time = settle_time))))$rep
  curve <- function(age) growth[["L1"]] + (growth[["L2"]] - growth[["L1"]]) * (1 - exp(-growth[["K"]] * (age - 1))) / (1 - exp(-growth[["K"]] * 4))
  for(p in 1:4) {
    for(seas in 1:2) {
      for(a in 3:(n_ages - 1)) {
        age <- a + seas * 0.5 - settle_time[p] # the first age is 1, seen at the end of the season
        expect_equal(rep$mean_LAA_srv[p,1,1,seas,a,1,1], curve(age), tolerance = 1e-8, info = paste(p, seas, a))
      } # end a loop
    } # end seas loop
  } # end p loop

})

test_that("populations in one group share their growth parameters and those alone", {

  map <- array(as.integer(growth_input(biol = list(growth_spec = "est_shared_pop", growth_pop_group = c(1, 1, 2, 2)))$map$ln_growth_pars), dim = c(4, 5))
  expect_equal(map[1,], map[2,])
  expect_equal(map[3,], map[4,])
  expect_length(intersect(map[1,], map[3,]), 0)
  one_group <- array(as.integer(growth_input(biol = list(growth_spec = "est_shared_pop"))$map$ln_growth_pars), dim = c(4, 5))
  expect_equal(one_group[1,], one_group[4,])

})

test_that("the operating model grows fish from settlement and its survey does not select the same ages", {

  input_list <- growth_input(biol = list(growth_settle_time = c(0, 0.5, 0, 0.5)), srvsel = list(srv_selex_type = "length", srv_sel_zero_ages = list(1)))
  run <- lockstep_om(input_list)
  diffs <- lockstep_diffs(run)
  diffs <- diffs[!is.na(diffs)]
  expect_lt(max(diffs), 1e-8, label = names(diffs)[which.max(diffs)])
  comps <- lockstep_comp_nll(run)
  for(i in seq_len(nrow(comps))) expect_lt(comps$nll_per_comp[i], 3 * comps$reference[i] + 2, label = comps$source[i])

})

test_that("growth followed by cohort from settlement is growth by curve when no year differs", {

  settle_time <- c(0, 0.5, 0, 0.5)
  by_type <- list()
  for(type in c("curve", "cohort")) {
    input_list <- growth_input(biol = list(growth_settle_time = settle_time, growth_tv_type = type, growth_tv_model = c(K = "iid"), growth_plus_group = "curve"))
    by_type[[type]] <- quiet(evaluate_input(input_list))$rep
  } # end type loop
  ages <- 1:(n_ages - 1) # the plus group is averaged by numbers in one and read off the curve in the other
  for(name in c("mean_LAA_srv", "sd_LAA_srv")) {
    expect_equal(by_type$cohort[[name]][,,,,ages,,], by_type$curve[[name]][,,,,ages,,], tolerance = 1e-8, info = name)
  } # end name loop

  # a year of faster growth stays with the fish that were growing in it
  input_list$par$ln_growth_devs[,,2,3,] <- 0.3
  faster <- quiet(evaluate_input(input_list))$rep
  expect_gt(faster$mean_LAA_srv[2,1,3,1,3,1,1], by_type$cohort$mean_LAA_srv[2,1,3,1,3,1,1])
  expect_equal(faster$mean_LAA_srv[2,1,3,1,1,1,1], by_type$cohort$mean_LAA_srv[2,1,3,1,1,1,1], tolerance = 1e-10) # settled after it

})
