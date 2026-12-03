# Recruitment, initial age, numbers at age and catchability deviations scale standard normals Setup_sim_env draws before
# the first year, so operating models run at one seed share them however they are fished. Recruitment is checked exactly
# against the iid, random walk and ar1 recursions by hand.

library(SPoRC)
library(testthat)

# single region, single sex, mean recruitment, fished at f_late after year 10
build_paired_om <- function(f_late, rec_devs_model = "iid", rec_devs_rho = 0, sigma_r = 0.6, n_sims = 2, n_yrs = 25,
                            naa_re = "none", srv_q_model = NULL) {

  sim_list <- Setup_Sim_Dim(n_sims = n_sims,
                            n_yrs = n_yrs,
                            n_regions = 1,
                            n_ages = 10,
                            n_lens = NULL,
                            n_sexes = 1,
                            n_fish_fleets = 1,
                            n_srv_fleets = 1,
                            n_pop = 1)
  sim_list <- Setup_Sim_Containers(sim_list)
  n_ages <- sim_list$n_ages
  logist <- function(slope, a50) 1 / (1 + exp(-slope * ((1:n_ages) - a50)))

  Fmort_input <- array(0, dim = c(1, n_yrs, 1, 1, n_sims))
  Fmort_input[1,,1,1,] <- c(rep(0.1, 10), rep(f_late, n_yrs - 10))
  sim_list <- Setup_Sim_Fishing(sim_list = sim_list,
                                Fmort_input = Fmort_input,
                                fish_sel_input = replicate(n = n_sims, array(rep(logist(3, 3), each = n_yrs), dim = c(1, 1, n_yrs, 1, n_ages, 1, 1))))
  sim_list <- Setup_Sim_Survey(sim_list = sim_list,
                               srv_sel_input = replicate(n = n_sims, array(rep(logist(1, 3), each = n_yrs), dim = c(1, 1, n_yrs, 1, n_ages, 1, 1))))

  waa <- array(rep(5 * logist(3, 3), each = n_yrs), dim = c(1, 1, n_yrs, 1, n_ages, 1))
  sim_list <- suppressWarnings(Setup_Sim_Biologicals(sim_list = sim_list,
                                                     natmort_input = replicate(n = n_sims, array(0.3, dim = c(1, 1, n_yrs, n_ages, 1))),
                                                     WAA_input = replicate(n = n_sims, waa),
                                                     WAA_fish_input = replicate(n = n_sims, array(waa, dim = c(dim(waa), 1))),
                                                     WAA_srv_input = replicate(n = n_sims, array(waa, dim = c(dim(waa), 1))),
                                                     MatAA_input = replicate(n = n_sims, array(rep(logist(3, 3), each = n_yrs), dim = c(1, 1, n_yrs, 1, n_ages, 1)))))

  sim_list <- Setup_Sim_Tagging(sim_list = sim_list, use_conv_fish_tagging = 0)
  sim_list$Movement <- array(1, dim = c(1, 1, 1, n_yrs, 1, n_ages, 1, n_sims))
  sim_list <- Setup_Sim_Rec(sim_list = sim_list,
                            R0_input = replicate(n = n_sims, array(5, dim = c(1, 1, n_yrs))),
                            ln_sigmaR = array(log(sigma_r), dim = c(2, 1, 1)),
                            recruitment_opt = "mean_rec",
                            init_age_strc = 1,
                            RecDevs_model = rec_devs_model,
                            RecDevs_rho = array(rec_devs_rho, dim = c(1, 1)))
  sim_list <- Setup_Sim_NAA_state(sim_list, NAA_re = naa_re, sigmaNAA = 0.3)
  if(!is.null(srv_q_model)) sim_list <- Setup_Sim_q_devs(sim_list, srv_q_model = srv_q_model, sigma_srv_q = 0.3, srv_q_rho = 0.5)

  sim_list
}

run_om <- function(sim_list, seed = 31) {
  set.seed(seed)
  suppressMessages(Simulate_Pop_Static(sim_list = sim_list, output_path = NULL))
}

test_that("operating models at one seed that fish differently draw the same recruitment deviations", {

  for(model in c("iid", "rw", "ar1")) {
    rho <- if(model == "ar1") 0.5 else 0
    light <- run_om(build_paired_om(f_late = 0.05, rec_devs_model = model, rec_devs_rho = rho))
    heavy <- run_om(build_paired_om(f_late = 0.8, rec_devs_model = model, rec_devs_rho = rho))
    expect_false(isTRUE(all.equal(light$SSB, heavy$SSB))) # the fishing reached the population
    expect_identical(light$ln_RecDevs, heavy$ln_RecDevs)
  } # end model loop

})

test_that("operating models at one seed that fish differently start from the same ages and draw the same process error", {

  # three replicates, since one seed before the loop leaves replicate 2 wherever replicate 1's observations left it
  for(q_model in c("iid", "rw", "ar1")) {
    light <- run_om(build_paired_om(f_late = 0.05, n_sims = 3, naa_re = "iid", srv_q_model = q_model))
    heavy <- run_om(build_paired_om(f_late = 0.8, n_sims = 3, naa_re = "iid", srv_q_model = q_model))
    expect_false(isTRUE(all.equal(light$SSB, heavy$SSB))) # the fishing reached the population
    expect_identical(light$ln_InitDevs, heavy$ln_InitDevs)
    expect_identical(light$NAA[,,1,,,,], heavy$NAA[,,1,,,,]) # so the first year's numbers at age
    expect_identical(light$naa_eta, heavy$naa_eta)
    expect_identical(light$srv_q, heavy$srv_q)
  } # end q_model loop

})

test_that("deviations are the supplied normals put through the iid, random walk and ar1 recursions", {

  sigma_r <- 0.6
  rho <- 0.5
  n_yrs <- 25
  z <- array(stats::qnorm(stats::ppoints(n_yrs * 2)), dim = c(1, 1, n_yrs, 2)) # [pop, region, year, sim]
  z[,,,2] <- rev(z[,,,2])

  for(model in c("iid", "rw", "ar1")) {
    sim_list <- build_paired_om(f_late = 0.2, rec_devs_model = model, rec_devs_rho = if(model == "ar1") rho else 0, sigma_r = sigma_r, n_yrs = n_yrs)
    sim_list$rec_devs_z <- z
    devs <- run_om(sim_list)$ln_RecDevs

    for(sim in 1:2) {
      z_sim <- z[1,1,,sim]
      if(model == "iid") expected <- -sigma_r^2 / 2 + sigma_r * z_sim # centered on minus half the variance
      if(model == "rw") expected <- sigma_r * cumsum(z_sim) # no correction on a walk
      if(model == "ar1") {
        center <- -sigma_r^2 / (2 * (1 - rho^2)) # minus half the stationary variance
        expected <- numeric(n_yrs)
        expected[1] <- center + sigma_r / sqrt(1 - rho^2) * z_sim[1] # year one from the stationary sd
        for(y in 2:n_yrs) expected[y] <- center + rho * (expected[y - 1] - center) + sigma_r * z_sim[y]
      } # end if ar1
      expect_equal(devs[1,1,,sim], expected, tolerance = 1e-12)
    } # end sim loop
  } # end model loop

})

test_that("initial age deviations are the supplied normals scaled about minus half the variance", {

  sigma_r <- 0.6
  sim_list <- build_paired_om(f_late = 0.2, sigma_r = sigma_r)
  n_init <- sim_list$n_ages - 1
  z <- array(stats::qnorm(stats::ppoints(n_init * 2)), dim = c(1, 1, n_init, 1, 2)) # [pop, region, age, sex, sim]
  sim_list$init_devs_z <- z
  devs <- run_om(sim_list)$ln_InitDevs
  for(sim in 1:2) expect_equal(devs[1,1,,1,sim], -sigma_r^2 / 2 + sigma_r * z[1,1,,1,sim], tolerance = 1e-12)

})

test_that("supplied normals of the wrong size are refused", {

  for(name in c("rec_devs_z", "init_devs_z", "naa_z", "srv_q_z")) {
    sim_list <- build_paired_om(f_late = 0.2, naa_re = "iid", srv_q_model = "iid")
    sim_list[[name]] <- array(0, dim = 2)
    expect_error(suppressMessages(Setup_sim_env(sim_list)), paste(name, "must have dimensions"))
  } # end name loop

})
