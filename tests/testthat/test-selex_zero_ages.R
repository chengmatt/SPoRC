# Ages a fleet does not select when its selectivity is by length. Checked against sums over length done by hand, against
# releasing every fish of the age alive, in the projected years, and in the operating model. ret_len_input is in
# helper-retention_at_length.R, with two regions, sexes and fishery fleets.

d <- ret_len
zero_fish <- list(1, NULL) # the first fleet takes no fish of the first age
zero_srv <- list(1:2)

# length-selective fisheries and survey, where srv_comps_sel = 1 selects the survey's length compositions at length
zero_ages_input <- function(fish_sel_zero_ages = zero_fish, srv_sel_zero_ages = zero_srv, srv_comps_sel = 0, fishsel = list(), srvsel = list(), ...) {
  input_list <- ret_len_input(
    fishsel = c(list(fish_sel_zero_ages = fish_sel_zero_ages), fishsel),
    srvsel = c(list(srv_selex_type = "length", srv_sel_zero_ages = srv_sel_zero_ages), srvsel),
    ...
  )
  input_list$data$srv_len_comp_sel <- srv_comps_sel
  input_list$par$srv_fixed_sel_pars[,1,,,] <- log(35)
  input_list$par$srv_fixed_sel_pars[,2,,,] <- log(0.15)
  return(input_list)
}
zero_ages_fit <- function(input_list) fit_model(input_list$data, input_list$par, input_list$map, random = NULL, do_optim = FALSE, silent = TRUE)

test_that("the named ages are zero and nothing else about selectivity changes", {

  zeroed <- zero_ages_input()
  plain <- zero_ages_input(fish_sel_zero_ages = NULL, srv_sel_zero_ages = NULL)
  expect_equal(which(zeroed$data$fish_sel_zero_ages == 1), 1) # age 1 of fleet 1
  expect_equal(which(zeroed$data$srv_sel_zero_ages[,1] == 1), 1:2)
  expect_null(plain$data$fish_sel_zero_ages)

  rep_zeroed <- zero_ages_fit(zeroed)$rep
  rep_plain <- zero_ages_fit(plain)$rep
  expect_true(all(rep_plain$fish_sel[,,,,1,,1] > 0) && all(rep_plain$srv_sel[,,,,1:2,,1] > 0))
  expect_true(all(rep_zeroed$fish_sel[,,,,1,,1] == 0))
  expect_true(all(rep_zeroed$srv_sel[,,,,1:2,,1] == 0))
  expect_identical(rep_zeroed$fish_sel[,,,,-1,,1], rep_plain$fish_sel[,,,,-1,,1])
  expect_identical(rep_zeroed$fish_sel[,,,,,,2], rep_plain$fish_sel[,,,,,,2]) # the other fleet
  expect_identical(rep_zeroed$srv_sel[,,,,3:d$n_ages,,1], rep_plain$srv_sel[,,,,3:d$n_ages,,1])
  expect_identical(rep_zeroed$fish_sel_l, rep_plain$fish_sel_l) # the curves at length
  expect_identical(rep_zeroed$srv_sel_l, rep_plain$srv_sel_l)

})

test_that("the catch, index and compositions at length leave those ages out, whichever way the lengths are selected", {

  for(comps_sel in c("age", "length")) {

    rep <- zero_ages_fit(zero_ages_input(comps_sel = comps_sel, srv_comps_sel = as.integer(comps_sel == "length")))$rep
    for(r in 1:d$n_regions) {
      for(y in 1:d$n_yrs) {
        for(seas in 1:d$n_seas) {
          for(s in 1:d$n_sexes) {
            info <- paste(comps_sel, r, y, seas, s)

            # landings at length of the first fleet from the second age on, and the survey's from the third
            mortality <- rep$ZAA[1,r,y,seas,,s]
            present <- rep$NAA[1,r,y,seas,,s] * (1 - exp(-mortality)) / mortality # mean numbers over the season
            key <- rep$SizeAgeTrans_fish[1,r,y,seas,,,s,1]
            taken_l <- rep$fish_sel_l[r,y,,s,1] * rep$ret_sel_l[r,y,,s,1]
            landed <- key * outer(taken_l, rep$Fmort[r,y,seas,1] * present)
            survived <- rep$NAA[1,r,y,seas,,s] * exp(-mortality) # t_srv is 1
            seen <- rep$SizeAgeTrans_srv[1,r,y,seas,,,s,1] * outer(rep$srv_sel_l[r,y,,s,1], survived)
            expect_equal(as.vector(rep$CAA[1,r,y,seas,,s,1]), c(0, colSums(landed)[-1]), tolerance = 1e-10, info = info)
            expect_equal(as.vector(rep$SrvIAA[1,r,y,seas,,s,1]), c(0, 0, colSums(seen)[-(1:2)]), tolerance = 1e-10, info = info)

            # lengths selected at age spread each age's total over the key, and at length keep each bin's own
            if(comps_sel == "age") {
              landed <- key * rep(colSums(landed), each = d$n_lens)
              seen <- rep$SizeAgeTrans_srv[1,r,y,seas,,,s,1] * rep(colSums(seen), each = d$n_lens)
            }
            expect_equal(as.vector(rep$CAL[1,r,y,seas,,s,1]), rowSums(landed[,-1]), tolerance = 1e-10, info = info)
            expect_equal(as.vector(rep$SrvIAL[1,r,y,seas,,s,1]), rowSums(seen[,-(1:2)]), tolerance = 1e-10, info = info)

          } # end s loop
        } # end seas loop
      } # end y loop
    } # end r loop

  } # end comps_sel loop

})

test_that("an age no fleet selects is an age every fleet releases alive", {

  # retention at age of zero for the first age, with every discard surviving
  kept <- array(1, dim = c(1, d$n_regions, d$n_yrs, d$n_seas, d$n_ages, d$n_sexes, d$n_fleets))
  released <- kept
  released[,,,,1,,] <- 0
  retention <- function(ret_sel_input) list(ret_selex_type = "age", ret_sel_input = ret_sel_input)
  by_release <- zero_ages_input(fish_sel_zero_ages = NULL, fishsel = retention(released))
  by_selectivity <- zero_ages_input(fish_sel_zero_ages = list(1, 1), fishsel = retention(kept))
  by_release$par$logit_dmr_mean[] <- by_selectivity$par$logit_dmr_mean[] <- -50
  rep_release <- zero_ages_fit(by_release)$rep
  rep_selectivity <- zero_ages_fit(by_selectivity)$rep
  for(name in c("ZAA", "NAA", "CAA", "CAL", "PredCatch", "SSB")) {
    expect_equal(rep_selectivity[[name]], rep_release[[name]], tolerance = 1e-10, info = name)
  } # end name loop
  expect_gt(sum(rep_selectivity$CAA), 0)

})

test_that("the projected years leave the same ages out", {

  rep <- zero_ages_fit(zero_ages_input(n_proj_yrs_devs = 2))$rep
  proj_yrs <- d$n_yrs + 1:2
  expect_equal(dim(rep$fish_sel)[3], d$n_yrs + 2)
  expect_true(all(rep$fish_sel[,,proj_yrs,,1,,1] == 0) && all(rep$srv_sel[,,proj_yrs,,1:2,,1] == 0))
  expect_true(all(rep$fish_sel[,,proj_yrs,,-1,,1] > 0) && all(rep$fish_sel[,,proj_yrs,,,,2] > 0))

})

test_that("the gradient is finite and matches finite differences when the curves are estimated", {

  input_list <- zero_ages_input(fishsel = list(
    use_fixed_fish_sel = rep(0, d$n_fleets),
    fish_fixed_sel_pars_spec = rep("est_all", d$n_fleets),
    fish_sel_input = NULL
  ))
  input_list$par$fish_fixed_sel_pars[,1,,,] <- log(30)
  input_list$par$fish_fixed_sel_pars[,2,,,] <- log(0.15)
  model <- zero_ages_fit(input_list)
  slopes <- as.vector(model$gr(model$par))
  expect_true(all(is.finite(slopes)))
  for(i in which(names(model$par) %in% c("fish_fixed_sel_pars", "srv_fixed_sel_pars"))) {
    up <- down <- model$par
    up[i] <- up[i] + 1e-4
    down[i] <- down[i] - 1e-4
    expect_equal(slopes[i], (model$fn(up) - model$fn(down)) / 2e-4, tolerance = 1e-5, info = names(model$par)[i])
  } # end i loop

})

test_that("the operating model has the model's zeros, states and compositions", {

  for(comps_sel in c("age", "length")) {
    run <- lockstep_om(zero_ages_input(comps_sel = comps_sel, srv_comps_sel = as.integer(comps_sel == "length")))
    expect_true(all(run$om$CAA[,,,,1,,1,1] == 0) && all(run$om$SrvIAA[,,,,1:2,,1,1] == 0))
    expect_lt(max(lockstep_diffs(run), na.rm = TRUE), 1e-8, label = comps_sel)
  } # end comps_sel loop

})

test_that("selectivity and growth redrawn by the operating model keep the zeros", {

  # yearly deviations on the fishery curves, then on growth, each as the model has them at the drawn values
  varying <- list(
    use_fixed_fish_sel = rep(0, d$n_fleets),
    fish_fixed_sel_pars_spec = rep("est_all", d$n_fleets),
    fish_sel_input = NULL,
    cont_tv_fish_sel = paste0("iid_Fleet_", 1:d$n_fleets),
    fishsel_pe_pars_spec = rep("fix", d$n_fleets),
    fish_sel_devs_spec = rep("est_all", d$n_fleets)
  )
  drawn_selectivity <- zero_ages_input(comps_sel = "age", fishsel = varying)
  drawn_selectivity$par$fish_fixed_sel_pars[,1,,,] <- log(30)
  drawn_selectivity$par$fish_fixed_sel_pars[,2,,,] <- log(0.15)
  drawn_selectivity$par$fishsel_pe_pars[] <- log(0.2)
  drawn_growth <- zero_ages_input(biol = list(growth_tv_model = c(L2 = "iid"), growth_tv_sigma_spec = "fix"))
  drawn_growth$par$growth_pe_pars[] <- log(0.1)

  cases <- list(ln_fishsel_devs = drawn_selectivity, ln_growth_devs = drawn_growth)
  for(dev_name in names(cases)) {

    input_list <- cases[[dev_name]]
    run <- lockstep_om(input_list, random = dev_name)
    run$sim_list$n_cond_yrs <- 0 # every year is drawn
    set.seed(8)
    sim_env <- suppressMessages(Setup_sim_env(run$sim_list))
    input_list$par[[dev_name]][] <- sim_env[[dev_name]][,,,,,1]
    rep <- zero_ages_fit(input_list)$rep
    expect_equal(as.vector(sim_env$fish_sel), as.vector(rep$fish_sel), tolerance = 1e-12, info = dev_name)
    expect_equal(as.vector(sim_env$srv_sel), as.vector(rep$srv_sel), tolerance = 1e-12, info = dev_name)
    expect_true(all(sim_env$fish_sel[,,,,1,,1,1] == 0) && all(sim_env$srv_sel[,,,,1:2,,1,1] == 0), info = dev_name)
    expect_gt(max(abs(rep$fish_sel - run$rep$fish_sel)), 0.01) # the draw moved selectivity

  } # end dev_name loop

})

test_that("selectivity by age is sent to the zero bins, and a list of the wrong shape is refused", {

  expect_error(ret_len_input(srvsel = list(srv_sel_zero_ages = list(1))), "srv_sel_zero_bins")
  expect_error(zero_ages_input(fish_sel_zero_ages = list(1)), "fish_sel_zero_ages must be a list")
  expect_error(zero_ages_input(fish_sel_zero_ages = list(99, NULL)), "outside 1:")
  expect_error(zero_ages_input(srv_sel_zero_ages = list(1:d$n_ages)), "names every bin")

})
