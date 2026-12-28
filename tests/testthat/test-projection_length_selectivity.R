# Selectivity and retention by length in the years past the fit, which a projection reads under sel_opt and
# growth_opt = "propagate". Selectivity, retention and weight at age are compared with sums over lengths (1e-12), the
# projection with one given those sums (1e-8), and with nothing changing over time it has to be the averaged one (1e-10).

library(SPoRC)
library(testthat)

n_proj_yrs <- 4

# the same curves in every year, so averaging over years or taking the projected ones cannot differ
same_every_year <- function(curves) {
  for(y in seq_len(dim(curves)[3])) curves[,,y,,,,] <- curves[,,1,,,,]
  return(curves)
}

test_that("selectivity, retention and weights past the fit go through the projected year's key", {

  # each year has its own growth, past the fit as well
  d <- ret_len
  input_list <- ret_len_input(
    biol = list(growth_tv_model = c(L2 = "iid"), growth_tv_sigma_spec = "fix"),
    srvsel = list(srv_selex_type = "length"),
    n_proj_yrs_devs = n_proj_yrs - 1
  )
  set.seed(4)
  input_list$par$ln_growth_devs[] <- stats::rnorm(length(input_list$par$ln_growth_devs), mean = 0, sd = 0.1)
  rep <- evaluate_input(input_list)$rep

  weight_at_length <- 1e-5 * (d$len_lower + 5)^3
  past_fit <- d$n_yrs + 1:(n_proj_yrs - 1)
  for(r in 1:d$n_regions) {
    for(y in past_fit) {
      for(seas in 1:d$n_seas) {
        for(s in 1:d$n_sexes) {
          where <- paste("region", r, "year", y, "season", seas, "sex", s)

          # fish of each length and age that the fleet takes, and the ones it keeps
          for(f in 1:d$n_fleets) {
            key <- rep$SizeAgeTrans_fish[1,r,y,seas,,,s,f]
            taken <- key * rep$fish_sel_l[r,y,,s,f]
            kept <- taken * rep$ret_sel_l[r,y,,s,f]
            expect_equal(rep$fish_sel[1,r,y,seas,,s,f], colSums(taken), tolerance = 1e-12, info = where)
            expect_equal(rep$ret_sel[1,r,y,seas,,s,f], colSums(kept) / colSums(taken), tolerance = 1e-12, info = where)
            expect_equal(rep$WAA_fish[1,r,y,seas,,s,f], colSums(kept * weight_at_length) / colSums(kept), tolerance = 1e-12, info = where)
            expect_equal(rep$WAA_disc[1,r,y,seas,,s,f], colSums((taken - kept) * weight_at_length) / colSums(taken - kept), tolerance = 1e-12, info = where)
          } # end f loop

          # and the survey
          expect_equal(rep$srv_sel[1,r,y,seas,,s,1], as.vector(rep$srv_sel_l[r,y,,s,1] %*% rep$SizeAgeTrans_srv[1,r,y,seas,,,s,1]), tolerance = 1e-12, info = where)

        } # end s loop
      } # end seas loop
    } # end y loop
  } # end r loop

  # each year's key is its own, so reading another year's would show
  expect_gt(max(abs(rep$fish_sel[,,past_fit[1],,,,] - rep$fish_sel[,,d$n_yrs,,,,])), 0.01)
  expect_gt(max(abs(rep$fish_sel[,,past_fit[2],,,,] - rep$fish_sel[,,past_fit[1],,,,])), 0.01)

})

test_that("keys that stop at the last fitted year are used for every year after it", {

  d <- ret_len
  past_fit <- d$n_yrs + 1:(n_proj_yrs - 1)

  # growth followed by cohort is not built past the fit
  input_list <- ret_len_input(
    biol = list(growth_tv_model = c(L2 = "iid"), growth_tv_sigma_spec = "fix", growth_tv_type = "cohort"),
    srvsel = list(srv_selex_type = "length"),
    n_proj_yrs_devs = n_proj_yrs - 1
  )
  set.seed(4)
  input_list$par$ln_growth_devs[] <- stats::rnorm(length(input_list$par$ln_growth_devs), mean = 0, sd = 0.1)
  rep <- evaluate_input(input_list)$rep
  expect_equal(dim(rep$SizeAgeTrans_fish)[3], d$n_yrs)
  for(y in past_fit) {
    expect_equal(rep$fish_sel[,,y,,,,], rep$fish_sel[,,d$n_yrs,,,,], tolerance = 1e-12, info = paste("selectivity, year", y)) # the curves are the last year's too
    expect_equal(rep$ret_sel[,,y,,,,], rep$ret_sel[,,d$n_yrs,,,,], tolerance = 1e-12, info = paste("retention, year", y))
    expect_equal(rep$srv_sel[,,y,,,,], rep$srv_sel[,,d$n_yrs,,,,], tolerance = 1e-12, info = paste("survey, year", y))
  } # end y loop
  expect_true(all(rep$fish_sel[,,past_fit,,,,] > 0))

})

test_that("a projection is the same averaged or propagated when nothing changes over time", {

  input_list <- ret_len_input(
    fishsel = list(
      fish_sel_input = same_every_year(ret_len_curves(halfway = 2.5)),
      ret_sel_input = same_every_year(ret_len_curves(halfway = 4))
    ),
    n_proj_yrs_devs = n_proj_yrs - 1
  )
  project <- function(option) {
    projected <- Setup_Mod_Projection(
      input_list = input_list,
      n_proj_yrs = n_proj_yrs,
      f_opt = "terminal",
      sel_opt = option,
      growth_opt = option
    )
    evaluate_input(projected)$rep
  }
  averaged <- project("average")
  propagated <- project("propagate")

  expect_true(all(averaged$proj_Catch > 0))
  expect_equal(propagated$proj_Catch, averaged$proj_Catch, tolerance = 1e-10)
  expect_equal(propagated$proj_SSB, averaged$proj_SSB, tolerance = 1e-10)
  expect_equal(propagated$proj_NAA, averaged$proj_NAA, tolerance = 1e-10)

})

test_that("both projections fish with the projected curve at length when selectivity changes over time", {

  # selectivity at length changes every year and the one key there is stays the same
  build <- objective_setup_input
  body(build) <- do.call(substitute, list(body(build), list(Setup_Mod_Dim = bquote(function(...) Setup_Mod_Dim(..., n_proj_yrs_devs = .(n_proj_yrs - 1))))))
  input_list <- build(
    n_lens = 12,
    fishsel = list(
      fish_selex_type = "length",
      ret_selex_type = "length",
      cont_tv_fish_sel = "iid_Fleet_1",
      fishsel_pe_pars_spec = "fix",
      fish_sel_devs_spec = "est_all"
    )
  )
  n_yrs <- length(input_list$data$years)
  set.seed(12)
  input_list$par$ln_fishsel_devs[] <- stats::rnorm(length(input_list$par$ln_fishsel_devs), mean = 0, sd = 0.3)
  fit <- evaluate_input(input_list)

  # fish at F40 every year
  sex_ratio_f <- array(0.5, dim = c(1, 1))
  f40 <- as.numeric(Get_Reference_Points(data = fit$data, rep = fit$rep, SPR_x = 0.4, t_spawn = 0, sex_ratio_f = sex_ratio_f, type = "single_region", what = "SPR")$f_ref_pt)
  projected <- Setup_Mod_Projection(
    input_list = input_list,
    n_proj_yrs = n_proj_yrs,
    f_opt = "input",
    f_input = array(f40, dim = c(1, n_proj_yrs)),
    rec_opt = "mean",
    sel_opt = "propagate"
  )
  model <- evaluate_input(projected)
  rep <- model$rep

  # selectivity and retention at age by hand, from each projected year's curve and the last fitted year's key
  key <- input_list$data$SizeAgeTrans[1,1,n_yrs,1,,,1]
  by_age <- c(1, 1, n_proj_yrs, 1, length(input_list$data$ages), 1, 1)
  fish_sel <- array(0, dim = by_age)
  ret_sel <- array(0, dim = by_age)
  for(y in 1:n_proj_yrs) {
    taken <- key * rep$fish_sel_l[1,n_yrs + y - 1,,1,1]
    kept <- taken * rep$ret_sel_l[1,n_yrs + y - 1,,1,1]
    fish_sel[1,1,y,1,,1,1] <- colSums(taken)
    ret_sel[1,1,y,1,,1,1] <- colSums(kept) / colSums(taken)
  } # end y loop
  expect_gt(max(abs(fish_sel[1,1,2,1,,1,1] - fish_sel[1,1,3,1,,1,1])), 0.02)

  # a projection given those
  inputs <- build_projection_inputs(data = model$data, rep = rep, refpts = list(f_ref_pt = f40, b_ref_pt = array(1, dim = c(1, 1))), n_proj_yrs = n_proj_yrs)
  inputs$fish_sel <- fish_sel
  inputs$ret_sel <- ret_sel
  inputs$dmr <- array(rep$dmr[1,n_yrs,1,1], dim = c(1, 1, 1))
  by_hand <- do.call(Do_Population_Projection, c(inputs, list(fmort_opt = "Input")))

  expect_true(all(rep$proj_Catch > 0))
  expect_equal(as.numeric(rep$proj_Catch), as.numeric(by_hand$proj_Catch), tolerance = 1e-8)
  expect_equal(as.numeric(rep$proj_SSB), as.numeric(by_hand$proj_SSB), tolerance = 1e-8)

  # and the projection made from the report, whose catch advice is the first year past the fit
  key_quants <- get_key_quants(
    data = list(model$data),
    rep = list(rep),
    reference_points_opt = list(SPR_x = 0.4, t_spawn = 0, sex_ratio_f = sex_ratio_f, calc_rec_st_yr = 1, rec_age = 1, type = "single_region", what = "SPR"),
    proj_model_opt = list(n_proj_yrs = n_proj_yrs, n_avg_yrs = 1, HCR_function = hcr_threshold, recruitment_opt = "mean_rec", fmort_opt = "Input", sel_opt = "propagate"),
    model_names = "length"
  )
  expect_equal(key_quants[[1]]$Catch_Advice, sum(rep$proj_Catch[,,2,,]), tolerance = 1e-6)

})
