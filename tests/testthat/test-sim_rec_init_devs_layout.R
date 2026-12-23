# Checks InitDevs_type and InitDevs_ages in Setup_Sim_Rec, where the older form builds the same operating model,
# "equil" is zero deviations, "no_plus" and shared ages change only the ages they name, and the guard rails stop.

init_layout_sim <- function(n_sims = 3, n_ages = 6, n_sexes = 1, init_age_strc = 1, seed = 11, simulate = TRUE, ...) {
  sim_list <- Setup_Sim_Dim(n_sims = n_sims, n_yrs = 3, n_regions = 1, n_ages = n_ages, n_lens = NULL, n_sexes = n_sexes,
                            n_fish_fleets = 1, n_srv_fleets = 1, n_pop = 1)
  sim_list <- Setup_Sim_Containers(sim_list)
  yearly <- function(v, dims) replicate(n_sims, array(rep(v, each = 3), dim = dims))
  sim_list <- Setup_Sim_Fishing(sim_list, fish_sel_input = yearly(rep(1, n_ages * n_sexes), c(1, 1, 3, 1, n_ages, n_sexes, 1)))
  sim_list <- Setup_Sim_Survey(sim_list, srv_sel_input = yearly(rep(1, n_ages * n_sexes), c(1, 1, 3, 1, n_ages, n_sexes, 1)))
  sim_list <- suppressWarnings(Setup_Sim_Biologicals(
    sim_list,
    natmort_input = replicate(n_sims, array(0.3, dim = c(1, 1, 3, n_ages, n_sexes))),
    WAA_input = yearly(rep(1:n_ages, n_sexes), c(1, 1, 3, 1, n_ages, n_sexes)),
    WAA_fish_input = yearly(rep(1:n_ages, n_sexes), c(1, 1, 3, 1, n_ages, n_sexes, 1)),
    WAA_srv_input = yearly(rep(1:n_ages, n_sexes), c(1, 1, 3, 1, n_ages, n_sexes, 1)),
    MatAA_input = yearly(rep(1, n_ages * n_sexes), c(1, 1, 3, 1, n_ages, n_sexes))
  ))
  sim_list <- Setup_Sim_Tagging(sim_list, use_conv_fish_tagging = 0)
  sim_list$Movement <- array(1, dim = c(1, 1, 1, 3, 1, n_ages, n_sexes, n_sims))
  sim_list <- Setup_Sim_Rec(sim_list, R0_input = replicate(n_sims, array(5, dim = c(1, 1, 3))), rinit_input = array(5, dim = c(1, 1, n_sims)),
                            use_rinit = 1, ln_sigmaR = array(log(1), dim = c(2, 1, 1)), recruitment_opt = "mean_rec", init_age_strc = init_age_strc, ...)
  if(!simulate) return(sim_list)
  set.seed(seed)
  suppressMessages(Simulate_Pop_Static(sim_list = sim_list, output_path = NULL))
}

test_that("the older form and the new form build the same operating model", {

  old <- init_layout_sim(simulate = FALSE)
  expect_identical(init_layout_sim(simulate = FALSE, InitDevs_type = "devs"), old)
  expect_identical(init_layout_sim(simulate = FALSE, InitDevs_type = "devs", InitDevs_ages = "all"), old)
  expect_null(old$init_devs_age_idx) # every age drawn, as before

  # the older init_age_strc = "free" with an input is InitDevs_type = "free"
  free_input <- array(log(100), dim = c(1, 1, 5, 1, 3))
  old_free <- init_layout_sim(simulate = FALSE, init_age_strc = "free", ln_InitDevs_input = free_input)
  new_free <- init_layout_sim(simulate = FALSE, InitDevs_type = "free", ln_InitDevs_input = free_input)
  expect_equal(new_free$init_age_strc, 4)
  expect_identical(new_free, old_free)

  # the simulated population is the same too
  om_old <- init_layout_sim()
  om_new <- init_layout_sim(InitDevs_type = "devs")
  expect_identical(om_new$ln_InitDevs, om_old$ln_InitDevs)
  expect_identical(om_new$NAA, om_old$NAA)

})

test_that("InitDevs_type = 'equil' is zero deviations", {

  equil <- init_layout_sim(InitDevs_type = "equil")
  zeros <- init_layout_sim(ln_InitDevs_input = array(0, dim = c(1, 1, 5, 1, 3)))
  expect_true(all(equil$ln_InitDevs == 0))
  expect_identical(equil$NAA, zeros$NAA)

})

test_that("InitDevs_ages changes only the ages it names", {

  all_ages <- init_layout_sim()$ln_InitDevs

  # the plus group is zero and every other age keeps its draw
  no_plus <- init_layout_sim(InitDevs_ages = "no_plus")$ln_InitDevs
  expect_true(all(no_plus[1,1,5,,] == 0))
  expect_identical(no_plus[1,1,1:4,,], all_ages[1,1,1:4,,])

  # a shared age takes the draw at its first age, and NA is zero
  shared <- init_layout_sim(InitDevs_ages = c(1, 1, 2, NA, 2))$ln_InitDevs
  for(a in c(1, 2)) expect_identical(shared[1,1,a,1,], all_ages[1,1,1,1,])
  expect_identical(shared[1,1,3,1,], all_ages[1,1,3,1,])
  expect_identical(shared[1,1,5,1,], all_ages[1,1,3,1,])
  expect_true(all(shared[1,1,4,,] == 0))

  # with a curve per sex, each sex shares within its own curve
  two_sex_all <- init_layout_sim(n_sexes = 2, InitDevs_sex_spec = "est_all")$ln_InitDevs
  two_sex <- init_layout_sim(n_sexes = 2, InitDevs_sex_spec = "est_all", InitDevs_ages = c(1, 1, 2, 2, NA))$ln_InitDevs
  for(s in 1:2) {
    expect_identical(two_sex[1,1,2,s,], two_sex_all[1,1,1,s,])
    expect_identical(two_sex[1,1,4,s,], two_sex_all[1,1,3,s,])
    expect_true(all(two_sex[1,1,5,s,] == 0))
  } # end s loop
  expect_false(isTRUE(all.equal(two_sex[1,1,1,1,], two_sex[1,1,1,2,]))) # the sexes still draw their own

})

test_that("the guard rails stop what would be ignored or wrong", {

  zeros <- array(0, dim = c(1, 1, 5, 1, 3))
  expect_error(init_layout_sim(simulate = FALSE, InitDevs_type = "free"), "must be given")
  expect_error(init_layout_sim(simulate = FALSE, InitDevs_type = "equil", ln_InitDevs_input = zeros), "Give one or the other")
  expect_error(init_layout_sim(simulate = FALSE, InitDevs_type = "equil", InitDevs_ages = "no_plus"), "Leave it at NULL")
  expect_error(init_layout_sim(simulate = FALSE, InitDevs_type = "free", InitDevs_ages = "all", ln_InitDevs_input = zeros), "Leave it at NULL")
  expect_error(init_layout_sim(simulate = FALSE, InitDevs_ages = "no_plus", ln_InitDevs_input = zeros), "used as given")
  expect_error(init_layout_sim(simulate = FALSE, init_age_strc = "free", InitDevs_type = "devs"), "older form of InitDevs_type = 'free'")
  expect_error(init_layout_sim(simulate = FALSE, InitDevs_type = "sometimes"), "Invalid character input|must be 'equil'")
  expect_error(init_layout_sim(simulate = FALSE, InitDevs_ages = "plus_only"), "must be 'all', 'no_plus'")
  expect_error(init_layout_sim(simulate = FALSE, InitDevs_ages = c(1, 2, 3)), "length n_ages - 1")
  expect_error(init_layout_sim(simulate = FALSE, InitDevs_ages = c(0, 1, 2, 3, 4)), "positive integers")

  # integer codes are read as the names
  expect_identical(init_layout_sim(simulate = FALSE, InitDevs_type = 1), init_layout_sim(simulate = FALSE, InitDevs_type = "devs"))

})
