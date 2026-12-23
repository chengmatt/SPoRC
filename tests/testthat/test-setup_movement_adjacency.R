# The adjacency matrix that says which regions touch, i.e. the shapes refused, and that a valid one
# gives a generator conserving fish. Also the diffusion floor and the bound forms.

library(SPoRC)
library(testthat)

# What the Adjacency Matrix Refuses ------------------------------------------

# The generator puts the diffusion rate wherever two regions touch, then sets its diagonal to
# the negative column sums so that no fish are lost.
#
# Anything but a zero-one matrix with a zero diagonal leaves the columns summing to something
# else, and the movement matrix then loses fish rather than moving them, so setup refuses it.

make_dim_input_list <- function(n_regions = 2) {
  Setup_Mod_Dim(
    years = 1:5,
    ages = 1:6,
    lens = 1,
    n_regions = n_regions,
    n_sexes = 1,
    n_fish_fleets = 1,
    n_srv_fleets = 1,
    n_seas = 1,
    n_pop = 1,
    natal_region = 1,
    verbose = FALSE
  )
}

make_ctmc_dat <- function(n_regions = 2) {
  expand.grid(pop = 1, regions = 1:n_regions, years = 1:5, sexes = 1, ages = 1:6, seas = 1)
}

run_ctmc_setup <- function(adjacency_mat, use_fixed_movement = 0, move_timing = 2, n_regions = 2) {
  Setup_Mod_Movement(input_list = make_dim_input_list(n_regions),
                     use_fixed_movement = use_fixed_movement,
                     do_recruits_move = 0,
                     move_type = 1,
                     adjacency_mat = adjacency_mat,
                     diffusion_formula = ~1,
                     preference_formula = ~0,
                     move_timing = move_timing,
                     ctmc_move_dat = make_ctmc_dat(n_regions))
}

test_that("a non-zero adjacency diagonal is rejected", {
  # diag(1, 2) is the identity, which connects nothing and puts the diffusion rate on
  # the generator diagonal, draining exp(-theta) of the population every time step
  expect_error(run_ctmc_setup(diag(1, 2)), "must have a zero diagonal")
  expect_error(run_ctmc_setup(diag(1, 2)), "region\\(s\\): 1, 2")

  # a single contaminated region is caught and named
  A <- matrix(c(1, 1, 1, 0), 2, 2)
  expect_error(run_ctmc_setup(A), "region\\(s\\): 1$|region\\(s\\): 1\\.")
})

test_that("non-binary and missing adjacency entries are rejected", {
  expect_error(run_ctmc_setup(matrix(c(0, 0.5, 0.5, 0), 2, 2)), "must be 0 \\(not connected\\) or 1")
  expect_error(run_ctmc_setup(matrix(c(0, NA, 1, 0), 2, 2)), "cannot contain NA")
})

test_that("a fully disconnected adjacency matrix is rejected when movement is estimated", {
  expect_error(run_ctmc_setup(matrix(0, 2, 2)), "no off-diagonal connections")

  # adjacency is unused when the movement matrix is fixed, so it is not an error there
  expect_no_error(run_ctmc_setup(matrix(0, 2, 2), use_fixed_movement = 1, move_timing = 0))
})

test_that("a valid adjacency matrix passes and is stored unchanged", {
  A <- matrix(c(0, 1, 1, 0), 2, 2)
  il <- run_ctmc_setup(A)
  expect_identical(il$data$adjacency_mat, A)

  # partial connectivity is legal, with region 3 reachable only from region 2
  A3 <- matrix(c(0, 1, 0,
                 1, 0, 1,
                 0, 1, 0), 3, 3, byrow = TRUE)
  expect_no_error(run_ctmc_setup(A3, n_regions = 3))
})

test_that("a valid adjacency matrix yields a conservative generator", {
  # the check is needed because rows of Movement sum to one and columns of the generator to zero
  A <- matrix(c(0, 1, 1, 0), 2, 2)
  mv <- SPoRC:::Get_Movement(
    move_type = 1,
    do_recruits_move = 1,
    n_pop = 1,
    n_regions = 2,
    n_yrs = 1,
    n_proj_yrs_devs = 0,
    n_ages = 1,
    n_sexes = 1,
    n_seas = 1,
    move_pars = NULL,
    move_devs = array(0, dim = c(1, 2, 1, 1, 1, 1, 1)),
    use_fixed_movement = 0,
    ctmc_move_dat = expand.grid(pop = 1, regions = 1:2, years = 1, seas = 1, ages = 1, sexes = 1),
    preference_formula = ~0,
    diffusion_formula = ~1,
    log_move_diffusion_pars = array(log(0.3), dim = c(1, 1)),
    move_preference_pars = array(0, dim = c(1, 1)),
    area_r = c(1, 1),
    adjacency_mat = A,
    ctmc_diffusion_bounds = 0
  )
  M <- matrix(mv$Movement[1, , , 1, 1, 1, 1], 2, 2)
  Q <- matrix(mv$Mrate[1, , , 1, 1, 1, 1], 2, 2)
  expect_equal(rowSums(M), c(1, 1), tolerance = 1e-10)
  expect_equal(rowSums(Q), c(0, 0), tolerance = 1e-10) # Mrate is stored transposed
  expect_true(all(M > 0)) # both regions genuinely exchange
})

test_that("ctmc_diffusion_eps is stored with a 0.1 default and rejected when not positive", {
  A <- matrix(c(0, 1, 1, 0), 2, 2)
  setup_eps <- function(...) {
    Setup_Mod_Movement(
      input_list = make_dim_input_list(2),
      use_fixed_movement = 0,
      do_recruits_move = 0,
      move_type = 1,
      adjacency_mat = A,
      diffusion_formula = ~1,
      preference_formula = ~0,
      move_timing = 2,
      ctmc_move_dat = make_ctmc_dat(2),
      ...
    )
  }
  expect_equal(setup_eps()$data$ctmc_diffusion_eps, 0.1)
  expect_equal(setup_eps(ctmc_diffusion_bounds = 1, ctmc_diffusion_eps = 0.05)$data$ctmc_diffusion_eps, 0.05)
  expect_error(setup_eps(ctmc_diffusion_eps = 0), "single positive number")
  expect_error(setup_eps(ctmc_diffusion_eps = c(0.1, 0.2)), "single positive number")
  expect_error(setup_eps(ctmc_diffusion_eps = "0.1"), "single positive number")
})

test_that("ctmc_diffusion_bounds stores its form and rejects an unknown one", {
  A <- matrix(c(0, 1, 1, 0), 2, 2)
  setup_bf <- function(...) {
    Setup_Mod_Movement(
      input_list = make_dim_input_list(2),
      use_fixed_movement = 0,
      do_recruits_move = 0,
      move_type = 1,
      adjacency_mat = A,
      diffusion_formula = ~1,
      preference_formula = ~0,
      move_timing = 2,
      ctmc_move_dat = make_ctmc_dat(2),
      ...
    )
  }
  for (bf in c("none", "softplus", "upwind", "sg"))
    expect_equal(setup_bf(ctmc_diffusion_bounds = bf)$data$ctmc_diffusion_bounds, bf)
  for (code in 0:3) expect_equal(setup_bf(ctmc_diffusion_bounds = code)$data$ctmc_diffusion_bounds, code) # codes store as-is
  for (bad in c("upstream", "clamp", "barker", "logsoftplus"))
    expect_error(setup_bf(ctmc_diffusion_bounds = bad), "ctmc_diffusion_bounds must be")
  expect_error(setup_bf(ctmc_diffusion_bounds = 4), "ctmc_diffusion_bounds must be")
  expect_error(setup_bf(ctmc_diffusion_bounds = -1), "ctmc_diffusion_bounds must be")
})
