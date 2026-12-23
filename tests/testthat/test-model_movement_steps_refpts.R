# move_steps beyond the fit, i.e. reference points, spawning biomass per recruit, projections (post hoc and in the
# objective), the movement prior and the simulation each move a split season through its steps in order. Steps
# at the same rates give the unsplit answers; turning steps give answers that agree with one another.

library(SPoRC)
library(testthat)

quiet <- function(expr) suppressWarnings(suppressMessages(expr))
om <- quiet(build_om(2))
month_days <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31) # calendar months
uneven_steps <- c(rep(15.2, 23), 15.4) # days, about half a month each
turn_pars <- c(1.2, -0.8, 0.4, -0.6, 1.0, -0.3)

# a model at the truth with no steps, steps (calendar months unless given) at the same rates, or steps whose preferences turn over the year
steps_input <- function(form, extra = list(), steps = month_days) {
  move_extra <- switch(form,
                       plain = list(),
                       same = list(move_steps = steps),
                       turning = list(move_steps = steps, preference_formula = ~ 0 + factor(regions):(cospi(2 * doy) + sinpi(2 * doy)), ctmc_diffusion_bounds = "sg"))
  il <- pin_at_truth(quiet(build_em(om, 2, move_extra = c(move_extra, extra))), TRUE_LOG_THETA)
  if(form == "turning") il$par$move_preference_pars[] <- turn_pars
  il
}

steps_report <- function(il) {
  obj <- quiet(fit_model(il$data, il$par, il$map, random = NULL, silent = TRUE, do_optim = FALSE))
  list(data = il$data, rep = obj$report(obj$par), obj = obj)
}

# global F40 and the regional spawning biomass there
steps_refpts <- function(fit) quiet(Get_Reference_Points(fit$data, fit$rep, SPR_x = 0.4, t_spawn = fit$data$t_spawn, type = "multi_region", what = "global_SPR"))

# a post hoc projection from the terminal year, with terminal F in year one, then f_ref_pt, at mean recruitment
post_hoc <- function(fit, f_ref_pt, n_proj, steps = TRUE) {
  d <- fit$data; r <- fit$rep
  n_yrs <- length(d$years); nr <- d$n_regions; na <- length(d$ages); ns <- d$n_seas; nf <- d$n_fish_fleets
  rep_yr <- function(x, along) {
    one <- abind::asub(x, n_yrs, along, drop = FALSE)
    abind::abind(replicate(n_proj, one, simplify = FALSE), along = along)
  }
  use_steps <- steps && !is.null(r$Mrate_step)
  Do_Population_Projection(n_proj_yrs = n_proj, n_pop = 1, n_regions = nr, n_ages = na, n_sexes = 1,
                           sexratio = rep_yr(r$sexratio, 3), n_fish_fleets = nf, do_recruits_move = d$do_recruits_move,
                           recruitment = r$Rec[, , 1:(n_yrs - 1), drop = FALSE],
                           terminal_NAA = array(r$NAA[, , n_yrs, , , ], dim = c(1, nr, ns, na, 1)),
                           terminal_NAA0 = array(r$NAA0[, , n_yrs, , , ], dim = c(1, nr, ns, na, 1)),
                           terminal_F = array(r$Fmort[, n_yrs, , ], dim = c(nr, ns, nf)),
                           natmort = rep_yr(r$natmort, 3), WAA = rep_yr(d$WAA, 3), WAA_fish = rep_yr(d$WAA_fish, 3), MatAA = rep_yr(d$MatAA, 3),
                           fish_sel = rep_yr(r$fish_sel, 3), Movement = rep_yr(r$Movement, 4), Mrate = rep_yr(r$Mrate, 4),
                           move_steps = if(use_steps) list(seas = d$move_step_dat$seas, len = d$move_step_dat$len, Mrate = rep_yr(r$Mrate_step, 4)) else NULL,
                           move_timing = d$move_timing, expm_nsub = d$move_expm_nsub, n_seas = ns, seasdur = d$seasdur, spawn_seas = d$spawn_seas,
                           rec_seas_prop = r$rec_seas_prop, f_ref_pt = array(f_ref_pt, dim = c(nr, n_proj)), b_ref_pt = array(1, dim = c(1, nr, n_proj)),
                           recruitment_opt = "mean_rec", fmort_opt = "Input", t_spawn = d$t_spawn)
}

plain <- steps_report(steps_input("plain"))
same <- steps_report(steps_input("same"))
turning <- steps_report(steps_input("turning"))

test_that("reference points and a projection with the same rates in each step are the unsplit ones", {
  rp_plain <- steps_refpts(plain)
  rp_same <- steps_refpts(same)
  expect_equal(rp_same$f_ref_pt, rp_plain$f_ref_pt, tolerance = 1e-8)
  expect_equal(rp_same$b_ref_pt, rp_plain$b_ref_pt, tolerance = 1e-8)
  expect_equal(rp_same$virgin_b_ref_pt, rp_plain$virgin_b_ref_pt, tolerance = 1e-8)
  expect_equal(post_hoc(same, rp_plain$f_ref_pt, 10)$proj_SSB, post_hoc(plain, rp_plain$f_ref_pt, 10)$proj_SSB, tolerance = 1e-8)
})

test_that("with turning preferences a long projection at F40 settles where the reference points put each region", {
  rp <- steps_refpts(turning)
  n_proj <- 80
  settled <- post_hoc(turning, rp$f_ref_pt, n_proj)$proj_SSB[1, , n_proj]
  expect_equal(as.vector(settled), as.vector(rp$b_ref_pt), tolerance = 1e-6)
  expect_gt(max(abs(rp$b_ref_pt / mean(rp$b_ref_pt) - 1)), 0.1) # the turns move fish among regions

  # a projection on the season average instead misses it
  averaged <- post_hoc(turning, rp$f_ref_pt, n_proj, steps = FALSE)$proj_SSB[1, , n_proj]
  expect_gt(max(abs(averaged / as.vector(rp$b_ref_pt) - 1)), 0.05)
})

test_that("the projection in the objective, and its reference points on the tape, read the steps", {
  rp <- steps_refpts(turning)
  n_proj <- 6
  il <- steps_input("turning")
  il$verbose <- FALSE
  il <- quiet(Setup_Mod_Projection(il, n_proj_yrs = n_proj, f_opt = "refpt", refpt_type = "multi_region", refpt_what = "global_SPR",
                                   SPR_x = 0.4, rec_opt = "mean"))
  inside <- steps_report(il)$rep
  expect_equal(as.vector(inside$proj_f_ref_pt), as.vector(rp$f_ref_pt), tolerance = 1e-6)
  expect_equal(as.vector(inside$proj_b_ref_pt), as.vector(rp$b_ref_pt), tolerance = 1e-6)
  expect_equal(as.vector(inside$proj_SSB), as.vector(post_hoc(turning, rp$f_ref_pt, n_proj)$proj_SSB), tolerance = 1e-6)

  # steps at the same rates project as the unsplit model
  il_plain <- steps_input("plain")
  il_same <- steps_input("same")
  il_plain$verbose <- il_same$verbose <- FALSE
  il_plain <- quiet(Setup_Mod_Projection(il_plain, n_proj_yrs = n_proj, f_opt = "refpt", refpt_type = "multi_region",
                                         refpt_what = "global_SPR", SPR_x = 0.4, rec_opt = "mean"))
  il_same <- quiet(Setup_Mod_Projection(il_same, n_proj_yrs = n_proj, f_opt = "refpt", refpt_type = "multi_region",
                                        refpt_what = "global_SPR", SPR_x = 0.4, rec_opt = "mean"))
  expect_equal(steps_report(il_same)$rep$proj_SSB, steps_report(il_plain)$rep$proj_SSB, tolerance = 1e-8)
})

test_that("the movement prior is placed on the year through the steps", {

  # one season of a year, so the year through the steps is the season's movement
  steps <- list(seas = turning$data$move_step_dat$seas, len = turning$data$move_step_dat$len, Mrate = turning$rep$Mrate_step)
  ks <- which(steps$seas == 1) # the season's steps
  frac <- SPoRC:::ctmc_year_fractions(steps$Mrate[1, , , 2, ks, 3, 1], steps$len[ks])
  expect_equal(as.vector(frac), as.vector(turning$rep$Movement[1, , , 2, 1, 3, 1]), tolerance = 1e-10)

  # the prior adds the Dirichlet at those fractions to the movement likelihood (which also holds the preference penalty)
  prior <- expand.grid(pop = 1, region_from = 1:3, year = 1, seas = 1, age = 3, sex = 1)
  prior$alpha <- list(c(4, 2, 1), c(2, 4, 2), c(1, 2, 4))
  il <- steps_input("turning", extra = list(Use_Movement_Prior = 1, Movement_prior = prior))
  fit <- steps_report(il)
  want <- 0
  for(i in 1:3) want <- want - SPoRC:::ddirichlet(fit$rep$Movement[1, i, , 1, 1, 3, 1], prior$alpha[[i]], log = TRUE)
  expect_equal(fit$rep$Movement_nLL - turning$rep$Movement_nLL, want, tolerance = 1e-10)

  # and its gradient through the turning preferences matches a finite difference
  il$map$move_preference_pars <- factor(seq_along(il$par$move_preference_pars))
  obj <- quiet(fit_model(il$data, il$par, il$map, random = NULL, silent = TRUE, do_optim = FALSE))
  p0 <- obj$par
  k <- which(names(p0) == "move_preference_pars")[4]
  h <- 1e-3
  fd <- (obj$fn(replace(p0, k, p0[k] + h)) - obj$fn(replace(p0, k, p0[k] - h))) / (2 * h)
  expect_equal(as.vector(obj$gr(p0))[k], fd, tolerance = 1e-5)
})

test_that("the simulation's operating model reproduces a model whose seasons are split into steps", {
  run <- lockstep_om(steps_input("turning"))
  expect_false(is.null(run$sim_list$move_steps))
  diffs <- lockstep_diffs(run)
  diffs <- diffs[!is.na(diffs)]
  expect_true(length(diffs) > 8)
  expect_lt(max(diffs), 1e-8, label = names(diffs)[which.max(diffs)])

  # the same operating model on the season averages does not
  sim_list <- run$sim_list
  sim_list$move_steps <- NULL
  averaged <- quiet(Simulate_Pop_Static(sim_list))
  expect_gt(lockstep_rel(averaged$NAA[, , , , , , 1], run$rep$NAA), 1e-3)
})

test_that("steps of any length, here 15.2 days, reach the reference points, projections and simulation the same way", {
  uneven <- steps_report(steps_input("turning", steps = uneven_steps))
  expect_equal(nrow(uneven$data$move_step_dat), 24)
  rp <- steps_refpts(uneven)
  settled <- post_hoc(uneven, rp$f_ref_pt, 80)$proj_SSB[1, , 80]
  expect_equal(as.vector(settled), as.vector(rp$b_ref_pt), tolerance = 1e-6)
  expect_lt(max(abs(rp$b_ref_pt / steps_refpts(turning)$b_ref_pt - 1)), 0.05) # close to the months' answer

  run <- lockstep_om(steps_input("turning", steps = uneven_steps))
  diffs <- lockstep_diffs(run)
  diffs <- diffs[!is.na(diffs)]
  expect_lt(max(diffs), 1e-8, label = names(diffs)[which.max(diffs)])
})
