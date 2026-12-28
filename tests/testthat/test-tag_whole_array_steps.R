# Tag movement and the tag likelihood work on every cohort at once. Each is checked here against the same quantity
# worked out one cohort, age, sex and cell at a time.

library(testthat)

test_that("stacked cohorts are moved as each cohort, age and sex would be on its own", {

  # regions, ages, sexes and cohorts, with each taken down to one in turn (a dimension of one is dropped inside)
  dim_sets <- rbind(c(3, 4, 2, 5),
                    c(3, 1, 2, 5),
                    c(3, 4, 1, 5),
                    c(1, 4, 2, 5),
                    c(3, 4, 2, 1),
                    c(3, 1, 1, 1))
  set.seed(101)
  for(d in 1:nrow(dim_sets)) {

    n_regions <- dim_sets[d, 1]
    n_ages <- dim_sets[d, 2]
    n_sexes <- dim_sets[d, 3]
    n_cohorts <- dim_sets[d, 4]
    tag_stack <- array(runif(n_regions * n_ages * n_sexes * n_cohorts, 1, 50),
                       dim = c(n_regions, n_ages, n_sexes, n_cohorts))
    move_mat <- array(runif(n_regions * n_regions * n_ages * n_sexes),
                      dim = c(n_regions, n_regions, n_ages, n_sexes))

    moved_stack <- SPoRC:::move_tag_stack(tag_stack = tag_stack, move_mat = move_mat)
    expect_equal(dim(moved_stack), dim(tag_stack))
    for(k in 1:n_cohorts) {
      for(a in 1:n_ages) {
        for(s in 1:n_sexes) {
          by_hand <- as.vector(t(tag_stack[, a, s, k]) %*% matrix(move_mat[, , a, s], nrow = n_regions, ncol = n_regions))
          expect_equal(moved_stack[, a, s, k], by_hand, tolerance = 1e-14)
        } # end s loop
      } # end a loop
    } # end k loop

  } # end d loop

  # on a tape, the values and the derivatives. the moved tags are linear in the tags and in the movement fractions
  tag_stack <- array(runif(3 * 4 * 2 * 5, 1, 50), dim = c(3, 4, 2, 5))
  move_mat <- array(runif(3 * 3 * 4 * 2), dim = c(3, 3, 4, 2))
  tape <- RTMB::MakeTape(function(x) {
    as.vector(SPoRC:::move_tag_stack(tag_stack = tag_stack * x[1], move_mat = move_mat * x[2]))
  }, c(1.3, 0.7))
  jac <- tape$jacobian(c(1.3, 0.7))
  moved_both_scaled <- as.vector(SPoRC:::move_tag_stack(tag_stack = tag_stack * 1.3, move_mat = move_mat * 0.7))
  moved_fractions_scaled <- as.vector(SPoRC:::move_tag_stack(tag_stack = tag_stack, move_mat = move_mat * 0.7))
  moved_tags_scaled <- as.vector(SPoRC:::move_tag_stack(tag_stack = tag_stack * 1.3, move_mat = move_mat))
  expect_equal(tape(c(1.3, 0.7)), moved_both_scaled, tolerance = 1e-14)
  expect_equal(jac[, 1], moved_fractions_scaled, tolerance = 1e-12) # derivative in the scale on the tags
  expect_equal(jac[, 2], moved_tags_scaled, tolerance = 1e-12) # derivative in the scale on the fractions

})

# recaptures [liberty, season, cohort, pop, region, age, sex, fleet] and pools of unequal size
tag_pool_case <- function() {
  set.seed(102)
  recap_dim <- c(3, 2, 4, 3, 3, 6, 2, 2)
  list(recap_dim = recap_dim,
       pred = array(runif(prod(recap_dim), 0.01, 2), dim = recap_dim),
       obs = array(rpois(prod(recap_dim), 0.4), dim = recap_dim),
       pop_pool = list(c(1, 3), 2),
       age_pool = list(1:2, 3, 4:6),
       sex_pool = list(1, 2),
       release = rbind(c(1, 1, 1), c(2, 1, 2), c(3, 2, 1), c(1, 3, 2)), # region, year, season
       tagged = array(round(runif(4 * 3 * 6 * 2, 200, 400)), dim = c(4, 3, 6, 2)))
}

test_that("pooled recaptures are the sum over each pool's populations, ages and sexes", {

  case <- tag_pool_case()
  pooled <- SPoRC:::pool_conv_tag_recap(recap = case$pred,
                                        pop_pool = case$pop_pool,
                                        age_pool = case$age_pool,
                                        sex_pool = case$sex_pool)
  expect_equal(dim(pooled), c(3, 2, 4, 3, 2, 3, 2, 2)) # liberty, season, cohort, region, sex pool, age pool, pop pool, fleet

  for(f in 1:2) {
    for(p in 1:2) {
      for(a in 1:3) {
        for(s in 1:2) {
          for(r in 1:3) {
            pop_members <- case$pop_pool[[p]]
            age_members <- case$age_pool[[a]]
            sex_members <- case$sex_pool[[s]]
            by_hand <- sum(case$pred[2, 1, 3, pop_members, r, age_members, sex_members, f])
            expect_equal(pooled[2, 1, 3, r, s, a, p, f], by_hand, tolerance = 1e-14)
          } # end r loop
        } # end s loop
      } # end a loop
    } # end p loop
  } # end f loop

  # pooling keeps the total
  written_out <- SPoRC:::pool_conv_tag_recap(recap = case$obs,
                                             pop_pool = case$pop_pool,
                                             age_pool = case$age_pool,
                                             sex_pool = case$sex_pool)
  expect_equal(sum(written_out), sum(case$obs))

  # a pool written as all but some members, or as TRUE and FALSE, pools the same members as one written out
  all_but <- SPoRC:::pool_conv_tag_recap(recap = case$obs,
                                         pop_pool = list(-2, 2),
                                         age_pool = list(-(3:6), 3, -(1:3)),
                                         sex_pool = list(-2, -1))
  true_false <- SPoRC:::pool_conv_tag_recap(recap = case$obs,
                                            pop_pool = list(c(TRUE, FALSE, TRUE), c(FALSE, TRUE, FALSE)),
                                            age_pool = list(c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE),
                                                            c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE),
                                                            c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE)),
                                            sex_pool = list(c(TRUE, FALSE), c(FALSE, TRUE)))
  expect_identical(all_but, written_out)
  expect_identical(true_false, written_out)

  # asking for fewer pools takes the first ones, and a member that is not in the recaptures stops
  first_pools <- SPoRC:::pool_conv_tag_recap(recap = case$obs,
                                             pop_pool = case$pop_pool,
                                             age_pool = case$age_pool,
                                             sex_pool = case$sex_pool,
                                             n_pop_pool = 1,
                                             n_age_pool = 2,
                                             n_sex_pool = 1)
  expect_identical(first_pools, written_out[, , , , 1, 1:2, 1, , drop = FALSE])
  expect_error(SPoRC:::pool_conv_tag_recap(recap = case$obs,
                                           pop_pool = case$pop_pool,
                                           age_pool = list(1:7),
                                           sex_pool = case$sex_pool),
               "not in the recaptures")

})

# the Dirichlet-multinomial log density from its definition, with concentration theta * N * props, over every cell. a
# cell with a count of zero adds lgamma(alpha) - lgamma(alpha), which is nothing
dirmult_by_hand <- function(counts, props, N, theta) {
  alpha <- theta * N * props
  lgamma(N + 1) - sum(lgamma(counts + 1)) + lgamma(theta * N) - lgamma(N + theta * N) +
    sum(lgamma(counts + alpha) - lgamma(alpha))
}

# the multinomial log density with no coefficient (the package's form), from base R's dmultinom less its coefficient
multinom_no_coefficient <- function(counts, props) {
  dmultinom(x = counts, prob = props, log = TRUE) - (lgamma(sum(counts) + 1) - sum(lgamma(counts + 1)))
}

# the tag likelihood one event and one pooled cell at a time, from the densities above and base R's dpois and dnbinom
# on the counts as they are. cells in (f, p, a, s, r) order, added to a starting array
tag_nLL_by_cell <- function(case, like_type, use_fleet, ln_theta, start) {
  n_seas <- case$recap_dim[2]
  n_regions <- case$recap_dim[5]
  theta <- exp(ln_theta)
  nLL <- start
  for(tc in 1:nrow(case$release)) {
    for(ry in 1:min(3, 4 - case$release[tc, 2] + 1)) {
      for(rseas in 1:n_seas) {
        if(ry == 1 && rseas < case$release[tc, 3]) next
        if((ry - 1) * n_seas + (rseas - case$release[tc, 3] + 1) < 2) next # mixing period of two seasons
        pred_cells <- NULL
        obs_cells <- NULL
        for(f in which(use_fleet == 1)) {
          for(p in 1:length(case$pop_pool)) {
            for(a in 1:length(case$age_pool)) {
              for(s in 1:length(case$sex_pool)) {
                for(r in 1:n_regions) {

                  # the pooled cell, with no constant
                  pop_members <- case$pop_pool[[p]]
                  age_members <- case$age_pool[[a]]
                  sex_members <- case$sex_pool[[s]]
                  pred_cell <- sum(case$pred[ry, rseas, tc, pop_members, r, age_members, sex_members, f])
                  obs_cell <- sum(case$obs[ry, rseas, tc, pop_members, r, age_members, sex_members, f])
                  pred_cells <- c(pred_cells, pred_cell)
                  obs_cells <- c(obs_cells, obs_cell)

                  # poisson
                  if(like_type == 0) {
                    nLL[ry, rseas, tc, r, f] <- nLL[ry, rseas, tc, r, f] - dpois(x = obs_cell, lambda = pred_cell, log = TRUE)
                  }

                  # negative binomial
                  if(like_type == 1) {
                    nLL[ry, rseas, tc, r, f] <- nLL[ry, rseas, tc, r, f] - dnbinom(x = obs_cell, size = theta, mu = pred_cell, log = TRUE)
                  }

                } # end r loop
              } # end s loop
            } # end a loop
          } # end p loop
        } # end f loop

        # multinomial and Dirichlet-multinomial of the tags released, with a last cell for the tags not recaptured
        if(like_type %in% c(2, 4)) {
          n_released <- sum(case$tagged[tc, , , ])
          counts <- c(obs_cells, n_released - sum(obs_cells))
          props <- c(pred_cells / n_released, 1 - sum(pred_cells) / n_released)
          if(like_type == 2) nLL[ry, rseas, tc, 1, 1] <- -multinom_no_coefficient(counts = counts, props = props)
          if(like_type == 4) nLL[ry, rseas, tc, 1, 1] <- -dirmult_by_hand(counts = counts, props = props, N = n_released, theta = theta)
        }

        # multinomial and Dirichlet-multinomial of the tags recaptured, where an event with none adds nothing
        if(like_type %in% c(3, 5)) {
          nLL[ry, rseas, tc, 1, 1] <- 0
          if(sum(obs_cells) > 0) {
            props <- pred_cells / sum(pred_cells)
            if(like_type == 3) nLL[ry, rseas, tc, 1, 1] <- -multinom_no_coefficient(counts = obs_cells, props = props)
            if(like_type == 5) nLL[ry, rseas, tc, 1, 1] <- -dirmult_by_hand(counts = obs_cells, props = props, N = sum(obs_cells), theta = theta)
          }
        }

      } # end rseas loop
    } # end ry loop
  } # end tc loop
  return(nLL)
}

# the package's tag likelihood for a case, with the pools and the number of them that are fit. no constant is added
# unless one is given
tag_nLL_package <- function(case, like_type, use_fleet, ln_theta, start, zero_init, pop_pool, age_pool, sex_pool, n_pool, n_regions = 3,
                            constant = 0) {
  SPoRC:::get_conv_tag_likelihoods(n_conv_tag_cohorts = 4,
                                   conv_tag_release_indicator = case$release,
                                   conv_tag_max_liberty = 3,
                                   n_yrs = 4,
                                   n_seas = 2,
                                   conv_tag_mixing_period = 2,
                                   n_fish_fleets = 2,
                                   use_conv_fish_tagging = use_fleet,
                                   n_conv_tag_pop_pool = n_pool[1],
                                   n_regions = n_regions,
                                   n_conv_tag_age_pool = n_pool[2],
                                   n_conv_tag_sex_pool = n_pool[3],
                                   conv_tag_pop_pool = pop_pool,
                                   conv_tag_age_pool = age_pool,
                                   conv_tag_sex_pool = sex_pool,
                                   conv_fish_tag_like = like_type,
                                   conv_fish_tag_nLL = start,
                                   obs_conv_tag_fish_recap = case$obs,
                                   pred_conv_tag_fish_recap = case$pred,
                                   addtotag = constant,
                                   ln_conv_fish_tag_theta = ln_theta,
                                   conv_tagged_fish = case$tagged,
                                   zero_init = zero_init)
}

test_that("every tag likelihood matches its density taken one pooled cell at a time, with zeros fit as they are", {

  case <- tag_pool_case()
  ln_theta <- log(3)
  set.seed(104)
  start <- array(runif(3 * 2 * 4 * 3 * 2, 0.1, 1), dim = c(3, 2, 4, 3, 2)) # what the likelihood array holds going in
  for(use_fleet in list(c(1, 1), c(0, 1))) {
    for(like_type in 0:5) {
      for(zero_init in c(TRUE, FALSE)) {

        # the array is set to zero first, or the likelihood is added to what it holds
        start_used <- if(zero_init) start * 0 else start
        nLL <- tag_nLL_package(case = case,
                               like_type = like_type,
                               use_fleet = use_fleet,
                               ln_theta = ln_theta,
                               start = start,
                               zero_init = zero_init,
                               pop_pool = case$pop_pool,
                               age_pool = case$age_pool,
                               sex_pool = case$sex_pool,
                               n_pool = c(2, 3, 2))
        by_cell <- tag_nLL_by_cell(case = case, like_type = like_type, use_fleet = use_fleet, ln_theta = ln_theta, start = start_used)
        expect_equal(dim(nLL), dim(by_cell))
        expect_gt(sum(by_cell != start_used), 5) # several events are fit
        expect_equal(as.vector(nLL), as.vector(by_cell), tolerance = 1e-10)

      } # end zero_init loop
    } # end like_type loop
  } # end use_fleet loop

})

test_that("the tag likelihood reads a pool as an index and fits the number of pools and regions it is given", {

  case <- tag_pool_case()
  ln_theta <- log(3)
  start <- array(0, dim = c(3, 2, 4, 3, 2))
  for(like_type in 0:5) {

    written_out <- tag_nLL_package(case = case,
                                   like_type = like_type,
                                   use_fleet = c(1, 1),
                                   ln_theta = ln_theta,
                                   start = start,
                                   zero_init = TRUE,
                                   pop_pool = case$pop_pool,
                                   age_pool = case$age_pool,
                                   sex_pool = case$sex_pool,
                                   n_pool = c(2, 3, 2))

    # pools written as all but some members, and as TRUE and FALSE
    all_but <- tag_nLL_package(case = case,
                               like_type = like_type,
                               use_fleet = c(1, 1),
                               ln_theta = ln_theta,
                               start = start,
                               zero_init = TRUE,
                               pop_pool = list(-2, 2),
                               age_pool = list(-(3:6), 3, -(1:3)),
                               sex_pool = list(-2, -1),
                               n_pool = c(2, 3, 2))
    true_false <- tag_nLL_package(case = case,
                                  like_type = like_type,
                                  use_fleet = c(1, 1),
                                  ln_theta = ln_theta,
                                  start = start,
                                  zero_init = TRUE,
                                  pop_pool = list(c(TRUE, FALSE, TRUE), c(FALSE, TRUE, FALSE)),
                                  age_pool = list(c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE),
                                                  c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE),
                                                  c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE)),
                                  sex_pool = list(c(TRUE, FALSE), c(FALSE, TRUE)),
                                  n_pool = c(2, 3, 2))
    expect_gt(sum(written_out != 0), 5) # several events are fit
    expect_identical(as.vector(all_but), as.vector(written_out))
    expect_identical(as.vector(true_false), as.vector(written_out))

    # fewer pools than the lists hold fits the first ones, as if the lists stopped there
    first_pools <- tag_nLL_package(case = case,
                                   like_type = like_type,
                                   use_fleet = c(1, 1),
                                   ln_theta = ln_theta,
                                   start = start,
                                   zero_init = TRUE,
                                   pop_pool = case$pop_pool,
                                   age_pool = case$age_pool,
                                   sex_pool = case$sex_pool,
                                   n_pool = c(1, 2, 1))
    lists_cut <- tag_nLL_package(case = case,
                                 like_type = like_type,
                                 use_fleet = c(1, 1),
                                 ln_theta = ln_theta,
                                 start = start,
                                 zero_init = TRUE,
                                 pop_pool = case$pop_pool[1],
                                 age_pool = case$age_pool[1:2],
                                 sex_pool = case$sex_pool[1],
                                 n_pool = c(1, 2, 1))
    expect_identical(as.vector(first_pools), as.vector(lists_cut))
    expect_false(isTRUE(all.equal(as.vector(first_pools), as.vector(written_out))))

    # fewer regions than the recaptures hold fits the first ones, as if the recaptures stopped there
    case_two_regions <- case
    case_two_regions$obs <- case$obs[, , , , 1:2, , , , drop = FALSE]
    case_two_regions$pred <- case$pred[, , , , 1:2, , , , drop = FALSE]
    first_regions <- tag_nLL_package(case = case,
                                     like_type = like_type,
                                     use_fleet = c(1, 1),
                                     ln_theta = ln_theta,
                                     start = start,
                                     zero_init = TRUE,
                                     pop_pool = case$pop_pool,
                                     age_pool = case$age_pool,
                                     sex_pool = case$sex_pool,
                                     n_pool = c(2, 3, 2),
                                     n_regions = 2)
    recaptures_cut <- tag_nLL_package(case = case_two_regions,
                                      like_type = like_type,
                                      use_fleet = c(1, 1),
                                      ln_theta = ln_theta,
                                      start = start[, , , 1:2, , drop = FALSE],
                                      zero_init = TRUE,
                                      pop_pool = case$pop_pool,
                                      age_pool = case$age_pool,
                                      sex_pool = case$sex_pool,
                                      n_pool = c(2, 3, 2),
                                      n_regions = 2)
    expect_identical(as.vector(first_regions[, , , 1:2, ]), as.vector(recaptures_cut))
    expect_true(all(first_regions[, , , 3, ] == 0))
    expect_false(isTRUE(all.equal(as.vector(first_regions), as.vector(written_out))))

  } # end like_type loop

})

# release events with no tagged fish at ages 1 and 2, so every cell at those ages is empty. the second to last cohort
# has no tags released, and the last cohort has no recaptures at all
tag_empty_case <- function() {
  set.seed(106)
  n_cohorts <- 6
  recap_dim <- c(2, 1, n_cohorts, 1, 2, 5, 1, 1) # liberty, season, cohort, pop, region, age, sex, fleet
  tagged <- array(0, dim = c(n_cohorts, 1, 5, 1)) # cohort, pop, age, sex
  tagged[, , 3:5, ] <- round(runif(n_cohorts * 3, 100, 300))
  pred <- array(0, dim = recap_dim)
  pred[, , , , , 3:5, , ] <- runif(2 * n_cohorts * 2 * 3, 0.5, 6)
  obs <- array(0, dim = recap_dim)
  obs[, , , , , 3:5, , ] <- rpois(2 * n_cohorts * 2 * 3, 3)
  tagged[n_cohorts - 1, , , ] <- 0 # no tags released, so none predicted and none recaptured
  pred[, , n_cohorts - 1, , , , , ] <- 0
  obs[, , n_cohorts - 1, , , , , ] <- 0
  obs[, , n_cohorts, , , , , ] <- 0 # no recaptures of the last cohort
  list(recap_dim = recap_dim,
       tagged = tagged,
       pred = pred,
       obs = obs,
       n_cohorts = n_cohorts,
       release = cbind(rep(1, n_cohorts), rep(1, n_cohorts), rep(1, n_cohorts))) # region, year, season
}

# the package's tag likelihood for the case, with every age in the data or only some of them. no constant is added
# unless one is given, and each age kept is a pool of its own unless the pools are given
tag_empty_nLL <- function(case, like_type, ln_theta, ages_kept, pred = case$pred, constant = 0,
                          age_pool = as.list(seq_along(ages_kept))) {
  SPoRC:::get_conv_tag_likelihoods(n_conv_tag_cohorts = case$n_cohorts,
                                   conv_tag_release_indicator = case$release,
                                   conv_tag_max_liberty = 2,
                                   n_yrs = 2,
                                   n_seas = 1,
                                   conv_tag_mixing_period = 1,
                                   n_fish_fleets = 1,
                                   use_conv_fish_tagging = 1,
                                   n_conv_tag_pop_pool = 1,
                                   n_regions = 2,
                                   n_conv_tag_age_pool = length(age_pool),
                                   n_conv_tag_sex_pool = 1,
                                   conv_tag_pop_pool = list(1),
                                   conv_tag_age_pool = age_pool,
                                   conv_tag_sex_pool = list(1),
                                   conv_fish_tag_like = like_type,
                                   conv_fish_tag_nLL = array(0, dim = c(2, 1, case$n_cohorts, 2, 1)),
                                   obs_conv_tag_fish_recap = case$obs[, , , , , ages_kept, , , drop = FALSE],
                                   pred_conv_tag_fish_recap = pred[, , , , , ages_kept, , , drop = FALSE],
                                   addtotag = constant,
                                   ln_conv_fish_tag_theta = ln_theta,
                                   conv_tagged_fish = case$tagged[, , ages_kept, , drop = FALSE],
                                   zero_init = TRUE)
}

test_that("cells with no tagged fish, cohorts with no tags released and events with no recaptures add nothing to a tag likelihood", {

  case <- tag_empty_case()
  for(like_type in 0:5) {
    for(theta in c(0.3, 3, 40)) {
      if(like_type %in% c(0, 2, 3) && theta != 3) next # these three have no theta

      # ages 1 and 2 have no tagged fish, so the likelihood is the same with those ages in the data or left out
      ages_in <- tag_empty_nLL(case = case, like_type = like_type, ln_theta = log(theta), ages_kept = 1:5)
      ages_out <- tag_empty_nLL(case = case, like_type = like_type, ln_theta = log(theta), ages_kept = 3:5)
      expect_true(all(is.finite(ages_in)))
      expect_gt(sum(ages_in != 0), 5) # several events are fit
      expect_equal(as.vector(ages_in), as.vector(ages_out), tolerance = 1e-12)

      # each event against its density on the counts as they are, over ages 3 to 5. the Poisson and negative binomial
      # have a value for each region, and the other four have one for the event, kept in the first region
      for(tc in 1:case$n_cohorts) {
        for(ry in 1:2) {
          counts <- case$obs[ry, 1, tc, 1, , 3:5, 1, 1] # region by age
          preds <- case$pred[ry, 1, tc, 1, , 3:5, 1, 1]
          n_released <- sum(case$tagged[tc, , , ])
          by_hand <- c(0, 0)
          for(r in 1:2) {
            if(like_type == 0) by_hand[r] <- -sum(dpois(x = counts[r, ], lambda = preds[r, ], log = TRUE))
            if(like_type == 1) by_hand[r] <- -sum(dnbinom(x = counts[r, ], size = theta, mu = preds[r, ], log = TRUE))
          } # end r loop
          if(like_type == 2 && n_released > 0) {
            by_hand[1] <- -multinom_no_coefficient(counts = c(as.vector(counts), n_released - sum(counts)),
                                                   props = c(as.vector(preds) / n_released, 1 - sum(preds) / n_released))
          }
          if(like_type == 3 && sum(counts) > 0) {
            by_hand[1] <- -multinom_no_coefficient(counts = as.vector(counts), props = as.vector(preds) / sum(preds))
          }
          if(like_type == 4 && n_released > 0) {
            by_hand[1] <- -dirmult_by_hand(counts = c(as.vector(counts), n_released - sum(counts)),
                                           props = c(as.vector(preds) / n_released, 1 - sum(preds) / n_released),
                                           N = n_released,
                                           theta = theta)
          }
          if(like_type == 5 && sum(counts) > 0) {
            by_hand[1] <- -dirmult_by_hand(counts = as.vector(counts),
                                           props = as.vector(preds) / sum(preds),
                                           N = sum(counts),
                                           theta = theta)
          }
          expect_equal(as.vector(ages_in[ry, 1, tc, , 1]), by_hand, tolerance = 1e-10)
        } # end ry loop
      } # end tc loop

    } # end theta loop

    # the cohort with no tags released adds nothing. the cohort with no recaptures adds nothing when the recaptures are
    # what is conditioned on, and otherwise costs what its zeros cost
    nLL <- tag_empty_nLL(case = case, like_type = like_type, ln_theta = log(3), ages_kept = 1:5)
    expect_identical(as.vector(nLL[, 1, case$n_cohorts - 1, , 1]), rep(0, 4))
    if(like_type %in% c(3, 5)) expect_identical(as.vector(nLL[, 1, case$n_cohorts, , 1]), rep(0, 4))
    if(!like_type %in% c(3, 5)) expect_true(all(nLL[, 1, case$n_cohorts, 1, 1] > 0))
    expect_true(all(nLL[, 1, 1:(case$n_cohorts - 2), 1, 1] > 0))

  } # end like_type loop

  # on a tape, the same value, and derivatives that match a central difference. the cells predicted as zero stay zero
  # on the tape, where taking a log of them would give a derivative that is not a number
  region_one <- array(0, dim = case$recap_dim)
  region_one[, , , , 1, , , ] <- 1
  x_start <- c(0.1, log(3)) # a shift of the recaptures toward region 1, and ln theta
  step <- 1e-5
  for(like_type in 0:5) {
    nLL_at <- function(x) {
      sum(tag_empty_nLL(case = case,
                        like_type = like_type,
                        ln_theta = x[2],
                        ages_kept = 1:5,
                        pred = case$pred * exp(x[1] * region_one)))
    }
    tape <- RTMB::MakeTape(nLL_at, x_start)
    jac <- as.vector(tape$jacobian(x_start))
    expect_true(all(is.finite(jac)))
    expect_equal(tape(x_start), nLL_at(x_start), tolerance = 1e-12)
    expect_equal(jac[1], (nLL_at(x_start + c(step, 0)) - nLL_at(x_start - c(step, 0))) / (2 * step), tolerance = 1e-6)
    expect_equal(jac[2], (nLL_at(x_start + c(0, step)) - nLL_at(x_start - c(0, step))) / (2 * step), tolerance = 1e-6)
  } # end like_type loop

})

test_that("a count of zero where recaptures were expected costs what each density says", {

  # one cohort of 100 tags at ages 3 to 5 in region 1, with 6, 4 and 0 recaptures in its first year
  recap_dim <- c(2, 1, 1, 1, 2, 5, 1, 1) # liberty, season, cohort, pop, region, age, sex, fleet
  case <- list(recap_dim = recap_dim,
               tagged = array(c(0, 0, 40, 40, 20), dim = c(1, 1, 5, 1)), # cohort, pop, age, sex
               pred = array(0, dim = recap_dim),
               obs = array(0, dim = recap_dim),
               n_cohorts = 1,
               release = cbind(1, 1, 1)) # region, year, season
  case$obs[1, 1, 1, 1, 1, 3:5, 1, 1] <- c(6, 4, 0)
  pred_none <- case$pred # no recaptures expected at age 5
  pred_none[1, 1, 1, 1, 1, 3:5, 1, 1] <- c(6, 4, 0)
  pred_two_of_ten <- case$pred # two of the ten recaptures expected at age 5
  pred_two_of_ten[1, 1, 1, 1, 1, 3:5, 1, 1] <- c(5, 3, 2)
  pred_two_more <- case$pred # two more recaptures expected at age 5
  pred_two_more[1, 1, 1, 1, 1, 3:5, 1, 1] <- c(6, 4, 2)

  # Poisson. two recaptures expected and none seen adds the two expected
  none <- tag_empty_nLL(case = case, like_type = 0, ln_theta = 0, ages_kept = 1:5, pred = pred_none)[1, 1, 1, 1, 1]
  two <- tag_empty_nLL(case = case, like_type = 0, ln_theta = 0, ages_kept = 1:5, pred = pred_two_more)[1, 1, 1, 1, 1]
  expect_equal(none, -sum(dpois(x = c(6, 4), lambda = c(6, 4), log = TRUE)), tolerance = 1e-12)
  expect_equal(two - none, 2, tolerance = 1e-12)

  # negative binomial with a theta of one, where the same zero adds theta * log(1 + 2 / theta)
  none <- tag_empty_nLL(case = case, like_type = 1, ln_theta = 0, ages_kept = 1:5, pred = pred_none)[1, 1, 1, 1, 1]
  two <- tag_empty_nLL(case = case, like_type = 1, ln_theta = 0, ages_kept = 1:5, pred = pred_two_more)[1, 1, 1, 1, 1]
  expect_equal(none, -sum(dnbinom(x = c(6, 4), size = 1, mu = c(6, 4), log = TRUE)), tolerance = 1e-12)
  expect_equal(two - none, log(3), tolerance = 1e-12)

  # multinomial of the tags released. two more expected takes the tags not recaptured from 0.90 to 0.88 of the release
  none <- tag_empty_nLL(case = case, like_type = 2, ln_theta = 0, ages_kept = 1:5, pred = pred_none)[1, 1, 1, 1, 1]
  two <- tag_empty_nLL(case = case, like_type = 2, ln_theta = 0, ages_kept = 1:5, pred = pred_two_more)[1, 1, 1, 1, 1]
  expect_equal(none, -1 * (6 * log(0.06) + 4 * log(0.04) + 90 * log(0.90)), tolerance = 1e-12)
  expect_equal(two - none, -90 * log(0.88 / 0.90), tolerance = 1e-10)

  # multinomial of the tags recaptured. two of the ten expected at age 5 lowers the proportions at ages 3 and 4
  none <- tag_empty_nLL(case = case, like_type = 3, ln_theta = 0, ages_kept = 1:5, pred = pred_none)[1, 1, 1, 1, 1]
  two <- tag_empty_nLL(case = case, like_type = 3, ln_theta = 0, ages_kept = 1:5, pred = pred_two_of_ten)[1, 1, 1, 1, 1]
  expect_equal(none, -1 * (6 * log(0.6) + 4 * log(0.4)), tolerance = 1e-12)
  expect_equal(two - none, -6 * log(0.5 / 0.6) - 4 * log(0.3 / 0.4), tolerance = 1e-10)

  # Dirichlet-multinomial of the tags recaptured. the zero at age 5 costs through the smaller proportions at ages 3 and 4
  none <- tag_empty_nLL(case = case, like_type = 5, ln_theta = 0, ages_kept = 1:5, pred = pred_none)[1, 1, 1, 1, 1]
  two <- tag_empty_nLL(case = case, like_type = 5, ln_theta = 0, ages_kept = 1:5, pred = pred_two_of_ten)[1, 1, 1, 1, 1]
  expect_equal(none, -dirmult_by_hand(counts = c(6, 4), props = c(0.6, 0.4), N = 10, theta = 1), tolerance = 1e-10)
  expect_equal(two, -dirmult_by_hand(counts = c(6, 4, 0), props = c(0.5, 0.3, 0.2), N = 10, theta = 1), tolerance = 1e-10)
  expect_gt(two - none, 1.6)

  # Dirichlet-multinomial of the tags released, where the last cell is the tags not recaptured
  none <- tag_empty_nLL(case = case, like_type = 4, ln_theta = 0, ages_kept = 1:5, pred = pred_none)[1, 1, 1, 1, 1]
  two <- tag_empty_nLL(case = case, like_type = 4, ln_theta = 0, ages_kept = 1:5, pred = pred_two_more)[1, 1, 1, 1, 1]
  expect_equal(none, -dirmult_by_hand(counts = c(6, 4, 90), props = c(0.06, 0.04, 0.9), N = 100, theta = 1), tolerance = 1e-10)
  expect_equal(two,
               -dirmult_by_hand(counts = c(6, 4, 0, 90), props = c(0.06, 0.04, 0.02, 0.88), N = 100, theta = 1),
               tolerance = 1e-10)
  expect_gt(two - none, 1.3)

})

test_that("the tag constant goes on the predicted recaptures, and on the observed recaptures and tags released where there are any", {

  # one cohort of 100 tags at ages 3 to 5 in region 1, with 6, 4 and 0 recaptures in its first year where 6, 4 and 2
  # are predicted. a constant of 0.5 gives recaptures of 6.5, 4.5 and 0 against 6.5, 4.5 and 2.5, of 101.5 tags
  recap_dim <- c(2, 1, 1, 1, 2, 5, 1, 1) # liberty, season, cohort, pop, region, age, sex, fleet
  case <- list(recap_dim = recap_dim,
               tagged = array(c(0, 0, 40, 40, 20), dim = c(1, 1, 5, 1)), # cohort, pop, age, sex
               pred = array(0, dim = recap_dim),
               obs = array(0, dim = recap_dim),
               n_cohorts = 1,
               release = cbind(1, 1, 1)) # region, year, season
  case$obs[1, 1, 1, 1, 1, 3:5, 1, 1] <- c(6, 4, 0)
  case$pred[1, 1, 1, 1, 1, 3:5, 1, 1] <- c(6, 4, 2)

  # Poisson. the count of zero stays zero and adds its 2.5 predicted
  poisson <- tag_empty_nLL(case = case, like_type = 0, ln_theta = 0, ages_kept = 1:5, constant = 0.5)
  expect_equal(poisson[1, 1, 1, 1, 1],
               2.5 - (6.5 * log(6.5) - 6.5 - lgamma(7.5)) - (4.5 * log(4.5) - 4.5 - lgamma(5.5)),
               tolerance = 1e-12)

  # multinomial of the tags recaptured, 11 of them, with proportions over the 13.5 predicted
  recaptured <- tag_empty_nLL(case = case, like_type = 3, ln_theta = 0, ages_kept = 1:5, constant = 0.5)
  expect_equal(recaptured[1, 1, 1, 1, 1], -1 * (6.5 * log(6.5 / 13.5) + 4.5 * log(4.5 / 13.5)), tolerance = 1e-12)

  # multinomial of the tags released, where 90.5 of the 101.5 were not recaptured and 88 were predicted not to be
  released <- tag_empty_nLL(case = case, like_type = 2, ln_theta = 0, ages_kept = 1:5, constant = 0.5)
  expect_equal(released[1, 1, 1, 1, 1],
               -1 * (6.5 * log(6.5 / 101.5) + 4.5 * log(4.5 / 101.5) + 90.5 * log(88 / 101.5)),
               tolerance = 1e-12)

  # in general, the likelihood with a constant is the likelihood with none of the same data with the constant added by
  # hand. the case has a count of zero where recaptures are predicted and two recaptures at an age that was not tagged
  case <- tag_empty_case()
  case$obs[1, 1, 1, 1, 1, 4, 1, 1] <- 0
  case$obs[2, 1, 3, 1, 2, 1, 1, 1] <- 2
  for(constant in c(1e-10, 0.001)) {
    by_hand <- case
    by_hand$obs <- case$obs + (case$obs > 0) * constant
    by_hand$pred <- case$pred + (case$obs > 0 | case$pred != 0) * constant
    by_hand$tagged <- case$tagged + (case$tagged > 0) * constant
    for(like_type in 0:5) {
      with_constant <- tag_empty_nLL(case = case, like_type = like_type, ln_theta = log(3), ages_kept = 1:5, constant = constant)
      added_by_hand <- tag_empty_nLL(case = by_hand, like_type = like_type, ln_theta = log(3), ages_kept = 1:5)
      expect_true(all(is.finite(with_constant)))
      expect_gt(sum(with_constant != 0), 5) # several events are fit
      expect_equal(as.vector(with_constant), as.vector(added_by_hand), tolerance = 1e-12)
    } # end like_type loop
  } # end constant loop

  # the same with pools of several populations, ages and sexes, where each cell pooled that takes the constant adds it
  case <- tag_pool_case()
  start <- array(0, dim = c(3, 2, 4, 3, 2))
  for(constant in c(1e-10, 0.001)) {
    by_hand <- case
    by_hand$obs <- case$obs + (case$obs > 0) * constant
    by_hand$pred <- case$pred + (case$obs > 0 | case$pred != 0) * constant
    by_hand$tagged <- case$tagged + (case$tagged > 0) * constant
    for(like_type in 0:5) {
      with_constant <- tag_nLL_package(case = case,
                                       like_type = like_type,
                                       use_fleet = c(1, 1),
                                       ln_theta = log(3),
                                       start = start,
                                       zero_init = TRUE,
                                       pop_pool = case$pop_pool,
                                       age_pool = case$age_pool,
                                       sex_pool = case$sex_pool,
                                       n_pool = c(2, 3, 2),
                                       constant = constant)
      added_by_hand <- tag_nLL_package(case = by_hand,
                                       like_type = like_type,
                                       use_fleet = c(1, 1),
                                       ln_theta = log(3),
                                       start = start,
                                       zero_init = TRUE,
                                       pop_pool = case$pop_pool,
                                       age_pool = case$age_pool,
                                       sex_pool = case$sex_pool,
                                       n_pool = c(2, 3, 2))
      expect_equal(as.vector(with_constant), as.vector(added_by_hand), tolerance = 1e-12)
    } # end like_type loop
  } # end constant loop

})

test_that("ages with no tagged fish add nothing to a tag likelihood, with or without the constant", {

  case <- tag_empty_case()
  for(constant in c(0, 1e-10, 0.001)) {
    for(like_type in 0:5) {

      # ages 1 and 2 have no tagged fish. the likelihood is the same to the last digit with them in the data or taken out
      ages_in <- tag_empty_nLL(case = case, like_type = like_type, ln_theta = log(3), ages_kept = 1:5, constant = constant)
      ages_out <- tag_empty_nLL(case = case, like_type = like_type, ln_theta = log(3), ages_kept = 3:5, constant = constant)
      expect_gt(sum(ages_in != 0), 5) # several events are fit
      expect_identical(as.vector(ages_in), as.vector(ages_out))

      # the same when those ages are pooled with age 3, which has tagged fish
      pooled_in <- tag_empty_nLL(case = case, like_type = like_type, ln_theta = log(3), ages_kept = 1:5, constant = constant,
                                 age_pool = list(1:3, 4:5))
      pooled_out <- tag_empty_nLL(case = case, like_type = like_type, ln_theta = log(3), ages_kept = 3:5, constant = constant,
                                  age_pool = list(1, 2:3))
      expect_gt(sum(pooled_in != 0), 5)
      expect_identical(as.vector(pooled_in), as.vector(pooled_out))

    } # end like_type loop
  } # end constant loop

})

test_that("a recapture where the model predicts none is fit through the constant", {

  # one recapture at age 1, which no release has, so the predicted recaptures there are zero
  case <- tag_empty_case()
  case_recapture <- case
  case_recapture$obs[2, 1, 3, 1, 2, 1, 1, 1] <- 1
  for(like_type in 0:5) {
    nLL_clean <- tag_empty_nLL(case = case, like_type = like_type, ln_theta = log(3), ages_kept = 1:5, constant = 1e-10)
    nLL_recapture <- tag_empty_nLL(case = case_recapture, like_type = like_type, ln_theta = log(3), ages_kept = 1:5, constant = 1e-10)
    expect_true(all(is.finite(nLL_recapture)))
    expect_gt(sum(nLL_recapture) - sum(nLL_clean), 15) # a large cost that no parameter moves

    # under the Poisson the fish costs the log of the constant, about 23
    if(like_type == 0) expect_equal(sum(nLL_recapture) - sum(nLL_clean), -log(1e-10), tolerance = 1e-8)
  } # end like_type loop

  # on a tape as well, with derivatives that are numbers
  tape <- RTMB::MakeTape(function(x) {
    sum(tag_empty_nLL(case = case_recapture, like_type = 2, ln_theta = x[2], ages_kept = 1:5, pred = case$pred * exp(x[1]), constant = 1e-10))
  }, c(0.1, log(3)))
  expect_true(all(is.finite(tape$jacobian(c(0.1, log(3))))))

})

test_that("with no constant, a recapture where the model predicts none stops and names the tag cohort", {

  # one recapture at age 1, which no release has, so the predicted recaptures there are zero
  case <- tag_empty_case()
  case$obs[2, 1, 3, 1, 2, 1, 1, 1] <- 1
  for(like_type in 0:5) {
    expect_error(tag_empty_nLL(case = case, like_type = like_type, ln_theta = log(3), ages_kept = 1:5),
                 "Tag cohort 3 has a recapture in year at liberty 2, season 1, where the predicted recaptures are zero")
  } # end like_type loop

  # on a tape as well
  expect_error(RTMB::MakeTape(function(x) {
    sum(tag_empty_nLL(case = case, like_type = 2, ln_theta = x[2], ages_kept = 1:5, pred = case$pred * exp(x[1])))
  }, c(0.1, log(3))),
  "Tag cohort 3 has a recapture")

  # recaptures in an event that is not fit are not looked at. here cohort 1's first season, inside the mixing period
  case <- tag_pool_case()
  case$pred[1, 1, 1, , , , , ] <- 0
  expect_gt(sum(case$obs[1, 1, 1, , , , , ]), 0)
  start <- array(0, dim = c(3, 2, 4, 3, 2))
  for(like_type in 0:5) {
    mixing_period <- tag_nLL_package(case = case,
                                     like_type = like_type,
                                     use_fleet = c(1, 1),
                                     ln_theta = log(3),
                                     start = start,
                                     zero_init = TRUE,
                                     pop_pool = case$pop_pool,
                                     age_pool = case$age_pool,
                                     sex_pool = case$sex_pool,
                                     n_pool = c(2, 3, 2))
    expect_true(all(is.finite(mixing_period)))
  } # end like_type loop

  # neither are recaptures in a fleet with no tagging data
  case <- tag_pool_case()
  case$pred[, , , , , , , 1] <- 0 # nothing predicted in fleet 1, which has recaptures
  for(like_type in 0:5) {
    fleet_two_only <- tag_nLL_package(case = case,
                                      like_type = like_type,
                                      use_fleet = c(0, 1),
                                      ln_theta = log(3),
                                      start = start,
                                      zero_init = TRUE,
                                      pop_pool = case$pop_pool,
                                      age_pool = case$age_pool,
                                      sex_pool = case$sex_pool,
                                      n_pool = c(2, 3, 2))
    expect_true(all(is.finite(fleet_two_only)))
    expect_error(tag_nLL_package(case = case,
                                 like_type = like_type,
                                 use_fleet = c(1, 1),
                                 ln_theta = log(3),
                                 start = start,
                                 zero_init = TRUE,
                                 pop_pool = case$pop_pool,
                                 age_pool = case$age_pool,
                                 sex_pool = case$sex_pool,
                                 n_pool = c(2, 3, 2)),
                 "where the predicted recaptures are zero")
  } # end like_type loop

})

test_that("a predicted recapture that is not a number gives a tag likelihood that is not a number, and does not stop", {

  # an optimizer can step to where a prediction is not a number, and has to be able to step back from there
  case <- tag_empty_case()
  pred_not_number <- case$pred
  pred_not_number[1, 1, 1, 1, 1, 4, 1, 1] <- NaN
  pred_not_number[2, 1, 2, 1, 2, 1, 1, 1] <- NaN # an age with no tagged fish
  for(constant in c(0, 1e-10)) {
    for(like_type in 0:5) {
      nLL <- tag_empty_nLL(case = case, like_type = like_type, ln_theta = log(3), ages_kept = 1:5, pred = pred_not_number, constant = constant)
      expect_true(anyNA(nLL[1, 1, 1, , 1]))
      expect_true(anyNA(nLL[2, 1, 2, , 1]))
      expect_true(all(is.finite(nLL[, 1, 3:case$n_cohorts, , 1]))) # the other cohorts are fit as before
    } # end like_type loop
  } # end constant loop

})

# the recaptures of the case packed for one-step-ahead residuals, with every age in the data or only some of them
tag_empty_packed <- function(case, like_type, constant, ages_kept = 1:5, pred = case$pred, return_labels = FALSE) {
  family <- "comp"
  if(like_type <= 1) family <- "count"
  SPoRC:::pack_tag_osa(family = family,
                       like_type = like_type,
                       obs_recap = case$obs[, , , , , ages_kept, , , drop = FALSE],
                       pred_recap = pred[, , , , , ages_kept, , , drop = FALSE],
                       tagged_fish = case$tagged[, , ages_kept, , drop = FALSE],
                       conv_tag_release_indicator = case$release,
                       conv_tag_max_liberty = 2,
                       n_conv_tag_cohorts = case$n_cohorts,
                       n_yrs = 2,
                       n_seas = 1,
                       n_regions = 2,
                       n_fish_fleets = 1,
                       n_pop_pool = 1,
                       n_age_pool = length(ages_kept),
                       n_sex_pool = 1,
                       pop_pool = list(1),
                       age_pool = as.list(seq_along(ages_kept)),
                       sex_pool = list(1),
                       use_fish_tagging = 1,
                       conv_tag_mixing_period = 1,
                       addtotag = constant,
                       return_labels = return_labels)
}

# the tag likelihood of the case as the residuals read it
tag_empty_residual_nLL <- function(case, like_type, constant, tracked, pred = case$pred, ln_theta = log(3), ages_kept = 1:5) {
  family <- "comp"
  if(like_type <= 1) family <- "count"
  SPoRC:::eval_tag_osa(nLL_arr = array(0, dim = c(2, 1, case$n_cohorts, 2, 1)),
                       tracked = tracked,
                       family = family,
                       like_type = like_type,
                       pred_recap = pred[, , , , , ages_kept, , , drop = FALSE],
                       obs_recap = case$obs[, , , , , ages_kept, , , drop = FALSE],
                       tagged_fish = case$tagged[, , ages_kept, , drop = FALSE],
                       conv_tag_release_indicator = case$release,
                       conv_tag_max_liberty = 2,
                       n_conv_tag_cohorts = case$n_cohorts,
                       n_yrs = 2,
                       n_seas = 1,
                       n_regions = 2,
                       n_fish_fleets = 1,
                       n_pop_pool = 1,
                       n_age_pool = length(ages_kept),
                       n_sex_pool = 1,
                       pop_pool = list(1),
                       age_pool = as.list(seq_along(ages_kept)),
                       sex_pool = list(1),
                       use_fish_tagging = 1,
                       conv_tag_mixing_period = 1,
                       addtotag = constant,
                       ln_theta = ln_theta,
                       zero_init = TRUE)
}

# the pooled case packed for one-step-ahead residuals, and its tag likelihood as the residuals read it. fleet 1 has
# recaptures and no tagging data
tag_pool_packed <- function(case, like_type, constant) {
  family <- "comp"
  if(like_type <= 1) family <- "count"
  SPoRC:::pack_tag_osa(family = family,
                       like_type = like_type,
                       obs_recap = case$obs,
                       pred_recap = case$pred,
                       tagged_fish = case$tagged,
                       conv_tag_release_indicator = case$release,
                       conv_tag_max_liberty = 3,
                       n_conv_tag_cohorts = 4,
                       n_yrs = 4,
                       n_seas = 2,
                       n_regions = 3,
                       n_fish_fleets = 2,
                       n_pop_pool = 2,
                       n_age_pool = 3,
                       n_sex_pool = 2,
                       pop_pool = case$pop_pool,
                       age_pool = case$age_pool,
                       sex_pool = case$sex_pool,
                       use_fish_tagging = c(0, 1),
                       conv_tag_mixing_period = 2,
                       addtotag = constant)
}
tag_pool_residual_nLL <- function(case, like_type, constant, tracked, ln_theta) {
  family <- "comp"
  if(like_type <= 1) family <- "count"
  SPoRC:::eval_tag_osa(nLL_arr = array(0, dim = c(3, 2, 4, 3, 2)),
                       tracked = tracked,
                       family = family,
                       like_type = like_type,
                       pred_recap = case$pred,
                       obs_recap = case$obs,
                       tagged_fish = case$tagged,
                       conv_tag_release_indicator = case$release,
                       conv_tag_max_liberty = 3,
                       n_conv_tag_cohorts = 4,
                       n_yrs = 4,
                       n_seas = 2,
                       n_regions = 3,
                       n_fish_fleets = 2,
                       n_pop_pool = 2,
                       n_age_pool = 3,
                       n_sex_pool = 2,
                       pop_pool = case$pop_pool,
                       age_pool = case$age_pool,
                       sex_pool = case$sex_pool,
                       use_fish_tagging = c(0, 1),
                       conv_tag_mixing_period = 2,
                       addtotag = constant,
                       ln_theta = ln_theta,
                       zero_init = TRUE)
}

test_that("the tag residual functions run with addtotag at zero and follow the fitted likelihood", {

  # the cells predicted as zero come first in each event (ages 1 and 2), or last with the ages turned around
  case_first <- tag_empty_case()
  case_last <- case_first
  case_last$tagged <- case_first$tagged[, , 5:1, , drop = FALSE]
  case_last$pred <- case_first$pred[, , , , , 5:1, , , drop = FALSE]
  case_last$obs <- case_first$obs[, , , , , 5:1, , , drop = FALSE]
  cases <- list(case_first, case_last)

  for(case_idx in seq_along(cases)) {
    case <- cases[[case_idx]]
    for(like_type in 0:5) {

      # the same counts are packed with or without the constant
      packed_zero <- tag_empty_packed(case = case, like_type = like_type, constant = 0)
      packed_default <- tag_empty_packed(case = case, like_type = like_type, constant = 1e-10)
      expect_true(all(is.finite(packed_zero$vec)))
      expect_identical(packed_zero$vec, packed_default$vec)

      # every event can be read at zero and at the default, and the two agree
      nLL_zero <- tag_empty_residual_nLL(case = case, like_type = like_type, constant = 0, tracked = packed_zero$vec)
      nLL_default <- tag_empty_residual_nLL(case = case, like_type = like_type, constant = 1e-10, tracked = packed_default$vec)
      expect_true(all(is.finite(nLL_zero)))
      expect_true(all(is.finite(nLL_default)))
      expect_lt(max(abs(nLL_zero - nLL_default)), 1e-7)

      # the cohort with no tags released (the second to last) adds nothing
      expect_lt(abs(sum(nLL_zero[, , case$n_cohorts - 1, , ])), 1e-7)

      # the residual likelihood differs from the fitted one by a constant that no parameter moves
      fit_here <- tag_empty_nLL(case = case, like_type = like_type, ln_theta = log(3), ages_kept = 1:5)
      fit_moved <- tag_empty_nLL(case = case, like_type = like_type, ln_theta = log(0.7), ages_kept = 1:5, pred = case$pred * 1.3)
      nLL_moved <- tag_empty_residual_nLL(case = case, like_type = like_type, constant = 0, tracked = packed_zero$vec,
                                          pred = case$pred * 1.3, ln_theta = log(0.7))
      expect_lt(abs((sum(nLL_moved) - sum(fit_moved)) - (sum(nLL_zero) - sum(fit_here))), 1e-6)

      # the same value when the model builds it for differentiation
      tape <- RTMB::MakeTape(function(x) {
        sum(tag_empty_residual_nLL(case = case, like_type = like_type, constant = 0, tracked = packed_zero$vec,
                                   pred = case$pred * exp(x[1]), ln_theta = x[2]))
      }, c(0, log(3)))
      expect_equal(tape(c(0, log(3))), sum(nLL_zero), tolerance = 1e-10)

    } # end like_type loop
  } # end case_idx loop

  # with pools and a fleet that has recaptures and no tagging data, the totals are the fitted likelihood's
  case <- tag_pool_case()
  case_moved <- case
  case_moved$pred <- case$pred * array(runif(prod(case$recap_dim), 0.7, 1.4), dim = case$recap_dim)
  start <- array(0, dim = c(3, 2, 4, 3, 2))
  for(like_type in 0:5) {
    packed <- tag_pool_packed(case = case, like_type = like_type, constant = 0)
    nLL_here <- tag_pool_residual_nLL(case = case, like_type = like_type, constant = 0, tracked = packed$vec, ln_theta = log(3))
    nLL_moved <- tag_pool_residual_nLL(case = case_moved, like_type = like_type, constant = 0, tracked = packed$vec, ln_theta = log(0.7))
    fit_here <- tag_nLL_package(case = case,
                                like_type = like_type,
                                use_fleet = c(0, 1),
                                ln_theta = log(3),
                                start = start,
                                zero_init = TRUE,
                                pop_pool = case$pop_pool,
                                age_pool = case$age_pool,
                                sex_pool = case$sex_pool,
                                n_pool = c(2, 3, 2))
    fit_moved <- tag_nLL_package(case = case_moved,
                                 like_type = like_type,
                                 use_fleet = c(0, 1),
                                 ln_theta = log(0.7),
                                 start = start,
                                 zero_init = TRUE,
                                 pop_pool = case$pop_pool,
                                 age_pool = case$age_pool,
                                 sex_pool = case$sex_pool,
                                 n_pool = c(2, 3, 2))
    expect_true(all(is.finite(nLL_here)))
    expect_lt(abs((sum(nLL_moved) - sum(fit_moved)) - (sum(nLL_here) - sum(fit_here))), 1e-5)
  } # end like_type loop

})

test_that("a cell where no recaptures are predicted is not packed for the tag residuals and adds nothing to them", {

  # ages with no tagged fish come first in each event (ages 1 and 2), or last with the ages turned around. the second to
  # last cohort has no tags released, so 60 of the 120 cells are predicted as zero and 10 of the 12 events have a cell above it
  case_first <- tag_empty_case()
  case_last <- case_first
  case_last$tagged <- case_first$tagged[, , 5:1, , drop = FALSE]
  case_last$pred <- case_first$pred[, , , , , 5:1, , , drop = FALSE]
  case_last$obs <- case_first$obs[, , , , , 5:1, , , drop = FALSE]
  cases <- list(case_first, case_last)
  ages_with_fish <- list(3:5, 1:3)

  for(case_idx in seq_along(cases)) {
    case <- cases[[case_idx]]
    expect_equal(sum(case$pred != 0), 60)
    for(like_type in 0:5) {

      # only the cells predicted above zero are packed, with a not recaptured cell an event when release conditioned
      packed <- tag_empty_packed(case = case, like_type = like_type, constant = 0, return_labels = TRUE)
      n_tails <- 0
      if(like_type %in% c(2, 4)) n_tails <- 10
      expect_length(packed$vec, 60 + n_tails)
      expect_equal(sum(packed$labels$is_tail), n_tails)
      cell_rows <- which(!packed$labels$is_tail)
      cell_index <- cbind(packed$labels$ry, packed$labels$rseas, packed$labels$tc, 1, packed$labels$region, packed$labels$age_pool, 1, 1)[cell_rows, ]
      expect_true(all(case$pred[cell_index] > 0))
      expect_equal(as.numeric(packed$vec)[cell_rows], case$obs[cell_index])

      # a composition ends at the last cell packed of its event, which the cells before it give
      if(like_type <= 1) expect_true(all(is.na(packed$labels$last_in_group)))
      if(like_type >= 2) {
        event <- paste(packed$labels$tc, packed$labels$ry, packed$labels$rseas)
        expect_identical(packed$labels$last_in_group, !duplicated(event, fromLast = TRUE))
      }

      # with the ages that have no tagged fish taken out of the data, the same recaptures are packed and the
      # likelihood is the same to the last digit
      ages_kept <- ages_with_fish[[case_idx]]
      packed_out <- tag_empty_packed(case = case, like_type = like_type, constant = 0, ages_kept = ages_kept)
      expect_identical(packed$vec, packed_out$vec)
      nLL_in <- tag_empty_residual_nLL(case = case, like_type = like_type, constant = 0, tracked = packed$vec)
      nLL_out <- tag_empty_residual_nLL(case = case, like_type = like_type, constant = 0, tracked = packed_out$vec, ages_kept = ages_kept)
      expect_true(all(is.finite(nLL_in)))
      expect_gt(sum(nLL_in != 0), 5) # several events are fit
      expect_identical(as.numeric(nLL_in), as.numeric(nLL_out))

    } # end like_type loop
  } # end case_idx loop

})

test_that("with no constant, a recapture where none are predicted stops the tag residual functions as it stops the fit", {

  # an age 2 recapture of the third cohort, where no fish were tagged at age 2
  case <- tag_empty_case()
  case$obs[2, 1, 3, 1, 1, 2, 1, 1] <- 1
  for(like_type in 0:5) {
    expect_error(tag_empty_packed(case = case, like_type = like_type, constant = 0),
                 "Tag cohort 3 has a recapture in year at liberty 2, season 1, where the predicted recaptures are zero")
    expect_error(tag_empty_nLL(case = case, like_type = like_type, ln_theta = log(3), ages_kept = 1:5),
                 "Tag cohort 3 has a recapture in year at liberty 2, season 1, where the predicted recaptures are zero")
  } # end like_type loop

})

test_that("with the constant, a recapture where none are predicted is packed for the tag residuals as it is fit", {

  # an age 2 recapture of the third cohort, where no fish were tagged at age 2
  case <- tag_empty_case()
  case_recapture <- case
  case_recapture$obs[2, 1, 3, 1, 1, 2, 1, 1] <- 1
  for(like_type in 0:5) {
    packed_clean <- tag_empty_packed(case = case, like_type = like_type, constant = 1e-10, return_labels = TRUE)
    packed <- tag_empty_packed(case = case_recapture, like_type = like_type, constant = 1e-10, return_labels = TRUE)
    expect_length(packed$vec, length(packed_clean$vec) + 1)
    added <- which(packed$labels$tc == 3 & packed$labels$ry == 2 & packed$labels$region %in% 1 & packed$labels$age_pool %in% 2)
    expect_length(added, 1)
    expect_equal(as.numeric(packed$vec)[added], 1)

    # its cost is the fitted likelihood's for the four forms with no coefficient to take off
    nLL_clean <- tag_empty_residual_nLL(case = case, like_type = like_type, constant = 1e-10, tracked = packed_clean$vec)
    nLL_recapture <- tag_empty_residual_nLL(case = case_recapture, like_type = like_type, constant = 1e-10, tracked = packed$vec)
    expect_true(all(is.finite(nLL_recapture)))
    fit_clean <- tag_empty_nLL(case = case, like_type = like_type, ln_theta = log(3), ages_kept = 1:5, constant = 1e-10)
    fit_recapture <- tag_empty_nLL(case = case_recapture, like_type = like_type, ln_theta = log(3), ages_kept = 1:5, constant = 1e-10)
    if(!like_type %in% c(2, 3)) {
      expect_equal(sum(nLL_recapture) - sum(nLL_clean), sum(fit_recapture) - sum(fit_clean), tolerance = 1e-6)
    }
  } # end like_type loop

})

test_that("the tag residual functions stop when the cells predicted as zero are not the cells that were packed", {

  # recaptures packed with ages 1 and 2 predicted as zero, then read with one of those cells predicted above zero
  case <- tag_empty_case()
  pred_changed <- case$pred
  pred_changed[1, 1, 1, 1, 1, 2, 1, 1] <- 0.5
  for(like_type in 0:5) {
    packed <- tag_empty_packed(case = case, like_type = like_type, constant = 0)
    expect_error(tag_empty_residual_nLL(case = case, like_type = like_type, constant = 0, tracked = packed$vec, pred = pred_changed),
                 "cells predicted as zero differ from when the model was built")
  } # end like_type loop

})

test_that("a predicted recapture that is not a number is still packed for the tag residuals", {

  # the cell is packed, so the residual likelihood is not a number there, as the fitted one is
  case <- tag_empty_case()
  pred_not_number <- case$pred
  pred_not_number[1, 1, 1, 1, 1, 4, 1, 1] <- NaN
  pred_not_number[2, 1, 2, 1, 2, 1, 1, 1] <- NaN # an age with no tagged fish, which is not packed otherwise
  for(like_type in 0:5) {
    packed <- tag_empty_packed(case = case, like_type = like_type, constant = 0)
    packed_not_number <- tag_empty_packed(case = case, like_type = like_type, constant = 0, pred = pred_not_number)
    expect_length(packed_not_number$vec, length(packed$vec) + 1)
    nLL <- suppressWarnings(tag_empty_residual_nLL(case = case, like_type = like_type, constant = 0, tracked = packed_not_number$vec,
                                                   pred = pred_not_number))
    expect_true(anyNA(nLL[1, 1, 1, , 1]))
    expect_true(anyNA(nLL[2, 1, 2, , 1]))
    expect_true(all(is.finite(nLL[, 1, 3:case$n_cohorts, , 1]))) # the other cohorts are read as before
  } # end like_type loop

})

# a small model of the case, where the predicted recaptures of region 2 and of age 5 are scaled by two parameters. the
# recaptures are read through the fitted tag likelihood or packed for one-step-ahead residuals
tag_empty_model <- function(case, like_type, route, constant) {
  in_region_2 <- array(0, dim = case$recap_dim)
  in_region_2[, , , , 2, , , ] <- 1
  at_age_5 <- array(0, dim = case$recap_dim)
  at_age_5[, , , , , 5, , ] <- 1
  objective <- function(parameters) {
    pred_here <- case$pred * exp(parameters$log_region * in_region_2 + parameters$log_age * at_age_5)
    dim(pred_here) <- case$recap_dim
    if(route == "fitted") {
      nLL <- tag_empty_nLL(case = case, like_type = like_type, ln_theta = log(3), ages_kept = 1:5, pred = pred_here, constant = constant)
    }
    if(route == "residual") {
      tag_obs <- tag_empty_packed(case = case, like_type = like_type, constant = constant, pred = pred_here)$vec
      tag_obs <- RTMB::OBS(tag_obs)
      nLL <- tag_empty_residual_nLL(case = case, like_type = like_type, constant = constant, tracked = tag_obs, pred = pred_here)
    }
    return(sum(nLL))
  }
  RTMB::MakeADFun(objective, parameters = list(log_region = 0.4, log_age = -0.4), silent = TRUE)
}

test_that("a model with cells predicted as zero fits with addtotag at zero and at the default, and its tag residuals are finite", {

  case <- tag_empty_case()
  for(like_type in 0:5) {

    # the fitted tag likelihood with no constant is the reference for the other three
    estimates <- list()
    for(setting in c("fitted at zero", "fitted at the default", "residual at zero", "residual at the default")) {
      route <- "residual"
      if(setting %in% c("fitted at zero", "fitted at the default")) route <- "fitted"
      constant <- 0
      if(setting %in% c("fitted at the default", "residual at the default")) constant <- 1e-10
      model <- tag_empty_model(case = case, like_type = like_type, route = route, constant = constant)
      expect_true(is.finite(model$fn(model$par)))
      expect_true(all(is.finite(model$gr(model$par))))
      optimized <- stats::nlminb(start = model$par, objective = model$fn, gradient = model$gr)
      expect_equal(optimized$convergence, 0)

      # newton steps from the optimizer's answer, as fit_model takes, which need a hessian that can be inverted
      estimate <- optimized$par
      for(newton_idx in 1:3) {
        estimate <- estimate - solve(model$he(estimate), as.vector(model$gr(estimate)))
      } # end newton_idx loop
      expect_lt(max(abs(model$gr(estimate))), 1e-8)
      expect_true(all(eigen(model$he(estimate))$values > 0))
      estimates[[setting]] <- as.vector(estimate)
    } # end setting loop
    expect_gt(max(abs(estimates[["fitted at zero"]] - c(0.4, -0.4))), 0.05) # the fit moved off its start
    expect_lt(max(abs(estimates[["fitted at the default"]] - estimates[["fitted at zero"]])), 1e-7)
    expect_lt(max(abs(estimates[["residual at zero"]] - estimates[["fitted at zero"]])), 1e-7)
    expect_lt(max(abs(estimates[["residual at the default"]] - estimates[["fitted at zero"]])), 1e-7)

    # one-step-ahead residuals with addtotag at zero, one for every cell packed that the cells before it do not give
    model <- tag_empty_model(case = case, like_type = like_type, route = "residual", constant = 0)
    packed <- tag_empty_packed(case = case, like_type = like_type, constant = 0, return_labels = TRUE)
    tracked_obs <- model$env$obs[["tag_obs"]]
    expect_length(tracked_obs, nrow(packed$labels))
    subset_idx <- SPoRC:::osa_keep_subset(packed$labels$last_in_group)
    support <- 0:max(tracked_obs)
    if(like_type >= 2) support <- SPoRC:::osa_count_support(tracked_obs, paste(packed$labels$tc, packed$labels$ry, packed$labels$rseas))
    osa <- SPoRC:::osa_one_step_predict(model,
                                        observation.name = "tag_obs",
                                        seed = 123,
                                        method = "oneStepGeneric",
                                        discreteSupport = support,
                                        discrete = TRUE,
                                        parallel = FALSE,
                                        subset = subset_idx,
                                        trace = FALSE)
    n_residuals <- 60 # one for every cell predicted above zero
    if(like_type %in% c(3, 5)) n_residuals <- 50 # the last cell of each of the 10 events is given by the cells before it
    expect_equal(nrow(osa), n_residuals)
    expect_true(all(is.finite(osa$residual)))

  } # end like_type loop

})

test_that("a spatial model fits with addtotag at zero and at the default, and get_osa() gives a residual to every cell that can have a recapture", {

  skip_on_cran()

  # a three region model with tags released in every region and year. movement and each region's mean fishing mortality
  # are estimated, which the tags inform, and everything else is at its true value
  om <- suppressWarnings(suppressMessages(build_om(move_timing = 0)))
  input_list <- suppressWarnings(suppressMessages(build_em(om, move_timing = 0)))
  input_list <- pin_at_truth(input_list = input_list, log_theta = START_LOG_THETA, keep_free = "ln_F_mean")
  input_list$par$ln_F_mean[] <- input_list$par$ln_F_mean + 0.3 # start away from the truth

  # ages 1 and 2 pooled and ages 3 and older pooled, so the young pool cannot have a recapture from the third year at liberty
  input_list$data$conv_tag_age_pool <- list(1:2, 3:N_AGES)
  input_list$data$n_conv_tag_age_pool <- 2

  for(like_type in c(0, 2)) {

    # the fitted tag likelihood with no constant is the reference for the other three
    estimates <- list()
    for(setting in c("fitted at zero", "fitted at the default", "residual at zero", "residual at the default")) {
      data <- input_list$data
      data$conv_fish_tag_like <- like_type
      data$do_internal_conv_tag_osa <- setting %in% c("residual at zero", "residual at the default")
      data$addtotag <- 1e-10
      if(setting %in% c("fitted at zero", "residual at zero")) data$addtotag <- 0
      model <- fit_model(data, input_list$par, input_list$map, random = NULL, newton_loops = 3, silent = TRUE)
      expect_equal(model$optim$convergence, 0)
      expect_lt(max(abs(model$gr(model$optim$par))), 1e-6) # after fit_model's newton steps
      estimates[[setting]] <- as.vector(model$optim$par)
      if(setting == "residual at zero") {
        model_zero <- model
        data_zero <- data
      }
    } # end setting loop
    expect_gt(max(abs(estimates[["fitted at zero"]] - as.vector(model_zero$par))), 0.05) # the fit moved off its start
    expect_lt(max(abs(estimates[["fitted at the default"]] - estimates[["fitted at zero"]])), 1e-6)
    expect_lt(max(abs(estimates[["residual at zero"]] - estimates[["fitted at zero"]])), 1e-6)
    expect_lt(max(abs(estimates[["residual at the default"]] - estimates[["fitted at zero"]])), 1e-6)

    # predicted recaptures pooled into the cells that are fit, some of them exactly zero
    pred_pooled <- SPoRC:::pool_conv_tag_recap(recap = model_zero$rep$pred_conv_tag_fish_recap,
                                               pop_pool = data_zero$conv_tag_pop_pool,
                                               age_pool = data_zero$conv_tag_age_pool,
                                               sex_pool = data_zero$conv_tag_sex_pool)
    grid <- SPoRC:::tag_grid(n_conv_tag_cohorts = data_zero$n_conv_tag_cohorts,
                             conv_tag_release_indicator = data_zero$conv_tag_release_indicator,
                             conv_tag_max_liberty = data_zero$conv_tag_max_liberty,
                             n_yrs = length(data_zero$years),
                             n_seas = data_zero$n_seas,
                             conv_tag_mixing_period = data_zero$conv_tag_mixing_period)
    n_cells <- 0
    n_cells_predicted <- 0
    for(grid_row in seq_len(nrow(grid))) {
      event_pred <- pred_pooled[grid$ry[grid_row], grid$rseas[grid_row], grid$tc[grid_row], , , , , ]
      n_cells <- n_cells + length(event_pred)
      n_cells_predicted <- n_cells_predicted + sum(event_pred != 0)
    } # end grid_row loop
    expect_gt(n_cells - n_cells_predicted, 100) # many cells cannot have a recapture

    # one residual for every cell predicted above zero, and none for a cell predicted as zero
    osa <- get_osa(model = model_zero, data = data_zero, tag = TRUE)
    expect_equal(nrow(osa$res), n_cells_predicted)
    expect_true(all(is.finite(osa$res$resid)))
    resid_index <- cbind(osa$res$years_at_liberty, osa$res$recovery_season, osa$res$cohort, osa$res$region,
                         osa$res$sex_pool, osa$res$age_pool, osa$res$pop_pool, 1)
    expect_true(all(pred_pooled[resid_index] > 0))

    # data with other pools than the model was built with stops, in place of residuals with the wrong labels
    data_other <- data_zero
    data_other$conv_tag_age_pool <- list(1:N_AGES)
    data_other$n_conv_tag_age_pool <- 1
    expect_error(get_osa(model = model_zero, data = data_other, tag = TRUE), "tag recapture cells")

  } # end like_type loop

})

test_that("a model's tag likelihood is the fitted tag likelihood at the data's addtotag", {

  skip_on_cran()

  # the three region model at its starting values, with a constant large enough to see
  om <- suppressWarnings(suppressMessages(build_om(move_timing = 0)))
  input_list <- suppressWarnings(suppressMessages(build_em(om, move_timing = 0)))
  input_list <- pin_at_truth(input_list = input_list, log_theta = START_LOG_THETA, keep_free = "ln_F_mean")
  for(like_type in c(0, 4)) {

    data <- input_list$data
    data$conv_fish_tag_like <- like_type
    data$addtotag <- 0.001
    model <- RTMB::MakeADFun(SPoRC:::cmb(SPoRC_rtmb, data), parameters = input_list$par, map = input_list$map, silent = TRUE)
    rep <- model$report(model$par)

    by_function <- list()
    for(constant in c(0.001, 0)) {
      by_function[[as.character(constant)]] <- SPoRC:::get_conv_tag_likelihoods(n_conv_tag_cohorts = data$n_conv_tag_cohorts,
                                                                                conv_tag_release_indicator = data$conv_tag_release_indicator,
                                                                                conv_tag_max_liberty = data$conv_tag_max_liberty,
                                                                                n_yrs = length(data$years),
                                                                                n_seas = data$n_seas,
                                                                                conv_tag_mixing_period = data$conv_tag_mixing_period,
                                                                                n_fish_fleets = data$n_fish_fleets,
                                                                                use_conv_fish_tagging = data$use_conv_fish_tagging,
                                                                                n_conv_tag_pop_pool = length(data$conv_tag_pop_pool),
                                                                                n_regions = data$n_regions,
                                                                                n_conv_tag_age_pool = length(data$conv_tag_age_pool),
                                                                                n_conv_tag_sex_pool = length(data$conv_tag_sex_pool),
                                                                                conv_tag_pop_pool = data$conv_tag_pop_pool,
                                                                                conv_tag_age_pool = data$conv_tag_age_pool,
                                                                                conv_tag_sex_pool = data$conv_tag_sex_pool,
                                                                                conv_fish_tag_like = like_type,
                                                                                conv_fish_tag_nLL = rep$conv_fish_tag_nLL * 0,
                                                                                obs_conv_tag_fish_recap = data$obs_conv_tag_fish_recap,
                                                                                pred_conv_tag_fish_recap = rep$pred_conv_tag_fish_recap,
                                                                                addtotag = constant,
                                                                                ln_conv_fish_tag_theta = input_list$par$ln_conv_fish_tag_theta,
                                                                                conv_tagged_fish = data$conv_tagged_fish)
    } # end constant loop
    expect_equal(as.vector(rep$conv_fish_tag_nLL), as.vector(by_function[["0.001"]]), tolerance = 1e-12)
    expect_gt(abs(sum(by_function[["0.001"]]) - sum(by_function[["0"]])), 1) # the constant is large enough to see

  } # end like_type loop

})

# tag cohorts in a season, where cohort 2 is released partway through it, cohort 3 is not at liberty and cohort 4 is
# in a shedding group of its own
tag_move_case <- function() {

  set.seed(105)
  n_pop <- 2
  n_regions <- 3
  n_ages <- 4
  n_sexes <- 2
  n_cohorts <- 5
  ry <- c(3, 1, 2, 2, 1) # year at liberty
  tag_frac <- c(1, 0.4, 1, 1, 1) # share of the season at liberty
  tag_shed_group <- c(1, 1, 1, 2, 1) # shedding group
  Z_group <- array(runif(2 * n_pop * n_regions * n_ages * n_sexes, 0.05, 0.5),
                   dim = c(2, n_pop, n_regions, n_ages, n_sexes)) # total mortality by shedding group

  tag_avail_cohort <- vector("list", n_cohorts)
  cohort_seas_vals <- vector("list", n_cohorts)
  for(tc in 1:n_cohorts) {
    tag_avail_cohort[[tc]] <- array(runif(4 * 2 * n_pop * n_regions * n_ages * n_sexes, 1, 50),
                                    dim = c(4, 2, n_pop, n_regions, n_ages, n_sexes)) # [liberty + 1, season, pop, region, age, sex]
    tmp_ZAA <- array(Z_group[tag_shed_group[tc], , , , ] * tag_frac[tc],
                     dim = c(n_pop, n_regions, 1, n_ages, n_sexes)) # total mortality over the cohort's time at liberty
    cohort_seas_vals[[tc]] <- list(ry = ry[tc],
                                   tmp_ZAA = tmp_ZAA,
                                   tag_frac = tag_frac[tc],
                                   tag_dur = 0.6 * tag_frac[tc], # time at liberty in a season of length 0.6
                                   tag_moves = tag_frac[tc] == 1) # a cohort released partway through does not move under discrete movement
  } # end tc loop

  # movement fractions [pop, from, to, age, sex] and the movement rates of one step [pop, from, to, step, age, sex]
  move_seas <- array(0, dim = c(n_pop, n_regions, n_regions, n_ages, n_sexes))
  rate_seas <- array(0, dim = c(n_pop, n_regions, n_regions, 1, n_ages, n_sexes))
  for(p in 1:n_pop) {
    for(a in 1:n_ages) {
      for(s in 1:n_sexes) {
        move_now <- matrix(runif(n_regions^2), nrow = n_regions, ncol = n_regions)
        move_seas[p, , , a, s] <- move_now / rowSums(move_now)
        rate_now <- matrix(runif(n_regions^2, 0, 0.4), nrow = n_regions, ncol = n_regions)
        diag(rate_now) <- 0
        diag(rate_now) <- -rowSums(rate_now) # what leaves a region
        rate_seas[p, , , 1, a, s] <- rate_now
      } # end s loop
    } # end a loop
  } # end p loop

  list(n_pop = n_pop,
       n_regions = n_regions,
       n_ages = n_ages,
       n_sexes = n_sexes,
       n_cohorts = n_cohorts,
       cohorts_at_liberty = c(1, 2, 4, 5),
       rseas = 2,
       tag_shed_group = tag_shed_group,
       tag_avail_cohort = tag_avail_cohort,
       cohort_seas_vals = cohort_seas_vals,
       move_seas = move_seas,
       rate_seas = rate_seas)

}

# the package's movement of the case's cohorts, with the tags and the total mortality scaled
tag_move_package <- function(case, move_timing, do_recruits_move, tag_scale = 1, Z_scale = 1) {

  tag_avail_cohort <- case$tag_avail_cohort
  cohort_seas_vals <- case$cohort_seas_vals
  for(tc in 1:case$n_cohorts) {
    tag_avail_cohort[[tc]] <- tag_avail_cohort[[tc]] * tag_scale
    cohort_seas_vals[[tc]]$tmp_ZAA <- cohort_seas_vals[[tc]]$tmp_ZAA * Z_scale
    cohort_seas_vals[[tc]]$tag_moves_seas <- cohort_seas_vals[[tc]]$tag_moves
    if(move_timing == 2) cohort_seas_vals[[tc]]$tag_moves_seas <- TRUE # continuous movement applies to a cohort released partway through
  } # end tc loop

  rate_seas <- NULL
  if(move_timing == 2) rate_seas <- case$rate_seas

  moved <- SPoRC:::move_tag_cohorts(tag_avail_cohort = tag_avail_cohort,
                                    cohort_seas_vals = cohort_seas_vals,
                                    cohorts_at_liberty = case$cohorts_at_liberty,
                                    rseas = case$rseas,
                                    move_seas = case$move_seas,
                                    rate_seas = rate_seas,
                                    tag_shed_group = case$tag_shed_group,
                                    move_timing = move_timing,
                                    do_recruits_move = do_recruits_move,
                                    expm_nsub = 0,
                                    n_pop = case$n_pop,
                                    n_regions = case$n_regions,
                                    n_ages = case$n_ages,
                                    n_sexes = case$n_sexes)
  return(moved)

}

# every moved quantity of the cohorts at liberty as one vector
tag_move_flat <- function(case, move_timing, do_recruits_move, tag_scale, Z_scale) {

  "c" <- RTMB::ADoverload("c")

  moved <- tag_move_package(case = case,
                            move_timing = move_timing,
                            do_recruits_move = do_recruits_move,
                            tag_scale = tag_scale,
                            Z_scale = Z_scale)
  moved_arrays <- list()
  for(tc in case$cohorts_at_liberty) {
    moved_arrays[[length(moved_arrays) + 1]] <- moved$tag_avail_cohort[[tc]]
    if(move_timing > 0) moved_arrays[[length(moved_arrays) + 1]] <- moved$tag_step_cohort[[tc]]
    if(move_timing == 2) moved_arrays[[length(moved_arrays) + 1]] <- moved$tag_int_cohort[[tc]]
  } # end tc loop
  return(do.call(c, moved_arrays))

}

test_that("tag cohorts moved together match each cohort, age and sex moved on its own", {

  case <- tag_move_case()
  for(move_timing in 0:2) {
    for(do_recruits_move in 0:1) {

      moved <- tag_move_package(case = case, move_timing = move_timing, do_recruits_move = do_recruits_move)
      for(tc in 1:case$n_cohorts) {

        # a cohort that is not at liberty is left as it was
        if(!tc %in% case$cohorts_at_liberty) {
          expect_identical(moved$tag_avail_cohort[[tc]], case$tag_avail_cohort[[tc]])
          expect_null(moved$tag_step_cohort[[tc]])
          expect_null(moved$tag_int_cohort[[tc]])
          next
        }

        seas_vals <- case$cohort_seas_vals[[tc]]
        cohort_moves <- seas_vals$tag_moves || move_timing == 2
        by_hand_avail <- case$tag_avail_cohort[[tc]] # tags, moved in place under move_timing 0
        by_hand_step <- array(0, dim = c(case$n_pop, case$n_regions, case$n_ages, case$n_sexes)) # tags at the end of the season
        by_hand_int <- array(0, dim = c(case$n_pop, case$n_regions, case$n_ages, case$n_sexes)) # tags integrated over the season
        for(p in 1:case$n_pop) {
          for(a in 1:case$n_ages) {
            for(s in 1:case$n_sexes) {

              tags_start <- case$tag_avail_cohort[[tc]][seas_vals$ry, case$rseas, p, , a, s]
              tag_Z <- seas_vals$tmp_ZAA[p, , 1, a, s]
              age_moves <- do_recruits_move == 1 || a > 1

              # movement here, with mortality left to the end of the season
              if(move_timing == 0 && cohort_moves && age_moves) {
                by_hand_avail[seas_vals$ry, case$rseas, p, , a, s] <- as.vector(t(tags_start) %*% case$move_seas[p, , , a, s])
              }

              # mortality, then movement
              if(move_timing == 1) {
                survived <- tags_start * exp(-tag_Z)
                if(cohort_moves && age_moves) survived <- as.vector(t(survived) %*% case$move_seas[p, , , a, s])
                by_hand_step[p, , a, s] <- survived
              }

              # movement and mortality together over the cohort's time at liberty
              if(move_timing == 2) {
                rate_now <- case$rate_seas[p, , , 1, a, s]
                if(!age_moves) rate_now <- rate_now * 0
                seas_operator <- SPoRC:::seas_operator_and_integral(Z = tag_Z, # total mortality, with shedding
                                                                    Q = rate_now, # movement rates [from, to]
                                                                    dur = seas_vals$tag_dur, # time at liberty
                                                                    expm_nsub = 0,
                                                                    len = 1)
                by_hand_step[p, , a, s] <- as.vector(t(tags_start) %*% seas_operator$T)
                by_hand_int[p, , a, s] <- as.vector(seas_operator$Integral %*% tags_start)
              }

            } # end s loop
          } # end a loop
        } # end p loop

        expect_equal(as.vector(moved$tag_avail_cohort[[tc]]), as.vector(by_hand_avail), tolerance = 1e-13)
        if(move_timing == 0) expect_null(moved$tag_step_cohort[[tc]])
        if(move_timing > 0) expect_equal(as.vector(moved$tag_step_cohort[[tc]]), as.vector(by_hand_step), tolerance = 1e-13)
        if(move_timing < 2) expect_null(moved$tag_int_cohort[[tc]])
        if(move_timing == 2) expect_equal(as.vector(moved$tag_int_cohort[[tc]]), as.vector(by_hand_int), tolerance = 1e-13)

      } # end tc loop

    } # end do_recruits_move loop

    # on a tape, the same values. the moved tags are linear in the tags, and the derivative in total mortality is
    # checked against a central difference
    tape <- RTMB::MakeTape(function(x) {
      tag_move_flat(case = case,
                    move_timing = move_timing,
                    do_recruits_move = 1,
                    tag_scale = x[1],
                    Z_scale = x[2])
    }, c(1.2, 0.8))
    vals <- tape(c(1.2, 0.8))
    jac <- tape$jacobian(c(1.2, 0.8))
    step <- 1e-5
    moved_plain <- tag_move_flat(case = case,
                                 move_timing = move_timing,
                                 do_recruits_move = 1,
                                 tag_scale = 1.2,
                                 Z_scale = 0.8)
    moved_Z_up <- tag_move_flat(case = case,
                                move_timing = move_timing,
                                do_recruits_move = 1,
                                tag_scale = 1.2,
                                Z_scale = 0.8 + step)
    moved_Z_down <- tag_move_flat(case = case,
                                  move_timing = move_timing,
                                  do_recruits_move = 1,
                                  tag_scale = 1.2,
                                  Z_scale = 0.8 - step)
    expect_equal(vals, moved_plain, tolerance = 1e-13)
    expect_equal(jac[, 1], vals / 1.2, tolerance = 1e-12) # derivative in the scale on the tags
    expect_equal(jac[, 2], (moved_Z_up - moved_Z_down) / (2 * step), tolerance = 1e-7) # derivative in the scale on mortality

  } # end move_timing loop

})
