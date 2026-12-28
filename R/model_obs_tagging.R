# Stage 2 of 3: objective function
#
# Predicted conventional tag recaptures, following each release cohort forward through movement,
# mortality, ageing, shedding and reporting.

#' Mortality of tagged fish in one year and season
#'
#' Returns the fishing and natural mortality at age a tag cohort experiences in one season.
#' These do not depend on the cohort, so \code{\link{get_tagging_observation_model}} and the
#' simulation compute them once per year and season. Only fleets with tagging data
#' (\code{use_conv_fish_tagging = 1}) are filled, and the rest are zero. Tag shedding is not
#' included in \code{Z_before_shed}, since it depends on the release cohort.
#'
#' @param y Year index.
#' @param rseas Season index.
#' @param n_pop,n_regions,n_ages,n_sexes,n_fish_fleets Model dimensions.
#' @param use_conv_fish_tagging Whether each fishery fleet has tagging data (\code{0} or
#'   \code{1}), of length \code{n_fish_fleets}.
#' @param Fmort Fishing mortality \code{[n_regions x n_yrs x n_seas x n_fish_fleets]}.
#' @param fish_sel Fishery selectivity
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]}.
#' @param ret_sel Retention, the same dimensions as \code{fish_sel}.
#' @param dmr Discard mortality rate \code{[n_regions x n_yrs x n_seas x n_fish_fleets]}.
#' @param natmort Natural mortality at age
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]}.
#' @param seasdur Season durations, as fractions of a year.
#'
#' @return A list with \code{FAA}, \code{ret_FAA} and \code{disc_DAA} (total, retained and
#'   dead discard fishing mortality) \code{[n_pop x n_regions x 1 x n_ages x n_sexes x
#'   n_fish_fleets]}, and \code{Z_before_shed} (total mortality without shedding)
#'   \code{[n_pop x n_regions x 1 x n_ages x n_sexes]}.
#'
#' @keywords internal
#' @import RTMB
get_tag_mort <- function(y, rseas, n_pop, n_regions, n_ages, n_sexes, n_fish_fleets,
                         use_conv_fish_tagging, Fmort, fish_sel, ret_sel, dmr, natmort, seasdur) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # get fishing mortality
  tmp_FAA <- array(0, dim = c(n_pop, n_regions, 1, n_ages, n_sexes, n_fish_fleets))
  tmp_ret_FAA <- array(0, dim = c(n_pop, n_regions, 1, n_ages, n_sexes, n_fish_fleets))
  tmp_disc_DAA <- array(0, dim = c(n_pop, n_regions, 1, n_ages, n_sexes, n_fish_fleets))
  for(p in 1:n_pop) {
    for(f in 1:n_fish_fleets) {
      if(use_conv_fish_tagging[f] == 1) {
        tmp_ret_FAA[p,,1,,,f] <- Fmort[, y, rseas, f] * fish_sel[p,,y,rseas,,,f] * ret_sel[p,,y,rseas,,,f]  # Retained fishing mortality
        tmp_disc_DAA[p,,1,,,f] <- Fmort[, y, rseas, f] * fish_sel[p,,y,rseas,,,f] * (1 - ret_sel[p,,y,rseas,,,f]) * dmr[,y,rseas,f] # Dead discard fishing mortality
        tmp_FAA[p,,1,,,f] <- tmp_ret_FAA[p,,1,,,f] + tmp_disc_DAA[p,,1,,,f] # Total fishing mortality
      } # end if
    } # end p loop
  } # end p loop

  # get natural mortality in the recapture season
  tmp_natmort <- array(natmort[,,y,rseas,,], dim = c(n_pop, n_regions, 1, n_ages, n_sexes))

  return(list(
    FAA = tmp_FAA,
    ret_FAA = tmp_ret_FAA,
    disc_DAA = tmp_disc_DAA,
    Z_before_shed = (tmp_natmort * seasdur[rseas]) + apply(tmp_FAA, 1:5, sum)
  ))

} # end function


# Tag Cohort Season Steps ---------------------------------------------------

# One season for the tag cohorts at liberty, in three steps both get_tagging_observation_model and the simulation's
# generate_fishery_conv_tags_recap call, so the two follow tagged fish the same way, with each cohort's mortality and
# release, then every cohort's movement together, then each cohort's ageing and recaptures

#' Tag cohorts at liberty in a year and season
#'
#' Returns the cohorts released at or before this season that are still within their years
#' at liberty.
#'
#' @param y,rseas Year and season indices.
#' @param conv_tag_release_indicator Release region, year and season of each cohort
#'   \code{[n_conv_tag_cohorts x 3]}.
#' @param conv_tag_max_liberty Maximum number of years a cohort is followed.
#'
#' @return Cohort indices.
#' @keywords internal
get_tag_cohorts_at_liberty <- function(y, rseas, conv_tag_release_indicator, conv_tag_max_liberty) {
  tag_release_yr <- conv_tag_release_indicator[,2] # tag release year
  tag_release_seas <- conv_tag_release_indicator[,3] # tag release season
  released <- tag_release_yr < y | (tag_release_yr == y & tag_release_seas <= rseas) # released by this season
  within_liberty <- (y - tag_release_yr + 1) <= conv_tag_max_liberty # not past the years followed
  return(which(released & within_liberty))
} # end function

#' Tag shedding groups
#'
#' Cohorts mapped to the same estimated shedding parameter, or fixed at the same shedding
#' value, are in one group, numbered by the first cohort in the group. Under
#' \code{move_timing = 2}, the cohorts in a group share one seasonal movement operator.
#'
#' @param conv_tag_shed_map Map of \code{ln_conv_tag_shed} for each cohort (\code{NA} where
#'   fixed), or \code{NULL}, which puts every cohort in its own group.
#' @param ln_conv_tag_shed Tag shedding rate of each cohort, log scale.
#'
#' @return Group number of each cohort.
#' @keywords internal
get_tag_shed_group <- function(conv_tag_shed_map, ln_conv_tag_shed) {

  # setup tag shed groups
  n_cohorts <- length(ln_conv_tag_shed)
  tag_shed_group <- 1:n_cohorts
  if(is.null(conv_tag_shed_map)) return(tag_shed_group)

  shed_value <- ad_value(ln_conv_tag_shed) # make into plain numbers, only compared for fixed rates
  for(tc in 1:n_cohorts) {
    for(tc_first in 1:tc) {

      # figure out whether fixed, estimated, same fixed value, or same map
      both_fixed <- is.na(conv_tag_shed_map[tc]) && is.na(conv_tag_shed_map[tc_first])
      both_estimated <- !is.na(conv_tag_shed_map[tc]) && !is.na(conv_tag_shed_map[tc_first])
      same_fixed_value <- both_fixed && shed_value[tc] == shed_value[tc_first]
      same_parameter <- both_estimated && conv_tag_shed_map[tc] == conv_tag_shed_map[tc_first]

      # if same then part of the same group
      if(same_fixed_value || same_parameter) {
        tag_shed_group[tc] <- tag_shed_group[tc_first]
        break
      }
    } # end tc_first loop
  } # end tc loop

  return(tag_shed_group)

} # end function

#' Start of a season for one tag cohort (mortality and release)
#'
#' Computes total mortality with the cohort's shedding, the fraction of the season the cohort
#' is at liberty, the release in its release season, and survival.
#'
#' @param avail_tc Tags of the cohort \code{[liberty + 1 x n_seas x n_pop x n_regions x
#'   n_ages x n_sexes]}.
#' @param tagged_fish Fish released \code{[n_pop x n_ages x n_sexes]}, only used in the
#'   release season.
#' @param mort Output of \code{\link{get_tag_mort}} for this year and season.
#' @param ry,rseas Years at liberty and season.
#' @param tr,tseas Release region and season.
#' @param ln_conv_tag_shed_tc,conv_tag_t_tagging_tc,ln_init_conv_tag_mort_tc The cohort's
#'   tag shedding rate (log scale), fraction of the release season remaining at release, and
#'   initial tag-induced mortality (log scale).
#' @param seasdur Season durations, as fractions of a year.
#' @param move_timing Order of movement and mortality within a season (\code{0}, \code{1}
#'   or \code{2}), see \code{\link{get_tagging_observation_model}}.
#' @param n_pop,n_ages,n_sexes Model dimensions.
#'
#' @return A list with \code{avail_tc} (the cohort's tags with this season's release added)
#'   and \code{seas_vals} (\code{ry}, \code{tmp_ZAA}, \code{tmp_ret_FAA}, \code{tmp_SAA},
#'   \code{tag_frac}, \code{tag_dur}, \code{tag_moves} and \code{tag_moves_seas}), which are
#'   used for the rest of the season.
#' @keywords internal
start_tag_cohort_season <- function(avail_tc,
                                    tagged_fish,
                                    mort,
                                    ry,
                                    rseas,
                                    tr,
                                    tseas,
                                    ln_conv_tag_shed_tc,
                                    conv_tag_t_tagging_tc,
                                    ln_init_conv_tag_mort_tc,
                                    seasdur,
                                    move_timing,
                                    n_pop,
                                    n_ages,
                                    n_sexes) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # get retained fishing mortality, and total mortality with this cohort's shedding rate
  tmp_ret_FAA <- mort$ret_FAA
  tmp_ZAA <- mort$Z_before_shed + (exp(ln_conv_tag_shed_tc) * seasdur[rseas])

  # Fraction of this season the tag cohort is actually at liberty for. Mid-season releases
  # only experience the remainder of the season.
  tag_frac <- if(ry == 1 && rseas == tseas) conv_tag_t_tagging_tc else 1
  tag_dur <- seasdur[rseas] * tag_frac

  # discount by tagging time when tagging is not at the start of the season. scale F and Z
  # together, since scaling Z alone makes F/Z exceed one and overpredicts recaptures
  if(tag_frac != 1) {
    tmp_ZAA     <- tmp_ZAA     * tag_frac
    tmp_ret_FAA <- tmp_ret_FAA * tag_frac
  }

  # Input tagged fish into available tags for recapture and adjust initial number of tagged fish for tag induced
  # mortality (exponential mortality process)
  if(ry == 1 && rseas == tseas) {
    avail_tc[1, rseas, , tr, , ] <- array(tagged_fish * exp(-exp(ln_init_conv_tag_mort_tc)), dim = c(n_pop, n_ages, n_sexes))
  }

  # get temporary survival value
  tmp_SAA <- exp(-tmp_ZAA)

  # Whether the discrete movement step applies this season. A mid-season release skips it,
  # since a full-season transition matrix cannot represent a partial interval.
  tag_moves <- (conv_tag_t_tagging_tc == 1 || ry != 1 || rseas != tseas)

  # continuous movement needs no such exemption, since the generator is scaled by tag_dur, so a
  # mid-season release diffuses for the same fraction of the season its mortality is scaled by
  tag_moves_seas <- if(move_timing == 2) TRUE else tag_moves

  seas_vals <- list(ry = ry, # years at liberty
                    tmp_ZAA = tmp_ZAA, # total mortality, with shedding
                    tmp_ret_FAA = tmp_ret_FAA, # retained fishing mortality
                    tmp_SAA = tmp_SAA, # survival over the season
                    tag_frac = tag_frac, # share of the season at liberty
                    tag_dur = tag_dur, # time at liberty this season
                    tag_moves = tag_moves, # discrete movement applies
                    tag_moves_seas = tag_moves_seas) # movement applies under the seasonal operator
  return(list(avail_tc = avail_tc, seas_vals = seas_vals))

} # end function

#' Move stacked tag cohorts, each age and sex with its own movement matrix
#'
#' Every cohort in the stack is moved at once. The result is the same as
#' \code{t(tag_vec) \%*\% move_mat} taken one cohort, age and sex at a time.
#'
#' @param tag_stack Tags \code{[n_regions x n_ages x n_sexes x n_cohorts]}.
#' @param move_mat Movement matrices \code{[region from x region to x n_ages x n_sexes]}.
#'
#' @return The moved tags, with the same dimensions as \code{tag_stack}.
#' @keywords internal
move_tag_stack <- function(tag_stack, move_mat) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  n_regions <- dim(tag_stack)[1]
  moved_stack <- array(0, dim = dim(tag_stack))
  for(r_to in 1:n_regions) {
    arriving <- 0 # tags arriving in this region, summed over the regions they left
    for(r_from in 1:n_regions) {
      # an age and sex's fraction is recycled over the cohorts, which are the last dimension
      arriving <- arriving + tag_stack[r_from, , , ] * as.vector(move_mat[r_from, r_to, , ])
    } # end r_from loop
    moved_stack[r_to, , , ] <- arriving
  } # end r_to loop

  return(moved_stack)

} # end function

#' Movement of every tag cohort at liberty in a season
#'
#' Moves each cohort at liberty with the season's movement matrix (or its seasonal operator
#' under \code{move_timing = 2}). Under \code{move_timing = 0}, tags are moved first and
#' mortality follows in \code{\link{end_tag_cohort_season}}. Under \code{move_timing = 1},
#' each cohort is survived and then moved. Under \code{move_timing = 2}, cohorts in the same
#' shedding group with the same time at liberty share one seasonal operator.
#'
#' @param tag_avail_cohort List of each cohort's tags.
#' @param cohort_seas_vals List of each cohort's \code{seas_vals}, from
#'   \code{\link{start_tag_cohort_season}}.
#' @param cohorts_at_liberty Cohorts at liberty this season.
#' @param rseas Season index.
#' @param move_seas Movement matrices of the season
#'   \code{[n_pop x region from x region to x n_ages x n_sexes]}.
#' @param rate_seas Movement rates of the season's steps
#'   \code{[n_pop x region from x region to x n_steps x n_ages x n_sexes]}, under \code{move_timing = 2}
#'   (otherwise \code{NULL}); a season not split into steps is one step.
#' @param len_seas Each of the season's steps' share of it (default = \code{1}, the season is one step).
#'   Cohorts released partway through the season take the steps after their release.
#' @param tag_shed_group Shedding group of each cohort, from
#'   \code{\link{get_tag_shed_group}}.
#' @param move_timing,do_recruits_move,expm_nsub Movement settings.
#' @param n_pop,n_regions,n_ages,n_sexes Model dimensions.
#'
#' @return A list with \code{tag_avail_cohort} (moved under \code{move_timing = 0}), and
#'   \code{tag_step_cohort} and \code{tag_int_cohort} (each cohort's tags at the end of the
#'   season and integrated over the season, under \code{move_timing} of \code{1} or
#'   \code{2}).
#' @keywords internal
move_tag_cohorts <- function(tag_avail_cohort,
                             cohort_seas_vals,
                             cohorts_at_liberty,
                             rseas,
                             move_seas,
                             rate_seas,
                             tag_shed_group,
                             move_timing,
                             do_recruits_move,
                             expm_nsub,
                             n_pop,
                             n_regions,
                             n_ages,
                             n_sexes,
                             len_seas = 1) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  n_cohorts <- length(tag_avail_cohort)
  tag_step_cohort <- vector("list", n_cohorts) # tags at the end of the season, by cohort (move_timing 1 and 2)
  tag_int_cohort <- vector("list", n_cohorts) # tags integrated over the season, by cohort (move_timing 2)
  tag_move_ages <- if(do_recruits_move == 0) 2:n_ages else 1:n_ages # ages that move
  n_move_ages <- length(tag_move_ages)

  # move tagged fish around. under move_timing == 0 movement is applied here and mortality follows
  if(move_timing == 0) {

    # setup dimensions to figure out how many cohorts to move
    moving_cohorts <- integer(0)
    for(tc in cohorts_at_liberty) {
      if(cohort_seas_vals[[tc]]$tag_moves) moving_cohorts <- c(moving_cohorts, tc)
    } # end tc loop
    n_moving_cohorts <- length(moving_cohorts)

    for(p in 1:n_pop) {

      # skip if no cohorts to move
      if(n_moving_cohorts == 0) next

      # each moving cohort's tags this season at the ages that move, stacked as regions by ages by sexes by cohorts
      moving_tags <- vector("list", n_moving_cohorts)
      for(k in 1:n_moving_cohorts) {
        tc <- moving_cohorts[k]
        moving_tags[[k]] <- tag_avail_cohort[[tc]][cohort_seas_vals[[tc]]$ry, rseas, p, , tag_move_ages, ]
      } # end k loop
      tag_stack <- array(do.call(c, moving_tags), dim = c(n_regions, n_move_ages, n_sexes, n_moving_cohorts))

      # every moving cohort through the season's movement at once
      moved_stack <- move_tag_stack(tag_stack = tag_stack,
                                    move_mat = array(move_seas[p, , , tag_move_ages, ], dim = c(n_regions, n_regions, n_move_ages, n_sexes)))

      # input the moved tags back into each cohort's array
      for(k in 1:n_moving_cohorts) {
        tc <- moving_cohorts[k]
        tmp_avail_tc <- tag_avail_cohort[[tc]]
        tmp_avail_tc[cohort_seas_vals[[tc]]$ry, rseas, p, , tag_move_ages, ] <- moved_stack[, , , k]
        tag_avail_cohort[[tc]] <- tmp_avail_tc

      } # end k loop
    } # end p loop
  } # end if move_timing == 0

  # under move_timing 1 and 2 the seasonal transition operator does movement and mortality together
  if(move_timing %in% c(1, 2) && n_regions > 1) {
    for(tc in cohorts_at_liberty) {
      tag_step_cohort[[tc]] <- array(0, dim = c(n_pop, n_regions, n_ages, n_sexes))
      if(move_timing == 2) tag_int_cohort[[tc]] <- array(0, dim = c(n_pop, n_regions, n_ages, n_sexes))
    } # end tc loop

    # under 2, the tag cohorts that share a seasonal operator so do the same shedding group and the same time at liberty this season.
    operator_groups <- list() # container
    if(move_timing == 2) {
      ungrouped <- cohorts_at_liberty # cohorts not in a group yet
      while(length(ungrouped) > 0) {
        group_first_tc <- ungrouped[1]
        group_cohorts <- integer(0)
        for(tc in ungrouped) {
          same_shed_group <- tag_shed_group[tc] == tag_shed_group[group_first_tc]
          same_time_at_liberty <- cohort_seas_vals[[tc]]$tag_dur == cohort_seas_vals[[group_first_tc]]$tag_dur
          if(same_shed_group && same_time_at_liberty) group_cohorts <- c(group_cohorts, tc)
        } # end tc loop
        operator_groups[[length(operator_groups) + 1]] <- group_cohorts
        ungrouped <- setdiff(ungrouped, group_cohorts)
      } # end while ungrouped
    } # end if move_timing == 2

    for(p in 1:n_pop) {

      # move_timing == 1, each cohort survived, then the ones that move this season moved
      if(move_timing == 1) {
        moving_cohorts <- integer(0)
        for(tc in cohorts_at_liberty) {
          tags_start <- array(tag_avail_cohort[[tc]][cohort_seas_vals[[tc]]$ry, rseas, p, , , ], dim = c(n_regions, n_ages, n_sexes)) # tags at the start of the season
          tag_Z <- array(cohort_seas_vals[[tc]]$tmp_ZAA[p, , 1, , ], dim = c(n_regions, n_ages, n_sexes)) # total mortality, with shedding
          tag_step_cohort[[tc]][p, , , ] <- tags_start * exp(-tag_Z) # a cohort that does not move is only survived
          if(cohort_seas_vals[[tc]]$tag_moves_seas) moving_cohorts <- c(moving_cohorts, tc)
        } # end tc loop
        n_moving_cohorts <- length(moving_cohorts)

        if(n_moving_cohorts > 0) {

          # each moving cohort's survived tags at the ages that move, stacked as regions by ages by sexes by cohorts
          survived_tags <- vector("list", n_moving_cohorts)
          for(k in 1:n_moving_cohorts) {
            survived_tags[[k]] <- tag_step_cohort[[moving_cohorts[k]]][p, , tag_move_ages, ]
          } # end k loop
          tag_stack <- array(do.call(c, survived_tags), dim = c(n_regions, n_move_ages, n_sexes, n_moving_cohorts))

          # every moving cohort through the season's movement at once
          moved_stack <- move_tag_stack(tag_stack = tag_stack,
                                        move_mat = array(move_seas[p, , , tag_move_ages, ], dim = c(n_regions, n_regions, n_move_ages, n_sexes)))
          for(k in 1:n_moving_cohorts) {
            tag_step_cohort[[moving_cohorts[k]]][p, , tag_move_ages, ] <- moved_stack[, , , k]
          } # end k loop
        }
      } # end if move_timing == 1

      # move_timing == 2, continuous movement, the generator scaled by tag_dur, so a mid-season release diffuses
      # for the same fraction of the season its mortality is scaled by
      if(move_timing == 2) {
        edge <- c(0, cumsum(len_seas)) # each step's start and end, as fractions of the season
        for(group_cohorts in operator_groups) {

          # the group's seasonal operator at each age and sex, from the first cohort's total mortality and time at liberty,
          # for the steps after release, each for its share of the time at liberty
          group_first_tc <- group_cohorts[1]
          n_group_cohorts <- length(group_cohorts)
          from <- 1 - cohort_seas_vals[[group_first_tc]]$tag_frac # share of the season before release
          after <- which(edge[-1] > from + 1e-9)
          len_after <- (edge[after + 1] - pmax(edge[after], from)) / (1 - from)
          step_mat <- array(0, dim = c(n_regions, n_regions, n_ages, n_sexes)) # to the end of the season, [region from, region to]
          int_mat <- array(0, dim = c(n_regions, n_regions, n_ages, n_sexes)) # integrated over the season, [region from, region to]
          for(a in 1:n_ages) {
            for(s in 1:n_sexes) {
              moves <- do_recruits_move == 1 || a > 1
              tmp_rate <- array(if(moves) rate_seas[p, , , , a, s] else 0, c(n_regions, n_regions, length(len_seas))) # [from, to, step]
              tag_seas_operator <- seas_operator_and_integral(Z = cohort_seas_vals[[group_first_tc]]$tmp_ZAA[p,,1,a,s], # total mortality, with shedding
                                                              Q = tmp_rate[, , after], # movement rates of the steps after release
                                                              dur = cohort_seas_vals[[group_first_tc]]$tag_dur, # time at liberty
                                                              expm_nsub = expm_nsub, # matrix exponential substeps
                                                              len = len_after)
              step_mat[, , a, s] <- tag_seas_operator$T
              int_mat[, , a, s] <- t(tag_seas_operator$Integral)
            } # end s loop
          } # end a loop

          # each cohort's tags at the start of the season, stacked as regions by ages by sexes by cohorts
          group_tags <- vector("list", n_group_cohorts)
          for(k in 1:n_group_cohorts) {
            tc <- group_cohorts[k]
            group_tags[[k]] <- tag_avail_cohort[[tc]][cohort_seas_vals[[tc]]$ry, rseas, p, , , ]
          } # end k loop
          tag_stack <- array(do.call(c, group_tags), dim = c(n_regions, n_ages, n_sexes, n_group_cohorts))

          # every cohort in the group through the operator at once, giving tags at the end of the season, and integrated over it
          stepped_stack <- move_tag_stack(tag_stack = tag_stack, move_mat = step_mat)
          integrated_stack <- move_tag_stack(tag_stack = tag_stack, move_mat = int_mat)

          # input back into array
          for(k in 1:n_group_cohorts) {
            tag_step_cohort[[group_cohorts[k]]][p, , , ] <- stepped_stack[, , , k]
            tag_int_cohort[[group_cohorts[k]]][p, , , ] <- integrated_stack[, , , k]
          } # end k loop

        } # end group_cohorts loop
      } # end if move_timing == 2

    } # end p loop
  } # end if move_timing 1 or 2

  return(list(tag_avail_cohort = tag_avail_cohort, tag_step_cohort = tag_step_cohort, tag_int_cohort = tag_int_cohort))

} # end function

#' End of a season for one tag cohort (ageing and recaptures)
#'
#' Applies survival (after movement under \code{move_timing = 0}), moves tags to the next
#' season or the next year and age, applies the state-space numbers at age scalar, and
#' predicts recaptures. A season where the cohort is not at liberty
#' (\code{conv_tag_t_tagging = 0} at release) has no recaptures.
#'
#' @param avail_tc,recap_tc Tags of the cohort \code{[liberty + 1 x n_seas x n_pop x
#'   n_regions x n_ages x n_sexes]} and predicted recaptures \code{[liberty x n_seas x n_pop
#'   x n_regions x n_ages x n_sexes x n_fish_fleets]}.
#' @param seas_vals The cohort's \code{seas_vals}, from
#'   \code{\link{start_tag_cohort_season}}.
#' @param tag_step,tag_int The cohort's tags at the end of the season and integrated over
#'   the season, from \code{\link{move_tag_cohorts}} (\code{NULL} under
#'   \code{move_timing = 0}).
#' @param y,rseas,n_seas Year index, season index and number of seasons.
#' @param reporting_y Tag reporting rates in year \code{y} \code{[n_regions x n_fish_fleets]}.
#' @param NAA_scalar State-space numbers at age scalar
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]}, or \code{NULL}.
#' @param move_timing Order of movement and mortality within a season (\code{0}, \code{1}
#'   or \code{2}), see \code{\link{get_tagging_observation_model}}.
#' @param n_pop,n_regions,n_ages,n_sexes,n_fish_fleets Model dimensions.
#'
#' @return A list with \code{avail_tc} and \code{recap_tc}.
#' @keywords internal
end_tag_cohort_season <- function(avail_tc,
                                  recap_tc,
                                  seas_vals,
                                  tag_step,
                                  tag_int,
                                  y,
                                  rseas,
                                  n_seas,
                                  reporting_y,
                                  NAA_scalar,
                                  move_timing,
                                  n_pop,
                                  n_regions,
                                  n_ages,
                                  n_sexes,
                                  n_fish_fleets) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  ry <- seas_vals$ry
  tmp_ZAA <- seas_vals$tmp_ZAA
  tmp_ret_FAA <- seas_vals$tmp_ret_FAA
  tmp_SAA <- seas_vals$tmp_SAA

  # post-season tag numbers, before the ageing shift (from move_tag_cohorts under move_timing 1 and 2)
  if(move_timing == 0 || n_regions == 1) { # move then mortality
    tag_step <- array(avail_tc[ry, rseas, , , , ] * tmp_SAA[,,1,,], dim = c(n_pop, n_regions, n_ages, n_sexes))
  }

  # Apply mortality and ageing to tagged fish
  if(rseas < n_seas) {

    # Season mortality within a given year, advance to next season same year/age
    avail_tc[ry, rseas + 1, , , , ] <- tag_step

    # State-space numbers at age rescale tag cohorts at a within-year boundary too
    if(!is.null(NAA_scalar) && y <= dim(NAA_scalar)[3]) {
      avail_tc[ry, rseas + 1, , , , ] <-
        avail_tc[ry, rseas + 1, , , , ] * NAA_scalar[,,y,rseas + 1,,]
    }

  } else {

    # End of year mortality and age advancement (end of season)
    avail_tc[ry + 1, 1, , , 2:n_ages, ] <- tag_step[,,1:(n_ages - 1),]

    # Accumulate plus group
    avail_tc[ry + 1, 1, , , n_ages, ] <-
      avail_tc[ry + 1, 1, , , n_ages, ] + tag_step[,,n_ages,]

    # State-space numbers at age rescale tag cohorts as well if applied. The factor is
    # indexed by the calendar year the cohort has reached, not by its years at liberty.
    if(!is.null(NAA_scalar) && (y + 1) <= dim(NAA_scalar)[3]) {
      avail_tc[ry + 1, 1, , , 2:n_ages, ] <-
        avail_tc[ry + 1, 1, , , 2:n_ages, ] * NAA_scalar[,,y + 1,1,2:n_ages,]
    }
  }

  # Apply Baranov's to get predicted recaptures. a cohort at liberty for none of the season (released at its end)
  # catches nothing, where F / Z would be 0 / 0
  if(seas_vals$tag_frac > 0) {
    for(p in 1:n_pop) {

      # spatial Baranov, where tags redistribute among regions while being caught, so recaptures use the season-integrated tag abundance
      for(f in 1:n_fish_fleets) {
        if(move_timing == 2) {
          tmp_ret_FAA_slice <- array(tmp_ret_FAA[p,,1,,,f], dim = c(n_regions, n_ages, n_sexes))
          tag_int_p <- array(tag_int[p,,,], dim = c(n_regions, n_ages, n_sexes))
          recap_tc[ry,rseas,p,,,,f] <- reporting_y[,f] * tmp_ret_FAA_slice * tag_int_p
        } else {
          recap_tc[ry,rseas,p,,,,f] <- reporting_y[,f] *
            (tmp_ret_FAA[p,,1,,,f] / tmp_ZAA[p,,1,,]) *
            avail_tc[ry,rseas,p,,,] *
            (1 - tmp_SAA[p,,1,,])
        }
      } # end f loop
    } # end p loop
  } # end if at liberty this season

  return(list(avail_tc = avail_tc, recap_tc = recap_tc))

} # end function

# Tagging Observation Model -------------------------------------------------

#' Tagging observation model
#'
#' Follows each conventional tag cohort through release, movement, mortality and ageing, and
#' predicts recaptures in every recapture year and season. Called from the objective when any
#' fleet has tagging data, after selectivity, movement, mortality and numbers at age have
#' been computed. Cohorts are followed by calendar year, so cohorts at liberty in a season
#' share that season's movement matrix.
#'
#' @param n_fish_fleets,n_regions,n_conv_tag_cohorts,n_yrs,n_seas,n_pop,n_ages,n_sexes
#'   Model dimensions.
#' @param conv_tag_fish_reporting_blocks Reporting rate block of each year
#'   \code{[n_regions x n_yrs x n_fish_fleets]}.
#' @param conv_tag_fish_reporting_pars Tag reporting rates
#'   \code{[n_regions x n_blocks x n_fish_fleets]}, logit scale.
#' @param conv_tag_fish_reporting Empty array for the reporting rates
#'   \code{[n_regions x n_yrs x n_fish_fleets]}, returned filled on the natural scale.
#' @param conv_tag_release_indicator Release region, year and season of each cohort
#'   \code{[n_conv_tag_cohorts x 3]}.
#' @param conv_tag_max_liberty Maximum number of years a cohort is followed.
#' @param use_conv_fish_tagging Whether each fishery fleet has tagging data (\code{0} or
#'   \code{1}), of length \code{n_fish_fleets}.
#' @param Fmort Fishing mortality \code{[n_regions x n_yrs x n_seas x n_fish_fleets]}.
#' @param fish_sel Fishery selectivity
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]}.
#' @param ret_sel Retention, the same dimensions as \code{fish_sel}.
#' @param dmr Discard mortality rate \code{[n_regions x n_yrs x n_seas x n_fish_fleets]}.
#' @param natmort Natural mortality at age
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]}.
#' @param seasdur Season durations, as fractions of a year.
#' @param ln_conv_tag_shed Tag shedding rate of each cohort, log scale.
#' @param conv_tag_t_tagging Fraction of the release season remaining at release for each
#'   cohort (\code{1} is released at the start of the season).
#' @param conv_tagged_fish Tag releases of each cohort, passed to
#'   \code{\link{release_conv_tag_attr}}.
#' @param conv_fish_tag_attr Which dimensions are recorded at release for each cohort, see
#'   \code{\link{release_conv_tag_attr}}.
#' @param conv_tag_release_platform Release platform of each cohort, see
#'   \code{\link{release_conv_tag_attr}}.
#' @param srv_sel Survey selectivity
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_srv_fleets]}, used
#'   when releases are apportioned by a survey.
#' @param NAA_bef Numbers at age before movement
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]}, used to apportion
#'   releases.
#' @param ln_init_conv_tag_mort Initial tag-induced mortality of each cohort, log scale.
#' @param do_recruits_move Whether recruits move (\code{0} or \code{1}).
#' @param Movement Movement matrices
#'   \code{[n_pop x region from x region to x n_yrs x n_seas x n_ages x n_sexes]}.
#' @param conv_tag_fish_avail Empty array for tags available for recapture
#'   \code{[liberty + 1 x n_seas x n_conv_tag_cohorts x n_pop x n_regions x n_ages x
#'   n_sexes]}.
#' @param pred_conv_tag_fish_recap Empty array for predicted recaptures
#'   \code{[liberty x n_seas x n_conv_tag_cohorts x n_pop x n_regions x n_ages x n_sexes x
#'   n_fish_fleets]}.
#' @param Mrate Instantaneous movement rates, the same dimensions as \code{Movement}
#'   (default = \code{NULL}). Only used when \code{move_timing = 2}.
#' @param move_steps The steps, with each one's season (\code{seas}), share of its season (\code{len}) and rates
#'   (\code{Mrate}, laid out as \code{Mrate} with the steps in place of the seasons) (default = \code{NULL}, each
#'   season one step at \code{Mrate}).
#' @param move_timing Order of movement and mortality within a season (default = \code{0}).
#'   Options:
#'   \itemize{
#'     \item \code{0}: Movement, then mortality
#'     \item \code{1}: Mortality, then movement
#'     \item \code{2}: Both together, through the matrix exponential
#'   }
#' @param expm_nsub How the matrix exponential is evaluated under \code{move_timing = 2},
#'   see \code{\link{mat_exp}} (default = \code{0}, exact).
#' @param NAA_scalar Scalar the state-space numbers at age applied to the deterministic
#'   prediction \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]}, one where it
#'   did not apply (default = \code{NULL}). Tagged fish are part of the population, so every
#'   cohort takes the same scalar. \code{NULL} keeps tags on the deterministic trajectory,
#'   which is only correct when the state is turned off.
#' @param conv_tag_shed_map Map of \code{ln_conv_tag_shed} for each cohort (\code{NA} where
#'   fixed), see \code{\link{get_tag_shed_group}} (default = \code{NULL}, every cohort in its
#'   own group).
#'
#' @return A list with \code{conv_tag_fish_reporting}, \code{conv_tag_fish_avail} and
#'   \code{pred_conv_tag_fish_recap}.
#'
#' @keywords internal
#' @import RTMB
get_tagging_observation_model <- function(
  n_fish_fleets,
  n_regions,
  n_conv_tag_cohorts,
  n_yrs,
  n_seas,
  n_pop,
  n_ages,
  n_sexes,
  conv_tag_fish_reporting_blocks,
  conv_tag_fish_reporting_pars,
  conv_tag_fish_reporting,
  conv_tag_release_indicator,
  conv_tag_max_liberty,
  use_conv_fish_tagging,
  Fmort,
  fish_sel,
  ret_sel,
  dmr,
  natmort,
  seasdur,
  ln_conv_tag_shed,
  conv_tag_t_tagging,
  conv_tagged_fish,
  conv_fish_tag_attr,
  conv_tag_release_platform,
  srv_sel,
  NAA_bef,
  ln_init_conv_tag_mort,
  do_recruits_move,
  Movement,
  conv_tag_fish_avail,
  pred_conv_tag_fish_recap,
  Mrate = NULL,
  move_steps = NULL,
  move_timing = 0,
  expm_nsub = 0,
  NAA_scalar = NULL,
  conv_tag_shed_map = NULL
) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  if(is.null(move_steps)) move_steps <- list(seas = seq_len(n_seas), len = rep(1, n_seas), Mrate = Mrate) # each season one step

  # Set up tag reporting rates
  for(f in 1:n_fish_fleets) {
    for(r in 1:n_regions) {
      conv_tagrep_blk_idx <- conv_tag_fish_reporting_blocks[r,,f]  # Get all blocks for this region
      conv_tag_fish_reporting[r,,f] <- RTMB::plogis(conv_tag_fish_reporting_pars[r,conv_tagrep_blk_idx,f])  # inverse logit transform
    } # end r loop
  } # end f loop

  # Mortality at a given year and season is the same for every cohort at liberty
  # then, so it is worked out once per year and season and read back below.
  tag_mort <- vector("list", n_yrs * n_seas)
  for(tc in 1:n_conv_tag_cohorts) {
    ty <- conv_tag_release_indicator[tc,2]
    for(ry in 1:min(conv_tag_max_liberty, n_yrs - ty + 1)) {
      y <- ty + ry - 1
      for(rseas in 1:n_seas) {
        idx <- (y - 1) * n_seas + rseas
        if(is.null(tag_mort[[idx]])) {
          tag_mort[[idx]] <- get_tag_mort(
            y = y,
            rseas = rseas,
            n_pop = n_pop,
            n_regions = n_regions,
            n_ages = n_ages,
            n_sexes = n_sexes,
            n_fish_fleets = n_fish_fleets,
            use_conv_fish_tagging = use_conv_fish_tagging,
            Fmort = Fmort,
            fish_sel = fish_sel,
            ret_sel = ret_sel,
            dmr = dmr,
            natmort = natmort,
            seasdur = seasdur
          )
        }
      } # end rseas loop
    } # end ry loop
  } # end tc loop

  # Cohort specific containers
  tag_avail_cohort <- vector("list", n_conv_tag_cohorts)
  tag_recap_cohort <- vector("list", n_conv_tag_cohorts)
  for(tc in 1:n_conv_tag_cohorts) {
    tag_avail_cohort[[tc]] <- array(0, dim = c(conv_tag_max_liberty + 1, n_seas, n_pop, n_regions, n_ages, n_sexes))
    tag_recap_cohort[[tc]] <- array(0, dim = c(conv_tag_max_liberty, n_seas, n_pop, n_regions, n_ages, n_sexes, n_fish_fleets))
  } # end tc loop

  # cohorts that share a shedding rate, and so a seasonal operator under move_timing == 2
  tag_shed_group <- get_tag_shed_group(conv_tag_shed_map, ln_conv_tag_shed)

  # Cohorts are followed calendar year by calendar year, each season in three steps the simulation shares
  # (generate_fishery_conv_tags_recap), which are each cohort's mortality and release, every cohort's movement together, then
  # each cohort's ageing and recaptures
  for(y in 1:n_yrs) {
    for(rseas in 1:n_seas) {

      cohorts_at_liberty <- get_tag_cohorts_at_liberty(y, rseas, conv_tag_release_indicator, conv_tag_max_liberty)
      if(length(cohorts_at_liberty) == 0) next

      # get fishing and natural mortality
      mort <- tag_mort[[(y - 1) * n_seas + rseas]]
      cohort_seas_vals <- vector("list", n_conv_tag_cohorts) # each cohort's values this season

      # Mortality and release, cohort by cohort
      for(tc in cohorts_at_liberty) {

        tr <- conv_tag_release_indicator[tc,1] # extract tag release region
        ty <- conv_tag_release_indicator[tc,2] # extract tag release year
        tseas <- conv_tag_release_indicator[tc,3] # extract tag release season
        ry <- y - ty + 1 # years at liberty

        # apportion tagged fish out to appropriate dimensions if necessary, in the release season
        tmp_tagged_fish <- NULL
        if(ry == 1 && rseas == tseas) {
          tmp_tagged_fish <- release_conv_tag_attr(array(conv_tagged_fish[tc, , , ], dim = c(n_pop, n_ages, n_sexes)),
                                                  conv_fish_tag_attr[tc],
                                                  conv_tag_release_platform[tc,],
                                                  srv_sel, fish_sel, NAA_bef,
                                                  ty, tseas, tr, n_pop,
                                                  n_ages, n_sexes)
        }

        season_start <- start_tag_cohort_season(avail_tc = tag_avail_cohort[[tc]], # this cohort's tags
                                                tagged_fish = tmp_tagged_fish, # released fish, release season only
                                                mort = mort, # fishing and natural mortality this season
                                                ry = ry, # years at liberty
                                                rseas = rseas, # season
                                                tr = tr, # release region
                                                tseas = tseas, # release season
                                                ln_conv_tag_shed_tc = ln_conv_tag_shed[tc], # shedding rate
                                                conv_tag_t_tagging_tc = conv_tag_t_tagging[tc], # share of the release season left
                                                ln_init_conv_tag_mort_tc = ln_init_conv_tag_mort[tc], # tag induced mortality
                                                seasdur = seasdur, # season durations
                                                move_timing = move_timing, # movement timing
                                                n_pop = n_pop,
                                                n_ages = n_ages,
                                                n_sexes = n_sexes)
        tag_avail_cohort[[tc]] <- season_start$avail_tc
        cohort_seas_vals[[tc]] <- season_start$seas_vals
      } # end tc loop

      # Movement, every cohort at liberty together
      move_seas <- array(Movement[,,,y,rseas,,], dim = c(n_pop, n_regions, n_regions, n_ages, n_sexes))
      step_idx <- which(move_steps$seas == rseas) # the season's steps (one when it is not split)
      if(move_timing == 2) {
        rate_seas <- array(move_steps$Mrate[,,,y,step_idx,,], dim = c(n_pop, n_regions, n_regions, length(step_idx), n_ages, n_sexes))
      } else {
        rate_seas <- NULL
      }
      moved <- move_tag_cohorts(tag_avail_cohort = tag_avail_cohort, # each cohort's tags
                                cohort_seas_vals = cohort_seas_vals, # each cohort's values this season
                                cohorts_at_liberty = cohorts_at_liberty, # cohorts at liberty this season
                                rseas = rseas, # season
                                move_seas = move_seas, # movement matrices this season
                                rate_seas = rate_seas, # movement rates this season (move_timing 2)
                                len_seas = move_steps$len[step_idx], # each of the season's steps' share of it
                                tag_shed_group = tag_shed_group, # shedding groups
                                move_timing = move_timing, # movement timing
                                do_recruits_move = do_recruits_move, # whether age one moves
                                expm_nsub = expm_nsub, # matrix exponential substeps
                                n_pop = n_pop,
                                n_regions = n_regions,
                                n_ages = n_ages,
                                n_sexes = n_sexes)
      tag_avail_cohort <- moved$tag_avail_cohort

      # Survival, ageing and recaptures, cohort by cohort
      reporting_y <- array(conv_tag_fish_reporting[,y,], dim = c(n_regions, n_fish_fleets))
      for(tc in cohorts_at_liberty) {
        season_end <- end_tag_cohort_season(avail_tc = tag_avail_cohort[[tc]], # this cohort's tags
                                            recap_tc = tag_recap_cohort[[tc]], # this cohort's recaptures
                                            seas_vals = cohort_seas_vals[[tc]], # this cohort's values this season
                                            tag_step = moved$tag_step_cohort[[tc]], # tags at the end of the season
                                            tag_int = moved$tag_int_cohort[[tc]], # tags integrated over the season
                                            y = y, # year
                                            rseas = rseas, # season
                                            n_seas = n_seas, # number of seasons
                                            reporting_y = reporting_y, # reporting rates this year
                                            NAA_scalar = NAA_scalar, # state-space numbers at age factor
                                            move_timing = move_timing, # movement timing
                                            n_pop = n_pop,
                                            n_regions = n_regions,
                                            n_ages = n_ages,
                                            n_sexes = n_sexes,
                                            n_fish_fleets = n_fish_fleets)
        tag_avail_cohort[[tc]] <- season_end$avail_tc
        tag_recap_cohort[[tc]] <- season_end$recap_tc
      } # end tc loop

    } # end rseas loop
  } # end y loop

  # Store each cohort's tags and predicted recaptures
  for(tc in 1:n_conv_tag_cohorts) {
    conv_tag_fish_avail[,,tc,,,,] <- tag_avail_cohort[[tc]]
    pred_conv_tag_fish_recap[,,tc,,,,,] <- tag_recap_cohort[[tc]]
  } # end tc loop

  return(list(conv_tag_fish_reporting = conv_tag_fish_reporting,
              conv_tag_fish_avail = conv_tag_fish_avail,
              pred_conv_tag_fish_recap = pred_conv_tag_fish_recap))

} # end function
#' Apportion tag releases to population, age and sex
#'
#' Tag releases recorded at less than full resolution are spread to
#' \code{[n_pop x n_ages x n_sexes]} with weights from the release platform, which are numbers at age
#' under \code{"population"}, or numbers at age times fishery or survey selectivity, all at
#' the release region, year and season. The weights are normalized within the recorded
#' dimensions, so the totals of \code{tagged_fish} along each recorded dimension are kept.
#' For example, with only age recorded, the totals by age are kept and tags are spread over
#' population and sex. \code{tagged_fish} is returned unchanged when all dimensions are
#' recorded (\code{tag_attr = "p_a_s"}).
#'
#' @param tagged_fish Tag releases of one cohort, with dimensions that are not recorded
#'   collapsed to index 1.
#' @param tag_attr Which dimensions are recorded at release, built from \code{"p"}
#'   (population), \code{"a"} (age) and \code{"s"} (sex) joined by underscores, or
#'   \code{"none"}. See \code{\link{Setup_Mod_Tagging}}.
#' @param tag_release_platform Release platform and fleet, a character vector of length 2.
#'   The platform is \code{"population"}, \code{"fishery"} or \code{"survey"}, and the fleet
#'   index is a string (\code{NA} under \code{"population"}).
#' @param srv_sel Survey selectivity
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_srv_fleets]}, used
#'   under \code{"survey"}.
#' @param fish_sel Fishery selectivity
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]}, used
#'   under \code{"fishery"}.
#' @param NAA Numbers at age before movement
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]}.
#' @param ty,tseas,tr Release year, season and region indices of the cohort.
#' @param n_pop,n_ages,n_sexes Model dimensions.
#'
#' @return Tag releases \code{[n_pop x n_ages x n_sexes]}.
#'
#' @keywords internal
release_conv_tag_attr <- function(tagged_fish,
                                  tag_attr,
                                  tag_release_platform,
                                  srv_sel,
                                  fish_sel,
                                  NAA,
                                  ty,
                                  tseas,
                                  tr,
                                  n_pop,
                                  n_ages,
                                  n_sexes
) {

  "c" = RTMB::ADoverload("c")
  "[<-" = RTMB::ADoverload("[<-")

  # Keep the original collapsed input for safe indexing into attended dims.
  tagged_fish_orig <- tagged_fish

  # get tagging attributes
  attr_parts = strsplit(tag_attr, "_")[[1]]
  attended_p = "p" %in% attr_parts
  attended_a = "a" %in% attr_parts
  attended_s = "s" %in% attr_parts

  # return tagged_fish (reshaped to full dims) if p_a_s, all dims attended,
  # no apportionment needed
  if(attended_p && attended_a && attended_s) {
    return(array(tagged_fish, dim = c(n_pop, n_ages, n_sexes)))
  }

  # get platform and fleet release
  platform = tag_release_platform[1]
  fleet = as.integer(tag_release_platform[2])

  # Get raw tag apportionment weights [n_pop, n_ages, n_sexes]
  weights = if(platform == "population") {
    array(NAA[, tr, ty, tseas, , ], dim = c(n_pop, n_ages, n_sexes))
  } else if(platform == "fishery") {
    NAA_slice = array(NAA[, tr, ty, tseas, , ], dim = c(n_pop, n_ages, n_sexes))
    wt = array(0, dim = c(n_pop, n_ages, n_sexes))
    for(p in 1:n_pop) {
      sel_slice = array(fish_sel[p, tr, ty, tseas, , , fleet], dim = c(n_ages, n_sexes))
      wt[p,,] = NAA_slice[p,,] * sel_slice
    } # end p loop
    wt
  } else if(platform == "survey") {
    NAA_slice = array(NAA[, tr, ty, tseas, , ], dim = c(n_pop, n_ages, n_sexes))
    wt = array(0, dim = c(n_pop, n_ages, n_sexes))
    for(p in 1:n_pop) {
      sel_slice = array(srv_sel[p, tr, ty, tseas, , , fleet], dim = c(n_ages, n_sexes))
      wt[p,,] = NAA_slice[p,,] * sel_slice
    } # end p loop
    wt
  }

  # normalize weights within attended dims. the denominator sums over unattended dims only,
  # which preserves totals within each attended dim combination
  norm_weights = array(0, dim = c(n_pop, n_ages, n_sexes))
  for(p in seq_len(n_pop)) {
    for(a in seq_len(n_ages)) {
      for(s in seq_len(n_sexes)) {
        denom = 0
        for(pp in seq_len(n_pop)) {
          for(aa in seq_len(n_ages)) {
            for(ss in seq_len(n_sexes)) {
              same_p = !attended_p || pp == p
              same_a = !attended_a || aa == a
              same_s = !attended_s || ss == s
              if(same_p && same_a && same_s) denom = denom + weights[pp, aa, ss]
            } # end ss loop
          } # end aa loop
        } # end pp loop
        norm_weights[p, a, s] = weights[p, a, s] / denom
      } # end s loop
    } # end a loop
  } # end p loop

  # look up the matching cell in the original collapsed input, using index 1 for any unattended dim,
  # since those are collapsed to size 1 in tagged_fish_orig, and the loop index otherwise
  out = array(0, dim = c(n_pop, n_ages, n_sexes))
  for(p in seq_len(n_pop)) {
    for(a in seq_len(n_ages)) {
      for(s in seq_len(n_sexes)) {
        pop_idx = if(attended_p) p else 1
        age_idx = if(attended_a) a else 1
        sex_idx = if(attended_s) s else 1
        out[p, a, s] = tagged_fish_orig[pop_idx, age_idx, sex_idx] * norm_weights[p, a, s]
      } # end s loop
    } # end a loop
  } # end p loop

  return(out)

} # end function
