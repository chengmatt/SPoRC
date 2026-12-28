# Stage 2 of 3: objective function
#
# Tag recapture likelihood assembly, with the same split between evaluation and one step ahead
# residual tracking as the composition likelihoods.

#' Conventional tagging likelihood
#'
#' Computes the negative log-likelihood of conventional tagging data, looping over tag
#' cohorts, recapture years, seasons, fleets and the population, region, age and sex
#' pools.
#'
#' A small constant (\code{addtotag}) is added to the predicted recaptures, and to the
#' observed recaptures and the tags released where there are any, so a count of zero stays
#' zero. A count of zero adds its predicted recaptures under the Poisson (\code{0}) and
#' \code{theta * log(1 + mu / theta)} under the negative binomial (\code{1}). Under the
#' multinomial and Dirichlet-multinomial (\code{2} to \code{5}), a count of zero is fit
#' through the predicted proportions, which are taken over every cell, and its own term is
#' zero. A cohort with no tags released adds nothing under \code{2} and \code{4}, and an
#' event with no recaptures adds nothing under \code{3} and \code{5}.
#'
#' A cell with no recaptures where the model predicts exactly zero gets no constant and adds
#' nothing (e.g., an age a tag cohort cannot be yet). A recapture where the model predicts
#' none is fit through the constant. With \code{addtotag = 0} it has a likelihood of zero,
#' so the function stops and names the tag cohort.
#'
#' @param n_conv_tag_cohorts Number of conventional tag cohorts.
#' @param conv_tag_release_indicator Release region, year and season of each cohort.
#' @param conv_tag_max_liberty Maximum years at liberty evaluated.
#' @param n_yrs Number of years.
#' @param n_seas Number of seasons.
#' @param conv_tag_mixing_period Number of seasons at liberty before tags are fit.
#' @param n_fish_fleets Number of fishery fleets.
#' @param use_conv_fish_tagging Whether each fleet has conventional tagging data (\code{0}
#'   or \code{1}).
#' @param n_conv_tag_pop_pool Number of population pools.
#' @param n_regions Number of regions.
#' @param n_conv_tag_age_pool Number of age pools.
#' @param n_conv_tag_sex_pool Number of sex pools.
#' @param conv_tag_pop_pool List of the populations in each pool.
#' @param conv_tag_age_pool List of the ages in each pool.
#' @param conv_tag_sex_pool List of the sexes in each pool.
#' @param conv_fish_tag_like Tag recapture likelihood: \code{0} = Poisson, \code{1} =
#'   negative binomial, \code{2} = multinomial (release conditioned), \code{3} =
#'   multinomial (recapture conditioned), \code{4} = Dirichlet-multinomial (release
#'   conditioned), \code{5} = Dirichlet-multinomial (recapture conditioned).
#' @param conv_fish_tag_nLL Negative log-likelihood array, filled here.
#' @param obs_conv_tag_fish_recap Observed recaptures.
#' @param pred_conv_tag_fish_recap Predicted recaptures.
#' @param addtotag Small constant added so that zeros can be fit. Can be \code{0}.
#' @param ln_conv_fish_tag_theta Log overdispersion for the negative binomial and
#'   Dirichlet-multinomial.
#' @param conv_tagged_fish Numbers of tagged fish released.
#' @param zero_init Whether \code{conv_fish_tag_nLL} is set to zero first
#'   (default = \code{TRUE}).
#'
#' @returns Updated \code{conv_fish_tag_nLL}.
#' @keywords internal
get_conv_tag_likelihoods <- function(n_conv_tag_cohorts,
                                     conv_tag_release_indicator,
                                     conv_tag_max_liberty,
                                     n_yrs,
                                     n_seas,
                                     conv_tag_mixing_period,
                                     n_fish_fleets,
                                     use_conv_fish_tagging,
                                     n_conv_tag_pop_pool,
                                     n_regions,
                                     n_conv_tag_age_pool,
                                     n_conv_tag_sex_pool,
                                     conv_tag_pop_pool,
                                     conv_tag_age_pool,
                                     conv_tag_sex_pool,
                                     conv_fish_tag_like,
                                     conv_fish_tag_nLL,
                                     obs_conv_tag_fish_recap,
                                     pred_conv_tag_fish_recap,
                                     addtotag,
                                     ln_conv_fish_tag_theta,
                                     conv_tagged_fish,
                                     zero_init = TRUE) {

  "c"   <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  nLL_dim = dim(conv_fish_tag_nLL)
  if(zero_init) {
    conv_fish_tag_nLL = RTMB::AD(as.vector(conv_fish_tag_nLL) * 0)
  } else {
    conv_fish_tag_nLL = RTMB::AD(as.vector(conv_fish_tag_nLL))
  }
  dim(conv_fish_tag_nLL) = nLL_dim

  # recaptures pooled into the cells that are fit, [liberty, season, cohort, region, sex pool, age pool, pop pool, fleet]
  obs_pooled = pool_conv_tag_recap(recap = obs_conv_tag_fish_recap,
                                   pop_pool = conv_tag_pop_pool,
                                   age_pool = conv_tag_age_pool,
                                   sex_pool = conv_tag_sex_pool,
                                   n_pop_pool = n_conv_tag_pop_pool,
                                   n_age_pool = n_conv_tag_age_pool,
                                   n_sex_pool = n_conv_tag_sex_pool)
  pred_pooled = pool_conv_tag_recap(recap = pred_conv_tag_fish_recap,
                                    pop_pool = conv_tag_pop_pool,
                                    age_pool = conv_tag_age_pool,
                                    sex_pool = conv_tag_sex_pool,
                                    n_pop_pool = n_conv_tag_pop_pool,
                                    n_age_pool = n_conv_tag_age_pool,
                                    n_sex_pool = n_conv_tag_sex_pool)
  tag_fleets = which(use_conv_fish_tagging[1:n_fish_fleets] == 1) # fleets with tagging data

  # small constant added to the predicted recaptures, and to the observed recaptures where there is one, so a count of
  # zero stays zero. a cell with no recaptures that is predicted as exactly zero gets none, so it adds nothing
  cell_has_recap = obs_conv_tag_fish_recap > 0
  cell_gets_constant = cell_has_recap | ad_value(pred_conv_tag_fish_recap) != 0

  # the constant is added after pooling, once for each cell pooled that takes it
  n_has_recap = pool_conv_tag_recap(recap = cell_has_recap * 1,
                                    pop_pool = conv_tag_pop_pool,
                                    age_pool = conv_tag_age_pool,
                                    sex_pool = conv_tag_sex_pool,
                                    n_pop_pool = n_conv_tag_pop_pool,
                                    n_age_pool = n_conv_tag_age_pool,
                                    n_sex_pool = n_conv_tag_sex_pool)
  n_gets_constant = pool_conv_tag_recap(recap = cell_gets_constant * 1,
                                        pop_pool = conv_tag_pop_pool,
                                        age_pool = conv_tag_age_pool,
                                        sex_pool = conv_tag_sex_pool,
                                        n_pop_pool = n_conv_tag_pop_pool,
                                        n_age_pool = n_conv_tag_age_pool,
                                        n_sex_pool = n_conv_tag_sex_pool)
  obs_pooled = obs_pooled + n_has_recap * addtotag
  pred_pooled = pred_pooled + n_gets_constant * addtotag

  # cells with a recapture where the model predicts none, which has a likelihood of zero. only when no constant is added
  recap_not_predicted = obs_pooled > 0 & ad_value(pred_pooled) == 0

  for(tc in 1:n_conv_tag_cohorts) {

    # set up tagging cohort indexing
    ty = conv_tag_release_indicator[tc,2] # extract tag release year
    tseas = conv_tag_release_indicator[tc,3] # extract tag release season

    for(ry in 1:min(conv_tag_max_liberty, n_yrs - ty + 1)) { # loop through recapture years
      for(rseas in 1:n_seas) { # loop through recapture seasons

        # Dealing with tag mixing (not fitting to tags liberty < mixing period)
        # Skip seasons before release in the first year at liberty
        if(ry == 1 && rseas < tseas) next
        # Total seasonal time steps since release
        total_seas_at_liberty = (ry - 1) * n_seas + (rseas - tseas + 1)
        # Skip if within mixing period (in seasonal units)
        if(total_seas_at_liberty < conv_tag_mixing_period) next

        # the fit could not start from a recapture the model does not allow, so say where it is
        if(any(recap_not_predicted[ry,rseas,tc,1:n_regions,,,,tag_fleets], na.rm = TRUE)) {
          stop("Tag cohort ", tc, " has a recapture in year at liberty ", ry, ", season ", rseas,
               ", where the predicted recaptures are zero.")
        }

        # Poisson or Negative Binomial, one term per pooled cell
        if(conv_fish_tag_like %in% c(0, 1)) {
          for(f in tag_fleets) {
            for(r in 1:n_regions) {

              # this region and fleet's pooled cells, in population, age and sex pool order
              obs_cells = as.vector(obs_pooled[ry,rseas,tc,r,,,,f])
              pred_cells = as.vector(pred_pooled[ry,rseas,tc,r,,,,f])
              has_recap = obs_cells > 0 # cells with a recapture

              # Poisson likelihood. a count of zero adds its predicted recaptures
              if(conv_fish_tag_like == 0) {
                cell_nLL = c(pred_cells[!has_recap],
                             -dpois_noint(obs_cells[has_recap], pred_cells[has_recap], give_log = TRUE))
              } # end if poisson likelihood

              # Negative binomial likelihood. a count of zero adds theta * log(1 + mu / theta)
              if(conv_fish_tag_like == 1) {
                theta = exp(ln_conv_fish_tag_theta) # size
                log_mu = log(pred_cells[has_recap]) # log mu
                log_var_minus_mu = 2 * log_mu - ln_conv_fish_tag_theta # log var minus mu
                cell_nLL = c(theta * log(1 + pred_cells[!has_recap] / theta),
                             -dnbinom_robust_noint(
                               x = obs_cells[has_recap],
                               log_mu = log_mu,
                               log_var_minus_mu = log_var_minus_mu,
                               give_log = TRUE
                             ))
              } # end if for negative binomial likelihood

              # every pool contributes a term to this region and fleet, added in turn
              conv_fish_tag_nLL[ry,rseas,tc,r,f] = sum(c(conv_fish_tag_nLL[ry,rseas,tc,r,f], cell_nLL))

            } # end r loop
          } # end f loop
        } # end if count likelihood

        # # Release Conditioned for Multinomial or Dirichlet-Multinomial
        if(conv_fish_tag_like %in% c(2, 4)) {

          # number of tags released for a given tag cohort, with the constant where fish were tagged
          tmp_n_tags_released = sum(conv_tagged_fish[tc,,,] + (conv_tagged_fish[tc,,,] > 0) * addtotag)
          conv_fish_tag_nLL[ry,rseas,tc,1,1] = 0 # a cohort with no tags released adds nothing

          if(tmp_n_tags_released > 0) {

            # recaptured individuals, one cell per fleet, pool and region
            tmp_pred_c_all = as.vector(pred_pooled[ry,rseas,tc,1:n_regions,,,,tag_fleets]) / tmp_n_tags_released
            tmp_obs_c_all = as.vector(obs_pooled[ry,rseas,tc,1:n_regions,,,,tag_fleets]) / tmp_n_tags_released

            tmp_pred = c(tmp_pred_c_all, 1 - sum(tmp_pred_c_all))
            tmp_obs = c(tmp_obs_c_all, 1 - sum(tmp_obs_c_all))

            # a count of zero has a term of exactly zero, so the sums take the cells with a recapture and the last cell
            # (tags not recaptured). proportions are still over every cell
            cells_fit = c(which(tmp_obs_c_all > 0), length(tmp_obs))

            if(conv_fish_tag_like == 2) {
              conv_fish_tag_nLL[ry,rseas,tc,1,1] = -tmp_n_tags_released * sum(tmp_obs[cells_fit] * log(tmp_pred[cells_fit]))
            }

            if(conv_fish_tag_like == 4) {
              conv_fish_tag_nLL[ry,rseas,tc,1,1] =
              -1 * ddirmult(
                obs = tmp_obs[cells_fit],
                pred = tmp_pred[cells_fit],
                Ntotal = tmp_n_tags_released,
                ln_theta = ln_conv_fish_tag_theta,
                TRUE
              )
            }

          } # end if tags were released

        } # end release conditioned

        # Recapture Conditioned (Multinomial or Dirichlet-Multinomial)
        if(conv_fish_tag_like %in% c(3,5)) {

          # recaptured individuals, one cell per fleet, pool and region
          tmp_pred_all = as.vector(pred_pooled[ry,rseas,tc,1:n_regions,,,,tag_fleets])
          tmp_obs_all = as.vector(obs_pooled[ry,rseas,tc,1:n_regions,,,,tag_fleets])

          # the total is the recaptures in the cells fit, so a fleet that reports no tags adds none to it
          tmp_n_tags_recap = sum(tmp_obs_all)
          conv_fish_tag_nLL[ry,rseas,tc,1,1] = 0 # an event with no recaptures adds nothing

          if(tmp_n_tags_recap > 0) {

            tmp_pred_all = tmp_pred_all / sum(tmp_pred_all)
            tmp_obs_all = tmp_obs_all / tmp_n_tags_recap

            # a count of zero has a term of exactly zero, so the sums take the cells with a recapture. proportions are
            # still over every cell
            cells_fit = which(tmp_obs_all > 0)

            if(conv_fish_tag_like == 3) {
              conv_fish_tag_nLL[ry,rseas,tc,1,1] =
              -1 * tmp_n_tags_recap * sum(tmp_obs_all[cells_fit] * log(tmp_pred_all[cells_fit]))
            }

            if(conv_fish_tag_like == 5) {
              conv_fish_tag_nLL[ry,rseas,tc,1,1] =
              -1 * ddirmult(
                obs = tmp_obs_all[cells_fit],
                pred = tmp_pred_all[cells_fit],
                Ntotal = tmp_n_tags_recap,
                ln_theta = ln_conv_fish_tag_theta,
                TRUE
              )
            }

          } # end if there were recaptures

        } # end recapture conditioned

      } # end rseas
    } # end ry

  } # end tc

  return(conv_fish_tag_nLL)

} # end function


# Tag Likelihood Helpers ----------------------------------------------------

#' Pool tag recaptures over the population, age and sex pools
#'
#' Sums recaptures over the members of each population, age and sex pool, for every cohort,
#' year at liberty, season, region and fleet at once.
#'
#' @param recap Recaptures \code{[liberty x n_seas x n_cohorts x n_pop x n_regions x n_ages x
#'   n_sexes x n_fish_fleets]}.
#' @param pop_pool,age_pool,sex_pool Lists of the populations, ages and sexes in each pool.
#' @param n_pop_pool,n_age_pool,n_sex_pool Number of population, age and sex pools to take
#'   from the lists (default = all of them).
#'
#' @return Pooled recaptures \code{[liberty x n_seas x n_cohorts x n_regions x sex pool x age
#'   pool x pop pool x n_fish_fleets]}.
#' @keywords internal
pool_conv_tag_recap = function(recap,
                               pop_pool,
                               age_pool,
                               sex_pool,
                               n_pop_pool = length(pop_pool),
                               n_age_pool = length(age_pool),
                               n_sex_pool = length(sex_pool)) {

  "c" <- RTMB::ADoverload("c")

  recap_dim = dim(recap) # liberty, season, cohort, pop, region, age, sex, fleet
  n_fish_fleets = recap_dim[8]
  event_dim = c(recap_dim[1:3], recap_dim[5]) # liberty, season, cohort, region

  # one pooled cell at a time, over every cohort, year at liberty, season and region at once
  pooled_cells = vector("list", n_sex_pool * n_age_pool * n_pop_pool * n_fish_fleets)
  cell_count = 0 # counter
  for(f in 1:n_fish_fleets) {
    for(p in 1:n_pop_pool) {
      for(a in 1:n_age_pool) {
        for(s in 1:n_sex_pool) {

          # the pool's members as positions, read as R reads an index, so a pool written as all but some members
          # (negative values) or as TRUE and FALSE pools the same members as one written out
          pop_members = seq_len(recap_dim[4])[pop_pool[[p]]]
          age_members = seq_len(recap_dim[6])[age_pool[[a]]]
          sex_members = seq_len(recap_dim[7])[sex_pool[[s]]]
          if(anyNA(pop_members) || anyNA(age_members) || anyNA(sex_members)) stop("A conventional tag pool has a population, age or sex that is not in the recaptures.")

          # add the pool's members in the order they are stored (population, then age, then sex)
          pool_sum = array(0, dim = event_dim)
          for(sex_idx in sex_members) {
            for(age_idx in age_members) {
              for(pop_idx in pop_members) {
                pool_sum = pool_sum + array(recap[,,,pop_idx,,age_idx,sex_idx,f], dim = event_dim)
              } # end pop_idx loop
            } # end age_idx loop
          } # end sex_idx loop

          cell_count = cell_count + 1
          pooled_cells[[cell_count]] = pool_sum

        } # end s loop
      } # end a loop
    } # end p loop
  } # end f loop

  return(array(do.call(c, pooled_cells), dim = c(event_dim, n_sex_pool, n_age_pool, n_pop_pool, n_fish_fleets)))

} # end function

#' Classify the conventional tag likelihood family
#'
#' Maps a tag likelihood code to the family used when packing and evaluating OSA
#' residuals.
#'
#' @param like_type Tag likelihood code: \code{0} and \code{1} (Poisson, negative
#'   binomial) are counts, and \code{2} to \code{5} (multinomial, Dirichlet-multinomial)
#'   are compositions.
#'
#' @return \code{"count"}, \code{"comp"}, or \code{NA} if the code is not recognized.
#' @keywords internal
tag_fam_of = function(like_type) {
  if(like_type %in% c(0,1)) {
    "count"
  } else if(like_type %in% c(2,3,4,5)) {
    "comp"
  } else {
    NA
  }
} # end function

#' List the conventional tag recovery events that are fit
#'
#' Lists every \code{(tc, ry, rseas)} recovery event that the likelihood fits, skipping
#' the same events as the fitting loop (the release season and the mixing period).
#'
#' @param n_conv_tag_cohorts Number of conventional tag cohorts.
#' @param conv_tag_release_indicator Release region, year and season of each cohort.
#' @param conv_tag_max_liberty Maximum years at liberty evaluated.
#' @param n_yrs Number of years.
#' @param n_seas Number of seasons.
#' @param conv_tag_mixing_period Number of seasons at liberty before tags are fit.
#'
#' @return A \code{data.frame} with columns \code{tc}, \code{ry}, \code{rseas}, \code{tr},
#'   \code{ty} and \code{tseas}, one row per event in the order the fitting loop visits
#'   them (empty if there are none).
#' @keywords internal
tag_grid = function(n_conv_tag_cohorts, conv_tag_release_indicator,
                    conv_tag_max_liberty, n_yrs, n_seas, conv_tag_mixing_period) {

  rows = list()
  for(tc in 1:n_conv_tag_cohorts) {
    tr    = conv_tag_release_indicator[tc,1]
    ty    = conv_tag_release_indicator[tc,2]
    tseas = conv_tag_release_indicator[tc,3]
    for(ry in 1:min(conv_tag_max_liberty, n_yrs - ty + 1)) {
      for(rseas in 1:n_seas) {
        if(ry == 1 && rseas < tseas) next
        total_seas_at_liberty = (ry - 1) * n_seas + (rseas - tseas + 1)
        if(total_seas_at_liberty < conv_tag_mixing_period) next
        rows[[length(rows) + 1]] = c(
          tc = tc,
          ry = ry,
          rseas = rseas,
          tr = tr,
          ty = ty,
          tseas = tseas
        )
      } # end rseas loop
    } # end ry loop
  } # end tc loop

  if(length(rows) == 0) return(NULL) # no events to fit

  # one row per event
  events = as.data.frame(do.call(rbind, rows))

  return(events)

} # end function

#' Pack conventional tag observations for OSA residuals
#'
#' Packs the tag observations of one likelihood family into one vector for one-step-ahead
#' residuals:
#' \itemize{
#'   \item \code{"count"}: Each event gives one count per fleet (with tagging data),
#'     population pool, region, age pool and sex pool, in \code{(f, p, r, a, s)} order.
#'     This matches \code{\link{get_conv_tag_likelihoods}}, which fits each pool
#'     separately
#'   \item \code{"comp"}: Each event gives one composition. The release-conditioned forms
#'     (\code{2} and \code{4}) take the recapture cells in \code{(f, p, a, s, r)} order
#'     plus a not-recaptured cell, with counts \code{round(prop * n_tags_released)}, and
#'     the recapture-conditioned forms (\code{3} and \code{5}) take the recapture cells
#'     alone, with counts \code{round(prop * n_tags_recap)}
#' }
#' Events are in \code{\link{tag_grid}} order.
#'
#' A cell with no recaptures where the predicted recaptures are exactly zero is not packed
#' (e.g., an age a tag cohort cannot be yet, or a fleet that does not fish in a region). Its
#' count is zero for certain, so it has no residual. A recapture where the predicted
#' recaptures are exactly zero is packed, and stops with an error when \code{addtotag} is
#' \code{0}, as in \code{\link{get_conv_tag_likelihoods}}. Note that which cells are
#' predicted as zero is read at the values the model was built at.
#'
#' @param family Likelihood family, \code{"count"} or \code{"comp"}.
#' @param like_type Tag likelihood code (\code{0} to \code{5}, see
#'   \code{\link{get_conv_tag_likelihoods}}).
#' @param obs_recap,pred_recap Observed and predicted recaptures (together they say which
#'   cells are packed).
#' @param tagged_fish Numbers of tagged fish released.
#' @param conv_tag_release_indicator Release region, year and season of each cohort.
#' @param conv_tag_max_liberty Maximum years at liberty evaluated.
#' @param n_conv_tag_cohorts,n_yrs,n_seas,n_regions,n_fish_fleets Model dimensions.
#' @param n_pop_pool,n_age_pool,n_sex_pool Number of population, age and sex pools.
#' @param pop_pool,age_pool,sex_pool Lists of the populations, ages and sexes in each
#'   pool.
#' @param use_fish_tagging Whether each fleet has tagging data (\code{0} or \code{1}).
#' @param conv_tag_mixing_period Number of seasons at liberty before tags are fit.
#' @param addtotag Small constant added to the recaptures and to the tags released before
#'   the counts are rounded. Can be \code{0}.
#' @param return_labels Whether a data frame labeling each element (family, likelihood,
#'   release and recovery time, fleet, region, pools, \code{is_tail} and
#'   \code{last_in_group}) is also returned, for labeling \code{TMB::oneStepPredict()}
#'   residuals afterwards (see \code{\link{get_osa}}) (default = \code{FALSE}).
#'
#' @return A list with \code{vec} (the observations, or \code{NULL} when there are no
#'   events), \code{grp_end} (the last index of each composition, empty for
#'   \code{"count"}), \code{lengths} (the length of each group) and \code{labels}
#'   (\code{NULL} unless \code{return_labels = TRUE}).
#'
#' @keywords internal
pack_tag_osa = function(family, like_type,
                        obs_recap, pred_recap, tagged_fish,
                        conv_tag_release_indicator, conv_tag_max_liberty,
                        n_conv_tag_cohorts, n_yrs, n_seas, n_regions, n_fish_fleets,
                        n_pop_pool, n_age_pool, n_sex_pool,
                        pop_pool, age_pool, sex_pool,
                        use_fish_tagging, conv_tag_mixing_period, addtotag,
                        return_labels = FALSE) {

  "c" <- RTMB::ADoverload("c")

  grid = tag_grid(n_conv_tag_cohorts, conv_tag_release_indicator,
                  conv_tag_max_liberty, n_yrs, n_seas, conv_tag_mixing_period)
  if(is.null(grid) || nrow(grid) == 0) return(list(vec = NULL, grp_end = integer(0), lengths = integer(0), labels = NULL))

  # observed and predicted recaptures pooled into cells, [liberty, season, cohort, region, sex pool, age pool, pop pool, fleet].
  # a cell with no recaptures that is predicted as exactly zero has a count of zero for certain, so it is not packed
  obs_pooled = pool_conv_tag_recap(recap = obs_recap,
                                   pop_pool = pop_pool,
                                   age_pool = age_pool,
                                   sex_pool = sex_pool,
                                   n_pop_pool = n_pop_pool,
                                   n_age_pool = n_age_pool,
                                   n_sex_pool = n_sex_pool)
  pred_pooled = pool_conv_tag_recap(recap = ad_value(pred_recap),
                                    pop_pool = pop_pool,
                                    age_pool = age_pool,
                                    sex_pool = sex_pool,
                                    n_pop_pool = n_pop_pool,
                                    n_age_pool = n_age_pool,
                                    n_sex_pool = n_sex_pool)
  pred_is_zero = !is.na(pred_pooled) & pred_pooled == 0 # a prediction that is not a number is still packed
  cell_packed = obs_pooled > 0 | !pred_is_zero # a cell with a recapture is packed whatever is predicted
  recap_not_predicted = obs_pooled > 0 & pred_is_zero
  tag_fleets = which(use_fish_tagging[1:n_fish_fleets] == 1) # fleets with tagging data

  clean = list()
  grp_end = integer(0)
  lengths = integer(0)
  pos = 0
  label_rows = list()

  # one label row per element, mirroring the exact loop order used to build 'clean'
  tag_label_row = function(fleet, region, pop_pool_i, age_pool_i, sex_pool_i,
                           tc, ry, rseas, tr, ty, tseas, is_tail, last_in_group) {
    return(data.frame(
      family = family,
      like_type = like_type,
      tc = tc,
      ry = ry,
      rseas = rseas,
      tr = tr,
      ty = ty,
      tseas = tseas,
      fleet = fleet,
      region = region,
      pop_pool = pop_pool_i,
      age_pool = age_pool_i,
      sex_pool = sex_pool_i,
      is_tail = is_tail,
      last_in_group = last_in_group
    ))
  }

  for(grid_row in seq_len(nrow(grid))) {
    tc = grid$tc[grid_row]
    ry = grid$ry[grid_row]
    rseas = grid$rseas[grid_row]
    tr = grid$tr[grid_row]
    ty = grid$ty[grid_row]
    tseas = grid$tseas[grid_row]

    # with no constant, the model does not allow a recapture where it predicts none, so say where it is
    if(addtotag == 0 && any(recap_not_predicted[ry,rseas,tc,1:n_regions,,,,tag_fleets])) {
      stop("Tag cohort ", tc, " has a recapture in year at liberty ", ry, ", season ", rseas,
           ", where the predicted recaptures are zero.")
    }

    if(family == "count") {
      # one cell per [f,p,r,a,s], mirroring get_conv_tag_likelihoods(). summing pools first would
      # be a different likelihood and would lose population identity before the residual
      for(f in 1:n_fish_fleets) {
        if(use_fish_tagging[f] != 1) next
        for(p in 1:n_pop_pool) {
          for(r in 1:n_regions) {
            for(a in 1:n_age_pool) {
              for(s in 1:n_sex_pool) {
                if(!cell_packed[ry, rseas, tc, r, s, a, p, f]) next # no recaptures and predicted as zero, so not packed
                tmp_recap = sum(obs_recap[ry, rseas, tc, pop_pool[[p]], r, age_pool[[a]], sex_pool[[s]], f] + addtotag)
                clean[[length(clean) + 1]] = round(tmp_recap)   # integer count for cdf
                pos = pos + 1
                if(return_labels) {
                  label_rows[[length(label_rows) + 1]] = tag_label_row(
                    fleet = f,
                    region = r,
                    pop_pool_i = p,
                    age_pool_i = a,
                    sex_pool_i = s,
                    tc = tc,
                    ry = ry,
                    rseas = rseas,
                    tr = tr,
                    ty = ty,
                    tseas = tseas,
                    is_tail = FALSE,
                    last_in_group = NA
                  )
                }
              } # end s loop
            } # end a loop
          } # end r loop
        } # end p loop
      } # end f loop
      lengths = c(lengths, 0)  # count has no per-group determined bin

    } else {

      # composition (multinomial or dm), build recap-cell vector in fit-loop order (f,p,a,s,r). Preallocate to avoid 'growing'
      n_active_f = sum(use_fish_tagging[1:n_fish_fleets] == 1)
      n_cells = n_active_f * n_pop_pool * n_age_pool * n_sex_pool * n_regions
      obs_cells = numeric(n_cells)
      cell_count = 0 # counter

      if(return_labels) cell_labels = vector("list", n_cells)
      for(f in 1:n_fish_fleets) {
        if(use_fish_tagging[f] != 1) next
        for(p in 1:n_pop_pool) {
          for(a in 1:n_age_pool) {
            for(s in 1:n_sex_pool) {
              for(r in 1:n_regions) {
                if(!cell_packed[ry, rseas, tc, r, s, a, p, f]) next # no recaptures and predicted as zero, so not packed
                cell_count = cell_count + 1
                obs_cells[cell_count] = sum(obs_recap[ry, rseas, tc, pop_pool[[p]], r, age_pool[[a]], sex_pool[[s]], f] + addtotag)
                if(return_labels) {
                  cell_labels[[cell_count]] = tag_label_row(
                    fleet = f,
                    region = r,
                    pop_pool_i = p,
                    age_pool_i = a,
                    sex_pool_i = s,
                    tc = tc,
                    ry = ry,
                    rseas = rseas,
                    tr = tr,
                    ty = ty,
                    tseas = tseas,
                    is_tail = FALSE,
                    last_in_group = FALSE
                  )
                }
              } # end r loop
            } # end s loop
          } # end a loop
        } # end p loop
      } # end f loop

      # an event with no cell predicted above zero has nothing to pack
      if(cell_count == 0) next
      obs_cells = obs_cells[seq_len(cell_count)] # the cells packed
      if(return_labels) cell_labels = cell_labels[seq_len(cell_count)]

      if(like_type %in% c(2,4)) {
        # release-conditioned, normalize by tags released, append non-recap
        n_rel = sum(tagged_fish[tc,,,] + addtotag)
        g_counts = rep(0, cell_count + 1)         # a cohort with no tags released has no recaptures
        if(n_rel > 0) {
          prop  = obs_cells / n_rel
          tail  = 1 - sum(prop)
          if(tail < 0) tail = 0                     # guard to avoid rounding that pushes tail <0
          prop  = c(prop, tail)                     # non-recap tail (determined)
          prop  = prop / sum(prop)                  # renormalize after guard
          g_counts = round(prop * n_rel)
        } # end if tags were released
        if(return_labels) {
          cell_labels[[length(cell_labels) + 1]] = tag_label_row(
            fleet = NA,
            region = NA,
            pop_pool_i = NA,
            age_pool_i = NA,
            sex_pool_i = NA,
            tc = tc,
            ry = ry,
            rseas = rseas,
            tr = tr,
            ty = ty,
            tseas = tseas,
            is_tail = TRUE,
            last_in_group = TRUE
          )
        }
      } else {
        # recapture-conditioned, normalize by total recaptures, no tail
        n_recap = sum(obs_recap[ry, rseas, tc, , , , , ] + addtotag)
        g_counts = rep(0, cell_count)             # an event with no recaptures
        if(n_recap > 0) {
          prop = obs_cells / n_recap
          g_counts = round(prop * n_recap)          # last cell determined
        } # end if there were recaptures
        if(return_labels) cell_labels[[cell_count]]$last_in_group = TRUE
      }

      n_cats = length(g_counts)
      clean[[length(clean) + 1]] = g_counts
      lengths = c(lengths, n_cats)
      grp_end = c(grp_end, pos + n_cats)               # determined bin = last element
      pos = pos + n_cats
      if(return_labels) label_rows[[length(label_rows) + 1]] = do.call(rbind, cell_labels)
    }
  } # end grid_row loop

  vec = do.call(c, clean)
  labels = if(return_labels) do.call(rbind, label_rows) else NULL
  return(list(vec = vec, grp_end = grp_end, lengths = lengths, labels = labels))

} # end function

#' Evaluate the conventional tag likelihood for OSA residuals
#'
#' Evaluates the negative log-likelihood of one tag likelihood family from the observation
#' vector built by \code{\link{pack_tag_osa}}, in the same order. As in the fitted
#' likelihood, the Dirichlet-multinomial total is the number of tags released for the
#' release-conditioned forms (\code{2} and \code{4}) and the number recaptured for the
#' recapture-conditioned forms (\code{3} and \code{5}). Both totals come from the data
#' (\code{tagged_fish} and \code{obs_recap}) rather than the observation vector.
#'
#' A cell with no recaptures where the predicted recaptures are exactly zero is not
#' evaluated, since \code{\link{pack_tag_osa}} does not pack it.
#'
#' @param nLL_arr Negative log-likelihood array, filled here.
#' @param tracked Observation vector from \code{\link{pack_tag_osa}}.
#' @param family Likelihood family, \code{"count"} or \code{"comp"}.
#' @param like_type Tag likelihood code (\code{0} to \code{5}, see
#'   \code{\link{get_conv_tag_likelihoods}}).
#' @param pred_recap Predicted recaptures.
#' @param obs_recap Observed recaptures, used for which cells are packed and for the
#'   recapture total under \code{like_type = 5}.
#' @param tagged_fish Numbers of tagged fish released.
#' @param conv_tag_release_indicator Release region, year and season of each cohort.
#' @param conv_tag_max_liberty Maximum years at liberty evaluated.
#' @param n_conv_tag_cohorts Number of conventional tag cohorts.
#' @param n_yrs Number of years.
#' @param n_seas Number of seasons.
#' @param n_regions Number of regions.
#' @param n_fish_fleets Number of fishery fleets.
#' @param n_pop_pool Number of population pools.
#' @param n_age_pool Number of age pools.
#' @param n_sex_pool Number of sex pools.
#' @param pop_pool List of the populations in each pool.
#' @param age_pool List of the ages in each pool.
#' @param sex_pool List of the sexes in each pool.
#' @param use_fish_tagging Whether each fleet has tagging data (\code{0} or \code{1}).
#' @param conv_tag_mixing_period Number of seasons at liberty before tags are fit.
#' @param addtotag Small constant that raises the floor under the predicted recaptures.
#'   Can be \code{0}, since a floor of \code{1e-10} is always kept under the cells that are
#'   packed.
#' @param ln_theta Log overdispersion for the negative binomial and Dirichlet-multinomial
#'   (default = \code{0}).
#' @param zero_init Whether \code{nLL_arr} is set to zero first (default = \code{TRUE}).
#'
#' @return Updated \code{nLL_arr}.
#' @keywords internal
eval_tag_osa = function(nLL_arr, tracked, family, like_type,
                        pred_recap, obs_recap, tagged_fish,
                        conv_tag_release_indicator, conv_tag_max_liberty,
                        n_conv_tag_cohorts, n_yrs, n_seas, n_regions, n_fish_fleets,
                        n_pop_pool, n_age_pool, n_sex_pool,
                        pop_pool, age_pool, sex_pool,
                        use_fish_tagging, conv_tag_mixing_period, addtotag,
                        ln_theta = 0, zero_init = TRUE) {

  "c"   <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")
  if(is.null(tracked)) return(nLL_arr)

  d = dim(nLL_arr)
  if(zero_init) nLL_arr = RTMB::AD(as.vector(nLL_arr) * 0) else nLL_arr = RTMB::AD(as.vector(nLL_arr))
  dim(nLL_arr) = d

  grid = tag_grid(n_conv_tag_cohorts, conv_tag_release_indicator,
                  conv_tag_max_liberty, n_yrs, n_seas, conv_tag_mixing_period)

  # recapture arrays are [liberty, season, cohort, pop, region, age, sex, fleet],
  # so a single recovery event is the trailing five dimensions
  d_recap = dim(pred_recap)[4:8]

  # observed and predicted recaptures pooled into cells, [liberty, season, cohort, region, sex pool, age pool, pop pool, fleet].
  # a cell with no recaptures that is predicted as exactly zero was not packed, so it is not evaluated
  obs_pooled = pool_conv_tag_recap(recap = obs_recap,
                                   pop_pool = pop_pool,
                                   age_pool = age_pool,
                                   sex_pool = sex_pool,
                                   n_pop_pool = n_pop_pool,
                                   n_age_pool = n_age_pool,
                                   n_sex_pool = n_sex_pool)
  pred_pooled = pool_conv_tag_recap(recap = ad_value(pred_recap),
                                    pop_pool = pop_pool,
                                    age_pool = age_pool,
                                    sex_pool = sex_pool,
                                    n_pop_pool = n_pop_pool,
                                    n_age_pool = n_age_pool,
                                    n_sex_pool = n_sex_pool)
  pred_is_zero = !is.na(pred_pooled) & pred_pooled == 0 # a prediction that is not a number is still packed
  cell_packed = obs_pooled > 0 | !pred_is_zero # a cell with a recapture is packed whatever is predicted
  tag_fleets = which(use_fish_tagging[1:n_fish_fleets] == 1) # fleets with tagging data

  # the cells evaluated are the cells packed, unless the cells predicted as zero differ from when the model was built
  n_evaluated = 0
  for(grid_row in seq_len(nrow(grid))) {
    n_event = sum(cell_packed[grid$ry[grid_row], grid$rseas[grid_row], grid$tc[grid_row], 1:n_regions, , , , tag_fleets])
    if(like_type %in% c(2,4) && n_event > 0) n_event = n_event + 1 # the not recaptured cell
    n_evaluated = n_evaluated + n_event
  } # end grid_row loop
  n_packed = length(osa_extract_values(tracked))
  if(n_evaluated != n_packed) {
    stop("The tag recaptures were packed for ", n_packed, " cells and ", n_evaluated, " cells are evaluated. The cells ",
         "predicted as zero differ from when the model was built, so fit the model again starting from these values.")
  }

  # a small floor under the predicted recaptures of the cells packed. a residual divides by the probability left
  # after the earlier cells, which rounds to zero when the last cells of an event are predicted as next to nothing
  pred_floor = max(addtotag, 1e-10)

  k = 1
  for(grid_row in seq_len(nrow(grid))) {
    tc = grid$tc[grid_row]
    ry = grid$ry[grid_row]
    rseas = grid$rseas[grid_row]

    # this event's predicted recaptures, pooled by both branches below
    pred_ev = array(pred_recap[ry,rseas,tc,,,,,], dim = d_recap)

    if(family == "count") {
      # mirrors pack_tag_osa()'s [f,p,r,a,s] cell order, one Poisson or negative binomial term per
      # (pool, age_pool, sex_pool, region, fleet), accumulated into the same [ry,rseas,tc,r,f] cell
      for(f in 1:n_fish_fleets) {
        if(use_fish_tagging[f] != 1) next
        for(p in 1:n_pop_pool) {
          for(r in 1:n_regions) {
            for(a in 1:n_age_pool) {
              for(s in 1:n_sex_pool) {
                if(!cell_packed[ry, rseas, tc, r, s, a, p, f]) next # no recaptures and predicted as zero, so not packed
                mu = sum(pred_ev[pop_pool[[p]], r, age_pool[[a]], sex_pool[[s]], f] + pred_floor)
                if(like_type == 0) {          # Poisson
                  term = -RTMB::dpois(tracked[k], mu, log = TRUE)
                } else {                      # NB (robust), var = mu + mu^2/theta -> size = exp(ln_theta)
                  term = -RTMB::dnbinom_robust(
                    x = tracked[k],
                    log_mu = log(mu),
                    log_var_minus_mu = 2 * log(mu) - ln_theta,
                    log = TRUE
                  )
                }
                nLL_arr[ry,rseas,tc,r,f] = nLL_arr[ry,rseas,tc,r,f] + term
                k = k + 1
              } # end s loop
            } # end a loop
          } # end r loop
        } # end p loop
      } # end f loop

    } else {
      # composition, rebuild predicted proportions in the same order, then
      # dmultinom_osa / ddirmult_osa. build as a list rather than grow as a vec, to reduce overhead
      n_active_f = sum(use_fish_tagging[1:n_fish_fleets] == 1)
      n_cells = n_active_f * n_pop_pool * n_age_pool * n_sex_pool * n_regions
      cells = vector("list", n_cells)
      cell_count = 0
      obs_total = 0 # observed recaptures in the cells that are fit
      for(f in 1:n_fish_fleets) {
        if(use_fish_tagging[f] != 1) next
        for(p in 1:n_pop_pool) {
          for(a in 1:n_age_pool) {
            for(s in 1:n_sex_pool) {
              for(r in 1:n_regions) {
                if(!cell_packed[ry, rseas, tc, r, s, a, p, f]) next # no recaptures and predicted as zero, so not packed
                cell_count = cell_count + 1
                cells[[cell_count]] = sum(pred_ev[pop_pool[[p]], r, age_pool[[a]], sex_pool[[s]], f] + pred_floor)
                obs_total = obs_total + sum(obs_recap[ry, rseas, tc, pop_pool[[p]], r, age_pool[[a]], sex_pool[[s]], f] + addtotag)
              } # end r loop
            } # end s loop
          } # end a loop
        } # end p loop
      } # end f loop

      # an event with no cell predicted above zero was not packed
      if(cell_count == 0) next
      pred_cells = do.call(c, cells[seq_len(cell_count)])

      # DM total N matches fitting, released (2,4) vs total recaptures (3,5).
      # Both taken from RAW data, never sum(tracked[idx]) (S4 not summable).
      if(like_type %in% c(2,4)) {
        Ntot_dm = sum(tagged_fish[tc, , , ] + addtotag)          # tags released
        pprop   = c(pred_cells, 1)                                # with no tags released, none are recaptured
        if(sum(tagged_fish[tc, , , ]) > 0) {
          pprop   = pred_cells / Ntot_dm
          pprop   = c(pprop, 1 - sum(pprop))                        # non-recap tail (determined)
        } # end if tags were released
      } else {
        Ntot_dm = obs_total                                       # recaptures in the cells fit, as in the fitted likelihood
        pprop   = pred_cells / sum(pred_cells)
      }
      pprop = pprop / sum(pprop)                                  # ensure sums to 1

      # an event with no fish has a count of zero in every cell and adds nothing, whatever its concentration
      if(Ntot_dm == 0) Ntot_dm = 1

      n_cats = length(pprop)
      idx = k:(k + n_cats - 1)

      if(like_type %in% c(2,3)) {                   # Multinomial (discrete)
        nLL_arr[ry,rseas,tc,1,1] = -dmultinom_osa(tracked[idx], pprop, log = TRUE)
      } else {                                      # Dirichlet-multinomial (4,5)
        nLL_arr[ry,rseas,tc,1,1] = -ddirmult_osa(tracked[idx], pprop * exp(ln_theta) * Ntot_dm, log = TRUE)
      }
      k = k + n_cats
    }
  } # end grid_row loop
  return(nLL_arr)

} # end function
