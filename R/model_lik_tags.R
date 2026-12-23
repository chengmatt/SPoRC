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
#' @param addtotag Small constant added so that zeros can be fit.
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

  # recapture arrays are [liberty, season, cohort, pop, region, age, sex, fleet],
  # so a single recovery event is the trailing five dimensions
  d_recap = dim(pred_conv_tag_fish_recap)[4:8]

  # number of pooled cells one event contributes, in (f, p, a, s, r) order to dimension vectors so they aren't 'growing'
  n_active_f = sum(use_conv_fish_tagging[1:n_fish_fleets] == 1)
  n_cells = n_active_f * n_conv_tag_pop_pool * n_conv_tag_age_pool * n_conv_tag_sex_pool * n_regions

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

        # this event's recaptures. every option below pools these same [pop, region, age, sex,
        # fleet] numbers, so pull them out of the cohort-spanning arrays once here
        pred_ev = array(pred_conv_tag_fish_recap[ry,rseas,tc,,,,,], dim = d_recap)
        obs_ev  = array(obs_conv_tag_fish_recap[ry,rseas,tc,,,,,], dim = d_recap)

        # Poisson or Negative Binomial, one term per pooled cell
        if(conv_fish_tag_like %in% c(0, 1)) {
          for(f in 1:n_fish_fleets) {
            if(use_conv_fish_tagging[f] == 1) {
              for(r in 1:n_regions) {

                # every pool contributes a term to this region and fleet
                tmp_nLL = conv_fish_tag_nLL[ry,rseas,tc,r,f]

                for(p in 1:n_conv_tag_pop_pool) {
                  for(a in 1:n_conv_tag_age_pool) {
                    for(s in 1:n_conv_tag_sex_pool) {

                      pop_pool_idx = conv_tag_pop_pool[[p]] # extract movement pop pool indices
                      age_pool_idx = conv_tag_age_pool[[a]] # extract movement age pool indices
                      sex_pool_idx = conv_tag_sex_pool[[s]] # extract movement sex pool indices

                      # the constant goes on once per pooled cell, added after the predicted sum
                      n_pool_cells = length(pop_pool_idx) * length(age_pool_idx) * length(sex_pool_idx) # cells pooled into one

                      # Poisson likelihood
                      if(conv_fish_tag_like == 0) {
                        tmp_nLL = tmp_nLL +
                          -dpois_noint(sum(obs_ev[pop_pool_idx,r,age_pool_idx,sex_pool_idx,f] + addtotag),
                                       sum(pred_ev[pop_pool_idx,r,age_pool_idx,sex_pool_idx,f]) + n_pool_cells * addtotag,
                                       give_log = TRUE)
                      } # end if poisson likelihood

                      # Negative binomial likelihood
                      if(conv_fish_tag_like == 1) {
                        log_mu = log(sum(pred_ev[pop_pool_idx,r,age_pool_idx,sex_pool_idx,f]) + n_pool_cells * addtotag) # log mu
                        log_var_minus_mu = 2 * log_mu - ln_conv_fish_tag_theta # log var minus mu
                        tmp_nLL = tmp_nLL +
                          -dnbinom_robust_noint(
                            x = sum(obs_ev[pop_pool_idx,r,age_pool_idx,sex_pool_idx,f] + addtotag),
                            log_mu = log_mu,
                            log_var_minus_mu = log_var_minus_mu,
                            give_log = TRUE
                          )
                      } # end if for negative binomial likelihood

                    } # end s loop
                  } # end a loop
                } # end p loop

                conv_fish_tag_nLL[ry,rseas,tc,r,f] = tmp_nLL

              } # end r loop
            } # end if
          } # end f loop
        } # end if count likelihood

        # # Release Conditioned for Multinomial or Dirichlet-Multinomial
        if(conv_fish_tag_like %in% c(2, 4)) {

          # recaptured individuals, one cell per fleet, pool and region. predicted cells are
          # gathered in a list and joined in one go rather than written one at a time
          tmp_pred_cells = vector("list", n_cells)
          tmp_obs_c_all = numeric(n_cells)
          cell_count = 0 # counter

          # number of tags released for a given tag cohort
          tmp_n_tags_released = sum(conv_tagged_fish[tc,,,] + addtotag)

          # Loop through age and sex pooling and combine vectors into the correct format
          for(f in 1:n_fish_fleets) {
            if(use_conv_fish_tagging[f] == 1) {
              for(p in 1:n_conv_tag_pop_pool) {
                for(a in 1:n_conv_tag_age_pool) {
                  for(s in 1:n_conv_tag_sex_pool) {

                    pop_pool_idx = conv_tag_pop_pool[[p]] # extract movement pop pool indices
                    age_pool_idx = conv_tag_age_pool[[a]] # extract movement age pool indices
                    sex_pool_idx = conv_tag_sex_pool[[s]] # extract movement sex pool indices

                    # Pool observed and expected if any pooling. the constant goes on once per pooled cell, after the sum
                    n_pool_cells = length(pop_pool_idx) * length(age_pool_idx) * length(sex_pool_idx) # cells pooled into one
                    for(r in 1:n_regions) {
                      cell_count = cell_count + 1
                      tmp_pred_cells[[cell_count]] = sum(pred_ev[pop_pool_idx, r, age_pool_idx, sex_pool_idx, f]) + n_pool_cells * addtotag
                      tmp_obs_c_all[cell_count]    = sum(obs_ev[pop_pool_idx, r, age_pool_idx, sex_pool_idx, f] + addtotag)
                    } # end r loop

                  } # end s loop
                } # end a loop
              } # end p loop
            }
          } # end f loop

          tmp_pred_c_all = do.call(c, tmp_pred_cells) / tmp_n_tags_released
          tmp_obs_c_all = tmp_obs_c_all / tmp_n_tags_released

          tmp_pred = c(tmp_pred_c_all, 1 - sum(tmp_pred_c_all))
          tmp_obs = c(tmp_obs_c_all, 1 - sum(tmp_obs_c_all))

          if(conv_fish_tag_like == 2) {
            conv_fish_tag_nLL[ry,rseas,tc,1,1] = -tmp_n_tags_released * sum((tmp_obs) * log(tmp_pred))
          }

          if(conv_fish_tag_like == 4) {
            conv_fish_tag_nLL[ry,rseas,tc,1,1] =
            -1 * ddirmult(
              obs = tmp_obs,
              pred = tmp_pred,
              Ntotal = tmp_n_tags_released,
              ln_theta = ln_conv_fish_tag_theta,
              TRUE
            )
          }

        } # end release conditioned

        # Recapture Conditioned (Multinomial or Dirichlet-Multinomial)
        if(conv_fish_tag_like %in% c(3,5)) {

          # setup containers
          tmp_pred_cells = vector("list", n_cells)
          tmp_obs_all = numeric(n_cells)
          cell_count = 0 # counter


          for(f in 1:n_fish_fleets) {
            if(use_conv_fish_tagging[f] == 1) {
              for(p in 1:n_conv_tag_pop_pool) {
                for(a in 1:n_conv_tag_age_pool) {
                  for(s in 1:n_conv_tag_sex_pool) {

                    pop_pool_idx = conv_tag_pop_pool[[p]]
                    age_pool_idx = conv_tag_age_pool[[a]]
                    sex_pool_idx = conv_tag_sex_pool[[s]]
                    n_pool_cells = length(pop_pool_idx) * length(age_pool_idx) * length(sex_pool_idx) # cells pooled into one

                    for(r in 1:n_regions) {
                      cell_count = cell_count + 1
                      tmp_pred_cells[[cell_count]] = sum(pred_ev[pop_pool_idx, r, age_pool_idx, sex_pool_idx, f]) + n_pool_cells * addtotag # constant once per pooled cell
                      tmp_obs_all[cell_count]      = sum(obs_ev[pop_pool_idx, r, age_pool_idx, sex_pool_idx, f] + addtotag)
                    } # end r loop

                  } # end s loop
                } # end a loop
              } # end p loop
            }
          } # end f loop

          # the total is the recaptures in the cells fit, so a fleet that reports no tags adds none to it
          tmp_n_tags_recap = sum(tmp_obs_all)
          tmp_pred_all = do.call(c, tmp_pred_cells)
          tmp_pred_all = tmp_pred_all / sum(tmp_pred_all)
          tmp_obs_all = tmp_obs_all / tmp_n_tags_recap

          if(conv_fish_tag_like == 3) {
            conv_fish_tag_nLL[ry,rseas,tc,1,1] =
            -1 * tmp_n_tags_recap * sum(tmp_obs_all * log(tmp_pred_all))
          }

          if(conv_fish_tag_like == 5) {
            conv_fish_tag_nLL[ry,rseas,tc,1,1] =
            -1 * ddirmult(
              obs = tmp_obs_all,
              pred = tmp_pred_all,
              Ntotal = tmp_n_tags_recap,
              ln_theta = ln_conv_fish_tag_theta,
              TRUE
            )
          }

        } # end recapture conditioned

      } # end rseas
    } # end ry

  } # end tc

  return(conv_fish_tag_nLL)

} # end function


# Tag Likelihood Helpers ----------------------------------------------------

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
#' @param family Likelihood family, \code{"count"} or \code{"comp"}.
#' @param like_type Tag likelihood code (\code{0} to \code{5}, see
#'   \code{\link{get_conv_tag_likelihoods}}).
#' @param obs_recap,pred_recap Observed and predicted recaptures (the predicted are used
#'   for scaling).
#' @param tagged_fish Numbers of tagged fish released.
#' @param conv_tag_release_indicator Release region, year and season of each cohort.
#' @param conv_tag_max_liberty Maximum years at liberty evaluated.
#' @param n_conv_tag_cohorts,n_yrs,n_seas,n_regions,n_fish_fleets Model dimensions.
#' @param n_pop_pool,n_age_pool,n_sex_pool Number of population, age and sex pools.
#' @param pop_pool,age_pool,sex_pool Lists of the populations, ages and sexes in each
#'   pool.
#' @param use_fish_tagging Whether each fleet has tagging data (\code{0} or \code{1}).
#' @param conv_tag_mixing_period Number of seasons at liberty before tags are fit.
#' @param addtotag Small constant added so that zeros can be fit.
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

    if(family == "count") {
      # one cell per [f,p,r,a,s], mirroring get_conv_tag_likelihoods(). summing pools first would
      # be a different likelihood and would lose population identity before the residual
      for(f in 1:n_fish_fleets) {
        if(use_fish_tagging[f] != 1) next
        for(p in 1:n_pop_pool) {
          for(r in 1:n_regions) {
            for(a in 1:n_age_pool) {
              for(s in 1:n_sex_pool) {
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

      if(like_type %in% c(2,4)) {
        # release-conditioned, normalize by tags released, append non-recap
        n_rel = sum(tagged_fish[tc,,,] + addtotag)
        prop  = obs_cells / n_rel
        tail  = 1 - sum(prop)
        if(tail < 0) tail = 0                     # guard to avoid rounding that pushes tail <0
        prop  = c(prop, tail)                     # non-recap tail (determined)
        prop  = prop / sum(prop)                  # renormalize after guard
        g_counts = round(prop * n_rel)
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
        prop = obs_cells / n_recap
        g_counts = round(prop * n_recap)          # last cell determined
        if(return_labels) cell_labels[[n_cells]]$last_in_group = TRUE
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
#' @param nLL_arr Negative log-likelihood array, filled here.
#' @param tracked Observation vector from \code{\link{pack_tag_osa}}.
#' @param family Likelihood family, \code{"count"} or \code{"comp"}.
#' @param like_type Tag likelihood code (\code{0} to \code{5}, see
#'   \code{\link{get_conv_tag_likelihoods}}).
#' @param pred_recap Predicted recaptures.
#' @param obs_recap Observed recaptures, used for the recapture total under
#'   \code{like_type = 5}.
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
#' @param addtotag Small constant added so that zeros can be fit.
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
                mu = sum(pred_ev[pop_pool[[p]], r, age_pool[[a]], sex_pool[[s]], f] + addtotag)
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
      for(f in 1:n_fish_fleets) {
        if(use_fish_tagging[f] != 1) next
        for(p in 1:n_pop_pool) {
          for(a in 1:n_age_pool) {
            for(s in 1:n_sex_pool) {
              for(r in 1:n_regions) {
                cell_count = cell_count + 1
                cells[[cell_count]] = sum(pred_ev[pop_pool[[p]], r, age_pool[[a]], sex_pool[[s]], f] + addtotag)
              } # end r loop
            } # end s loop
          } # end a loop
        } # end p loop
      } # end f loop
      pred_cells = do.call(c, cells)

      # DM total N matches fitting, released (2,4) vs total recaptures (3,5).
      # Both taken from RAW data, never sum(tracked[idx]) (S4 not summable).
      if(like_type %in% c(2,4)) {
        Ntot_dm = sum(tagged_fish[tc, , , ] + addtotag)          # tags released
        pprop   = pred_cells / Ntot_dm
        pprop   = c(pprop, 1 - sum(pprop))                        # non-recap tail (determined)
      } else {
        Ntot_dm = sum(obs_recap[ry, rseas, tc, , , , , ] + addtotag)  # total recaptures
        pprop   = pred_cells / sum(pred_cells)
      }
      pprop = pprop / sum(pprop)                                  # ensure sums to 1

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
