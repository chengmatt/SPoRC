# Stage 2 of 3: objective function
#
# Predicted catch, discards, and index and composition at age or length, for fishery and survey. Reads
# the within season averages from model_transition.R so predictions land at the right point in the season.

#' Solve catchability analytically within each time block
#'
#' Solves catchability from the observed and predicted index rather than estimating it,
#' separately within each catchability time block (a single block, the default, gives one
#' value for the whole series). The two forms follow \code{q_type}:
#' \itemize{
#'   \item Arithmetic (\code{1}):
#'     \eqn{\hat q_b = \sum_{i \in b} o_i / \sum_{i \in b} p_i}, the ratio of the block's
#'     mean observed to mean predicted value
#'   \item Geometric (\code{2}):
#'     \eqn{\log \hat q_b = \sum_{i \in b}(\log o_i - \log p_i) / n_b}, the block's mean
#'     log ratio, which is the lognormal maximum likelihood estimate
#' }
#' A block with no observations takes the value pooled over every observation.
#'
#' @param q_type Scaling, \code{1} = arithmetic, \code{2} = geometric.
#' @param obs_vec Observed index values.
#' @param pred_vec Predicted index values before scaling, the same length as
#'   \code{obs_vec}.
#' @param yr_obs Year index of each observation.
#' @param blk_yr Block of each year \code{[n_yrs]}.
#' @param n_blk Number of blocks for this fleet and region.
#'
#' @return Solved catchability by year \code{[n_yrs]}.
#'
#' @keywords internal
get_blocked_analytic_q = function(q_type, obs_vec, pred_vec, yr_obs, blk_yr, n_blk) {

  "c" <- RTMB::ADoverload("c")

  n_yrs = length(blk_yr)
  n_obs = length(obs_vec)

  # the pooled solve over every observation, which an empty block falls back on
  if(q_type == 1) {
    pool_num = sum(obs_vec) / n_obs
    pool_den = sum(pred_vec) / n_obs
  } else {
    pool_num = sum(log(obs_vec) - log(pred_vec)) / n_obs
    pool_den = 1
  }

  # sums over the observations in each block. arith is the ratio of the two means, so the counts
  # cancel and only the sums are needed; geo is the mean log ratio, so it needs the count
  num = vector("list", n_blk)
  den = vector("list", n_blk)
  for(b in 1:n_blk) {
    num[[b]] = 0
    den[[b]] = 0
  } # end b loop
  for(i in 1:n_obs) {
    b = blk_yr[yr_obs[i]]
    if(q_type == 1) {
      num[[b]] = num[[b]] + obs_vec[i]
      den[[b]] = den[[b]] + pred_vec[i]
    } else {
      num[[b]] = num[[b]] + (log(obs_vec[i]) - log(pred_vec[i]))
      den[[b]] = den[[b]] + 1
    }
  } # end i loop

  # a block with no observations has nothing to solve from, so it takes the pooled value
  n_in_blk = tabulate(blk_yr[yr_obs], nbins = n_blk)
  for(b in which(n_in_blk == 0)) {
    num[[b]] = pool_num
    den[[b]] = pool_den
  } # end b loop

  q_blk = vector("list", n_blk)
  for(b in 1:n_blk) {
    q_blk[[b]] = if(q_type == 1) num[[b]] / den[[b]] else exp(num[[b]] / den[[b]])
  } # end b loop

  q_yr = vector("list", n_yrs)
  for(y in 1:n_yrs) {
    q_yr[[y]] = q_blk[[blk_yr[y]]]
  } # end y loop

  return(do.call(c, q_yr))

} # end function

#' Fishery observation model
#'
#' Computes predicted catch and discards (at age, at length and in total) and fishery
#' indices from fishing mortality and the population. A fishery index is taken from the
#' mean numbers available over the season, \eqn{N (1 - e^{-Z}) / Z} (the season integral
#' under \code{move_timing = 2}), which are the numbers fishing mortality is applied to in
#' the catch equation. Arrays named as outputs (e.g., \code{fish_q}, \code{CAA}) are
#' passed in with their dimensions set and returned filled over \code{1:n_yrs}. Called
#' from \code{\link{SPoRC_rtmb}}.
#'
#' @param n_pop,n_regions,n_yrs,n_seas,n_fish_fleets,n_sexes Model dimensions.
#' @param fish_q_blocks Catchability time block
#'   \code{[n_regions x n_yrs x n_fish_fleets]}.
#' @param ln_fish_q Log fishery catchability
#'   \code{[n_regions x n_blocks x n_fish_fleets]}.
#' @param fish_q Fishery catchability \code{[n_regions x n_yrs x n_fish_fleets]}, filled
#'   here.
#' @param ret_FAA,disc_FAA Retained and discarded fishing mortality at age
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]}.
#' @param ZAA Total mortality at age
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]}.
#' @param NAA Numbers at age
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]}.
#' @param CAA,DAA Retained and discarded catch at age
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]},
#'   replaced here by \code{ret_FAA} and \code{disc_FAA} times the numbers available.
#' @param CAL,DAL Retained and discarded catch at length
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_lens x n_sexes x n_fish_fleets]},
#'   filled here.
#' @param PredCatch,PredDiscard,PredFishIdx Predicted catch, discards and fishery index
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_fish_fleets]}, filled here.
#' @param fit_lengths Whether length compositions are computed (\code{0} or \code{1}).
#' @param SizeAgeTrans Size-age transition matrix
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes]}.
#' @param catch_units Units of catch by fleet \code{[n_fish_fleets]}: \code{0} =
#'   abundance, \code{1} = biomass.
#' @param discard_units Units of discards by fleet \code{[n_fish_fleets]}: \code{0} =
#'   abundance, \code{1} = biomass, \code{2} = fraction of the total catch discarded, in
#'   abundance, \code{3} = fraction of the total catch discarded, in biomass.
#' @param WAA_fish Fishery weight at age
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]}.
#' @param dmr Discard mortality rate \code{[n_regions x n_yrs x n_seas x n_fish_fleets]}.
#' @param fish_idx_type Fishery index type by fleet \code{[n_fish_fleets]}: \code{0} =
#'   abundance, \code{1} = biomass.
#' @param fish_sel,ret_sel Total and retained fishery selectivity at age
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]}.
#' @param Mrate Instantaneous movement rates \code{[n_pop x n_regions (from) x n_regions
#'   (to) x n_yrs x n_seas x n_ages x n_sexes]} (default = \code{NULL}). Used under
#'   \code{move_timing = 2} when \code{NAA_int} is not given.
#' @param move_steps The steps, with each one's season (\code{seas}), share of its season (\code{len}) and rates
#'   (\code{Mrate}, laid out as \code{Mrate} with the steps in place of the seasons) (default = \code{NULL}, each
#'   season one step at \code{Mrate}).
#' @param move_timing Order of movement and mortality within a season
#'   (default = \code{0}), see \code{\link{build_seas_operator}}. Under \code{2}, catch is
#'   taken from the season-integrated abundance (\code{NAA_int}).
#' @param seasdur Season durations \code{[n_seas]} (default = \code{rep(1, n_seas)}), used
#'   to scale \code{Mrate} under \code{move_timing = 2}.
#' @param NAA_int Season-integrated abundance
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]} from
#'   \code{\link{get_population_projection}} (default = \code{NULL}, computed here under
#'   \code{move_timing = 2}).
#' @param fish_idx_ages Ages summed in each fleet's index, as 0 or 1 weights
#'   \code{[n_ages x n_fish_fleets]} (default = \code{NULL}, all ages).
#' @param fish_q_type How catchability is obtained by fleet \code{[n_fish_fleets]}
#'   (default = \code{NULL}, all estimated): \code{0} = estimated as
#'   \code{exp(ln_fish_q)}, \code{1} = solved analytically as the ratio of mean observed
#'   to mean predicted, \code{2} = solved analytically on the log scale (see
#'   \code{\link{get_blocked_analytic_q}}).
#' @param ln_fish_q_devs Log-scale annual catchability deviations
#'   \code{[n_regions x n_yrs x n_fish_fleets]} (default = \code{NULL}, none).
#' @param ObsFishIdx,UseFishIdx Observed fishery index and whether each value is used
#'   \code{[n_regions x n_yrs x n_seas x n_fish_fleets]} (default = \code{NULL}). Only
#'   needed when a fleet solves catchability analytically.
#' @param FishIdx_seas_Type Whether each fleet's index is fit by season (\code{0}) or as a
#'   year total (\code{1}), in which case an analytic catchability is solved against that
#'   total, \code{[n_fish_fleets]} (default = \code{NULL}, all by season).
#' @param fish_idx_seas_wt Weight of each season in a year total
#'   \code{[n_regions x n_yrs x n_seas x n_fish_fleets]}, from
#'   \code{\link{get_fish_idx_seas_wt}} (default = \code{NULL}, when no fleet is fit as a
#'   year total).
#' @param do_caal Whether the catch at length and age arrays are built
#'   (default = \code{0}).
#' @param Fish_caal,Fish_caal_discard Retained and discarded catch at length and age
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x
#'   n_fish_fleets]} (default = \code{NULL}). Only filled when \code{do_caal = 1} and
#'   \code{fit_lengths = 1}.
#' @param SizeAgeTrans_fish Each fleet's own size-age transition matrix from the growth
#'   module \code{[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x
#'   n_fish_fleets]} (default = \code{NULL}, the shared \code{SizeAgeTrans} is used).
#' @param fish_len_comp_sel How catch at length is selected, by fleet
#'   \code{[n_fish_fleets]} (default = \code{NULL}, all \code{0}): \code{0} = selected at
#'   age and then spread over lengths, so every fish of an age is equally catchable,
#'   \code{1} = spread over lengths and then selected at length,
#'   \eqn{C_l = s(l) \sum_a P(l \mid a)\, N_a (1 - e^{-Z_a}) F / Z_a}, so longer fish of
#'   an age are caught more often. \code{1} requires \code{fish_selex_type = 1}.
#' @param fish_selex_type,ret_selex_type Whether total and retention selectivity are by
#'   age (\code{0}) or length (\code{1}) (default = \code{0}).
#' @param fish_sel_l,ret_sel_l Total and retained selectivity at length
#'   \code{[n_regions x n_yrs x n_lens x n_sexes x n_fish_fleets]}
#'   (default = \code{NULL}). Used under \code{fish_len_comp_sel = 1}.
#' @param Fmort Fishing mortality \code{[n_regions x n_yrs x n_seas x n_fish_fleets]}
#'   (default = \code{NULL}). Used under \code{fish_len_comp_sel = 1}.
#' @param expm_nsub How the matrix exponential is computed under \code{move_timing = 2}
#'   (default = \code{0}). See \code{\link{mat_exp}}.
#' @param WAA_disc Weight at age of the discarded fish, with the same dimensions as
#'   \code{WAA_fish} (default = \code{NULL}, discarded fish weigh the same as landed fish).
#' @param fish_sel_zero_ages Ages each fleet does not select (\code{1}) under selectivity by
#'   length \code{[n_ages x n_fish_fleets]} (default = \code{NULL}, none). \code{fish_sel}
#'   already has these zeros, so it is only read under \code{fish_len_comp_sel = 1}.
#'
#' @return List of \code{fish_q}, \code{CAA}, \code{DAA}, \code{CAL}, \code{DAL},
#'   \code{Fish_caal}, \code{Fish_caal_discard}, \code{PredCatch}, \code{PredDiscard} and
#'   \code{PredFishIdx}.
#'
#' @keywords internal
#' @import RTMB
get_fishery_observation_model <- function(
  n_pop,
  n_regions,
  n_yrs,
  n_seas,
  n_fish_fleets,
  n_sexes,
  fish_q_blocks,
  ln_fish_q,
  fish_q,
  ret_FAA,
  disc_FAA,
  ZAA,
  NAA,
  CAA,
  DAA,
  CAL,
  DAL,
  PredCatch,
  PredDiscard,
  PredFishIdx,
  fit_lengths,
  SizeAgeTrans,
  catch_units,
  discard_units,
  WAA_fish,
  dmr,
  fish_idx_type,
  fish_sel,
  ret_sel,
  Mrate = NULL,
  move_steps = NULL,
  move_timing = 0,
  seasdur = rep(1, n_seas),
  NAA_int = NULL,
  fish_idx_ages = NULL,
  fish_q_type = NULL,
  ln_fish_q_devs = NULL,
  ObsFishIdx = NULL,
  UseFishIdx = NULL,
  FishIdx_seas_Type = NULL,
  fish_idx_seas_wt = NULL,
  do_caal = 0,
  Fish_caal = NULL,
  Fish_caal_discard = NULL,
  SizeAgeTrans_fish = NULL,
  fish_len_comp_sel = NULL,
  fish_selex_type = 0,
  ret_selex_type = 0,
  fish_sel_l = NULL,
  ret_sel_l = NULL,
  Fmort = NULL,
  expm_nsub = 0,
  WAA_disc = NULL,
  fish_sel_zero_ages = NULL
) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  if(is.null(move_steps)) move_steps <- list(seas = seq_len(dim(NAA)[4]), len = rep(1, dim(NAA)[4]), Mrate = Mrate) # each season one step
  if(is.null(fish_q_type)) fish_q_type <- rep(0, n_fish_fleets)
  if(is.null(fish_len_comp_sel)) fish_len_comp_sel <- rep(0, n_fish_fleets)
  if(is.null(FishIdx_seas_Type)) FishIdx_seas_Type <- rep(0, n_fish_fleets)
  if(is.null(WAA_disc)) WAA_disc <- WAA_fish # discarded fish weigh the same as landed fish

  n_lens <- dim(CAL)[5] # length bins, read off a container that is always allocated

  # Every age contributes to the index unless a fleet restricts it.
  if(is.null(fish_idx_ages)) fish_idx_ages <- array(1, dim = c(dim(NAA)[5], n_fish_fleets))

  if(move_timing == 2 && is.null(NAA_int)) {
    n_ages <- dim(NAA)[5]
    NAA_int <- array(0, dim = dim(ZAA)) # the model years, as the dynamics pass it and the catch at age below reads it
    for(p in 1:n_pop) {
      for(y in 1:n_yrs) {
        for(seas in 1:n_seas) {
          step_idx <- which(move_steps$seas == seas) # the season's steps (one when it is not split)
          for(a in 1:n_ages) {
            for(s in 1:n_sexes) {
              NAA_int[p,,y,seas,a,s] <- integrate_seas_abundance(NAA[p,,y,seas,a,s], ZAA[p,,y,seas,a,s],
                                                                 move_steps$Mrate[p,,,y,step_idx,a,s], seasdur[seas], expm_nsub = expm_nsub, len = move_steps$len[step_idx])
            } # end s loop
          } # end a loop
        } # end seas loop
      } # end y loop
    } # end p loop
  }

  # what is availiable for removals; cont movement uses season integrated abundance
  Avail <- if(move_timing == 2) NAA_int else {
    array(NAA[,,1:n_yrs,,,, drop = FALSE] * (1 - exp(-ZAA)) / ZAA, dim = dim(ZAA))
  }

  # Retained and dead discarded catch at age, F times the season-available abundance, spatial Baranov (season-integrated) under move_timing == 2
  # one product each, Avail repeating over fleets (the last dim); filling a slice at a time copies the whole array every time
  CAA <- ret_FAA * as.vector(Avail)
  DAA <- disc_FAA * as.vector(Avail)

  for(p in 1:n_pop) {
    for(r in 1:n_regions) {
      for(y in 1:n_yrs) {
        for(f in 1:n_fish_fleets) {

          # Analytically solved fleets read no ln_fish_q at all and get their
          # catchability filled in after the unscaled index exists, so hold them at 1.
          if(fish_q_type[f] != 0) {
            fish_q[r,y,f] <- 1
          } else {
            fish_q_blk_idx <- fish_q_blocks[r,y,f] # get time-block catchability index
            ln_q_y <- ln_fish_q[r,fish_q_blk_idx,f]
            dev_y <- if(is.null(ln_fish_q_devs)) 0 else ln_fish_q_devs[r,y,f] # devs
            fish_q[r,y,f] <- exp(ln_q_y + dev_y) # Input into fishery catchability container
          }

          for(seas in 1:n_seas) {

            if(fit_lengths == 1) {
              for(s in 1:n_sexes) {

                # the fleet's own key when the growth module built one, the shared data key otherwise
                if(is.null(SizeAgeTrans_fish)) {
                  key_f <- SizeAgeTrans[p,r,y,seas,,,s]
                } else {
                  key_f <- SizeAgeTrans_fish[p,r,y,seas,,,s,f]
                }
                if(fish_len_comp_sel[f] == 0) {
                  CAL[p,r,y,seas,,s,f] <- key_f %*% CAA[p,r,y,seas,,s,f] # Retained Catch at length
                  DAL[p,r,y,seas,,s,f] <- key_f %*% DAA[p,r,y,seas,,s,f] # Discarded Catch at length

                  # compute conditional age at length
                  if(do_caal == 1) {
                    Fish_caal[p,r,y,seas,,,s,f] <- key_f * rep(CAA[p,r,y,seas,,s,f], each = n_lens) # Retained catch at length and age
                    Fish_caal_discard[p,r,y,seas,,,s,f] <- key_f * rep(DAA[p,r,y,seas,,s,f], each = n_lens) # Discarded catch at length and age
                  } # building caal

                } else {

                  # selectivity applied at length. the fish available over the season at each age are spread over length by the composition key, then taken length by length
                  avail <- Avail[p,r,y,seas,,s] * Fmort[r,y,seas,f]
                  if(!is.null(fish_sel_zero_ages)) avail <- avail * (1 - fish_sel_zero_ages[,f]) # ages the fleet does not select
                  if(ret_selex_type == 1) { # if length based selex
                    ret_l <- ret_sel_l[r,y,,s,f]
                    ret_a <- rep(1, length(avail))
                  } else {
                    ret_l <- rep(1, n_lens)
                    ret_a <- ret_sel[p,r,y,seas,,s,f]
                  }

                  # length based selex
                  sel_at_l <- fish_sel_l[r,y,,s,f]
                  kept <- rep(ret_l, length(avail)) * rep(ret_a, each = n_lens) # fraction retained by length and age, one of the two is 1
                  joint_ret <- (key_f * rep(avail, each = n_lens)) * sel_at_l * kept # get joint length age retained catch
                  joint_disc <- (key_f * rep(avail, each = n_lens)) * sel_at_l * (1 - kept) * dmr[r,y,seas,f] # get joint length age discarded catch

                  # get catch at length
                  CAL[p,r,y,seas,,s,f] <- rowSums(joint_ret)
                  DAL[p,r,y,seas,,s,f] <- rowSums(joint_disc)

                  # building caal
                  if(do_caal == 1) {
                    Fish_caal[p,r,y,seas,,,s,f] <- joint_ret
                    Fish_caal_discard[p,r,y,seas,,,s,f] <- joint_disc
                  }

                }
              } # end s loop
            } # fitting lengths

            # Get catch
            if(catch_units[f] == 0) PredCatch[p,r,y,seas,f] <- sum(CAA[p,r,y,seas,,,f]) # abundance
            if(catch_units[f] == 1) PredCatch[p,r,y,seas,f] <- sum(CAA[p,r,y,seas,,,f] * WAA_fish[p,r,y,seas,,,f]) # biomass

            # Get discards
            if(discard_units[f] == 0) PredDiscard[p,r,y,seas,f] <- sum(DAA[p,r,y,seas,,,f] / dmr[r,y,seas,f])  # total discard abundance
            if(discard_units[f] == 1) PredDiscard[p,r,y,seas,f] <- sum(DAA[p,r,y,seas,,,f] / dmr[r,y,seas,f] * WAA_disc[p,r,y,seas,,,f])  # total discard biomass
            if(discard_units[f] == 2) {
              total_catch <- CAA[p,r,y,seas,,,f] + DAA[p,r,y,seas,,,f] / dmr[r,y,seas,f]
              PredDiscard[p,r,y,seas,f] <- 1 - sum(CAA[p,r,y,seas,,,f]) / sum(total_catch)
            } # abundance fraction
            if(discard_units[f] == 3) {
              landed_biomass <- CAA[p,r,y,seas,,,f] * WAA_fish[p,r,y,seas,,,f]
              discard_biomass <- DAA[p,r,y,seas,,,f] / dmr[r,y,seas,f] * WAA_disc[p,r,y,seas,,,f]
              PredDiscard[p,r,y,seas,f] <- 1 - sum(landed_biomass) / sum(landed_biomass + discard_biomass)
            } # biomass fraction

            # get fishery index from the mean numbers available over the season, the ones the catch is taken from
            FishIdxN <- Avail[p,r,y,seas,,]
            # fish_idx_ages restricts which ages enter the index total without
            # touching the selectivity the compositions share.
            fidx_ages <- array(fish_idx_ages[,f], dim = c(dim(NAA)[5], n_sexes))
            # index numbers at age, before catchability. the at-age likelihood reads this so it
            # inherits the same timing and movement treatment the aggregated index gets
            if(fish_idx_type[f] == 0) PredFishIdx[p,r,y,seas,f] <- fish_q[r,y,f] * sum(FishIdxN * fish_sel[p,r,y,seas,,,f] * ret_sel[p,r,y,seas,,,f] * fidx_ages) # retained abundance
            if(fish_idx_type[f] == 1) PredFishIdx[p,r,y,seas,f] <- fish_q[r,y,f] * sum(FishIdxN * fish_sel[p,r,y,seas,,,f] * ret_sel[p,r,y,seas,,,f] * WAA_fish[p,r,y,seas,,,f] * fidx_ages) # retained biomass
          } # end seas loop

        } # end f loop
      } # end y loop
    } # end r loop
  } # end p loop

  # a catchability that is a scaling nuisance is concentrated out rather than estimated, solved on the
  # prediction the likelihood compares each observation with, once per catchability time block
  if(any(fish_q_type != 0) && !is.null(ObsFishIdx) && !is.null(UseFishIdx)) {
    for(f in 1:n_fish_fleets) {
      if(fish_q_type[f] == 0) next
      for(r in 1:n_regions) {

        use_rf <- array(UseFishIdx[r,,,f], dim = c(n_yrs, n_seas))
        if(!any(use_rf == 1)) next
        obs_idx <- which(use_rf == 1)
        obs_map <- arrayInd(obs_idx, dim(use_rf))

        obs_vec <- rep(0, length(obs_idx))
        pred_vec <- rep(0, length(obs_idx))
        for(i in seq_along(obs_idx)) {
          y <- obs_map[i,1]
          seas <- obs_map[i,2]
          obs_vec[i] <- ObsFishIdx[r,y,seas,f]
          pred_vec[i] <- get_seas_pred(PredFishIdx, r, y, seas, f, FishIdx_seas_Type[f], fish_idx_seas_wt)
        } # end i loop

        # one solved catchability per time block, from the observations in that block
        blk_yr <- fish_q_blocks[r,,f]
        q_yr <- get_blocked_analytic_q(
          q_type = fish_q_type[f],
          obs_vec = obs_vec,
          pred_vec = pred_vec,
          yr_obs = obs_map[,1],
          blk_yr = blk_yr,
          n_blk = max(blk_yr)
        )

        fish_q[r,,f] <- q_yr
        PredFishIdx[,r,,,f] <- PredFishIdx[,r,,,f] * rep(q_yr, each = n_pop)

      } # end r loop
    } # end f loop
  }

  return(list(
    fish_q = fish_q,
    CAA = CAA,
    DAA = DAA,
    CAL = CAL,
    DAL = DAL,
    Fish_caal = Fish_caal,
    Fish_caal_discard = Fish_caal_discard,
    PredCatch = PredCatch,
    PredDiscard = PredDiscard,
    PredFishIdx = PredFishIdx
  ))

} # end function

#' Survey observation model
#'
#' Computes the predicted survey index at age and length and the survey indices from the
#' population. Arrays named as outputs (e.g., \code{srv_q}, \code{SrvIAA}) are passed in
#' with their dimensions set and returned filled over \code{1:n_yrs} (\code{srv_sel} is
#' updated when selectivity is by length). Called from \code{\link{SPoRC_rtmb}}.
#'
#' @param n_pop,n_regions,n_yrs,n_seas,n_srv_fleets,n_sexes Model dimensions.
#' @param srv_q_blocks Catchability time block \code{[n_regions x n_yrs x n_srv_fleets]}.
#' @param ln_srv_q Log survey catchability \code{[n_regions x n_blocks x n_srv_fleets]}.
#' @param srv_q Survey catchability \code{[n_regions x n_yrs x n_srv_fleets]}, filled
#'   here.
#' @param ln_srv_q_devs Log-scale annual catchability deviations
#'   \code{[n_regions x n_yrs x n_srv_fleets]}, or \code{NULL} for none.
#' @param srv_selex_type Whether survey selectivity is by age (\code{0}) or length
#'   (\code{1}).
#' @param srv_sel Survey selectivity at age
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_srv_fleets]}. When
#'   \code{srv_selex_type = 1}, it is computed here from \code{srv_sel_l} through the
#'   size-age transition matrix.
#' @param srv_sel_l Survey selectivity at length
#'   \code{[n_regions x n_yrs x n_lens x n_sexes x n_srv_fleets]}.
#' @param SizeAgeTrans Size-age transition matrix
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes]}.
#' @param NAA Numbers at age
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]}.
#' @param ZAA Total mortality at age
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]}.
#' @param t_srv Survey timing, as the fraction of the season elapsed
#'   \code{[n_regions x n_seas x n_srv_fleets]}.
#' @param SrvIAA Survey index at age
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_srv_fleets]}, filled
#'   here.
#' @param fit_lengths Whether length compositions are computed (\code{0} or \code{1}).
#' @param SrvIAL Survey index at length
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_lens x n_sexes x n_srv_fleets]}, filled
#'   here.
#' @param srv_idx_type Survey index type by fleet \code{[n_srv_fleets]}: \code{0} =
#'   abundance, \code{1} = biomass.
#' @param WAA_srv Survey weight at age
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_srv_fleets]}.
#' @param PredSrvIdx Predicted survey index
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_srv_fleets]}, filled here.
#' @param Mrate Instantaneous movement rates \code{[n_pop x n_regions (from) x n_regions
#'   (to) x n_yrs x n_seas x n_ages x n_sexes]} (default = \code{NULL}). Required under
#'   \code{move_timing = 2}.
#' @param move_steps The steps, with each one's season (\code{seas}), share of its season (\code{len}) and rates
#'   (\code{Mrate}, laid out as \code{Mrate} with the steps in place of the seasons) (default = \code{NULL}, each
#'   season one step at \code{Mrate}).
#' @param move_timing Order of movement and mortality within a season
#'   (default = \code{0}), see \code{\link{build_seas_operator}}. Under \code{2}, the
#'   numbers are advanced to the survey time with \code{\link{survey_state}}.
#' @param seasdur Season durations \code{[n_seas]} (default = \code{rep(1, n_seas)}), used
#'   to scale \code{Mrate} under \code{move_timing = 2}.
#' @param srv_idx_ages Ages summed in each fleet's index, as 0 or 1 weights
#'   \code{[n_ages x n_srv_fleets]} (default = \code{NULL}, all ages). A single age gives
#'   an index of that age alone, while the compositions still use every age.
#' @param srv_sel_zero_ages Ages each fleet does not select (\code{1}) under selectivity by
#'   length \code{[n_ages x n_srv_fleets]} (default = \code{NULL}, none).
#' @param srv_q_type How catchability is obtained by fleet \code{[n_srv_fleets]}
#'   (default = \code{NULL}, all estimated): \code{0} = estimated as \code{exp(ln_srv_q)},
#'   \code{1} = solved analytically as the ratio of mean observed to mean predicted,
#'   \code{2} = solved analytically on the log scale as
#'   \code{exp(mean(log(obs) - log(pred)))}.
#' @param ObsSrvIdx,UseSrvIdx Observed survey index and whether each value is used
#'   \code{[n_regions x n_yrs x n_seas x n_srv_fleets]} (default = \code{NULL}). Only
#'   needed when a fleet solves catchability analytically.
#' @param SrvIdx_seas_Type Whether each fleet's index is fit by season (\code{0}) or as a
#'   year total (\code{1}), in which case an analytic catchability is solved against that
#'   total, \code{[n_srv_fleets]} (default = \code{NULL}, all by season).
#' @param do_caal Whether the survey index at length and age array is built
#'   (default = \code{0}).
#' @param Srv_caal Survey index at length and age \code{[n_pop x n_regions x n_yrs x
#'   n_seas x n_lens x n_ages x n_sexes x n_srv_fleets]} (default = \code{NULL}). Only
#'   filled when \code{do_caal = 1} and \code{fit_lengths = 1}.
#' @param SizeAgeTrans_srv Each survey's own size-age transition matrix from the growth
#'   module \code{[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x
#'   n_srv_fleets]} (default = \code{NULL}, the shared \code{SizeAgeTrans} is used).
#' @param srv_len_comp_sel How the survey index at length is formed, by fleet
#'   \code{[n_srv_fleets]} (default = \code{NULL}, all \code{0}): \code{0} = the index at
#'   age spread over lengths, \code{1} = the numbers spread over lengths and then selected
#'   at length, \eqn{I_l = s(l) \sum_a P(l \mid a)\, N_a e^{-t Z_a}}. \code{1} requires
#'   \code{srv_selex_type = 1}.
#' @param srv_same_yr First year with the same selectivity and size at age
#'   \code{[n_regions x n_yrs x n_srv_fleets]}, from \code{\link{get_age_sel_same_yr}}
#'   (default = \code{NULL}, every year is computed).
#' @param expm_nsub How the matrix exponential is computed under \code{move_timing = 2}
#'   (default = \code{0}). See \code{\link{mat_exp}}.
#'
#' @return List of \code{srv_q}, \code{srv_sel}, \code{SrvIAA}, \code{SrvIAL},
#'   \code{Srv_caal} and \code{PredSrvIdx}.
#'
#' @keywords internal
#' @import RTMB
get_survey_observation_model <- function(
  n_pop,
  n_regions,
  n_yrs,
  n_seas,
  n_srv_fleets,
  n_sexes,
  srv_q_blocks,
  ln_srv_q,
  srv_q,
  ln_srv_q_devs,
  srv_selex_type,
  srv_sel,
  srv_sel_l,
  SizeAgeTrans,
  NAA,
  ZAA,
  t_srv,
  SrvIAA,
  fit_lengths,
  SrvIAL,
  srv_idx_type,
  WAA_srv,
  PredSrvIdx,
  Mrate = NULL,
  move_steps = NULL,
  move_timing = 0,
  seasdur = rep(1, n_seas),
  srv_idx_ages = NULL,
  srv_q_type = NULL,
  ObsSrvIdx = NULL,
  UseSrvIdx = NULL,
  SrvIdx_seas_Type = NULL,
  do_caal = 0,
  Srv_caal = NULL,
  SizeAgeTrans_srv = NULL,
  srv_len_comp_sel = NULL,
  expm_nsub = 0,
  srv_same_yr = NULL,
  srv_sel_zero_ages = NULL
) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  if(is.null(move_steps)) move_steps <- list(seas = seq_len(dim(NAA)[4]), len = rep(1, dim(NAA)[4]), Mrate = Mrate) # each season one step
  n_ages <- dim(NAA)[5]
  n_lens <- dim(SrvIAL)[5] # length bins, read off a container that is always allocated

  # Every age contributes to the index unless a fleet restricts it, and every
  # fleet estimates its own catchability unless it solves one analytically.
  if(is.null(srv_idx_ages)) srv_idx_ages <- array(1, dim = c(n_ages, n_srv_fleets))
  if(is.null(srv_q_type)) srv_q_type <- rep(0, n_srv_fleets)
  if(is.null(SrvIdx_seas_Type)) SrvIdx_seas_Type <- rep(0, n_srv_fleets)

  # Numbers at survey timing
  if(move_timing == 2) {
    n_ages_srv <- dim(NAA)[5]
    SrvN <- array(0, dim = c(dim(NAA), n_srv_fleets))
    for(p in 1:n_pop) {
      for(y in 1:n_yrs) {
        for(seas in 1:n_seas) {
          step_idx <- which(move_steps$seas == seas) # the season's steps (one when it is not split)
          for(sf in 1:n_srv_fleets) {
            for(a in 1:n_ages_srv) {
              for(s in 1:n_sexes) {
                SrvN[p,,y,seas,a,s,sf] <- survey_state(NAA[p,,y,seas,a,s], NULL, ZAA[p,,y,seas,a,s],
                                                       move_steps$Mrate[p,,,y,step_idx,a,s], seasdur[seas],
                                                       t_srv[,seas,sf], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
              } # end s loop
            } # end a loop
          } # end sf loop
        } # end seas loop
      } # end y loop
    } # end p loop
  }

  for(p in 1:n_pop) {
    for(r in 1:n_regions) {
      for(y in 1:n_yrs) {
        for(sf in 1:n_srv_fleets) {

          # Analytically solved fleets read no ln_srv_q at all and get their
          # catchability filled in after the unscaled index exists, so hold them at 1.
          if(srv_q_type[sf] != 0) {
            srv_q[r,y,sf] <- 1
          } else {
            srv_q_blk_idx <- srv_q_blocks[r,y,sf] # get time-block catchability index
            ln_q_y <- ln_srv_q[r,srv_q_blk_idx,sf]
            dev_y <- if(is.null(ln_srv_q_devs)) 0 else ln_srv_q_devs[r,y,sf] # devs
            srv_q[r,y,sf] <- exp(ln_q_y + dev_y) # Input into survey catchability container
          }

          for(seas in 1:n_seas) {

            # Convert length-selex to age-selex
            # the survey's own key when the growth module built one, the shared data key otherwise
            key_sf <- function(s) if(is.null(SizeAgeTrans_srv)) SizeAgeTrans[p,r,y,seas,,,s] else SizeAgeTrans_srv[p,r,y,seas,,,s,sf]
            if(srv_selex_type == 1) {
              same_yr <- if(is.null(srv_same_yr)) y else srv_same_yr[r,y,sf] # first year with the same selectivity and size at age
              if(same_yr < y) {
                srv_sel[p,r,y,seas,,,sf] <- srv_sel[p,r,same_yr,seas,,,sf]
              } else {
                for(s in 1:n_sexes) {
                  srv_sel[p,r,y,seas,,s,sf] <- srv_sel_l[r,y,,s,sf] %*% key_sf(s)
                  if(!is.null(srv_sel_zero_ages)) srv_sel[p,r,y,seas,which(srv_sel_zero_ages[,sf] == 1),s,sf] <- 0 # ages the survey does not select
                } # end s loop
              }
            }

            if(move_timing == 2) {
              # Selectivity applies at the destination region, after propagation
              SrvIAA[p,r,y,seas,,,sf] <- SrvN[p,r,y,seas,,,sf] * srv_sel[p,r,y,seas,,,sf] # Survey index at age
            } else {
              SrvIAA[p,r,y,seas,,,sf] <- NAA[p,r,y,seas,,] * srv_sel[p,r,y,seas,,,sf] * exp(-t_srv[r,seas,sf] * ZAA[p,r,y,seas,,]) # Survey index at age
            }

            if(fit_lengths == 1) {
              for(s in 1:n_sexes) {
                if(is.null(srv_len_comp_sel) || srv_len_comp_sel[sf] == 0) {
                  SrvIAL[p,r,y,seas,,s,sf] <- key_sf(s) %*% SrvIAA[p,r,y,seas,,s,sf] # Survey index at length
                  # joint survey index at length and age, built like the fishery arrays, with each age
                  # column of P(len | age) scaled by the index at that age
                  if(do_caal == 1) Srv_caal[p,r,y,seas,,,s,sf] <- key_sf(s) * rep(SrvIAA[p,r,y,seas,,s,sf], each = n_lens) # Survey index at length and age
                } else {
                  # selectivity applied at length. the numbers present at the survey's timing spread
                  # over length by the composition key, then selected length by length
                  if(move_timing == 2) {
                    present <- SrvN[p,r,y,seas,,s,sf]
                  } else {
                    present <- NAA[p,r,y,seas,,s] * exp(-t_srv[r,seas,sf] * ZAA[p,r,y,seas,,s])
                  }
                  if(!is.null(srv_sel_zero_ages)) present <- present * (1 - srv_sel_zero_ages[,sf]) # ages the survey does not select
                  joint <- (key_sf(s) * rep(present, each = n_lens)) * srv_sel_l[r,y,,s,sf] # [len, age]
                  SrvIAL[p,r,y,seas,,s,sf] <- rowSums(joint)
                  if(do_caal == 1) Srv_caal[p,r,y,seas,,,s,sf] <- joint
                }
              } # end s loop
            } # fitting lengths

            # srv_idx_ages restricts which ages enter the index total without touching the
            # selectivity the compositions share. an index of a single age is the limiting case
            idx_ages <- array(srv_idx_ages[,sf], dim = c(n_ages, n_sexes))
            if(srv_idx_type[sf] == 0) PredSrvIdx[p,r,y,seas,sf] <- srv_q[r,y,sf] * sum(SrvIAA[p,r,y,seas,,,sf] * idx_ages) # abundance
            if(srv_idx_type[sf] == 1) PredSrvIdx[p,r,y,seas,sf] <- srv_q[r,y,sf] * sum(SrvIAA[p,r,y,seas,,,sf] * WAA_srv[p,r,y,seas,,,sf] * idx_ages) # biomass

          } # end seas loop

        } # end sf loop
      } # end y loop
    } # end r loop
  } # end p loop

  ### Analytically solved catchability ---------------------------------------
  # a fleet's catchability can be a scaling nuisance and concentrated out of the likelihood.
  # solved once per catchability time block rather than pooled across the whole series
  if(any(srv_q_type != 0) && !is.null(ObsSrvIdx) && !is.null(UseSrvIdx)) {
    for(sf in 1:n_srv_fleets) {
      if(srv_q_type[sf] == 0) next
      for(r in 1:n_regions) {

        use_rf <- array(UseSrvIdx[r,,,sf], dim = c(n_yrs, n_seas))
        if(!any(use_rf == 1)) next
        obs_idx <- which(use_rf == 1)
        obs_map <- arrayInd(obs_idx, dim(use_rf))

        obs_vec <- rep(0, length(obs_idx))
        pred_vec <- rep(0, length(obs_idx))
        for(i in seq_along(obs_idx)) {
          y <- obs_map[i,1]
          seas <- obs_map[i,2]
          obs_vec[i] <- ObsSrvIdx[r,y,seas,sf]
          pred_vec[i] <- get_seas_pred(PredSrvIdx, r, y, seas, sf, SrvIdx_seas_Type[sf]) # the year's total for a season total
        } # end i loop

        # one solved catchability per time block, from the observations in that block
        blk_yr <- srv_q_blocks[r,,sf]
        q_yr <- get_blocked_analytic_q(
          q_type = srv_q_type[sf],
          obs_vec = obs_vec,
          pred_vec = pred_vec,
          yr_obs = obs_map[,1],
          blk_yr = blk_yr,
          n_blk = max(blk_yr)
        )

        srv_q[r,,sf] <- q_yr
        PredSrvIdx[,r,,,sf] <- PredSrvIdx[,r,,,sf] * rep(q_yr, each = n_pop)

      } # end r loop
    } # end sf loop
  }

  return(list(
    srv_q = srv_q,
    srv_sel = srv_sel,
    SrvIAA = SrvIAA,
    SrvIAL = SrvIAL,
    Srv_caal = Srv_caal,
    PredSrvIdx = PredSrvIdx
  ))

} # end function
