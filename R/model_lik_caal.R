# Stage 2 of 3: objective function
#
# Conditional age-at-length likelihoods. A CAAL observation is an age composition within one length
# bin, so this loops length bins and hands each row to model_lik_comps.R.

# Conditional Age-at-Length Likelihood --------------------------------------

#' Conditional age-at-length likelihood
#'
#' Computes the negative log-likelihood of conditional age-at-length (CAAL) data for one
#' year, season and fleet. A CAAL observation is the age composition of the fish sampled
#' from one length bin, so each length bin is treated as its own age composition and
#' evaluated with \code{\link{Get_Comp_Likelihoods}}.
#'
#' @param Exp Expected numbers at length and age (from \code{Fish_caal},
#'   \code{Fish_caal_discard} or \code{Srv_caal})
#'   \code{[n_regions x n_lens x n_model_bins x n_sexes]}.
#' @param Obs Observed CAAL counts or proportions
#'   \code{[n_regions x n_lens x n_obs_bins x n_sexes]}.
#' @param ISS Input sample size \code{[n_regions x n_lens x n_sexes]}. This is the number
#'   aged within the length bin, not the number measured.
#' @param Wt_Mltnml Multinomial weights \code{[n_regions x n_lens x n_sexes]}.
#' @param ln_theta Log overdispersion for the Dirichlet-multinomial
#'   \code{[n_regions x n_sexes]}. One value per region and sex is shared across length
#'   bins, since the bins come from one length-stratified sample.
#' @param ln_theta_agg Log overdispersion used when \code{Comp_Type = 0}.
#' @param Comp_Type Composition structure, as in \code{\link{Get_Comp_Likelihoods}}:
#'   \code{0} = aggregated, \code{1} = split by region and sex, \code{2} = joint across
#'   sexes and split by region.
#' @param Likelihood_Type Likelihood: \code{0} = multinomial, \code{1} =
#'   Dirichlet-multinomial. No other families are supported for CAAL data.
#' @param n_regions Number of regions.
#' @param n_lens Number of length bins.
#' @param n_model_bins Number of model age bins.
#' @param n_obs_bins Number of observed age bins.
#' @param n_sexes Number of sexes.
#' @param AgeingError Ageing error matrix from model ages to observed ages.
#' @param use Whether each cell is used (\code{1}) or ignored (\code{0})
#'   \code{[n_regions x n_lens]}. A length bin with no aged fish in any region is skipped.
#' @param addtocomp Small constant added to the compositions so that zeros can be fit.
#' @param comp_bins Observed age bins the composition is fit over (default = \code{NULL},
#'   all bins). The same bins are used at every length, and refer to observed ages (after
#'   ageing error).
#' @param comp_const_obs Whether \code{addtocomp} is added to the observed proportions
#'   that weight the multinomial (default = \code{1}).
#'
#' @return Negative log-likelihood \code{[n_regions x n_lens x n_sexes]}. Length bins with
#'   no observations stay at zero.
#'
#' @keywords internal
#' @import RTMB
Get_CAAL_Likelihoods = function(Exp,
                                Obs,
                                ISS,
                                Wt_Mltnml,
                                ln_theta,
                                ln_theta_agg,
                                Comp_Type,
                                Likelihood_Type,
                                n_regions,
                                n_lens,
                                n_model_bins,
                                n_obs_bins,
                                n_sexes,
                                AgeingError,
                                use,
                                addtocomp,
                                comp_bins = NULL,
                                comp_const_obs = 1
                                ) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  caal_nLL = array(0, dim = c(n_regions, n_lens, n_sexes)) # initialize nLL here

  # Coerce to full shape
  Exp = array(Exp, dim = c(n_regions, n_lens, n_model_bins, n_sexes))
  Obs = array(Obs, dim = c(n_regions, n_lens, n_obs_bins, n_sexes))
  ISS = array(ISS, dim = c(n_regions, n_lens, n_sexes))
  Wt_Mltnml = array(Wt_Mltnml, dim = c(n_regions, n_lens, n_sexes))
  use = array(use, dim = c(n_regions, n_lens))

  for(l in 1:n_lens) {

    # a length bin with no aged fish anywhere contributes nothing and must be
    # skipped, since the composition routines normalizes by a row sum - could cause an Inf
    if(sum(use[,l]) < 1) next

    caal_nLL[,l,] = Get_Comp_Likelihoods(
      Exp = array(Exp[,l,,], dim = c(n_regions, n_model_bins, n_sexes)),
      Obs = array(Obs[,l,,], dim = c(n_regions, n_obs_bins, n_sexes)),
      ISS = array(ISS[,l,], dim = c(n_regions, n_sexes)),
      Wt_Mltnml = array(Wt_Mltnml[,l,], dim = c(n_regions, n_sexes)),
      ln_theta = ln_theta,
      ln_theta_agg = ln_theta_agg,
      Comp_Type = Comp_Type,
      Likelihood_Type = Likelihood_Type,
      n_regions = n_regions,
      n_model_bins = n_model_bins,
      n_obs_bins = n_obs_bins,
      n_sexes = n_sexes,
      age_or_len = 0, # a CAAL row is an age composition, so ageing error applies
      AgeingError = AgeingError,
      use = use[,l],
      addtocomp = addtocomp,
      comp_bins = comp_bins,
      comp_const_obs = comp_const_obs
    )

  } # end l loop

  return(caal_nLL)

} # end function


# One Step Ahead Residual Packing -------------------------------------------

#' Pack observed CAAL data into one vector for OSA residuals
#'
#' Builds the vector of observations that \code{RTMB::oneStepPredict} needs for
#' conditional age-at-length data. This follows \code{\link{pack_comp_osa}}, with a loop
#' over length bins inside the season loop, so each length bin is its own group of age
#' bins. Only the multinomial and Dirichlet-multinomial are handled, since these are the
#' only ones the CAAL likelihood supports. Counts are formed as for the marginal
#' compositions:
#' \itemize{
#'   \item Multinomial (\code{0}): counts = round(prop x ISS x Wt)
#'   \item Dirichlet-multinomial (\code{1}): counts = round(prop x ISS)
#' }
#' The order is year, fleet, season, length bin, then region fastest within the group,
#' which is the order \code{\link{eval_caal_osa}} reads the vector in.
#'
#' @param ObsArr Observed CAAL
#'   \code{[n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x n_fleets]}.
#' @param ISSArr Input sample sizes
#'   \code{[n_regions x n_yrs x n_seas x n_lens x n_sexes x n_fleets]}.
#' @param WtArr Multinomial weights, the same dimensions as \code{ISSArr}.
#' @param UseArr Whether each observation is used
#'   \code{[n_regions x n_yrs x n_seas x n_lens x n_fleets]}.
#' @param TypeMat Composition structure \code{[n_yrs x n_fleets]}.
#' @param LikeTypeVec Likelihood type by fleet.
#' @param n_yrs Number of years.
#' @param n_seas Number of seasons.
#' @param n_lens Number of length bins.
#' @param n_fleets Number of fleets.
#' @param n_sexes Number of sexes.
#' @param addtocomp Small constant added to the proportions before normalizing.
#' @param return_labels Whether a data frame labeling each element (in the same order) is
#'   also returned, for labeling \code{TMB::oneStepPredict()} residuals afterwards
#'   (default = \code{FALSE}).
#' @param BinsArr Observed age bins each fleet is fit over, as 0 or 1
#'   \code{[n_obs_bins x n_fleets]} (default = \code{NULL}, all bins).
#'
#' @return The vector of observations, or \code{NULL} when no fleet has CAAL data. Under
#'   \code{return_labels = TRUE}, a list with \code{vec} and \code{labels}.
#'
#' @keywords internal
#' @import RTMB
pack_caal_osa = function(ObsArr, ISSArr, WtArr, UseArr, TypeMat, LikeTypeVec,
                         n_yrs, n_seas, n_lens, n_fleets, n_sexes, addtocomp,
                         return_labels = FALSE, BinsArr = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  n_obs_bins = dim(ObsArr)[5]

  # the observed age bins a fleet is fitted over, the same at every length bin. the OSA routine must
  # be given the same array or it reads the wrong bins
  bins_of = function(f) {
    if(is.null(BinsArr)) return(seq_len(n_obs_bins))
    if(nrow(BinsArr) != n_obs_bins) {
      stop("bin selection array has ", nrow(BinsArr), " rows but the observations have ", n_obs_bins,
           " bins. The *_bins argument must be indexed on the observed bins of the data source it restricts.")
    }
    return(which(BinsArr[,f] == 1))
  }

  # the label rows for one accepted (y, seas, f, l) group, in the same element
  # order as the packed values
  make_labels = function(used, n_ru, comp_type, like_type, y, seas, f, l) {
    fit_bins = bins_of(f)   # true observed bin numbers, so labels stay comparable across fleets
    n_bins = length(fit_bins)
    if(comp_type == 0) {
      region = rep(used[1], n_bins)
      sex = rep(1, n_bins)
      bin = fit_bins
      last_in_group = (bin == fit_bins[n_bins])
    } else {
      region = rep(used, times = n_bins * n_sexes)
      bin = rep(rep(fit_bins, each = n_ru), times = n_sexes)
      sex = rep(1:n_sexes, each = n_ru * n_bins)
      # split by sex, each region and sex is its own multinomial with its own determined bin. joint by
      # sex, the whole stack per region is one multinomial with a single determined cell
      if(comp_type == 1) {
        last_in_group = (bin == fit_bins[n_bins])
      } else {
        last_in_group = (bin == fit_bins[n_bins]) & (sex == n_sexes)
      }
    }
    return(data.frame(
      region = region,
      year = y,
      season = seas,
      len = l,
      fleet = f,
      sex = sex,
      bin = bin,
      comp_type = comp_type,
      likelihood_type = like_type,
      family = "discrete",
      last_in_group = last_in_group
    ))
  }

  clean = list()
  label_rows = list()

  for(y in 1:n_yrs) {
    for(f in 1:n_fleets) {
      if(!LikeTypeVec[f] %in% c(0,1)) next # CAAL supports the discrete families only
      for(seas in 1:n_seas) {
        for(l in 1:n_lens) {

          use_vec = UseArr[, y, seas, l, f]
          if(sum(use_vec) < 1) next

          comp_type = TypeMat[y, f]
          like_type = LikeTypeVec[f]
          used = which(use_vec == 1)
          n_ru = length(used)

          obs_slice = ObsArr[used, y, seas, l, , , f, drop = FALSE]
          dim(obs_slice) = c(n_ru, n_obs_bins, n_sexes)

          fit_bins = bins_of(f)
          n_bins = length(fit_bins)
          if(n_bins < n_obs_bins) obs_slice = obs_slice[, fit_bins, , drop = FALSE]

          if(comp_type == 2) {
            # Joint by sex, so the true sample is one joint draw across sexes
            for(rr in 1:n_ru) {
              r_orig = used[rr]
              iss = ISSArr[r_orig, y, seas, l, 1, f]
              wt = WtArr[r_orig, y, seas, l, 1, f]
              obs_row = as.vector(obs_slice[rr, , ]) # bin-fastest-then-sex
              obs_prop = (obs_row + addtocomp) / sum(obs_row + addtocomp)
              if(like_type == 0) obs_row = round(obs_prop * iss * wt) # multinomial
              if(like_type == 1) obs_row = round(obs_prop * iss) # DM (no Wt)
              for(s in 1:n_sexes) {
                obs_slice[rr, , s] = obs_row[((s - 1) * n_bins + 1):(s * n_bins)]
              } # end s loop
            } # end rr loop
          } else {
            # Aggregated (ct 0) or split by region and sex (ct 1), so each region and sex
            # cell is its own independent sample
            for(rr in 1:n_ru) {
              r_orig = used[rr]
              for(s in 1:n_sexes) {
                iss = ISSArr[r_orig, y, seas, l, s, f]
                wt = WtArr[r_orig, y, seas, l, s, f]
                obs_prop = (obs_slice[rr, , s] + addtocomp) / sum(obs_slice[rr, , s] + addtocomp)
                if(like_type == 0) obs_slice[rr, , s] = round(obs_prop * iss * wt) # multinomial
                if(like_type == 1) obs_slice[rr, , s] = round(obs_prop * iss) # DM (no Wt)
              } # end s loop
            } # end rr loop
          } # end composition type

          obs_counts = if(comp_type == 0) as.vector(obs_slice[1, , 1]) else as.vector(obs_slice)

          clean[[length(clean) + 1]] = obs_counts
          if(return_labels) label_rows[[length(label_rows) + 1]] = make_labels(used, n_ru, comp_type, like_type, y, seas, f, l)

        } # end l loop
      } # end seas loop
    } # end f loop
  } # end y loop

  if(length(clean) == 0) return(NULL)

  vec = unlist(clean)
  if(!return_labels) return(vec)
  return(list(vec = vec, labels = do.call(rbind, label_rows)))

} # end function


#' Evaluate CAAL likelihoods from the OSA observation vector
#'
#' Reads the vector built by \code{\link{pack_caal_osa}} in the same order and evaluates
#' each length bin's age composition with \code{\link{Get_Comp_Likelihoods_OSA}}, so the
#' observations stay in the model as \code{RTMB::oneStepPredict} needs.
#'
#' @param nLL_arr Negative log-likelihood
#'   \code{[n_regions x n_yrs x n_seas x n_lens x n_sexes x n_fleets]}, filled here.
#' @param tracked Observation vector from \code{\link{pack_caal_osa}}.
#' @param ExpArrFn Function of \code{(y, seas, l, f)} returning the expected numbers at
#'   length and age for that group \code{[n_regions x n_ages x n_sexes]}.
#' @param UseArr Whether each observation is used
#'   \code{[n_regions x n_yrs x n_seas x n_lens x n_fleets]}.
#' @param TypeMat Composition structure \code{[n_yrs x n_fleets]}.
#' @param LikeTypeVec Likelihood type by fleet.
#' @param ISSArr Input sample sizes
#'   \code{[n_regions x n_yrs x n_seas x n_lens x n_sexes x n_fleets]}.
#' @param lnThetaArr Log overdispersion \code{[n_regions x n_sexes x n_fleets]}.
#' @param lnThetaAggVec Log overdispersion for aggregated compositions, by fleet.
#' @param n_regions,n_yrs,n_seas,n_lens,n_fleets,n_sexes Model dimensions.
#' @param n_model_bins Number of model age bins.
#' @param n_obs_bins Number of observed age bins.
#' @param AgeingErrorFn Function of \code{(y, f)} returning the ageing error matrix for
#'   that year and fleet.
#' @param addtocomp Small constant added to the proportions before normalizing.
#' @param BinsArr Observed age bins each fleet is fit over, as 0 or 1
#'   \code{[n_obs_bins x n_fleets]} (default = \code{NULL}, all bins). Must be the same as
#'   given to \code{\link{pack_caal_osa}}.
#'
#' @return Updated \code{nLL_arr}.
#'
#' @keywords internal
#' @import RTMB
eval_caal_osa = function(nLL_arr, tracked, ExpArrFn,
                         UseArr, TypeMat, LikeTypeVec,
                         ISSArr, lnThetaArr, lnThetaAggVec,
                         n_regions, n_yrs, n_seas, n_lens, n_fleets, n_sexes,
                         n_model_bins, n_obs_bins,
                         AgeingErrorFn, addtocomp, BinsArr = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  if(is.null(tracked)) return(nLL_arr)

  # Must match pack_caal_osa exactly, or the pointer k walks out of step
  bins_of = function(f) {
    if(is.null(BinsArr)) return(seq_len(n_obs_bins))
    if(nrow(BinsArr) != n_obs_bins) {
      stop("bin selection array has ", nrow(BinsArr), " rows but the observations have ", n_obs_bins,
           " bins. The *_bins argument must be indexed on the observed bins of the data source it restricts.")
    }
    return(which(BinsArr[,f] == 1))
  }

  d = dim(nLL_arr)
  nLL_arr = RTMB::AD(as.vector(nLL_arr) * 0)
  dim(nLL_arr) = d

  # loop in the order the observations were packed
  k = 1
  for(y in 1:n_yrs) {
    for(f in 1:n_fleets) {
      if(!LikeTypeVec[f] %in% c(0,1)) next
      for(seas in 1:n_seas) {
        for(l in 1:n_lens) {

          use_vec = UseArr[, y, seas, l, f]
          if(sum(use_vec) < 1) next

          comp_type = TypeMat[y, f]
          like_type = LikeTypeVec[f]
          n_ru = sum(use_vec == 1)

          fit_bins = bins_of(f)
          n_bins = length(fit_bins)

          slice_length = if(comp_type == 0) n_bins else n_ru * n_bins * n_sexes
          active_obs_slice = tracked[seq.int(from = k, length.out = slice_length)]

          nLL_arr[, y, seas, l, , f] = Get_Comp_Likelihoods_OSA(
            Exp = ExpArrFn(y, seas, l, f),
            Obs = active_obs_slice,
            ISS = array(ISSArr[, y, seas, l, , f], dim = c(n_regions, n_sexes)),
            ln_theta = lnThetaArr[, , f],
            ln_theta_agg = lnThetaAggVec[f],
            Comp_Type = comp_type,
            Likelihood_Type = like_type,
            n_regions = n_regions,
            n_model_bins = n_model_bins,
            n_obs_bins = n_obs_bins,
            n_sexes = n_sexes,
            age_or_len = 0,
            AgeingError = if(is.null(AgeingErrorFn)) NA else AgeingErrorFn(y, f),
            use = use_vec,
            addtocomp = addtocomp,
            comp_bins = if(n_bins < n_obs_bins) fit_bins else NULL
          )

          k = k + slice_length

        } # end l loop
      } # end seas loop
    } # end f loop
  } # end y loop

  return(nLL_arr)

} # end function


# Population Summing Helpers ------------------------------------------------

#' Sum a conditional age-at-length array across populations
#'
#' Sums the population dimension, which the likelihood does not use, for one year, season
#' and fleet. With \code{caal_len_bin_map}, each age-at-length row then sums the model
#' length bins it covers.
#'
#' @param arr Array \code{[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes
#'   x n_fleets]}.
#' @param y,seas,f Year, season and fleet to extract.
#' @param n_pop,n_regions,n_lens,n_ages,n_sexes Model dimensions.
#' @param caal_len_bin_map Model length bins each age-at-length row covers, as 0 or 1
#'   \code{[n_lens x n_caal_lens]} (default = \code{NULL}, one row per model bin).
#'
#' @return Array \code{[n_regions x n_length_rows x n_ages x n_sexes]}.
#'
#' @keywords internal
caal_sum_pop = function(arr, y, seas, f, n_pop, n_regions, n_lens, n_ages, n_sexes, caal_len_bin_map = NULL) {

  "[<-" <- RTMB::ADoverload("[<-")

  extracted = arr[,,y,seas,,,,f, drop = FALSE]
  if(n_pop == 1) {
    dim(extracted) = c(n_regions, n_lens, n_ages, n_sexes)
  } else {
    extracted = apply(extracted, c(2,5,6,7), sum)
  }
  if(is.null(caal_len_bin_map)) return(extracted)

  # each age-at-length row sums the model length bins it covers
  rows = array(0, dim = c(n_regions, ncol(caal_len_bin_map), n_ages, n_sexes))
  for(k in seq_len(ncol(caal_len_bin_map))) {
    for(l in which(caal_len_bin_map[,k] != 0)) {
      rows[,k,,] = rows[,k,,] + extracted[,l,,]
    } # end l loop
  } # end k loop
  return(rows)

} # end function

#' Sum a conditional age-at-length array across populations, for one length row
#'
#' As \code{\link{caal_sum_pop}}, for a single length row.
#'
#' @param arr Array \code{[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes
#'   x n_fleets]}.
#' @param y,seas,l,f Year, season, length row and fleet to extract.
#' @param n_pop,n_regions,n_ages,n_sexes Model dimensions.
#' @param caal_len_bin_map Model length bins each age-at-length row covers, as 0 or 1
#'   \code{[n_lens x n_caal_lens]} (default = \code{NULL}, \code{l} is a model length
#'   bin).
#'
#' @return Array \code{[n_regions x n_ages x n_sexes]}.
#'
#' @keywords internal
caal_sum_pop_len = function(arr, y, seas, l, f, n_pop, n_regions, n_ages, n_sexes, caal_len_bin_map = NULL) {

  # one model length bin, summed over populations
  one_bin = function(bin) {
    extracted = arr[,,y,seas,bin,,,f, drop = FALSE]
    if(n_pop == 1) {
      dim(extracted) = c(n_regions, n_ages, n_sexes)
    } else {
      extracted = apply(extracted, c(2,6,7), sum)
    }
    return(extracted)
  }
  if(is.null(caal_len_bin_map)) return(one_bin(l))

  # an age-at-length row sums the model length bins it covers
  out = 0
  for(bin in which(caal_len_bin_map[,l] != 0)) {
    out = out + one_bin(bin)
  } # end bin loop
  dim(out) = c(n_regions, n_ages, n_sexes)
  return(out)

} # end function
