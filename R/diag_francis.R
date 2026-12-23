# Stage 3 of 3: post fit
#
# Francis data weighting. Iteratively rescales composition sample sizes so the model's fit to them is
# consistent with the variability actually observed.

#' Inverse variance for Francis reweighting
#'
#' Helper function that returns the inverse of the sample variance of \code{x}, with
#' \code{NA} values dropped. Returns \code{1} when there are fewer than two values or the
#' variance is zero or not finite.
#'
#' @param x Numeric vector of standardized residuals.
#'
#' @return Numeric scalar, \code{1 / var(x)} or \code{1} where that is undefined.
#'
#' @keywords internal
safe_inv_var <- function(x) {
  x <- x[!is.na(x)]
  if(length(x) < 2) return(1)
  tmp_var <- stats::var(x)
  if(!is.finite(tmp_var) || tmp_var == 0) return(1)
  return(1 / tmp_var)
} # end function

#' Compute Francis weights for one composition data source
#'
#' Helper function used within \code{\link{do_francis_reweighting}}. Computes one Francis
#' weight per fleet (and per region and sex where the composition type splits them) from
#' the standardized residuals of the mean age or length in each year and season.
#'
#' @param n_regions Number of regions.
#' @param n_sexes Number of sexes.
#' @param n_fleets Number of fleets (fishery or survey).
#' @param n_years Number of years.
#' @param n_seas Number of seasons.
#' @param n_bins Number of age or length bins.
#' @param Use Indicator for whether a composition is used
#'   \code{[n_regions x n_years x n_seas x n_fleets]}.
#' @param ISS Input sample sizes \code{[n_regions x n_years x n_seas x n_sexes x n_fleets]}.
#' @param Pred_array Predicted proportions
#'   \code{[n_regions x n_years x n_seas x n_bins x n_sexes x n_fleets]}.
#' @param Obs_array Observed proportions, dimensioned the same as \code{Pred_array}.
#' @param weights Array of weights to fill (usually all \code{NA}), dimensioned the same as
#'   \code{ISS}.
#' @param bins Vector of age or length bins, used to compute the mean age or length.
#' @param comp_type Integer composition type \code{[n_years x n_fleets]}. Options:
#'   \itemize{
#'     \item \code{"agg"} (\code{0}): Aggregated across regions and sexes
#'     \item \code{"spltRspltS"} (\code{1}): Split by region and sex
#'     \item \code{"spltRjntS"} (\code{2}): Split by region, joint by sex
#'   }
#'
#' @returns List with the filled \code{weights} and a data frame of the observed and
#'   expected means.
#' @keywords internal
get_francis_weights <- function(n_regions,
                                n_sexes,
                                n_fleets,
                                n_years,
                                n_seas,
                                n_bins,
                                Use,
                                ISS,
                                Pred_array,
                                Obs_array,
                                weights,
                                bins,
                                comp_type
) {

  mean_francis <- data.frame()

  for(f in 1:n_fleets) {

    data_indices <- matrix(nrow = 0, ncol = 3)  # storage container for data indices

    for(r in 1:n_regions) {
      for(y in 1:n_years) {
        for(seas in 1:n_seas) {
          if(Use[r, y, seas, f] == 1) {
            data_indices <- rbind(data_indices, c(r, y, seas)) # get data indices by regionn and year
          } # end if
        } # end seas loop
      } # end y loop
    } # end r loop

    if(nrow(data_indices) == 0) next  # skip if no usable data

    # get year ranges with data to loop through
    data_yrs <- sort(unique(data_indices[,2]))

    # Set up reweighting vectors
    exp_bar <- array(NA, dim = c(n_regions, length(data_yrs), n_seas, n_sexes),  dimnames = list(NULL, data_yrs, NULL, NULL))
    obs_bar <- array(NA, dim = c(n_regions, length(data_yrs), n_seas, n_sexes), dimnames = list(NULL, data_yrs, NULL, NULL))
    v_y <- array(NA, dim = c(n_regions, length(data_yrs), n_seas, n_sexes))
    w_denom <- array(NA, dim = c(n_regions, length(data_yrs), n_seas, n_sexes))

    for(y in data_yrs) {

      for(seas in 1:n_seas) {

        # Extract out temporary variables
        tmp_iss_obs <- ISS[,y,seas,,f, drop = FALSE] # temporary ISS
        tmp_exp <- Pred_array[,y,seas,,,f, drop = FALSE] # temporary expected values
        tmp_obs <- Obs_array[,y,seas,,,f, drop = FALSE] # temporary observed values
        yr_alt_idx <- which(data_yrs == y) # get indexing to start from 1
        use_regions <- data_indices[which(data_indices[,2] == y & data_indices[,3] == seas),1] # get regions with data

        # If compositions are aggregated across regions and sexes
        if(comp_type[y,f] == 0) {
          exp_bar[1,yr_alt_idx,seas,1] <- sum(bins * as.vector(tmp_exp[1,1,1,,1,1])) # get mean pred comps
          obs_bar[1,yr_alt_idx,seas,1] <- sum(bins * as.vector(tmp_obs[1,1,1,,1,1])) # get mean obs comps
          v_y[1,yr_alt_idx,seas,1] <- sum(bins^2 * tmp_exp[1,1,1,,1,1]) - exp_bar[1,yr_alt_idx,seas,1]^2 # get variance
          w_denom[1,yr_alt_idx,seas,1] <- (obs_bar[1,yr_alt_idx,seas,1] - exp_bar[1,yr_alt_idx,seas,1]) / sqrt(v_y[1,yr_alt_idx,seas,1] / tmp_iss_obs[1,1,1,1,1]) # get weights
        } # end if aggregated

        # If compositions are split by region and sex
        if(comp_type[y,f] == 1) {
          for(r in use_regions) {
            for(s in 1:n_sexes) {
              exp_bar[r,yr_alt_idx,seas,s] <- sum(bins * as.vector(tmp_exp[r,1,1,,s,1])) # get mean pred comps
              obs_bar[r,yr_alt_idx,seas,s] <- sum(bins * as.vector(tmp_obs[r,1,1,,s,1])) # get mean obs comps
              v_y[r,yr_alt_idx,seas,s] <- sum(bins^2 * tmp_exp[r,1,1,,s,1]) - exp_bar[r,yr_alt_idx,seas,s]^2 # get variance
              w_denom[r,yr_alt_idx,seas,s] <- (obs_bar[r,yr_alt_idx,seas,s] - exp_bar[r,yr_alt_idx,seas,s]) / sqrt(v_y[r,yr_alt_idx,seas,s] / tmp_iss_obs[r,1,1,s,1]) # get weights
            } # end s loop
          } # end r loop
        } # end if split by region and sex

        # If compositions are split by region, but joint by sex
        if(comp_type[y,f] == 2) {
          for(r in use_regions) {
            mat_exp <- matrix(tmp_exp[r,1,1,,,1], nrow = n_bins)
            mat_obs <- matrix(tmp_obs[r,1,1,,,1], nrow = n_bins)
            exp_bar[r,yr_alt_idx,seas,1] <- sum(bins * rowSums(mat_exp)) # input mean pred comps
            obs_bar[r,yr_alt_idx,seas,1] <- sum(bins * rowSums(mat_obs)) # input mean obs comps
            v_y[r,yr_alt_idx,seas,1] <- sum(bins^2 * rowSums(mat_exp)) - exp_bar[r,yr_alt_idx,seas,1]^2  # variance
            w_denom[r,yr_alt_idx,seas,1] <- (obs_bar[r,yr_alt_idx,seas,1] - exp_bar[r,yr_alt_idx,seas,1]) / sqrt(v_y[r,yr_alt_idx,seas,1] / tmp_iss_obs[r,1,1,1,1]) # get weights
          } # end r loop
        } # end if split by region, joint by sex

      } # end seas loop
    } # end y loop

    # get unique composition types
    unique_comp_type <- unique(comp_type[,f])

    for(j in seq_along(unique_comp_type)) {

      # get year pointer index to subset w_denom and calculate weights separately for each composition type
      year_pointer <- which(comp_type[data_yrs,f] == unique_comp_type[j])

      for(seas in 1:n_seas) {
        # if aggregated or joint by region and sex
        if(unique_comp_type[j] == 0) weights[1,data_yrs,seas,1,f] <- safe_inv_var(w_denom[1,year_pointer,seas,1])

        # if split by sex and region
        if(unique_comp_type[j] == 1) {
          for(r in 1:n_regions) {
            for(s in 1:n_sexes) {
              weights[r,data_yrs,seas,s,f] <- safe_inv_var(w_denom[r,year_pointer,seas,s])
            } # end s loop
          } # end r loop
        }

        # if split by region, joint by sex
        if(unique_comp_type[j] == 2) {
          for(r in 1:n_regions) {
            weights[r,data_yrs,seas,1,f] <- safe_inv_var(w_denom[r,year_pointer,seas,1])
          } # end r loop
        }
      } # end seas loop

    } # end j loop

    # Summarize observed and expected means
    tmp_means <- reshape2::melt(obs_bar) %>%
      dplyr::rename(Region = Var1, Comp_Year = Var2, Comp_Seas = Var3, Sex = Var4, obs = value) %>%
      dplyr::left_join(reshape2::melt(exp_bar) %>%
                         dplyr::rename(Region = Var1, Comp_Year = Var2, Comp_Seas = Var3, Sex = Var4, pred = value),
                       by = c("Region", "Comp_Year", "Comp_Seas", "Sex")) %>%
      dplyr::mutate(Fleet = f)

    mean_francis <- rbind(mean_francis, tmp_means)

  } # end f loop

  return(list(weights = weights, mean_francis = mean_francis))

} # end function

#' Get Francis weights
#'
#' Computes Francis weights for the fishery and survey age and length compositions (pooled
#' and population-specific, including discards), and for conditional age-at-length
#' compositions when \code{data$do_caal = 1}. Used inside \code{\link{run_francis}}, or can
#' be called by users within their own reweighting loop (see example).
#'
#' @param data Data list from the fitted model, with the observed compositions, \code{Use*}
#'   indicators, input sample sizes, weights and composition types.
#' @param rep Report list from the fitted model (e.g.,
#'   \code{obj$report(obj$env$last.par.best)}), with the predicted compositions.
#' @param age_labels Vector of age bins, used to compute mean ages. Its length should match
#'   the age dimension of \code{data$ObsFishAgeComps}.
#' @param len_labels Vector of length bins, used to compute mean lengths.
#' @param year_labels Vector of model years.
#'
#' @return A named list containing:
#'   \describe{
#'     \item{\code{new_fish_age_wts}, \code{new_fish_len_wts},
#'       \code{new_fish_age_discard_wts}, \code{new_fish_len_discard_wts},
#'       \code{new_srv_age_wts}, \code{new_srv_len_wts}}{Francis weights for the pooled
#'       compositions, dimensioned the same as the matching \code{Wt_*} arrays in
#'       \code{data}.}
#'     \item{\code{new_fish_age_pop_wts}, \code{new_fish_len_pop_wts},
#'       \code{new_fish_age_discard_pop_wts}, \code{new_fish_len_discard_pop_wts},
#'       \code{new_srv_age_pop_wts}, \code{new_srv_len_pop_wts}}{Francis weights for the
#'       population-specific compositions, dimensioned the same as the matching
#'       \code{Wt_*_pop} arrays. These are \code{NA} when that data source is not used.}
#'     \item{\code{new_fish_caal_wts}, \code{new_srv_caal_wts}}{Francis weights for the
#'       conditional age-at-length compositions, returned unchanged from \code{data} when
#'       \code{do_caal} is off.}
#'     \item{\code{mean_francis}}{Data frame of observed and expected mean ages and lengths,
#'       with columns \code{Region}, \code{Comp_Year}, \code{Comp_Seas}, \code{Sex},
#'       \code{obs}, \code{pred}, \code{Fleet}, \code{Type} and \code{Pop} (\code{NA} for
#'       pooled compositions).}
#'     \item{\code{mean_francis_caal}}{Data frame of observed and expected mean ages for each
#'       length bin of the conditional age-at-length compositions.}
#'   }
#'
#' @export do_francis_reweighting
#' @family Francis Reweighting
#'
#' @examples
#' \dontrun{
#' for(j in 1:5) {
#'   if(j == 1) {
#'     data$Wt_FishAgeComps[] <- 1; data$Wt_FishLenComps[] <- 1
#'     data$Wt_SrvAgeComps[]  <- 1; data$Wt_SrvLenComps[]  <- 1
#'     data$Wt_FishAgeComps_pop[] <- 0; data$Wt_FishLenComps_pop[] <- 0
#'     data$Wt_SrvAgeComps_pop[]  <- 0; data$Wt_SrvLenComps_pop[]  <- 0
#'   } else {
#'     data$Wt_FishAgeComps[] <- wts$new_fish_age_wts
#'     data$Wt_FishLenComps[] <- wts$new_fish_len_wts
#'     data$Wt_SrvAgeComps[]  <- wts$new_srv_age_wts
#'     data$Wt_SrvLenComps[]  <- wts$new_srv_len_wts
#'     if(any(data$UseFishAgeComps_pop == 1)) data$Wt_FishAgeComps_pop[] <- wts$new_fish_age_pop_wts
#'     if(any(data$UseFishLenComps_pop == 1)) data$Wt_FishLenComps_pop[] <- wts$new_fish_len_pop_wts
#'     if(any(data$UseSrvAgeComps_pop  == 1)) data$Wt_SrvAgeComps_pop[]  <- wts$new_srv_age_pop_wts
#'     if(any(data$UseSrvLenComps_pop  == 1)) data$Wt_SrvLenComps_pop[]  <- wts$new_srv_len_pop_wts
#'   }
#'   obj <- fit_model(data, parameters, mapping, random = NULL,
#'                    newton_loops = 3, silent = TRUE)
#'   rep <- obj$report(obj$env$last.par.best)
#'   wts <- do_francis_reweighting(data = data, rep = rep, age_labels = 2:31,
#'                                 len_labels = seq(41, 99, 2), year_labels = 1960:2024)
#' }
#' }
do_francis_reweighting <- function(data,
                                   rep,
                                   age_labels,
                                   len_labels,
                                   year_labels
) {

  # Get indexing
  n_regions <- data$n_regions
  n_fish_fleets <- data$n_fish_fleets
  n_srv_fleets <- data$n_srv_fleets
  n_sexes <- data$n_sexes
  n_ages <- dim(data$ObsFishAgeComps)[4]
  n_lens <- dim(data$ObsFishLenComps)[4]
  n_years <- length(year_labels)
  n_seas <- data$n_seas

  # Get composition proportions
  comp_prop <- get_comp_prop(data = data,
                             rep = rep,
                             age_labels = age_labels,
                             len_labels = len_labels,
                             year_labels = year_labels)

  # Fishery Ages ------------------------------------------------------------

  # Extract variables
  tmp_Use <- data$UseFishAgeComps
  tmp_ISS <- data$ISS_FishAgeComps
  tmp_Pred <- comp_prop$Pred_FishAge_mat
  tmp_Obs <- comp_prop$Obs_FishAge_mat
  tmp_comp_type <- data$FishAgeComps_Type

  new_fish_age_wts <- data$Wt_FishAgeComps # matrix to store new weights
  new_fish_age_wts[] <- NA

  # Get francis weights here
  fish_age_info <- get_francis_weights(
    n_regions = n_regions,
    n_sexes = n_sexes,
    n_fleets = n_fish_fleets,
    n_years = n_years,
    n_seas = n_seas,
    n_bins = n_ages,
    Use = tmp_Use,
    ISS = tmp_ISS,
    Pred_array = tmp_Pred,
    Obs_array = tmp_Obs,
    weights = new_fish_age_wts,
    bins = age_labels,
    comp_type = tmp_comp_type
  )

  new_fish_age_wts[] <- fish_age_info$weights

  # Fishery Ages Discards ------------------------------------------------------------

  # Extract variables
  tmp_Use <- data$UseFishAgeComps_discard
  tmp_ISS <- data$ISS_FishAgeComps_discard
  tmp_Pred <- comp_prop$Pred_FishAge_discard_mat
  tmp_Obs <- comp_prop$Obs_FishAge_discard_mat
  tmp_comp_type <- data$FishAgeComps_discard_Type

  new_fish_age_discard_wts <- data$Wt_FishAgeComps_discard # matrix to store new weights
  new_fish_age_discard_wts[] <- NA

  # Get francis weights here
  fish_age_discard_info <- get_francis_weights(
    n_regions = n_regions,
    n_sexes = n_sexes,
    n_fleets = n_fish_fleets,
    n_years = n_years,
    n_seas = n_seas,
    n_bins = n_ages,
    Use = tmp_Use,
    ISS = tmp_ISS,
    Pred_array = tmp_Pred,
    Obs_array = tmp_Obs,
    weights = new_fish_age_discard_wts,
    bins = age_labels,
    comp_type = tmp_comp_type
  )

  new_fish_age_discard_wts[] <- fish_age_discard_info$weights

  # Fishery Lengths ------------------------------------------------------------

  # Extract variables
  tmp_Use <- data$UseFishLenComps
  tmp_ISS <- data$ISS_FishLenComps
  tmp_Pred <- comp_prop$Pred_FishLen_mat
  tmp_Obs <- comp_prop$Obs_FishLen_mat
  tmp_comp_type <- data$FishLenComps_Type

  new_fish_len_wts <- data$Wt_FishLenComps # matrix to store new weights
  new_fish_len_wts[] <- NA

  # Get francis weights here
  fish_len_info <- get_francis_weights(
    n_regions = n_regions,
    n_sexes = n_sexes,
    n_fleets = n_fish_fleets,
    n_years = n_years,
    n_seas = n_seas,
    n_bins = n_lens,
    Use = tmp_Use,
    ISS = tmp_ISS,
    Pred_array = tmp_Pred,
    Obs_array = tmp_Obs,
    weights = new_fish_len_wts,
    bins = len_labels,
    comp_type = tmp_comp_type
  )

  new_fish_len_wts[] <- fish_len_info$weights

  # Fishery Lengths Discards ------------------------------------------------------------

  # Extract variables
  tmp_Use <- data$UseFishLenComps_discard
  tmp_ISS <- data$ISS_FishLenComps_discard
  tmp_Pred <- comp_prop$Pred_FishLen_discard_mat
  tmp_Obs <- comp_prop$Obs_FishLen_discard_mat
  tmp_comp_type <- data$FishLenComps_discard_Type

  new_fish_len_discard_wts <- data$Wt_FishLenComps_discard # matrix to store new weights
  new_fish_len_discard_wts[] <- NA

  # Get francis weights here
  fish_len_discard_info <- get_francis_weights(
    n_regions = n_regions,
    n_sexes = n_sexes,
    n_fleets = n_fish_fleets,
    n_years = n_years,
    n_seas = n_seas,
    n_bins = n_lens,
    Use = tmp_Use,
    ISS = tmp_ISS,
    Pred_array = tmp_Pred,
    Obs_array = tmp_Obs,
    weights = new_fish_len_discard_wts,
    bins = len_labels,
    comp_type = tmp_comp_type
  )

  new_fish_len_discard_wts[] <- fish_len_discard_info$weights


  # Survey Ages ------------------------------------------------------------

  # Extract variables
  tmp_Use <- data$UseSrvAgeComps
  tmp_ISS <- data$ISS_SrvAgeComps
  tmp_Pred <- comp_prop$Pred_SrvAge_mat
  tmp_Obs <- comp_prop$Obs_SrvAge_mat
  tmp_comp_type <- data$SrvAgeComps_Type

  new_srv_age_wts <- data$Wt_SrvAgeComps # matrix to store new weights
  new_srv_age_wts[] <- NA

  # Get francis weights here
  srv_age_info <- get_francis_weights(
    n_regions = n_regions,
    n_sexes = n_sexes,
    n_fleets = n_srv_fleets,
    n_years = n_years,
    n_seas = n_seas,
    n_bins = n_ages,
    Use = tmp_Use,
    ISS = tmp_ISS,
    Pred_array = tmp_Pred,
    Obs_array = tmp_Obs,
    weights = new_srv_age_wts,
    bins = age_labels,
    comp_type = tmp_comp_type
  )

  new_srv_age_wts[] <- srv_age_info$weights

  # Survey Lengths ------------------------------------------------------------

  # Extract variables
  tmp_Use <- data$UseSrvLenComps
  tmp_ISS <- data$ISS_SrvLenComps
  tmp_Pred <- comp_prop$Pred_SrvLen_mat
  tmp_Obs <- comp_prop$Obs_SrvLen_mat
  tmp_comp_type <- data$SrvLenComps_Type

  new_srv_len_wts <- data$Wt_SrvLenComps # matrix to store new weights
  new_srv_len_wts[] <- NA

  # Get francis weights here
  srv_len_info <- get_francis_weights(
    n_regions = n_regions,
    n_sexes = n_sexes,
    n_fleets = n_srv_fleets,
    n_years = n_years,
    n_seas = n_seas,
    n_bins = n_lens,
    Use = tmp_Use,
    ISS = tmp_ISS,
    Pred_array = tmp_Pred,
    Obs_array = tmp_Obs,
    weights = new_srv_len_wts,
    bins = len_labels,
    comp_type = tmp_comp_type
  )

  new_srv_len_wts[] <- srv_len_info$weights

  # Conditional Age-at-Length -------------------------------------------------
  # each (year, season, length bin) row is one age composition, so a fleet's samples are the rows
  # rather than the years, and the pooled residual gives one weight per fleet
  new_fish_caal_wts <- data$Wt_Fish_caal
  new_srv_caal_wts <- data$Wt_Srv_caal
  mean_francis_caal <- data.frame()

  if(!is.null(data$do_caal) && data$do_caal == 1) {

    caal_prop <- get_caal_prop(data, rep)

    if(!is.null(caal_prop$Pred_Fish_caal)) {
      new_fish_caal_wts[] <- NA
      fish_caal_info <- get_francis_weights_caal(
        n_regions = n_regions,
        n_sexes = n_sexes,
        n_fleets = n_fish_fleets,
        n_years = n_years,
        n_seas = n_seas,
        n_lens = dim(data$UseFish_caal)[4],
        Use = data$UseFish_caal,
        ISS = data$ISS_Fish_caal,
        Pred_array = caal_prop$Pred_Fish_caal,
        Obs_array = caal_prop$Obs_Fish_caal,
        weights = new_fish_caal_wts,
        bins = seq_len(dim(caal_prop$Pred_Fish_caal)[5]),
        comp_type = data$Fish_caal_Type
      )
      new_fish_caal_wts[] <- fish_caal_info$weights
      if(nrow(fish_caal_info$mean_francis) > 0) mean_francis_caal <- rbind(mean_francis_caal, cbind(fish_caal_info$mean_francis, type = "Fishery CAAL"))
    }

    if(!is.null(caal_prop$Pred_Srv_caal)) {
      new_srv_caal_wts[] <- NA
      srv_caal_info <- get_francis_weights_caal(
        n_regions = n_regions,
        n_sexes = n_sexes,
        n_fleets = n_srv_fleets,
        n_years = n_years,
        n_seas = n_seas,
        n_lens = dim(data$UseSrv_caal)[4],
        Use = data$UseSrv_caal,
        ISS = data$ISS_Srv_caal,
        Pred_array = caal_prop$Pred_Srv_caal,
        Obs_array = caal_prop$Obs_Srv_caal,
        weights = new_srv_caal_wts,
        bins = seq_len(dim(caal_prop$Pred_Srv_caal)[5]),
        comp_type = data$Srv_caal_Type
      )
      new_srv_caal_wts[] <- srv_caal_info$weights
      if(nrow(srv_caal_info$mean_francis) > 0) mean_francis_caal <- rbind(mean_francis_caal, cbind(srv_caal_info$mean_francis, type = "Survey CAAL"))
    }
  }



  # Population-specific comps ---------------------------------------------
  n_pop <- data$n_pop
  pop_dim_fish <- dim(data$Wt_FishAgeComps_pop)[-1]  # [n_regions, n_years, n_seas, n_sexes, n_fish_fleets]
  pop_dim_srv  <- dim(data$Wt_SrvAgeComps_pop)[-1]   # [n_regions, n_years, n_seas, n_sexes, n_srv_fleets]

  ### Fishery Ages (Pop) ------------------------------------------------------
  new_fish_age_pop_wts <- data$Wt_FishAgeComps_pop
  new_fish_age_pop_wts[] <- NA
  mean_francis_fish_age_pop <- data.frame()
  if(any(data$UseFishAgeComps_pop == 1)) {
    for(p in 1:n_pop) {
      tmp_info <- get_francis_weights(
        n_regions = n_regions,
        n_sexes = n_sexes,
        n_fleets = n_fish_fleets,
        n_years = n_years,
        n_seas = n_seas,
        Use      = array(data$UseFishAgeComps_pop[p,,,,],     dim = dim(data$UseFishAgeComps_pop)[-1]),
        ISS      = array(data$ISS_FishAgeComps_pop[p,,,,,],   dim = dim(data$ISS_FishAgeComps_pop)[-1]),
        Pred_array = array(comp_prop$Pred_FishAge_pop_mat[p,,,,,,], dim = dim(comp_prop$Pred_FishAge_pop_mat)[-1]),
        Obs_array  = array(comp_prop$Obs_FishAge_pop_mat[p,,,,,,],  dim = dim(comp_prop$Obs_FishAge_pop_mat)[-1]),
        weights    = array(new_fish_age_pop_wts[p,,,,,],      dim = pop_dim_fish),
        n_bins       = n_ages,
        bins = age_labels,
        comp_type  = data$FishAgeComps_pop_Type
      )
      new_fish_age_pop_wts[p,,,,,] <- tmp_info$weights
      mean_francis_fish_age_pop <- rbind(mean_francis_fish_age_pop, tmp_info$mean_francis %>% dplyr::mutate(Pop = p))
    } # end p loop
  }


  ### Fishery Lengths (Pop) ---------------------------------------------------
  new_fish_len_pop_wts <- data$Wt_FishLenComps_pop
  new_fish_len_pop_wts[] <- NA
  mean_francis_fish_len_pop <- data.frame()
  if(any(data$UseFishLenComps_pop == 1)) {
    for(p in 1:n_pop) {
      tmp_info <- get_francis_weights(
        n_regions = n_regions,
        n_sexes = n_sexes,
        n_fleets = n_fish_fleets,
        n_years = n_years,
        n_seas = n_seas,
        Use      = array(data$UseFishLenComps_pop[p,,,,],     dim = dim(data$UseFishLenComps_pop)[-1]),
        ISS      = array(data$ISS_FishLenComps_pop[p,,,,,],   dim = dim(data$ISS_FishLenComps_pop)[-1]),
        Pred_array = array(comp_prop$Pred_FishLen_pop_mat[p,,,,,,], dim = dim(comp_prop$Pred_FishLen_pop_mat)[-1]),
        Obs_array  = array(comp_prop$Obs_FishLen_pop_mat[p,,,,,,],  dim = dim(comp_prop$Obs_FishLen_pop_mat)[-1]),
        weights    = array(new_fish_len_pop_wts[p,,,,,],      dim = pop_dim_fish),
        n_bins       = n_lens,
        bins = len_labels,
        comp_type  = data$FishLenComps_pop_Type
      )
      new_fish_len_pop_wts[p,,,,,] <- tmp_info$weights
      mean_francis_fish_len_pop <- rbind(mean_francis_fish_len_pop, tmp_info$mean_francis %>% dplyr::mutate(Pop = p))
    } # end p loop
  }

  ### Fishery Age Discards (Pop) ------------------------------------------------------
  new_fish_age_discard_pop_wts <- data$Wt_FishAgeComps_discard_pop
  new_fish_age_discard_pop_wts[] <- NA
  mean_francis_fish_age_discard_pop <- data.frame()
  if(any(data$UseFishAgeComps_discard_pop == 1)) {
    for(p in 1:n_pop) {
      tmp_info <- get_francis_weights(
        n_regions = n_regions,
        n_sexes = n_sexes,
        n_fleets = n_fish_fleets,
        n_years = n_years,
        n_seas = n_seas,
        Use      = array(data$UseFishAgeComps_discard_pop[p,,,,],     dim = dim(data$UseFishAgeComps_discard_pop)[-1]),
        ISS      = array(data$ISS_FishAgeComps_discard_pop[p,,,,,],   dim = dim(data$ISS_FishAgeComps_discard_pop)[-1]),
        Pred_array = array(comp_prop$Pred_FishAge_discard_pop_mat[p,,,,,,], dim = dim(comp_prop$Pred_FishAge_discard_pop_mat)[-1]),
        Obs_array  = array(comp_prop$Obs_FishAge_discard_pop_mat[p,,,,,,],  dim = dim(comp_prop$Obs_FishAge_discard_pop_mat)[-1]),
        weights    = array(new_fish_age_discard_pop_wts[p,,,,,],      dim = pop_dim_fish),
        n_bins       = n_ages,
        bins = age_labels,
        comp_type  = data$FishAgeComps_discard_pop_Type
      )
      new_fish_age_discard_pop_wts[p,,,,,] <- tmp_info$weights
      mean_francis_fish_age_discard_pop <- rbind(mean_francis_fish_age_discard_pop, tmp_info$mean_francis %>% dplyr::mutate(Pop = p))
    } # end p loop
  }

  ### Fishery Length Discards (Pop) ---------------------------------------------------
  new_fish_len_discard_pop_wts <- data$Wt_FishLenComps_discard_pop
  new_fish_len_discard_pop_wts[] <- NA
  mean_francis_fish_len_discard_pop <- data.frame()
  if(any(data$UseFishLenComps_discard_pop == 1)) {
    for(p in 1:n_pop) {
      tmp_info <- get_francis_weights(
        n_regions = n_regions,
        n_sexes = n_sexes,
        n_fleets = n_fish_fleets,
        n_years = n_years,
        n_seas = n_seas,
        Use      = array(data$UseFishLenComps_discard_pop[p,,,,],     dim = dim(data$UseFishLenComps_discard_pop)[-1]),
        ISS      = array(data$ISS_FishLenComps_discard_pop[p,,,,,],   dim = dim(data$ISS_FishLenComps_discard_pop)[-1]),
        Pred_array = array(comp_prop$Pred_FishLen_discard_pop_mat[p,,,,,,], dim = dim(comp_prop$Pred_FishLen_discard_pop_mat)[-1]),
        Obs_array  = array(comp_prop$Obs_FishLen_discard_pop_mat[p,,,,,,],  dim = dim(comp_prop$Obs_FishLen_discard_pop_mat)[-1]),
        weights    = array(new_fish_len_discard_pop_wts[p,,,,,],      dim = pop_dim_fish),
        n_bins       = n_lens,
        bins = len_labels,
        comp_type  = data$FishLenComps_discard_pop_Type
      )
      new_fish_len_discard_pop_wts[p,,,,,] <- tmp_info$weights
      mean_francis_fish_len_discard_pop <- rbind(mean_francis_fish_len_discard_pop, tmp_info$mean_francis %>% dplyr::mutate(Pop = p))
    } # end p loop
  }

  ### Survey Ages (Pop) -------------------------------------------------------
  new_srv_age_pop_wts <- data$Wt_SrvAgeComps_pop
  new_srv_age_pop_wts[] <- NA
  mean_francis_srv_age_pop <- data.frame()
  if(any(data$UseSrvAgeComps_pop == 1)) {
    for(p in 1:n_pop) {
      tmp_info <- get_francis_weights(
        n_regions = n_regions,
        n_sexes = n_sexes,
        n_fleets = n_srv_fleets,
        n_years = n_years,
        n_seas = n_seas,
        Use      = array(data$UseSrvAgeComps_pop[p,,,,],     dim = dim(data$UseSrvAgeComps_pop)[-1]),
        ISS      = array(data$ISS_SrvAgeComps_pop[p,,,,,],   dim = dim(data$ISS_SrvAgeComps_pop)[-1]),
        Pred_array = array(comp_prop$Pred_SrvAge_pop_mat[p,,,,,,], dim = dim(comp_prop$Pred_SrvAge_pop_mat)[-1]),
        Obs_array  = array(comp_prop$Obs_SrvAge_pop_mat[p,,,,,,],  dim = dim(comp_prop$Obs_SrvAge_pop_mat)[-1]),
        weights    = array(new_srv_age_pop_wts[p,,,,,],      dim = pop_dim_srv),
        n_bins       = n_ages,
        bins = age_labels,
        comp_type  = data$SrvAgeComps_pop_Type
      )
      new_srv_age_pop_wts[p,,,,,] <- tmp_info$weights
      mean_francis_srv_age_pop <- rbind(mean_francis_srv_age_pop, tmp_info$mean_francis %>% dplyr::mutate(Pop = p))
    } # end p loop
  }


  ### Survey Lengths (Pop) ----------------------------------------------------
  new_srv_len_pop_wts <- data$Wt_SrvLenComps_pop
  new_srv_len_pop_wts[] <- NA
  mean_francis_srv_len_pop <- data.frame()
  if(any(data$UseSrvLenComps_pop == 1)) {
    for(p in 1:n_pop) {
      tmp_info <- get_francis_weights(
        n_regions = n_regions,
        n_sexes = n_sexes,
        n_fleets = n_srv_fleets,
        n_years = n_years,
        n_seas = n_seas,
        Use      = array(data$UseSrvLenComps_pop[p,,,,],     dim = dim(data$UseSrvLenComps_pop)[-1]),
        ISS      = array(data$ISS_SrvLenComps_pop[p,,,,,],   dim = dim(data$ISS_SrvLenComps_pop)[-1]),
        Pred_array = array(comp_prop$Pred_SrvLen_pop_mat[p,,,,,,], dim = dim(comp_prop$Pred_SrvLen_pop_mat)[-1]),
        Obs_array  = array(comp_prop$Obs_SrvLen_pop_mat[p,,,,,,],  dim = dim(comp_prop$Obs_SrvLen_pop_mat)[-1]),
        weights    = array(new_srv_len_pop_wts[p,,,,,],      dim = pop_dim_srv),
        n_bins       = n_lens,
        bins = len_labels,
        comp_type  = data$SrvLenComps_pop_Type
      )
      new_srv_len_pop_wts[p,,,,,] <- tmp_info$weights
      mean_francis_srv_len_pop <- rbind(mean_francis_srv_len_pop, tmp_info$mean_francis %>% dplyr::mutate(Pop = p))
    } # end p loop
  }

  # Get francis mean fits
  mean_francis <- rbind(
    fish_age_info$mean_francis %>% dplyr::mutate(Type = "Fishery Ages", Pop = NA),
    fish_age_discard_info$mean_francis %>% dplyr::mutate(Type = "Fishery Discard Ages", Pop = NA),
    srv_age_info$mean_francis  %>% dplyr::mutate(Type = "Survey Ages", Pop = NA),
    fish_len_info$mean_francis %>% dplyr::mutate(Type = "Fishery Lengths", Pop = NA),
    fish_len_discard_info$mean_francis %>% dplyr::mutate(Type = "Fishery Discard Lengths", Pop = NA),
    srv_len_info$mean_francis  %>% dplyr::mutate(Type = "Survey Lengths", Pop = NA),
    mean_francis_fish_age_pop  %>% dplyr::mutate(Type = "Pop Fishery Ages"),
    mean_francis_fish_len_pop  %>% dplyr::mutate(Type = "Pop Fishery Lengths"),
    mean_francis_fish_age_discard_pop  %>% dplyr::mutate(Type = "Pop Fishery Discard Ages"),
    mean_francis_fish_len_discard_pop  %>% dplyr::mutate(Type = "Pop Fishery Discard Lengths"),
    mean_francis_srv_age_pop   %>% dplyr::mutate(Type = "Pop Survey Ages"),
    mean_francis_srv_len_pop   %>% dplyr::mutate(Type = "Pop Survey Lengths")
  )

  return(list(new_fish_age_wts     = new_fish_age_wts,
              new_fish_caal_wts    = new_fish_caal_wts,
              new_srv_caal_wts     = new_srv_caal_wts,
              mean_francis_caal    = mean_francis_caal,
              new_fish_len_wts     = new_fish_len_wts,
              new_fish_age_discard_wts     = new_fish_age_discard_wts,
              new_fish_len_discard_wts     = new_fish_len_discard_wts,
              new_srv_age_wts      = new_srv_age_wts,
              new_srv_len_wts      = new_srv_len_wts,
              new_fish_age_pop_wts = new_fish_age_pop_wts,
              new_fish_len_pop_wts = new_fish_len_pop_wts,
              new_fish_age_discard_pop_wts = new_fish_age_discard_pop_wts,
              new_fish_len_discard_pop_wts = new_fish_len_discard_pop_wts,
              new_srv_age_pop_wts  = new_srv_age_pop_wts,
              new_srv_len_pop_wts  = new_srv_len_pop_wts,
              mean_francis         = mean_francis
              ))


} # end function

#' Run iterative Francis reweighting
#'
#' Runs an iterative Francis reweighting procedure for the fishery and survey age and
#' length compositions (pooled and population-specific, including discards) and the
#' conditional age-at-length compositions. Weights are reset to 1 in the first iteration,
#' and in each iteration the model is fit and the weights are updated with
#' \code{\link{do_francis_reweighting}}.
#'
#' @param data Data list used to fit the model, with the composition weights
#'   (\code{Wt_*}) that are updated.
#' @param parameters Parameter list passed to \code{\link{fit_model}}.
#' @param mapping Mapping list passed to \code{\link{fit_model}}.
#' @param random Character vector of random effects passed to \code{\link{fit_model}}
#'   (default = \code{NULL}).
#' @param n_francis_iter Number of Francis reweighting iterations (default = \code{10}).
#' @param newton_loops Number of Newton loops passed to \code{\link{fit_model}}
#'   (default = \code{0}).
#'
#' @return A named list with:
#'   \describe{
#'     \item{\code{obj}}{Fitted model from the final iteration, with \code{$data},
#'       \code{$parameters}, \code{$mapping}, \code{$random} and \code{$rep} attached.
#'       \code{obj$data} holds the weights used in that final fit.}
#'     \item{\code{start_mean_francis}, \code{end_mean_francis}}{Observed and expected
#'       mean ages and lengths from the first and final iterations, as returned by
#'       \code{\link{do_francis_reweighting}}.}
#'     \item{\code{start_mean_francis_caal}, \code{end_mean_francis_caal}}{The same for the
#'       conditional age-at-length compositions.}
#'     \item{\code{recorded_weights}}{Data frame of Francis weights from every iteration
#'       for the pooled and population-specific age and length compositions, with columns
#'       \code{Region}, \code{Year}, \code{Seas}, \code{Sex}, \code{Fleet}, \code{Weight},
#'       \code{Type}, \code{Pop} (\code{NA} for pooled compositions) and \code{iter}.
#'       Conditional age-at-length weights are not recorded.}
#'   }
#'
#' @family Francis Reweighting
#' @export run_francis
#'
#' @examples
#' \dontrun{
#'   out <- run_francis(data = data, parameters = parameters,
#'                      mapping = mapping, random = NULL,
#'                      n_francis_iter = 5, newton_loops = 3)
#'   out$obj
#'   out$end_mean_francis
#'   out$recorded_weights
#' }
run_francis <- function(data,
                        parameters,
                        mapping,
                        random = NULL,
                        n_francis_iter = 10,
                        newton_loops = 0
                        ) {

  wts_df <- data.frame() # empty dataframe for recorded weights to bind to

  # run francis
  for(j in 1:n_francis_iter) {

    if(j == 1) {
      data$Wt_FishAgeComps[] <- 1
      data$Wt_FishLenComps[] <- 1
      data$Wt_FishAgeComps_discard[] <- 1
      data$Wt_FishLenComps_discard[] <- 1
      data$Wt_SrvAgeComps[]  <- 1
      data$Wt_SrvLenComps[]  <- 1
      data$Wt_FishAgeComps_pop[] <- 1
      data$Wt_FishLenComps_pop[] <- 1
      data$Wt_FishAgeComps_discard_pop[] <- 1
      data$Wt_FishLenComps_discard_pop[] <- 1
      data$Wt_SrvAgeComps_pop[]  <- 1
      data$Wt_SrvLenComps_pop[]  <- 1
      # conditional age-at-length has its own weight, and for a model whose age
      # information is all CAAL it is the one that matters most
      if(!is.null(data$Wt_Fish_caal)) data$Wt_Fish_caal[] <- 1
      if(!is.null(data$Wt_Srv_caal)) data$Wt_Srv_caal[] <- 1
    } else {
      data$Wt_FishAgeComps[] <- wts$new_fish_age_wts
      data$Wt_FishLenComps[] <- wts$new_fish_len_wts
      data$Wt_SrvAgeComps[]  <- wts$new_srv_age_wts
      data$Wt_SrvLenComps[]  <- wts$new_srv_len_wts
      if(any(data$UseFishAgeComps_pop == 1)) data$Wt_FishAgeComps_pop[] <- wts$new_fish_age_pop_wts
      if(any(data$UseFishLenComps_pop == 1)) data$Wt_FishLenComps_pop[] <- wts$new_fish_len_pop_wts
      if(any(data$UseFishAgeComps_discard_pop == 1)) data$Wt_FishAgeComps_discard_pop[] <- wts$new_fish_age_discard_pop_wts
      if(any(data$UseFishLenComps_discard_pop == 1)) data$Wt_FishLenComps_discard_pop[] <- wts$new_fish_len_discard_pop_wts
      if(any(data$UseFishAgeComps_discard == 1)) data$Wt_FishAgeComps_discard[] <- wts$new_fish_age_discard_wts
      if(any(data$UseFishLenComps_discard == 1)) data$Wt_FishLenComps_discard[] <- wts$new_fish_len_discard_wts
      if(any(data$UseSrvAgeComps_pop  == 1)) data$Wt_SrvAgeComps_pop[]  <- wts$new_srv_age_pop_wts
      if(any(data$UseSrvLenComps_pop  == 1)) data$Wt_SrvLenComps_pop[]  <- wts$new_srv_len_pop_wts
      if(!is.null(data$UseFish_caal) && any(data$UseFish_caal == 1)) data$Wt_Fish_caal[] <- wts$new_fish_caal_wts
      if(!is.null(data$UseSrv_caal) && any(data$UseSrv_caal == 1)) data$Wt_Srv_caal[] <- wts$new_srv_caal_wts
    }

    # run model
    obj <- fit_model(data,
                     parameters,
                     mapping,
                     random = random,
                     newton_loops = newton_loops,
                     silent = TRUE
    )

    rep <- obj$report(obj$env$last.par.best) # Get report

    # get francis weights
    wts <- do_francis_reweighting(
      data = data, rep = rep,
      # uses fishery ages to index, because of potential for uneven number of observed and modeled ages
      age_labels = seq_len(dim(data$ObsFishAgeComps)[4]),
      len_labels = data$lens,
      year_labels = data$years
    )

    # save first iteration run
    if(j == 1) wts_1 <- wts

    # record weights
    fish_age_wts_df <- reshape2::melt(wts$new_fish_age_wts)
    fish_age_wts_df$Type <- "Fishery Ages"
    fish_len_wts_df <- reshape2::melt(wts$new_fish_len_wts)
    fish_len_wts_df$Type <- "Fishery Lengths"
    fish_age_discard_wts_df <- reshape2::melt(wts$new_fish_age_discard_wts)
    fish_age_discard_wts_df$Type <- "Fishery Discard Ages"
    fish_len_discard_wts_df <- reshape2::melt(wts$new_fish_len_discard_wts)
    fish_len_discard_wts_df$Type <- "Fishery Discard Lengths"
    srv_age_wts_df  <- reshape2::melt(wts$new_srv_age_wts)
    srv_age_wts_df$Type  <- "Survey Ages"
    srv_len_wts_df  <- reshape2::melt(wts$new_srv_len_wts)
    srv_len_wts_df$Type  <- "Survey Lengths"
    colnames(fish_age_wts_df) <- c("Region", "Year", "Seas", "Sex", "Fleet", "Weight", "Type")
    colnames(fish_len_wts_df) <- c("Region", "Year", "Seas", "Sex", "Fleet", "Weight", "Type")
    colnames(fish_age_discard_wts_df) <- c("Region", "Year", "Seas", "Sex", "Fleet", "Weight", "Type")
    colnames(fish_len_discard_wts_df) <- c("Region", "Year", "Seas", "Sex", "Fleet", "Weight", "Type")
    colnames(srv_age_wts_df)  <- c("Region", "Year", "Seas", "Sex", "Fleet", "Weight", "Type")
    colnames(srv_len_wts_df)  <- c("Region", "Year", "Seas", "Sex", "Fleet", "Weight", "Type")
    fish_age_wts_df$Pop <- NA
    fish_len_wts_df$Pop <- NA
    fish_age_discard_wts_df$Pop <- NA
    fish_len_discard_wts_df$Pop <- NA
    srv_age_wts_df$Pop  <- NA
    srv_len_wts_df$Pop  <- NA

    fish_age_pop_wts_df <- reshape2::melt(wts$new_fish_age_pop_wts)
    fish_age_pop_wts_df$Type <- "Pop Fishery Ages"
    fish_len_pop_wts_df <- reshape2::melt(wts$new_fish_len_pop_wts)
    fish_len_pop_wts_df$Type <- "Pop Fishery Lengths"
    fish_age_discard_pop_wts_df <- reshape2::melt(wts$new_fish_age_discard_pop_wts)
    fish_age_discard_pop_wts_df$Type <- "Pop Fishery Discard Ages"
    fish_len_discard_pop_wts_df <- reshape2::melt(wts$new_fish_len_discard_pop_wts)
    fish_len_discard_pop_wts_df$Type <- "Pop Fishery Discard Lengths"
    srv_age_pop_wts_df  <- reshape2::melt(wts$new_srv_age_pop_wts)
    srv_age_pop_wts_df$Type  <- "Pop Survey Ages"
    srv_len_pop_wts_df  <- reshape2::melt(wts$new_srv_len_pop_wts)
    srv_len_pop_wts_df$Type  <- "Pop Survey Lengths"
    colnames(fish_age_pop_wts_df) <- c("Pop", "Region", "Year", "Seas", "Sex", "Fleet", "Weight", "Type")
    colnames(fish_len_pop_wts_df) <- c("Pop", "Region", "Year", "Seas", "Sex", "Fleet", "Weight", "Type")
    colnames(fish_age_discard_pop_wts_df) <- c("Pop", "Region", "Year", "Seas", "Sex", "Fleet", "Weight", "Type")
    colnames(fish_len_discard_pop_wts_df) <- c("Pop", "Region", "Year", "Seas", "Sex", "Fleet", "Weight", "Type")
    colnames(srv_age_pop_wts_df)  <- c("Pop", "Region", "Year", "Seas", "Sex", "Fleet", "Weight", "Type")
    colnames(srv_len_pop_wts_df)  <- c("Pop", "Region", "Year", "Seas", "Sex", "Fleet", "Weight", "Type")

    tmp_wts_df <- rbind(fish_age_wts_df, fish_len_wts_df, fish_age_discard_wts_df, fish_len_discard_wts_df, srv_age_wts_df, srv_len_wts_df,
                        fish_age_pop_wts_df, fish_len_pop_wts_df, fish_age_discard_pop_wts_df, fish_len_discard_pop_wts_df, srv_age_pop_wts_df, srv_len_pop_wts_df)
    tmp_wts_df$iter <- j
    wts_df <- rbind(wts_df, tmp_wts_df)
    print(paste("Francis iteration:", j))

  } # end j loop

  obj$data <- data
  obj$parameters <- parameters
  obj$mapping <- mapping
  obj$random <- random
  obj$rep <- rep

  return(list(
    obj = obj,
    start_mean_francis = wts_1$mean_francis,
    end_mean_francis = wts$mean_francis,
    start_mean_francis_caal = wts_1$mean_francis_caal,
    end_mean_francis_caal = wts$mean_francis_caal,
    recorded_weights = wts_df
  ))

} # end function



#' Compute Francis weights for conditional age-at-length compositions
#'
#' Helper function used within \code{\link{do_francis_reweighting}}. The mean ages of the
#' length bins aged in a year and season are combined (weighted by the number aged in each
#' bin) into one standardized residual, following Francis (2011, TA1.8). This gives one
#' weight per fleet, and per region and sex where the composition type splits them.
#'
#' @param n_regions Number of regions.
#' @param n_sexes Number of sexes.
#' @param n_fleets Number of fleets (fishery or survey).
#' @param n_years Number of years.
#' @param n_seas Number of seasons.
#' @param n_lens Number of length bins.
#' @param Use Indicator for whether a composition is used
#'   \code{[n_regions x n_years x n_seas x n_lens x n_fleets]}.
#' @param ISS Input sample sizes
#'   \code{[n_regions x n_years x n_seas x n_lens x n_sexes x n_fleets]}.
#' @param Pred_array Predicted proportions
#'   \code{[n_regions x n_years x n_seas x n_lens x n_ages x n_sexes x n_fleets]}.
#' @param Obs_array Observed proportions, dimensioned the same as \code{Pred_array}.
#' @param weights Array of weights to fill, dimensioned the same as \code{ISS}.
#' @param bins Vector of age bins, used to compute the mean age.
#' @param comp_type Integer composition type \code{[n_years x n_fleets]}, with the same
#'   options as in \code{\link{get_francis_weights}}.
#'
#' @returns List with the filled \code{weights} and a data frame of the observed and
#'   expected mean ages for each length bin.
#'
#' @keywords internal
get_francis_weights_caal <- function(n_regions,
                                     n_sexes,
                                     n_fleets,
                                     n_years,
                                     n_seas,
                                     n_lens,
                                     Use,
                                     ISS,
                                     Pred_array,
                                     Obs_array,
                                     weights,
                                     bins,
                                     comp_type
) {

  mean_francis <- data.frame()

  for(f in 1:n_fleets) {

    if(sum(Use[,,,,f]) == 0) next

    # residuals pooled over every row the fleet has, kept by composition
    # type so a fleet that changes type mid series is weighted within each
    resid <- array(list(), dim = c(n_regions, n_sexes, length(unique(comp_type[,f]))))
    unique_comp_type <- unique(comp_type[,f])
    rows <- data.frame()

    for(y in 1:n_years) {

      tmp_comp_type <- comp_type[y, f]
      ct_idx <- which(unique_comp_type == tmp_comp_type)

      for(seas in 1:n_seas) {

        # Francis (2011) TA1.8 gives one statistic per fleet, year and season, the mean age over the
        # length bins aged. pooling the bins first keeps the error they share
        acc <- array(list(), dim = c(n_regions, n_sexes))

        for(l in 1:n_lens) {

          use_regions <- which(Use[, y, seas, l, f] == 1)
          if(length(use_regions) == 0) next

          # region and sex of every composition in this length bin
          cells <- list()
          if(tmp_comp_type == 0) {
            cells[[1]] <- c(1, 1) # aggregated rows sit in the first region and sex slot
          } else if(tmp_comp_type == 2) {
            for(r in use_regions) {
              cells[[length(cells) + 1]] <- c(r, 1) # joint by sex
            } # end r loop
          } else {
            for(r in use_regions) {
              for(s in 1:n_sexes) {
                cells[[length(cells) + 1]] <- c(r, s)
              } # end s loop
            } # end r loop
          }

          for(cell in cells) {

            r <- cell[1]
            s <- cell[2]

            # joint by sex pools the sexes into one composition before the mean
            if(tmp_comp_type == 2) {
              exp_v <- rowSums(matrix(Pred_array[r, y, seas, l, , , f], nrow = length(bins)))
              obs_v <- rowSums(matrix(Obs_array[r, y, seas, l, , , f], nrow = length(bins)))
            } else {
              exp_v <- Pred_array[r, y, seas, l, , s, f]
              obs_v <- Obs_array[r, y, seas, l, , s, f]
            }

            if(all(is.na(exp_v)) || sum(obs_v, na.rm = TRUE) == 0) next

            n_row <- ISS[r, y, seas, l, s, f]
            if(is.na(n_row) || n_row <= 0) next

            exp_bar <- sum(bins * exp_v)
            obs_bar <- sum(bins * obs_v)
            v_row <- sum(bins^2 * exp_v) - exp_bar^2
            if(!is.finite(v_row) || v_row <= 0) next

            acc[[r, s]] <- rbind(acc[[r, s]], c(obs_bar, exp_bar, v_row, n_row))
            rows <- rbind(rows, data.frame(
              Region = r,
              Comp_Year = y,
              Comp_Seas = seas,
              Len_Bin = l,
              Sex = s,
              obs = obs_bar,
              pred = exp_bar
            ))

          } # end cell loop
        } # end l loop

        # collapse each cell's length bins into that year's mean age, and take one
        # standardized residual from it
        for(r in 1:n_regions) {
          for(s in 1:n_sexes) {

            a <- acc[[r, s]]
            if(is.null(a)) next

            wt_l <- a[,4] / sum(a[,4]) # weighted by the number aged in each bin
            obs_yr <- sum(wt_l * a[,1])
            exp_yr <- sum(wt_l * a[,2])
            se_yr <- sqrt(sum(wt_l^2 * a[,3] / a[,4]))
            if(!is.finite(se_yr) || se_yr <= 0) next

            resid[[r, s, ct_idx]] <- c(resid[[r, s, ct_idx]], (obs_yr - exp_yr) / se_yr)

          } # end s loop
        } # end r loop

      } # end seas loop
    } # end y loop

    # one inverse variance per composition type, written across the years it covers
    for(j in seq_along(unique_comp_type)) {

      tmp_comp_type <- unique_comp_type[j]
      yrs_j <- which(comp_type[, f] == tmp_comp_type)

      for(r in 1:n_regions) {
        for(s in 1:n_sexes) {

          res <- resid[[r, s, j]]
          if(length(res) == 0) next
          tmp_wt <- safe_inv_var(res)

          # aggregated and joint-by-sex weights live in the first sex slot, which
          # is where the likelihood reads them
          if(tmp_comp_type == 0) weights[1, yrs_j, , , 1, f] <- tmp_wt
          if(tmp_comp_type == 1) weights[r, yrs_j, , , s, f] <- tmp_wt
          if(tmp_comp_type == 2) weights[r, yrs_j, , , 1, f] <- tmp_wt

        } # end s loop
      } # end r loop
    } # end j loop

    if(nrow(rows) > 0) mean_francis <- rbind(mean_francis, cbind(rows, Fleet = f))

  } # end f loop

  return(list(weights = weights, mean_francis = mean_francis))

} # end function
