# Stage 1 of 3: model setup
#
# Fishery index and composition inputs, retained (Setup_Mod_FishIdx_and_Comps) and discarded
# (Setup_Mod_Discard_Comps). The composition likelihood and its overdispersion parameters are set here.

#' Set up discard age and length compositions
#'
#' Helper function used by \code{\link{Setup_Mod_FishIdx_and_Comps}} to set up the discard
#' age and length compositions, pooled and population-specific, with their likelihoods,
#' overdispersion parameters and mapping.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param ObsFishAgeComps_discard Observed discard age compositions \code{[n_regions x
#'   n_years x n_seas x n_obs_ages x n_sexes x n_fish_fleets]} (required).
#' @param UseFishAgeComps_discard Indicator for whether to fit each discard age composition
#'   \code{[n_regions x n_years x n_seas x n_fish_fleets]} (required).
#' @param ISS_FishAgeComps_discard Input sample sizes for the discard age compositions
#'   \code{[n_regions x n_years x n_seas x n_sexes x n_fish_fleets]}, or \code{NULL} to sum
#'   them from \code{ObsFishAgeComps_discard}.
#' @param ObsFishLenComps_discard Observed discard length compositions \code{[n_regions x
#'   n_years x n_seas x n_lens x n_sexes x n_fish_fleets]} (required).
#' @param UseFishLenComps_discard Indicator for whether to fit each discard length
#'   composition \code{[n_regions x n_years x n_seas x n_fish_fleets]} (required).
#' @param ISS_FishLenComps_discard Input sample sizes for the discard length compositions
#'   \code{[n_regions x n_years x n_seas x n_sexes x n_fish_fleets]}, or \code{NULL} to sum
#'   them from \code{ObsFishLenComps_discard}.
#' @param FishAgeComps_discard_LikeType Likelihood for the discard age compositions, with
#'   the same options as \code{FishAgeComps_LikeType} in
#'   \code{\link{Setup_Mod_FishIdx_and_Comps}} (required).
#' @param FishLenComps_discard_LikeType Likelihood for the discard length compositions, with
#'   the same options as \code{FishAgeComps_LikeType} in
#'   \code{\link{Setup_Mod_FishIdx_and_Comps}} (required).
#' @param FishAgeComps_discard_Type Discard age composition type, in the same form as
#'   \code{FishAgeComps_Type} in \code{\link{Setup_Mod_FishIdx_and_Comps}} (required).
#' @param FishLenComps_discard_Type Discard length composition type, in the same form as
#'   \code{FishAgeComps_Type} in \code{\link{Setup_Mod_FishIdx_and_Comps}} (required).
#' @param ObsFishAgeComps_discard_pop Observed population-specific discard age compositions
#'   \code{[n_pop x n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_fish_fleets]}
#'   (required).
#' @param UseFishAgeComps_discard_pop Indicator for whether to fit each population-specific
#'   discard age composition \code{[n_pop x n_regions x n_years x n_seas x n_fish_fleets]}
#'   (required).
#' @param ISS_FishAgeComps_discard_pop Input sample sizes for the population-specific
#'   discard age compositions \code{[n_pop x n_regions x n_years x n_seas x n_sexes x
#'   n_fish_fleets]}, or \code{NULL} to sum them from \code{ObsFishAgeComps_discard_pop}.
#' @param ObsFishLenComps_discard_pop Observed population-specific discard length
#'   compositions \code{[n_pop x n_regions x n_years x n_seas x n_lens x n_sexes x
#'   n_fish_fleets]} (required).
#' @param UseFishLenComps_discard_pop Indicator for whether to fit each population-specific
#'   discard length composition \code{[n_pop x n_regions x n_years x n_seas x
#'   n_fish_fleets]} (required).
#' @param ISS_FishLenComps_discard_pop Input sample sizes for the population-specific
#'   discard length compositions \code{[n_pop x n_regions x n_years x n_seas x n_sexes x
#'   n_fish_fleets]}, or \code{NULL} to sum them from \code{ObsFishLenComps_discard_pop}.
#' @param FishAgeComps_discard_pop_LikeType Likelihood for the population-specific discard
#'   age compositions, with the same options as \code{FishAgeComps_LikeType} in
#'   \code{\link{Setup_Mod_FishIdx_and_Comps}} (required).
#' @param FishLenComps_discard_pop_LikeType Likelihood for the population-specific discard
#'   length compositions, with the same options as \code{FishAgeComps_LikeType} in
#'   \code{\link{Setup_Mod_FishIdx_and_Comps}} (required).
#' @param FishAgeComps_discard_pop_Type Population-specific discard age composition type, in
#'   the same form as \code{FishAgeComps_Type} in \code{\link{Setup_Mod_FishIdx_and_Comps}}
#'   (required).
#' @param FishLenComps_discard_pop_Type Population-specific discard length composition type,
#'   in the same form as \code{FishAgeComps_Type} in
#'   \code{\link{Setup_Mod_FishIdx_and_Comps}} (required).
#' @param FishAgeComps_discard_bins Age bins each fleet's discard age compositions are fit
#'   over, as a list with one element per fleet (bin indices, or \code{NULL} for all bins)
#'   or an array \code{[n_obs_ages x n_fish_fleets]} of 0/1 weights (default = \code{NULL},
#'   all bins). Bins are the observed ages, after any ageing error.
#' @param FishLenComps_discard_bins Length bins each fleet's discard length compositions are
#'   fit over, as in \code{FishAgeComps_discard_bins} (default = \code{NULL}, all bins).
#' @param FishAgeComps_discard_pop_bins Age bins each fleet's population-specific discard
#'   age compositions are fit over, as in \code{FishAgeComps_discard_bins}
#'   (default = \code{NULL}, all bins).
#' @param FishLenComps_discard_pop_bins Length bins each fleet's population-specific discard
#'   length compositions are fit over, as in \code{FishAgeComps_discard_bins}
#'   (default = \code{NULL}, all bins).
#' @param ... Starting values for the overdispersion and correlation parameters.
#'
#' @return Updated \code{input_list} with discard composition data, parameters and mapping.
#'
#' @keywords internal
#' @importFrom stringr str_detect
#' @family Model Setup
Setup_Mod_Discard_Comps     <- function(input_list,
                                        ObsFishAgeComps_discard,
                                        UseFishAgeComps_discard,
                                        ISS_FishAgeComps_discard,
                                        ObsFishLenComps_discard,
                                        UseFishLenComps_discard,
                                        ISS_FishLenComps_discard,
                                        FishAgeComps_discard_LikeType,
                                        FishLenComps_discard_LikeType,
                                        FishAgeComps_discard_Type,
                                        FishLenComps_discard_Type,
                                        ObsFishAgeComps_discard_pop,
                                        UseFishAgeComps_discard_pop,
                                        ISS_FishAgeComps_discard_pop,
                                        ObsFishLenComps_discard_pop,
                                        UseFishLenComps_discard_pop,
                                        ISS_FishLenComps_discard_pop,
                                        FishAgeComps_discard_pop_LikeType ,
                                        FishLenComps_discard_pop_LikeType,
                                        FishAgeComps_discard_pop_Type,
                                        FishLenComps_discard_pop_Type,
                                        FishAgeComps_discard_bins = NULL,
                                        FishLenComps_discard_bins = NULL,
                                        FishAgeComps_discard_pop_bins = NULL,
                                        FishLenComps_discard_pop_bins = NULL,
                                        ...
) {

  starting_values <- list(...)
  if(input_list$store_config) input_list$config$Setup_Mod_FishIdx_and_Comps <- c(input_list$config$Setup_Mod_FishIdx_and_Comps, mget(names(formals()))[-1])

  # model dimensions
  n_pop <- input_list$data$n_pop
  n_regions <- input_list$data$n_regions
  n_yrs <- length(input_list$data$years)
  n_seas <- input_list$data$n_seas
  n_sexes <- input_list$data$n_sexes
  n_fish_fleets <- input_list$data$n_fish_fleets

  # likelihoods can be names or integer codes, so codes become names here
  FishAgeComps_discard_LikeType <- convert_to_name(FishAgeComps_discard_LikeType, comp_like_type_codes, "FishAgeComps_discard_LikeType")
  FishLenComps_discard_LikeType <- convert_to_name(FishLenComps_discard_LikeType, comp_like_type_codes, "FishLenComps_discard_LikeType")
  FishAgeComps_discard_pop_LikeType <- convert_to_name(FishAgeComps_discard_pop_LikeType, comp_like_type_codes, "FishAgeComps_discard_pop_LikeType")
  FishLenComps_discard_pop_LikeType <- convert_to_name(FishLenComps_discard_pop_LikeType, comp_like_type_codes, "FishLenComps_discard_pop_LikeType")

  # Input Validation ---------------------------------------------------------
  # Discard Fishery compositions
  check_data_dimensions(
    ObsFishAgeComps_discard,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'ObsFishAgeComps_discard'
  )
  check_data_dimensions(
    UseFishAgeComps_discard,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_fish_fleets = n_fish_fleets,
    what = 'UseFishAgeComps_discard'
  )
  check_data_dimensions(
    UseFishLenComps_discard,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_fish_fleets = n_fish_fleets,
    what = 'UseFishLenComps_discard'
  )
  if(input_list$data$fit_lengths == 1) check_data_dimensions(
    ObsFishLenComps_discard,
    n_regions = n_regions,
    n_seas = n_seas,
    n_years = n_yrs,
    n_lens = obs_len_bins(input_list),
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'ObsFishLenComps_discard'
  )
  if(!is.null(ISS_FishAgeComps_discard)) check_data_dimensions(
    ISS_FishAgeComps_discard,
    n_regions = n_regions,
    n_seas = n_seas,
    n_years = n_yrs,
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'ISS_FishAgeComps_discard'
  )
  if(!is.null(ISS_FishLenComps_discard)) check_data_dimensions(
    ISS_FishLenComps_discard,
    n_regions = n_regions,
    n_seas = n_seas,
    n_years = n_yrs,
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'ISS_FishLenComps_discard'
  )
  check_data_dimensions(FishAgeComps_discard_LikeType, n_fish_fleets = n_fish_fleets, what = 'FishAgeComps_discard_LikeType')
  check_data_dimensions(FishLenComps_discard_LikeType, n_fish_fleets = n_fish_fleets, what = 'FishLenComps_discard_LikeType')
  check_comp_like_type(FishAgeComps_discard_LikeType, "FishAgeComps_discard_LikeType")
  check_comp_like_type(FishLenComps_discard_LikeType, "FishLenComps_discard_LikeType")

  # Discard Fishery compositions (population-specific)
  if(any(UseFishAgeComps_discard_pop == 1)) check_data_dimensions(
    ObsFishAgeComps_discard_pop,
    n_pop = n_pop,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'ObsFishAgeComps_discard_pop'
  )
  check_data_dimensions(
    UseFishAgeComps_discard_pop,
    n_pop = n_pop,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_fish_fleets = n_fish_fleets,
    what = 'UseFishAgeComps_discard_pop'
  )
  check_data_dimensions(
    UseFishLenComps_discard_pop,
    n_pop = n_pop,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_fish_fleets = n_fish_fleets,
    what = 'UseFishLenComps_discard_pop'
  )
  if(input_list$data$fit_lengths == 1 && any(UseFishLenComps_discard_pop == 1)) check_data_dimensions(
    ObsFishLenComps_discard_pop,
    n_pop = n_pop,
    n_regions = n_regions,
    n_seas = n_seas,
    n_years = n_yrs,
    n_lens = obs_len_bins(input_list),
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'ObsFishLenComps_discard_pop'
  )
  if(!is.null(ISS_FishAgeComps_discard_pop)) check_data_dimensions(
    ISS_FishAgeComps_discard_pop,
    n_pop = n_pop,
    n_regions = n_regions,
    n_seas = n_seas,
    n_years = n_yrs,
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'ISS_FishAgeComps_discard_pop'
  )
  if(!is.null(ISS_FishLenComps_discard_pop)) check_data_dimensions(
    ISS_FishLenComps_discard_pop,
    n_pop = n_pop,
    n_regions = n_regions,
    n_seas = n_seas,
    n_years = n_yrs,
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'ISS_FishLenComps_discard_pop'
  )
  check_data_dimensions(FishAgeComps_discard_pop_LikeType, n_fish_fleets = n_fish_fleets, what = 'FishAgeComps_discard_pop_LikeType')
  check_data_dimensions(FishLenComps_discard_pop_LikeType, n_fish_fleets = n_fish_fleets, what = 'FishLenComps_discard_pop_LikeType')
  check_comp_like_type(FishAgeComps_discard_pop_LikeType, "FishAgeComps_discard_pop_LikeType")
  check_comp_like_type(FishLenComps_discard_pop_LikeType, "FishLenComps_discard_pop_LikeType")

  # checking to make sure defaults are not applied
  if(any(UseFishAgeComps_discard_pop == 1)) {
    if(is.null(ObsFishAgeComps_discard_pop)) stop("ObsFishAgeComps_discard_pop is NULL, but UseFishAgeComps_discard_pop contains 1s!")
    if(any(str_detect(FishAgeComps_discard_pop_LikeType, "none"))) warning("FishAgeComps_discard_pop_LikeType has nones, but UseFishAgeComps_discard_pop contains 1s! Please verify!")
    if(any(str_detect(FishAgeComps_discard_pop_Type, "none"))) warning("FishAgeComps_discard_pop_Type has nones, but UseFishAgeComps_discard_pop contains 1s! Please verify!")
  }

  if(any(UseFishLenComps_discard_pop == 1)) {
    if(is.null(ObsFishLenComps_discard_pop)) stop("ObsFishLenComps_discard_pop is NULL, but UseFishAgeComps_discard_pop contains 1s!")
    if(any(str_detect(FishLenComps_discard_pop_LikeType, "none"))) warning("FishLenComps_discard_pop_LikeType has nones, but UseFishAgeComps_discard_pop contains 1s! Please verify!")
    if(any(str_detect(FishLenComps_discard_pop_Type, "none"))) warning("FishLenComps_discard_pop_Type has nones, but UseFishAgeComps_discard_pop contains 1s! Please verify!")
  }

  # Discard Fishery Age Composition Options -----------------------------------------

  # Specifying composition likelihood
  comp_fishage_discard_like_vals <- rep(NA, n_fish_fleets)
  for(f in 1:n_fish_fleets) {
    comp_fishage_discard_like_vals[f] <- comp_like_type_codes[[FishAgeComps_discard_LikeType[f]]] # likelihood code read by the objective
    collect_message(paste("Discard Fishery Age Composition Likelihoods", "for fishery fleet", f, "specified as:" , FishAgeComps_discard_LikeType[f]))
  } # end f loop

  check_miss0_osa(input_list, comp_fishage_discard_like_vals, "FishAgeComps_discard_LikeType")

  # Specifying composition type
  FishAgeComps_discard_Type_Mat <- parse_year_fleet_spec(
    FishAgeComps_discard_Type, "FishAgeComps_discard_Type", n_fish_fleets, n_yrs,
    c(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999),
    check = function(value, fleet) {
      if(value %in% c("agg", "spltRspltS") && comp_fishage_discard_like_vals[fleet] %in% c(4, 7)) {
        paste("The 2d logistic normal correlates bins with sexes, so it needs a",
              "composition joint across sexes. Use spltRjntS for this fleet.")
      } else {
        NULL
      }
    })

  # Specifying composition likelihood for population-specific data
  comp_fishage_discard_pop_like_vals <- rep(NA, n_fish_fleets)
  for(f in 1:n_fish_fleets) {
    comp_fishage_discard_pop_like_vals[f] <- comp_like_type_codes[[FishAgeComps_discard_pop_LikeType[f]]] # likelihood code read by the objective
    collect_message(paste("Discard Population Fishery Age Composition Likelihoods", "for fishery fleet", f, "specified as:" , FishAgeComps_discard_pop_LikeType[f]))
  } # end f loop

  check_miss0_osa(input_list, comp_fishage_discard_pop_like_vals, "FishAgeComps_discard_pop_LikeType")

  # Specifying composition type
  FishAgeComps_discard_pop_Type_Mat <- parse_year_fleet_spec(
    FishAgeComps_discard_pop_Type, "FishAgeComps_discard_pop_Type", n_fish_fleets, n_yrs,
    c(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999),
    check = function(value, fleet) {
      if(value %in% c("agg", "spltRspltS") && comp_fishage_discard_pop_like_vals[fleet] %in% c(4, 7)) {
        paste("The 2d logistic normal correlates bins with sexes, so it needs a",
              "composition joint across sexes. Use spltRjntS for this fleet.")
      } else {
        NULL
      }
    })

  # Fishery Length Composition Options -----------------------------------------

  # Specifying composition likelihood
  comp_fishlen_discard_like_vals <- rep(NA, n_fish_fleets)
  for(f in 1:n_fish_fleets) {
    comp_fishlen_discard_like_vals[f] <- comp_like_type_codes[[FishLenComps_discard_LikeType[f]]] # likelihood code read by the objective
    collect_message(paste("Discard Fishery Length Composition Likelihoods", "for fishery fleet", f, "specified as:" , FishLenComps_discard_LikeType[f]))
  } # end f loop

  check_miss0_osa(input_list, comp_fishlen_discard_like_vals, "FishLenComps_discard_LikeType")

  # Specifying composition type
  FishLenComps_discard_Type_Mat <- parse_year_fleet_spec(
    FishLenComps_discard_Type, "FishLenComps_discard_Type", n_fish_fleets, n_yrs,
    c(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999),
    check = function(value, fleet) {
      if(value %in% c("agg", "spltRspltS") && comp_fishlen_discard_like_vals[fleet] %in% c(4, 7)) {
        paste("The 2d logistic normal correlates bins with sexes, so it needs a",
              "composition joint across sexes. Use spltRjntS for this fleet.")
      } else {
        NULL
      }
    })


  # Specifying composition likelihood for population-specific data
  comp_fishlen_discard_pop_like_vals <- rep(NA, n_fish_fleets)
  for(f in 1:n_fish_fleets) {
    comp_fishlen_discard_pop_like_vals[f] <- comp_like_type_codes[[FishLenComps_discard_pop_LikeType[f]]] # likelihood code read by the objective
    collect_message(paste("Discard Population Fishery Length Composition Likelihoods", "for fishery fleet", f, "specified as:" , FishLenComps_discard_pop_LikeType[f]))
  } # end f loop

  check_miss0_osa(input_list, comp_fishlen_discard_pop_like_vals, "FishLenComps_discard_pop_LikeType")

  # Specifying composition type
  FishLenComps_discard_pop_Type_Mat <- parse_year_fleet_spec(
    FishLenComps_discard_pop_Type, "FishLenComps_discard_pop_Type", n_fish_fleets, n_yrs,
    c(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999),
    check = function(value, fleet) {
      if(value %in% c("agg", "spltRspltS") && comp_fishlen_discard_pop_like_vals[fleet] %in% c(4, 7)) {
        paste("The 2d logistic normal correlates bins with sexes, so it needs a",
              "composition joint across sexes. Use spltRjntS for this fleet.")
      } else {
        NULL
      }
    })

  # ISS Munging -------------------------------------------------------------

  # Discard Fishery Ages
  if(is.null(ISS_FishAgeComps_discard)) {
    collect_message("No ISS is specified for FishAgeComps_discard. ISS weighting is calculated by summing up values from ObsFishAgeComps_discard each year")
    ISS_FishAgeComps_discard <- array(0, dim = c(n_regions, n_yrs, n_seas, n_sexes, n_fish_fleets))
    for(y in seq_along(input_list$data$years)) {
      for(f in 1:n_fish_fleets) {
        for(seas in 1:n_seas) {
          # if aggregated across sexes and regions (0) or joint across sexes
          if(FishAgeComps_discard_Type_Mat[y,f] == 0) ISS_FishAgeComps_discard[1,y,seas,1,f] <- sum(ObsFishAgeComps_discard[,y,seas,,,f])
          # if split by region and sex
          if(FishAgeComps_discard_Type_Mat[y,f] == 1) ISS_FishAgeComps_discard[,y,seas,,f] <- apply(ObsFishAgeComps_discard[,y,seas,,,f, drop = FALSE], c(1,4), sum)
          # if split by region, joint by sex
          if(FishAgeComps_discard_Type_Mat[y,f] == 2) ISS_FishAgeComps_discard[,y,seas,1,f] <- apply(ObsFishAgeComps_discard[,y,seas,,,f, drop = FALSE], 1, sum)
        } # end seas loop
      } # end f loop
    } # end y loop
  }

  # Fishery Lengths
  if(is.null(ISS_FishLenComps_discard)) {
    collect_message("No ISS is specified for FishLenComps_discard. ISS weighting is calculated by summing up values from ObsFishLenComps_discard each year")
    ISS_FishLenComps_discard <- array(0, dim = c(n_regions, n_yrs, n_seas, n_sexes, n_fish_fleets))
    for(y in seq_along(input_list$data$years)) {
      for(f in 1:n_fish_fleets) {
        for(seas in 1:n_seas) {
          # if aggregated across sexes and regions (0)
          if(FishLenComps_discard_Type_Mat[y,f] == 0) ISS_FishLenComps_discard[1,y,seas,1,f] <- sum(ObsFishLenComps_discard[,y,seas,,,f])
          # if split by region and sex
          if(FishLenComps_discard_Type_Mat[y,f] == 1) ISS_FishLenComps_discard[,y,seas,,f] <- apply(ObsFishLenComps_discard[,y,seas,,,f, drop = FALSE], c(1,4), sum)
          # if split by region, joint by sex
          if(FishLenComps_discard_Type_Mat[y,f] == 2) ISS_FishLenComps_discard[,y,seas,1,f] <- apply(ObsFishLenComps_discard[,y,seas,,,f, drop = FALSE], 1, sum)
        } # end seas loop
      } # end f loop
    } # end y loop
  }

  # Fishery Ages
  if(is.null(ISS_FishAgeComps_discard_pop)) {
    collect_message("No ISS is specified for pop_FishAgeComps_discard. ISS weighting is calculated by summing up values from ObsFishAgeComps_discard_pop each year")
    ISS_FishAgeComps_discard_pop <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_sexes, n_fish_fleets))
    for(p in 1:n_pop) {
      for(y in seq_along(input_list$data$years)) {
        for(f in 1:n_fish_fleets) {
          for(seas in 1:n_seas) {
            # if aggregated across sexes and regions (0) or joint across sexes
            if(FishAgeComps_discard_pop_Type_Mat[y,f] == 0) ISS_FishAgeComps_discard_pop[p,1,y,seas,1,f] <- sum(ObsFishAgeComps_discard_pop[p,,y,seas,,,f])
            # if split by region and sex
            if(FishAgeComps_discard_pop_Type_Mat[y,f] == 1) ISS_FishAgeComps_discard_pop[p,,y,seas,,f] <- apply(ObsFishAgeComps_discard_pop[p,,y,seas,,,f, drop = FALSE], c(2,5), sum)
            # if split by region, joint by sex
            if(FishAgeComps_discard_pop_Type_Mat[y,f] == 2) ISS_FishAgeComps_discard_pop[p,,y,seas,1,f] <- apply(ObsFishAgeComps_discard_pop[p,,y,seas,,,f, drop = FALSE], 2, sum)
          } # end seas loop
        } # end f loop
      } # end y loop
    } # end p loop
  }

  # Fishery Lengths
  if(is.null(ISS_FishLenComps_discard_pop)) {
    collect_message("No ISS is specified for pop_FishLenComps_discard. ISS weighting is calculated by summing up values from ObsFishLenComps_discard_pop each year")
    ISS_FishLenComps_discard_pop <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_sexes, n_fish_fleets))
    for(p in 1:n_pop) {
      for(y in seq_along(input_list$data$years)) {
        for(f in 1:n_fish_fleets) {
          for(seas in 1:n_seas) {
            # if aggregated across sexes and regions (0)
            if(FishLenComps_discard_pop_Type_Mat[y,f] == 0) ISS_FishLenComps_discard_pop[p,1,y,seas,1,f] <- sum(ObsFishLenComps_discard_pop[p,,y,seas,,,f])
            # if split by region and sex
            if(FishLenComps_discard_pop_Type_Mat[y,f] == 1) ISS_FishLenComps_discard_pop[p,,y,seas,,f] <- apply(ObsFishLenComps_discard_pop[p,,y,seas,,,f, drop = FALSE], c(2,5), sum)
            # if split by region, joint by sex
            if(FishLenComps_discard_pop_Type_Mat[y,f] == 2) ISS_FishLenComps_discard_pop[p,,y,seas,1,f] <- apply(ObsFishLenComps_discard_pop[p,,y,seas,,,f, drop = FALSE], 2, sum)
          } # end seas loop
        } # end f loop
      } # end y loop
    } # end p loop
  }

  # Populate Data List ------------------------------------------------------

  input_list$data$ISS_FishAgeComps_discard <- ISS_FishAgeComps_discard
  input_list$data$ISS_FishLenComps_discard <- ISS_FishLenComps_discard
  input_list$data$ISS_FishAgeComps_discard_pop <- ISS_FishAgeComps_discard_pop
  input_list$data$ISS_FishLenComps_discard_pop <- ISS_FishLenComps_discard_pop
  ## Composition Bin Restrictions -------------------------------------------
  # fitted bins by fleet, as for the retained compositions
  n_obs_age_bins <- obs_bin_count(input_list, ObsFishAgeComps_discard, 4, "age")
  n_obs_len_bins <- obs_bin_count(input_list, ObsFishLenComps_discard, 4, "len")
  n_obs_age_pop_bins <- obs_bin_count(input_list, ObsFishAgeComps_discard_pop, 5, "age")
  n_obs_len_pop_bins <- obs_bin_count(input_list, ObsFishLenComps_discard_pop, 5, "len")
  input_list$data$FishAgeComps_discard_bins <- check_comp_bins_min(
    parse_comp_bins(FishAgeComps_discard_bins, n_obs_age_bins, n_fish_fleets, "FishAgeComps_discard_bins"),
    comp_fishage_discard_like_vals,
    "FishAgeComps_discard_bins"
  )
  input_list$data$FishLenComps_discard_bins <- check_comp_bins_min(
    parse_comp_bins(FishLenComps_discard_bins, n_obs_len_bins, n_fish_fleets, "FishLenComps_discard_bins"),
    comp_fishlen_discard_like_vals,
    "FishLenComps_discard_bins"
  )
  input_list$data$FishAgeComps_discard_pop_bins <- check_comp_bins_min(
    parse_comp_bins(FishAgeComps_discard_pop_bins, n_obs_age_pop_bins, n_fish_fleets, "FishAgeComps_discard_pop_bins"),
    comp_fishage_discard_pop_like_vals,
    "FishAgeComps_discard_pop_bins"
  )
  input_list$data$FishLenComps_discard_pop_bins <- check_comp_bins_min(
    parse_comp_bins(FishLenComps_discard_pop_bins, n_obs_len_pop_bins, n_fish_fleets, "FishLenComps_discard_pop_bins"),
    comp_fishlen_discard_pop_like_vals,
    "FishLenComps_discard_pop_bins"
  )

  # turn off use flags for blocks with no data in the fitted bins (reads the bins above)
  input_list$data$ObsFishAgeComps_discard <- ObsFishAgeComps_discard
  UseFishAgeComps_discard <- drop_empty_fitted_blocks(
    obs = ObsFishAgeComps_discard,
    use = UseFishAgeComps_discard,
    bins_arr = input_list$data$FishAgeComps_discard_bins,
    bin_dim = 4, # bin dim of the observations
    what = "FishAgeComps_discard"
  )
  UseFishLenComps_discard <- drop_empty_fitted_blocks(
    obs = ObsFishLenComps_discard,
    use = UseFishLenComps_discard,
    bins_arr = input_list$data$FishLenComps_discard_bins,
    bin_dim = 4, # bin dim of the observations
    what = "FishLenComps_discard"
  )
  UseFishAgeComps_discard_pop <- drop_empty_fitted_blocks(
    obs = ObsFishAgeComps_discard_pop,
    use = UseFishAgeComps_discard_pop,
    bins_arr = input_list$data$FishAgeComps_discard_pop_bins,
    bin_dim = 5, # bin dim of the observations
    what = "FishAgeComps_discard_pop"
  )
  UseFishLenComps_discard_pop <- drop_empty_fitted_blocks(
    obs = ObsFishLenComps_discard_pop,
    use = UseFishLenComps_discard_pop,
    bins_arr = input_list$data$FishLenComps_discard_pop_bins,
    bin_dim = 5, # bin dim of the observations
    what = "FishLenComps_discard_pop"
  )
  input_list$data$UseFishAgeComps_discard <- UseFishAgeComps_discard
  input_list$data$ObsFishLenComps_discard <- ObsFishLenComps_discard
  input_list$data$UseFishLenComps_discard <- UseFishLenComps_discard
  input_list$data$ObsFishAgeComps_discard_pop <- ObsFishAgeComps_discard_pop
  input_list$data$UseFishAgeComps_discard_pop <- UseFishAgeComps_discard_pop
  input_list$data$ObsFishLenComps_discard_pop <- ObsFishLenComps_discard_pop
  input_list$data$UseFishLenComps_discard_pop <- UseFishLenComps_discard_pop
  input_list$data$FishAgeComps_discard_LikeType <- comp_fishage_discard_like_vals
  input_list$data$FishLenComps_discard_LikeType <- comp_fishlen_discard_like_vals
  input_list$data$FishAgeComps_discard_pop_LikeType <- comp_fishage_discard_pop_like_vals
  input_list$data$FishLenComps_discard_pop_LikeType <- comp_fishlen_discard_pop_like_vals
  input_list$data$FishAgeComps_discard_Type <- FishAgeComps_discard_Type_Mat
  input_list$data$FishLenComps_discard_Type <- FishLenComps_discard_Type_Mat
  input_list$data$FishAgeComps_discard_pop_Type <- FishAgeComps_discard_pop_Type_Mat
  input_list$data$FishLenComps_discard_pop_Type <- FishLenComps_discard_pop_Type_Mat

  # an aggregated composition is the whole model's, every region summed, kept in region one
  check_agg_comp_regions(UseFishAgeComps_discard, FishAgeComps_discard_Type_Mat, "UseFishAgeComps_discard")
  check_agg_comp_regions(UseFishAgeComps_discard_pop, FishAgeComps_discard_pop_Type_Mat, "UseFishAgeComps_discard_pop")
  check_agg_comp_regions(UseFishLenComps_discard, FishLenComps_discard_Type_Mat, "UseFishLenComps_discard")
  check_agg_comp_regions(UseFishLenComps_discard_pop, FishLenComps_discard_pop_Type_Mat, "UseFishLenComps_discard_pop")

  # Populate Parameter List -------------------------------------------------

  # Dispersion parameters for the fishery age comps
  input_list$par$ln_FishAge_discard_theta <- array(0, dim = c(n_regions, n_sexes, n_fish_fleets))
  input_list$par$ln_FishAge_discard_theta <- use_starting_value(input_list$par$ln_FishAge_discard_theta, starting_values, "ln_FishAge_discard_theta")

  # logistic normal correlation parameters for fishery age comps
  input_list$par$FishAge_discard_corr_pars <- array(0.01, dim = c(n_regions, n_sexes, n_fish_fleets, 2))
  input_list$par$FishAge_discard_corr_pars <- use_starting_value(input_list$par$FishAge_discard_corr_pars, starting_values, "FishAge_discard_corr_pars")

  # aggregated
  input_list$par$ln_FishAge_discard_theta_agg <- array(0, dim = c(n_fish_fleets))
  input_list$par$ln_FishAge_discard_theta_agg <- use_starting_value(input_list$par$ln_FishAge_discard_theta_agg, starting_values, "ln_FishAge_discard_theta_agg")

  # aggregated correlation parameters
  input_list$par$FishAge_discard_corr_pars_agg <- array(0.01, dim = c(n_fish_fleets))
  input_list$par$FishAge_discard_corr_pars_agg <- use_starting_value(input_list$par$FishAge_discard_corr_pars_agg, starting_values, "FishAge_discard_corr_pars_agg")

  # Dispersion parameters for fishery length comps
  input_list$par$ln_FishLen_discard_theta <- array(0, dim = c(n_regions, n_sexes, n_fish_fleets))
  input_list$par$ln_FishLen_discard_theta <- use_starting_value(input_list$par$ln_FishLen_discard_theta, starting_values, "ln_FishLen_discard_theta")

  # logistic normal correlation parameters for fishery length comps
  input_list$par$FishLen_discard_corr_pars <- array(0.01, dim = c(n_regions, n_sexes, n_fish_fleets, 2))
  input_list$par$FishLen_discard_corr_pars <- use_starting_value(input_list$par$FishLen_discard_corr_pars, starting_values, "FishLen_discard_corr_pars")

  # aggregated
  input_list$par$ln_FishLen_discard_theta_agg <- array(0, dim = c(n_fish_fleets))
  input_list$par$ln_FishLen_discard_theta_agg <- use_starting_value(input_list$par$ln_FishLen_discard_theta_agg, starting_values, "ln_FishLen_discard_theta_agg")

  input_list$par$FishLen_discard_corr_pars_agg <- array(0.01, dim = c(n_fish_fleets))
  input_list$par$FishLen_discard_corr_pars_agg <- use_starting_value(input_list$par$FishLen_discard_corr_pars_agg, starting_values, "FishLen_discard_corr_pars_agg")

  # Dispersion parameters for the population fishery age comps
  input_list$par$ln_FishAge_discard_pop_theta <- array(0, dim = c(n_pop, n_regions, n_sexes, n_fish_fleets))
  input_list$par$ln_FishAge_discard_pop_theta <- use_starting_value(input_list$par$ln_FishAge_discard_pop_theta, starting_values, "ln_FishAge_discard_pop_theta")

  # logistic normal correlation parameters for population fishery age comps
  input_list$par$FishAge_discard_pop_corr_pars <- array(0.01, dim = c(n_pop,n_regions, n_sexes, n_fish_fleets, 2))
  input_list$par$FishAge_discard_pop_corr_pars <- use_starting_value(input_list$par$FishAge_discard_pop_corr_pars, starting_values, "FishAge_discard_pop_corr_pars")

  # aggregated population pars
  input_list$par$ln_FishAge_discard_pop_theta_agg <- array(0, dim = c(n_pop,n_fish_fleets))
  input_list$par$ln_FishAge_discard_pop_theta_agg <- use_starting_value(input_list$par$ln_FishAge_discard_pop_theta_agg, starting_values, "ln_FishAge_discard_pop_theta_agg")

  # aggregated population correlation parameters
  input_list$par$FishAge_discard_pop_corr_pars_agg <- array(0.01, dim = c(n_pop,n_fish_fleets))
  input_list$par$FishAge_discard_pop_corr_pars_agg <- use_starting_value(input_list$par$FishAge_discard_pop_corr_pars_agg, starting_values, "FishAge_discard_pop_corr_pars_agg")

  # Dispersion parameters for population fishery length comps
  input_list$par$ln_FishLen_discard_pop_theta <- array(0, dim = c(n_pop,n_regions, n_sexes, n_fish_fleets))
  input_list$par$ln_FishLen_discard_pop_theta <- use_starting_value(input_list$par$ln_FishLen_discard_pop_theta, starting_values, "ln_FishLen_discard_pop_theta")

  # logistic normal correlation parameters for population fishery length comps
  input_list$par$FishLen_discard_pop_corr_pars <- array(0.01, dim = c(n_pop,n_regions, n_sexes, n_fish_fleets, 2))
  input_list$par$FishLen_discard_pop_corr_pars <- use_starting_value(input_list$par$FishLen_discard_pop_corr_pars, starting_values, "FishLen_discard_pop_corr_pars")

  # aggregated population pars
  input_list$par$ln_FishLen_discard_pop_theta_agg <- array(0, dim = c(n_pop,n_fish_fleets))
  input_list$par$ln_FishLen_discard_pop_theta_agg <- use_starting_value(input_list$par$ln_FishLen_discard_pop_theta_agg, starting_values, "ln_FishLen_discard_pop_theta_agg")

  input_list$par$FishLen_discard_pop_corr_pars_agg <- array(0.01, dim = c(n_pop, n_fish_fleets))
  input_list$par$FishLen_discard_pop_corr_pars_agg <- use_starting_value(input_list$par$FishLen_discard_pop_corr_pars_agg, starting_values, "FishLen_discard_pop_corr_pars_agg")

  # Mapping Options ---------------------------------------------------------

  input_list <- do_comp_theta_mapping(input_list, comp_prefix = "FishAge", discard = TRUE)
  input_list <- do_comp_theta_mapping(input_list, comp_prefix = "FishLen", discard = TRUE)
  input_list <- do_comp_corr_pars_mapping(input_list, comp_prefix = "FishAge", discard = TRUE)
  input_list <- do_comp_corr_pars_mapping(input_list, comp_prefix = "FishLen", discard = TRUE)

  input_list <- do_comp_theta_mapping(input_list, comp_prefix = "FishAge", discard = TRUE, has_pop = TRUE)
  input_list <- do_comp_theta_mapping(input_list, comp_prefix = "FishLen", discard = TRUE, has_pop = TRUE)
  input_list <- do_comp_corr_pars_mapping(input_list, comp_prefix = "FishAge", discard = TRUE, has_pop = TRUE)
  input_list <- do_comp_corr_pars_mapping(input_list, comp_prefix = "FishLen", discard = TRUE, has_pop = TRUE)

  # Print Messages ----------------------------------------------------------
  if(input_list$verbose) {
    for(msg in messages_list) {
      message(msg)
    } # end msg loop
  }

  return(input_list)

} # end function

#' Set up fishery indices and composition data
#'
#' Sets up the observed fishery indices, retained and discard age and length compositions,
#' and conditional age-at-length data, for both the pooled and population-specific data
#' sources, with their likelihoods, overdispersion parameters and mapping. Input sample
#' sizes left as \code{NULL} are summed from the observed compositions each year. Call after
#' \code{\link{Setup_Mod_Catch_and_F}}.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param ObsFishIdx Observed fishery index
#'   \code{[n_regions x n_years x n_seas x n_fish_fleets]} (required).
#' @param ObsFishIdx_SE Standard errors for \code{ObsFishIdx}, with the same dimensions
#'   (required), on the log scale for a lognormal index.
#' @param sigmaFishIdx_spec How the fishery index observation error is estimated, one value
#'   per fleet (default = \code{"fix"}). Options:
#'   \itemize{
#'     \item \code{"fix"} (\code{0}): Reported standard errors used as given
#'     \item \code{"est_additive"} (\code{1}): An estimated component added to the reported
#'       standard errors
#'     \item \code{"est_quadrature"} (\code{2}): An estimated component added in quadrature
#'     \item \code{"est_replace"} (\code{3}): An estimated value in place of the reported
#'       standard errors
#'   }
#'   An estimated component is confounded with a likelihood weight (see
#'   \code{\link{Setup_Mod_Weighting}}), and cannot be used with a multivariate normal
#'   index.
#' @param sigmaFishIdx_map Groups of fleets that share one \code{ln_sigmaFishIdx} parameter,
#'   length \code{n_fish_fleets}, where fleets with the same value share a parameter and
#'   \code{NA} is fixed at its starting value (default = \code{NULL}, one parameter per
#'   fleet).
#' @param sigmaFishIdx_pop_spec How the population-specific fishery index observation error
#'   is estimated, with the same options as \code{sigmaFishIdx_spec}
#'   (default = \code{"fix"}).
#' @param sigmaFishIdx_pop_map Groups of fleets that share one \code{ln_sigmaFishIdx_pop}
#'   parameter, as in \code{sigmaFishIdx_map} (default = \code{NULL}, one parameter per
#'   fleet).
#' @param ObsFishIdx_pop Observed population-specific fishery index \code{[n_pop x n_regions
#'   x n_years x n_seas x n_fish_fleets]} (default = \code{NULL}).
#' @param ObsFishIdx_pop_SE Standard errors for \code{ObsFishIdx_pop}, with the same
#'   dimensions (default = \code{NULL}).
#' @param UseFishIdx_pop Indicator for whether to fit each population-specific index
#'   observation \code{[n_pop x n_regions x n_years x n_seas x n_fish_fleets]}
#'   (default = all \code{0}).
#' @param fish_idx_type Index units for each fleet (required). Options:
#'   \itemize{
#'     \item \code{"abd"} (\code{0}): Abundance
#'     \item \code{"biom"} (\code{1}): Biomass
#'     \item \code{"none"} (\code{999}): No index
#'   }
#'   The index is computed from the mean numbers available over the season,
#'   \eqn{N (1 - e^{-Z}) / Z}, times the fleet's selectivity and retention, so there is no
#'   timing within the season to set.
#' @param FishLenComps_sel Whether length-based selectivity is applied at age or at length,
#'   for each fleet (default = \code{"age"} for every fleet). Options:
#'   \itemize{
#'     \item \code{"age"} (\code{0}): Selectivity applied at age, then fish are spread over
#'       lengths
#'     \item \code{"length"} (\code{1}): Fish spread over lengths first, then selectivity
#'       applied at length, so the longer fish of an age are selected more often
#'   }
#'   Requires length-based fishery selectivity, and uses the fleet's own age-length key at
#'   mid season.
#' @param fish_waa_selected Indicator for whether the fleet's catch biomass uses the mean
#'   weight of the fish it catches at each age,
#'   \eqn{\sum_l P(l \mid a) s(l) w(l) / \sum_l P(l \mid a) s(l)}, rather than the
#'   population mean weight, for each fleet (default = \code{0} for every fleet). Requires
#'   weight at age from a growth model and length-based fishery selectivity. With length-based
#'   retention, \eqn{s(l)} is multiplied by the share retained at each length for the landed
#'   fish, and by the share thrown back for the discarded fish. Under \code{0}, landed and
#'   discarded fish of an age weigh the same.
#' @param UseFishIdx Indicator for whether to fit each index observation
#'   \code{[n_regions x n_years x n_seas x n_fish_fleets]} (required).
#' @param ObsFishAgeComps Observed fishery age compositions \code{[n_regions x n_years x
#'   n_seas x n_obs_ages x n_sexes x n_fish_fleets]} (required), as counts or proportions
#'   (with proportions, supply \code{ISS_FishAgeComps}). Ages are the observed ages of the
#'   ageing error matrix.
#' @param UseFishAgeComps Indicator for whether to fit each age composition
#'   \code{[n_regions x n_years x n_seas x n_fish_fleets]} (required).
#' @param ISS_FishAgeComps Input sample sizes for the age compositions \code{[n_regions x
#'   n_years x n_seas x n_sexes x n_fish_fleets]} (default = \code{NULL}, summed from
#'   \code{ObsFishAgeComps} following the composition type).
#' @param ObsFishLenComps Observed fishery length compositions \code{[n_regions x n_years x
#'   n_seas x n_lens x n_sexes x n_fish_fleets]} (required), where the length bins are the
#'   model's, or the columns of \code{LenBinMap} when given. Only checked when
#'   \code{fit_lengths = 1}.
#' @param UseFishLenComps Indicator for whether to fit each length composition
#'   \code{[n_regions x n_years x n_seas x n_fish_fleets]} (required).
#' @param ISS_FishLenComps Input sample sizes for the length compositions \code{[n_regions x
#'   n_years x n_seas x n_sexes x n_fish_fleets]} (default = \code{NULL}, summed from
#'   \code{ObsFishLenComps} following the composition type).
#' @param FishAgeComps_LikeType Likelihood for the age compositions, one value per fleet
#'   (required). Options:
#'   \itemize{
#'     \item \code{"none"} (\code{999}): Not fit
#'     \item \code{"Multinomial"} (\code{0}): Multinomial
#'     \item \code{"Dirichlet-Multinomial"} (\code{1}): Dirichlet-multinomial
#'     \item \code{"iid-Logistic-Normal"} (\code{2}): Logistic normal, iid
#'     \item \code{"1d-Logistic-Normal"} (\code{3}): Logistic normal, AR1 across bins
#'     \item \code{"2d-Logistic-Normal"} (\code{4}): Logistic normal, AR1 across bins and
#'       correlated across sexes
#'     \item \code{"iid-Logistic-Normal-miss0"} (\code{5}),
#'       \code{"1d-Logistic-Normal-miss0"} (\code{6}), \code{"2d-Logistic-Normal-miss0"}
#'       (\code{7}): The logistic normal forms with empty bins dropped
#'   }
#'   The \code{miss0} forms drop empty bins (rather than adding \code{addtocomp}) and divide
#'   their sd by the square root of the input sample size, and one-step-ahead residuals are
#'   not available for them. The 2d forms need compositions joint across sexes
#'   (\code{"spltRjntS"}).
#' @param FishLenComps_LikeType Likelihood for the length compositions, with the same
#'   options as \code{FishAgeComps_LikeType} (required).
#' @param FishAgeComps_Type Age composition type by year and fleet, given as
#'   \code{"<type>_Year_x-y_Fleet_f"}, where \code{x} and \code{y} are year indices and
#'   \code{y} may be \code{"terminal"} (required). Options:
#'   \itemize{
#'     \item \code{"agg"}: Aggregated across regions and sexes
#'     \item \code{"spltRspltS"}: Split by region and sex
#'     \item \code{"spltRjntS"}: Split by region, joint across sexes
#'     \item \code{"none"}: Not fit
#'   }
#'   For example, \code{c("spltRjntS_Year_1-10_Fleet_1", "agg_Year_11-terminal_Fleet_1")}.
#'   Every year of every fleet must be covered.
#' @param FishLenComps_Type Length composition type by year and fleet, in the same form as
#'   \code{FishAgeComps_Type} (required).
#' @param ObsFishAgeComps_pop Observed population-specific fishery age compositions
#'   \code{[n_pop x n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_fish_fleets]}
#'   (default = \code{NULL}). Required when any \code{UseFishAgeComps_pop = 1}.
#' @param UseFishAgeComps_pop Indicator for whether to fit each population-specific age
#'   composition \code{[n_pop x n_regions x n_years x n_seas x n_fish_fleets]}
#'   (default = all \code{0}).
#' @param ISS_FishAgeComps_pop Input sample sizes for the population-specific age
#'   compositions \code{[n_pop x n_regions x n_years x n_seas x n_sexes x n_fish_fleets]}
#'   (default = \code{NULL}, summed from \code{ObsFishAgeComps_pop}).
#' @param ObsFishLenComps_pop Observed population-specific fishery length compositions
#'   \code{[n_pop x n_regions x n_years x n_seas x n_lens x n_sexes x n_fish_fleets]}
#'   (default = \code{NULL}). Required when \code{fit_lengths = 1} and any
#'   \code{UseFishLenComps_pop = 1}.
#' @param UseFishLenComps_pop Indicator for whether to fit each population-specific length
#'   composition \code{[n_pop x n_regions x n_years x n_seas x n_fish_fleets]}
#'   (default = all \code{0}).
#' @param ISS_FishLenComps_pop Input sample sizes for the population-specific length
#'   compositions \code{[n_pop x n_regions x n_years x n_seas x n_sexes x n_fish_fleets]}
#'   (default = \code{NULL}, summed from \code{ObsFishLenComps_pop}).
#' @param FishAgeComps_pop_LikeType Likelihood for the population-specific age compositions,
#'   with the same options as \code{FishAgeComps_LikeType} (default = \code{"none"} for
#'   every fleet).
#' @param FishLenComps_pop_LikeType Likelihood for the population-specific length
#'   compositions, with the same options as \code{FishAgeComps_LikeType}
#'   (default = \code{"none"} for every fleet).
#' @param FishAgeComps_pop_Type Population-specific age composition type, in the same form
#'   as \code{FishAgeComps_Type} (default = \code{"none"} for every fleet and year).
#' @param FishLenComps_pop_Type Population-specific length composition type, in the same
#'   form as \code{FishAgeComps_Type} (default = \code{"none"} for every fleet and year).
#' @param fish_idx_ages Ages that contribute to each fleet's index, as a list with one
#'   element per fleet (age indices, or \code{NULL} for all ages) or an array
#'   \code{[n_ages x n_fish_fleets]} of 0/1 weights (default = \code{NULL}, all ages). The
#'   compositions are not affected.
#' @param FishAgeComps_bins Age bins each fleet's age compositions are fit over, as a list
#'   with one element per fleet (bin indices, or \code{NULL} for all bins) or an array
#'   \code{[n_obs_ages x n_fish_fleets]} of 0/1 weights (default = \code{NULL}, all bins).
#'   Bins are the observed ages, after any ageing error. The observed and expected
#'   compositions are both renormalized over the bins kept, and each fleet must keep at
#'   least two bins. For compositions joint across sexes, the bins are dropped from each
#'   sex, so the sex ratio is the ratio within the bins kept.
#' @param FishLenComps_bins Length bins each fleet's length compositions are fit over, as in
#'   \code{FishAgeComps_bins} (default = \code{NULL}, all bins). Bins are the observed
#'   length bins, after any \code{LenBinMap}.
#' @param Fish_caal_bins Age bins each fleet's conditional age-at-length data are fit over,
#'   as in \code{FishAgeComps_bins} and applied to every length bin (default = \code{NULL},
#'   all bins).
#' @param FishAgeComps_pop_bins Age bins each fleet's population-specific age compositions
#'   are fit over, as in \code{FishAgeComps_bins} (default = \code{NULL}, all bins).
#' @param FishLenComps_pop_bins Length bins each fleet's population-specific length
#'   compositions are fit over, as in \code{FishLenComps_bins} (default = \code{NULL}, all
#'   bins).
#' @param FishIdx_LikeType Likelihood for each fleet's index (default = \code{"lognormal"}
#'   for every fleet). Options:
#'   \itemize{
#'     \item \code{"lognormal"} (\code{0}): Lognormal, with standard errors on the log scale
#'     \item \code{"normal"} (\code{1}): Normal, on the arithmetic scale
#'     \item \code{"mvn"} (\code{2}): Multivariate normal on the arithmetic scale, with a
#'       fixed covariance from \code{FishIdx_Cov}
#'   }
#'   One-step-ahead residuals are only available for lognormal fleets. The
#'   population-specific index uses the same likelihood, except under \code{"mvn"}, where it
#'   stays lognormal.
#' @param FishIdx_seas_Type Whether the fishery index is fit by season or once a year in a
#'   seasonal model, one value for all fleets or one per fleet (default = \code{NULL},
#'   \code{"spltSeas"} for every fleet). Options:
#'   \itemize{
#'     \item \code{"spltSeas"} (\code{0}): Fit in the season of the observation
#'     \item \code{"aggSeas"} (\code{1}): Prediction summed over the seasons of the year and
#'       fit to one observation
#'   }
#'   Under \code{"aggSeas"}, the observation sits in one season, and only that season can be
#'   turned on in each region and year of the matching \code{Use} array. The same options
#'   apply to the other \code{_seas_Type} arguments.
#' @param FishIdx_pop_seas_Type Whether the population-specific fishery index is fit by
#'   season or once a year, with the same options as \code{FishIdx_seas_Type}
#'   (default = \code{NULL}, \code{"spltSeas"}).
#' @param FishAgeComps_seas_Type Whether the fishery age compositions are fit by season or
#'   once a year, with the same options as \code{FishIdx_seas_Type} (default = \code{NULL},
#'   \code{"spltSeas"}).
#' @param FishAgeComps_pop_seas_Type Whether the population-specific fishery age
#'   compositions are fit by season or once a year, with the same options as
#'   \code{FishIdx_seas_Type} (default = \code{NULL}, \code{"spltSeas"}).
#' @param FishLenComps_seas_Type Whether the fishery length compositions are fit by season
#'   or once a year, with the same options as \code{FishIdx_seas_Type}
#'   (default = \code{NULL}, \code{"spltSeas"}).
#' @param FishLenComps_pop_seas_Type Whether the population-specific fishery length
#'   compositions are fit by season or once a year, with the same options as
#'   \code{FishIdx_seas_Type} (default = \code{NULL}, \code{"spltSeas"}).
#' @param FishAgeComps_discard_seas_Type Whether the discard age compositions are fit by
#'   season or once a year, with the same options as \code{FishIdx_seas_Type}
#'   (default = \code{NULL}, \code{"spltSeas"}).
#' @param FishAgeComps_discard_pop_seas_Type Whether the population-specific discard age
#'   compositions are fit by season or once a year, with the same options as
#'   \code{FishIdx_seas_Type} (default = \code{NULL}, \code{"spltSeas"}).
#' @param FishLenComps_discard_seas_Type Whether the discard length compositions are fit by
#'   season or once a year, with the same options as \code{FishIdx_seas_Type}
#'   (default = \code{NULL}, \code{"spltSeas"}).
#' @param FishLenComps_discard_pop_seas_Type Whether the population-specific discard length
#'   compositions are fit by season or once a year, with the same options as
#'   \code{FishIdx_seas_Type} (default = \code{NULL}, \code{"spltSeas"}).
#' @param FishIdx_Cov Fixed covariance matrices for \code{"mvn"} fleets, as a list with one
#'   element per fleet (\code{NULL} for other fleets) (default = \code{NULL}). Each matrix
#'   is square, with one row per fitted observation, ordered as they appear in that fleet's
#'   \code{UseFishIdx} (region varying fastest, then year, then season).
#' @param FishIdx_Corr Correlation between any two index observations of each \code{"mvn"}
#'   fleet \code{[n_fish_fleets]}, from 0 to less than 1, and \code{NA} for fleets that use
#'   \code{FishIdx_Cov} (default = \code{NULL}). The covariance is built from this and
#'   \code{ObsFishIdx_SE}, on the arithmetic scale.
#' @param ObsFish_caal Observed conditional age-at-length \code{[n_regions x n_years x
#'   n_seas x n_caal_lens x n_obs_ages x n_sexes x n_fish_fleets]} (default = \code{NULL},
#'   no CAAL data). Each length row is the age composition of the fish aged from that length
#'   bin.
#' @param UseFish_caal Indicator for whether to fit each length bin \code{[n_regions x
#'   n_years x n_seas x n_caal_lens x n_fish_fleets]} (default = \code{NULL}). Length bins
#'   with no aged fish are skipped.
#' @param ISS_Fish_caal Input sample sizes, the number of fish aged in each length bin
#'   \code{[n_regions x n_years x n_seas x n_caal_lens x n_sexes x n_fish_fleets]}
#'   (default = \code{NULL}, summed from \code{ObsFish_caal}).
#' @param Fish_caal_LikeType Likelihood for the conditional age-at-length data, one value
#'   per fleet (default = \code{"none"} for every fleet). Options:
#'   \itemize{
#'     \item \code{"none"} (\code{999}): Not fit
#'     \item \code{"Multinomial"} (\code{0}): Multinomial
#'     \item \code{"Dirichlet-Multinomial"} (\code{1}): Dirichlet-multinomial
#'   }
#'   The logistic normal forms are not available, since each length bin's age sample is
#'   generally small with many zeros.
#' @param Fish_caal_Type Conditional age-at-length composition type, in the same form as
#'   \code{FishAgeComps_Type} (default = \code{"none"} for every fleet and year).
#' @param ObsFishAgeComps_discard Observed discard age compositions \code{[n_regions x
#'   n_years x n_seas x n_obs_ages x n_sexes x n_fish_fleets]} (default = all \code{0}).
#' @param UseFishAgeComps_discard Indicator for whether to fit each discard age composition
#'   \code{[n_regions x n_years x n_seas x n_fish_fleets]} (default = all \code{0}).
#' @param ISS_FishAgeComps_discard Input sample sizes for the discard age compositions
#'   \code{[n_regions x n_years x n_seas x n_sexes x n_fish_fleets]} (default = \code{NULL},
#'   summed from \code{ObsFishAgeComps_discard}).
#' @param ObsFishLenComps_discard Observed discard length compositions \code{[n_regions x
#'   n_years x n_seas x n_lens x n_sexes x n_fish_fleets]} (default = all \code{0}).
#' @param UseFishLenComps_discard Indicator for whether to fit each discard length
#'   composition \code{[n_regions x n_years x n_seas x n_fish_fleets]}
#'   (default = all \code{0}).
#' @param ISS_FishLenComps_discard Input sample sizes for the discard length compositions
#'   \code{[n_regions x n_years x n_seas x n_sexes x n_fish_fleets]} (default = \code{NULL},
#'   summed from \code{ObsFishLenComps_discard}).
#' @param FishAgeComps_discard_LikeType Likelihood for the discard age compositions, with
#'   the same options as \code{FishAgeComps_LikeType} (default = \code{"none"} for every
#'   fleet).
#' @param FishLenComps_discard_LikeType Likelihood for the discard length compositions, with
#'   the same options as \code{FishAgeComps_LikeType} (default = \code{"none"} for every
#'   fleet).
#' @param FishAgeComps_discard_Type Discard age composition type, in the same form as
#'   \code{FishAgeComps_Type} (default = \code{"none"} for every fleet and year).
#' @param FishLenComps_discard_Type Discard length composition type, in the same form as
#'   \code{FishAgeComps_Type} (default = \code{"none"} for every fleet and year).
#' @param ObsFishAgeComps_discard_pop Observed population-specific discard age compositions
#'   \code{[n_pop x n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_fish_fleets]}
#'   (default = \code{NULL}).
#' @param UseFishAgeComps_discard_pop Indicator for whether to fit each population-specific
#'   discard age composition \code{[n_pop x n_regions x n_years x n_seas x n_fish_fleets]}
#'   (default = all \code{0}).
#' @param ISS_FishAgeComps_discard_pop Input sample sizes for the population-specific
#'   discard age compositions \code{[n_pop x n_regions x n_years x n_seas x n_sexes x
#'   n_fish_fleets]} (default = \code{NULL}, summed from
#'   \code{ObsFishAgeComps_discard_pop}).
#' @param ObsFishLenComps_discard_pop Observed population-specific discard length
#'   compositions \code{[n_pop x n_regions x n_years x n_seas x n_lens x n_sexes x
#'   n_fish_fleets]} (default = \code{NULL}).
#' @param UseFishLenComps_discard_pop Indicator for whether to fit each population-specific
#'   discard length composition \code{[n_pop x n_regions x n_years x n_seas x
#'   n_fish_fleets]} (default = all \code{0}).
#' @param ISS_FishLenComps_discard_pop Input sample sizes for the population-specific
#'   discard length compositions \code{[n_pop x n_regions x n_years x n_seas x n_sexes x
#'   n_fish_fleets]} (default = \code{NULL}, summed from
#'   \code{ObsFishLenComps_discard_pop}).
#' @param FishAgeComps_discard_pop_LikeType Likelihood for the population-specific discard
#'   age compositions, with the same options as \code{FishAgeComps_LikeType}
#'   (default = \code{"none"} for every fleet).
#' @param FishLenComps_discard_pop_LikeType Likelihood for the population-specific discard
#'   length compositions, with the same options as \code{FishAgeComps_LikeType}
#'   (default = \code{"none"} for every fleet).
#' @param FishAgeComps_discard_pop_Type Population-specific discard age composition type, in
#'   the same form as \code{FishAgeComps_Type} (default = \code{"none"} for every fleet and
#'   year).
#' @param FishLenComps_discard_pop_Type Population-specific discard length composition type,
#'   in the same form as \code{FishAgeComps_Type} (default = \code{"none"} for every fleet
#'   and year).
#' @param ... Starting values for the overdispersion and correlation parameters.
#'
#' @return Updated \code{input_list} with fishery index and composition data, parameters and
#'   mapping.
#'
#' @export Setup_Mod_FishIdx_and_Comps
#' @importFrom stringr str_detect
#' @family Model Setup
Setup_Mod_FishIdx_and_Comps <- function(input_list,
                                        ObsFishIdx,
                                        ObsFishIdx_SE,
                                        sigmaFishIdx_spec = "fix",
                                        sigmaFishIdx_map = NULL,
                                        sigmaFishIdx_pop_spec = "fix",
                                        sigmaFishIdx_pop_map = NULL,
                                        ObsFishIdx_pop = NULL,
                                        ObsFishIdx_pop_SE = NULL,
                                        UseFishIdx_pop = array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_fish_fleets)),
                                        fish_idx_type,
                                        FishLenComps_sel = rep("age", input_list$data$n_fish_fleets),
                                        fish_waa_selected = rep(0, input_list$data$n_fish_fleets),
                                        UseFishIdx,

                                        # Retained Compositions
                                        ObsFishAgeComps,
                                        UseFishAgeComps,
                                        ISS_FishAgeComps = NULL,
                                        ObsFishLenComps,
                                        UseFishLenComps,
                                        ISS_FishLenComps = NULL,
                                        FishAgeComps_LikeType,
                                        FishLenComps_LikeType,
                                        FishAgeComps_Type,
                                        FishLenComps_Type,
                                        ObsFishAgeComps_pop = NULL,
                                        UseFishAgeComps_pop = array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_fish_fleets)),
                                        ISS_FishAgeComps_pop = NULL,
                                        ObsFishLenComps_pop = NULL,
                                        UseFishLenComps_pop = array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_fish_fleets)),
                                        ISS_FishLenComps_pop = NULL,
                                        FishAgeComps_pop_LikeType = rep("none", input_list$data$n_fish_fleets),
                                        FishLenComps_pop_LikeType = rep("none", input_list$data$n_fish_fleets),
                                        FishAgeComps_pop_Type = paste("none_Year_1-terminal_Fleet_", 1:input_list$data$n_fish_fleets, sep = ''),
                                        FishLenComps_pop_Type = paste("none_Year_1-terminal_Fleet_", 1:input_list$data$n_fish_fleets, sep = ''),
                                        fish_idx_ages = NULL,
                                        FishAgeComps_bins = NULL,
                                        FishLenComps_bins = NULL,
                                        Fish_caal_bins = NULL,
                                        FishAgeComps_pop_bins = NULL,
                                        FishLenComps_pop_bins = NULL,
                                        FishIdx_LikeType = rep("lognormal", input_list$data$n_fish_fleets),
                                        FishIdx_seas_Type = NULL,
                                        FishIdx_pop_seas_Type = NULL,
                                        FishAgeComps_seas_Type = NULL,
                                        FishAgeComps_pop_seas_Type = NULL,
                                        FishLenComps_seas_Type = NULL,
                                        FishLenComps_pop_seas_Type = NULL,
                                        FishAgeComps_discard_seas_Type = NULL,
                                        FishAgeComps_discard_pop_seas_Type = NULL,
                                        FishLenComps_discard_seas_Type = NULL,
                                        FishLenComps_discard_pop_seas_Type = NULL,
                                        FishIdx_Cov = NULL,
                                        FishIdx_Corr = NULL,

                                        # Conditional Age-at-Length
                                        ObsFish_caal = NULL,
                                        UseFish_caal = NULL,
                                        ISS_Fish_caal = NULL,
                                        Fish_caal_LikeType = rep("none", input_list$data$n_fish_fleets),
                                        Fish_caal_Type = paste("none_Year_1-terminal_Fleet_", 1:input_list$data$n_fish_fleets, sep = ''),

                                        # Discard Compositions (forwarded to Setup_Mod_Discard_Comps)
                                        ObsFishAgeComps_discard = array(0, dim = c(input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, length(input_list$data$ages), input_list$data$n_sexes, input_list$data$n_fish_fleets)),
                                        UseFishAgeComps_discard = array(0, dim = c(input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_fish_fleets)),
                                        ISS_FishAgeComps_discard = NULL,
                                        ObsFishLenComps_discard = array(0, dim = c(input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, obs_len_bins(input_list), input_list$data$n_sexes, input_list$data$n_fish_fleets)),
                                        UseFishLenComps_discard = array(0, dim = c(input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_fish_fleets)),
                                        ISS_FishLenComps_discard = NULL,
                                        FishAgeComps_discard_LikeType = rep("none", input_list$data$n_fish_fleets),
                                        FishLenComps_discard_LikeType = rep("none", input_list$data$n_fish_fleets),
                                        FishAgeComps_discard_Type = paste("none_Year_1-terminal_Fleet_", 1:input_list$data$n_fish_fleets, sep = ''),
                                        FishLenComps_discard_Type = paste("none_Year_1-terminal_Fleet_", 1:input_list$data$n_fish_fleets, sep = ''),
                                        ObsFishAgeComps_discard_pop = NULL,
                                        UseFishAgeComps_discard_pop = array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_fish_fleets)),
                                        ISS_FishAgeComps_discard_pop = NULL,
                                        ObsFishLenComps_discard_pop = NULL,
                                        UseFishLenComps_discard_pop = array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_fish_fleets)),
                                        ISS_FishLenComps_discard_pop = NULL,
                                        FishAgeComps_discard_pop_LikeType = rep("none", input_list$data$n_fish_fleets),
                                        FishLenComps_discard_pop_LikeType = rep("none", input_list$data$n_fish_fleets),
                                        FishAgeComps_discard_pop_Type = paste("none_Year_1-terminal_Fleet_", 1:input_list$data$n_fish_fleets, sep = ''),
                                        FishLenComps_discard_pop_Type = paste("none_Year_1-terminal_Fleet_", 1:input_list$data$n_fish_fleets, sep = ''),
                                        ...
                                        ) {

  messages_list <<- character(0) # string to attach to for printing messages
  starting_values <- list(...)
  if(input_list$store_config) input_list$config$Setup_Mod_FishIdx_and_Comps <- mget(names(formals()))[-1]

  # model dimensions
  n_pop <- input_list$data$n_pop
  n_regions <- input_list$data$n_regions
  n_yrs <- length(input_list$data$years)
  n_seas <- input_list$data$n_seas
  n_sexes <- input_list$data$n_sexes
  n_fish_fleets <- input_list$data$n_fish_fleets

  # options can be names or integer codes, so codes become names here
  fish_idx_type <- convert_to_name(fish_idx_type, c(abd = 0, biom = 1, none = 999), "fish_idx_type")
  FishAgeComps_LikeType <- convert_to_name(FishAgeComps_LikeType, comp_like_type_codes, "FishAgeComps_LikeType")
  FishLenComps_LikeType <- convert_to_name(FishLenComps_LikeType, comp_like_type_codes, "FishLenComps_LikeType")
  FishAgeComps_pop_LikeType <- convert_to_name(FishAgeComps_pop_LikeType, comp_like_type_codes, "FishAgeComps_pop_LikeType")
  FishLenComps_pop_LikeType <- convert_to_name(FishLenComps_pop_LikeType, comp_like_type_codes, "FishLenComps_pop_LikeType")
  Fish_caal_LikeType <- convert_to_name(Fish_caal_LikeType, comp_like_type_codes, "Fish_caal_LikeType")
  FishLenComps_sel <- convert_to_name(FishLenComps_sel, c(age = 0, length = 1), "FishLenComps_sel")

  # Input Validation ---------------------------------------------------------

  # Fishery indices
  check_data_dimensions(
    ObsFishIdx,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_fish_fleets = n_fish_fleets,
    what = 'ObsFishIdx'
  )
  check_data_dimensions(
    ObsFishIdx_SE,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_fish_fleets = n_fish_fleets,
    what = 'ObsFishIdx_SE'
  )
  check_data_dimensions(
    UseFishIdx,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_fish_fleets = n_fish_fleets,
    what = 'UseFishIdx'
  )

  if(any(UseFishIdx_pop == 1)) {
    check_data_dimensions(
      ObsFishIdx_pop,
      n_pop = n_pop,
      n_regions = n_regions,
      n_years = n_yrs,
      n_seas = n_seas,
      n_fish_fleets = n_fish_fleets,
      what = 'ObsFishIdx_pop'
    )
    check_data_dimensions(
      ObsFishIdx_pop_SE,
      n_pop = n_pop,
      n_regions = n_regions,
      n_years = n_yrs,
      n_seas = n_seas,
      n_fish_fleets = n_fish_fleets,
      what = 'ObsFishIdx_pop_SE'
    )
    check_data_dimensions(
      UseFishIdx_pop,
      n_pop = n_pop,
      n_regions = n_regions,
      n_years = n_yrs,
      n_seas = n_seas,
      n_fish_fleets = n_fish_fleets,
      what = 'UseFishIdx_pop'
    )
  }

  if(!all(fish_idx_type %in% c("biom", "abd", "none"))) stop("Invalid specification for fish_idx_type. Should be either abd, biom, or none")

  # Fishery compositions
  check_data_dimensions(
    ObsFishAgeComps,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'ObsFishAgeComps'
  )
  check_data_dimensions(
    UseFishAgeComps,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_fish_fleets = n_fish_fleets,
    what = 'UseFishAgeComps'
  )
  check_data_dimensions(
    UseFishLenComps,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_fish_fleets = n_fish_fleets,
    what = 'UseFishLenComps'
  )
  if(input_list$data$fit_lengths == 1) check_data_dimensions(
    ObsFishLenComps,
    n_regions = n_regions,
    n_seas = n_seas,
    n_years = n_yrs,
    n_lens = obs_len_bins(input_list),
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'ObsFishLenComps'
  )
  if(!is.null(ISS_FishAgeComps)) check_data_dimensions(
    ISS_FishAgeComps,
    n_regions = n_regions,
    n_seas = n_seas,
    n_years = n_yrs,
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'ISS_FishAgeComps'
  )
  if(!is.null(ISS_FishLenComps)) check_data_dimensions(
    ISS_FishLenComps,
    n_regions = n_regions,
    n_seas = n_seas,
    n_years = n_yrs,
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'ISS_FishLenComps'
  )
  check_data_dimensions(FishAgeComps_LikeType, n_fish_fleets = n_fish_fleets, what = 'FishAgeComps_LikeType')
  check_data_dimensions(FishLenComps_LikeType, n_fish_fleets = n_fish_fleets, what = 'FishLenComps_LikeType')
  check_comp_like_type(FishAgeComps_LikeType, "FishAgeComps_LikeType")
  check_comp_like_type(FishLenComps_LikeType, "FishLenComps_LikeType")

   # Fishery compositions (population-specific)
  if(any(UseFishAgeComps_pop == 1)) check_data_dimensions(
    ObsFishAgeComps_pop,
    n_pop = n_pop,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'ObsFishAgeComps_pop'
  )
  check_data_dimensions(
    UseFishAgeComps_pop,
    n_pop = n_pop,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_fish_fleets = n_fish_fleets,
    what = 'UseFishAgeComps_pop'
  )
  check_data_dimensions(
    UseFishLenComps_pop,
    n_pop = n_pop,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_fish_fleets = n_fish_fleets,
    what = 'UseFishLenComps_pop'
  )
  if(input_list$data$fit_lengths == 1 && any(UseFishLenComps_pop == 1)) check_data_dimensions(
    ObsFishLenComps_pop,
    n_pop = n_pop,
    n_regions = n_regions,
    n_seas = n_seas,
    n_years = n_yrs,
    n_lens = obs_len_bins(input_list),
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'ObsFishLenComps_pop'
  )
  if(!is.null(ISS_FishAgeComps_pop)) check_data_dimensions(
    ISS_FishAgeComps_pop,
    n_pop = n_pop,
    n_regions = n_regions,
    n_seas = n_seas,
    n_years = n_yrs,
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'ISS_FishAgeComps_pop'
  )
  if(!is.null(ISS_FishLenComps_pop)) check_data_dimensions(
    ISS_FishLenComps_pop,
    n_pop = n_pop,
    n_regions = n_regions,
    n_seas = n_seas,
    n_years = n_yrs,
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'ISS_FishLenComps_pop'
  )
  check_data_dimensions(FishAgeComps_pop_LikeType, n_fish_fleets = n_fish_fleets, what = 'FishAgeComps_pop_LikeType')
  check_data_dimensions(FishLenComps_pop_LikeType, n_fish_fleets = n_fish_fleets, what = 'FishLenComps_pop_LikeType')
  check_comp_like_type(FishAgeComps_pop_LikeType, "FishAgeComps_pop_LikeType")
  check_comp_like_type(FishLenComps_pop_LikeType, "FishLenComps_pop_LikeType")

  # checking to make sure defaults are not applied
  if(any(UseFishAgeComps_pop == 1)) {
    if(is.null(ObsFishAgeComps_pop)) stop("ObsFishAgeComps_pop is NULL, but UseFishAgeComps_pop contains 1s!")
    if(any(str_detect(FishAgeComps_pop_LikeType, "none"))) warning("FishAgeComps_pop_LikeType has nones, but UseFishAgeComps_pop contains 1s! Please verify!")
    if(any(str_detect(FishAgeComps_pop_Type, "none"))) warning("FishAgeComps_pop_Type has nones, but UseFishAgeComps_pop contains 1s! Please verify!")
  }

  if(any(UseFishLenComps_pop == 1)) {
    if(is.null(ObsFishLenComps_pop)) stop("ObsFishLenComps_pop is NULL, but UseFishLenComps_pop contains 1s!")
    if(any(str_detect(FishLenComps_pop_LikeType, "none"))) warning("FishLenComps_pop_LikeType has nones, but UseFishAgeComps_pop contains 1s! Please verify!")
    if(any(str_detect(FishLenComps_pop_Type, "none"))) warning("FishLenComps_pop_Type has nones, but UseFishAgeComps_pop contains 1s! Please verify!")
  }


  # Fishery Index Options ---------------------------------------------------

  fish_idx_type_vals <- array(NA, dim = c(n_fish_fleets))
  for(f in 1:n_fish_fleets) {
    fish_idx_type_vals[f] <- c(abd = 0, biom = 1, none = 999)[[fish_idx_type[f]]] # index code read by the objective
    collect_message(paste("Fishery Index", "for fishery fleet", f, "specified as:" , fish_idx_type[f]))
  } # end f loop


  # Fishery Age Composition Options -----------------------------------------

  # Specifying composition likelihood
  comp_fishage_like_vals <- rep(NA, n_fish_fleets)
  for(f in 1:n_fish_fleets) {
    comp_fishage_like_vals[f] <- comp_like_type_codes[[FishAgeComps_LikeType[f]]] # likelihood code read by the objective
    collect_message(paste("Fishery Age Composition Likelihoods", "for fishery fleet", f, "specified as:" , FishAgeComps_LikeType[f]))
  } # end f loop

  check_miss0_osa(input_list, comp_fishage_like_vals, "FishAgeComps_LikeType")

  # Specifying composition type
  FishAgeComps_Type_Mat <- parse_year_fleet_spec(
    FishAgeComps_Type, "FishAgeComps_Type", n_fish_fleets, n_yrs,
    c(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999),
    check = function(value, fleet) {
      if(value %in% c("agg", "spltRspltS") && comp_fishage_like_vals[fleet] %in% c(4, 7)) {
        paste("The 2d logistic normal correlates bins with sexes, so it needs a",
              "composition joint across sexes. Use spltRjntS for this fleet.")
      } else {
        NULL
      }
    })

  # Specifying composition likelihood for population-specific data
  comp_fishage_pop_like_vals <- rep(NA, n_fish_fleets)
  for(f in 1:n_fish_fleets) {
    comp_fishage_pop_like_vals[f] <- comp_like_type_codes[[FishAgeComps_pop_LikeType[f]]] # likelihood code read by the objective
    collect_message(paste("Population Fishery Age Composition Likelihoods", "for fishery fleet", f, "specified as:" , FishAgeComps_pop_LikeType[f]))
  } # end f loop

  check_miss0_osa(input_list, comp_fishage_pop_like_vals, "FishAgeComps_pop_LikeType")

  # Specifying composition type
  FishAgeComps_pop_Type_Mat <- parse_year_fleet_spec(
    FishAgeComps_pop_Type, "FishAgeComps_pop_Type", n_fish_fleets, n_yrs,
    c(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999),
    check = function(value, fleet) {
      if(value %in% c("agg", "spltRspltS") && comp_fishage_pop_like_vals[fleet] %in% c(4, 7)) {
        paste("The 2d logistic normal correlates bins with sexes, so it needs a",
              "composition joint across sexes. Use spltRjntS for this fleet.")
      } else {
        NULL
      }
    })

  # Fishery Length Composition Options -----------------------------------------

  # Specifying composition likelihood
  comp_fishlen_like_vals <- rep(NA, n_fish_fleets)
  for(f in 1:n_fish_fleets) {
    comp_fishlen_like_vals[f] <- comp_like_type_codes[[FishLenComps_LikeType[f]]] # likelihood code read by the objective
    collect_message(paste("Fishery Length Composition Likelihoods", "for fishery fleet", f, "specified as:" , FishLenComps_LikeType[f]))
  } # end f loop

  check_miss0_osa(input_list, comp_fishlen_like_vals, "FishLenComps_LikeType")

  # Specifying composition type
  FishLenComps_Type_Mat <- parse_year_fleet_spec(
    FishLenComps_Type, "FishLenComps_Type", n_fish_fleets, n_yrs,
    c(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999),
    check = function(value, fleet) {
      if(value %in% c("agg", "spltRspltS") && comp_fishlen_like_vals[fleet] %in% c(4, 7)) {
        paste("The 2d logistic normal correlates bins with sexes, so it needs a",
              "composition joint across sexes. Use spltRjntS for this fleet.")
      } else {
        NULL
      }
    })


  # Specifying composition likelihood for population-specific data
  comp_fishlen_pop_like_vals <- rep(NA, n_fish_fleets)
  for(f in 1:n_fish_fleets) {
    comp_fishlen_pop_like_vals[f] <- comp_like_type_codes[[FishLenComps_pop_LikeType[f]]] # likelihood code read by the objective
    collect_message(paste("Population Fishery Length Composition Likelihoods", "for fishery fleet", f, "specified as:" , FishLenComps_pop_LikeType[f]))
  } # end f loop

  check_miss0_osa(input_list, comp_fishlen_pop_like_vals, "FishLenComps_pop_LikeType")

  # Specifying composition type
  FishLenComps_pop_Type_Mat <- parse_year_fleet_spec(
    FishLenComps_pop_Type, "FishLenComps_pop_Type", n_fish_fleets, n_yrs,
    c(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999),
    check = function(value, fleet) {
      if(value %in% c("agg", "spltRspltS") && comp_fishlen_pop_like_vals[fleet] %in% c(4, 7)) {
        paste("The 2d logistic normal correlates bins with sexes, so it needs a",
              "composition joint across sexes. Use spltRjntS for this fleet.")
      } else {
        NULL
      }
    })

  # whether length selectivity is applied at length or through the size-age transition. the
  # selectivity setup checks this against what it was given
  if(length(FishLenComps_sel) != n_fish_fleets || !all(FishLenComps_sel %in% c("age", "length"))) stop("FishLenComps_sel must be one of age or length for each fishery fleet")
  fish_len_comp_sel_vals <- as.numeric(FishLenComps_sel == "length")
  for(f in 1:n_fish_fleets) {
    if(FishLenComps_sel[f] == "length") collect_message("Fishery length compositions for fleet ", f, " apply selectivity at length")
  } # end f loop

  # Fishery Weight at Age Options ---------------------------------------------

  if(length(fish_waa_selected) != n_fish_fleets || !all(fish_waa_selected %in% c(0, 1))) stop("fish_waa_selected must be 0 or 1 for each fishery fleet")
  if(any(fish_waa_selected == 1) && (is.null(input_list$data$derive_waa) || input_list$data$derive_waa != 1)) stop("fish_waa_selected = 1 needs waa_model = 'wt_len' in Setup_Mod_Biologicals")
  for(f in which(fish_waa_selected == 1)) {
    collect_message("Fishery fleet ", f, " takes its catch biomass on the selection-weighted weight at age")
  } # end f loop

  # ISS Munging -------------------------------------------------------------

  # Fishery Ages
  if(is.null(ISS_FishAgeComps)) {
    collect_message("No ISS is specified for FishAgeComps. ISS weighting is calculated by summing up values from ObsFishAgeComps each year")
    ISS_FishAgeComps <- array(0, dim = c(n_regions, n_yrs, n_seas, n_sexes, n_fish_fleets))
    for(y in seq_along(input_list$data$years)) {
      for(f in 1:n_fish_fleets) {
        for(seas in 1:n_seas) {
          # if aggregated across sexes and regions (0) or joint across sexes
          if(FishAgeComps_Type_Mat[y,f] == 0) ISS_FishAgeComps[1,y,seas,1,f] <- sum(ObsFishAgeComps[,y,seas,,,f])
          # if split by region and sex
          if(FishAgeComps_Type_Mat[y,f] == 1) ISS_FishAgeComps[,y,seas,,f] <- apply(ObsFishAgeComps[,y,seas,,,f, drop = FALSE], c(1,4), sum)
          # if split by region, joint by sex
          if(FishAgeComps_Type_Mat[y,f] == 2) ISS_FishAgeComps[,y,seas,1,f] <- apply(ObsFishAgeComps[,y,seas,,,f, drop = FALSE], 1, sum)
        } # end seas loop
      } # end f loop
    } # end y loop
  }

  # Fishery Lengths
  if(is.null(ISS_FishLenComps)) {
    collect_message("No ISS is specified for FishLenComps. ISS weighting is calculated by summing up values from ObsFishLenComps each year")
    ISS_FishLenComps <- array(0, dim = c(n_regions, n_yrs, n_seas, n_sexes, n_fish_fleets))
    for(y in seq_along(input_list$data$years)) {
      for(f in 1:n_fish_fleets) {
        for(seas in 1:n_seas) {
          # if aggregated across sexes and regions (0)
          if(FishLenComps_Type_Mat[y,f] == 0) ISS_FishLenComps[1,y,seas,1,f] <- sum(ObsFishLenComps[,y,seas,,,f])
          # if split by region and sex
          if(FishLenComps_Type_Mat[y,f] == 1) ISS_FishLenComps[,y,seas,,f] <- apply(ObsFishLenComps[,y,seas,,,f, drop = FALSE], c(1,4), sum)
          # if split by region, joint by sex
          if(FishLenComps_Type_Mat[y,f] == 2) ISS_FishLenComps[,y,seas,1,f] <- apply(ObsFishLenComps[,y,seas,,,f, drop = FALSE], 1, sum)
        } # end seas loop
      } # end f loop
    } # end y loop
  }

  # Fishery Ages
  if(is.null(ISS_FishAgeComps_pop)) {
    collect_message("No ISS is specified for pop_FishAgeComps. ISS weighting is calculated by summing up values from ObsFishAgeComps_pop each year")
    ISS_FishAgeComps_pop <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_sexes, n_fish_fleets))
    for(p in 1:n_pop) {
      for(y in seq_along(input_list$data$years)) {
        for(f in 1:n_fish_fleets) {
          for(seas in 1:n_seas) {
            # if aggregated across sexes and regions (0) or joint across sexes
            if(FishAgeComps_pop_Type_Mat[y,f] == 0) ISS_FishAgeComps_pop[p,1,y,seas,1,f] <- sum(ObsFishAgeComps_pop[p,,y,seas,,,f])
            # if split by region and sex
            if(FishAgeComps_pop_Type_Mat[y,f] == 1) ISS_FishAgeComps_pop[p,,y,seas,,f] <- apply(ObsFishAgeComps_pop[p,,y,seas,,,f, drop = FALSE], c(2,5), sum)
            # if split by region, joint by sex
            if(FishAgeComps_pop_Type_Mat[y,f] == 2) ISS_FishAgeComps_pop[p,,y,seas,1,f] <- apply(ObsFishAgeComps_pop[p,,y,seas,,,f, drop = FALSE], 2, sum)
          } # end seas loop
        } # end f loop
      } # end y loop
    } # end p loop
  }

  # Fishery Lengths
  if(is.null(ISS_FishLenComps_pop)) {
    collect_message("No ISS is specified for pop_FishLenComps. ISS weighting is calculated by summing up values from ObsFishLenComps_pop each year")
    ISS_FishLenComps_pop <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_sexes, n_fish_fleets))
    for(p in 1:n_pop) {
      for(y in seq_along(input_list$data$years)) {
        for(f in 1:n_fish_fleets) {
          for(seas in 1:n_seas) {
            # if aggregated across sexes and regions (0)
            if(FishLenComps_pop_Type_Mat[y,f] == 0) ISS_FishLenComps_pop[p,1,y,seas,1,f] <- sum(ObsFishLenComps_pop[p,,y,seas,,,f])
            # if split by region and sex
            if(FishLenComps_pop_Type_Mat[y,f] == 1) ISS_FishLenComps_pop[p,,y,seas,,f] <- apply(ObsFishLenComps_pop[p,,y,seas,,,f, drop = FALSE], c(2,5), sum)
            # if split by region, joint by sex
            if(FishLenComps_pop_Type_Mat[y,f] == 2) ISS_FishLenComps_pop[p,,y,seas,1,f] <- apply(ObsFishLenComps_pop[p,,y,seas,,,f, drop = FALSE], 2, sum)
          } # end seas loop
        } # end f loop
      } # end y loop
    } # end p loop
  }

  # Populate Data List ------------------------------------------------------

  input_list$data$ISS_FishAgeComps <- ISS_FishAgeComps
  input_list$data$ISS_FishLenComps <- ISS_FishLenComps
  input_list$data$ISS_FishAgeComps_pop <- ISS_FishAgeComps_pop
  input_list$data$ISS_FishLenComps_pop <- ISS_FishLenComps_pop
  input_list$data$ObsFishIdx <- ObsFishIdx
  input_list$data$ObsFishIdx_SE <- ObsFishIdx_SE
  input_list$data$UseFishIdx <- UseFishIdx
  input_list$data$ObsFishIdx_pop <- ObsFishIdx_pop
  input_list$data$ObsFishIdx_pop_SE <- ObsFishIdx_pop_SE
  input_list$data$UseFishIdx_pop <- UseFishIdx_pop
  input_list$data$fish_idx_type <- fish_idx_type_vals

  # whether each data source is fit once a season or once a year as a season total
  input_list$data$FishIdx_seas_Type <- parse_seas_agg_spec(FishIdx_seas_Type, "FishIdx_seas_Type", n_fish_fleets)
  input_list$data$FishIdx_pop_seas_Type <- parse_seas_agg_spec(FishIdx_pop_seas_Type, "FishIdx_pop_seas_Type", n_fish_fleets)
  input_list$data$FishAgeComps_seas_Type <- parse_seas_agg_spec(FishAgeComps_seas_Type, "FishAgeComps_seas_Type", n_fish_fleets)
  input_list$data$FishAgeComps_pop_seas_Type <- parse_seas_agg_spec(FishAgeComps_pop_seas_Type, "FishAgeComps_pop_seas_Type", n_fish_fleets)
  input_list$data$FishLenComps_seas_Type <- parse_seas_agg_spec(FishLenComps_seas_Type, "FishLenComps_seas_Type", n_fish_fleets)
  input_list$data$FishLenComps_pop_seas_Type <- parse_seas_agg_spec(FishLenComps_pop_seas_Type, "FishLenComps_pop_seas_Type", n_fish_fleets)
  input_list$data$FishAgeComps_discard_seas_Type <- parse_seas_agg_spec(FishAgeComps_discard_seas_Type, "FishAgeComps_discard_seas_Type", n_fish_fleets)
  input_list$data$FishAgeComps_discard_pop_seas_Type <- parse_seas_agg_spec(FishAgeComps_discard_pop_seas_Type, "FishAgeComps_discard_pop_seas_Type", n_fish_fleets)
  input_list$data$FishLenComps_discard_seas_Type <- parse_seas_agg_spec(FishLenComps_discard_seas_Type, "FishLenComps_discard_seas_Type", n_fish_fleets)
  input_list$data$FishLenComps_discard_pop_seas_Type <- parse_seas_agg_spec(FishLenComps_discard_pop_seas_Type, "FishLenComps_discard_pop_seas_Type", n_fish_fleets)

  # an aggregated observation is compared against the whole year, so only one season may be fit
  check_seas_agg_use(UseFishIdx, input_list$data$FishIdx_seas_Type, "UseFishIdx")
  check_seas_agg_use(UseFishIdx_pop, input_list$data$FishIdx_pop_seas_Type, "UseFishIdx_pop")
  check_seas_agg_use(UseFishAgeComps, input_list$data$FishAgeComps_seas_Type, "UseFishAgeComps")
  check_seas_agg_use(UseFishAgeComps_pop, input_list$data$FishAgeComps_pop_seas_Type, "UseFishAgeComps_pop")
  check_seas_agg_use(UseFishLenComps, input_list$data$FishLenComps_seas_Type, "UseFishLenComps")
  check_seas_agg_use(UseFishLenComps_pop, input_list$data$FishLenComps_pop_seas_Type, "UseFishLenComps_pop")
  check_seas_agg_use(input_list$data$UseFishAgeComps_discard, input_list$data$FishAgeComps_discard_seas_Type, "UseFishAgeComps_discard")
  check_seas_agg_use(input_list$data$UseFishAgeComps_discard_pop, input_list$data$FishAgeComps_discard_pop_seas_Type, "UseFishAgeComps_discard_pop")
  check_seas_agg_use(input_list$data$UseFishLenComps_discard, input_list$data$FishLenComps_discard_seas_Type, "UseFishLenComps_discard")
  check_seas_agg_use(input_list$data$UseFishLenComps_discard_pop, input_list$data$FishLenComps_discard_pop_seas_Type, "UseFishLenComps_discard_pop")

  # an aggregated composition is the whole model's, every region summed, kept in region one
  check_agg_comp_regions(UseFishAgeComps, FishAgeComps_Type_Mat, "UseFishAgeComps")
  check_agg_comp_regions(UseFishAgeComps_pop, FishAgeComps_pop_Type_Mat, "UseFishAgeComps_pop")
  check_agg_comp_regions(UseFishLenComps, FishLenComps_Type_Mat, "UseFishLenComps")
  check_agg_comp_regions(UseFishLenComps_pop, FishLenComps_pop_Type_Mat, "UseFishLenComps_pop")

  for(f in 1:n_fish_fleets) {
    if(input_list$data$FishIdx_seas_Type[f] == 1) collect_message("Fishery index for fishery fleet ", f, " is fit as a season total")
    if(input_list$data$FishAgeComps_seas_Type[f] == 1) collect_message("Fishery age compositions for fishery fleet ", f, " are fit as a season total")
    if(input_list$data$FishLenComps_seas_Type[f] == 1) collect_message("Fishery length compositions for fishery fleet ", f, " are fit as a season total")
  } # end f loop

  ## Index age selection and error structure --------------------------------
  if(!all(FishIdx_LikeType %in% c("lognormal", "normal", "mvn"))) stop("Invalid specification for FishIdx_LikeType. Should be lognormal, normal, or mvn")
  check_fleet_spec_length(FishIdx_LikeType, n_fish_fleets, "FishIdx_LikeType")

  fish_idx_like_vals <- convert_to_numeric(FishIdx_LikeType, list(lognormal = 0, normal = 1, mvn = 2))
  fish_idx_ages_arr <- parse_bin_subset(fish_idx_ages, length(input_list$data$ages), n_fish_fleets, "fish_idx_ages")

  # build the covariance from the standard errors and correlation
  if(!is.null(FishIdx_Corr)) {
    if(length(FishIdx_Corr) != n_fish_fleets) stop("FishIdx_Corr must have one value per fishery fleet (NA for fleets without one).")
    if(is.null(FishIdx_Cov)) FishIdx_Cov <- vector("list", n_fish_fleets)
    for(f in 1:n_fish_fleets) {
      if(is.na(FishIdx_Corr[f])) next
      if(fish_idx_like_vals[f] != 2) stop("FishIdx_Corr is supplied for fishery fleet ", f, ", whose FishIdx_LikeType is not mvn.")
      if(length(FishIdx_Cov) >= f && !is.null(FishIdx_Cov[[f]])) stop("Supply either FishIdx_Cov or FishIdx_Corr for fishery fleet ", f, ", not both.")
      idx_dim <- dim(UseFishIdx)[1:3] # region, year, season
      FishIdx_Cov[[f]] <- build_corr_cov(array(ObsFishIdx_SE[,,,f], dim = idx_dim), array(UseFishIdx[,,,f], dim = idx_dim), FishIdx_Corr[f], f, "FishIdx")
    } # end f loop
  }

  fish_idx_cov_parsed <- parse_idx_cov(FishIdx_Cov, fish_idx_like_vals, UseFishIdx, n_fish_fleets, "FishIdx_Cov")

  for(f in 1:n_fish_fleets) {
    collect_message(paste("Fishery Index likelihood for fishery fleet", f, "specified as:", FishIdx_LikeType[f]))
    if(sum(fish_idx_ages_arr[,f]) != length(input_list$data$ages)) {
      collect_message(paste("Fishery Index for fishery fleet", f, "is restricted to ages:", paste(which(fish_idx_ages_arr[,f] == 1), collapse = ", ")))
    }
  } # end f loop

  input_list$data$FishIdx_LikeType <- fish_idx_like_vals
  input_list$data$fish_idx_ages <- fish_idx_ages_arr
  # composition bin restrictions. each data source is indexed on its own observed bins, so age data
  # sources are bounded by the observed age bins and length data sources by the length bins
  n_obs_age_bins <- obs_bin_count(input_list, ObsFishAgeComps, 4, "age")
  n_obs_len_bins <- obs_bin_count(input_list, ObsFishLenComps, 4, "len")
  # conditional age-at-length has its own observed age dimension, which need
  # not match the marginal age compositions, so it is measured off its own array
  n_obs_caal_bins <- obs_bin_count(input_list, ObsFish_caal, 5, "age")
  # population compositions have bins one dim further along
  n_obs_age_pop_bins <- obs_bin_count(input_list, ObsFishAgeComps_pop, 5, "age")
  n_obs_len_pop_bins <- obs_bin_count(input_list, ObsFishLenComps_pop, 5, "len")
  input_list$data$FishAgeComps_bins <- check_comp_bins_min(
    parse_comp_bins(FishAgeComps_bins, n_obs_age_bins, n_fish_fleets, "FishAgeComps_bins"),
    comp_fishage_like_vals,
    "FishAgeComps_bins"
  )
  input_list$data$FishLenComps_bins <- check_comp_bins_min(
    parse_comp_bins(FishLenComps_bins, n_obs_len_bins, n_fish_fleets, "FishLenComps_bins"),
    comp_fishlen_like_vals,
    "FishLenComps_bins"
  )
  input_list$data$Fish_caal_bins <- check_comp_bins_min(
    parse_comp_bins(Fish_caal_bins, n_obs_caal_bins, n_fish_fleets, "Fish_caal_bins"),
    ifelse(Fish_caal_LikeType == "none", 999, 0),
    "Fish_caal_bins"
  )
  input_list$data$FishAgeComps_pop_bins <- check_comp_bins_min(
    parse_comp_bins(FishAgeComps_pop_bins, n_obs_age_pop_bins, n_fish_fleets, "FishAgeComps_pop_bins"),
    comp_fishage_pop_like_vals,
    "FishAgeComps_pop_bins"
  )
  input_list$data$FishLenComps_pop_bins <- check_comp_bins_min(
    parse_comp_bins(FishLenComps_pop_bins, n_obs_len_pop_bins, n_fish_fleets, "FishLenComps_pop_bins"),
    comp_fishlen_pop_like_vals,
    "FishLenComps_pop_bins"
  )

  # turn off use flags for blocks with no data in the fitted bins
  UseFishAgeComps <- drop_empty_fitted_blocks(
    obs = ObsFishAgeComps,
    use = UseFishAgeComps,
    bins_arr = input_list$data$FishAgeComps_bins,
    bin_dim = 4, # bin dim of the observations
    what = "FishAgeComps"
  )
  UseFishLenComps <- drop_empty_fitted_blocks(
    obs = ObsFishLenComps,
    use = UseFishLenComps,
    bins_arr = input_list$data$FishLenComps_bins,
    bin_dim = 4, # bin dim of the observations
    what = "FishLenComps"
  )
  UseFishAgeComps_pop <- drop_empty_fitted_blocks(
    obs = ObsFishAgeComps_pop,
    use = UseFishAgeComps_pop,
    bins_arr = input_list$data$FishAgeComps_pop_bins,
    bin_dim = 5, # bin dim of the observations
    what = "FishAgeComps_pop"
  )
  UseFishLenComps_pop <- drop_empty_fitted_blocks(
    obs = ObsFishLenComps_pop,
    use = UseFishLenComps_pop,
    bins_arr = input_list$data$FishLenComps_pop_bins,
    bin_dim = 5, # bin dim of the observations
    what = "FishLenComps_pop"
  )

  input_list$data$FishIdx_Cov <- fish_idx_cov_parsed
  input_list$data$fish_len_comp_sel <- fish_len_comp_sel_vals
  input_list$data$fish_waa_selected <- fish_waa_selected
  input_list$data$ObsFishAgeComps <- ObsFishAgeComps
  input_list$data$UseFishAgeComps <- UseFishAgeComps
  input_list$data$ObsFishLenComps <- ObsFishLenComps
  input_list$data$UseFishLenComps <- UseFishLenComps
  input_list$data$ObsFishAgeComps_pop <- ObsFishAgeComps_pop
  input_list$data$UseFishAgeComps_pop <- UseFishAgeComps_pop
  input_list$data$ObsFishLenComps_pop <- ObsFishLenComps_pop
  input_list$data$UseFishLenComps_pop <- UseFishLenComps_pop
  input_list$data$FishAgeComps_LikeType <- comp_fishage_like_vals
  input_list$data$FishLenComps_LikeType <- comp_fishlen_like_vals
  input_list$data$FishAgeComps_pop_LikeType <- comp_fishage_pop_like_vals
  input_list$data$FishLenComps_pop_LikeType <- comp_fishlen_pop_like_vals
  input_list$data$FishAgeComps_Type <- FishAgeComps_Type_Mat
  input_list$data$FishLenComps_Type <- FishLenComps_Type_Mat
  input_list$data$FishAgeComps_pop_Type <- FishAgeComps_pop_Type_Mat
  input_list$data$FishLenComps_pop_Type <- FishLenComps_pop_Type_Mat

  # Populate Parameter List -------------------------------------------------

  # Dispersion parameters for the fishery age comps
  input_list$par$ln_FishAge_theta <- array(0, dim = c(n_regions, n_sexes, n_fish_fleets))
  input_list$par$ln_FishAge_theta <- use_starting_value(input_list$par$ln_FishAge_theta, starting_values, "ln_FishAge_theta")

  # logistic normal correlation parameters for fishery age comps
  input_list$par$FishAge_corr_pars <- array(0.01, dim = c(n_regions, n_sexes, n_fish_fleets, 2))
  input_list$par$FishAge_corr_pars <- use_starting_value(input_list$par$FishAge_corr_pars, starting_values, "FishAge_corr_pars")

  # aggregated
  input_list$par$ln_FishAge_theta_agg <- array(0, dim = c(n_fish_fleets))
  input_list$par$ln_FishAge_theta_agg <- use_starting_value(input_list$par$ln_FishAge_theta_agg, starting_values, "ln_FishAge_theta_agg")

  # aggregated correlation parameters
  input_list$par$FishAge_corr_pars_agg <- array(0.01, dim = c(n_fish_fleets))
  input_list$par$FishAge_corr_pars_agg <- use_starting_value(input_list$par$FishAge_corr_pars_agg, starting_values, "FishAge_corr_pars_agg")

  # Dispersion parameters for fishery length comps
  input_list$par$ln_FishLen_theta <- array(0, dim = c(n_regions, n_sexes, n_fish_fleets))
  input_list$par$ln_FishLen_theta <- use_starting_value(input_list$par$ln_FishLen_theta, starting_values, "ln_FishLen_theta")

  # logistic normal correlation parameters for fishery length comps
  input_list$par$FishLen_corr_pars <- array(0.01, dim = c(n_regions, n_sexes, n_fish_fleets, 2))
  input_list$par$FishLen_corr_pars <- use_starting_value(input_list$par$FishLen_corr_pars, starting_values, "FishLen_corr_pars")

  # aggregated
  input_list$par$ln_FishLen_theta_agg <- array(0, dim = c(n_fish_fleets))
  input_list$par$ln_FishLen_theta_agg <- use_starting_value(input_list$par$ln_FishLen_theta_agg, starting_values, "ln_FishLen_theta_agg")

  input_list$par$FishLen_corr_pars_agg <- array(0.01, dim = c(n_fish_fleets))
  input_list$par$FishLen_corr_pars_agg <- use_starting_value(input_list$par$FishLen_corr_pars_agg, starting_values, "FishLen_corr_pars_agg")

  # Dispersion parameters for the population fishery age comps
  input_list$par$ln_FishAge_pop_theta <- array(0, dim = c(n_pop, n_regions, n_sexes, n_fish_fleets))
  input_list$par$ln_FishAge_pop_theta <- use_starting_value(input_list$par$ln_FishAge_pop_theta, starting_values, "ln_FishAge_pop_theta")

  # logistic normal correlation parameters for population fishery age comps
  input_list$par$FishAge_pop_corr_pars <- array(0.01, dim = c(n_pop,n_regions, n_sexes, n_fish_fleets, 2))
  input_list$par$FishAge_pop_corr_pars <- use_starting_value(input_list$par$FishAge_pop_corr_pars, starting_values, "FishAge_pop_corr_pars")

  # aggregated population pars
  input_list$par$ln_FishAge_pop_theta_agg <- array(0, dim = c(n_pop,n_fish_fleets))
  input_list$par$ln_FishAge_pop_theta_agg <- use_starting_value(input_list$par$ln_FishAge_pop_theta_agg, starting_values, "ln_FishAge_pop_theta_agg")

  # aggregated population correlation parameters
  input_list$par$FishAge_pop_corr_pars_agg <- array(0.01, dim = c(n_pop,n_fish_fleets))
  input_list$par$FishAge_pop_corr_pars_agg <- use_starting_value(input_list$par$FishAge_pop_corr_pars_agg, starting_values, "FishAge_pop_corr_pars_agg")

  # Dispersion parameters for population fishery length comps
  input_list$par$ln_FishLen_pop_theta <- array(0, dim = c(n_pop,n_regions, n_sexes, n_fish_fleets))
  input_list$par$ln_FishLen_pop_theta <- use_starting_value(input_list$par$ln_FishLen_pop_theta, starting_values, "ln_FishLen_pop_theta")

  # logistic normal correlation parameters for population fishery length comps
  input_list$par$FishLen_pop_corr_pars <- array(0.01, dim = c(n_pop,n_regions, n_sexes, n_fish_fleets, 2))
  input_list$par$FishLen_pop_corr_pars <- use_starting_value(input_list$par$FishLen_pop_corr_pars, starting_values, "FishLen_pop_corr_pars")

  # aggregated population pars
  input_list$par$ln_FishLen_pop_theta_agg <- array(0, dim = c(n_pop,n_fish_fleets))
  input_list$par$ln_FishLen_pop_theta_agg <- use_starting_value(input_list$par$ln_FishLen_pop_theta_agg, starting_values, "ln_FishLen_pop_theta_agg")

  input_list$par$FishLen_pop_corr_pars_agg <- array(0.01, dim = c(n_pop, n_fish_fleets))
  input_list$par$FishLen_pop_corr_pars_agg <- use_starting_value(input_list$par$FishLen_pop_corr_pars_agg, starting_values, "FishLen_pop_corr_pars_agg")

  # Fishery index observation errors
  input_list$par$ln_sigmaFishIdx <- rep(log(0.01), n_fish_fleets)
  input_list$par$ln_sigmaFishIdx <- use_starting_value(input_list$par$ln_sigmaFishIdx, starting_values, "ln_sigmaFishIdx")

  input_list$par$ln_sigmaFishIdx_pop <- rep(log(0.01), n_fish_fleets)
  input_list$par$ln_sigmaFishIdx_pop <- use_starting_value(input_list$par$ln_sigmaFishIdx_pop, starting_values, "ln_sigmaFishIdx_pop")

  sigmaIdx_specs <- c("fix", "est_additive", "est_quadrature", "est_replace")
  for(spec_name in c("sigmaFishIdx_spec", "sigmaFishIdx_pop_spec")) {
    spec_value <- get(spec_name)
    if(!spec_value %in% sigmaIdx_specs) stop(spec_name, " is '", spec_value, "', which is not recognized. Valid options: ",
                                    paste(sigmaIdx_specs, collapse = ", "))
  } # end spec_name loop

  sigmaIdx_forms <- list(fix = 0, est_additive = 1, est_quadrature = 2, est_replace = 3)
  input_list$data$sigmaFishIdx_form <- convert_to_numeric(sigmaFishIdx_spec, sigmaIdx_forms)
  input_list$data$sigmaFishIdx_pop_form <- convert_to_numeric(sigmaFishIdx_pop_spec, sigmaIdx_forms)

  # Check to see sigmaF not used if using MVN index
  if(sigmaFishIdx_spec != "fix" && any(fish_idx_like_vals == 2)) {
    stop("sigmaFishIdx_spec is '", sigmaFishIdx_spec, "' but fishery fleet(s) ",
         paste(which(fish_idx_like_vals == 2), collapse = ", "),
         " use a multivariate normal index likelihood, which takes its scale from ",
         "FishIdx_Cov and ignores the standard deviation. Fix the estimated sigma for ",
         "those fleets through sigmaFishIdx_map, or use a lognormal or normal likelihood.")
  }


  # Mapping Options ---------------------------------------------------------

  input_list <- do_sigmaIdx_mapping(input_list, sigmaFishIdx_spec, "n_fish_fleets",
                                    "ln_sigmaFishIdx", sigmaFishIdx_map)
  input_list <- do_sigmaIdx_mapping(input_list, sigmaFishIdx_pop_spec, "n_fish_fleets",
                                    "ln_sigmaFishIdx_pop", sigmaFishIdx_pop_map)


  input_list <- do_comp_theta_mapping(input_list, comp_prefix = "FishAge")
  input_list <- do_comp_theta_mapping(input_list, comp_prefix = "FishLen")
  input_list <- do_comp_corr_pars_mapping(input_list, comp_prefix = "FishAge")
  input_list <- do_comp_corr_pars_mapping(input_list, comp_prefix = "FishLen")

  input_list <- do_comp_theta_mapping(input_list, comp_prefix = "FishAge", has_pop = TRUE)
  input_list <- do_comp_theta_mapping(input_list, comp_prefix = "FishLen", has_pop = TRUE)
  input_list <- do_comp_corr_pars_mapping(input_list, comp_prefix = "FishAge", has_pop = TRUE)
  input_list <- do_comp_corr_pars_mapping(input_list, comp_prefix = "FishLen", has_pop = TRUE)

  # Discard Compositions (forwarded to Setup_Mod_Discard_Comps) ---------------
  input_list <- Setup_Mod_Discard_Comps(
    input_list,
    ObsFishAgeComps_discard        = ObsFishAgeComps_discard,
    UseFishAgeComps_discard        = UseFishAgeComps_discard,
    ISS_FishAgeComps_discard       = ISS_FishAgeComps_discard,
    ObsFishLenComps_discard        = ObsFishLenComps_discard,
    UseFishLenComps_discard        = UseFishLenComps_discard,
    ISS_FishLenComps_discard       = ISS_FishLenComps_discard,
    FishAgeComps_discard_LikeType  = FishAgeComps_discard_LikeType,
    FishLenComps_discard_LikeType  = FishLenComps_discard_LikeType,
    FishAgeComps_discard_Type      = FishAgeComps_discard_Type,
    FishLenComps_discard_Type      = FishLenComps_discard_Type,
    ObsFishAgeComps_discard_pop    = ObsFishAgeComps_discard_pop,
    UseFishAgeComps_discard_pop    = UseFishAgeComps_discard_pop,
    ISS_FishAgeComps_discard_pop   = ISS_FishAgeComps_discard_pop,
    ObsFishLenComps_discard_pop    = ObsFishLenComps_discard_pop,
    UseFishLenComps_discard_pop    = UseFishLenComps_discard_pop,
    ISS_FishLenComps_discard_pop   = ISS_FishLenComps_discard_pop,
    FishAgeComps_discard_pop_LikeType = FishAgeComps_discard_pop_LikeType,
    FishLenComps_discard_pop_LikeType = FishLenComps_discard_pop_LikeType,
    FishAgeComps_discard_pop_Type     = FishAgeComps_discard_pop_Type,
    FishLenComps_discard_pop_Type     = FishLenComps_discard_pop_Type,
    ...
  )

  # Conditional Age-at-Length --------------------------------------------------
  # A CAAL observation is an age composition within a length bin, so it belongs
  # with the other compositions for this fleet rather than in a block of its own.
  input_list <- setup_caal_source(
    input_list,
    ObsCAAL = ObsFish_caal,
    UseCAAL = UseFish_caal,
    ISS_CAAL = ISS_Fish_caal,
    CAAL_LikeType = Fish_caal_LikeType,
    CAAL_Type = Fish_caal_Type,
    fleet_type = "Fish"
  )

  # Print Messages ----------------------------------------------------------
  if(input_list$verbose) {
    for(msg in messages_list) {
      message(msg)
    } # end msg loop
  }

  return(input_list)

} # end function
