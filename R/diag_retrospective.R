# Stage 3 of 3: post fit
#
# Retrospective analysis. Refits the model with terminal years peeled off and measures how the
# estimates shift.

#' Peel the fitted years of an array and keep its projected years
#'
#' Deviation arrays built with \code{n_proj_yrs_devs} span the fitted years and then the
#' projection years. A peel drops the last fitted years but keeps the projection years, so
#' the array stays the length the model expects.
#'
#' @param x Array with a year dimension, a vector over years, or \code{NULL}.
#' @param yr_dim Which dimension of \code{x} is years.
#' @param n_fitted Number of fitted years before the peel.
#' @param n_keep Number of fitted years kept.
#' @return \code{x} over the kept fitted years and the projection years, or \code{NULL}
#'   if \code{x} is \code{NULL}.
#' @keywords internal
#' @noRd
peel_year_dim <- function(x, yr_dim, n_fitted, n_keep) {
  if(is.null(x)) return(NULL)
  n_total <- if(is.null(dim(x))) length(x) else dim(x)[yr_dim]
  keep <- c(seq_len(n_keep), n_fitted + seq_len(max(0, n_total - n_fitted))) # kept fitted years, then the projected ones
  if(is.null(dim(x))) return(x[keep])
  idx <- rep(list(TRUE), length(dim(x)))
  idx[[yr_dim]] <- keep
  return(do.call("[", c(list(x), idx, list(drop = FALSE))))
} # end function

#' Peel a parameter map the same way as its parameter
#'
#' @param map Parameter map (a factor over the parameter's cells), or \code{NULL}.
#' @param par Parameter array that \code{map} belongs to.
#' @param yr_dim Which dimension of \code{par} is years.
#' @param n_fitted Number of fitted years before the peel.
#' @param n_keep Number of fitted years kept.
#' @return The peeled map as a factor, or \code{NULL} if \code{map} or \code{par} is
#'   \code{NULL}.
#' @keywords internal
#' @noRd
peel_map <- function(map, par, yr_dim, n_fitted, n_keep) {
  if(is.null(map) || is.null(par)) return(NULL)
  return(factor(peel_year_dim(array(map, dim = dim(par)), yr_dim, n_fitted, n_keep)))
} # end function

#' Truncate model inputs for one retrospective peel
#'
#' Helper function used within \code{\link{do_retrospective}}. Removes the last \code{j}
#' years from the data, parameters and mapping, including block structures and anything
#' else dimensioned by the number of years.
#'
#' @param j Number of years to remove from the terminal year. \code{0} returns the full
#'   data.
#' @param data List of data inputs used for the RTMB model.
#' @param parameters Parameter list used for the RTMB model.
#' @param mapping List of parameter mappings used for the RTMB model.
#'
#' @returns A list of \code{retro_data}, \code{retro_parameters} and
#'   \code{retro_mapping}, truncated by \code{j} years.
#'
#' @keywords internal
truncate_yr <- function(j,
                        data,
                        parameters,
                        mapping) {

  # set up retro data, parameters, and mapping
  retro_data <- data
  retro_parameters <- parameters
  retro_mapping <- mapping

  # Years
  retro_data$years <- data$years[1:(length(data$years) - j)] # remove j years from years vector
  if(!is.na(sum(retro_data$bias_year))) retro_data$bias_year[3:4] <- data$bias_year[3:4] - j # remove j years from bias correction vector (only applied to the full bias and descending limb)

  # Reference year for stock recruitment curve for computing S0
  if(!is.null(data$SR_ref_yr)) retro_data$SR_ref_yr <- min(data$SR_ref_yr, length(retro_data$years))

# Recruitment -------------------------------------------------------------

  # Recruitment devs, the kept fitted years, then the projected ones from n_proj_yrs_devs
  n_fitted <- length(data$years)
  n_keep <- n_fitted - j

  # dont_est_recdev_last leaves the last years without a deviation, so the devs cover fewer fitted years than the model
  n_proj_devs <- if(is.null(data$n_proj_yrs_devs)) 0 else data$n_proj_yrs_devs
  n_fitted_rec <- dim(parameters$ln_RecDevs)[3] - n_proj_devs
  n_keep_rec <- n_fitted_rec - j
  retro_parameters$ln_RecDevs <- peel_year_dim(parameters$ln_RecDevs, 3, n_fitted_rec, n_keep_rec)
  retro_mapping$ln_RecDevs <- peel_map(mapping$ln_RecDevs, parameters$ln_RecDevs, 3, n_fitted_rec, n_keep_rec)
  retro_data$map_ln_RecDevs <- peel_year_dim(data$map_ln_RecDevs, 3, n_fitted_rec, n_keep_rec) # the penalty's map mirror
  if(length(data$Wt_Rec) > 1) retro_data$Wt_Rec <- peel_year_dim(data$Wt_Rec, 3, n_fitted_rec, n_keep_rec) # per-deviation weights

  # the projection's mean recruitment window ends the same number of years before the new terminal year
  if(!is.null(data$proj_calc_rec_yrs)) {
    rec_age_implied <- n_fitted - max(data$proj_calc_rec_yrs)
    retro_data$proj_calc_rec_yrs <- data$proj_calc_rec_yrs[data$proj_calc_rec_yrs <= n_keep - rec_age_implied]
  }
  retro_data$move_year_block <- peel_year_dim(data$move_year_block, 1, n_fitted, n_keep) # movement's year blocks run over the projected years too

  # R0 time blocks. a peel deep enough to remove every year of the terminal block would leave that
  # column with no data and a zero row in the Hessian, so drop it the same way ln_fish_q is
  if(!is.null(data$R0_blocks)) {
    retro_data$R0_blocks <- data$R0_blocks[, 1:(length(data$years) - j), , drop = FALSE]
    n_R0_keep <- max(retro_data$R0_blocks)
    if(!is.null(dim(parameters$ln_global_R0))) {
      if(!is.null(mapping$ln_global_R0)) {
        retro_mapping$ln_global_R0 <- factor(array(mapping$ln_global_R0, dim = dim(parameters$ln_global_R0))[, 1:n_R0_keep, drop = FALSE])
      }
      retro_parameters$ln_global_R0 <- parameters$ln_global_R0[, 1:n_R0_keep, drop = FALSE]
    }
    # the reference block supplies the single R0 the initial age structure and the priors
    # read, so it has to stay within the blocks the peel left behind
    if(!is.null(data$R0_ref_block)) retro_data$R0_ref_block <- as.integer(min(data$R0_ref_block, n_R0_keep))
  }

# Stray Rates -------------------------------------------------------------

  if(data$n_pop > 1) {

    # Truncate year-indexed stray rate blocks
    retro_data$stray_rate_blocks <- data$stray_rate_blocks[, 1:(length(data$years) - j), drop = FALSE]

    # Truncate fixed stray rate array if using fixed values
    if(data$use_fixed_stray_rate == 1) {
      retro_data$fixed_stray_rate <- data$fixed_stray_rate[, 1:(length(data$years) - j), drop = FALSE]
    }

    # Truncate estimated stray rate pars and mapping to match truncated blocks
    if(data$use_fixed_stray_rate == 0) {
      retro_parameters$stray_rate_pars <- parameters$stray_rate_pars[, 1:max(retro_data$stray_rate_blocks), drop = FALSE]
      retro_mapping$stray_rate_pars <- factor(array(mapping$stray_rate_pars, dim = dim(parameters$stray_rate_pars))[, 1:max(retro_data$stray_rate_blocks), drop = FALSE])
    }

  }

# Sex Ratio ---------------------------------------------------------------

  retro_data$sexratio_blocks <- data$sexratio_blocks[,, 1:(length(data$years) - j), drop = FALSE]

  # Truncate sexratio_pars and mapping to match truncated blocks
  max_sexratio_blks <- max(apply(retro_data$sexratio_blocks, c(1,2), function(x) length(unique(x))))
  retro_parameters$sexratio_pars <- parameters$sexratio_pars[,, 1:max_sexratio_blks, drop = FALSE]
  retro_mapping$sexratio_pars <- factor(array(mapping$sexratio_pars, dim = dim(parameters$sexratio_pars))[,, 1:max_sexratio_blks, drop = FALSE])

# Natural Mortality -------------------------------------------------------

  # Truncate year-indexed M blocks
  # M_blocks may or may not have seasons, so don't assume how many dims
  retro_data$M_blocks <- truncate_years(data$M_blocks, length(data$years) - j)

  # Truncate fixed natmort array if using fixed values
  if(data$use_fixed_natmort == 1) {
    retro_data$Fixed_natmort <- truncate_years(data$Fixed_natmort, length(data$years) - j)
  }

  # ln_M keeps its blocks, and a block whose years were all peeled has no cell left reading it, so it is kept
  # at its value rather than estimated
  if(data$use_fixed_natmort == 0) {
    unread_M <- setdiff(seq_along(parameters$ln_M), unique(as.vector(retro_data$M_blocks)))
    map_M <- as.character(mapping$ln_M)
    map_M[unread_M] <- NA
    retro_mapping$ln_M <- factor(map_M)
  }

# State-space numbers at age ----------------------------------------------

  # Truncate state-space NAA
  if(!is.null(data$NAA_re) && data$NAA_re != 0) {

    n_keep <- length(data$years) - j

    # projection years from n_proj_yrs_devs sit past the fitted ones and hold innovations, so they follow the
    # kept years rather than being peeled, and take the new terminal year's sigma blocks
    n_ext <- dim(parameters$ln_NAA)[3] - length(data$years)
    keep_yrs <- c(seq_len(n_keep), length(data$years) + seq_len(n_ext))

    retro_parameters$ln_NAA <- parameters$ln_NAA[,, keep_yrs,,,, drop = FALSE]
    if(any(names(retro_mapping) == 'ln_NAA')) {
      retro_mapping$ln_NAA <- factor(array(mapping$ln_NAA, dim = dim(parameters$ln_NAA))[,, keep_yrs,,,, drop = FALSE])
    }
    if(!is.null(data$map_ln_NAA)) retro_data$map_ln_NAA <- data$map_ln_NAA[,, keep_yrs,,,, drop = FALSE]
    retro_data$naa_sigma_blocks <- data$naa_sigma_blocks[,, keep_yrs,,,, drop = FALSE]
    for(k in seq_len(n_ext)) {
      retro_data$naa_sigma_blocks[,, n_keep + k,,,] <- retro_data$naa_sigma_blocks[,, n_keep,,,]
    } # end k loop

    # the active years are indices into the year axis, so the peeled ones simply drop out
    retro_data$naa_re_yrs <- data$naa_re_yrs[data$naa_re_yrs <= n_keep]
    if(n_ext > 0 && any(data$naa_re_yrs > length(data$years)) && length(retro_data$naa_re_yrs) > 0) {
      retro_data$naa_re_yrs <- c(retro_data$naa_re_yrs, n_keep + seq_len(n_ext))
    }
    retro_data$n_est_naa_re <- dim(parameters$ln_NAA)[1] * dim(parameters$ln_NAA)[2] *
                               length(retro_data$naa_re_yrs) * length(data$naa_re_seas) *
                               length(data$naa_re_ages) * dim(parameters$ln_NAA)[6]

    # a peel that removes every active year leaves nothing to estimate, so switch the state off
    if(length(retro_data$naa_re_yrs) == 0) {
      retro_data$n_est_naa_re <- 0
      retro_mapping$ln_NAA <- factor(rep(NA, length(retro_parameters$ln_NAA)))
    }

    # standard deviations follow their blocks, as natural mortality's do. a block with no active cell left after
    # the peel is kept at its value
    if(any(names(retro_mapping) == 'ln_sigmaNAA')) {
      active_blks <- retro_data$naa_sigma_blocks[,, retro_data$naa_re_yrs, data$naa_re_seas, data$naa_re_ages,, drop = FALSE]
      unread_sigma <- setdiff(seq_along(parameters$ln_sigmaNAA), unique(as.vector(active_blks)))
      map_sigma <- as.character(mapping$ln_sigmaNAA)
      map_sigma[unread_sigma] <- NA
      retro_mapping$ln_sigmaNAA <- factor(map_sigma)
    }
  }

# Growth ------------------------------------------------------------------

  # Truncate the growth stuff
  if(!is.null(data$growth_model) && data$growth_model != 0) {

    # deviations on the growth parameters and the semi-parametric surface, projected years kept
    for(devs_name in c("ln_growth_devs", "ln_growth_semipar_devs")) {
      retro_parameters[[devs_name]] <- peel_year_dim(parameters[[devs_name]], 3, n_fitted, n_keep)
      retro_mapping[[devs_name]] <- peel_map(mapping[[devs_name]], parameters[[devs_name]], 3, n_fitted, n_keep)
      retro_data[[paste0("map_", devs_name)]] <- peel_year_dim(data[[paste0("map_", devs_name)]], 3, n_fitted, n_keep) # the penalty's map mirror
    } # end devs_name loop
    if(!is.null(data$growth_cohort_styr)) retro_data$growth_cohort_styr <- min(data$growth_cohort_styr, length(data$years) - j) # cohort year

  }

# Fishery -----------------------------------------------------------------

  # Catch, Fishery Index, and Compositions
  retro_data$ObsCatch <- data$ObsCatch[,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$ObsFishIdx <- data$ObsFishIdx[,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$ObsFishIdx_SE <- data$ObsFishIdx_SE[,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$ObsFishAgeComps <- data$ObsFishAgeComps[,1:(length(data$years) - j),,,,,drop = FALSE]
  retro_data$ObsFishLenComps <- data$ObsFishLenComps[,1:(length(data$years) - j),,,,,drop = FALSE]
  retro_data$ObsFishAgeComps_discard <- data$ObsFishAgeComps_discard[,1:(length(data$years) - j),,,,,drop = FALSE]
  retro_data$ObsFishLenComps_discard <- data$ObsFishLenComps_discard[,1:(length(data$years) - j),,,,,drop = FALSE]

  # Fishery mortality devs
  retro_parameters$ln_F_devs <- parameters$ln_F_devs[,1:(length(data$years) - j),,,drop = FALSE] # modify F dev parameters
  retro_mapping$ln_F_devs <- factor(array(mapping$ln_F_devs, dim = dim(parameters$ln_F_devs))[,1:(length(data$years) - j),,,drop = FALSE]) # modify map
  if(!is.null(data$map_ln_F_devs)) retro_data$map_ln_F_devs <- data$map_ln_F_devs[,1:(length(data$years) - j),,,drop = FALSE] # keep the penalty's map mirror in step

  # DMR devs
  retro_parameters$logit_dmr_devs <- parameters$logit_dmr_devs[,1:(length(data$years) - j),,,drop = FALSE] # modify F dev parameters
  retro_mapping$logit_dmr_devs <- factor(array(mapping$logit_dmr_devs, dim = dim(parameters$logit_dmr_devs))[,1:(length(data$years) - j),,,drop = FALSE]) # modify map
  if(!is.null(data$map_logit_dmr_devs)) retro_data$map_logit_dmr_devs <- data$map_logit_dmr_devs[,1:(length(data$years) - j),,,drop = FALSE] # keep the penalty's map mirror in step

  # Fishery and retention selectivity deviations, their bin deviations and bicubic year weights, projected years kept
  for(sel in c("fishsel", "retsel")) {
    for(devs_name in paste0("ln_", sel, c("_devs", "_bin_devs"))) {
      retro_parameters[[devs_name]] <- peel_year_dim(parameters[[devs_name]], 2, n_fitted, n_keep)
      retro_mapping[[devs_name]] <- peel_map(mapping[[devs_name]], parameters[[devs_name]], 2, n_fitted, n_keep)
      retro_data[[paste0("map_", devs_name)]] <- peel_year_dim(data[[paste0("map_", devs_name)]], 2, n_fitted, n_keep)
    } # end devs_name loop
  } # end sel loop
  retro_data$fish_sel_bicubic_Wyr <- peel_year_dim(data$fish_sel_bicubic_Wyr, 2, n_fitted, n_keep)
  retro_data$ret_sel_bicubic_Wyr <- peel_year_dim(data$ret_sel_bicubic_Wyr, 2, n_fitted, n_keep)
  retro_data$ln_retsel_devs <- peel_year_dim(data$ln_retsel_devs, 2, n_fitted, n_keep) # a data copy some input lists hold

  # Fishery selectivity and catchability blocks
  retro_data$fish_q_blocks <- data$fish_q_blocks[,1:(length(data$years) - j),, drop = FALSE]
  retro_data$fish_sel_blocks <- data$fish_sel_blocks[,1:(length(data$years) - j),, drop = FALSE]
  retro_data$ret_sel_blocks <- data$ret_sel_blocks[,1:(length(data$years) - j),, drop = FALSE]

  # fishery selectivity form and bicubic spline settings, truncated alongside data$years so a
  # bicubic-year search cannot return indices past the retro-truncated fish_sel arrays
  retro_data$fish_sel_model <- data$fish_sel_model[,1:(length(data$years) - j),, drop = FALSE]
  retro_data$fish_sel_bicubic_binnodes <- data$fish_sel_bicubic_binnodes[,1:(length(data$years) - j),, drop = FALSE]
  retro_data$fish_sel_bicubic_yrnodes <- data$fish_sel_bicubic_yrnodes[,1:(length(data$years) - j),, drop = FALSE]
  retro_data$fish_sel_bicubic_selstyr <- data$fish_sel_bicubic_selstyr[,1:(length(data$years) - j),, drop = FALSE]
  retro_data$fish_sel_bicubic_nselbins <- data$fish_sel_bicubic_nselbins[,1:(length(data$years) - j),, drop = FALSE]

  # Retention selectivity form and bicubic spline stuff (mirrors the total fishery truncation above)
  retro_data$ret_sel_model <- data$ret_sel_model[,1:(length(data$years) - j),, drop = FALSE]
  retro_data$ret_sel_bicubic_binnodes <- data$ret_sel_bicubic_binnodes[,1:(length(data$years) - j),, drop = FALSE]
  retro_data$ret_sel_bicubic_yrnodes <- data$ret_sel_bicubic_yrnodes[,1:(length(data$years) - j),, drop = FALSE]
  retro_data$ret_sel_bicubic_selstyr <- data$ret_sel_bicubic_selstyr[,1:(length(data$years) - j),, drop = FALSE]
  retro_data$ret_sel_bicubic_nselbins <- data$ret_sel_bicubic_nselbins[,1:(length(data$years) - j),, drop = FALSE]

  # Adjust fishery parameter blocks
  retro_parameters$ln_fish_q <- parameters$ln_fish_q[,1:max(retro_data$fish_q_blocks),,drop = FALSE]
  retro_parameters$fish_fixed_sel_pars <- parameters$fish_fixed_sel_pars[,,1:max(retro_data$fish_sel_blocks),,,drop = FALSE]
  retro_parameters$ret_fixed_sel_pars <- parameters$ret_fixed_sel_pars[,,1:max(retro_data$ret_sel_blocks),,,drop = FALSE]

  # Adjust fishery mapping
  retro_mapping$ln_fish_q <- factor(array(mapping$ln_fish_q, dim = dim(parameters$ln_fish_q))[,1:max(retro_data$fish_q_blocks),,drop = FALSE])
  retro_mapping$fish_fixed_sel_pars <- factor(array(mapping$fish_fixed_sel_pars, dim = dim(parameters$fish_fixed_sel_pars))[,,1:max(retro_data$fish_sel_blocks),,,drop = FALSE])
  retro_mapping$ret_fixed_sel_pars <- factor(array(mapping$ret_fixed_sel_pars, dim = dim(parameters$ret_fixed_sel_pars))[,,1:max(retro_data$ret_sel_blocks),,,drop = FALSE])

  # Adjust sigmaC
  retro_parameters$ln_sigmaC <- parameters$ln_sigmaC[,1:(length(data$years) - j),,,drop = FALSE]
  retro_mapping$ln_sigmaC <- factor(array(mapping$ln_sigmaC, dim = dim(parameters$ln_sigmaC))[,1:(length(data$years) - j),,,drop = FALSE])
  retro_parameters$ln_sigmaC_pop <- parameters$ln_sigmaC_pop[,,1:(length(data$years) - j),,,drop = FALSE]
  retro_mapping$ln_sigmaC_pop <- factor(array(mapping$ln_sigmaC_pop, dim = dim(parameters$ln_sigmaC_pop))[,,1:(length(data$years) - j),,,drop = FALSE])

  # Adjust sigmaD
  retro_parameters$ln_sigmaD <- parameters$ln_sigmaD[,1:(length(data$years) - j),,,drop = FALSE]
  retro_mapping$ln_sigmaD <- factor(array(mapping$ln_sigmaD, dim = dim(parameters$ln_sigmaD))[,1:(length(data$years) - j),,,drop = FALSE])
  retro_parameters$ln_sigmaD_pop <- parameters$ln_sigmaD_pop[,,1:(length(data$years) - j),,,drop = FALSE]
  retro_mapping$ln_sigmaD_pop <- factor(array(mapping$ln_sigmaD_pop, dim = dim(parameters$ln_sigmaD_pop))[,,1:(length(data$years) - j),,,drop = FALSE])

  # Population-specific Fishery ---------------------------------------------
  if(any(data$UseFishIdx_pop == 1) || any(data$UseFishAgeComps_pop == 1) || any(data$UseFishLenComps_pop == 1)) {
    retro_data$ObsFishIdx_pop    <- data$ObsFishIdx_pop[,,1:(length(data$years) - j),,,drop = FALSE]
    retro_data$ObsFishIdx_pop_SE <- data$ObsFishIdx_pop_SE[,,1:(length(data$years) - j),,,drop = FALSE]
    retro_data$ObsFishAgeComps_pop <- data$ObsFishAgeComps_pop[,,1:(length(data$years) - j),,,,,drop = FALSE]
    retro_data$ObsFishLenComps_pop <- data$ObsFishLenComps_pop[,,1:(length(data$years) - j),,,,,drop = FALSE]
    retro_data$ObsFishAgeComps_discard_pop <- data$ObsFishAgeComps_discard_pop[,,1:(length(data$years) - j),,,,,drop = FALSE]
    retro_data$ObsFishLenComps_discard_pop <- data$ObsFishLenComps_discard_pop[,,1:(length(data$years) - j),,,,,drop = FALSE]
  }

# Survey ------------------------------------------------------------------

  # Survey index and compositions
  retro_data$ObsSrvIdx <- data$ObsSrvIdx[,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$ObsSrvIdx_SE <- data$ObsSrvIdx_SE[,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$ObsSrvAgeComps <- data$ObsSrvAgeComps[,1:(length(data$years) - j),,,,,drop = FALSE]
  retro_data$ObsSrvLenComps <- data$ObsSrvLenComps[,1:(length(data$years) - j),,,,,drop = FALSE]

  # Survey selectivity deviations, their bin deviations and bicubic year weights, projected years kept
  for(devs_name in c("ln_srvsel_devs", "ln_srvsel_bin_devs")) {
    retro_parameters[[devs_name]] <- peel_year_dim(parameters[[devs_name]], 2, n_fitted, n_keep)
    retro_mapping[[devs_name]] <- peel_map(mapping[[devs_name]], parameters[[devs_name]], 2, n_fitted, n_keep)
    retro_data[[paste0("map_", devs_name)]] <- peel_year_dim(data[[paste0("map_", devs_name)]], 2, n_fitted, n_keep)
  } # end devs_name loop
  retro_data$srv_sel_bicubic_Wyr <- peel_year_dim(data$srv_sel_bicubic_Wyr, 2, n_fitted, n_keep)

  # Catchability deviations, both fleets, projected years kept
  for(prefix in c("fish", "srv")) {
    devs_name <- paste0("ln_", prefix, "_q_devs")
    if(is.null(parameters[[devs_name]])) next
    retro_parameters[[devs_name]] <- peel_year_dim(parameters[[devs_name]], 2, n_fitted, n_keep)
    retro_mapping[[devs_name]] <- peel_map(mapping[[devs_name]], parameters[[devs_name]], 2, n_fitted, n_keep)
    retro_data[[paste0("map_", devs_name)]] <- peel_year_dim(data[[paste0("map_", devs_name)]], 2, n_fitted, n_keep)
  } # end prefix loop

  # Survey selectivity and catchability blocks
  retro_data$srv_q_blocks <- data$srv_q_blocks[,1:(length(data$years) - j),, drop = FALSE]
  retro_data$srv_sel_blocks <- data$srv_sel_blocks[,1:(length(data$years) - j),, drop = FALSE]

  # Survey selectivity form and bicubic spline stuff (mirrors the fishery truncation above)
  retro_data$srv_sel_model <- data$srv_sel_model[,1:(length(data$years) - j),, drop = FALSE]
  retro_data$srv_sel_bicubic_binnodes <- data$srv_sel_bicubic_binnodes[,1:(length(data$years) - j),, drop = FALSE]
  retro_data$srv_sel_bicubic_yrnodes <- data$srv_sel_bicubic_yrnodes[,1:(length(data$years) - j),, drop = FALSE]
  retro_data$srv_sel_bicubic_selstyr <- data$srv_sel_bicubic_selstyr[,1:(length(data$years) - j),, drop = FALSE]
  retro_data$srv_sel_bicubic_nselbins <- data$srv_sel_bicubic_nselbins[,1:(length(data$years) - j),, drop = FALSE]

  # Adjust survey parameter blocks
  retro_parameters$ln_srv_q <- parameters$ln_srv_q[,1:max(retro_data$srv_q_blocks),,drop = FALSE]
  retro_parameters$srv_fixed_sel_pars <- parameters$srv_fixed_sel_pars[,,1:max(retro_data$srv_sel_blocks),,,drop = FALSE]

  # Adjust survey mapping
  retro_mapping$ln_srv_q <- factor(array(mapping$ln_srv_q, dim = dim(parameters$ln_srv_q))[,1:max(retro_data$srv_q_blocks),,drop = FALSE])
  retro_mapping$srv_fixed_sel_pars <- factor(array(mapping$srv_fixed_sel_pars, dim = dim(parameters$srv_fixed_sel_pars))[,,1:max(retro_data$srv_sel_blocks),,,drop = FALSE])

# Population-specific Survey ----------------------------------------------
if(any(data$UseSrvIdx_pop == 1) || any(data$UseSrvAgeComps_pop == 1) || any(data$UseSrvLenComps_pop == 1)) {
  retro_data$ObsSrvIdx_pop    <- data$ObsSrvIdx_pop[,,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$ObsSrvIdx_pop_SE <- data$ObsSrvIdx_pop_SE[,,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$ObsSrvAgeComps_pop <- data$ObsSrvAgeComps_pop[,,1:(length(data$years) - j),,,,,drop = FALSE]
  retro_data$ObsSrvLenComps_pop <- data$ObsSrvLenComps_pop[,,1:(length(data$years) - j),,,,,drop = FALSE]
}

# Conditional Age-at-Length ------------------------------------------------

  # trimmed here so the peeled data list covers only the years it keeps
  if(!is.null(data$ObsFish_caal)) {
    retro_data$ObsFish_caal <- data$ObsFish_caal[,1:(length(data$years) - j),,,,,,drop = FALSE]
    retro_data$UseFish_caal <- data$UseFish_caal[,1:(length(data$years) - j),,,,drop = FALSE]
    retro_data$ISS_Fish_caal <- data$ISS_Fish_caal[,1:(length(data$years) - j),,,,,drop = FALSE]
    retro_data$Fish_caal_Type <- data$Fish_caal_Type[1:(length(data$years) - j),,drop = FALSE]
    if(!is.null(data$Wt_Fish_caal)) retro_data$Wt_Fish_caal <- data$Wt_Fish_caal[,1:(length(data$years) - j),,,,,drop = FALSE]
  }

  if(!is.null(data$ObsSrv_caal)) {
    retro_data$ObsSrv_caal <- data$ObsSrv_caal[,1:(length(data$years) - j),,,,,,drop = FALSE]
    retro_data$UseSrv_caal <- data$UseSrv_caal[,1:(length(data$years) - j),,,,drop = FALSE]
    retro_data$ISS_Srv_caal <- data$ISS_Srv_caal[,1:(length(data$years) - j),,,,,drop = FALSE]
    retro_data$Srv_caal_Type <- data$Srv_caal_Type[1:(length(data$years) - j),,drop = FALSE]
    if(!is.null(data$Wt_Srv_caal)) retro_data$Wt_Srv_caal <- data$Wt_Srv_caal[,1:(length(data$years) - j),,,,,drop = FALSE]
  }

# Movement ----------------------------------------------------------------

  if(data$n_regions > 1) {
    # Movement stuff
    retro_parameters$move_pars <- parameters$move_pars[,,,1:(length(data$years) - j),,,,drop = FALSE]
    retro_parameters$move_devs <- peel_year_dim(parameters$move_devs, 4, n_fitted, n_keep) # projected years kept
    retro_mapping$move_pars <- factor(array(mapping$move_pars, dim = dim(parameters$move_pars))[,,,1:(length(data$years) - j),,,,drop = FALSE])
    retro_mapping$move_devs <- peel_map(mapping$move_devs, parameters$move_devs, 4, n_fitted, n_keep)
    retro_data$Fixed_Movement <- data$Fixed_Movement[,,,1:(length(data$years) - j),,,,drop = FALSE]
    retro_data$sgl_seas_spawning_movement <- data$sgl_seas_spawning_movement[,,,1:(length(data$years) - j),,,drop = FALSE]
    retro_data$ctmc_move_dat <- retro_data$ctmc_move_dat[which(data$ctmc_move_dat$years %in% 1:(length(data$years) - j)),]
    retro_data$map_move_devs <- peel_year_dim(data$map_move_devs, 4, n_fitted, n_keep)
  }

# Tagging -----------------------------------------------------------------

  if(any(data$use_conv_fish_tagging == 1)) {
    # Tag reporting
    retro_data$conv_tag_fish_reporting_blocks <- data$conv_tag_fish_reporting_blocks[,1:(length(data$years) - j),, drop = FALSE]
    if(!is.na(sum(retro_data$conv_tag_fish_reporting_blocks))) {
      retro_parameters$conv_tag_fish_reporting_pars <- parameters$conv_tag_fish_reporting_pars[,1:max(retro_data$conv_tag_fish_reporting_blocks),,drop = FALSE]
      retro_mapping$conv_tag_fish_reporting_pars <- factor(array(mapping$conv_tag_fish_reporting_pars, dim = dim(parameters$conv_tag_fish_reporting_pars))[,1:max(retro_data$conv_tag_fish_reporting_blocks),,drop = FALSE])
      if(is.data.frame(retro_data$conv_tag_fishrep_prior)) { # trim fish erporting prior
        retro_data$conv_tag_fishrep_prior <- retro_data$conv_tag_fishrep_prior[retro_data$conv_tag_fishrep_prior$block <= max(retro_data$conv_tag_fish_reporting_blocks),,drop = FALSE]
      }
    }

    # Tag cohort stuff
    Tag_Release_Ind <- as.matrix(data$conv_tag_release_indicator)
    retro_data$conv_tag_release_indicator <- as.matrix(Tag_Release_Ind[which(Tag_Release_Ind[,2] %in% 1:(length(data$years) - j)),,drop = FALSE])
    retro_data$conv_tag_release_platform <- data$conv_tag_release_platform[seq_len(nrow(retro_data$conv_tag_release_indicator)),,drop = FALSE]
    retro_data$n_conv_tag_cohorts <- nrow(retro_data$conv_tag_release_indicator)
    retro_data$conv_tagged_fish <- data$conv_tagged_fish[seq_len(nrow(retro_data$conv_tag_release_indicator)),,,,drop = FALSE] # remove data (not necessary, but helps with computational cost if using tagging)
    retro_data$obs_conv_tag_fish_recap <- data$obs_conv_tag_fish_recap[,,seq_len(nrow(retro_data$conv_tag_release_indicator)),,,,,,drop = FALSE] # remove data (not necessary, but helps with computational cost)
  }


# Data Weights, Composition Stuff, and use indicators ------------------------------------------------------------

  # Data weights and composition stuff
  retro_data$Wt_FishAgeComps <- data$Wt_FishAgeComps[,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$Wt_FishAgeComps_discard <- data$Wt_FishAgeComps_discard[,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$Wt_SrvAgeComps <- data$Wt_SrvAgeComps[,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$Wt_FishLenComps <- data$Wt_FishLenComps[,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$Wt_FishLenComps_discard <- data$Wt_FishLenComps_discard[,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$Wt_SrvLenComps <- data$Wt_SrvLenComps[,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$FishAgeComps_Type <- data$FishAgeComps_Type[1:(length(data$years) - j),,drop = FALSE]
  retro_data$FishLenComps_Type <- data$FishLenComps_Type[1:(length(data$years) - j),,drop = FALSE]
  retro_data$FishAgeComps_discard_Type <- data$FishAgeComps_discard_Type[1:(length(data$years) - j),,drop = FALSE]
  retro_data$FishLenComps_discard_Type <- data$FishLenComps_discard_Type[1:(length(data$years) - j),,drop = FALSE]
  retro_data$SrvLenComps_Type <- data$SrvLenComps_Type[1:(length(data$years) - j),,drop = FALSE]
  retro_data$SrvAgeComps_Type <- data$SrvAgeComps_Type[1:(length(data$years) - j),,drop = FALSE]
  if(length(dim(data$Wt_Catch)) == 4) retro_data$Wt_Catch <- data$Wt_Catch[,1:(length(data$years) - j),,,drop = FALSE] # Catch is dim = 4, b/c can accept scalar or array
  if(length(dim(data$Wt_Discard)) == 4) retro_data$Wt_Discard <- data$Wt_Discard[,1:(length(data$years) - j),,,drop = FALSE] # Discard is dim = 4, b/c can accept scalar or array

  # data use indicators
  retro_data$UseFishAgeComps <- data$UseFishAgeComps[,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$UseFishAgeComps_discard <- data$UseFishAgeComps_discard[,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$UseFishIdx <- data$UseFishIdx[,1:(length(data$years) - j),,,drop = FALSE]
  n_keep <- length(data$years) - j
  at_age_arrays <- c("ObsCatchAA", "UseCatchAA", "ObsCatchAA_SE",
                     "ObsDiscardAA", "UseDiscardAA", "ObsDiscardAA_SE",
                     "ObsSrvIdxAA", "UseSrvIdxAA", "ObsSrvIdxAA_SE")
  for(array_name in at_age_arrays) {
    if(!is.null(data[[array_name]])) retro_data[[array_name]] <- data[[array_name]][,1:n_keep,,,,,drop = FALSE]
  } # end array_name loop
  at_age_pop_arrays <- c("ObsCatchAA_pop", "UseCatchAA_pop", "ObsCatchAA_pop_SE",
                         "ObsDiscardAA_pop", "UseDiscardAA_pop", "ObsDiscardAA_pop_SE",
                         "ObsSrvIdxAA_pop", "UseSrvIdxAA_pop", "ObsSrvIdxAA_pop_SE")
  for(array_name in at_age_pop_arrays) {
    if(!is.null(data[[array_name]])) retro_data[[array_name]] <- data[[array_name]][,,1:n_keep,,,,,drop = FALSE]
  } # end array_name loop

  # the aggregation settings have a year dim of their own now, so a peel
  # trims them alongside the observations they describe
  at_age_types <- c("CatchAA_Type", "DiscardAA_Type", "SrvIdxAA_Type",
                    "CatchAA_pop_Type", "DiscardAA_pop_Type", "SrvIdxAA_pop_Type")
  for(type_name in at_age_types) {
    if(!is.null(dim(data[[type_name]]))) {
      retro_data[[type_name]] <- data[[type_name]][1:n_keep, , drop = FALSE]
    }
  } # end type_name loop

  retro_data$UseCatch <- data$UseCatch[,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$UseDiscard <- data$UseDiscard[,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$UseFishLenComps <- data$UseFishLenComps[,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$UseFishLenComps_discard <- data$UseFishLenComps_discard[,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$UseSrvAgeComps <- data$UseSrvAgeComps[,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$UseSrvIdx <- data$UseSrvIdx[,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$UseSrvLenComps <- data$UseSrvLenComps[,1:(length(data$years) - j),,,drop = FALSE]

  # Pop-specific weights
  if(length(dim(data$Wt_Catch_pop)) == 5) retro_data$Wt_Catch_pop <- data$Wt_Catch_pop[,,1:(length(data$years) - j),,,drop = FALSE]
  if(length(dim(data$Wt_Discard_pop)) == 5) retro_data$Wt_Discard_pop <- data$Wt_Discard_pop[,,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$Wt_FishAgeComps_pop <- data$Wt_FishAgeComps_pop[,,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$Wt_FishLenComps_pop <- data$Wt_FishLenComps_pop[,,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$Wt_FishAgeComps_discard_pop <- data$Wt_FishAgeComps_discard_pop[,,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$Wt_FishLenComps_discard_pop <- data$Wt_FishLenComps_discard_pop[,,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$Wt_SrvAgeComps_pop  <- data$Wt_SrvAgeComps_pop[,,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$Wt_SrvLenComps_pop  <- data$Wt_SrvLenComps_pop[,,1:(length(data$years) - j),,,,drop = FALSE]

  # Pop-specific composition types
  retro_data$FishAgeComps_pop_Type <- data$FishAgeComps_pop_Type[1:(length(data$years) - j),,drop = FALSE]
  retro_data$FishLenComps_pop_Type <- data$FishLenComps_pop_Type[1:(length(data$years) - j),,drop = FALSE]
  retro_data$FishAgeComps_discard_pop_Type <- data$FishAgeComps_discard_pop_Type[1:(length(data$years) - j),,drop = FALSE]
  retro_data$FishLenComps_discard_pop_Type <- data$FishLenComps_discard_pop_Type[1:(length(data$years) - j),,drop = FALSE]
  retro_data$SrvAgeComps_pop_Type  <- data$SrvAgeComps_pop_Type[1:(length(data$years) - j),,drop = FALSE]
  retro_data$SrvLenComps_pop_Type  <- data$SrvLenComps_pop_Type[1:(length(data$years) - j),,drop = FALSE]

  # Pop-specific ISS
  retro_data$ISS_FishAgeComps_pop <- data$ISS_FishAgeComps_pop[,,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$ISS_FishLenComps_pop <- data$ISS_FishLenComps_pop[,,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$ISS_FishAgeComps_discard_pop <- data$ISS_FishAgeComps_discard_pop[,,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$ISS_FishLenComps_discard_pop <- data$ISS_FishLenComps_discard_pop[,,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$ISS_SrvAgeComps_pop  <- data$ISS_SrvAgeComps_pop[,,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$ISS_SrvLenComps_pop  <- data$ISS_SrvLenComps_pop[,,1:(length(data$years) - j),,,,drop = FALSE]

  # Pop-specific use indicators
  retro_data$UseFishAgeComps_pop <- data$UseFishAgeComps_pop[,,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$UseFishLenComps_pop <- data$UseFishLenComps_pop[,,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$UseFishAgeComps_discard_pop <- data$UseFishAgeComps_discard_pop[,,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$UseFishLenComps_discard_pop <- data$UseFishLenComps_discard_pop[,,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$UseFishIdx_pop      <- data$UseFishIdx_pop[,,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$UseSrvAgeComps_pop  <- data$UseSrvAgeComps_pop[,,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$UseSrvLenComps_pop  <- data$UseSrvLenComps_pop[,,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$UseSrvIdx_pop       <- data$UseSrvIdx_pop[,,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$UseCatch_pop <- data$UseCatch_pop[,,1:(length(data$years) - j),,,drop = FALSE]
  retro_data$UseDiscard_pop <- data$UseDiscard_pop[,,1:(length(data$years) - j),,,drop = FALSE]

  # Input sample sizes
  retro_data$ISS_FishAgeComps <- data$ISS_FishAgeComps[,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$ISS_FishAgeComps_discard <- data$ISS_FishAgeComps_discard[,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$ISS_SrvAgeComps <- data$ISS_SrvAgeComps[,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$ISS_FishLenComps <- data$ISS_FishLenComps[,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$ISS_FishLenComps_discard <- data$ISS_FishLenComps_discard[,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$ISS_SrvLenComps <- data$ISS_SrvLenComps[,1:(length(data$years) - j),,,,drop = FALSE]

  retro_data$ISS_FishAgeComps_pop <- data$ISS_FishAgeComps_pop[,,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$ISS_FishAgeComps_discard_pop <- data$ISS_FishAgeComps_discard_pop[,,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$ISS_SrvAgeComps_pop <- data$ISS_SrvAgeComps_pop[,,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$ISS_FishLenComps_pop <- data$ISS_FishLenComps_pop[,,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$ISS_FishLenComps_discard_pop <- data$ISS_FishLenComps_discard_pop[,,1:(length(data$years) - j),,,,drop = FALSE]
  retro_data$ISS_SrvLenComps_pop <- data$ISS_SrvLenComps_pop[,,1:(length(data$years) - j),,,,drop = FALSE]


  # DSEM --------------------------------------------------------------------
  if(!is.null(retro_data$dsem_model)) {
    peeled <- peel_dsem_years(retro_data, retro_parameters, retro_mapping, length(retro_data$years) + retro_data$n_proj_yrs_devs)
    retro_data <- peeled$data
    retro_parameters <- peeled$parameters
    retro_mapping <- peeled$mapping
  }

  return(list(retro_data = retro_data,
              retro_parameters = retro_parameters,
              retro_mapping = retro_mapping))

} # end function

#' Truncate index covariances and index weights for one retrospective peel
#'
#' Helper function used within \code{\link{do_retrospective}}. A multivariate normal index
#' likelihood uses one covariance row per observation used (ordered by region, then year,
#' then season), so the covariance is cut to the observations a peel keeps. Index weights
#' supplied by year are truncated as well. Called after any data lags are applied.
#'
#' @param retro_data Truncated data list from \code{\link{truncate_yr}}, with any data lags
#'   already applied.
#' @param data Full data list the peel was taken from.
#'
#' @returns \code{retro_data} with its index covariances and index weights matching the
#'   observations the peel kept.
#'
#' @keywords internal
truncate_idx_cov <- function(retro_data, data) {

  n_keep <- length(retro_data$years)

  cut_cov <- function(cov_list, use_full, use_new, n_fleets) {
    if(is.null(cov_list)) return(cov_list)
    for(f in seq_len(n_fleets)) {
      if(is.null(cov_list[[f]])) next
      d_full <- dim(use_full)[1:3]
      d_new <- dim(use_new)[1:3]
      full <- arrayInd(which(array(use_full[,,,f], dim = d_full) == 1), d_full) # region, year and season of each row
      keep <- arrayInd(which(array(use_new[,,,f], dim = d_new) == 1), d_new) # the cells the peel kept
      rows <- match(paste(keep[,1], keep[,2], keep[,3]), paste(full[,1], full[,2], full[,3]))
      cov_list[[f]] <- cov_list[[f]][rows, rows, drop = FALSE]
    } # end f loop
    return(cov_list)
  }

  retro_data$SrvIdx_Cov <- cut_cov(data$SrvIdx_Cov, data$UseSrvIdx, retro_data$UseSrvIdx, data$n_srv_fleets)
  retro_data$FishIdx_Cov <- cut_cov(data$FishIdx_Cov, data$UseFishIdx, retro_data$UseFishIdx, data$n_fish_fleets)

  # the index weights multiply the likelihood year by year, so an array supplied over the full
  # period is non-conformable once the peel has shortened it
  if(length(dim(data$Wt_FishIdx)) == 4) retro_data$Wt_FishIdx <- data$Wt_FishIdx[,1:n_keep,,,drop = FALSE]
  if(length(dim(data$Wt_SrvIdx)) == 4) retro_data$Wt_SrvIdx <- data$Wt_SrvIdx[,1:n_keep,,,drop = FALSE]
  if(length(dim(data$Wt_FishIdx_pop)) == 5) retro_data$Wt_FishIdx_pop <- data$Wt_FishIdx_pop[,,1:n_keep,,,drop = FALSE]
  if(length(dim(data$Wt_SrvIdx_pop)) == 5) retro_data$Wt_SrvIdx_pop <- data$Wt_SrvIdx_pop[,,1:n_keep,,,drop = FALSE]

  return(retro_data)

} # end function




#' Run a retrospective analysis
#'
#' Refits the model with the terminal years removed one peel at a time, and returns spawning
#' stock biomass and recruitment from each peel. Data lags and Francis reweighting can be
#' applied within each peel, and peels can be run in sequence or in parallel.
#'
#' @param n_retro Number of retrospective peels (required). \code{0} fits the full data
#'   only.
#' @param data List of data inputs used for the RTMB model.
#' @param parameters Parameter list used for the RTMB model.
#' @param mapping List of parameter mappings used for the RTMB model.
#' @param random Character vector of random effects (default = \code{NULL}).
#' @param do_par Whether to run the peels in parallel, \code{TRUE} or \code{FALSE}
#'   (required).
#' @param n_cores Number of cores to use (required when \code{do_par = TRUE}).
#' @param newton_loops Number of Newton steps taken after \code{nlminb()} in each fit
#'   (default = \code{3}).
#' @param do_francis Whether to apply Francis reweighting within each peel
#'   (default = \code{FALSE}). See \code{\link{run_francis}}.
#' @param n_francis_iter Number of Francis reweighting iterations (default = \code{NULL},
#'   required when \code{do_francis = TRUE}).
#' @param nlminb_control Control list for \code{stats::nlminb()}
#'   (default = \code{list(iter.max = 1e5, eval.max = 1e5, rel.tol = 1e-15)}). Not
#'   currently used, so each peel is fit with the \code{\link{fit_model}} defaults.
#' @param do_sdrep Whether to run \code{RTMB::sdreport()} on each peel and return
#'   \code{pdHess} and \code{max_grad} (default = \code{FALSE}).
#' @param fishidx_datalag Lag in years for the fishery index
#'   \code{[n_regions x n_fish_fleets]} (default = zeros). A lag of \code{k} removes the
#'   last \code{k} years of these data from each peel, which mimics data that arrive after
#'   the terminal year. The other \code{_datalag} arguments work the same way.
#' @param fishage_datalag Lag in years for fishery age compositions
#'   \code{[n_regions x n_fish_fleets]} (default = zeros).
#' @param fishlen_datalag Lag in years for fishery length compositions
#'   \code{[n_regions x n_fish_fleets]} (default = zeros).
#' @param fishage_discard_datalag Lag in years for fishery discard age compositions
#'   \code{[n_regions x n_fish_fleets]} (default = zeros).
#' @param fishlen_discard_datalag Lag in years for fishery discard length compositions
#'   \code{[n_regions x n_fish_fleets]} (default = zeros).
#' @param srvidx_datalag Lag in years for the survey index
#'   \code{[n_regions x n_srv_fleets]} (default = zeros).
#' @param srvage_datalag Lag in years for survey age compositions
#'   \code{[n_regions x n_srv_fleets]} (default = zeros).
#' @param srvlen_datalag Lag in years for survey length compositions
#'   \code{[n_regions x n_srv_fleets]} (default = zeros).
#' @param fishidx_pop_datalag Lag in years for the fishery index by population
#'   \code{[n_pop x n_regions x n_fish_fleets]} (default = zeros).
#' @param fishage_pop_datalag Lag in years for fishery age compositions by population
#'   \code{[n_pop x n_regions x n_fish_fleets]} (default = zeros).
#' @param fishlen_pop_datalag Lag in years for fishery length compositions by population
#'   \code{[n_pop x n_regions x n_fish_fleets]} (default = zeros).
#' @param fishage_discard_pop_datalag Lag in years for fishery discard age compositions by
#'   population \code{[n_pop x n_regions x n_fish_fleets]} (default = zeros).
#' @param fishlen_discard_pop_datalag Lag in years for fishery discard length compositions
#'   by population \code{[n_pop x n_regions x n_fish_fleets]} (default = zeros).
#' @param srvidx_pop_datalag Lag in years for the survey index by population
#'   \code{[n_pop x n_regions x n_srv_fleets]} (default = zeros).
#' @param srvage_pop_datalag Lag in years for survey age compositions by population
#'   \code{[n_pop x n_regions x n_srv_fleets]} (default = zeros).
#' @param srvlen_pop_datalag Lag in years for survey length compositions by population
#'   \code{[n_pop x n_regions x n_srv_fleets]} (default = zeros).
#' @param conv_tag_datalag Lag in years for conventional tagging data (default = \code{0}).
#'   Tag cohorts released in the last \code{conv_tag_datalag} years are removed from each
#'   peel.
#' @param return_models Whether to also return the fitted model from each peel
#'   (default = \code{FALSE}).
#'
#' @return A data frame of retrospective spawning stock biomass and recruitment, with class
#'   \code{sporc_retro} so it can be passed to \code{plot()}. Columns:
#'   \itemize{
#'     \item \code{Pop}, \code{Region}, \code{Year}: Population, region and year index
#'     \item \code{value}: Estimated value
#'     \item \code{Type}: \code{"SSB"} or \code{"Recruitment"}
#'     \item \code{peel}: Peel number (0 = full data, 1 = 1-year peel, etc.)
#'     \item \code{pdHess}, \code{max_grad}: Whether the Hessian is positive definite, and
#'       the maximum absolute gradient of the fixed effects (only when
#'       \code{do_sdrep = TRUE})
#'   }
#'   When \code{return_models = TRUE}, a list with \code{retro_df} (the data frame above)
#'   and \code{retro_models} (the fitted models, named \code{peel_0}, \code{peel_1},
#'   etc.).
#'
#' @export do_retrospective
#' @family Model Diagnostics
#'
#' @import RTMB
#' @import dplyr
#' @import future.apply
#' @import future
#' @import progressr
#' @importFrom reshape2 melt
#' @importFrom stats nlminb optimHess
do_retrospective <- function(
  n_retro,
  data,
  parameters,
  mapping,
  random = NULL,
  do_par,
  n_cores,
  newton_loops = 3,
  do_francis = FALSE,
  n_francis_iter = NULL,
  nlminb_control = list(iter.max = 1e5, eval.max = 1e5, rel.tol = 1e-15),
  do_sdrep = FALSE,
  fishidx_datalag = array(0, dim = c(data$n_regions, data$n_fish_fleets)),
  fishage_datalag = array(0, dim = c(data$n_regions, data$n_fish_fleets)),
  fishlen_datalag = array(0, dim = c(data$n_regions, data$n_fish_fleets)),
  fishage_discard_datalag = array(0, dim = c(data$n_regions, data$n_fish_fleets)),
  fishlen_discard_datalag = array(0, dim = c(data$n_regions, data$n_fish_fleets)),
  srvidx_datalag = array(0, dim = c(data$n_regions, data$n_srv_fleets)),
  srvage_datalag = array(0, dim = c(data$n_regions, data$n_srv_fleets)),
  srvlen_datalag = array(0, dim = c(data$n_regions, data$n_srv_fleets)),
  fishidx_pop_datalag = array(0, dim = c(data$n_pop, data$n_regions, data$n_fish_fleets)),
  fishage_pop_datalag = array(0, dim = c(data$n_pop, data$n_regions, data$n_fish_fleets)),
  fishlen_pop_datalag = array(0, dim = c(data$n_pop, data$n_regions, data$n_fish_fleets)),
  fishage_discard_pop_datalag = array(0, dim = c(data$n_pop, data$n_regions, data$n_fish_fleets)),
  fishlen_discard_pop_datalag = array(0, dim = c(data$n_pop, data$n_regions, data$n_fish_fleets)),
  srvidx_pop_datalag = array(0, dim = c(data$n_pop, data$n_regions, data$n_srv_fleets)),
  srvage_pop_datalag = array(0, dim = c(data$n_pop, data$n_regions, data$n_srv_fleets)),
  srvlen_pop_datalag = array(0, dim = c(data$n_pop, data$n_regions, data$n_srv_fleets)),
  conv_tag_datalag = 0,
  return_models = FALSE
) {

  # Loop through retrospective (no parrallelization)
  if(do_par == FALSE) {

    retro_all <- data.frame()
    retro_models <- list()

    for(j in 0:n_retro) {

      # truncate data
      init <- truncate_yr(j = j, data = data, parameters = parameters, mapping = mapping)

      # Fishery Data Lags
      start_col <- length(init$retro_data$years) # get start index
      for(f in 1:data$n_fish_fleets) {
        for(r in 1:data$n_regions) {
          # get lag indices
          fishage_tmp_lag <- fishage_datalag[r,f]
          fishlen_tmp_lag <- fishlen_datalag[r,f]
          fishage_discard_tmp_lag <- fishage_discard_datalag[r,f]
          fishlen_discard_tmp_lag <- fishlen_discard_datalag[r,f]
          fishidx_tmp_lag <- fishidx_datalag[r,f]
          # fishery ages
          if(fishage_tmp_lag > 0) {
            fishage_end_col <- max(start_col - fishage_tmp_lag + 1, 1) # get end index
            init$retro_data$UseFishAgeComps[r, start_col:fishage_end_col,, f] <- 0 # input 0 to lag incoming data into assessment
          }
          # fishery lengths
          if(fishlen_tmp_lag > 0) {
            fishlen_end_col <- max(start_col - fishlen_tmp_lag + 1, 1) # get end index
            init$retro_data$UseFishLenComps[r, start_col:fishlen_end_col,, f] <- 0 # input 0 to lag incoming data into assessment
          }
          # fishery ages discard
          if(fishage_discard_tmp_lag > 0) {
            fishage_discard_end_col <- max(start_col - fishage_discard_tmp_lag + 1, 1) # get end index
            init$retro_data$UseFishAgeComps_discard[r, start_col:fishage_discard_end_col,, f] <- 0 # input 0 to lag incoming data into assessment
          }
          # fishery lengths discard
          if(fishlen_discard_tmp_lag > 0) {
            fishlen_discard_end_col <- max(start_col - fishlen_discard_tmp_lag + 1, 1) # get end index
            init$retro_data$UseFishLenComps_discard[r, start_col:fishlen_discard_end_col,, f] <- 0 # input 0 to lag incoming data into assessment
          }
          # fishery index
          if(fishidx_tmp_lag > 0) {
            fishidx_end_col <- max(start_col - fishidx_tmp_lag + 1, 1) # get end index
            init$retro_data$UseFishIdx[r, start_col:fishidx_end_col,, f] <- 0 # input 0 to lag incoming data into assessment
          }
        } # end r loop
      } # end f loop

      # Survey Data Lags
      for(f in 1:data$n_srv_fleets) {
        for(r in 1:data$n_regions) {
          # get lag indices
          srvage_tmp_lag <- srvage_datalag[r,f]
          srvlen_tmp_lag <- srvlen_datalag[r,f]
          srvidx_tmp_lag <- srvidx_datalag[r,f]
          # survey ages
          if(srvage_tmp_lag > 0) {
            srvage_end_col <- max(start_col - srvage_tmp_lag + 1, 1) # get end index
            init$retro_data$UseSrvAgeComps[r, start_col:srvage_end_col,, f] <- 0 # input 0 to lag incoming data into assessment
          }
          # survey lengths
          if(srvlen_tmp_lag > 0) {
            srvlen_end_col <- max(start_col - srvlen_tmp_lag + 1, 1) # get end index
            init$retro_data$UseSrvLenComps[r, start_col:srvlen_end_col,, f] <- 0 # input 0 to lag incoming data into assessment
          }
          # survey index
          if(srvidx_tmp_lag > 0) {
            srvidx_end_col <- max(start_col - srvidx_tmp_lag + 1, 1) # get end index
            init$retro_data$UseSrvIdx[r, start_col:srvidx_end_col,, f] <- 0 # input 0 to lag incoming data into assessment
          }
        } # end r loop
      } # end f loop

      # Population-specific Fishery Data Lags
      for(p in 1:data$n_pop) {
        for(f in 1:data$n_fish_fleets) {
          for(r in 1:data$n_regions) {
            if(fishage_pop_datalag[p,r,f] > 0) {
              fishage_pop_end_col <- max(start_col - fishage_pop_datalag[p,r,f] + 1, 1)
              init$retro_data$UseFishAgeComps_pop[p, r, start_col:fishage_pop_end_col,, f] <- 0
            }
            if(fishlen_pop_datalag[p,r,f] > 0) {
              fishlen_pop_end_col <- max(start_col - fishlen_pop_datalag[p,r,f] + 1, 1)
              init$retro_data$UseFishLenComps_pop[p, r, start_col:fishlen_pop_end_col,, f] <- 0
            }
            if(fishage_discard_pop_datalag[p,r,f] > 0) {
              fishage_discard_pop_end_col <- max(start_col - fishage_discard_pop_datalag[p,r,f] + 1, 1)
              init$retro_data$UseFishAgeComps_discard_pop[p, r, start_col:fishage_discard_pop_end_col,, f] <- 0
            }
            if(fishlen_discard_pop_datalag[p,r,f] > 0) {
              fishlen_discard_pop_end_col <- max(start_col - fishlen_discard_pop_datalag[p,r,f] + 1, 1)
              init$retro_data$UseFishLenComps_discard_pop[p, r, start_col:fishlen_discard_pop_end_col,, f] <- 0
            }
            if(fishidx_pop_datalag[p,r,f] > 0) {
              fishidx_pop_end_col <- max(start_col - fishidx_pop_datalag[p,r,f] + 1, 1)
              init$retro_data$UseFishIdx_pop[p, r, start_col:fishidx_pop_end_col,, f] <- 0
            }
          } # end r loop
        } # end f loop
      } # end p loop

      # Population-specific Survey Data Lags
      for(p in 1:data$n_pop) {
        for(f in 1:data$n_srv_fleets) {
          for(r in 1:data$n_regions) {
            if(srvage_pop_datalag[p,r,f] > 0) {
              srvage_pop_end_col <- max(start_col - srvage_pop_datalag[p,r,f] + 1, 1)
              init$retro_data$UseSrvAgeComps_pop[p, r, start_col:srvage_pop_end_col,, f] <- 0
            }
            if(srvlen_pop_datalag[p,r,f] > 0) {
              srvlen_pop_end_col <- max(start_col - srvlen_pop_datalag[p,r,f] + 1, 1)
              init$retro_data$UseSrvLenComps_pop[p, r, start_col:srvlen_pop_end_col,, f] <- 0
            }
            if(srvidx_pop_datalag[p,r,f] > 0) {
              srvidx_pop_end_col <- max(start_col - srvidx_pop_datalag[p,r,f] + 1, 1)
              init$retro_data$UseSrvIdx_pop[p, r, start_col:srvidx_pop_end_col,, f] <- 0
            }
          } # end r loop
        } # end f loop
      } # end p loop

      # Tagging Data Lags
      if(conv_tag_datalag > 0) {
        Tag_Release_Ind <- as.matrix(init$retro_data$conv_tag_release_indicator) # get tag release indicator
        tag_end_col <- max(start_col - conv_tag_datalag + 1, 1) # get end index
        init$retro_data$conv_tag_release_indicator <- as.matrix(Tag_Release_Ind[-which(Tag_Release_Ind[,2] %in% start_col:tag_end_col), ]) # remove tag data when lagged
        init$retro_data$n_conv_tag_cohorts <- nrow(init$retro_data$conv_tag_release_indicator)
        init$retro_data$conv_tag_release_platform <- init$retro_data$conv_tag_release_platform[seq_len(nrow(init$retro_data$conv_tag_release_indicator)),]
        init$retro_data$conv_tagged_fish <- init$retro_data$conv_tagged_fish[seq_len(nrow(init$retro_data$conv_tag_release_indicator)),,,,drop = FALSE] # remove data (not necessary, but helps with computational cost if using tagging)
        init$retro_data$obs_conv_tag_fish_recap <- init$retro_data$obs_conv_tag_fish_recap[,,seq_len(nrow(init$retro_data$conv_tag_release_indicator)),,,,,,drop = FALSE] # remove data (not necessary, but helps with computational cost)
      }

      # the covariance and the index weights are cut last, once the lags have settled the use flags
      init$retro_data <- truncate_idx_cov(init$retro_data, data)

      if(do_francis == FALSE) { # don't do francis within retrospective loop

        # run model
        SPoRC_rtmb_model <- fit_model(
          data = init$retro_data,
          parameters = init$retro_parameters,
          mapping = init$retro_mapping,
          random = random,
          newton_loops = newton_loops,
          silent = TRUE
        )

        rep <- SPoRC_rtmb_model$rep # extract report

      } else {

        SPoRC_rtmb_model_francis <- run_francis(data = init$retro_data,
                                                parameters = init$retro_parameters,
                                                mapping = init$retro_mapping,
                                                random = random,
                                                n_francis_iter = n_francis_iter,
                                                newton_loops = newton_loops
                                                )

        SPoRC_rtmb_model <- SPoRC_rtmb_model_francis$obj # extract obj
        rep <- SPoRC_rtmb_model_francis$obj$rep # extract report

      } # end else

      # get ssb and recruitment
      retro_tmp <- reshape2::melt(rep$SSB) %>%
        dplyr::rename(Pop = Var1, Region = Var2, Year = Var3) %>%
        dplyr::mutate(Type = "SSB") %>%
        bind_rows(reshape2::melt(rep$Rec) %>%
                    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3) %>%
                    dplyr::mutate(Type = "Recruitment")) %>%
        dplyr::mutate(peel = j)

      if(do_sdrep == TRUE) {
        sdrep <- RTMB::sdreport(SPoRC_rtmb_model) # get sdreport
        SPoRC_rtmb_model$sd_rep <- sdrep
        # input info about pdHess and gradients
        retro_tmp <- retro_tmp %>%
          dplyr::mutate(pdHess = sdrep$pdHess,
                        max_grad = max(abs(sdrep$gradient.fixed)))
      }

      retro_all <- rbind(retro_all, retro_tmp) # bind all rows
      if(return_models) retro_models[[paste0("peel_", j)]] <- SPoRC_rtmb_model

    } # end j
  } # iterative loop


  # Parrallelize Retrospective Loop
  if(do_par == TRUE) {

    future::plan(future::multisession, workers = n_cores) # set up cores

    progressr::with_progress({

      p <- progressr::progressor(along = 0:n_retro) # progress bar

      results <- future.apply::future_lapply(0:n_retro, function(j) {

        # truncate data
        init <- truncate_yr(j = j, data = data, parameters = parameters, mapping = mapping)

        # Fishery Data Lags
        start_col <- length(init$retro_data$years) # get start index
        for(f in 1:data$n_fish_fleets) {
          for(r in 1:data$n_regions) {
            # get lag indices
            fishage_tmp_lag <- fishage_datalag[r,f]
            fishlen_tmp_lag <- fishlen_datalag[r,f]
            fishage_discard_tmp_lag <- fishage_discard_datalag[r,f]
            fishlen_discard_tmp_lag <- fishlen_discard_datalag[r,f]
            fishidx_tmp_lag <- fishidx_datalag[r,f]
            # fishery ages
            if(fishage_tmp_lag > 0) {
              fishage_end_col <- max(start_col - fishage_tmp_lag + 1, 1) # get end index
              init$retro_data$UseFishAgeComps[r, start_col:fishage_end_col,, f] <- 0 # input 0 to lag incoming data into assessment
            }
            # fishery lengths
            if(fishlen_tmp_lag > 0) {
              fishlen_end_col <- max(start_col - fishlen_tmp_lag + 1, 1) # get end index
              init$retro_data$UseFishLenComps[r, start_col:fishlen_end_col,, f] <- 0 # input 0 to lag incoming data into assessment
            }
            # fishery ages discard
            if(fishage_discard_tmp_lag > 0) {
              fishage_discard_end_col <- max(start_col - fishage_discard_tmp_lag + 1, 1) # get end index
              init$retro_data$UseFishAgeComps_discard[r, start_col:fishage_discard_end_col,, f] <- 0 # input 0 to lag incoming data into assessment
            }
            # fishery lengths discard
            if(fishlen_discard_tmp_lag > 0) {
              fishlen_discard_end_col <- max(start_col - fishlen_discard_tmp_lag + 1, 1) # get end index
              init$retro_data$UseFishLenComps_discard[r, start_col:fishlen_discard_end_col,, f] <- 0 # input 0 to lag incoming data into assessment
            }
            # fishery index
            if(fishidx_tmp_lag > 0) {
              fishidx_end_col <- max(start_col - fishidx_tmp_lag + 1, 1) # get end index
              init$retro_data$UseFishIdx[r, start_col:fishidx_end_col,, f] <- 0 # input 0 to lag incoming data into assessment
            }
          } # end r loop
        } # end f loop

        # Survey Data Lags
        for(f in 1:data$n_srv_fleets) {
          for(r in 1:data$n_regions) {
            # get lag indices
            srvage_tmp_lag <- srvage_datalag[r,f]
            srvlen_tmp_lag <- srvlen_datalag[r,f]
            srvidx_tmp_lag <- srvidx_datalag[r,f]
            # survey ages
            if(srvage_tmp_lag > 0) {
              srvage_end_col <- max(start_col - srvage_tmp_lag + 1, 1) # get end index
              init$retro_data$UseSrvAgeComps[r, start_col:srvage_end_col,, f] <- 0 # input 0 to lag incoming data into assessment
            }
            # survey lengths
            if(srvlen_tmp_lag > 0) {
              srvlen_end_col <- max(start_col - srvlen_tmp_lag + 1, 1) # get end index
              init$retro_data$UseSrvLenComps[r, start_col:srvlen_end_col,, f] <- 0 # input 0 to lag incoming data into assessment
            }
            # survey index
            if(srvidx_tmp_lag > 0) {
              srvidx_end_col <- max(start_col - srvidx_tmp_lag + 1, 1) # get end index
              init$retro_data$UseSrvIdx[r, start_col:srvidx_end_col,, f] <- 0 # input 0 to lag incoming data into assessment
            }
          } # end r loop
        } # end f loop

        # Population-specific Fishery Data Lags
        for(p in 1:data$n_pop) {
          for(f in 1:data$n_fish_fleets) {
            for(r in 1:data$n_regions) {
              if(fishage_pop_datalag[p,r,f] > 0) {
                fishage_pop_end_col <- max(start_col - fishage_pop_datalag[p,r,f] + 1, 1)
                init$retro_data$UseFishAgeComps_pop[p, r, start_col:fishage_pop_end_col,, f] <- 0
              }
              if(fishlen_pop_datalag[p,r,f] > 0) {
                fishlen_pop_end_col <- max(start_col - fishlen_pop_datalag[p,r,f] + 1, 1)
                init$retro_data$UseFishLenComps_pop[p, r, start_col:fishlen_pop_end_col,, f] <- 0
              }
              if(fishage_discard_pop_datalag[p,r,f] > 0) {
                fishage_discard_pop_end_col <- max(start_col - fishage_discard_pop_datalag[p,r,f] + 1, 1)
                init$retro_data$UseFishAgeComps_discard_pop[p, r, start_col:fishage_discard_pop_end_col,, f] <- 0
              }
              if(fishlen_discard_pop_datalag[p,r,f] > 0) {
                fishlen_discard_pop_end_col <- max(start_col - fishlen_discard_pop_datalag[p,r,f] + 1, 1)
                init$retro_data$UseFishLenComps_discard_pop[p, r, start_col:fishlen_discard_pop_end_col,, f] <- 0
              }
              if(fishidx_pop_datalag[p,r,f] > 0) {
                fishidx_pop_end_col <- max(start_col - fishidx_pop_datalag[p,r,f] + 1, 1)
                init$retro_data$UseFishIdx_pop[p, r, start_col:fishidx_pop_end_col,, f] <- 0
              }
            } # end r loop
          } # end f loop
        } # end p loop

        # Population-specific Survey Data Lags
        for(p in 1:data$n_pop) {
          for(f in 1:data$n_srv_fleets) {
            for(r in 1:data$n_regions) {
              if(srvage_pop_datalag[p,r,f] > 0) {
                srvage_pop_end_col <- max(start_col - srvage_pop_datalag[p,r,f] + 1, 1)
                init$retro_data$UseSrvAgeComps_pop[p, r, start_col:srvage_pop_end_col,, f] <- 0
              }
              if(srvlen_pop_datalag[p,r,f] > 0) {
                srvlen_pop_end_col <- max(start_col - srvlen_pop_datalag[p,r,f] + 1, 1)
                init$retro_data$UseSrvLenComps_pop[p, r, start_col:srvlen_pop_end_col,, f] <- 0
              }
              if(srvidx_pop_datalag[p,r,f] > 0) {
                srvidx_pop_end_col <- max(start_col - srvidx_pop_datalag[p,r,f] + 1, 1)
                init$retro_data$UseSrvIdx_pop[p, r, start_col:srvidx_pop_end_col,, f] <- 0
              }
            } # end r loop
          } # end f loop
        } # end p loop

        # Tagging Data Lags
        if(conv_tag_datalag > 0) {
          Tag_Release_Ind <- as.matrix(init$retro_data$conv_tag_release_indicator) # get tag release indicator
          tag_end_col <- max(start_col - conv_tag_datalag + 1, 1) # get end index
          init$retro_data$conv_tag_release_indicator <- as.matrix(Tag_Release_Ind[-which(Tag_Release_Ind[,2] %in% start_col:tag_end_col), ]) # remove tag data when lagged
          init$retro_data$n_conv_tag_cohorts <- nrow(init$retro_data$conv_tag_release_indicator)
          init$retro_data$conv_tag_release_platform <- init$retro_data$conv_tag_release_platform[seq_len(nrow(init$retro_data$conv_tag_release_indicator)),]
          init$retro_data$conv_tagged_fish <- init$retro_data$conv_tagged_fish[seq_len(nrow(init$retro_data$conv_tag_release_indicator)),,,,drop = FALSE] # remove data (not necessary, but helps with computational cost if using tagging)
          init$retro_data$obs_conv_tag_fish_recap <- init$retro_data$obs_conv_tag_fish_recap[,,seq_len(nrow(init$retro_data$conv_tag_release_indicator)),,,,,,drop = FALSE] # remove data (not necessary, but helps with computational cost)
        }

        # the covariance and the index weights are cut last, once the lags have settled the use flags
        init$retro_data <- truncate_idx_cov(init$retro_data, data)

        if(do_francis == FALSE) { # don't do francis within retrospective loop

          # run model
          SPoRC_rtmb_model <- fit_model(
            data = init$retro_data,
            parameters = init$retro_parameters,
            mapping = init$retro_mapping,
            random = random,
            newton_loops = newton_loops,
            silent = TRUE
          )

          rep <- SPoRC_rtmb_model$rep # extract report

        } else {

          SPoRC_rtmb_model_francis <- run_francis(data = init$retro_data,
                                                  parameters = init$retro_parameters,
                                                  mapping = init$retro_mapping,
                                                  random = random,
                                                  n_francis_iter = n_francis_iter,
                                                  newton_loops = newton_loops
          )

          SPoRC_rtmb_model <- SPoRC_rtmb_model_francis$obj # extract obj
          rep <- SPoRC_rtmb_model_francis$obj$rep # extract report

        } # end else

        retro_tmp <- reshape2::melt(rep$SSB) %>%
          dplyr::rename(Pop = Var1, Region = Var2, Year = Var3) %>%
          dplyr::mutate(Type = "SSB") %>%
          bind_rows(reshape2::melt(rep$Rec) %>%
                      dplyr::rename(Pop = Var1, Region = Var2, Year = Var3) %>%
                      dplyr::mutate(Type = "Recruitment")) %>%
          dplyr::mutate(peel = j)

        if(do_sdrep == TRUE) {
          sdrep <- RTMB::sdreport(SPoRC_rtmb_model) # get sdreport
          SPoRC_rtmb_model$sd_rep <- sdrep

          # input info about pdHess and gradients
          retro_tmp <- retro_tmp %>%
            dplyr::mutate(pdHess = sdrep$pdHess,
                          max_grad = max(abs(sdrep$gradient.fixed)))
        }

        # retro_all <- rbind(retro_all, retro_tmp) # bind all rows

        p() # update progress

        out <- list(df = retro_tmp)
        if(return_models) out$model <- SPoRC_rtmb_model
        out

      }, future.seed = TRUE)

      future::plan(future::sequential)  # Reset
    })

    # collate results
    retro_all <- vector("list", length(results))
    for(i in seq_along(results)) {
      retro_all[[i]] <- results[[i]]$df
    } # end i loop
    retro_all <- dplyr::bind_rows(retro_all)

    # collate models
    retro_models <- NULL
    if(return_models) {
      retro_models <- vector("list", length(results))
      names(retro_models) <- paste0("peel_", 0:n_retro)
      for(i in seq_along(results)) {
        retro_models[[i]] <- results[[i]]$model
      } # end i loop
    } # end if returning models

  } # do parrallelization for retrospective loop

  # label for plot(), the results are still a data frame
  class(retro_all) <- c("sporc_retro", class(retro_all))

  # return models
  if(return_models) {
    return(list(
      retro_df     = retro_all,
      retro_models = retro_models
    ))
  } else {
    return(retro_all)
  }

} # end function

#' Get relative differences from the terminal year of a retrospective analysis
#'
#' Computes the relative difference of each peel from the full-data model (the peel's
#' estimate minus the full-data estimate, divided by the full-data estimate) for spawning
#' stock biomass and recruitment.
#'
#' @param retro_data Data frame from \code{\link{do_retrospective}} (the \code{retro_df}
#'   element when \code{return_models = TRUE}).
#'
#' @returns A data frame with columns \code{Pop} and \code{Region} (as labels such as
#'   \code{"Region 1"}), \code{Year}, \code{Type} (\code{"SSB"} or
#'   \code{"Recruitment"}), \code{peel} (peel number, as character), and \code{rd}
#'   (relative difference from the full-data model, \code{NA} for years a peel removed).
#' @export get_retrospective_relative_difference
#' @family Model Diagnostics
#' @import dplyr
#' @importFrom tidyr pivot_longer pivot_wider
get_retrospective_relative_difference <- function(retro_data) {

  unique_peels <- length(unique(retro_data$peel)) - 1 # get unique peels

  # Get the terminal year assessment
  terminal <- retro_data %>% dplyr::filter(peel == 0)

  # Get peels
  peels <- retro_data %>%
    filter(peel != 0) %>%
    tidyr::pivot_wider(names_from = peel, values_from = value, id_cols = c('Pop', 'Region', "Year", "Type"))

  # Summarize relative difference
  allret <- terminal %>%
    dplyr::left_join(peels, by = c("Pop", "Region", "Year", "Type")) %>%
    dplyr::mutate(across(as.character(1:unique_peels), ~ (.x - value) / value, .names = "{.col}"))

  # Pivot longer
  allret <- allret %>%
    dplyr::select(Pop, Region, Year, Type, as.character(1:unique_peels)) %>%
    tidyr::pivot_longer(cols = as.character(1:unique_peels), names_to = "peel", values_to = "rd") %>%
    dplyr::mutate(Pop = paste("Pop", Pop), Region = paste("Region", Region))

  return(allret)

} # end function
