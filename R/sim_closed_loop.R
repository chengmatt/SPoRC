# Operating model
#
# Closed loop simulation. Conditions an operating model on a fitted assessment, then runs the assessment
# and a control rule forward against it. catch_to_F_om inverts catch advice to the operating model's F.

#' Set up the simulation list for closed-loop simulations
#'
#' Creates and conditions a simulation list for closed-loop simulations from a fitted
#' assessment. Historical years are conditioned on the fitted model's report, while
#' projection years are extended with the \code{*_fill} options or with inputs supplied
#' through \code{...}, which replace what is built from the fit.
#'
#' @details
#' By default, the biological inputs, selectivity and catchability are extended at the
#' final estimated year's values, and discard mortality at each fleet's rate in the last
#' year it fished. Fishing mortality is zero in the projection years (and can be filled in
#' during the closed loop), and recruitment is simulated forward unless \code{Rec_input} is
#' supplied. Population-specific data sources are given uninformative defaults when their
#' \code{Use*_pop} indicators are all zero. Feedback begins in the first projection year.
#'
#' Indices are drawn under the fit's likelihood. A multivariate normal index uses its
#' covariance in the years it covers, and its mean standard deviation and correlation after
#' that. To draw the projection years from the covariance as well, supply \code{SrvIdx_Cov}
#' and \code{UseSrvIdx} (or \code{FishIdx_Cov} and \code{UseFishIdx}) extended over them.
#' \code{SrvIdx_CV} and \code{SrvIdx_Corr} (or \code{FishIdx_CV} and \code{FishIdx_Corr}) can
#' be supplied instead, where the projection years have a constant coefficient of variation,
#' and all years the same correlation.
#'
#' @param closed_loop_yrs Number of projection years beyond the fitted years (required).
#' @param n_sims Number of simulation replicates (required).
#' @param data Data list from the fitted model.
#' @param parameters Parameter list from the fitted model.
#' @param mapping Mapping list from the fitted model.
#' @param sd_rep \code{sdreport} object from the fitted model.
#' @param rep Report list from the fitted model.
#' @param random Character vector of random effects estimated (required).
#' @param FishIdx_SE_fill How the fishery index standard errors are extended into the
#'   projection years (default = \code{"mean"}). Options:
#'   \itemize{
#'     \item \code{"zeros"}: Filled with zeros
#'     \item \code{"last"}: The last year with observations is repeated
#'     \item \code{"mean"}: Mean across years, excluding zeros and \code{NA}
#'     \item A number: Filled with that constant
#'   }
#'   An array is taken as the full \code{ObsFishIdx_SE}, and no fill is applied.
#' @param SrvIdx_SE_fill How the survey index standard errors are extended, with the
#'   options of \code{FishIdx_SE_fill} (default = \code{"mean"}).
#' @param FishIdx_SE_pop_fill How the population-specific fishery index standard errors
#'   are extended, with the options of \code{FishIdx_SE_fill} (default = \code{"mean"}).
#' @param SrvIdx_SE_pop_fill How the population-specific survey index standard errors are
#'   extended, with the options of \code{FishIdx_SE_fill} (default = \code{"mean"}).
#' @param ISS_FishAgeComps_fill How the fishery age composition input sample sizes are
#'   extended (default = \code{"mean"}). Options are those of \code{FishIdx_SE_fill}, or
#'   \code{"F_pattern"}, which scales the sample sizes with the fishing mortality simulated
#'   in the closed loop (see \code{\link{predict_sim_fish_iss_fmort}}).
#' @param ISS_FishLenComps_fill How the fishery length composition input sample sizes are
#'   extended, with the options of \code{ISS_FishAgeComps_fill} (default = \code{"mean"}).
#' @param ISS_FishAgeComps_discard_fill How the discard age composition input sample sizes
#'   are extended, with the options of \code{ISS_FishAgeComps_fill}
#'   (default = \code{"mean"}).
#' @param ISS_FishLenComps_discard_fill How the discard length composition input sample
#'   sizes are extended, with the options of \code{ISS_FishAgeComps_fill}
#'   (default = \code{"mean"}).
#' @param ISS_SrvAgeComps_fill How the survey age composition input sample sizes are
#'   extended, with the options of \code{FishIdx_SE_fill} (default = \code{"mean"}).
#' @param ISS_SrvLenComps_fill How the survey length composition input sample sizes are
#'   extended, with the options of \code{FishIdx_SE_fill} (default = \code{"mean"}).
#' @param ISS_FishAgeComps_pop_fill How the population-specific fishery age composition
#'   input sample sizes are extended, with the options of \code{ISS_FishAgeComps_fill}
#'   (default = \code{"mean"}).
#' @param ISS_FishLenComps_pop_fill How the population-specific fishery length composition
#'   input sample sizes are extended, with the options of \code{ISS_FishAgeComps_fill}
#'   (default = \code{"mean"}).
#' @param ISS_FishAgeComps_discard_pop_fill How the population-specific discard age
#'   composition input sample sizes are extended, with the options of
#'   \code{ISS_FishAgeComps_fill} (default = \code{"mean"}).
#' @param ISS_FishLenComps_discard_pop_fill How the population-specific discard length
#'   composition input sample sizes are extended, with the options of
#'   \code{ISS_FishAgeComps_fill} (default = \code{"mean"}).
#' @param ISS_SrvAgeComps_pop_fill How the population-specific survey age composition input
#'   sample sizes are extended, with the options of \code{FishIdx_SE_fill}
#'   (default = \code{"mean"}).
#' @param ISS_SrvLenComps_pop_fill How the population-specific survey length composition
#'   input sample sizes are extended, with the options of \code{FishIdx_SE_fill}
#'   (default = \code{"mean"}).
#' @param ... Optional named inputs that replace what is built from the fit. Any argument of
#'   \code{\link{Setup_Sim_Fishing}}, \code{\link{Setup_Sim_Survey}},
#'   \code{\link{Setup_Sim_Biologicals}}, \code{\link{Setup_Sim_Rec}} or
#'   \code{\link{Setup_Sim_Tagging}} may be supplied, for example \code{Fmort_input},
#'   \code{fish_sel_input}, \code{fish_q_input}, \code{srv_sel_input}, \code{srv_q_input},
#'   \code{WAA_input}, \code{MatAA_input}, \code{natmort_input}, \code{R0_input},
#'   \code{rinit_input}, \code{h_input}, \code{Rec_input},
#'   \code{conv_tag_fish_reporting_input} and \code{Movement}. These need to be
#'   dimensioned with \code{length(data$years) + closed_loop_yrs} years and \code{n_sims}
#'   replicates. \code{bias_correct_pe} and \code{bias_correct_oe} (see
#'   \code{\link{Setup_Sim_Dim}}) may also be supplied; otherwise the fit's values are
#'   used, as they are for \code{sigmaR_switch}.
#'
#' @return A \code{sim_list} with the model dimensions, containers, biological inputs,
#'   fishery and survey processes, recruitment, tagging and movement, each replicated
#'   across \code{n_sims}.
#'
#' @export condition_closed_loop_simulations
#' @family Closed Loop Simulations
condition_closed_loop_simulations <- function(closed_loop_yrs,
                                              n_sims,
                                              data,
                                              parameters,
                                              mapping,
                                              sd_rep,
                                              rep,
                                              random = random,
                                              FishIdx_SE_fill = "mean",
                                              SrvIdx_SE_fill = "mean",
                                              FishIdx_SE_pop_fill = "mean",
                                              SrvIdx_SE_pop_fill = "mean",
                                              ISS_FishAgeComps_fill = "mean",
                                              ISS_FishLenComps_fill = "mean",
                                              ISS_FishAgeComps_discard_fill = "mean",
                                              ISS_FishLenComps_discard_fill = "mean",
                                              ISS_SrvAgeComps_fill = "mean",
                                              ISS_SrvLenComps_fill = "mean",
                                              ISS_FishAgeComps_pop_fill = "mean",
                                              ISS_FishLenComps_pop_fill = "mean",
                                              ISS_FishAgeComps_discard_pop_fill = "mean",
                                              ISS_FishLenComps_discard_pop_fill = "mean",
                                              ISS_SrvAgeComps_pop_fill = "mean",
                                              ISS_SrvLenComps_pop_fill = "mean",
                                              ...
                                              ) {

  # Additional user inputs as desired
  args <- list(...)

  # an input passed by name in ... replaces the default built from the fit
  supplied_or <- function(name, default) if(name %in% names(args)) args[[name]] else default

  # old reports have no season dim
  rep$natmort <- expand_natmort_seasons(rep$natmort, data$n_seas)

  # Detect partial matching. if *_fill received an array, it was meant as data
  if(is.array(ISS_FishAgeComps_fill)) {
    args$ISS_FishAgeComps <- ISS_FishAgeComps_fill
    ISS_FishAgeComps_fill <- "placeholder"
  }
  if(is.array(ISS_FishLenComps_fill)) {
    args$ISS_FishLenComps <- ISS_FishLenComps_fill
    ISS_FishLenComps_fill <- "placeholder"
  }
  if(is.array(ISS_FishAgeComps_discard_fill)) {
    args$ISS_FishAgeComps_discard <- ISS_FishAgeComps_discard_fill
    ISS_FishAgeComps_discard_fill <- "placeholder"
  }
  if(is.array(ISS_FishLenComps_discard_fill)) {
    args$ISS_FishLenComps_discard <- ISS_FishLenComps_discard_fill
    ISS_FishLenComps_discard_fill <- "placeholder"
  }
  if(is.array(ISS_SrvAgeComps_fill)) {
    args$ISS_SrvAgeComps <- ISS_SrvAgeComps_fill
    ISS_SrvAgeComps_fill <- "placeholder"
  }
  if(is.array(ISS_SrvLenComps_fill)) {
    args$ISS_SrvLenComps <- ISS_SrvLenComps_fill
    ISS_SrvLenComps_fill <- "placeholder"
  }
  if(is.array(FishIdx_SE_fill)) {
    args$ObsFishIdx_SE <- FishIdx_SE_fill
    FishIdx_SE_fill <- "placeholder"
  }
  if(is.array(SrvIdx_SE_fill)) {
    args$ObsSrvIdx_SE <- SrvIdx_SE_fill
    SrvIdx_SE_fill <- "placeholder"
  }
  if(is.array(ISS_FishAgeComps_pop_fill)) {
    args$ISS_FishAgeComps_pop <- ISS_FishAgeComps_pop_fill
    ISS_FishAgeComps_pop_fill <- "placeholder"
  }
  if(is.array(ISS_FishLenComps_pop_fill)) {
    args$ISS_FishLenComps_pop <- ISS_FishLenComps_pop_fill
    ISS_FishLenComps_pop_fill <- "placeholder"
  }
  if(is.array(ISS_FishAgeComps_discard_pop_fill)) {
    args$ISS_FishAgeComps_discard_pop <- ISS_FishAgeComps_discard_pop_fill
    ISS_FishAgeComps_discard_pop_fill <- "placeholder"
  }
  if(is.array(ISS_FishLenComps_discard_pop_fill)) {
    args$ISS_FishLenComps_discard_pop <- ISS_FishLenComps_discard_pop_fill
    ISS_FishLenComps_discard_pop_fill <- "placeholder"
  }
  if(is.array(ISS_SrvAgeComps_pop_fill)) {
    args$ISS_SrvAgeComps_pop <- ISS_SrvAgeComps_pop_fill
    ISS_SrvAgeComps_pop_fill <- "placeholder"
  }
  if(is.array(ISS_SrvLenComps_pop_fill)) {
    args$ISS_SrvLenComps_pop <- ISS_SrvLenComps_pop_fill
    ISS_SrvLenComps_pop_fill <- "placeholder"
  }
  if(is.array(FishIdx_SE_pop_fill)) {
    args$ObsFishIdx_pop_SE <- FishIdx_SE_pop_fill
    FishIdx_SE_pop_fill <- "placeholder"
  }
  if(is.array(SrvIdx_SE_pop_fill)) {
    args$ObsSrvIdx_pop_SE <- SrvIdx_SE_pop_fill
    SrvIdx_SE_pop_fill <- "placeholder"
  }

  optim_parameters_list <- get_optim_param_list(parameters, mapping, sd_rep, random) # get optimized parameters in original list format
  fit_yrs <- seq_along(data$years) # the fitted years, which condition the operating model

  # Setup Model Dimensions --------------------------------------------------
  sim_list <- Setup_Sim_Dim(n_sims = n_sims,
                            n_yrs = length(data$years) + closed_loop_yrs,
                            n_regions = data$n_regions,
                            n_ages = length(data$ages),
                            n_obs_ages = if(any(data$UseFishAgeComps == 1)) {
                              dim(data$ObsFishAgeComps)[4]
                            } else if(any(data$UseFishAgeComps_pop == 1)) {
                              dim(data$ObsFishAgeComps_pop)[5]
                            } else if(any(data$UseSrvAgeComps == 1)) {
                              dim(data$ObsSrvAgeComps)[4]
                            } else if(any(data$UseSrvAgeComps_pop == 1)) {
                              dim(data$ObsSrvAgeComps_pop)[5]
                            } else {
                              dim(data$AgeingError)[3] # otherwise the ageing error's observed ages, which the at-age data sit on
                            },
                            n_lens = length(data$lens),
                            # length bins the comps are recorded on
                            n_obs_lens = if(is.null(data$LenBinMap)) length(data$lens) else ncol(data$LenBinMap),
                            n_caal_lens = length(len_bin_labels(data, "CAAL_LenBinMap")), # age-at-length rows, each covering the bins CAAL_LenBinMap gives it
                            n_sexes = data$n_sexes,
                            n_fish_fleets = data$n_fish_fleets,
                            n_srv_fleets = data$n_srv_fleets,
                            feedback_start_yr = length(data$years),
                            n_seas = data$n_seas,
                            seasdur = data$seasdur,
                            n_pop = data$n_pop,
                            natal_region = data$natal_region,
                            run_feedback = TRUE,
                            bias_correct_pe = supplied_or("bias_correct_pe", if(is.null(data$bias_correct_pe)) "rec" else data$bias_correct_pe),
                            bias_correct_oe = supplied_or("bias_correct_oe", if(is.null(data$bias_correct_oe)) 0 else data$bias_correct_oe)
  )

  # Setup Simulation Containers ---------------------------------------------
  sim_list <- Setup_Sim_Containers(sim_list) # set up simulation containers to use

  # Setup Fishing Processes -------------------------------------------------
  # Catch uncertainty, the fit's sd with its data weight taken out, averaged over years and seasons
  ln_sigmaC <- if(!"ln_sigmaC" %in% names(args)) {
    tmp <- array(NA, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets))
    for(r in 1:sim_list$n_regions) {
      for(f in 1:sim_list$n_fish_fleets) {
        if(!is.vector(data$Wt_Catch)) {
          tmp[r,,,f] <- mean(log(exp(optim_parameters_list$ln_sigmaC[r,,,f]) / sqrt(data$Wt_Catch[r,,,f])))
        } else {
          tmp[r,,,f] <- mean(log(exp(optim_parameters_list$ln_sigmaC[r,,,f]) / sqrt(data$Wt_Catch)))
        }
      } # end f loop
    } # end r loop
    tmp
  } else args$ln_sigmaC

  ln_sigmaC_pop <- if(!"ln_sigmaC_pop" %in% names(args)) {
    tmp <- array(NA, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets))
    for(p in 1:sim_list$n_pop) {
      for(r in 1:sim_list$n_regions) {
        for(f in 1:sim_list$n_fish_fleets) {
          if(!is.vector(data$Wt_Catch_pop)) {
            tmp[p,r,,,f] <- mean(log(exp(optim_parameters_list$ln_sigmaC_pop[p,r,,,f]) / sqrt(data$Wt_Catch_pop[p,r,,,f])))
          } else {
            tmp[p,r,,,f] <- mean(log(exp(optim_parameters_list$ln_sigmaC_pop[p,r,,,f]) / sqrt(data$Wt_Catch_pop)))
          }
        } # end f loop
      } # end r loop
    } # end p loop
    tmp
  } else args$ln_sigmaC_pop

  # Discard uncertainty, the same way
  ln_sigmaD <- if(!"ln_sigmaD" %in% names(args)) {
    tmp <- array(NA, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets))
    for(r in 1:sim_list$n_regions) {
      for(f in 1:sim_list$n_fish_fleets) {
        if(!is.vector(data$Wt_Discard)) {
          tmp[r,,,f] <- mean(log(exp(optim_parameters_list$ln_sigmaD[r,,,f]) / sqrt(data$Wt_Discard[r,,,f])))
        } else {
          tmp[r,,,f] <- mean(log(exp(optim_parameters_list$ln_sigmaD[r,,,f]) / sqrt(data$Wt_Discard)))
        }
      } # end f loop
    } # end r loop
    tmp
  } else args$ln_sigmaD

  ln_sigmaD_pop <- if(!"ln_sigmaD_pop" %in% names(args)) {
    tmp <- array(NA, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets))
    for(p in 1:sim_list$n_pop) {
      for(r in 1:sim_list$n_regions) {
        for(f in 1:sim_list$n_fish_fleets) {
          if(!is.vector(data$Wt_Discard_pop)) {
            tmp[p,r,,,f] <- mean(log(exp(optim_parameters_list$ln_sigmaD_pop[p,r,,,f]) / sqrt(data$Wt_Discard_pop[p,r,,,f])))
          } else {
            tmp[p,r,,,f] <- mean(log(exp(optim_parameters_list$ln_sigmaD_pop[p,r,,,f]) / sqrt(data$Wt_Discard_pop)))
          }
        } # end f loop
      } # end r loop
    } # end p loop
    tmp
  } else args$ln_sigmaD_pop

  # Fishing mortality, the fit's over the conditioning years and zero after until a management procedure sets it
  Fmort_input <- supplied_or("Fmort_input",
                             extend_years(replicate(n = sim_list$n_sims, rep$Fmort[,fit_yrs,,,drop = FALSE]),
                                          n_years = closed_loop_yrs, 2, fill = 'zeros'))
  # Discard mortality, the fit's over the conditioning years. the fit has none where a fleet did not fish, so the
  # years after keep the rate of the last year each fleet fished
  dmr_by_yr <- array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets))
  dmr_by_yr[,fit_yrs,,] <- rep$dmr[,fit_yrs,,]
  for(r in 1:sim_list$n_regions) {
    for(seas in 1:sim_list$n_seas) {
      for(f in 1:sim_list$n_fish_fleets) {
        fished_yrs <- which(rep$Fmort[r,fit_yrs,seas,f] > 0)
        if(length(fished_yrs) > 0) dmr_by_yr[r,-fit_yrs,seas,f] <- rep$dmr[r,max(fished_yrs),seas,f]
      } # end f loop
    } # end seas loop
  } # end r loop
  dmr_input <- supplied_or("dmr_input", replicate(n = sim_list$n_sims, dmr_by_yr))

  # Fishery selectivity
  fish_sel_input <- supplied_or("fish_sel_input",
                                extend_years(replicate(n = sim_list$n_sims, rep$fish_sel[,,fit_yrs,,,,,drop = FALSE]),
                                             n_years = closed_loop_yrs, 3, fill = 'last'))
  # Retained selectivity
  ret_sel_input <- supplied_or("ret_sel_input",
                               extend_years(replicate(n = sim_list$n_sims, rep$ret_sel[,,fit_yrs,,,,,drop = FALSE]),
                                            n_years = closed_loop_yrs, 3, fill = 'last'))
  # Catchability. the reported value is the block mean times the fit's deviation, and the operating
  # model takes the mean as its level, with the deviations read back over the conditioning years
  fish_q_fit <- split_reported_q(rep$fish_q[,fit_yrs,,drop = FALSE], optim_parameters_list$ln_fish_q,
                                 data$fish_q_blocks[,fit_yrs,,drop = FALSE], data$fish_q_type)
  srv_q_fit <- split_reported_q(rep$srv_q[,fit_yrs,,drop = FALSE], optim_parameters_list$ln_srv_q,
                                data$srv_q_blocks[,fit_yrs,,drop = FALSE], data$srv_q_type)

  # Fishery catchability
  fish_q_input <- supplied_or("fish_q_input",
                              extend_years(replicate(n = sim_list$n_sims, fish_q_fit$q_mean),
                                           n_years = closed_loop_yrs, 2, fill = 'last'))

  # determine how to draw index se... index with no form = rescale / deweight it, otherwise use the raw se
  idx_draw_se <- function(se, wt, form) if(is.null(form) || form == 0) se / sqrt(wt) else se

  # Fishery index uncertainty
  ObsFishIdx_SE <- supplied_or("ObsFishIdx_SE", extend_years(arr = idx_draw_se(data$ObsFishIdx_SE, data$Wt_FishIdx, data$sigmaFishIdx_form),
                                                             n_years = closed_loop_yrs,
                                                             2,
                                                             fill = FishIdx_SE_fill))

  # Fishery age compositions
  comp_fishage_like <- supplied_or("comp_fishage_like", data$FishAgeComps_LikeType)
  FishAgeComps_Type <- supplied_or("FishAgeComps_Type", extend_years(data$FishAgeComps_Type, closed_loop_yrs, 1, 'last'))
  ISS_FishAgeComps <- supplied_or("ISS_FishAgeComps",
                                  extend_years(replicate(sim_list$n_sims, data$ISS_FishAgeComps[,,,,,drop = FALSE] * data$Wt_FishAgeComps),
                                               closed_loop_yrs, 2, fill = ISS_FishAgeComps_fill))
  ln_FishAge_theta <- supplied_or("ln_FishAge_theta", optim_parameters_list$ln_FishAge_theta[,,,drop = FALSE])
  ln_FishAge_theta_agg <- supplied_or("ln_FishAge_theta_agg", optim_parameters_list$ln_FishAge_theta_agg)
  FishAge_corr_pars_agg <- supplied_or("FishAge_corr_pars_agg", optim_parameters_list$FishAge_corr_pars_agg)
  FishAge_corr_pars <- supplied_or("FishAge_corr_pars", optim_parameters_list$FishAge_corr_pars[,,,,drop = FALSE])

  # Fishery length compositions
  comp_fishlen_like <- supplied_or("comp_fishlen_like", data$FishLenComps_LikeType)
  FishLenComps_Type <- supplied_or("FishLenComps_Type", extend_years(data$FishLenComps_Type, closed_loop_yrs, 1, 'last'))
  ISS_FishLenComps <- supplied_or("ISS_FishLenComps",
                                  extend_years(replicate(sim_list$n_sims, data$ISS_FishLenComps[,,,,,drop = FALSE] * data$Wt_FishLenComps),
                                               closed_loop_yrs, 2, fill = ISS_FishLenComps_fill))
  ln_FishLen_theta <- supplied_or("ln_FishLen_theta", optim_parameters_list$ln_FishLen_theta[,,,drop = FALSE])
  ln_FishLen_theta_agg <- supplied_or("ln_FishLen_theta_agg", optim_parameters_list$ln_FishLen_theta_agg)
  FishLen_corr_pars_agg <- supplied_or("FishLen_corr_pars_agg", optim_parameters_list$FishLen_corr_pars_agg)
  FishLen_corr_pars <- supplied_or("FishLen_corr_pars", optim_parameters_list$FishLen_corr_pars[,,,,drop = FALSE])

  # Discard Fishery age compositions
  comp_fishage_discard_like <- supplied_or("comp_fishage_discard_like", data$FishAgeComps_discard_LikeType)
  FishAgeComps_discard_Type <- supplied_or("FishAgeComps_discard_Type", extend_years(data$FishAgeComps_discard_Type, closed_loop_yrs, 1, 'last'))
  ISS_FishAgeComps_discard <- supplied_or("ISS_FishAgeComps_discard",
                                          extend_years(replicate(sim_list$n_sims,
                                                                 data$ISS_FishAgeComps_discard[,,,,,drop = FALSE] * data$Wt_FishAgeComps_discard),
                                                       closed_loop_yrs, 2, fill = ISS_FishAgeComps_discard_fill))
  ln_FishAge_discard_theta <- supplied_or("ln_FishAge_discard_theta", optim_parameters_list$ln_FishAge_discard_theta[,,,drop = FALSE])
  ln_FishAge_discard_theta_agg <- supplied_or("ln_FishAge_discard_theta_agg", optim_parameters_list$ln_FishAge_discard_theta_agg)
  FishAge_discard_corr_pars_agg <- supplied_or("FishAge_discard_corr_pars_agg", optim_parameters_list$FishAge_discard_corr_pars_agg)
  FishAge_discard_corr_pars <- supplied_or("FishAge_discard_corr_pars", optim_parameters_list$FishAge_discard_corr_pars[,,,,drop = FALSE])

  # Discard Fishery length compositions
  comp_fishlen_discard_like <- supplied_or("comp_fishlen_discard_like", data$FishLenComps_discard_LikeType)
  FishLenComps_discard_Type <- supplied_or("FishLenComps_discard_Type", extend_years(data$FishLenComps_discard_Type, closed_loop_yrs, 1, 'last'))
  ISS_FishLenComps_discard <- supplied_or("ISS_FishLenComps_discard",
                                          extend_years(replicate(sim_list$n_sims,
                                                                 data$ISS_FishLenComps_discard[,,,,,drop = FALSE] * data$Wt_FishLenComps_discard),
                                                       closed_loop_yrs, 2, fill = ISS_FishLenComps_discard_fill))
  ln_FishLen_discard_theta <- supplied_or("ln_FishLen_discard_theta", optim_parameters_list$ln_FishLen_discard_theta[,,,drop = FALSE])
  ln_FishLen_discard_theta_agg <- supplied_or("ln_FishLen_discard_theta_agg", optim_parameters_list$ln_FishLen_discard_theta_agg)
  FishLen_discard_corr_pars_agg <- supplied_or("FishLen_discard_corr_pars_agg", optim_parameters_list$FishLen_discard_corr_pars_agg)
  FishLen_discard_corr_pars <- supplied_or("FishLen_discard_corr_pars", optim_parameters_list$FishLen_discard_corr_pars[,,,,drop = FALSE])

  # Population-specific fishery index SE
  ObsFishIdx_pop_SE <- if(!"ObsFishIdx_pop_SE" %in% names(args)) {
    if(any(data$UseFishIdx_pop == 1)) {
      extend_years(idx_draw_se(data$ObsFishIdx_pop_SE, data$Wt_FishIdx_pop, data$sigmaFishIdx_pop_form),
                   closed_loop_yrs, 3, fill = FishIdx_SE_pop_fill)
    } else {
      array(0.2, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets))
    }
  } else args$ObsFishIdx_pop_SE

  # Population-specific fishery age compositions
  comp_fishage_pop_like <- supplied_or("comp_fishage_pop_like", data$FishAgeComps_pop_LikeType)
  FishAgeComps_pop_Type <- supplied_or("FishAgeComps_pop_Type", extend_years(data$FishAgeComps_pop_Type, closed_loop_yrs, 1, 'last'))
  ISS_FishAgeComps_pop <- supplied_or("ISS_FishAgeComps_pop",
                                      extend_years(replicate(sim_list$n_sims,
                                                             data$ISS_FishAgeComps_pop[,,,,,,drop = FALSE] * data$Wt_FishAgeComps_pop),
                                                   closed_loop_yrs, 3, fill = ISS_FishAgeComps_pop_fill))
  ln_FishAge_pop_theta <- supplied_or("ln_FishAge_pop_theta", optim_parameters_list$ln_FishAge_pop_theta[,,,,drop = FALSE])
  ln_FishAge_pop_theta_agg <- supplied_or("ln_FishAge_pop_theta_agg", optim_parameters_list$ln_FishAge_pop_theta_agg)
  FishAge_pop_corr_pars_agg <- supplied_or("FishAge_pop_corr_pars_agg", optim_parameters_list$FishAge_pop_corr_pars_agg)
  FishAge_pop_corr_pars <- supplied_or("FishAge_pop_corr_pars", optim_parameters_list$FishAge_pop_corr_pars[,,,,,drop = FALSE])

  # Population-specific fishery length compositions
  comp_fishlen_pop_like <- supplied_or("comp_fishlen_pop_like", data$FishLenComps_pop_LikeType)
  FishLenComps_pop_Type <- supplied_or("FishLenComps_pop_Type", extend_years(data$FishLenComps_pop_Type, closed_loop_yrs, 1, 'last'))
  ISS_FishLenComps_pop <- supplied_or("ISS_FishLenComps_pop",
                                      extend_years(replicate(sim_list$n_sims,
                                                             data$ISS_FishLenComps_pop[,,,,,,drop = FALSE] * data$Wt_FishLenComps_pop),
                                                   closed_loop_yrs, 3, fill = ISS_FishLenComps_pop_fill))
  ln_FishLen_pop_theta <- supplied_or("ln_FishLen_pop_theta", optim_parameters_list$ln_FishLen_pop_theta[,,,,drop = FALSE])
  ln_FishLen_pop_theta_agg <- supplied_or("ln_FishLen_pop_theta_agg", optim_parameters_list$ln_FishLen_pop_theta_agg)
  FishLen_pop_corr_pars_agg <- supplied_or("FishLen_pop_corr_pars_agg", optim_parameters_list$FishLen_pop_corr_pars_agg)
  FishLen_pop_corr_pars <- supplied_or("FishLen_pop_corr_pars", optim_parameters_list$FishLen_pop_corr_pars[,,,,,drop = FALSE])

  # Discarded Population-specific fishery age compositions
  comp_fishage_discard_pop_like <- supplied_or("comp_fishage_discard_pop_like", data$FishAgeComps_discard_pop_LikeType)
  FishAgeComps_discard_pop_Type <- supplied_or("FishAgeComps_discard_pop_Type", extend_years(data$FishAgeComps_discard_pop_Type,
                                                                                             closed_loop_yrs, 1, 'last'))
  ISS_FishAgeComps_discard_pop <- supplied_or("ISS_FishAgeComps_discard_pop",
                                              extend_years(replicate(sim_list$n_sims,
                                                                     data$ISS_FishAgeComps_discard_pop[,,,,,,drop = FALSE] *
                                                                       data$Wt_FishAgeComps_discard_pop),
                                                           closed_loop_yrs, 3, fill = ISS_FishAgeComps_discard_pop_fill))
  ln_FishAge_discard_pop_theta <- supplied_or("ln_FishAge_discard_pop_theta", optim_parameters_list$ln_FishAge_discard_pop_theta[,,,,drop = FALSE])
  ln_FishAge_discard_pop_theta_agg <- supplied_or("ln_FishAge_discard_pop_theta_agg", optim_parameters_list$ln_FishAge_discard_pop_theta_agg)
  FishAge_discard_pop_corr_pars_agg <- supplied_or("FishAge_discard_pop_corr_pars_agg", optim_parameters_list$FishAge_discard_pop_corr_pars_agg)
  FishAge_discard_pop_corr_pars <- supplied_or("FishAge_discard_pop_corr_pars",
                                               optim_parameters_list$FishAge_discard_pop_corr_pars[,,,,,drop = FALSE])

  # Discarded Population-specific fishery length compositions
  comp_fishlen_discard_pop_like <- supplied_or("comp_fishlen_discard_pop_like", data$FishLenComps_discard_pop_LikeType)
  FishLenComps_discard_pop_Type <- supplied_or("FishLenComps_discard_pop_Type", extend_years(data$FishLenComps_discard_pop_Type,
                                                                                             closed_loop_yrs, 1, 'last'))
  ISS_FishLenComps_discard_pop <- supplied_or("ISS_FishLenComps_discard_pop",
                                              extend_years(replicate(sim_list$n_sims,
                                                                     data$ISS_FishLenComps_discard_pop[,,,,,,drop = FALSE] *
                                                                       data$Wt_FishLenComps_discard_pop),
                                                           closed_loop_yrs, 3, fill = ISS_FishLenComps_discard_pop_fill))
  ln_FishLen_discard_pop_theta <- supplied_or("ln_FishLen_discard_pop_theta", optim_parameters_list$ln_FishLen_discard_pop_theta[,,,,drop = FALSE])
  ln_FishLen_discard_pop_theta_agg <- supplied_or("ln_FishLen_discard_pop_theta_agg", optim_parameters_list$ln_FishLen_discard_pop_theta_agg)
  FishLen_discard_pop_corr_pars_agg <- supplied_or("FishLen_discard_pop_corr_pars_agg", optim_parameters_list$FishLen_discard_pop_corr_pars_agg)
  FishLen_discard_pop_corr_pars <- supplied_or("FishLen_discard_pop_corr_pars",
                                               optim_parameters_list$FishLen_discard_pop_corr_pars[,,,,,drop = FALSE])

  n_obs_om <- sim_list$n_obs_ages # observed ages the operating model draws on
  catch_aa_used <- any(data$UseCatchAA == 1) # whether the fit observes catch at age
  discard_aa_used <- any(data$UseDiscardAA == 1) # discards at age
  srv_idx_aa_used <- any(data$UseSrvIdxAA == 1) # survey index at age
  catch_aa_pop_used <- any(data$UseCatchAA_pop == 1) # population-specific catch at age
  discard_aa_pop_used <- any(data$UseDiscardAA_pop == 1) # population-specific discards at age
  srv_idx_aa_pop_used <- any(data$UseSrvIdxAA_pop == 1) # population-specific survey index at age
  both_at_length <- isTRUE(data$fish_selex_type == 1) && isTRUE(data$ret_selex_type == 1) # the fishery selects and retains at length

  # setup fishery simulation processes
  sim_list <- Setup_Sim_Fishing(
    sim_list = sim_list, # update simulate list
    ln_sigmaC = ln_sigmaC,
    # age-disaggregated observation error passes through unweighted, since it is keyed by age and fleet
    # and is not scaled by a likelihood weight the way the aggregated sigmas are
    ln_sigmaCAA = unused_at_age_on_obs_ages(optim_parameters_list$ln_sigmaCAA, catch_aa_used, 1, n_obs_om, log(0.5)),
    ln_sigmaDAA = unused_at_age_on_obs_ages(optim_parameters_list$ln_sigmaDAA, discard_aa_used, 1, n_obs_om, log(0.5)),
    # the at-age data sources have year on their second dim and no simulation dim, and closed-loop
    # years keep observing whatever the terminal year observed
    UseCatchAA = unused_at_age_on_obs_ages(extend_years(data$UseCatchAA, closed_loop_yrs, 2, fill = 'last'), catch_aa_used, 4, n_obs_om),
    UseDiscardAA = unused_at_age_on_obs_ages(extend_years(data$UseDiscardAA, closed_loop_yrs, 2, fill = 'last'), discard_aa_used, 4, n_obs_om),
    use_catch_aa = data$use_catch_aa,
    use_discard_aa = data$use_discard_aa,
    # the fit's correlation of each fleet's at-age residuals, under the estimation model's names
    AgeObsCorr_catch = data$AgeObsCorr_catch,
    AgeObsCorr_discard = data$AgeObsCorr_discard,
    trans_rho_catch = if(catch_aa_used) optim_parameters_list$trans_rho_catch,
    trans_rho_catch_year = if(catch_aa_used) optim_parameters_list$trans_rho_catch_year,
    trans_rho_catch_us = if(catch_aa_used) optim_parameters_list$trans_rho_catch_us,
    trans_rho_discard = if(discard_aa_used) optim_parameters_list$trans_rho_discard,
    trans_rho_discard_year = if(discard_aa_used) optim_parameters_list$trans_rho_discard_year,
    trans_rho_discard_us = if(discard_aa_used) optim_parameters_list$trans_rho_discard_us,
    # the population-specific at-age data sources and the year totals, as the fit reads them
    CatchAA_seas_Type = data$CatchAA_seas_Type,
    DiscardAA_seas_Type = data$DiscardAA_seas_Type,
    UseCatchAA_pop = if(catch_aa_pop_used) extend_years(data$UseCatchAA_pop, closed_loop_yrs, 3, fill = 'last'),
    UseDiscardAA_pop = if(discard_aa_pop_used) extend_years(data$UseDiscardAA_pop, closed_loop_yrs, 3, fill = 'last'),
    ln_sigmaCAA_pop = if(catch_aa_pop_used) optim_parameters_list$ln_sigmaCAA_pop,
    ln_sigmaDAA_pop = if(discard_aa_pop_used) optim_parameters_list$ln_sigmaDAA_pop,
    ObsCatchAA_pop_SE = if(catch_aa_pop_used) extend_years(data$ObsCatchAA_pop_SE, closed_loop_yrs, 3, fill = 'last'),
    ObsDiscardAA_pop_SE = if(discard_aa_pop_used) extend_years(data$ObsDiscardAA_pop_SE, closed_loop_yrs, 3, fill = 'last'),
    CatchAA_pop_Type = data$CatchAA_pop_Type,
    DiscardAA_pop_Type = data$DiscardAA_pop_Type,
    CatchAA_pop_LikeType = data$CatchAA_pop_LikeType,
    DiscardAA_pop_LikeType = data$DiscardAA_pop_LikeType,
    CatchAA_pop_sigma_form = data$CatchAA_pop_sigma_form,
    DiscardAA_pop_sigma_form = data$DiscardAA_pop_sigma_form,
    CatchAA_pop_seas_Type = data$CatchAA_pop_seas_Type,
    DiscardAA_pop_seas_Type = data$DiscardAA_pop_seas_Type,
    AgeObsCorr_catch_pop = data$AgeObsCorr_catch_pop,
    AgeObsCorr_discard_pop = data$AgeObsCorr_discard_pop,
    trans_rho_catch_pop = if(catch_aa_pop_used) optim_parameters_list$trans_rho_catch_pop,
    trans_rho_catch_pop_year = if(catch_aa_pop_used) optim_parameters_list$trans_rho_catch_pop_year,
    trans_rho_catch_pop_us = if(catch_aa_pop_used) optim_parameters_list$trans_rho_catch_pop_us,
    trans_rho_discard_pop = if(discard_aa_pop_used) optim_parameters_list$trans_rho_discard_pop,
    trans_rho_discard_pop_year = if(discard_aa_pop_used) optim_parameters_list$trans_rho_discard_pop_year,
    trans_rho_discard_pop_us = if(discard_aa_pop_used) optim_parameters_list$trans_rho_discard_pop_us,
    ObsCatchAA_SE = unused_at_age_on_obs_ages(extend_years(data$ObsCatchAA_SE, closed_loop_yrs, 2, fill = 'last'), catch_aa_used, 4, n_obs_om),
    ObsDiscardAA_SE = unused_at_age_on_obs_ages(extend_years(data$ObsDiscardAA_SE, closed_loop_yrs, 2, fill = 'last'), discard_aa_used, 4, n_obs_om),
    CatchAA_Type = extend_years(data$CatchAA_Type, closed_loop_yrs, 1, fill = 'last'),
    DiscardAA_Type = extend_years(data$DiscardAA_Type, closed_loop_yrs, 1, fill = 'last'),
    CatchAA_LikeType = data$CatchAA_LikeType, DiscardAA_LikeType = data$DiscardAA_LikeType,
    # data sources the fitted model reports once a year stay annual in the operating model
    Catch_seas_Type = data$Catch_seas_Type,
    Catch_pop_seas_Type = data$Catch_pop_seas_Type,
    FishIdx_seas_Type = data$FishIdx_seas_Type,
    FishIdx_pop_seas_Type = data$FishIdx_pop_seas_Type,
    FishAgeComps_seas_Type = data$FishAgeComps_seas_Type,
    Discard_seas_Type = data$Discard_seas_Type,
    Discard_pop_seas_Type = data$Discard_pop_seas_Type,
    FishLenComps_seas_Type = data$FishLenComps_seas_Type,
    FishAgeComps_pop_seas_Type = data$FishAgeComps_pop_seas_Type,
    FishLenComps_pop_seas_Type = data$FishLenComps_pop_seas_Type,
    FishAgeComps_discard_seas_Type = data$FishAgeComps_discard_seas_Type,
    FishLenComps_discard_seas_Type = data$FishLenComps_discard_seas_Type,
    FishAgeComps_discard_pop_seas_Type = data$FishAgeComps_discard_pop_seas_Type,
    FishLenComps_discard_pop_seas_Type = data$FishLenComps_discard_pop_seas_Type,
    # the season each year total sits in, the last fitted year's after the fit
    seas_agg_slot = seas_agg_slot_list(data, length(data$years) + closed_loop_yrs, "fish"),
    CatchAA_sigma_form = data$CatchAA_sigma_form, DiscardAA_sigma_form = data$DiscardAA_sigma_form,
    ln_sigmaC_pop = ln_sigmaC_pop,
    Fmort_input = Fmort_input,
    ln_sigmaD = ln_sigmaD,
    ln_sigmaD_pop = ln_sigmaD_pop,
    dmr_input = dmr_input,
    fish_sel_input = fish_sel_input,
    ret_sel_input = ret_sel_input,
    # length comps selected at length read the fit's selectivity at length, kept at its last year after the data. a fishery
    # that selects and retains at length needs both curves too, since redrawing either one changes the share retained
    FishLenComps_sel = if(is.null(data$fish_len_comp_sel)) rep("age", data$n_fish_fleets) else ifelse(data$fish_len_comp_sel == 1, "length", "age"),
    fish_sel_l_input = if(any(data$fish_len_comp_sel == 1) || both_at_length) {
      extend_years(replicate(n = sim_list$n_sims, rep$fish_sel_l[,fit_yrs,,,,drop = FALSE]), closed_loop_yrs, 2, 'last')
    } else NULL,
    ret_sel_l_input = if(both_at_length) {
      extend_years(replicate(n = sim_list$n_sims, rep$ret_sel_l[,fit_yrs,,,,drop = FALSE]), closed_loop_yrs, 2, 'last')
    } else NULL,
    fish_q_input = fish_q_input,
    ObsFishIdx_SE = ObsFishIdx_SE,
    # any estimated part of the index sd, drawn on top of the reported errors
    sigmaFishIdx_form = if(is.null(data$sigmaFishIdx_form)) 0 else data$sigmaFishIdx_form,
    ln_sigmaFishIdx = optim_parameters_list$ln_sigmaFishIdx,
    sigmaFishIdx_pop_form = if(is.null(data$sigmaFishIdx_pop_form)) 0 else data$sigmaFishIdx_pop_form,
    ln_sigmaFishIdx_pop = optim_parameters_list$ln_sigmaFishIdx_pop,
    ObsFishIdx_pop_SE = ObsFishIdx_pop_SE,
    fish_idx_type = data$fish_idx_type,
    fish_idx_ages = data$fish_idx_ages, # ages in each index total
    # index error as in the fit, where a multivariate normal fleet draws from its covariance in the years it covers
    FishIdx_LikeType = supplied_or("FishIdx_LikeType", if(is.null(data$FishIdx_LikeType)) rep(0, data$n_fish_fleets) else data$FishIdx_LikeType),
    FishIdx_Cov = supplied_or("FishIdx_Cov", data$FishIdx_Cov),
    UseFishIdx = supplied_or("UseFishIdx", data$UseFishIdx),
    FishIdx_CV = supplied_or("FishIdx_CV", NULL),
    FishIdx_Corr = supplied_or("FishIdx_Corr", NULL),
    init_F_val = rep$init_F,
    catch_units = data$catch_units,
    discard_units = data$discard_units,

    # fishery age composition specifications
    comp_fishage_like = comp_fishage_like,
    FishAgeComps_Type = FishAgeComps_Type,
    ISS_FishAgeComps = ISS_FishAgeComps,
    ln_FishAge_theta = ln_FishAge_theta ,
    ln_FishAge_theta_agg = ln_FishAge_theta_agg,
    FishAge_corr_pars_agg = FishAge_corr_pars_agg,
    FishAge_corr_pars = FishAge_corr_pars,

    # fishery length composition specifications
    comp_fishlen_like = comp_fishlen_like,
    FishLenComps_Type = FishLenComps_Type,
    ISS_FishLenComps = ISS_FishLenComps,
    ln_FishLen_theta = ln_FishLen_theta,
    ln_FishLen_theta_agg = ln_FishLen_theta_agg,
    FishLen_corr_pars_agg = FishLen_corr_pars_agg,
    FishLen_corr_pars = FishLen_corr_pars,

    # population-specific age composition specifications
    comp_fishage_pop_like = comp_fishage_pop_like,
    FishAgeComps_pop_Type = FishAgeComps_pop_Type,
    ISS_FishAgeComps_pop = ISS_FishAgeComps_pop,
    ln_FishAge_pop_theta = ln_FishAge_pop_theta,
    ln_FishAge_pop_theta_agg = ln_FishAge_pop_theta_agg,
    FishAge_pop_corr_pars_agg = FishAge_pop_corr_pars_agg,
    FishAge_pop_corr_pars = FishAge_pop_corr_pars,

    # population-specific length composition specifications
    comp_fishlen_pop_like = comp_fishlen_pop_like,
    FishLenComps_pop_Type = FishLenComps_pop_Type,
    ISS_FishLenComps_pop = ISS_FishLenComps_pop,
    ln_FishLen_pop_theta = ln_FishLen_pop_theta,
    ln_FishLen_pop_theta_agg = ln_FishLen_pop_theta_agg,
    FishLen_pop_corr_pars_agg = FishLen_pop_corr_pars_agg,
    FishLen_pop_corr_pars = FishLen_pop_corr_pars,

    # discarded fishery age composition specifications
    comp_fishage_discard_like = comp_fishage_discard_like,
    FishAgeComps_discard_Type = FishAgeComps_discard_Type,
    ISS_FishAgeComps_discard = ISS_FishAgeComps_discard,
    ln_FishAge_discard_theta = ln_FishAge_discard_theta ,
    ln_FishAge_discard_theta_agg = ln_FishAge_discard_theta_agg,
    FishAge_discard_corr_pars_agg = FishAge_discard_corr_pars_agg,
    FishAge_discard_corr_pars = FishAge_discard_corr_pars,

    # discarded fishery length composition specifications
    comp_fishlen_discard_like = comp_fishlen_discard_like,
    FishLenComps_discard_Type = FishLenComps_discard_Type,
    ISS_FishLenComps_discard = ISS_FishLenComps_discard,
    ln_FishLen_discard_theta = ln_FishLen_discard_theta,
    ln_FishLen_discard_theta_agg = ln_FishLen_discard_theta_agg,
    FishLen_discard_corr_pars_agg = FishLen_discard_corr_pars_agg,
    FishLen_discard_corr_pars = FishLen_discard_corr_pars,

    # discarded population-specific age composition specifications
    comp_fishage_discard_pop_like = comp_fishage_discard_pop_like,
    FishAgeComps_discard_pop_Type = FishAgeComps_discard_pop_Type,
    ISS_FishAgeComps_discard_pop = ISS_FishAgeComps_discard_pop,
    ln_FishAge_discard_pop_theta = ln_FishAge_discard_pop_theta,
    ln_FishAge_discard_pop_theta_agg = ln_FishAge_discard_pop_theta_agg,
    FishAge_discard_pop_corr_pars_agg = FishAge_discard_pop_corr_pars_agg,
    FishAge_discard_pop_corr_pars = FishAge_discard_pop_corr_pars,

    # discarded population-specific length composition specifications
    comp_fishlen_discard_pop_like = comp_fishlen_discard_pop_like,
    FishLenComps_discard_pop_Type = FishLenComps_discard_pop_Type,
    ISS_FishLenComps_discard_pop = ISS_FishLenComps_discard_pop,
    ln_FishLen_discard_pop_theta = ln_FishLen_discard_pop_theta,
    ln_FishLen_discard_pop_theta_agg = ln_FishLen_discard_pop_theta_agg,
    FishLen_discard_pop_corr_pars_agg = FishLen_discard_pop_corr_pars_agg,
    FishLen_discard_pop_corr_pars = FishLen_discard_pop_corr_pars
  )

  # add in ISS F pattern into simulation list
  if(ISS_FishAgeComps_fill == 'F_pattern') sim_list$ISS_FishAgeComps_fill <- "F_pattern"
  if(ISS_FishLenComps_fill == 'F_pattern') sim_list$ISS_FishLenComps_fill <- "F_pattern"
  if(ISS_FishAgeComps_pop_fill == 'F_pattern') sim_list$ISS_FishAgeComps_pop_fill <- "F_pattern"
  if(ISS_FishLenComps_pop_fill == 'F_pattern') sim_list$ISS_FishLenComps_pop_fill <- "F_pattern"
  if(ISS_FishAgeComps_discard_fill == 'F_pattern') sim_list$ISS_FishAgeComps_discard_fill <- "F_pattern"
  if(ISS_FishLenComps_discard_fill == 'F_pattern') sim_list$ISS_FishLenComps_discard_fill <- "F_pattern"
  if(ISS_FishAgeComps_discard_pop_fill == 'F_pattern') sim_list$ISS_FishAgeComps_discard_pop_fill <- "F_pattern"
  if(ISS_FishLenComps_discard_pop_fill == 'F_pattern') sim_list$ISS_FishLenComps_discard_pop_fill <- "F_pattern"

  # Setup Survey Processes --------------------------------------------------
  # Survey selectivity
  srv_sel_input <- supplied_or("srv_sel_input",
                               extend_years(replicate(n = sim_list$n_sims, rep$srv_sel[,,fit_yrs,,,,,drop = FALSE]),
                                            closed_loop_yrs, 3, 'last'))
  # Survey catchability / q
  srv_q_input <- supplied_or("srv_q_input",
                             extend_years(replicate(n = sim_list$n_sims, srv_q_fit$q_mean), closed_loop_yrs, 2, 'last'))
  # Survey index uncertainty
  ObsSrvIdx_SE <- supplied_or("ObsSrvIdx_SE", extend_years(arr = idx_draw_se(data$ObsSrvIdx_SE, data$Wt_SrvIdx, data$sigmaSrvIdx_form),
                                                           n_years = closed_loop_yrs,
                                                           2,
                                                           fill = SrvIdx_SE_fill))

  # Survey age compositions
  comp_srvage_like <- supplied_or("comp_srvage_like", data$SrvAgeComps_LikeType)
  SrvAgeComps_Type <- supplied_or("SrvAgeComps_Type", extend_years(data$SrvAgeComps_Type, closed_loop_yrs, 1, 'last'))
  ISS_SrvAgeComps <- supplied_or("ISS_SrvAgeComps",
                                 extend_years(replicate(sim_list$n_sims, data$ISS_SrvAgeComps[,,,,,drop = FALSE] * data$Wt_SrvAgeComps),
                                              closed_loop_yrs, 2, fill = ISS_SrvAgeComps_fill))
  ln_SrvAge_theta <- supplied_or("ln_SrvAge_theta", optim_parameters_list$ln_SrvAge_theta[,,,drop = FALSE])
  ln_SrvAge_theta_agg <- supplied_or("ln_SrvAge_theta_agg", optim_parameters_list$ln_SrvAge_theta_agg)
  SrvAge_corr_pars_agg <- supplied_or("SrvAge_corr_pars_agg", optim_parameters_list$SrvAge_corr_pars_agg)
  SrvAge_corr_pars <- supplied_or("SrvAge_corr_pars", optim_parameters_list$SrvAge_corr_pars[,,,,drop = FALSE])

  # Survey length compositions
  comp_srvlen_like <- supplied_or("comp_srvlen_like", data$SrvLenComps_LikeType)
  SrvLenComps_Type <- supplied_or("SrvLenComps_Type", extend_years(data$SrvLenComps_Type, closed_loop_yrs, 1, 'last'))
  ISS_SrvLenComps <- supplied_or("ISS_SrvLenComps",
                                 extend_years(replicate(sim_list$n_sims, data$ISS_SrvLenComps[,,,,,drop = FALSE] * data$Wt_SrvLenComps),
                                              closed_loop_yrs, 2, fill = ISS_SrvLenComps_fill))
  ln_SrvLen_theta <- supplied_or("ln_SrvLen_theta", optim_parameters_list$ln_SrvLen_theta[,,,drop = FALSE])
  ln_SrvLen_theta_agg <- supplied_or("ln_SrvLen_theta_agg", optim_parameters_list$ln_SrvLen_theta_agg)
  SrvLen_corr_pars_agg <- supplied_or("SrvLen_corr_pars_agg", optim_parameters_list$SrvLen_corr_pars_agg)
  SrvLen_corr_pars <- supplied_or("SrvLen_corr_pars", optim_parameters_list$SrvLen_corr_pars[,,,,drop = FALSE])

  # Population-specific survey index SE
  ObsSrvIdx_pop_SE <- if(!"ObsSrvIdx_pop_SE" %in% names(args)) {
    if(any(data$UseSrvIdx_pop == 1)) {
      extend_years(idx_draw_se(data$ObsSrvIdx_pop_SE, data$Wt_SrvIdx_pop, data$sigmaSrvIdx_pop_form), closed_loop_yrs, 3, fill = SrvIdx_SE_pop_fill)
    } else {
      array(0.2, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_srv_fleets))
    }
  } else args$ObsSrvIdx_pop_SE

  # Population-specific survey age compositions
  comp_srvage_pop_like <- supplied_or("comp_srvage_pop_like", data$SrvAgeComps_pop_LikeType)
  SrvAgeComps_pop_Type <- supplied_or("SrvAgeComps_pop_Type", extend_years(data$SrvAgeComps_pop_Type, closed_loop_yrs, 1, 'last'))
  ISS_SrvAgeComps_pop <- if(!"ISS_SrvAgeComps_pop" %in% names(args)) {
    if(any(data$UseSrvAgeComps_pop == 1)) {
      extend_years(replicate(sim_list$n_sims, data$ISS_SrvAgeComps_pop[,,,,,,drop = FALSE] * data$Wt_SrvAgeComps_pop),
                   closed_loop_yrs, 3, fill = ISS_SrvAgeComps_pop_fill)
    } else {
      array(100, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas,
                         sim_list$n_sexes, sim_list$n_srv_fleets, sim_list$n_sims))
    }
  } else args$ISS_SrvAgeComps_pop
  ln_SrvAge_pop_theta <- supplied_or("ln_SrvAge_pop_theta", optim_parameters_list$ln_SrvAge_pop_theta[,,,,drop = FALSE])
  ln_SrvAge_pop_theta_agg <- supplied_or("ln_SrvAge_pop_theta_agg", optim_parameters_list$ln_SrvAge_pop_theta_agg)
  SrvAge_pop_corr_pars_agg <- supplied_or("SrvAge_pop_corr_pars_agg", optim_parameters_list$SrvAge_pop_corr_pars_agg)
  SrvAge_pop_corr_pars <- supplied_or("SrvAge_pop_corr_pars", optim_parameters_list$SrvAge_pop_corr_pars[,,,,,drop = FALSE])

  # Population-specific survey length compositions
  comp_srvlen_pop_like <- supplied_or("comp_srvlen_pop_like", data$SrvLenComps_pop_LikeType)
  SrvLenComps_pop_Type <- supplied_or("SrvLenComps_pop_Type", extend_years(data$SrvLenComps_pop_Type, closed_loop_yrs, 1, 'last'))
  ISS_SrvLenComps_pop <- if(!"ISS_SrvLenComps_pop" %in% names(args)) {
    if(any(data$UseSrvLenComps_pop == 1)) {
      extend_years(replicate(sim_list$n_sims, data$ISS_SrvLenComps_pop[,,,,,,drop = FALSE] * data$Wt_SrvLenComps_pop),
                   closed_loop_yrs, 3, fill = ISS_SrvLenComps_pop_fill)
    } else {
      array(100, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas,
                         sim_list$n_sexes, sim_list$n_srv_fleets, sim_list$n_sims))
    }
  } else args$ISS_SrvLenComps_pop
  ln_SrvLen_pop_theta <- supplied_or("ln_SrvLen_pop_theta", optim_parameters_list$ln_SrvLen_pop_theta[,,,,drop = FALSE])
  ln_SrvLen_pop_theta_agg <- supplied_or("ln_SrvLen_pop_theta_agg", optim_parameters_list$ln_SrvLen_pop_theta_agg)
  SrvLen_pop_corr_pars_agg <- supplied_or("SrvLen_pop_corr_pars_agg", optim_parameters_list$SrvLen_pop_corr_pars_agg)
  SrvLen_pop_corr_pars <- supplied_or("SrvLen_pop_corr_pars", optim_parameters_list$SrvLen_pop_corr_pars[,,,,,drop = FALSE])

  # setup survey simulation processes
  sim_list <- Setup_Sim_Survey(
    sim_list = sim_list,
    srv_sel_input = srv_sel_input,
    # length comps selected at length read the fit's selectivity at length, kept at its last year after the data
    SrvLenComps_sel = if(is.null(data$srv_len_comp_sel)) rep("age", data$n_srv_fleets) else ifelse(data$srv_len_comp_sel == 1, "length", "age"),
    srv_sel_l_input = if(any(data$srv_len_comp_sel == 1)) extend_years(replicate(n = sim_list$n_sims, rep$srv_sel_l[,fit_yrs,,,,drop = FALSE]),
                                                                       closed_loop_yrs, 2, 'last') else NULL,
    srv_q_input = srv_q_input,
    ObsSrvIdx_SE = ObsSrvIdx_SE,
    # any estimated part of the index sd, drawn on top of the reported errors
    sigmaSrvIdx_form = if(is.null(data$sigmaSrvIdx_form)) 0 else data$sigmaSrvIdx_form,
    ln_sigmaSrvIdx = optim_parameters_list$ln_sigmaSrvIdx,
    sigmaSrvIdx_pop_form = if(is.null(data$sigmaSrvIdx_pop_form)) 0 else data$sigmaSrvIdx_pop_form,
    ln_sigmaSrvIdx_pop = optim_parameters_list$ln_sigmaSrvIdx_pop,
    ln_sigmaSrvIdxAA = unused_at_age_on_obs_ages(optim_parameters_list$ln_sigmaSrvIdxAA, srv_idx_aa_used, 1, n_obs_om, log(0.5)),
    UseSrvIdxAA = unused_at_age_on_obs_ages(extend_years(data$UseSrvIdxAA, closed_loop_yrs, 2, fill = 'last'), srv_idx_aa_used, 4, n_obs_om),
    use_srv_idx_aa = data$use_srv_idx_aa,
    AgeObsCorr_srv_idx = data$AgeObsCorr_srv_idx,
    trans_rho_srv_idx = if(srv_idx_aa_used) optim_parameters_list$trans_rho_srv_idx,
    trans_rho_srv_idx_year = if(srv_idx_aa_used) optim_parameters_list$trans_rho_srv_idx_year,
    trans_rho_srv_idx_us = if(srv_idx_aa_used) optim_parameters_list$trans_rho_srv_idx_us,
    SrvIdxAA_seas_Type = data$SrvIdxAA_seas_Type,
    UseSrvIdxAA_pop = if(srv_idx_aa_pop_used) extend_years(data$UseSrvIdxAA_pop, closed_loop_yrs, 3, fill = 'last'),
    ln_sigmaSrvIdxAA_pop = if(srv_idx_aa_pop_used) optim_parameters_list$ln_sigmaSrvIdxAA_pop,
    ObsSrvIdxAA_pop_SE = if(srv_idx_aa_pop_used) extend_years(data$ObsSrvIdxAA_pop_SE, closed_loop_yrs, 3, fill = 'last'),
    SrvIdxAA_pop_Type = data$SrvIdxAA_pop_Type,
    SrvIdxAA_pop_LikeType = data$SrvIdxAA_pop_LikeType,
    SrvIdxAA_pop_sigma_form = data$SrvIdxAA_pop_sigma_form,
    SrvIdxAA_pop_seas_Type = data$SrvIdxAA_pop_seas_Type,
    AgeObsCorr_srv_idx_pop = data$AgeObsCorr_srv_idx_pop,
    trans_rho_srv_idx_pop = if(srv_idx_aa_pop_used) optim_parameters_list$trans_rho_srv_idx_pop,
    trans_rho_srv_idx_pop_year = if(srv_idx_aa_pop_used) optim_parameters_list$trans_rho_srv_idx_pop_year,
    trans_rho_srv_idx_pop_us = if(srv_idx_aa_pop_used) optim_parameters_list$trans_rho_srv_idx_pop_us,
    ObsSrvIdxAA_SE = unused_at_age_on_obs_ages(extend_years(data$ObsSrvIdxAA_SE, closed_loop_yrs, 2, fill = 'last'), srv_idx_aa_used, 4, n_obs_om),
    SrvIdxAA_Type = extend_years(data$SrvIdxAA_Type, closed_loop_yrs, 1, fill = 'last'),
    SrvIdxAA_LikeType = data$SrvIdxAA_LikeType, SrvIdxAA_sigma_form = data$SrvIdxAA_sigma_form,
    # data sources the fitted model reports once a year stay annual in the operating model
    SrvIdx_seas_Type = data$SrvIdx_seas_Type,
    SrvIdx_pop_seas_Type = data$SrvIdx_pop_seas_Type,
    SrvAgeComps_seas_Type = data$SrvAgeComps_seas_Type,
    SrvLenComps_seas_Type = data$SrvLenComps_seas_Type,
    SrvAgeComps_pop_seas_Type = data$SrvAgeComps_pop_seas_Type,
    SrvLenComps_pop_seas_Type = data$SrvLenComps_pop_seas_Type,
    # the season each year total sits in, the last fitted year's after the fit
    seas_agg_slot = seas_agg_slot_list(data, length(data$years) + closed_loop_yrs, "srv"),
    ObsSrvIdx_pop_SE = ObsSrvIdx_pop_SE,
    srv_idx_type = data$srv_idx_type,
    srv_idx_ages = data$srv_idx_ages, # ages in each index total
    # index error as in the fit, where a multivariate normal fleet draws from its covariance in the years it covers
    SrvIdx_LikeType = supplied_or("SrvIdx_LikeType", if(is.null(data$SrvIdx_LikeType)) rep(0, data$n_srv_fleets) else data$SrvIdx_LikeType),
    SrvIdx_Cov = supplied_or("SrvIdx_Cov", data$SrvIdx_Cov),
    UseSrvIdx = supplied_or("UseSrvIdx", data$UseSrvIdx),
    SrvIdx_CV = supplied_or("SrvIdx_CV", NULL),
    SrvIdx_Corr = supplied_or("SrvIdx_Corr", NULL),
    t_srv = data$t_srv,

    # Survey age composition specifications
    comp_srvage_like = comp_srvage_like,
    SrvAgeComps_Type = SrvAgeComps_Type,
    ISS_SrvAgeComps = ISS_SrvAgeComps,
    ln_SrvAge_theta = ln_SrvAge_theta,
    ln_SrvAge_theta_agg = ln_SrvAge_theta_agg,
    SrvAge_corr_pars_agg = SrvAge_corr_pars_agg,
    SrvAge_corr_pars = SrvAge_corr_pars,

    # Survey length composition specifications
    comp_srvlen_like = comp_srvlen_like,
    SrvLenComps_Type = SrvLenComps_Type,
    ISS_SrvLenComps = ISS_SrvLenComps,
    ln_SrvLen_theta = ln_SrvLen_theta,
    ln_SrvLen_theta_agg = ln_SrvLen_theta_agg,
    SrvLen_corr_pars_agg = SrvLen_corr_pars_agg,
    SrvLen_corr_pars = SrvLen_corr_pars,

    # population-specific age composition specifications
    comp_srvage_pop_like = comp_srvage_pop_like,
    SrvAgeComps_pop_Type = SrvAgeComps_pop_Type,
    ISS_SrvAgeComps_pop = ISS_SrvAgeComps_pop,
    ln_SrvAge_pop_theta = ln_SrvAge_pop_theta,
    ln_SrvAge_pop_theta_agg = ln_SrvAge_pop_theta_agg,
    SrvAge_pop_corr_pars_agg = SrvAge_pop_corr_pars_agg,
    SrvAge_pop_corr_pars = SrvAge_pop_corr_pars,

    # population-specific length composition specifications
    comp_srvlen_pop_like = comp_srvlen_pop_like,
    SrvLenComps_pop_Type = SrvLenComps_pop_Type,
    ISS_SrvLenComps_pop = ISS_SrvLenComps_pop,
    ln_SrvLen_pop_theta = ln_SrvLen_pop_theta,
    ln_SrvLen_pop_theta_agg = ln_SrvLen_pop_theta_agg,
    SrvLen_pop_corr_pars_agg = SrvLen_pop_corr_pars_agg,
    SrvLen_pop_corr_pars = SrvLen_pop_corr_pars
  )

  # Setup Biological Dynamics -----------------------------------------------
  natmort_input <- supplied_or("natmort_input",
                               extend_years(replicate(n = sim_list$n_sims, truncate_years(rep$natmort, length(data$years))),
                                            closed_loop_yrs, 3, 'last'))
  # biologicals the growth module derives come from the report, the rest from the data
  WAA_input <- supplied_or("WAA_input",
                           extend_years(replicate(n = sim_list$n_sims, (if(is.null(rep$WAA)) data$WAA else rep$WAA)[,,fit_yrs,,,,drop = FALSE]),
                                        closed_loop_yrs, 3, 'last'))
  WAA_fish_input <- supplied_or("WAA_fish_input",
                                extend_years(replicate(n = sim_list$n_sims,
                                                       (if(is.null(rep$WAA_fish)) data$WAA_fish else rep$WAA_fish)[,,fit_yrs,,,,,drop = FALSE]),
                                             closed_loop_yrs, 3, 'last'))
  WAA_srv_input <- supplied_or("WAA_srv_input",
                               extend_years(replicate(n = sim_list$n_sims,
                                                      (if(is.null(rep$WAA_srv)) data$WAA_srv else rep$WAA_srv)[,,fit_yrs,,,,,drop = FALSE]),
                                            closed_loop_yrs, 3, 'last'))
  MatAA_input <- supplied_or("MatAA_input",
                             extend_years(replicate(n = sim_list$n_sims, data$MatAA[,,fit_yrs,,,,drop = FALSE]),
                                          closed_loop_yrs, 3, 'last'))
  AgeingError_input <- supplied_or("AgeingError_input",
                                   extend_years(replicate(n = sim_list$n_sims, data$AgeingError[fit_yrs,,,drop = FALSE]),
                                                closed_loop_yrs, 1, 'last'))
  AgeingError_fish_input <- supplied_or("AgeingError_fish_input",
                                        if(is.null(data$AgeingError_fish)) NULL
                                        else extend_years(replicate(n = sim_list$n_sims, data$AgeingError_fish[fit_yrs,,,,drop = FALSE]),
                                                          closed_loop_yrs, 1, 'last'))
  AgeingError_srv_input <- supplied_or("AgeingError_srv_input",
                                       if(is.null(data$AgeingError_srv)) NULL
                                       else extend_years(replicate(n = sim_list$n_sims, data$AgeingError_srv[fit_yrs,,,,drop = FALSE]),
                                                         closed_loop_yrs, 1, 'last'))
  # the fit's size-age key, where it fits lengths. NULL tells the operating model there are no lengths
  SizeAgeTrans_input <- supplied_or("SizeAgeTrans_input", {
    if(data$fit_lengths == 1 && !is.null(data$SizeAgeTrans) && !all(is.na(data$SizeAgeTrans))) {
      extend_years(replicate(n = sim_list$n_sims, data$SizeAgeTrans[,,fit_yrs,,,,,drop = FALSE]), closed_loop_yrs, 3, 'last')
    } else {
      NULL
    }
  })

  # setup biologicals
  sim_list <- Setup_Sim_Biologicals(
    sim_list = sim_list,
    natmort_input = natmort_input,
    WAA_input = WAA_input,
    WAA_fish_input = WAA_fish_input,
    WAA_srv_input = WAA_srv_input,
    MatAA_input = MatAA_input,
    AgeingError_input = AgeingError_input,
    AgeingError_fish_input = AgeingError_fish_input,
    AgeingError_srv_input = AgeingError_srv_input,
    LenBinMap_input = data$LenBinMap, # model length bins onto the recorded ones, as the fit maps them
    CAAL_LenBinMap_input = data$CAAL_LenBinMap, # model length bins each age-at-length row covers
    SizeAgeTrans_input = SizeAgeTrans_input,
    # keys per fleet from the growth module, each at its fleet's own timing
    SizeAgeTrans_fish_input = if(is.null(rep$SizeAgeTrans_fish)) NULL else extend_years(replicate(n = sim_list$n_sims,
                                                                                                  rep$SizeAgeTrans_fish[,,fit_yrs,,,,,,drop = FALSE]),
                                                                                        closed_loop_yrs, 3, 'last'),
    SizeAgeTrans_srv_input = if(is.null(rep$SizeAgeTrans_srv)) NULL else extend_years(replicate(n = sim_list$n_sims,
                                                                                                rep$SizeAgeTrans_srv[,,fit_yrs,,,,,,drop = FALSE]),
                                                                                      closed_loop_yrs, 3, 'last')
  )

  # weight of the discarded fish, where the fit tells them from the landed ones by length
  if(!is.null(rep$WAA_disc) && !("WAA_fish_input" %in% names(args))) {
    sim_list$WAA_disc <- extend_years(replicate(n = sim_list$n_sims, rep$WAA_disc[,,fit_yrs,,,,,drop = FALSE]), closed_loop_yrs, 3, 'last')
  }

  # growth deviations stuff; conditional during conditioning years, new draws after
  sim_list <- Setup_Sim_Growth_RE(sim_list, data, optim_parameters_list, rep = rep)

  # Setup Recruitment Processes ---------------------------------------------
  h_input <- supplied_or("h_input",
                         replicate(n = sim_list$n_sims, array(rep$h_trans, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs))))
  warn_R0_ref_block_om(data, "condition_closed_loop_simulations")
  R0_input <- if(!"R0_input" %in% names(args)) {

    # R0 can have time blocks, so the conditioned operating model holds the terminal year's value
    # forward through the projection. identical to the year-by-year value in an unblocked model
    n_hist <- length(data$years) # fitted years
    # population by fitted year
    if(is.null(rep$R0_yr)) {
      R0_by_yr <- matrix(rep$R0, sim_list$n_pop, n_hist)
    } else {
      R0_by_yr <- rep$R0_yr[, 1:n_hist, drop = FALSE]
    }
    R0_r = array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs)) # container

    for(p in 1:sim_list$n_pop) {
      for(r in 1:sim_list$n_regions) {
        # the fitted years, then the terminal value held forward, apportioned to the region
        R0_r[p,r,] = c(R0_by_yr[p,], rep(R0_by_yr[p, n_hist], max(0, sim_list$n_yrs - n_hist)))[1:sim_list$n_yrs] * rep$rec_region_prop[p,r]
      } # end r loop
    } # end p loop

    replicate(n = sim_list$n_sims, expr = R0_r)
  } else args$R0_input

  rinit_input <- if(!"rinit_input" %in% names(args)) {
    rinit_r = array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_sims)) # container
    for(p in 1:sim_list$n_pop) {
      for(s in 1:sim_list$n_sims) {
        rinit_r[p,,s] <- rep$rinit[p] * rep$rec_region_prop[p,] # apportioned to regions
      } # end s loop
    } # end p loop
    rinit_r
  } else args$rinit_input

  sexratio_input <- supplied_or("sexratio_input",
                                extend_years(replicate(n = sim_list$n_sims, expr = rep$sexratio[,,fit_yrs,,drop = FALSE]),
                                             closed_loop_yrs, 3, 'last'))
  ln_sigmaR <- supplied_or("ln_sigmaR", optim_parameters_list$ln_sigmaR)
  stray_rate_input <- supplied_or("stray_rate_input",
                                  extend_years(replicate(n = sim_list$n_sims, expr = rep$stray_rate[,fit_yrs,drop = FALSE]),
                                               closed_loop_yrs, 2, 'last'))
  Rec_input <- supplied_or("Rec_input",
                           replicate(n = sim_list$n_sims, expr = rep$Rec[,,fit_yrs,drop = FALSE]))
  ln_InitDevs_input <- supplied_or("ln_InitDevs_input",
                                   replicate(sim_list$n_sims, optim_parameters_list$ln_InitDevs))

  # recruitment options
  rec_dd <- supplied_or("rec_dd", data$rec_dd)
  init_dd <- supplied_or("init_dd", data$rec_dd)
  rec_lag <- supplied_or("rec_lag", data$rec_lag)
  recruitment_opt <- supplied_or("recruitment_opt", data$rec_model)
  RecDevs_model <- supplied_or("RecDevs_model", c("iid", "rw", "ar1")[if(is.null(data$RecDevs_model)) 1 else data$RecDevs_model])
  RecDevs_rho <- if(!"RecDevs_rho" %in% names(args)) {
    if(is.null(optim_parameters_list$RecDevs_rho)) {
      array(0, dim = c(sim_list$n_pop, sim_list$n_regions))
    } else {
      rho_trans(array(optim_parameters_list$RecDevs_rho, dim = c(sim_list$n_pop, sim_list$n_regions)))
    }
  } else args$RecDevs_rho

  # seasonal proportions. ones given by year go on at their mean, and yearly deviations are drawn on
  if(get_rec_prop_model_name(data$rec_seas_prop_model) != "none") {
    fit_rec_seas_prop <- rep$base_rec_seas_prop # without the deviations
  } else {
    fit_rec_seas_prop <- avg_rec_seas_prop(rep$rec_seas_prop, seq_along(data$years))
  }
  rec_seas_prop_input <- supplied_or("rec_seas_prop_input",
                                     array(replicate(sim_list$n_sims, fit_rec_seas_prop), dim = c(dim(fit_rec_seas_prop), sim_list$n_sims)))
  rec_seas_prop_model <- supplied_or("rec_seas_prop_model", get_rec_prop_model_name(data$rec_seas_prop_model))
  if("rec_seas_prop_input" %in% names(args) && !"rec_seas_prop_model" %in% names(args)) rec_seas_prop_model <- "none" # a supplied proportion is taken as it stands
  if(!"rec_seas_prop_input" %in% names(args) && data$use_fixed_rec_seas_prop == 1 && length(dim(data$fixed_rec_seas_prop)) == 3) {
    fixed_by_yr <- replicate(sim_list$n_sims, data$fixed_rec_seas_prop)
    rec_seas_prop_input <- extend_years(fixed_by_yr, closed_loop_yrs, 2)
    for(y in length(data$years) + seq_len(closed_loop_yrs)) {
      rec_seas_prop_input[,y,,] <- fit_rec_seas_prop
    } # end y loop
  }
  sigma_rec_seas_prop <- rec_seas_prop_rho <- 0
  rec_seas_prop_devs_input <- NULL
  if(get_rec_prop_model_name(data$rec_seas_prop_model) != "none") {
    sigma_rec_seas_prop <- exp(optim_parameters_list$ln_sigma_rec_seas_prop)
    rec_seas_prop_rho <- if(get_rec_prop_model_name(data$rec_seas_prop_model) == "ar1") rho_trans(optim_parameters_list$rec_seas_prop_rho) else 0
    rec_seas_prop_devs_input <- extend_years(replicate(sim_list$n_sims, optim_parameters_list$rec_seas_prop_devs), closed_loop_yrs, 2)
  }

  # population proportions, whose yearly deviations are drawn on for populations that have them
  rec_pop_prop_model <- supplied_or("rec_pop_prop_model", get_rec_prop_model_name(data$rec_pop_prop_model))
  sigma_rec_pop_prop <- rec_pop_prop_rho <- 0
  rec_pop_prop_devs_input <- NULL
  if(get_rec_prop_model_name(data$rec_pop_prop_model) != "none") {
    has_devs <- rowSums(!is.na(data$map_rec_pop_prop_devs)) > 0
    sigma_rec_pop_prop <- exp(as.vector(optim_parameters_list$ln_sigma_rec_pop_prop)) * has_devs
    rec_pop_prop_rho <- if(get_rec_prop_model_name(data$rec_pop_prop_model) == "ar1") rho_trans(as.vector(optim_parameters_list$rec_pop_prop_rho)) else 0
    rec_pop_prop_devs_input <- extend_years(replicate(sim_list$n_sims, optim_parameters_list$rec_pop_prop_devs), closed_loop_yrs, 2)
  }

  # setup recruitment simulation
  sim_list <- Setup_Sim_Rec(
    sim_list = sim_list,
    spawn_seas = data$spawn_seas,
    do_recruits_move = data$do_recruits_move,
    t_spawn = data$t_spawn,
    init_age_strc = data$init_age_strc,
    h_input = h_input,
    R0_input = R0_input,
    rinit_input = rinit_input,
    use_rinit = data$use_rinit,
    sexratio_input = sexratio_input,
    ln_sigmaR = ln_sigmaR,
    sigmaR_switch = supplied_or("sigmaR_switch", if(is.null(data$sigmaR_switch)) 1 else data$sigmaR_switch), # first year on the late sigmaR
    Rec_input = Rec_input,
    ln_InitDevs_input = ln_InitDevs_input,
    recruitment_opt = recruitment_opt,
    rec_dd = rec_dd,
    init_dd = init_dd,
    rec_lag = rec_lag,
    SR_ref_yr = if(is.null(data$SR_ref_yr)) 1 else data$SR_ref_yr, # match the fit's per-recruit reference year
    RecDevs_model = RecDevs_model, # recruitment process error the projection draws under
    RecDevs_rho = RecDevs_rho, # ar1 correlation, natural scale
    stray_rate_input = stray_rate_input,
    rec_seas_prop_input = rec_seas_prop_input,
    rec_seas_prop_model = rec_seas_prop_model,
    sigma_rec_seas_prop = supplied_or("sigma_rec_seas_prop", sigma_rec_seas_prop),
    rec_seas_prop_rho = supplied_or("rec_seas_prop_rho", rec_seas_prop_rho),
    rec_seas_prop_devs_input = supplied_or("rec_seas_prop_devs_input", rec_seas_prop_devs_input),
    rec_pop_prop_model = rec_pop_prop_model,
    sigma_rec_pop_prop = supplied_or("sigma_rec_pop_prop", sigma_rec_pop_prop),
    rec_pop_prop_rho = supplied_or("rec_pop_prop_rho", rec_pop_prop_rho),
    rec_pop_prop_devs_input = supplied_or("rec_pop_prop_devs_input", rec_pop_prop_devs_input),
    rec_settle_frac = supplied_or("rec_settle_frac", data$rec_settle_frac)
  )

  # deviations past the fit are shared as in its penalty
  sim_list$rec_devs_cell <- get_fit_rec_devs_draws(data = data, pars = optim_parameters_list, rep = rep)

  # Setup Tagging -----------------------------------------------------------
  n_tags_rel_input <- supplied_or("n_tags_rel_input",
                                  if(!is.na(sum(data$conv_tagged_fish))) apply(data$conv_tagged_fish, 1, sum) else NA)
  n_tags <- supplied_or("n_tags", NULL)
  conv_tag_release_indicator <- supplied_or("conv_tag_release_indicator",
                                            if(exists("conv_tag_release_indicator", data)) data$conv_tag_release_indicator else NA)
  ln_init_conv_tag_mort <- supplied_or("ln_init_conv_tag_mort", optim_parameters_list$ln_init_conv_tag_mort)
  ln_conv_tag_shed <- supplied_or("ln_conv_tag_shed", optim_parameters_list$ln_conv_tag_shed)
  conv_tag_fish_reporting_input <- supplied_or("conv_tag_fish_reporting_input",
                                               if(is.null(rep$conv_tag_fish_reporting)) NULL else extend_years(replicate(n = sim_list$n_sims,
                                                                                                                         rep$conv_tag_fish_reporting),
                                                                                                               closed_loop_yrs, 2, 'last'))
  use_conv_fish_tagging <- supplied_or("use_conv_fish_tagging", data$use_conv_fish_tagging)
  conv_fish_tag_like <- supplied_or("conv_fish_tag_like", data$conv_fish_tag_like)
  ln_conv_fish_tag_theta <- supplied_or("ln_conv_fish_tag_theta", optim_parameters_list$ln_conv_fish_tag_theta)

  # setup tagging simulation
  if(!is.null(n_tags)) sim_list$n_tags_rel_input <- NULL # set release input to NULL if n_tags is specified.
  sim_list <- Setup_Sim_Tagging(
    sim_list = sim_list,
    conv_tag_max_liberty = data$conv_tag_max_liberty,
    conv_tag_t_tagging = data$conv_tag_t_tagging,
    n_tags = n_tags,
    n_tags_rel_input = n_tags_rel_input * data$Wt_Tagging,
    conv_tag_release_indicator = conv_tag_release_indicator,
    conv_tag_release_platform = if(is.null(data$conv_tag_release_platform)) {
      default_tag_release_platform(conv_tag_release_indicator)
    } else data$conv_tag_release_platform,
    ln_init_conv_tag_mort = ln_init_conv_tag_mort,
    ln_conv_tag_shed = ln_conv_tag_shed,
    conv_fish_tag_attr = data$conv_fish_tag_attr,
    conv_tag_fish_reporting_input = conv_tag_fish_reporting_input,
    use_conv_fish_tagging = use_conv_fish_tagging,
    conv_fish_tag_like = conv_fish_tag_like,
    ln_conv_fish_tag_theta = ln_conv_fish_tag_theta,
    conv_tag_pop_pool = data$conv_tag_pop_pool, # recaptures the fit pools into one count
    conv_tag_age_pool = data$conv_tag_age_pool,
    conv_tag_sex_pool = data$conv_tag_sex_pool,
    # the fit's releases by age
    conv_tagged_fish_input = supplied_or("conv_tagged_fish_input",
                                         if(!anyNA(data$conv_tagged_fish)) data$conv_tagged_fish * data$Wt_Tagging)
  )

  # Movement ----------------------------------------------------------------
  Movement <- supplied_or("Movement", extend_years(replicate(n = sim_list$n_sims, rep$Movement[,,,fit_yrs,,,,drop = FALSE]),
                                                   closed_loop_yrs, 4, 'last'))
  sim_list$Movement <- Movement
  sgl_seas_spawning_movement <- supplied_or("sgl_seas_spawning_movement",
                                            extend_years(replicate(n = sim_list$n_sims, data$sgl_seas_spawning_movement[,,,fit_yrs,,,drop = FALSE]),
                                                         closed_loop_yrs, 4, 'last'))
  sim_list$sgl_seas_spawning_movement <- sgl_seas_spawning_movement
  sim_list$use_spawning_movement <- supplied_or("use_spawning_movement", data$use_spawning_movement) # whether that movement applies
  sim_list$move_timing <- supplied_or("move_timing", if(is.null(data$move_timing)) 0 else data$move_timing)
  sim_list$expm_nsub <- supplied_or("move_expm_nsub", if(is.null(data$move_expm_nsub)) 0 else data$move_expm_nsub)
  sim_list$Mrate <- supplied_or("Mrate",
                                if(sim_list$move_timing != 2 || is.null(rep$Mrate)) NULL
                                else extend_years(replicate(n = sim_list$n_sims, rep$Mrate[,,,fit_yrs,,,,drop = FALSE]), closed_loop_yrs, 4, 'last'))
  # the steps and each step's rates, if the fit split its seasons
  sim_list$move_steps <- supplied_or("move_steps",
                                     if(sim_list$move_timing != 2 || is.null(rep$Mrate_step)) NULL
                                     else list(seas = data$move_step_dat$seas, len = data$move_step_dat$len,
                                               Mrate = extend_years(replicate(n = sim_list$n_sims, rep$Mrate_step[,,,fit_yrs,,,,drop = FALSE]), closed_loop_yrs, 4, 'last')))

  # movement deviations; conditional during conditioning years, new draws after
  sim_list <- Setup_Sim_Movement(sim_list, data, optim_parameters_list)

  # selectivity deviations; the fit's over the conditioning years, and then drawn on through the projection. F is
  # the control rule's past the fit, so its deviations and discard mortality's stay at the fit
  if(!any(c("fish_sel_input", "ret_sel_input", "srv_sel_input") %in% names(args))) {
    sim_list <- Setup_Sim_Fleet_Devs(sim_list, data, optim_parameters_list, random = random)
    if(!is.null(sim_list$fleet_devs_on)) sim_list$fleet_devs_on[c("F", "dmr")] <- FALSE
  }

  # State-space numbers at age ----------------------------------------------
  sim_list$NAA_re <- supplied_or("NAA_re", if(is.null(data$NAA_re)) 0 else data$NAA_re)
  state_on <- isTRUE(sim_list$NAA_re > 0)

  # the fit's process error in naa, the sd kept at the terminal year through the projection years
  naa_process <- if(state_on && !is.null(optim_parameters_list$ln_sigmaNAA)) naa_process_from_fit(data, optim_parameters_list)
  if(!is.null(naa_process)) naa_process$sigmaNAA <- extend_years(naa_process$sigmaNAA, closed_loop_yrs, 3, 'last')
  for(opt_name in c("sigmaNAA", "naa_rho", "NAA_re_pop", "NAA_re_region", "NAA_re_sex", "NAA_re_season",
                    "naa_pop_corr", "naa_region_corr", "naa_sex_corr")) {
    sim_list[[opt_name]] <- supplied_or(opt_name,
                                        if(!is.null(naa_process)) naa_process[[opt_name]]
                                        else if(opt_name == "naa_rho") c(age = 0, year = 0, cohort = 0)
                                        else 0)
  } # end opt_name loop

  # The active ages are reused unchanged, and the active years run on through the projection, since the
  # operating model should keep generating process error in the future, not stop at the data.
  sim_list$naa_re_ages <- supplied_or("naa_re_ages", if(!state_on || is.null(data$naa_re_ages)) integer(0) else data$naa_re_ages)
  sim_list$naa_re_yrs <- supplied_or("naa_re_yrs",
                                     if(!state_on || is.null(data$naa_re_yrs) || !length(data$naa_re_yrs)) integer(0)
                                     else seq(min(data$naa_re_yrs), sim_list$n_yrs))

  # the populations and regions the fit has a state in
  sim_list$naa_re_where <- naa_process$naa_re_where

  # the active seasons are reused unchanged; season one alone is the annual state
  sim_list$naa_re_seas <- supplied_or("naa_re_seas", if(!state_on) 1 else if(is.null(data$naa_re_seas)) 1 else data$naa_re_seas)
  sim_list$naa_season_corr <- supplied_or("naa_season_corr", if(!is.null(naa_process)) naa_process$naa_season_corr else 0)

  # number of conditioning years
  sim_list$n_cond_yrs <- supplied_or("n_cond_yrs", length(data$years))

  # the fit's own deviations over the conditioning years and zero after, so a projection walk starts
  # from the fit's last one. a supplied catchability is taken as it stands and gets none
  if(!"fish_q_input" %in% names(args)) {
    sim_list$ln_fish_q_devs <- extend_years(replicate(n = sim_list$n_sims, fish_q_fit$devs), closed_loop_yrs, 2)
  }
  if(!"srv_q_input" %in% names(args)) {
    sim_list$ln_srv_q_devs <- extend_years(replicate(n = sim_list$n_sims, srv_q_fit$devs), closed_loop_yrs, 2)
  }

  # conditioning on the numbers-at-age process error
  state_estimates_known <- state_on && !is.null(sd_rep$par.random) && "ln_NAA" %in% names(sd_rep$par.random)
  if(state_on && !state_estimates_known && !("naa_eta_input" %in% names(args))) {
    warning("The fit has a state on the numbers at age, but sd_rep carries no random effects for it, so its ",
            "innovations cannot be read and the conditioning years will draw their own. Pass sd_rep with ",
            "par.random, or naa_eta_input directly, for the conditioning years to reproduce the fit.", call. = FALSE)
  }

  # derive NAA PE to use in conditioning period
  if(state_on && state_estimates_known && !("naa_eta_input" %in% names(args)) && !is.null(rep$NAA_pred)) {
    n_cond <- dim(rep$NAA_pred)[3] # the fitted years
    fit_eta <- naa_eta_from_fit(optim_parameters_list$ln_NAA, rep$NAA_pred, data, n_cond)
    eta <- array(0, dim = c(dim(fit_eta), sim_list$n_sims))
    for(i in seq_len(sim_list$n_sims)) {
      eta[,,,,,,i] <- fit_eta
    } # end i loop
    sim_list$naa_eta_input <- eta
  } else if("naa_eta_input" %in% names(args)) sim_list$naa_eta_input <- args$naa_eta_input

  # setup dsem - conditional on historical fits
  if(!is.null(data$dsem_model)) sim_list <- Setup_Sim_DSEM(sim_list, data, optim_parameters_list, rep = rep, condition_on_fit = TRUE)

  return(sim_list)

} # end function

#' Get reference points in a closed-loop simulation
#'
#' Computes fishery and biological reference points from either the true values in the
#' operating model or the assessment's data and report, using
#' \code{\link{Get_Reference_Points}}. Supports single-region and multi-region reference
#' points.
#'
#' @param use_true_values Whether reference points are computed from the operating model
#'   in \code{sim_env} (\code{TRUE}) or from \code{asmt_data} and \code{asmt_rep}
#'   (\code{FALSE}) (required).
#' @param sim_env Simulation environment.
#' @param asmt_data Data list from the assessment (default = \code{NULL}). Required when
#'   \code{use_true_values = FALSE}.
#' @param asmt_rep Report list from the assessment (default = \code{NULL}). Required when
#'   \code{use_true_values = FALSE}.
#' @param t_spawn Fraction of the spawning season elapsed before spawning
#'   (default = \code{sim_env$t_spawn}, the operating model's value).
#' @param y Last year used in the calculations, usually the last year of the assessment or
#'   simulation (required).
#' @param sim Simulation replicate in \code{sim_env} (required).
#' @param reference_points_opt List of reference point options:
#'   \describe{
#'     \item{\code{n_avg_yrs}}{Number of years to average demographic rates over
#'       (default = \code{1}).}
#'     \item{\code{SPR_x}}{Target SPR fraction (default = \code{0.4}).}
#'     \item{\code{calc_rec_st_yr}}{Year to start calculating mean recruitment
#'       (default = \code{1}).}
#'     \item{\code{rec_age}}{Age at recruitment (default = \code{1}).}
#'     \item{\code{calc_rec_yrs}}{Model years to average recruitment over, in place of
#'       \code{calc_rec_st_yr} and \code{rec_age}. These stay fixed as the loop adds years
#'       (default = \code{NULL}).}
#'     \item{\code{type}}{\code{"single_region"} or \code{"multi_region"}
#'       (default = \code{"single_region"}).}
#'     \item{\code{what}}{Reference point method: \code{"SPR"} or \code{"MSY"} for a
#'       single region, and \code{"independent_SPR"}, \code{"independent_MSY"},
#'       \code{"global_SPR"}, \code{"global_MSY"} or \code{"local_MSY"} for multiple
#'       regions (default = \code{"SPR"}).}
#'     \item{\code{is_discard_fleet}}{Indicator for fleets whose catch is left out of the
#'       landed yield (\code{1}) or not (\code{0}) \code{[n_fish_fleets]}. These fleets
#'       still contribute to fishing mortality (default = \code{NULL}, all landing
#'       fleets).}
#'   }
#' @param n_proj_yrs Number of projection years (required).
#'
#' @return A list with:
#'   \describe{
#'     \item{\code{f_ref_pt}}{Fishery reference points \code{[n_regions x n_proj_yrs]}.}
#'     \item{\code{b_ref_pt}}{Biological reference points \code{[n_pop x n_regions x
#'       n_proj_yrs]}.}
#'     \item{\code{virgin_b_ref_pt}}{Unfished biological reference points \code{[n_pop x
#'       n_regions x n_proj_yrs]}.}
#'     \item{\code{pop_b_ref_pt}}{Population-level biological reference points
#'       \code{[n_pop x n_regions x n_proj_yrs]}.}
#'     \item{\code{virgin_pop_b_ref_pt}}{Unfished population-level biological reference
#'       points \code{[n_pop x n_regions x n_proj_yrs]}.}
#'     \item{\code{F_split}}{Share of each region's F by season and fleet, for the
#'       \code{F_split} of \code{\link{Do_Population_Projection}}, which needs it after a
#'       year in which a region was closed \code{[n_regions x n_seas x n_fish_fleets]}.}
#'   }
#'
#' @export get_closed_loop_reference_points
#' @family Closed Loop Simulations
get_closed_loop_reference_points <- function(use_true_values,
                                             sim_env,
                                             asmt_data = NULL,
                                             asmt_rep = NULL,
                                             t_spawn = sim_env$t_spawn,
                                             y,
                                             sim,
                                             reference_points_opt = list(
                                               n_avg_yrs = 1,
                                               SPR_x = 0.4,
                                               calc_rec_st_yr = 1,
                                               rec_age = 1,
                                               type = 'single_region',
                                               what = "SPR",
                                               is_discard_fleet = NULL
                                             ),
                                             n_proj_yrs
                                             ) {

  if(use_true_values) {

    # Build data and report objects to feed into reference points
    data_obj <- list(
      ages = 1:sim_env$n_ages,
      years = 1:y,
      n_pop = sim_env$n_pop,
      natal_region = sim_env$natal_region,
      n_seas = sim_env$n_seas,
      seasdur = sim_env$seasdur,
      spawn_seas = sim_env$spawn_seas,
      n_fish_fleets = sim_env$n_fish_fleets,
      n_regions = sim_env$n_regions,
      rec_model = if(isTRUE(sim_env$recruitment_opt == 2)) 2 else 1, # Ricker if the operating model's curve is
      rec_dd = sim_env$rec_dd,
      SR_ref_yr = if(is.null(sim_env$SR_ref_yr)) 1 else min(y, sim_env$SR_ref_yr), # year the curve takes its unfished spawning biomass from
      WAA = array(sim_env$WAA[,,1:y, ,, , sim],
                  dim = c(sim_env$n_pop, sim_env$n_regions, length(1:y), sim_env$n_seas, sim_env$n_ages, sim_env$n_sexes)),
      WAA_fish = array(sim_env$WAA_fish[,,1:y,,,,,sim],
                       dim = c(sim_env$n_pop, sim_env$n_regions, length(1:y), sim_env$n_seas, sim_env$n_ages, sim_env$n_sexes, sim_env$n_fish_fleets)),
      MatAA = array(sim_env$MatAA[,, 1:y,, , , sim],
                    dim = c(sim_env$n_pop, sim_env$n_regions, length(1:y), sim_env$n_seas, sim_env$n_ages, sim_env$n_sexes)),
      do_recruits_move = sim_env$do_recruits_move,
      move_timing = if(is.null(sim_env$move_timing)) 0 else sim_env$move_timing,
      move_expm_nsub = if(is.null(sim_env$expm_nsub)) 0 else sim_env$expm_nsub,
      use_spawning_movement = sim_env$use_spawning_movement,
      rec_settle_frac = sim_env$rec_settle_frac, # when in the season recruits settle
      move_step_dat = if(is.null(sim_env$move_steps)) NULL else data.frame(seas = sim_env$move_steps$seas, len = sim_env$move_steps$len) # the steps, if seasons are split
    )

    # Build rep list if not doing assessment (using truth)
    rep_obj <- list(
      Fmort = array(sim_env$Fmort[, 1:y,, , sim], dim = c(sim_env$n_regions, length(1:y), sim_env$n_seas, sim_env$n_fish_fleets)),
      dmr = array(sim_env$dmr[, 1:y,, , sim], dim = c(sim_env$n_regions, length(1:y), sim_env$n_seas, sim_env$n_fish_fleets)),
      fish_sel = array(sim_env$fish_sel[,, 1:y,, , , , sim, drop = FALSE],
                       dim = c(sim_env$n_pop, sim_env$n_regions, length(1:y), sim_env$n_seas, sim_env$n_ages, sim_env$n_sexes, sim_env$n_fish_fleets)),
      ret_sel = array(sim_env$ret_sel[,, 1:y,, , , , sim, drop = FALSE],
                      dim = c(sim_env$n_pop, sim_env$n_regions, length(1:y), sim_env$n_seas, sim_env$n_ages, sim_env$n_sexes, sim_env$n_fish_fleets)),
      natmort = array(sim_env$natmort[,, 1:y, , , , sim],
                      dim = c(sim_env$n_pop, sim_env$n_regions, length(1:y), sim_env$n_seas, sim_env$n_ages, sim_env$n_sexes)),
      h_trans = array(sim_env$h[,, y, sim], dim = c(sim_env$n_pop, sim_env$n_regions)),
      R0 = apply(sim_env$R0[,, y, sim, drop = FALSE], 1, sum),
      rec_pop_prop = get_sim_rec_pop_prop(sim_env, 1:y, sim), # by year when the split over populations changes
      stray_rate = array(sim_env$stray_rate[,1:y,sim], dim = c(sim_env$n_pop, length(1:y))),
      rec_seas_prop = if(length(dim(sim_env$rec_seas_prop)) == 3) {
        array(sim_env$rec_seas_prop[,,sim], dim = c(sim_env$n_pop, sim_env$n_seas)) # the same in every year
      } else {
        array(sim_env$rec_seas_prop[,1:y,,sim], dim = c(sim_env$n_pop, y, sim_env$n_seas))
      },
      sexratio = array(sim_env$sexratio[,,1:y,,sim], dim = c(sim_env$n_pop, sim_env$n_regions, length(1:y), sim_env$n_sexes)),
      # Get_Reference_Points averages the generator on the rate scale under continuous
      # movement (mean(expm(Q)) != expm(mean(Q))), so Mrate must reach rep as well
      Mrate = if(is.null(sim_env$Mrate)) NULL else
        array(sim_env$Mrate[,,, 1:y,,,, sim],
              dim = c(sim_env$n_pop, sim_env$n_regions, sim_env$n_regions, length(1:y), sim_env$n_seas, sim_env$n_ages, sim_env$n_sexes)),
      Mrate_step = if(is.null(sim_env$move_steps)) NULL else
        array(sim_env$move_steps$Mrate[,,, 1:y,,,, sim],
              dim = c(sim_env$n_pop, sim_env$n_regions, sim_env$n_regions, length(1:y), length(sim_env$move_steps$len), sim_env$n_ages, sim_env$n_sexes)),
      rec_region_prop = {
        R0_slice <- sim_env$R0[,, y, sim, drop = FALSE]
        row_sums <- rowSums(R0_slice)
        array(R0_slice / row_sums, dim = c(sim_env$n_pop, sim_env$n_regions))
      },
      Rec = array(sim_env$Rec[, , 1:y, sim], dim = c(sim_env$n_pop, sim_env$n_regions, length(1:y))),
      Movement = array(sim_env$Movement[, , , 1:y, , , , sim],
                       dim = c(sim_env$n_pop, sim_env$n_regions, sim_env$n_regions, length(1:y), sim_env$n_seas, sim_env$n_ages, sim_env$n_sexes)),
      sgl_seas_spawning_movement = array(sim_env$sgl_seas_spawning_movement[, , , 1:y, , , sim],
                                         dim = c(sim_env$n_pop, sim_env$n_regions, sim_env$n_regions, length(1:y), sim_env$n_ages, sim_env$n_sexes)),
      move_timing = if(is.null(sim_env$move_timing)) 0 else sim_env$move_timing
    )

    # get sex ratio
    if(sim_env$n_sexes == 1) {
      tmp_sex_ratio_f <- array(0.5, dim = c(sim_env$n_pop, sim_env$n_regions))
    } else {
      tmp_sex_ratio_f <- array(sim_env$sexratio[,,y,1,sim], dim = c(sim_env$n_pop, sim_env$n_regions))
    }

  } else {
    data_obj <- asmt_data
    rep_obj <- asmt_rep
    if(data_obj$n_sexes == 1) {
      tmp_sex_ratio_f <- array(0.5, dim = c(sim_env$n_pop, sim_env$n_regions))
    } else {
      tmp_sex_ratio_f <- array(rep_obj$sexratio[,,y,1], dim = c(data_obj$n_pop, data_obj$n_regions))
    }
  }

  # mean recruitment is reported under every method, so MSY option lists without a recruitment window get the defaults
  if(is.null(reference_points_opt$calc_rec_st_yr)) reference_points_opt$calc_rec_st_yr <- 1
  if(is.null(reference_points_opt$rec_age)) reference_points_opt$rec_age <- 1

  # dealing with whether there are any discard fleets
  reference_points_opt$is_discard_fleet <- if(!is.null(reference_points_opt$is_discard_fleet)) {
    reference_points_opt$is_discard_fleet
  } else {
    rep(0, data_obj$n_fish_fleets)
  }

  # get reference points based on true values
  reference_points <- Get_Reference_Points(data = data_obj,
                                           rep = rep_obj,
                                           SPR_x = reference_points_opt$SPR_x,
                                           t_spawn = t_spawn,
                                           sex_ratio_f = tmp_sex_ratio_f,
                                           calc_rec_st_yr = reference_points_opt$calc_rec_st_yr,
                                           rec_age = reference_points_opt$rec_age,
                                           calc_rec_yrs = reference_points_opt$calc_rec_yrs,
                                           type = reference_points_opt$type,
                                           what = reference_points_opt$what,
                                           n_avg_yrs = reference_points_opt$n_avg_yrs,
                                           is_discard_fleet = reference_points_opt$is_discard_fleet
  )

  # extract fishery and biological reference points
  f_ref_pt <- array(reference_points$f_ref_pt, dim = c(data_obj$n_regions, n_proj_yrs)) # fishery reference points

  # biological reference points, by population, region and projection year
  b_ref_pt <- array(reference_points$b_ref_pt, dim = c(data_obj$n_pop, data_obj$n_regions, n_proj_yrs))
  virgin_b_ref_pt <- array(reference_points$virgin_b_ref_pt, dim = c(data_obj$n_pop, data_obj$n_regions, n_proj_yrs))
  pop_b_ref_pt <- array(reference_points$pop_b_ref_pt, dim = c(data_obj$n_pop, data_obj$n_regions, n_proj_yrs))
  virgin_pop_b_ref_pt <- array(reference_points$virgin_pop_b_ref_pt, dim = c(data_obj$n_pop, data_obj$n_regions, n_proj_yrs))

  return(list(
    f_ref_pt = f_ref_pt,
    b_ref_pt = b_ref_pt,
    virgin_b_ref_pt = virgin_b_ref_pt,
    pop_b_ref_pt = pop_b_ref_pt,
    virgin_pop_b_ref_pt = virgin_pop_b_ref_pt,
    F_split = reference_points$F_split
  ))

} # end function



# Catch Advice To Fishing Mortality --------------------------------------------
#
# Call order, outermost first, once per closed loop year:
#
#   catch_to_F_om()            sweeps the seasons in order, earlier seasons settled first
#    +- solve_om_season_F()    tapes one season's catch with RTMB for solve_log_catch_newton()
#        +- om_season_catch()      what catch does a trial F give this season?
#
# Regions are solved one at a time, except where one region's F changes another's catch, which is under
# move_timing 2, and in the spawning season under rec_lag 0, where recruits come from every region.

#' Operating model catch over one season at a trial F
#'
#' Runs one season of the operating model from the numbers at the start of the season,
#' with the same mortality, movement and catch equation as \code{\link{apply_pop_dy}} and
#' \code{\link{generate_fishery_catch_comp_idx}}. Only the \code{rec_lag = 0} recruitment
#' step writes into \code{sim_env}, and the annual cycle sets those values again.
#'
#' @param N Numbers at age at the start of the season, with known recruits added
#'   \code{[n_pop x n_regions x n_ages x n_sexes]}.
#' @param F_seas Trial F \code{[n_regions x n_fish_fleets]}.
#' @param y,seas,sim Year, season and replicate.
#' @param sim_env Simulation environment from \code{\link{Setup_sim_env}}.
#' @param target_units Catch units for each fleet \code{[n_fish_fleets]}: \code{1} for
#'   biomass (through \code{WAA_fish}), \code{0} for numbers.
#' @param spawn_recruits Whether this year's recruits enter this season from its own
#'   spawning biomass (\code{rec_lag = 0} in \code{spawn_seas}) (default = \code{FALSE}).
#'
#' @return List with \code{catch} \code{[n_regions x n_fish_fleets]} in
#'   \code{target_units}, \code{N_end} (survivors at the end of the season before ageing,
#'   dimensioned as \code{N}) and \code{Rec_y} \code{[n_pop x n_regions]} (this year's
#'   recruitment under \code{spawn_recruits}, \code{NULL} otherwise).
#' @keywords internal
om_season_catch <- function(N, F_seas, y, seas, sim, sim_env, target_units, spawn_recruits = FALSE) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # get dimensions
  n_pop <- sim_env$n_pop
  n_regions <- sim_env$n_regions
  n_ages <- sim_env$n_ages
  n_sexes <- sim_env$n_sexes
  n_fish_fleets <- sim_env$n_fish_fleets
  move_timing <- if(is.null(sim_env$move_timing)) 0 else sim_env$move_timing
  expm_nsub <- if(is.null(sim_env$expm_nsub)) 0 else sim_env$expm_nsub
  seasdur <- sim_env$seasdur[seas]

  # total mortality, with every fleet fishing the region adding to it
  ZAA <- array(0, dim = c(n_pop, n_regions, n_ages, n_sexes))
  for(p in 1:n_pop) {
    for(r in 1:n_regions) {

      ZAA[p,r,,] <- sim_env$natmort[p,r,y,seas,,,sim] * seasdur # natural mortality is a rate per year
      for(f in 1:n_fish_fleets) {
        sel <- sim_env$fish_sel[p,r,y,seas,,,f,sim] # total selectivity
        ret <- sim_env$ret_sel[p,r,y,seas,,,f,sim] # proportion of selected fish retained
        dmr <- sim_env$dmr[r,y,seas,f,sim] # proportion of discards that die
        ZAA[p,r,,] <- ZAA[p,r,,] + F_seas[r,f] * sel * (ret + (1 - ret) * dmr) # retained plus dead discards
      } # end f loop

    } # end r loop
  } # end p loop

  # under move_timing 0 fish move at the start of the season and are caught where they land
  N_fished <- N
  if(n_regions > 1 && move_timing == 0) {
    first_age <- if(sim_env$do_recruits_move == 1) 1 else 2 # recruits stay put unless they move from birth
    for(p in 1:n_pop) {
      for(a in first_age:n_ages) {
        for(s in 1:n_sexes) {
          N_fished[p,,a,s] <- as.vector(t(N[p,,a,s]) %*% sim_env$Movement[p,,,y,seas,a,s,sim])
        } # end s loop
      } # end a loop
    } # end p loop
  } # end if movement at the start of the season

  # under rec_lag 0 this year's recruits arrive now, from the spawning biomass this season's F leaves
  Rec_y <- NULL
  if(spawn_recruits) {

    spawn_biom <- compute_biom_y_sim(y, seas, sim, sim_env,
                                     NAA_s = array(N_fished, dim = c(n_pop, n_regions, 1, 1, n_ages, n_sexes)), # survivors only, as apply_pop_dy
                                     ZAA_s = array(ZAA, dim = c(n_pop, n_regions, 1, 1, n_ages, n_sexes)))
    SSB_vals <- array(sim_env$SSB[,,,sim], dim = c(n_pop, n_regions, sim_env$n_yrs))
    SSB_vals[,,y] <- spawn_biom$SSB_y # this year's spawning biomass at the trial F
    det_rec <- array(sim_det_recruitment(y, sim, sim_env, SSB_vals = SSB_vals), dim = c(n_pop, n_regions))

    # deviations drawn at the end of last year, or the conditioned recruitment where Rec_input covers the year
    use_rec_input <- !is.null(sim_env$Rec_input) && y <= dim(sim_env$Rec_input)[3]
    if(use_rec_input) {
      Rec_y <- array(sim_env$Rec_input[,,y,sim], dim = c(n_pop, n_regions))
    } else {
      Rec_y <- det_rec * exp(array(sim_env$ln_RecDevs[,,y,sim], dim = c(n_pop, n_regions)))
    }

    for(p in 1:n_pop) {
      for(r in 1:n_regions) {
        for(s in 1:n_sexes) {
          N[p,r,1,s] <- Rec_y[p,r] * get_sim_rec_seas_prop(sim_env, y, sim)[p,seas] * sim_env$sexratio[p,r,y,s,sim] *
            get_settle_scale(sim_env$natmort[p,r,y,seas,1,s,sim], sim_env$seasdur[seas], sim_env$rec_settle_frac[p,seas])
          N_fished[p,r,1,s] <- N[p,r,1,s]
        } # end s loop
      } # end r loop
    } # end p loop

    # recruits that move from birth missed the move at the start of the season
    if(n_regions > 1 && move_timing == 0 && sim_env$do_recruits_move == 1) {
      for(p in 1:n_pop) {
        for(s in 1:n_sexes) {
          N_fished[p,,1,s] <- as.vector(t(N_fished[p,,1,s]) %*% sim_env$Movement[p,,,y,seas,1,s,sim])
        } # end s loop
      } # end p loop
    }

  } # end if recruits from this year's spawning

  # numbers removable over the season. under move_timing 2 fish move while dying, so integrate over the season
  if(move_timing == 2) {
    Avail <- array(0, dim = c(n_pop, n_regions, n_ages, n_sexes))
    # each season one step unless it is split
    if(is.null(sim_env$move_steps)) {
      seas_steps <- list(seas = seq_len(sim_env$n_seas), len = rep(1, sim_env$n_seas), Mrate = sim_env$Mrate)
    } else {
      seas_steps <- sim_env$move_steps
    }
    step_idx <- which(seas_steps$seas == seas) # the season's steps
    for(p in 1:n_pop) {
      for(a in 1:n_ages) {
        for(s in 1:n_sexes) {
          Avail[p,,a,s] <- integrate_seas_abundance(N[p,,a,s],
                                                    ZAA[p,,a,s],
                                                    seas_steps$Mrate[p,,,y,step_idx,a,s,sim],
                                                    seasdur,
                                                    expm_nsub = expm_nsub,
                                                    len = seas_steps$len[step_idx])
        } # end s loop
      } # end a loop
    } # end p loop
  } else {
    Avail <- N_fished * (1 - exp(-ZAA)) / ZAA # Baranov
  }

  # retained catch by region and fleet, summed over populations, ages and sexes
  catch <- array(0, dim = c(n_regions, n_fish_fleets))
  for(r in 1:n_regions) {
    for(f in 1:n_fish_fleets) {
      for(p in 1:n_pop) {

        CAA <- F_seas[r,f] * sim_env$fish_sel[p,r,y,seas,,,f,sim] * sim_env$ret_sel[p,r,y,seas,,,f,sim] * Avail[p,r,,] # retained catch at age
        wt <- if(target_units[f] == 1) sim_env$WAA_fish[p,r,y,seas,,,f,sim] else 1 # biomass, or numbers
        catch[r,f] <- catch[r,f] + sum(CAA * wt)

      } # end p loop
    } # end f loop
  } # end r loop

  # survivors at the end of the season
  if(move_timing == 0 || n_regions == 1) {
    N_end <- N_fished * exp(-ZAA)
  } else {
    N_end <- array(0, dim = c(n_pop, n_regions, n_ages, n_sexes))
    # each season one step unless it is split
    if(is.null(sim_env$move_steps)) {
      seas_steps <- list(seas = seq_len(sim_env$n_seas), len = rep(1, sim_env$n_seas), Mrate = sim_env$Mrate)
    } else {
      seas_steps <- sim_env$move_steps
    }
    step_idx <- which(seas_steps$seas == seas) # the season's steps
    for(p in 1:n_pop) {
      for(a in 1:n_ages) {

        moves <- (sim_env$do_recruits_move == 1 || a > 1) # recruits stay put unless they move from birth
        for(s in 1:n_sexes) {
          tmp_move <- if(moves) sim_env$Movement[p,,,y,seas,a,s,sim] else diag(n_regions)
          if(moves) {
            tmp_rate <- seas_steps$Mrate[p,,,y,step_idx,a,s,sim]
          } else {
            tmp_rate <- array(0, c(n_regions, n_regions, length(step_idx)))
          }
          N_end[p,,a,s] <- advance_seas(N[p,,a,s],
                                        tmp_move,
                                        ZAA[p,,a,s],
                                        tmp_rate,
                                        seasdur,
                                        move_timing,
                                        expm_nsub = expm_nsub,
                                        len = seas_steps$len[step_idx])
        } # end s loop

      } # end a loop
    } # end p loop
  } # end if movement at the end of the season or continuous

  return(list(catch = catch, N_end = N_end, Rec_y = Rec_y))

} # end function


#' Solve one season's F for a set of regions
#'
#' Solves for log F in the cells being solved jointly with
#' \code{solve_log_catch_newton}, since catch in one cell falls as other fleets in
#' the same region fish harder.
#'
#' @param F_seas This season's F so far \code{[n_regions x n_fish_fleets]}. Cells outside
#'   \code{free} are kept fixed.
#' @param free Cells to solve, counted down regions first.
#' @param target_seas Catch target \code{[n_regions x n_fish_fleets]}.
#' @param N,y,seas,sim,sim_env,target_units,spawn_recruits Passed to
#'   \code{\link{om_season_catch}}.
#' @param catch_f_max,catch_tol,catch_max_iter Solver settings, as in
#'   \code{\link{catch_to_F_om}}.
#'
#' @return List with \code{F_seas}, solved in the \code{free} cells, and \code{capped}, the
#'   cells left at \code{catch_f_max} because the target cannot be reached.
#' @keywords internal
solve_om_season_F <- function(F_seas, free, target_seas, N, y, seas, sim, sim_env, target_units, spawn_recruits,
                              catch_f_max, catch_tol, catch_max_iter) {

  n_regions <- sim_env$n_regions

  # log catch in the free cells as a function of their log F, with F everywhere else kept fixed
  log_catch_tape <- RTMB::MakeTape(function(theta) {
    "[<-" <- RTMB::ADoverload("[<-")
    F_trial <- F_seas
    F_trial[free] <- exp(theta)
    log(om_season_catch(N, F_trial, y, seas, sim, sim_env, target_units, spawn_recruits)$catch[free])
  }, rep(log(0.1), length(free)))

  # start every cell at F = 0.1
  newton <- solve_log_catch_newton(log_catch_tape = log_catch_tape,
                                   theta_start = rep(log(0.1), length(free)),
                                   log_target = log(target_seas[free]),
                                   theta_max = log(catch_f_max),
                                   catch_tol = catch_tol,
                                   catch_max_iter = catch_max_iter)
  F_seas[free] <- exp(newton$theta)
  capped <- free[newton$capped_pos]

  if(length(capped) > 0) {
    cell_names <- paste0("region ", (capped - 1) %% n_regions + 1, " fleet ", (capped - 1) %/% n_regions + 1)
    warning(paste0("Catch target in year ", y, ", season ", seas, " is not reachable for ",
                   paste(cell_names, collapse = ", "), " at the F bound catch_f_max = ",
                   catch_f_max, ". F is capped there and the target is undershot."))
  }

  return(list(F_seas = F_seas, capped = capped))

} # end function


#' Convert catch advice to fishing mortality in the operating model
#'
#' Finds the F by region, season and fleet that gives a retained catch in year \code{y}
#' equal to \code{target}, running the operating model one season at a time. Fleets in the
#' same region share total mortality, catch taken in earlier seasons is removed before
#' later seasons are fished, fish move as the operating model moves them, and under
#' \code{rec_lag = 0} this year's recruits come from the spawning biomass the trial F
#' leaves.
#'
#' @param target Retained catch for year \code{y} in \code{target_units} \code{[n_regions x
#'   n_seas x n_fish_fleets]} (required). Zero means no fishing.
#' @param y Year being fished (required). Its numbers at age at the start of the year must
#'   exist, so call after \code{run_annual_cycle(y - 1, ...)}.
#' @param sim Simulation replicate (required).
#' @param sim_env Simulation environment from \code{\link{Setup_sim_env}} (required). Under
#'   cohort growth, year \code{y}'s growth is set up here, from the same numbers the annual
#'   cycle uses.
#' @param target_units Units of \code{target}, one value for all fleets or one per fleet
#'   (default = \code{"biom"}). Options:
#'   \itemize{
#'     \item \code{"abd"} (\code{0}): Numbers
#'     \item \code{"biom"} (\code{1}): Biomass, through \code{WAA_fish}
#'   }
#'   This is separate from each fleet's \code{catch_units}.
#' @param catch_f_max Upper bound on F (default = \code{5}), as in
#'   \code{\link{Do_Population_Projection}}.
#' @param catch_tol Relative catch tolerance (default = \code{1e-6}).
#' @param catch_max_iter Maximum number of iterations per solve (default = \code{100}).
#'
#' @return List with \code{Fmort} \code{[n_regions x n_seas x n_fish_fleets]}, to write
#'   into \code{sim_env$Fmort[, y, , , sim]}, and \code{resid}, the relative catch miss in
#'   each cell.
#'
#' @export catch_to_F_om
#' @family Closed Loop Simulations
catch_to_F_om <- function(target,
                          y,
                          sim,
                          sim_env,
                          target_units = "biom",
                          catch_f_max = 5,
                          catch_tol = 1e-6,
                          catch_max_iter = 100) {

  # get dimensions
  n_pop <- sim_env$n_pop
  n_regions <- sim_env$n_regions
  n_seas <- sim_env$n_seas
  n_ages <- sim_env$n_ages
  n_sexes <- sim_env$n_sexes
  n_fish_fleets <- sim_env$n_fish_fleets
  move_timing <- if(is.null(sim_env$move_timing)) 0 else sim_env$move_timing
  rec_lag <- sim_env$rec_lag
  spawn_seas <- sim_env$spawn_seas

  target <- array(target, dim = c(n_regions, n_seas, n_fish_fleets))
  target_units <- convert_to_numeric(target_units, list(abd = 0, biom = 1)) # same codes as catch_units
  if(length(target_units) == 1) target_units <- rep(target_units, n_fish_fleets) # one setting for every fleet
  Fmort = resid = array(0, dim = c(n_regions, n_seas, n_fish_fleets))

  # cohort growth for year y comes from its start of year numbers, which exist already. the annual
  # cycle forms it again from the same numbers, so forming it early changes nothing
  if(!is.null(sim_env$growth_state) && y >= sim_growth_args(sim_env)$growth_cohort_styr) advance_sim_growth_year(y, sim, sim_env)

  # start of year numbers at age, with this year's recruits already in under rec_lag > 0
  N <- array(sim_env$NAA[,,y,1,,,sim], dim = c(n_pop, n_regions, n_ages, n_sexes))
  Rec_y <- array(sim_env$Rec[,,y,sim], dim = c(n_pop, n_regions)) # replaced at spawn_seas under rec_lag 0

  for(seas in 1:n_seas) {

    # recruits entering this season after their first, as apply_pop_dy adds them
    late_recruit_seas <- if(rec_lag != 0) seas > 1 else seas > spawn_seas # under rec_lag 0 they enter after spawning
    if(late_recruit_seas) {
      for(p in 1:n_pop) {
        for(r in 1:n_regions) {
          for(s in 1:n_sexes) {
            N[p,r,1,s] <- N[p,r,1,s] + Rec_y[p,r] * get_sim_rec_seas_prop(sim_env, y, sim)[p,seas] * sim_env$sexratio[p,r,y,s,sim] *
              get_settle_scale(sim_env$natmort[p,r,y,seas,1,s,sim], sim_env$seasdur[seas], sim_env$rec_settle_frac[p,seas])
          } # end s loop
        } # end r loop
      } # end p loop
    } # end if seasonal recruitment
    spawn_recruits <- rec_lag == 0 && seas == spawn_seas # recruits from this season's own spawning

    # regions solved one at a time, or together when fish move between them while being caught, or when
    # this season's recruits come from every region's spawning biomass
    if(n_regions > 1 && (move_timing == 2 || spawn_recruits)) {
      region_blocks <- list(1:n_regions)
    } else {
      region_blocks <- as.list(1:n_regions)
    }

    # earlier seasons are settled, so only this season's F is solved
    target_seas <- array(target[,seas,], dim = c(n_regions, n_fish_fleets))
    F_seas <- array(0, dim = c(n_regions, n_fish_fleets))
    capped <- c()
    for(block in region_blocks) {

      in_block <- array(FALSE, dim = c(n_regions, n_fish_fleets))
      in_block[block,] <- TRUE
      free <- which(in_block & target_seas > 0) # a zero target is F = 0, not something to solve
      if(length(free) == 0) next

      block_solve <- solve_om_season_F(F_seas = F_seas,
                                       free = free,
                                       target_seas = target_seas,
                                       N = N,
                                       y = y,
                                       seas = seas,
                                       sim = sim,
                                       sim_env = sim_env,
                                       target_units = target_units,
                                       spawn_recruits = spawn_recruits,
                                       catch_f_max = catch_f_max,
                                       catch_tol = catch_tol,
                                       catch_max_iter = catch_max_iter)
      F_seas <- block_solve$F_seas
      capped <- c(capped, block_solve$capped)

    } # end block loop
    Fmort[,seas,] <- F_seas

    # realized catch at the solved F, and the survivors going into next season
    seas_out <- om_season_catch(N, F_seas, y, seas, sim, sim_env, target_units, spawn_recruits)
    if(spawn_recruits) Rec_y <- seas_out$Rec_y # this year's recruitment at the solved F
    resid_seas <- array(0, dim = c(n_regions, n_fish_fleets))
    pos <- target_seas > 0
    resid_seas[pos] <- (seas_out$catch[pos] - target_seas[pos]) / target_seas[pos]
    resid[,seas,] <- resid_seas

    missed <- setdiff(which(pos & abs(resid_seas) > max(catch_tol, 1e-4)), capped)
    if(length(missed) > 0) {
      warning(paste0("Catch target in year ", y, ", season ", seas, " did not converge. Largest relative catch error is ",
                     signif(max(abs(resid_seas[missed])), 3), "."))
    }

    N <- seas_out$N_end
    # state-space numbers at age at the within-year boundary, drawn ahead of time in year 1
    if(seas < n_seas && isTRUE(sim_env$NAA_re > 0)) {
      N <- N * exp(array(sim_env$naa_eta[,,y,seas + 1,,], dim = c(n_pop, n_regions, n_ages, n_sexes)))
    }

  } # end seas loop

  return(list(Fmort = Fmort, resid = resid))

} # end function
