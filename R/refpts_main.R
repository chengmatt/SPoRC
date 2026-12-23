# Stage 3 of 3: post fit
#
# Reference point entry point. Get_Reference_Points picks a solver from the spatial structure and
# the requested quantity, then optim_ref_pts runs it as its own small RTMB problem.

# Reference Point Solver ----------------------------------------------------

#' Optimize a reference point model
#'
#' Builds the RTMB objective for a reference point model, minimizes it with
#' \code{\link[stats]{nlminb}}, and adds the report and \code{sdreport} to the object.
#'
#' @param model_name Reference point model function, such as \code{single_region_SPR},
#'   \code{global_SPR}, \code{global_Fmsy} or \code{local_Fmsy_sglpop}.
#' @param data_list Named list of data passed to \code{model_name} (e.g., selectivity,
#'   natural mortality, weight-at-age, maturity and movement).
#' @param pars_list Named list of starting values for the estimated parameters, such as
#'   \code{log_F_x} or \code{log_Fmsy}.
#'
#' @returns The RTMB object from \code{\link[RTMB]{MakeADFun}}, with three elements added:
#'   \describe{
#'     \item{\code{optim}}{Output from \code{\link[stats]{nlminb}}.}
#'     \item{\code{rep}}{Report evaluated at \code{$env$last.par.best}.}
#'     \item{\code{sd_rep}}{Output from \code{\link[RTMB]{sdreport}}.}
#'   }
#'
#' @keywords internal
optim_ref_pts <- function(model_name, data_list, pars_list) {
  tmp_obj <- RTMB::MakeADFun(cmb(model_name, data_list), parameters = pars_list, random = NULL, silent = TRUE)
  tmp_obj$optim <- stats::nlminb(tmp_obj$par, tmp_obj$fn, tmp_obj$gr, control = list(iter.max = 1e6, eval.max = 1e6, rel.tol = 1e-15))
  tmp_obj$rep <- tmp_obj$report(tmp_obj$env$last.par.best) # get report
  tmp_obj$sd_rep <- sdreport(tmp_obj)
  return(tmp_obj)
} # end function

# Plus Group Equilibrium ----------------------------------------------------

#' Build annual transition matrices for the plus group
#'
#' Builds the annual survival and movement matrices for the penultimate age and the plus
#' group, under unfished and fished conditions, by combining each season in turn. These are
#' used by \code{\link{solve_plus_group}} to solve for the equilibrium plus group. Inputs
#' are for one population.
#'
#' @param M_penult Natural mortality for the penultimate age, as an annual rate
#'   \code{[n_regions x n_seas]}.
#' @param M_plus Natural mortality for the plus group, as an annual rate
#'   \code{[n_regions x n_seas]}.
#' @param F_penult Fishing mortality per season for the penultimate age, summed across
#'   fleets \code{[n_regions x n_seas]}.
#' @param F_plus Fishing mortality per season for the plus group, summed across fleets
#'   \code{[n_regions x n_seas]}.
#' @param Mov_penult Movement matrices for the penultimate age, from region (rows) to region
#'   (columns) \code{[n_regions x n_regions x n_seas]}.
#' @param Mov_plus Movement matrices for the plus group
#'   \code{[n_regions x n_regions x n_seas]}.
#' @param n_regions Number of regions.
#' @param n_seas Number of seasons.
#' @param seasdur Duration of each season as a fraction of the year \code{[n_seas]}.
#' @param Mrate_penult Instantaneous movement rates for the penultimate age
#'   \code{[n_regions x n_regions x n_seas]} (default = \code{NULL}). Required when
#'   \code{move_timing = 2}.
#' @param Mrate_plus Instantaneous movement rates for the plus group
#'   \code{[n_regions x n_regions x n_seas]} (default = \code{NULL}). Required when
#'   \code{move_timing = 2}.
#' @param move_timing Order of movement and mortality within a season
#'   (default = \code{0}): \code{0} movement then mortality, \code{1} mortality then
#'   movement, \code{2} continuous. See \code{\link{build_seas_operator}}.
#' @param expm_nsub Matrix exponential method under \code{move_timing = 2}
#'   (default = \code{0}): \code{0} uses \code{Matrix::expm}, while a value \eqn{n \ge 1}
#'   uses \eqn{n} backward Euler substeps. See \code{\link{mat_exp}}.
#' @param move_steps The steps, with each one's season and share of it (\code{seas}, \code{len}) and its rates for the
#'   two ages (\code{Mrate_penult}, \code{Mrate_plus}, \code{[n_regions x n_regions x n_steps]}) (default =
#'   \code{NULL}, each season one step at \code{Mrate_penult} and \code{Mrate_plus}).
#'
#' @return A list of four \code{[n_regions x n_regions]} matrices: \code{T_penult_unfished},
#'   \code{T_plus_unfished}, \code{T_penult_fished} and \code{T_plus_fished}.
#'
#' @keywords internal
build_plus_group_T <- function(
  M_penult,
  M_plus,
  F_penult,
  F_plus,
  Mov_penult,
  Mov_plus,
  n_regions,
  n_seas,
  seasdur,
  Mrate_penult = NULL,
  Mrate_plus = NULL,
  move_timing = 0,
  expm_nsub = 0,
  move_steps = NULL
) {

  # initialize transition matrices
  T_pu <- T_lu <- T_pf <- T_lf <- diag(n_regions)

  if(is.null(move_steps)) move_steps <- list(seas = seq_len(n_seas), len = rep(1, n_seas), Mrate_penult = Mrate_penult, Mrate_plus = Mrate_plus) # each season one step

  # build_seas_operator returns row convention [from, to]; the plus-group recursion
  # composes column-convention operators (applied as T %*% N), hence the transpose.
  for(seas in seq_len(n_seas)) {
    step_idx <- which(move_steps$seas == seas) # the season's steps (one when it is not split)
    Zu_p <- M_penult[,seas] * seasdur[seas]                      # unfished total mortality
    Zu_l <- M_plus[,seas]   * seasdur[seas]
    Zf_p <- M_penult[,seas] * seasdur[seas] + F_penult[,seas]    # fished total mortality
    Zf_l <- M_plus[,seas]   * seasdur[seas] + F_plus[,seas]
    move_penult <- Mov_penult[,, seas] # movement
    move_plus <- Mov_plus[,,   seas] # movement
    rate_penult <- move_steps$Mrate_penult[,, step_idx] # instantaneous rates of the season's steps
    rate_plus <- move_steps$Mrate_plus[,, step_idx]
    # transition matrices
    T_pu <- t(build_seas_operator(move_penult, Zu_p, rate_penult, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])) %*% T_pu
    T_lu <- t(build_seas_operator(move_plus, Zu_l, rate_plus, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])) %*% T_lu
    T_pf <- t(build_seas_operator(move_penult, Zf_p, rate_penult, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])) %*% T_pf
    T_lf <- t(build_seas_operator(move_plus, Zf_l, rate_plus, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])) %*% T_lf
  } # end seas loop


  return(list(T_penult_unfished = T_pu,
              T_plus_unfished = T_lu,
              T_penult_fished = T_pf,
              T_plus_fished = T_lf))

} # end function


#' Solve for the equilibrium plus group
#'
#' Solves \eqn{(I - T_+) N_+ = T_{n-1} N_{n-1}} for the equilibrium plus group per recruit,
#' under unfished and fished conditions, using the matrices from
#' \code{\link{build_plus_group_T}}.
#'
#' @param Ts List returned by \code{\link{build_plus_group_T}}.
#' @param N_penult_u Unfished numbers per recruit at the penultimate age, at the start of
#'   the year \code{[n_regions]}.
#' @param N_penult_f Fished numbers per recruit at the penultimate age, at the start of
#'   the year \code{[n_regions]}.
#' @param n_regions Number of regions.
#'
#' @return A list with \code{unfished} and \code{fished}, the equilibrium plus group per
#'   recruit \code{[n_regions]}.
#'
#' @keywords internal
solve_plus_group <- function(Ts, N_penult_u, N_penult_f, n_regions) {
  I <- diag(n_regions)
  return(list(
    unfished = solve(I - Ts$T_plus_unfished, Ts$T_penult_unfished %*% N_penult_u),
    fished   = solve(I - Ts$T_plus_fished,   Ts$T_penult_fished   %*% N_penult_f)
  ))
} # end function


# Recruitment Model Guards --------------------------------------------------

#' Stop MSY reference points for a mean recruitment model
#'
#' Stops with an error when an MSY reference point is requested from a model fitted with
#' \code{rec_model = "mean_rec"}, since no stock-recruitment curve was estimated and the
#' result would otherwise be a Beverton-Holt reference point at the default steepness. SPR
#' reference points can be used instead, since they scale spawning biomass per recruit by
#' mean recruitment.
#'
#' @param what Requested reference point, after the deprecated \code{BH_} names are mapped
#'   to their current names.
#' @param rec_model Recruitment model: \code{0} mean recruitment, \code{1} Beverton-Holt,
#'   \code{2} Ricker.
#' @param sr_penalty Stock-recruitment penalty under \code{rec_model = 0} (default =
#'   \code{0}): \code{0} none, \code{1} Beverton-Holt, \code{2} Ricker. Only changes the
#'   error message.
#'
#' @return \code{invisible(NULL)} when the request is valid, otherwise an error.
#'
#' @keywords internal
check_msy_rec_model <- function(what, rec_model, sr_penalty = 0) {

  if(!what %in% c("MSY", "independent_MSY", "global_MSY", "local_MSY")) return(invisible(NULL))
  if(rec_model != 0) return(invisible(NULL))

  # local_MSY has no local SPR counterpart, so send those callers to the two
  # multi-region SPR variants that do exist.
  spr_alt <- switch(what,
                    MSY = "'SPR'",
                    independent_MSY = "'independent_SPR'",
                    global_MSY = "'global_SPR'",
                    local_MSY = "'independent_SPR' or 'global_SPR'")

  msg <- paste0("what = '", what, "' requires a stock-recruit curve, but this model was fitted with ",
                "rec_model = 'mean_rec' (rec_model = 0). MSY is the maximum of equilibrium yield over ",
                "a curve that this fit never estimated, and steepness is mapped off under mean ",
                "recruitment, so these reference points would silently be Beverton-Holt values at the ",
                "default steepness of 0.6. Request SPR reference points instead, with what = ", spr_alt,
                ": they scale spawning biomass per recruit by mean recruitment and are well defined here.")

  # a stock-recruit penalty fits a curve, but it only penalizes the recruitment deviations and does
  # not drive the stock, so yield cannot be maximized over it
  if(sr_penalty > 0) {
    msg <- paste0(msg, " This fit does have a stock-recruit penalty (sr_penalty = ", sr_penalty,
                  "), but that curve is penalized against the recruitment deviations rather than driving ",
                  "the dynamics, so maximizing equilibrium yield over it would assert a stock-recruit ",
                  "relationship this fit did not assume. Its scale and steepness are reported as sr_R0 ",
                  "and h_trans, so a projection over that curve can be requested deliberately by ",
                  "passing them through srr_opt.")
  }

  stop(msg, call. = FALSE)

} # end function

# Entry Point ---------------------------------------------------------------

#' Get fishing and biological reference points
#'
#' Computes fishing and biological reference points from a fitted model or a simulation,
#' for single-region and spatial models, using either SPR or MSY. MSY reference points
#' follow the stock-recruitment curve the model was fitted with (Beverton-Holt or Ricker),
#' and are not available for a model fitted with mean recruitment.
#'
#' @param data Data list from the fitted model or simulation.
#' @param rep Report list from the fitted model or simulation, with \code{Fmort},
#'   \code{fish_sel}, \code{ret_sel}, \code{dmr}, \code{natmort}, \code{Rec},
#'   \code{h_trans}, \code{R0}, \code{rec_region_prop}, \code{rec_seas_prop},
#'   \code{Movement} and \code{stray_rate}.
#' @param SPR_x Target spawning potential ratio, e.g., \code{0.4} (default = \code{NULL}).
#'   Required when \code{what} is \code{"SPR"}, \code{"independent_SPR"} or
#'   \code{"global_SPR"}.
#' @param t_spawn Fraction of the spawning season elapsed before spawning
#'   (default = \code{NULL}, which uses \code{data$t_spawn}, or \code{0} if \code{data} has
#'   none).
#' @param sex_ratio_f Female sex ratio at recruitment \code{[n_pop x n_regions]}
#'   (default = \code{0.5}).
#' @param calc_rec_st_yr First model year (index) of the mean recruitment used to scale the
#'   SPR biomass reference points (default = \code{1}). The mean is taken over
#'   \code{calc_rec_st_yr:(n_years - rec_age)}.
#' @param rec_age Age at recruitment, used as the number of most recent years left out of
#'   the mean recruitment (default = \code{1}).
#' @param calc_rec_yrs Model years (indices, not calendar years) to average recruitment over
#'   (default = \code{NULL}). Overrides \code{calc_rec_st_yr} and \code{rec_age} when
#'   supplied, e.g., to include the terminal year or skip years.
#' @param type Spatial structure (required). Options:
#'   \itemize{
#'     \item \code{"single_region"}: Single-region model, used with \code{what = "SPR"} or
#'       \code{"MSY"}
#'     \item \code{"multi_region"}: Spatial model, used with
#'       \code{what = "independent_SPR"}, \code{"independent_MSY"}, \code{"global_SPR"},
#'       \code{"global_MSY"} or \code{"local_MSY"}
#'   }
#' @param what Reference point method (required). Options:
#'   \itemize{
#'     \item \code{"SPR"}: Single-region \eqn{F_{SPR_x}}
#'     \item \code{"MSY"}: Single-region \eqn{F_{MSY}}
#'     \item \code{"independent_SPR"}: \eqn{F_{SPR_x}} for each region on its own, with no
#'       movement
#'     \item \code{"independent_MSY"}: \eqn{F_{MSY}} for each region on its own, with no
#'       movement
#'     \item \code{"global_SPR"}: One \eqn{F_{SPR_x}} shared across regions, with movement
#'     \item \code{"global_MSY"}: One \eqn{F_{MSY}} shared across regions, with movement
#'       (single population models only)
#'     \item \code{"local_MSY"}: Region-specific \eqn{F_{MSY}} values that jointly maximize
#'       total yield, with movement
#'   }
#'   The names \code{"BH_MSY"}, \code{"independent_BH_MSY"}, \code{"global_BH_MSY"} and
#'   \code{"local_BH_MSY"} are deprecated, but are accepted with a warning.
#' @param n_avg_yrs Number of terminal years that selectivity, natural mortality,
#'   weight-at-age, maturity, stray rates and movement are averaged over
#'   (default = \code{1}).
#' @param local_bh_msy_newton_steps Number of Newton steps used to solve equilibrium
#'   recruitment by origin region under \code{what = "local_MSY"} (default = \code{6}).
#'   Increase this if a convergence warning is given.
#' @param is_discard_fleet Indicator for fleets whose catch is left out of the yield
#'   \code{[n_fish_fleets]} (default = \code{0} for all fleets). A discard fleet
#'   (\code{1}) still adds to fishing mortality. Only used by the MSY methods, and at least
#'   one fleet must be \code{0}.
#'
#' @return A list containing:
#'   \describe{
#'     \item{\code{f_ref_pt}}{Fishing mortality reference point \code{[n_regions]}, the
#'       same value in every region under the global methods.}
#'     \item{\code{b_ref_pt}}{Spawning biomass at the reference point
#'       \code{[n_pop x n_regions]}.}
#'     \item{\code{virgin_b_ref_pt}}{Unfished spawning biomass \code{[n_pop x n_regions]}.}
#'     \item{\code{pop_b_ref_pt}}{Spawning biomass at the reference point for each
#'       population, including strays from the other populations
#'       \code{[n_pop x n_regions]}.}
#'     \item{\code{virgin_pop_b_ref_pt}}{Unfished counterpart of \code{pop_b_ref_pt}.}
#'     \item{\code{mean_rec}}{Mean recruitment over the averaged years
#'       \code{[n_pop x n_regions]}.}
#'     \item{\code{obj}}{Optimized reference point model (see \code{\link{optim_ref_pts}}),
#'       or a list of these by region under the independent methods.}
#'   }
#'   Under the SPR methods, the biomass reference points are spawning biomass per recruit
#'   multiplied by \code{mean_rec}, while under the MSY methods they are multiplied by
#'   equilibrium recruitment (or \code{R0} for the unfished values).
#'
#' @importFrom stats nlminb
#' @import RTMB
#' @export Get_Reference_Points
#' @family Reference Points and Projections
Get_Reference_Points <- function(
  data,
  rep,
  SPR_x = NULL,
  t_spawn = NULL,
  sex_ratio_f = array(0.5, dim = c(data$n_pop, data$n_regions)),
  calc_rec_st_yr = 1,
  rec_age = 1,
  calc_rec_yrs = NULL,
  type,
  what,
  n_avg_yrs = 1,
  local_bh_msy_newton_steps = 6,
  is_discard_fleet = array(0, dim = data$n_fish_fleets)
) {

  # MSY reference point names follow whichever curve the fit used, Beverton-Holt or Ricker.
  # mean recruitment has no curve and is rejected below. the older BH_ names are still accepted
  deprecated_what <- c(
    BH_MSY = "MSY",
    independent_BH_MSY = "independent_MSY",
    global_BH_MSY = "global_MSY",
    local_BH_MSY = "local_MSY"
  )

  if(what %in% names(deprecated_what)) {
    warning("'", what, "' is deprecated and will be removed; use '", deprecated_what[[what]],
            "'. These reference points follow the fitted stock-recruit curve, so the BH_ prefix no longer describes them.", call. = FALSE)
    what <- deprecated_what[[what]]
  }

  if(all(is_discard_fleet == 1)) stop("is_discard_fleet is all 1's! At least one fleet needs to be a retention fleet (0).")

  # spawn timing not given is the model's own, so the reference points and the fitted SSB are on the same basis
  if(is.null(t_spawn)) {
    t_spawn <- 0 # older data lists have no t_spawn
    if(!is.null(data$t_spawn)) t_spawn <- data$t_spawn
  }

  # old reports have no season dim
  rep$natmort <- expand_natmort_seasons(rep$natmort, data$n_seas)

  # Dimensions
  n_years <- length(data$years) # number of years
  n_ages <- length(data$ages) # number of ages
  n_pop <- data$n_pop # number of populations
  n_seas <- data$n_seas # number of seasons
  n_regions <- data$n_regions # number of regions

  f_ref_pt <- vector()
  virgin_pop_b_ref_pt <- pop_b_ref_pt <- virgin_b_ref_pt <- b_ref_pt <- array(0, dim = c(n_pop, n_regions))

  # determine years to average over demographics
  n_yrs <- length(data$years)
  avg_yrs <- (n_yrs - n_avg_yrs + 1):n_yrs

  # determine years to average over recruitment, calc_rec_st_yr:(n_years - rec_age) unless given outright
  if(is.null(calc_rec_yrs)) calc_rec_yrs <- calc_rec_st_yr:(n_years - rec_age)
  if(length(calc_rec_yrs) == 0 || any(!calc_rec_yrs %in% 1:n_years)) {
    stop("Recruitment years (calc_rec_yrs, or calc_rec_st_yr:(n_years - rec_age)) must be model years between 1 and ", n_years,
         ", not calendar years. Use calc_rec_yrs = 1:", n_years, " to average over every year.")
  }

  # mean recruitment, which the SPR methods multiply spawning biomass per recruit by
  mean_rec <- array(apply(rep$Rec[,,calc_rec_yrs,drop = FALSE], c(1,2), mean), dim = c(n_pop, n_regions)) # [n_pop, n_regions]

  # precompute number of populations per natal region (used throughout for mass-balance stray scaling)
  n_pop_in_region <- rep(0, n_regions)
  for(p in 1:n_pop) {
    n_pop_in_region[data$natal_region[p]] <- n_pop_in_region[data$natal_region[p]] + 1
  } # end p loop

  # a population's spawning biomass, its own plus every other population's strays, each stray share
  # split among the populations of its natal region. SB_by_pop * rec_by_pop is spawning biomass by population
  add_strays <- function(p2, SB_by_pop, rec_by_pop, stray_rate) {
    natal_count <- n_pop_in_region[data$natal_region[p2]] # populations sharing p2's natal region
    total <- SB_by_pop[p2] * rec_by_pop[p2] # its own
    for(p in 1:n_pop) {
      if(p != p2) total <- total + stray_rate[p] / natal_count * SB_by_pop[p] * rec_by_pop[p]
    } # end p loop
    return(total)
  }

  # weight at age comes from the growth module when the model derived it, from the data otherwise.
  # under waa_model = "wt_len" data$WAA is a zero placeholder and would give zero spawning biomass
  WAA_use <- if(is.null(rep$WAA)) data$WAA else rep$WAA

  # movement / mortality sequencing; absent for input lists built before this option existed
  move_timing <- if(is.null(data$move_timing)) 0 else data$move_timing
  expm_nsub <- if(is.null(data$move_expm_nsub)) 0 else data$move_expm_nsub
  if(move_timing == 2 && is.null(rep$Mrate)) {
    stop("move_timing == 2 (continuous movement) requires the CTMC generator, but rep$Mrate is NULL. ",
         "Continuous movement reference points need move_type == 1 with use_fixed_movement == 0.")
  }

  # Average the generator on the rate scale when movement is continuous. Average Mrate matrix instead of the movement fracs.
  avg_Mrate <- function(pop_idx, out_dim) {
    if(move_timing != 2) return(array(0, dim = out_dim))
    return(array(apply(rep$Mrate[pop_idx,,,avg_yrs,,,1,drop = FALSE], c(1,2,3,5,6), mean), dim = out_dim))
  }

  # with seasons split into steps (move_steps in Setup_Mod_Movement), each step's rates averaged the same way
  has_steps <- move_timing == 2 && !is.null(rep$Mrate_step) && !is.null(data$move_step_dat)
  n_steps <- if(has_steps) nrow(data$move_step_dat) else 0

  if(type == "single_region") {

    if(n_regions > 1) stop("Single region reference points specified, but n_regions > 1!")

    data_list <- list() # set up data list

    # reference points are only correct under the curve the model was fitted with; the two agree at
    # (S0, R0) and nowhere else. absent on older data lists, so default to Beverton-Holt
    data_list$rec_model <- if(is.null(data$rec_model)) 1 else data$rec_model

    # Seasonal stuff
    data_list$t_spawn <- t_spawn # specified mortality time up until spawning
    data_list$n_seas <- data$n_seas # number of seasons
    data_list$seasdur <- data$seasdur # seasonal duration
    data_list$spawn_seas <- data$spawn_seas # spawning season

    # Dimensions
    data_list$n_pop <- n_pop
    data_list$n_ages <- n_ages

    if(!what %in% c("SPR", "MSY")) stop("what is not correctly specified! Should be SPR, MSY for type = single_region")
    check_msy_rec_model(what, data_list$rec_model, if(is.null(data$sr_penalty)) 0 else data$sr_penalty)

    # setup shared data lists
    # fishing mortality fraction
    data_list$F_fract_flt <- array(rep$Fmort[1,n_years,,] / sum(rep$Fmort[1,n_years,,]), dim = c(data$n_seas, data$n_fish_fleets))
    data_list$dmr <- array(rep$dmr[1,n_years,,], dim = c(data$n_seas, data$n_fish_fleets)) # discard mortality rate (fraction)
    fish_sel_avg <- apply(rep$fish_sel[, 1, avg_yrs, , , 1, , drop = FALSE], c(1, 4, 5, 7), mean)
    data_list$fish_sel <- array(fish_sel_avg, dim = c(n_pop, n_seas, n_ages, data$n_fish_fleets)) # get female selectivity for all fleets
    ret_sel_avg <- apply(rep$ret_sel[, 1, avg_yrs, , , 1, , drop = FALSE], c(1, 4, 5, 7), mean)
    data_list$ret_sel <- array(ret_sel_avg, dim = c(n_pop, n_seas, n_ages, data$n_fish_fleets)) # get female retention selectivity for all fleets
    natmort_avg <- apply(rep$natmort[,1,avg_yrs,,,1,drop = FALSE], c(1,4,5), mean)
    data_list$natmort <- array(natmort_avg, dim = c(n_pop, n_seas, n_ages)) # get female natural mortality
    WAA_avg <- apply(WAA_use[,1,avg_yrs,,,1,drop = FALSE], c(1,4,5), mean)
    data_list$WAA <- array(WAA_avg, dim = c(n_pop, data$n_seas, n_ages)) # weight at age for females
    MatAA_avg <- apply(data$MatAA[,1,avg_yrs,,,1,drop = FALSE], c(1,4,5), mean)
    data_list$MatAA <- array(MatAA_avg, dim = c(n_pop, data$n_seas, n_ages)) # maturity at age for females

    # Other recruitment stuff
    data_list$sex_ratio_f <- sex_ratio_f # recruitment sex ratio
    data_list$stray_rate <- array(apply(rep$stray_rate[,avg_yrs, drop = FALSE], 1, mean), dim = n_pop) # stray rate
    data_list$rec_seas_prop <- array(rep$rec_seas_prop[,], dim = c(n_pop, data$n_seas)) # recruitment seasonal proportion
    data_list$natal_region <- data$natal_region
    data_list$n_pop_in_region <- n_pop_in_region

    if(what == 'SPR') {

      data_list$SPR_x <- SPR_x # SPR fraction
      par_list <- list() # set up parameter list
      par_list$log_F_x <- log(0.1) # F_x starting value

      # Make adfun object
      tmp_obj <- optim_ref_pts(single_region_SPR, data_list, par_list)

      # Output reference points
      f_ref_pt[1] <- tmp_obj$rep$F_x

      # Compute population specific reference points, by using stray rates
      for(p2 in 1:n_pop) {
        pop_b_ref_pt[p2,1] <- add_strays(p2, tmp_obj$rep$SB, mean_rec[,1], data_list$stray_rate)
        virgin_pop_b_ref_pt[p2,1] <- add_strays(p2, tmp_obj$rep$SB0, mean_rec[,1], data_list$stray_rate)
      } # end p2 loop

      # Compute global reference points (sum across populations)
      b_ref_pt[,1] <- tmp_obj$rep$SB * mean_rec[,1]
      virgin_b_ref_pt[,1] <- tmp_obj$rep$SB0 * mean_rec[,1]

    } # end SPR reference points

    if(what == 'MSY') {

      # extract out beverton-holt parameters
      data_list$h <- array(rep$h_trans[,1], dim = n_pop) # steepness
      data_list$R0 <- array(rep$R0, dim = n_pop) # unfished recruitment
      data_list$is_discard_fleet <- is_discard_fleet # discarding

      par_list <- list() # set up parameter list
      par_list$log_Fmsy <- log(0.1) # Fmsy starting value

      # make adfun etc
      tmp_obj <- optim_ref_pts(single_region_Fmsy, data_list, par_list)

      # Output reference points
      f_ref_pt[1] <- tmp_obj$rep$Fmsy

      # Accumulate biomass reference points
      for(p2 in 1:n_pop) {
        pop_b_ref_pt[p2,1] <- add_strays(p2, tmp_obj$rep$SB, tmp_obj$rep$Req, data_list$stray_rate)
        virgin_pop_b_ref_pt[p2,1] <- add_strays(p2, tmp_obj$rep$SB0, data_list$R0, data_list$stray_rate) # data_list$R0 is rep$R0
      } # end p2 loop

      b_ref_pt[,1] <- tmp_obj$rep$SB * tmp_obj$rep$Req
      virgin_b_ref_pt[,1] <- tmp_obj$rep$SB0 * data_list$R0

    }
  }

  if(type == 'multi_region') {

    if(!what %in% c("independent_SPR", "independent_MSY", "global_SPR", "global_MSY", "local_MSY")) {
      stop("what is not correctly specified! Should be independent_SPR, independent_MSY, global_SPR, global_MSY, local_MSY for type = multi_region")
    }

    data_list <- list() # set up data list
    # reference points are only correct under the curve the model was fitted with; the two agree at
    # (S0, R0) and nowhere else. absent on older data lists, so default to Beverton-Holt
    data_list$rec_model <- if(is.null(data$rec_model)) 1 else data$rec_model
    check_msy_rec_model(what, data_list$rec_model, if(is.null(data$sr_penalty)) 0 else data$sr_penalty)

    # Seasonal stuff
    data_list$t_spawn <- t_spawn # specified mortality time up until spawning
    data_list$n_seas <- data$n_seas # number of seasons
    data_list$seasdur <- data$seasdur # seasonal duration
    data_list$spawn_seas <- data$spawn_seas # spawning season

    # Dimensions
    data_list$n_pop <- n_pop
    data_list$n_ages <- n_ages
    data_list$n_regions <- n_regions

    if(what %in% c("independent_SPR", 'independent_MSY')) {

      tmp_obj <- list() # save optimized object as a list

      for(r in 1:data$n_regions) {

        # create shared data lists
        # fleet F fraction to derive population level selectivity
        data_list$F_fract_flt <- array(rep$Fmort[r,n_years,,] / sum(rep$Fmort[r,n_years,,]), dim = c(data$n_seas, data$n_fish_fleets))
        data_list$dmr <- array(rep$dmr[r,n_years,,], dim = c(data$n_seas, data$n_fish_fleets)) # get dmr
        fish_sel_avg <- apply(rep$fish_sel[, r, avg_yrs, , , 1, , drop = FALSE], c(1, 4, 5, 7), mean)
        data_list$fish_sel <- array(fish_sel_avg, dim = c(n_pop, n_seas, n_ages, data$n_fish_fleets)) # get female total selectivity for all fleets
        ret_sel_avg <- apply(rep$ret_sel[, r, avg_yrs, , , 1, , drop = FALSE], c(1, 4, 5, 7), mean)
        data_list$ret_sel <- array(ret_sel_avg, dim = c(n_pop, n_seas, n_ages, data$n_fish_fleets)) # get female retained selectivity for all fleets
        natmort_avg <- apply(rep$natmort[,r,avg_yrs,,,1,drop = FALSE], c(1,4,5), mean)
        data_list$natmort <- array(natmort_avg, dim = c(n_pop, n_seas, n_ages)) # get female natural mortality
        WAA_avg <- apply(WAA_use[,r,avg_yrs,,,1,drop = FALSE], c(1,4,5), mean)
        data_list$WAA <- array(WAA_avg, dim = c(n_pop, data$n_seas, n_ages)) # weight at age for females
        MatAA_avg <- apply(data$MatAA[,r,avg_yrs,,,1,drop = FALSE], c(1,4,5), mean)
        data_list$MatAA <- array(MatAA_avg, dim = c(n_pop, data$n_seas, n_ages)) # maturity at age for females
        data_list$sex_ratio_f <- array(sex_ratio_f[,r], dim = n_pop) # recruitment sex ratio
        data_list$stray_rate <- array(apply(rep$stray_rate[,avg_yrs, drop = FALSE], 1, mean), dim = n_pop) # stray rate
        data_list$rec_seas_prop <- array(rep$rec_seas_prop, dim = c(n_pop, data$n_seas)) # recruitment seasonal proportion
        data_list$natal_region <- data$natal_region
        data_list$n_pop_in_region <- n_pop_in_region

        if(what == 'independent_SPR') {

          data_list$SPR_x <- SPR_x # SPR fraction

          par_list <- list() # set up parameter list
          par_list$log_F_x <- log(0.1) # F_x starting value

          # Make adfun object
          tmp_obj[[r]] <- optim_ref_pts(single_region_SPR, data_list, par_list)

          # Output reference points
          f_ref_pt[r] <- tmp_obj[[r]]$rep$F_x

          # Compute population specific reference points, by using stray rates
          if(n_pop > 1) {
            for(p2 in 1:n_pop) {
              pop_b_ref_pt[p2,r] <- add_strays(p2, tmp_obj[[r]]$rep$SB, mean_rec[,r], data_list$stray_rate)
              virgin_pop_b_ref_pt[p2,r] <- add_strays(p2, tmp_obj[[r]]$rep$SB0, mean_rec[,r], data_list$stray_rate)
            } # end p2 loop
          }

          # Compute global reference points (sum across populations)
          b_ref_pt[,r] <- tmp_obj[[r]]$rep$SB * mean_rec[,r]
          virgin_b_ref_pt[,r] <- tmp_obj[[r]]$rep$SB0 * mean_rec[,r]

        } # independent SPR

        if(what == 'independent_MSY') {

          # Beverton Holt parameters
          data_list$h <- array(rep$h_trans[,r], dim = n_pop) # steepness
          data_list$R0 <- array(rep$R0 * rep$rec_region_prop[,r], dim = n_pop) # unfished recruitment by region
          data_list$is_discard_fleet <- is_discard_fleet # discarding

          par_list <- list() # set up parameter list
          par_list$log_Fmsy <- log(0.1) # Fmsy starting value

          # optimize model
          tmp_obj[[r]] <- optim_ref_pts(single_region_Fmsy, data_list, par_list)
          f_ref_pt[r] <- tmp_obj[[r]]$rep$Fmsy

          # get and accumulate biomass reference points
          if(n_pop > 1) {
            for(p2 in 1:n_pop) {
              pop_b_ref_pt[p2,r] <- add_strays(p2, tmp_obj[[r]]$rep$SB, tmp_obj[[r]]$rep$Req, data_list$stray_rate)
              # unfished recruitment in this region
              virgin_pop_b_ref_pt[p2,r] <- add_strays(p2, tmp_obj[[r]]$rep$SB0, data_list$R0, data_list$stray_rate)
            } # end p2 loop
          }

          b_ref_pt[,r] <-  tmp_obj[[r]]$rep$SB * tmp_obj[[r]]$rep$Req
          virgin_b_ref_pt[,r] <-  tmp_obj[[r]]$rep$SB0 * data_list$R0

        } # independent BH MSY

      } # end r loop

      # sum up biomass reference points to pop-specific quantities
      if(n_pop == 1) {
        pop_b_ref_pt[1,1] = sum(b_ref_pt)
        virgin_pop_b_ref_pt[1,1] = sum(virgin_b_ref_pt)
      }

    } # end independent methods

    # each fleet's share of its region's terminal year F, for the global and local methods
    if(what %in% c("global_SPR", "global_MSY", "local_MSY")) {
      fratio <- array(0, dim = c(n_regions, data$n_seas, data$n_fish_fleets))
      terminal_F <- array(rep$Fmort[,n_years,,], dim = dim(fratio))
      for(r in 1:n_regions) {
        for(seas in 1:data$n_seas) {
          for(f in 1:data$n_fish_fleets) {
            fratio[r,seas,f] <- terminal_F[r,seas,f] / sum(terminal_F[r,,])
          } # end f loop
        } # end seas loop
      } # end r loop
    }

    # Global SPR
    if(what == 'global_SPR') {

      # create data lists
      data_list$F_fract_flt <- fratio # fleet shares of terminal F
      data_list$dmr <- array(rep$dmr[,n_years,,], dim = c(data$n_regions, data$n_seas, data$n_fish_fleets)) # get dmr
      fish_sel_avg <- apply(rep$fish_sel[, , avg_yrs, , , 1, , drop = FALSE], c(1, 2, 4, 5, 7), mean)
      # female total selectivity for all fleets
      data_list$fish_sel <- array(fish_sel_avg, dim = c(n_pop, n_regions, n_seas, n_ages, data$n_fish_fleets))
      ret_sel_avg <- apply(rep$ret_sel[, , avg_yrs, , , 1, , drop = FALSE], c(1, 2, 4, 5, 7), mean)
      # female retained selectivity for all fleets
      data_list$ret_sel <- array(ret_sel_avg, dim = c(n_pop, n_regions, n_seas, n_ages, data$n_fish_fleets))
      natmort_avg <- apply(rep$natmort[,,avg_yrs,,,1,drop = FALSE], c(1,2,4,5), mean)
      data_list$natmort <- array(natmort_avg, dim = c(n_pop, n_regions, n_seas, n_ages)) # get female natural mortality
      WAA_avg <- apply(WAA_use[,,avg_yrs,,,1,drop = FALSE], c(1, 2, 4, 5), mean)
      data_list$WAA <- array(WAA_avg, dim = c(n_pop, n_regions, data$n_seas, n_ages)) # weight at age for females
      MatAA_avg <- apply(data$MatAA[,,avg_yrs,,,1,drop = FALSE], c(1, 2, 4, 5), mean)
      data_list$MatAA <- array(MatAA_avg, dim = c(n_pop, n_regions, data$n_seas, n_ages)) # maturity at age for females
      Movement_avg <- apply(rep$Movement[,,,avg_yrs,,,1,drop = FALSE], c(1,2,3,5,6), mean)
      data_list$Movement <- array(Movement_avg, dim = c(n_pop, n_regions, n_regions, n_seas, n_ages)) # Movement
      data_list$move_timing <- move_timing
      data_list$expm_nsub <- expm_nsub
      data_list$seasdur <- data$seasdur
      data_list$Mrate <- avg_Mrate(seq_len(n_pop), c(n_pop, n_regions, n_regions, n_seas, n_ages)) # instantaneous rates
      if(has_steps) data_list$move_steps <- list(seas = data$move_step_dat$seas, len = data$move_step_dat$len, # each step's rates, when seasons are split
                                                 Mrate = array(apply(rep$Mrate_step[,,,avg_yrs,,,1,drop = FALSE], c(1,2,3,5,6), mean), dim = c(n_pop, n_regions, n_regions, n_steps, n_ages)))

      # Recruitment options
      data_list$do_recruits_move <- data$do_recruits_move # whether recruits move
      data_list$sex_ratio_f <- sex_ratio_f # recruitment sex ratio
      data_list$rec_seas_prop <- array(rep$rec_seas_prop[,], dim = c(n_pop, data$n_seas)) # recruitment seasonal proportion
      data_list$stray_rate <- array(apply(rep$stray_rate[,avg_yrs, drop = FALSE], 1, mean), dim = n_pop) # stray rate
      sgl_seas_spawning_movement_avg <- apply(rep$sgl_seas_spawning_movement[,,,avg_yrs,,1,drop = FALSE], c(1,2,3,5), mean)
      data_list$sgl_seas_spawning_movement <- array(sgl_seas_spawning_movement_avg, dim = c(n_pop, n_regions, n_regions, n_ages)) # Movement
      data_list$use_spawning_movement <- data$use_spawning_movement # whether that movement applies
      data_list$natal_region <- data$natal_region
      data_list$n_pop_in_region <- n_pop_in_region

      data_list$SPR_x <- SPR_x # SPR fraction
      total_mean_rec <- apply(mean_rec, 1, sum) # [n_pop] - total recruitment across regions
      data_list$rec_region_prop <- mean_rec / total_mean_rec # recruitment proportions

      par_list <- list() # set up parameter list
      par_list$log_F_x <- log(0.1) # F_x starting value

      # make adfn object
      tmp_obj <- optim_ref_pts(global_SPR, data_list, par_list)

      # output reference points
      f_ref_pt <- rep(tmp_obj$rep$F_x, n_regions)

      # Region-specific physical SSB
      for(r in 1:n_regions) {
        b_ref_pt[,r]        <- tmp_obj$rep$SB[,r]  * total_mean_rec
        virgin_b_ref_pt[,r] <- tmp_obj$rep$SB0[,r] * total_mean_rec
      } # end r loop

      # Population-specific effective SSB at natal region
      if(n_pop > 1) {
        for(p2 in 1:n_pop) {
          r_natal <- data$natal_region[p2]
          pop_b_ref_pt[p2, r_natal] <- add_strays(p2, tmp_obj$rep$SB[, r_natal], total_mean_rec, data_list$stray_rate)
          virgin_pop_b_ref_pt[p2, r_natal] <- add_strays(p2, tmp_obj$rep$SB0[, r_natal], total_mean_rec, data_list$stray_rate)
        } # end p2 loop
      } else {
        pop_b_ref_pt[1,1] = sum(b_ref_pt)
        virgin_pop_b_ref_pt[1,1] = sum(virgin_b_ref_pt)
      }

    } # end global SPR

    # Global BH MSY
    if(what == 'global_MSY') {

      # Error out if invalid recruitment density dependent option
      if(n_pop > 1) {
        stop("Invalid reference point option! When n_pop > 1 reference points must either be independent_SPR, independent_MSY, global_SPR, or local_MSY.")
      }

      # create a data list
      data_list$F_fract_flt <- fratio # fleet shares of terminal F
      data_list$dmr <- array(rep$dmr[,n_years,,], dim = c(data$n_regions, data$n_seas, data$n_fish_fleets)) # get dmr
      fish_sel_avg <- apply(rep$fish_sel[, , avg_yrs, , , 1, , drop = FALSE], c(1, 2, 4, 5, 7), mean)
      # female total selectivity for all fleets
      data_list$fish_sel <- array(fish_sel_avg, dim = c(n_pop, n_regions, n_seas, n_ages, data$n_fish_fleets))
      ret_sel_avg <- apply(rep$ret_sel[, , avg_yrs, , , 1, , drop = FALSE], c(1, 2, 4, 5, 7), mean)
      # female retained selectivity for all fleets
      data_list$ret_sel <- array(ret_sel_avg, dim = c(n_pop, n_regions, n_seas, n_ages, data$n_fish_fleets))
      natmort_avg <- apply(rep$natmort[1,,avg_yrs,,,1,drop = FALSE], c(2,4,5), mean)
      data_list$natmort <- array(natmort_avg, dim = c(n_regions, n_seas, n_ages)) # get female natural mortality
      WAA_avg <- apply(WAA_use[,,avg_yrs,,,1,drop = FALSE], c(2, 4, 5), mean)
      data_list$WAA <- array(WAA_avg, dim = c(n_regions, data$n_seas, n_ages)) # weight at age for females
      MatAA_avg <- apply(data$MatAA[,,avg_yrs,,,1,drop = FALSE], c(2, 4, 5), mean)
      data_list$MatAA <- array(MatAA_avg, dim = c(n_regions, data$n_seas, n_ages)) # maturity at age for females
      Movement_avg <- apply(rep$Movement[1,,,avg_yrs,,,1,drop = FALSE], c(1,2,3,5,6), mean)
      data_list$Movement <- array(Movement_avg, dim = c(n_regions, n_regions, n_seas, n_ages)) # Movement
      data_list$move_timing <- move_timing
      data_list$expm_nsub <- expm_nsub
      data_list$seasdur <- data$seasdur
      data_list$Mrate <- avg_Mrate(1, c(n_regions, n_regions, n_seas, n_ages)) # instantaneous rates
      if(has_steps) data_list$move_steps <- list(seas = data$move_step_dat$seas, len = data$move_step_dat$len, # each step's rates, when seasons are split
                                                 Mrate = array(apply(rep$Mrate_step[1,,,avg_yrs,,,1,drop = FALSE], c(1,2,3,5,6), mean), dim = c(n_regions, n_regions, n_steps, n_ages)))
      data_list$is_discard_fleet <- is_discard_fleet

      # Recruitment options
      data_list$do_recruits_move <- data$do_recruits_move # whether recruits move
      data_list$rec_region_prop <- rep$rec_region_prop[1,] # recruitment proportions
      data_list$sex_ratio_f <- sex_ratio_f # recruitment sex ratio to use
      data_list$rec_seas_prop <- rep$rec_seas_prop[1,] # seasonal recruitment
      data_list$h <- mean(rep$h_trans[1,]) # steepness
      data_list$R0 <- rep$R0[1]  # unfished recruitment

      par_list <- list() # set up parameter list
      par_list$log_Fmsy <- log(0.1) # Fmsy starting value

      # make adfn object
      tmp_obj <- optim_ref_pts(global_Fmsy, data_list, par_list)

      # Output reference points
      f_ref_pt <- rep(tmp_obj$rep$Fmsy, n_regions)
      b_ref_pt[1,] <- apply(tmp_obj$rep$SB_age[2,,,drop = FALSE], 2, sum) * tmp_obj$rep$Req
      pop_b_ref_pt[1,1] <- sum(b_ref_pt)
      virgin_b_ref_pt[1,] <- apply(tmp_obj$rep$SB_age[1,,,drop = FALSE], 2, sum) * data_list$R0
      virgin_pop_b_ref_pt[1,1]  <- sum(virgin_b_ref_pt)

    } # end global BH MSY

    if(what == 'local_MSY') {

      # create data list
      data_list$F_fract_flt <- fratio # fleet shares of terminal F
      data_list$dmr <- array(rep$dmr[,n_years,,], dim = c(data$n_regions, data$n_seas, data$n_fish_fleets)) # get dmr
      fish_sel_avg <- apply(rep$fish_sel[, , avg_yrs, , , 1, , drop = FALSE], c(1, 2, 4, 5, 7), mean)
      # female total selectivity for all fleets
      data_list$fish_sel <- array(fish_sel_avg, dim = c(n_pop, n_regions, n_seas, n_ages, data$n_fish_fleets))
      ret_sel_avg <- apply(rep$ret_sel[, , avg_yrs, , , 1, , drop = FALSE], c(1, 2, 4, 5, 7), mean)
      # female retained selectivity for all fleets
      data_list$ret_sel <- array(ret_sel_avg, dim = c(n_pop, n_regions, n_seas, n_ages, data$n_fish_fleets))
      natmort_avg <- apply(rep$natmort[,,avg_yrs,,,1,drop = FALSE], c(1,2,4,5), mean)
      data_list$natmort <- array(natmort_avg, dim = c(if(n_pop > 1) n_pop else NULL, n_regions, n_seas, n_ages)) # get female natural mortality
      WAA_avg <- apply(WAA_use[,,avg_yrs,,,1,drop = FALSE], c(1, 2, 4, 5), mean)
      data_list$WAA <- array(WAA_avg, dim = c(if(n_pop > 1) n_pop else NULL, n_regions, data$n_seas, n_ages)) # weight at age for females
      MatAA_avg <- apply(data$MatAA[,,avg_yrs,,,1,drop = FALSE], c(1, 2, 4, 5), mean)
      data_list$MatAA <- array(MatAA_avg, dim = c(if(n_pop > 1) n_pop else NULL, n_regions, data$n_seas, n_ages)) # maturity at age for females
      Movement_avg <- apply(rep$Movement[,,,avg_yrs,,,1,drop = FALSE], c(1,2,3,5,6), mean)
      data_list$Movement <- array(Movement_avg, dim = c(if(n_pop > 1) n_pop else NULL, n_regions, n_regions, n_seas, n_ages)) # Movement
      data_list$move_timing <- move_timing
      data_list$expm_nsub <- expm_nsub
      data_list$seasdur <- data$seasdur
      data_list$Mrate <- avg_Mrate(seq_len(n_pop), c(if(n_pop > 1) n_pop else NULL, n_regions, n_regions, n_seas, n_ages)) # instantaneous rates
      if(has_steps) data_list$move_steps <- list(seas = data$move_step_dat$seas, len = data$move_step_dat$len, # each step's rates, when seasons are split
                                                 Mrate = array(apply(rep$Mrate_step[,,,avg_yrs,,,1,drop = FALSE], c(1,2,3,5,6), mean), dim = c(if(n_pop > 1) n_pop else NULL, n_regions, n_regions, n_steps, n_ages)))
      data_list$is_discard_fleet <- is_discard_fleet

      # Recruitment options
      data_list$do_recruits_move <- data$do_recruits_move # whether recruits move
      data_list$rec_region_prop <- array(rep$rec_region_prop, dim = c(if(n_pop > 1) n_pop else NULL, n_regions)) # recruitment proportions
      data_list$sex_ratio_f <- array(sex_ratio_f, dim = c(if(n_pop > 1) n_pop else NULL, n_regions)) # recruitment sex ratio to use
      data_list$rec_seas_prop <- array(rep$rec_seas_prop, dim = c(if(n_pop > 1) n_pop else NULL, data$n_seas)) # seasonal recruitment
      data_list$h <- array(rep$h_trans, dim = c(if(n_pop > 1) n_pop else NULL, n_regions)) # steepness
      data_list$R0 <- rep$R0  # unfished recruitment
      data_list$stray_rate <- array(apply(rep$stray_rate[,avg_yrs, drop = FALSE], 1, mean), dim = data$n_pop) # stray rate
      data_list$newton_steps <- local_bh_msy_newton_steps # number of newton steps to take
      data_list$natal_region <- data$natal_region
      data_list$n_pop_in_region <- n_pop_in_region
      sgl_seas_spawning_movement_avg <- apply(rep$sgl_seas_spawning_movement[,,,avg_yrs,,1,drop = FALSE], c(1,2,3,5), mean)
      data_list$sgl_seas_spawning_movement <- array(sgl_seas_spawning_movement_avg, dim = c(n_pop, n_regions, n_regions, n_ages)) # Movement
      data_list$use_spawning_movement <- data$use_spawning_movement # whether that movement applies

      par_list <- list() # set up parameter list
      par_list$log_Fmsy <- rep(log(0.1), n_regions) # Fmsy starting value

      # Make adfun object
      tmp_obj <- optim_ref_pts(if(n_pop == 1) local_Fmsy_sglpop else local_Fmsy_multipop, data_list, par_list)

      # Output reference points
      f_ref_pt <- tmp_obj$rep$Fmsy

      # multi-population reference points
      if(n_pop > 1) {
        for(r in 1:n_regions) {
          b_ref_pt[,r]        <- tmp_obj$rep$SB[,r]  * tmp_obj$rep$Req_o
          virgin_b_ref_pt[,r] <- tmp_obj$rep$SB0[,r] * data_list$R0
        } # end r loop

        # accumulate stray rates (divided by n_pop_in_region for mass balance)
        for(p2 in 1:n_pop) {
          r_natal <- data$natal_region[p2]
          pop_b_ref_pt[p2, r_natal] <- add_strays(p2, tmp_obj$rep$SB[, r_natal], tmp_obj$rep$Req_o, data_list$stray_rate)
          virgin_pop_b_ref_pt[p2, r_natal] <- add_strays(p2, tmp_obj$rep$SB0[, r_natal], data_list$R0, data_list$stray_rate)
        } # end p2 loop
      } else { # single population reference points
        for(r in 1:n_regions) {
          b_ref_pt[1, r]        <- sum(tmp_obj$rep$SB_fished_mat[, r]   * tmp_obj$rep$Req_o)
          virgin_b_ref_pt[1, r] <- sum(tmp_obj$rep$SB_unfished_mat[, r] * data_list$R0 * data_list$rec_region_prop)
        } # end r loop
        pop_b_ref_pt[1, 1]        <- sum(b_ref_pt)
        virgin_pop_b_ref_pt[1, 1] <- sum(virgin_b_ref_pt)
      }
      # see if Newton Raphson calcs for equil rec converged
      if(sum(tmp_obj$rep$iter_vec) > 1e-10) {
        warning("Calculations for equilibrium recruits from origin regions might not have converged! Try increasing local_bh_msy_newton_steps or be wary of these values!")
      }
      if(sum(tmp_obj$rep$Fmsy) == sum(exp(par_list$log_Fmsy))) {
        warning("It is unlikely this converged. Starting values of log Fmsy have not changed (specified at log (0.1).")
      }

    }

  } # end multi region

  return(list(f_ref_pt = f_ref_pt,
              b_ref_pt = b_ref_pt,
              virgin_b_ref_pt = virgin_b_ref_pt,
              pop_b_ref_pt = pop_b_ref_pt,
              virgin_pop_b_ref_pt = virgin_pop_b_ref_pt,
              mean_rec = mean_rec,
              obj = tmp_obj))

} # end function
