# Stage 3 of 3: post fit
#
# Reference point entry point. Get_Reference_Points picks a solver from the spatial structure and
# the requested quantity, then optim_ref_pts runs it as its own small RTMB problem.

# Reference Point Solver ----------------------------------------------------

# largest F a search returns, by which every fish is caught
max_ref_F <- 100

#' Search for the log F of a reference point
#'
#' Yield is flat once a stock is fished out, and a search that starts there stays there. With
#' several populations it can also peak again, lower, where one of them is fished out. The
#' search therefore starts from the best of a few values of F, from 0.2 to 20 times the one
#' given, for all regions together and then for one region at a time. Where
#' \code{max_ref_F} does as well as the F found, because yield never falls with F or the SPR
#' target is never reached, the F has no end and is set to \code{max_ref_F} with a warning.
#'
#' @param objective Function of log F to minimize.
#' @param log_F_start Log F given, one per region under the local method.
#' @param gradient Gradient of \code{objective} (default = \code{NULL}, by differences).
#'
#' @return Output from \code{\link[stats]{nlminb}}.
#'
#' @keywords internal
#' @noRd
search_log_F <- function(objective, log_F_start, gradient = NULL) {

  best <- log_F_start
  lowest <- Inf
  for(r in 0:length(log_F_start)) { # zero is every region
    for(times in c(1, 0.2, 0.5, 2, 5, 10, 20)) {
      log_F <- best
      if(r == 0) log_F <- log_F_start + log(times) else log_F[r] <- log_F_start[r] + log(times)
      value <- as.numeric(objective(log_F))
      if(is.finite(value) && value < lowest) {
        best <- log_F
        lowest <- value
      }
    } # end times loop
  } # end r loop

  control <- list(iter.max = 1e6, eval.max = 1e6, rel.tol = 1e-15)
  solved <- stats::nlminb(best, objective, gradient, control = control)

  # an F without end stops at the largest one. each region is tried next to those already set to it
  endless <- solved$par > log(max_ref_F)
  for(r in seq_along(endless)) {
    log_F <- solved$par
    log_F[r] <- log(max_ref_F)
    value <- as.numeric(objective(log_F))
    endless[r] <- endless[r] || isTRUE(value <= solved$objective + 1e-10 * abs(solved$objective))
    if(endless[r]) {
      solved$par <- log_F
      solved$objective <- value
    }
  } # end r loop
  if(any(endless)) {
    warning("A reference F is set to ", max_ref_F, ", the largest allowed, because yield still rises with F there or the SPR target is not reached.")
  }

  return(solved)

} # end function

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
  tmp_obj$optim <- search_log_F(tmp_obj$fn, tmp_obj$par, tmp_obj$gr)
  # the search stops early where a region is closed, so newton steps finish it over the regions still fished
  fished <- which(tmp_obj$optim$par > log(1e-6) & tmp_obj$optim$par < log(max_ref_F))
  for(step in 1:3) {
    log_F <- tmp_obj$optim$par
    log_F[fished] <- log_F[fished] - tryCatch(solve(tmp_obj$he(log_F)[fished,fished,drop = FALSE], tmp_obj$gr(log_F)[fished]), error = function(e) 0)
    if(isTRUE(tmp_obj$fn(log_F) <= tmp_obj$optim$objective + 1e-12 * abs(tmp_obj$optim$objective))) tmp_obj$optim$par <- log_F
  } # end step loop
  tmp_obj$env$last.par.best[] <- tmp_obj$optim$par # the report and standard errors below are at the F found
  tmp_obj$rep <- tmp_obj$report(tmp_obj$env$last.par.best) # get report
  tmp_obj$sd_rep <- sdreport(tmp_obj)
  # a stock can lose the ability to replace itself along its fitted curve when its biology changes
  Req0 <- c(tmp_obj$rep$Req0, tmp_obj$rep$Req0_o)
  if(!is.null(Req0) && sum(Req0) < 1e-6 * sum(data_list$R0)) {
    warning("With the biology of these years the stock cannot replace itself along its stock-recruitment curve, even unfished, so MSY reference points are zero.")
  }
  # see if Newton Raphson calcs for equil rec converged
  if(!is.null(tmp_obj$rep$iter_vec) && max(abs(tmp_obj$rep$iter_vec)) > 1e-8) {
    warning("Calculations for equilibrium recruits from origin regions might not have converged! Try increasing local_bh_msy_newton_steps or be wary of these values!")
  }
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

#' Split of F among seasons and fleets, and its discard mortality
#'
#' Reference points and projections use one F per region, split among seasons and fleets as in
#' the terminal year. A region that was not fished in the terminal year is given the split of
#' the last year it was fished, and one that was never fished has no split (all zeros).
#' Discard mortality is taken from the same year, because the model sets it to zero in a year
#' without fishing.
#'
#' @param Fmort Fishing mortality \code{[n_regions x n_yrs x n_seas x n_fish_fleets]}.
#' @param dmr Discard mortality rate, with the same dimensions (default = \code{NULL}, none).
#' @param what Requested reference point (default = \code{NULL}, none). The global methods need
#'   one region with a split, and the others need a split in every region, otherwise an error.
#' @param is_discard_fleet Whether each fleet is a discard fleet (default = \code{NULL}, none).
#'   MSY needs a fleet that lands its catch, in every region under \code{"independent_MSY"},
#'   otherwise an error.
#'
#' @return Named list with two elements, each \code{[n_regions x n_seas x n_fish_fleets]}:
#'   \describe{
#'     \item{\code{F_split}}{Share of each region's F by season and fleet, summing to 1 in each
#'       region.}
#'     \item{\code{dmr}}{Discard mortality rate, zero if \code{dmr} is not given.}
#'   }
#'
#' @keywords internal
#' @noRd
get_F_split <- function(Fmort, dmr = NULL, what = NULL, is_discard_fleet = NULL) {

  "[<-" <- RTMB::ADoverload("[<-")

  n_regions <- dim(Fmort)[1]
  n_yrs <- dim(Fmort)[2]
  total_F <- apply(ad_value(Fmort), c(1, 2), sum) # by region and year
  F_split <- array(0, dim = dim(Fmort)[-2])
  last_dmr <- array(0, dim = dim(Fmort)[-2])
  no_split <- vector() # regions that were never fished

  for(r in 1:n_regions) {
    fished_yrs <- which(total_F[r,] > 0)
    last_yr <- if(length(fished_yrs) > 0) max(fished_yrs) else n_yrs
    F_last <- Fmort[r,last_yr,,]
    if(length(fished_yrs) > 0) F_split[r,,] <- F_last / sum(F_last) else no_split <- c(no_split, r)
    if(!is.null(dmr)) last_dmr[r,,] <- dmr[r,last_yr,,]
  } # end r loop

  # a reference point cannot be found for a region with no split
  if(!is.null(what) && length(no_split) > 0 && (length(no_split) == n_regions || !what %in% c("global_SPR", "global_MSY"))) {
    stop("what = '", what, "' splits F among seasons and fleets as they were last fished, but region ", no_split[1],
         " was never fished. 'global_SPR' and 'global_MSY' only need one region that was.", call. = FALSE)
  }

  # nor can one of yield where only discard fleets fish
  if(!is.null(what) && grepl("MSY", what) && !is.null(is_discard_fleet)) {
    landed <- apply(ad_value(F_split)[,,is_discard_fleet == 0,drop = FALSE], 1, sum)
    if(all(landed == 0) || (what == "independent_MSY" && any(landed == 0))) {
      stop("what = '", what, "' needs a fleet that lands its catch, but only discard fleets were last fished in region ", which(landed == 0)[1], ".", call. = FALSE)
    }
  }

  return(list(F_split = F_split, dmr = last_dmr))

} # end function

# Entry Point ---------------------------------------------------------------

#' Get fishing and biological reference points
#'
#' Computes fishing and biological reference points from a fitted model or a simulation,
#' for single-region and spatial models, using either SPR or MSY. MSY reference points
#' follow the stock-recruitment curve the model was fitted with (Beverton-Holt or Ricker),
#' and are not available for a model fitted with mean recruitment.
#'
#' The curve keeps the unfished spawning biomass per recruit that steepness and \code{R0}
#' were estimated with, which is that of \code{SR_ref_yr} in \code{\link{Setup_Mod_Rec}}.
#' Weight, maturity, natural mortality and movement of the last \code{n_avg_yrs} years only
#' move the stock along the curve, fished or not (Miller and Brooks 2021).
#'
#' MSY is the landed catch of every sex, weighed with each fishery fleet's weight-at-age
#' (\code{WAA_fish}, or \code{WAA} where \code{data} has none). Spawning biomass is that of
#' females at spawning weights.
#'
#' F is split among seasons and fleets as in the terminal year, or in the last year a region
#' was fished (as is discard mortality). A region that was never fished is left unfished by
#' \code{"global_SPR"} and \code{"global_MSY"}, with an F reference point of zero, and stops
#' the other methods. Where yield still rises with F at \code{100}, or the SPR target is not
#' reached by then, F is set to \code{100} with a warning.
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
#'       and density dependence over all regions (single population models only)
#'     \item \code{"local_MSY"}: Region-specific \eqn{F_{MSY}} values that jointly maximize
#'       total yield, with movement and density dependence within each region
#'   }
#'   The names \code{"BH_MSY"}, \code{"independent_BH_MSY"}, \code{"global_BH_MSY"} and
#'   \code{"local_BH_MSY"} are deprecated, but are accepted with a warning.
#' @param n_avg_yrs Number of terminal years that selectivity, natural mortality,
#'   weight-at-age, maturity, stray rates and movement are averaged over
#'   (default = \code{1}).
#' @param local_bh_msy_newton_steps Number of Newton steps used to solve equilibrium
#'   recruitment by origin region under \code{what = "local_MSY"}, and by population under
#'   \code{"MSY"} and \code{"independent_MSY"} (default = \code{6}). Increase this if a
#'   convergence warning is given.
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
#'     \item{\code{F_split}}{Share of each region's F by season and fleet in the last year the
#'       region was fished \code{[n_regions x n_seas x n_fish_fleets]}.}
#'     \item{\code{obj}}{Optimized reference point model (see \code{\link{optim_ref_pts}}),
#'       or a list of these by region under the independent methods.}
#'   }
#'   Under the SPR methods, the biomass reference points are spawning biomass per recruit
#'   multiplied by \code{mean_rec}, while under the MSY methods they are multiplied by
#'   equilibrium recruitment on the fitted curve, fished or unfished.
#'
#' @references Miller TJ, Brooks EN (2021). Steepness is a slippery slope. Fish and
#'   Fisheries 22, 634-645.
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

  # whether every population is on one stock-recruit curve, which reads the spawning biomass of them all
  pool_pops <- n_pop > 1 && isTRUE(data$rec_dd == 1)

  # a population's spawning biomass, its own plus every other population's strays, each stray share
  # split among the populations of its natal region. SB_by_pop * rec_by_pop is spawning biomass by population
  add_strays <- function(p2, SB_by_pop, rec_by_pop, stray_rate) {
    if(pool_pops) return(sum(SB_by_pop * rec_by_pop)) # every population, over the regions SB_by_pop has
    natal_count <- n_pop_in_region[data$natal_region[p2]] # populations sharing p2's natal region
    total <- SB_by_pop[p2] * rec_by_pop[p2] # its own
    for(p in 1:n_pop) {
      if(p != p2) total <- total + stray_rate[p] / natal_count * SB_by_pop[p] * rec_by_pop[p]
    } # end p loop
    return(total)
  }

  # recruitment proportions by season, averaged over the years, and in the year of the curve
  rec_seas_prop_avg <- avg_rec_seas_prop(rep$rec_seas_prop, avg_yrs)
  rec_seas_prop_curve <- avg_rec_seas_prop(rep$rec_seas_prop, if(is.null(data$SR_ref_yr)) 1 else data$SR_ref_yr)

  # R0 split over populations by their mean proportions in those years. the curve keeps the split without deviations
  R0_avg_split <- rep$R0
  if(length(dim(rep$rec_pop_prop)) == 2) R0_avg_split <- sum(rep$R0) * rowMeans(rep$rec_pop_prop[,avg_yrs,drop = FALSE])

  rec_settle_frac <- data$rec_settle_frac # NULL when recruits settle at the start of every season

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

  # share of each region's F by season and fleet, and their discard mortality
  Fmort <- array(rep$Fmort[,1:n_years,,], dim = c(n_regions, n_years, n_seas, data$n_fish_fleets))
  last_fished <- get_F_split(Fmort, dmr = array(rep$dmr[,1:n_years,,], dim = dim(Fmort)), what = what, is_discard_fleet = is_discard_fleet)
  F_split <- last_fished$F_split
  last_dmr <- last_fished$dmr

  # unfished spawning biomass of the fitted curve, which comes from SR_ref_yr and not from the years averaged above
  SR_ref_yr <- if(is.null(data$SR_ref_yr)) 1 else data$SR_ref_yr
  sex_ratio_curve <- sex_ratio_f
  if(isTRUE(dim(rep$sexratio)[4] > 1)) { # the female share given, with its change since SR_ref_yr
    sex_ratio_avg <- apply(rep$sexratio[,,avg_yrs,1,drop = FALSE], c(1,2), mean)
    sex_ratio_curve <- sex_ratio_f * array(rep$sexratio[,,SR_ref_yr,1], dim = c(n_pop, n_regions)) / sex_ratio_avg
  }
  curve_SB0_at <- function(regions) {
    get_curve_SB0(
      regions = regions,
      SR_ref_yr = SR_ref_yr,
      R0 = rep$R0,
      rec_region_prop = array(rep$rec_region_prop, dim = c(n_pop, n_regions)),
      rec_seas_prop = rec_seas_prop_curve,
      rec_settle_frac = rec_settle_frac,
      sex_ratio_f = array(sex_ratio_curve, dim = c(n_pop, n_regions)),
      WAA = WAA_use,
      MatAA = data$MatAA,
      natmort = rep$natmort,
      Movement = rep$Movement,
      Mrate = rep$Mrate,
      sgl_seas_spawning_movement = rep$sgl_seas_spawning_movement,
      stray_rate = rep$stray_rate,
      natal_region = data$natal_region,
      n_pop_in_region = n_pop_in_region,
      use_spawning_movement = data$use_spawning_movement,
      do_recruits_move = data$do_recruits_move,
      move_timing = move_timing,
      expm_nsub = expm_nsub,
      t_spawn = t_spawn,
      spawn_seas = data$spawn_seas,
      seasdur = data$seasdur,
      move_steps = if(has_steps) list(seas = data$move_step_dat$seas, len = data$move_step_dat$len, Mrate = rep$Mrate_step) else NULL,
      pool_pops = pool_pops
    )
  }

  # what MSY's yield is made of, the landings of every sex at fishery weights
  WAA_fish_use <- if(is.null(rep$WAA_fish)) data$WAA_fish else rep$WAA_fish
  if(is.null(WAA_fish_use)) WAA_fish_use <- array(WAA_use, dim = c(dim(WAA_use), data$n_fish_fleets)) # older data lists have one weight for all
  landings_inputs_at <- function(regions) {
    list(
      regions = regions,
      avg_yrs = avg_yrs,
      F_split = F_split,
      dmr = last_dmr,
      sex_ratio_f = array(sex_ratio_f, dim = c(n_pop, n_regions)),
      rec_seas_prop = rec_seas_prop_avg,
      rec_settle_frac = rec_settle_frac,
      is_discard_fleet = is_discard_fleet,
      fish_sel = rep$fish_sel,
      ret_sel = rep$ret_sel,
      natmort = rep$natmort,
      WAA_fish = WAA_fish_use,
      Movement = rep$Movement,
      Mrate = rep$Mrate,
      do_recruits_move = data$do_recruits_move,
      move_timing = move_timing,
      expm_nsub = expm_nsub,
      seasdur = data$seasdur,
      move_steps = if(has_steps) list(seas = data$move_step_dat$seas, len = data$move_step_dat$len, Mrate = rep$Mrate_step) else NULL
    )
  }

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
    data_list$pool_pops <- pool_pops # whether every population is on one curve
    data_list$n_ages <- n_ages

    if(!what %in% c("SPR", "MSY")) stop("what is not correctly specified! Should be SPR, MSY for type = single_region")
    check_msy_rec_model(what, data_list$rec_model, if(is.null(data$sr_penalty)) 0 else data$sr_penalty)

    # setup shared data lists
    # fishing mortality fraction
    data_list$F_fract_flt <- array(F_split[1,,], dim = c(data$n_seas, data$n_fish_fleets))
    data_list$dmr <- array(last_dmr[1,,], dim = c(data$n_seas, data$n_fish_fleets)) # discard mortality rate (fraction)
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
    data_list$rec_seas_prop <- rec_seas_prop_avg # recruitment seasonal proportion
    data_list$rec_settle_frac <- rec_settle_frac # when in the season recruits settle
    data_list$natal_region <- data$natal_region
    data_list$n_pop_in_region <- n_pop_in_region

    if(what == 'SPR') {

      data_list$SPR_x <- SPR_x # SPR fraction
      if(pool_pops) data_list$pop_rec_prop <- mean_rec[,1] / sum(mean_rec[,1]) # one stock, so its SPR weights each population by its recruits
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
      data_list$R0 <- array(R0_avg_split, dim = n_pop) # unfished recruitment
      data_list$curve_SB0 <- as.vector(curve_SB0_at(1)) # unfished spawning biomass of the fitted curve
      data_list$newton_steps <- local_bh_msy_newton_steps # for the recruitment of several populations
      data_list$landings_inputs <- landings_inputs_at(1) # what the yield is made of

      par_list <- list() # set up parameter list
      par_list$log_Fmsy <- log(0.1) # Fmsy starting value

      # make adfun etc
      tmp_obj <- optim_ref_pts(single_region_Fmsy, data_list, par_list)

      # Output reference points
      f_ref_pt[1] <- tmp_obj$rep$Fmsy

      # Accumulate biomass reference points
      for(p2 in 1:n_pop) {
        pop_b_ref_pt[p2,1] <- add_strays(p2, tmp_obj$rep$SB, tmp_obj$rep$Req, data_list$stray_rate)
        virgin_pop_b_ref_pt[p2,1] <- add_strays(p2, tmp_obj$rep$SB0, tmp_obj$rep$Req0, data_list$stray_rate)
      } # end p2 loop

      b_ref_pt[,1] <- tmp_obj$rep$SB * tmp_obj$rep$Req
      virgin_b_ref_pt[,1] <- tmp_obj$rep$SB0 * tmp_obj$rep$Req0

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
    data_list$pool_pops <- pool_pops # whether every population is on one curve
    data_list$n_ages <- n_ages
    data_list$n_regions <- n_regions

    if(what %in% c("independent_SPR", 'independent_MSY')) {

      tmp_obj <- list() # save optimized object as a list

      for(r in 1:data$n_regions) {

        # create shared data lists
        # fleet F fraction to derive population level selectivity
        data_list$F_fract_flt <- array(F_split[r,,], dim = c(data$n_seas, data$n_fish_fleets))
        data_list$dmr <- array(last_dmr[r,,], dim = c(data$n_seas, data$n_fish_fleets)) # get dmr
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
        data_list$rec_seas_prop <- rec_seas_prop_avg # recruitment seasonal proportion
        data_list$rec_settle_frac <- rec_settle_frac # when in the season recruits settle
        data_list$natal_region <- data$natal_region
        data_list$n_pop_in_region <- n_pop_in_region

        if(what == 'independent_SPR') {

          data_list$SPR_x <- SPR_x # SPR fraction
          if(pool_pops) data_list$pop_rec_prop <- mean_rec[,r] / sum(mean_rec[,r]) # one stock, so its SPR weights each population by its recruits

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
          data_list$R0 <- array(R0_avg_split * rep$rec_region_prop[,r], dim = n_pop) # unfished recruitment by region
          data_list$curve_SB0 <- as.vector(curve_SB0_at(r)) # unfished spawning biomass of the fitted curve, with no movement
          data_list$newton_steps <- local_bh_msy_newton_steps # for the recruitment of several populations
          data_list$landings_inputs <- landings_inputs_at(r) # what the yield is made of

          par_list <- list() # set up parameter list
          par_list$log_Fmsy <- log(0.1) # Fmsy starting value

          # optimize model
          tmp_obj[[r]] <- optim_ref_pts(single_region_Fmsy, data_list, par_list)
          f_ref_pt[r] <- tmp_obj[[r]]$rep$Fmsy

          # get and accumulate biomass reference points
          if(n_pop > 1) {
            for(p2 in 1:n_pop) {
              pop_b_ref_pt[p2,r] <- add_strays(p2, tmp_obj[[r]]$rep$SB, tmp_obj[[r]]$rep$Req, data_list$stray_rate)
              virgin_pop_b_ref_pt[p2,r] <- add_strays(p2, tmp_obj[[r]]$rep$SB0, tmp_obj[[r]]$rep$Req0, data_list$stray_rate)
            } # end p2 loop
          }

          b_ref_pt[,r] <-  tmp_obj[[r]]$rep$SB * tmp_obj[[r]]$rep$Req
          virgin_b_ref_pt[,r] <-  tmp_obj[[r]]$rep$SB0 * tmp_obj[[r]]$rep$Req0

        } # independent BH MSY

      } # end r loop

      # sum up biomass reference points to pop-specific quantities
      if(n_pop == 1) {
        pop_b_ref_pt[1,1] = sum(b_ref_pt)
        virgin_pop_b_ref_pt[1,1] = sum(virgin_b_ref_pt)
      }

    } # end independent methods

    # Global SPR
    if(what == 'global_SPR') {

      # create data lists
      data_list$F_fract_flt <- F_split # fleet shares of F
      data_list$dmr <- last_dmr # get dmr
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
      data_list$rec_seas_prop <- rec_seas_prop_avg # recruitment seasonal proportion
      data_list$rec_settle_frac <- rec_settle_frac # when in the season recruits settle
      data_list$stray_rate <- array(apply(rep$stray_rate[,avg_yrs, drop = FALSE], 1, mean), dim = n_pop) # stray rate
      sgl_seas_spawning_movement_avg <- apply(rep$sgl_seas_spawning_movement[,,,avg_yrs,,1,drop = FALSE], c(1,2,3,5), mean)
      data_list$sgl_seas_spawning_movement <- array(sgl_seas_spawning_movement_avg, dim = c(n_pop, n_regions, n_regions, n_ages)) # Movement
      data_list$use_spawning_movement <- data$use_spawning_movement # whether that movement applies
      data_list$natal_region <- data$natal_region
      data_list$n_pop_in_region <- n_pop_in_region

      data_list$SPR_x <- SPR_x # SPR fraction
      total_mean_rec <- apply(mean_rec, 1, sum) # [n_pop] - total recruitment across regions
      data_list$rec_region_prop <- mean_rec / total_mean_rec # recruitment proportions
      if(pool_pops) data_list$pop_rec_prop <- total_mean_rec / sum(total_mean_rec) # one stock, so its SPR weights each population by its recruits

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
          pop_b_ref_pt[p2, r_natal] <- add_strays(p2, tmp_obj$rep$SB[, if(pool_pops) 1:n_regions else r_natal], total_mean_rec, data_list$stray_rate)
          virgin_pop_b_ref_pt[p2, r_natal] <- add_strays(p2, tmp_obj$rep$SB0[, if(pool_pops) 1:n_regions else r_natal], total_mean_rec, data_list$stray_rate)
        } # end p2 loop
      } else {
        pop_b_ref_pt[1,1] = sum(b_ref_pt)
        virgin_pop_b_ref_pt[1,1] = sum(virgin_b_ref_pt)
      }

    } # end global SPR

    # Global BH MSY
    if(what == 'global_MSY' && n_pop > 1 && !pool_pops) {
      stop("Invalid reference point option! When n_pop > 1 reference points must either be independent_SPR, independent_MSY, global_SPR, or local_MSY, unless every population is on one curve (rec_dd = 'global').")
    }
    if(what == 'global_MSY' && n_pop == 1) {

      # create a data list
      data_list$F_fract_flt <- F_split # fleet shares of F
      data_list$dmr <- last_dmr # get dmr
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
      data_list$landings_inputs <- landings_inputs_at(1:n_regions) # what the yield is made of

      # Recruitment options
      data_list$do_recruits_move <- data$do_recruits_move # whether recruits move
      data_list$rec_region_prop <- rep$rec_region_prop[1,] # recruitment proportions
      data_list$sex_ratio_f <- as.vector(sex_ratio_f) # recruitment sex ratio to use, by region
      data_list$rec_seas_prop <- rec_seas_prop_avg[1,] # seasonal recruitment
      if(!is.null(rec_settle_frac)) data_list$rec_settle_frac <- rec_settle_frac[1,] # when in the season recruits settle
      data_list$h <- if(isTRUE(data$rec_dd == 1)) rep$h_trans[1,1] else mean(rep$h_trans[1,]) # steepness, which global density dependence reads from the first region
      data_list$R0 <- rep$R0[1]  # unfished recruitment
      data_list$curve_SB0 <- sum(curve_SB0_at(1:n_regions)) # unfished spawning biomass of the fitted curve

      par_list <- list() # set up parameter list
      par_list$log_Fmsy <- log(0.1) # Fmsy starting value

      # make adfn object
      tmp_obj <- optim_ref_pts(global_Fmsy, data_list, par_list)

      # Output reference points
      f_ref_pt <- rep(tmp_obj$rep$Fmsy, n_regions)
      b_ref_pt[1,] <- apply(tmp_obj$rep$SB_age[2,,,drop = FALSE], 2, sum) * tmp_obj$rep$Req
      pop_b_ref_pt[1,1] <- sum(b_ref_pt)
      virgin_b_ref_pt[1,] <- apply(tmp_obj$rep$SB_age[1,,,drop = FALSE], 2, sum) * tmp_obj$rep$Req0
      virgin_pop_b_ref_pt[1,1]  <- sum(virgin_b_ref_pt)

    } # end global BH MSY

    if(what == 'local_MSY' || (what == 'global_MSY' && pool_pops)) { # one F over regions with several populations on one curve

      # create data list
      data_list$F_fract_flt <- F_split # fleet shares of F
      data_list$dmr <- last_dmr # get dmr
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
      data_list$landings_inputs <- landings_inputs_at(1:n_regions) # what the yield is made of

      # Recruitment options
      data_list$do_recruits_move <- data$do_recruits_move # whether recruits move
      data_list$rec_region_prop <- array(rep$rec_region_prop, dim = c(if(n_pop > 1) n_pop else NULL, n_regions)) # recruitment proportions
      data_list$sex_ratio_f <- array(sex_ratio_f, dim = c(if(n_pop > 1) n_pop else NULL, n_regions)) # recruitment sex ratio to use
      data_list$rec_seas_prop <- array(rec_seas_prop_avg, dim = c(if(n_pop > 1) n_pop else NULL, data$n_seas)) # seasonal recruitment
      if(!is.null(rec_settle_frac)) data_list$rec_settle_frac <- array(rec_settle_frac, dim = c(if(n_pop > 1) n_pop else NULL, data$n_seas)) # when in the season recruits settle
      data_list$h <- array(rep$h_trans, dim = c(if(n_pop > 1) n_pop else NULL, n_regions)) # steepness
      data_list$R0 <- R0_avg_split # unfished recruitment
      curve_SB0 <- curve_SB0_at(1:n_regions) # unfished spawning biomass of the fitted curve, by region or at each natal region
      data_list$curve_SB0 <- if(n_pop == 1) curve_SB0[1,] else curve_SB0[cbind(1:n_pop, data$natal_region)]
      data_list$stray_rate <- array(apply(rep$stray_rate[,avg_yrs, drop = FALSE], 1, mean), dim = data$n_pop) # stray rate
      data_list$newton_steps <- local_bh_msy_newton_steps # number of newton steps to take
      data_list$natal_region <- data$natal_region
      data_list$n_pop_in_region <- n_pop_in_region
      sgl_seas_spawning_movement_avg <- apply(rep$sgl_seas_spawning_movement[,,,avg_yrs,,1,drop = FALSE], c(1,2,3,5), mean)
      data_list$sgl_seas_spawning_movement <- array(sgl_seas_spawning_movement_avg, dim = c(n_pop, n_regions, n_regions, n_ages)) # Movement
      data_list$use_spawning_movement <- data$use_spawning_movement # whether that movement applies

      par_list <- list() # set up parameter list
      par_list$log_Fmsy <- rep(log(0.1), if(what == 'local_MSY') n_regions else 1) # Fmsy starting value

      # Make adfun object
      tmp_obj <- optim_ref_pts(if(n_pop == 1) local_Fmsy_sglpop else local_Fmsy_multipop, data_list, par_list)

      # Output reference points
      f_ref_pt <- rep(tmp_obj$rep$Fmsy, length.out = n_regions)

      # multi-population reference points
      if(n_pop > 1) {
        for(r in 1:n_regions) {
          b_ref_pt[,r]        <- tmp_obj$rep$SB[,r]  * tmp_obj$rep$Req_o
          virgin_b_ref_pt[,r] <- tmp_obj$rep$SB0[,r] * tmp_obj$rep$Req0_o
        } # end r loop

        # accumulate stray rates (divided by n_pop_in_region for mass balance)
        for(p2 in 1:n_pop) {
          r_natal <- data$natal_region[p2]
          pop_b_ref_pt[p2, r_natal] <- add_strays(p2, tmp_obj$rep$SB[, if(pool_pops) 1:n_regions else r_natal], tmp_obj$rep$Req_o, data_list$stray_rate)
          virgin_pop_b_ref_pt[p2, r_natal] <- add_strays(p2, tmp_obj$rep$SB0[, if(pool_pops) 1:n_regions else r_natal], tmp_obj$rep$Req0_o, data_list$stray_rate)
        } # end p2 loop
      } else { # single population reference points
        for(r in 1:n_regions) {
          b_ref_pt[1, r]        <- sum(tmp_obj$rep$SB_fished_mat[, r]   * tmp_obj$rep$Req_o)
          virgin_b_ref_pt[1, r] <- sum(tmp_obj$rep$SB_unfished_mat[, r] * tmp_obj$rep$Req0_o)
        } # end r loop
        pop_b_ref_pt[1, 1]        <- sum(b_ref_pt)
        virgin_pop_b_ref_pt[1, 1] <- sum(virgin_b_ref_pt)
      }
      if(sum(tmp_obj$rep$Fmsy) == sum(exp(par_list$log_Fmsy))) {
        warning("It is unlikely this converged. Starting values of log Fmsy have not changed (specified at log (0.1).")
      }

    }

  } # end multi region

  f_ref_pt[apply(F_split, 1, sum) == 0] <- 0 # a region that was never fished stays unfished under the global methods

  return(list(f_ref_pt = f_ref_pt,
              b_ref_pt = b_ref_pt,
              virgin_b_ref_pt = virgin_b_ref_pt,
              pop_b_ref_pt = pop_b_ref_pt,
              virgin_pop_b_ref_pt = virgin_pop_b_ref_pt,
              mean_rec = mean_rec,
              F_split = F_split,
              obj = tmp_obj))

} # end function
