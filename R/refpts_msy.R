# Stage 3 of 3: post fit
#
# Stock-recruit Fmsy solvers, differing in what is kept common across space, either single region, one global
# F, or a local F per region. rec_model 0 has no curve at all and is rejected rather than folded in.

# Equilibrium Recruitment ---------------------------------------------------

#' Equilibrium recruitment from spawning biomass per recruit
#'
#' Solves \eqn{R = f(R \phi)} for \eqn{R}, where \eqn{f} is the Beverton-Holt or Ricker
#' stock-recruitment curve. The two curves only agree at \eqn{(S_0, R_0)}, so reference
#' points should use the curve the model was fitted with.
#'
#' @param phi Spawning biomass per recruit under fishing.
#' @param phi0 Unfished spawning biomass per recruit.
#' @param R0 Unfished recruitment.
#' @param h Steepness.
#' @param rec_model Stock-recruitment curve: \code{1} Beverton-Holt, \code{2} Ricker.
#' @return Equilibrium recruitment.
#' @keywords internal
equil_rec_phi <- function(phi, phi0, R0, h, rec_model) {
  if(rec_model == 2) {
    a <- log(4 * h / (1 - h))
    R0 * (phi0 / phi) * (1 - log(phi0 / phi) / a)
  } else {
    R0 * ((4 * h * phi) - (1 - h) * phi0) / ((5 * h - 1) * phi)
  }
} # end function

#' Equilibrium recruitment from spawning biomass
#'
#' Evaluates the Beverton-Holt or Ricker stock-recruitment curve at a spawning biomass,
#' rather than per recruit, for the spatial solvers that solve for recruitment directly.
#'
#' @param S Equilibrium spawning biomass.
#' @param S0 Unfished spawning biomass.
#' @param R0 Unfished recruitment.
#' @param h Steepness.
#' @param rec_model Stock-recruitment curve: \code{1} Beverton-Holt, \code{2} Ricker.
#' @return Recruitment at \code{S}.
#' @keywords internal
equil_rec_ssb <- function(S, S0, R0, h, rec_model) {
  if(rec_model == 2) {
    a <- log(4 * h / (1 - h))
    R0 * (S / S0) * exp(a * (1 - S / S0))
  } else {
    (4 * h * R0 * S) / ((1 - h) * S0 + (5 * h - 1) * S)
  }
} # end function

#' Derivative of equilibrium recruitment with respect to spawning biomass
#'
#' Derivative of \code{\link{equil_rec_ssb}} with respect to \code{S}, used in the Newton
#' steps of the local MSY solvers.
#'
#' @inheritParams equil_rec_ssb
#' @return Derivative of recruitment with respect to \code{S}.
#' @keywords internal
equil_rec_ssb_deriv <- function(S, S0, R0, h, rec_model) {
  if(rec_model == 2) {
    a <- log(4 * h / (1 - h))
    (R0 / S0) * exp(a * (1 - S / S0)) * (1 - a * S / S0)
  } else {
    (4 * h * R0 * (1 - h) * S0) / ((1 - h) * S0 + (5 * h - 1) * S)^2
  }
} # end function

# Single Region MSY ---------------------------------------------------------

#' MSY reference point objective for a single-region model
#'
#' Computes equilibrium yield at a trial fishing mortality, from spawning biomass per
#' recruit and equilibrium recruitment under the fitted stock-recruitment curve
#' (Beverton-Holt or Ricker), and returns the negative yield, which is minimized to find
#' \eqn{F_{MSY}}. Multiple populations are linked through stray rates, but there is no
#' movement. Yield only includes landings from fleets with \code{is_discard_fleet = 0},
#' while discard fleets still add to total mortality.
#'
#' @param pars Parameter list with \code{log_Fmsy}, the trial fishing mortality on the log
#'   scale.
#' @param data Data list built by \code{\link{Get_Reference_Points}}, with the inputs of
#'   \code{\link{single_region_SPR}} (except \code{SPR_x}), plus:
#'   \itemize{
#'     \item \code{h}: Steepness \code{[n_pop]}
#'     \item \code{R0}: Unfished recruitment \code{[n_pop]}
#'     \item \code{rec_model}: Stock-recruitment curve, \code{1} Beverton-Holt or \code{2}
#'       Ricker
#'     \item \code{is_discard_fleet}: Indicator for fleets left out of the yield
#'       \code{[n_fish_fleets]}
#'   }
#'
#' @return Negative total equilibrium yield.
#'
#' @keywords internal
#' @import RTMB
single_region_Fmsy <- function(pars,
                                 data
) {

  out <- single_region_Fmsy_quantities(pars$log_Fmsy, data)

  SB_age <- out$SB_age
  Nspr <- out$Nspr
  effective_SB <- out$effective_SB
  effective_SB0 <- out$effective_SB0
  SB <- out$SB
  SB0 <- out$SB0
  Fmsy <- out$Fmsy
  Yield <- out$Yield
  Req <- out$Req
  CAA <- out$CAA

  RTMB::REPORT(SB_age)
  RTMB::REPORT(Nspr)
  RTMB::REPORT(effective_SB)
  RTMB::REPORT(effective_SB0)
  RTMB::REPORT(SB)
  RTMB::REPORT(SB0)
  RTMB::REPORT(Fmsy)
  RTMB::REPORT(Yield)
  RTMB::REPORT(Req)
  RTMB::REPORT(CAA)

  return(out$obj_fun)

} # end function

#' Quantities behind \code{\link{single_region_Fmsy}} at one trial fishing mortality
#'
#' Same per-recruit and equilibrium calculations as \code{single_region_Fmsy}, returned as a
#' list instead of reported, so they can be used inside another objective.
#'
#' @param log_Fmsy Trial fishing mortality on the log scale.
#' @param data Data list, as for \code{single_region_Fmsy}.
#'
#' @return A list with \code{obj_fun} (the value \code{single_region_Fmsy} returns) and
#'   every quantity it reports.
#'
#' @keywords internal
#' @noRd
single_region_Fmsy_quantities <- function(log_Fmsy,
                                            data) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  RTMB::getAll(data)

  # an older data list has no rec_model, so default to Beverton-Holt
  if(!exists("rec_model", inherits = FALSE)) rec_model <- 1

  # mean recruitment has no stock-recruit curve to maximize yield over, so refuse it here rather
  # than reporting Beverton-Holt numbers
  if(rec_model == 0) stop("rec_model = 0 (mean recruitment) has no stock-recruit curve, so Fmsy is undefined. ",
                          "MSY reference points need rec_model 1 (Beverton-Holt) or 2 (Ricker); use SPR reference points instead.",
                          call. = FALSE)

  # annual total, read by the plus group series which steps a whole year
  natmort_annual = collapse_natmort_annual(natmort, seasdur, seas_dim = 2)

  # Exponentiate Fmsy
  Fmsy = exp(log_Fmsy)

  # set up containers
  SB_age = Nspr = array(0, dim = c(2, n_pop, n_ages))
  CAA = array(0, c(n_pop, n_seas, n_ages))
  landed_fleets = which(is_discard_fleet == 0) # figure out discard fleets

  # initialize recruits
  for(p in 1:n_pop) {
    Nspr[,p,1] = sex_ratio_f[p] * rec_seas_prop[p,1]
  } # end p loop

  for(p in 1:n_pop) {
    for(j in 2:(n_ages - 1)) {
      for(seas in 1:n_seas) {

        # get mortality
        # compute mortality
        F_seas = sum(F_fract_flt[seas, ] * Fmsy * fish_sel[p,seas,j - 1, ] * ret_sel[p,seas,j - 1,]) + # retained F
          sum(F_fract_flt[seas, ] * Fmsy * fish_sel[p,seas,j - 1, ] * (1 - ret_sel[p,seas,j - 1,]) * dmr[seas,]) # discard F
        landed_F_seas = sum(F_fract_flt[seas, landed_fleets] * Fmsy * fish_sel[p,seas,j - 1, landed_fleets] * ret_sel[p,seas,j - 1,landed_fleets]) # landed F
        M_a_seas = natmort[p,seas, j - 1] * seasdur[seas]
        Z_seas = F_seas + M_a_seas

        # Extract out numbers
        tmp_unfished = Nspr[1, p, j - 1]
        tmp_fished   = Nspr[2, p,  j - 1]

        # add in seasonal recruits
        if(seas > 1 && j - 1 == 1) {
          add_rec = rec_seas_prop[p,seas] * sex_ratio_f[p]
          tmp_unfished = tmp_unfished + add_rec
          tmp_fished   = tmp_fished   + add_rec
        }

        # Spawning biomass
        if(seas == spawn_seas) {
          SB_age[1, p, j - 1] = tmp_unfished * WAA[p, spawn_seas, j - 1] * MatAA[p, spawn_seas, j - 1] * exp(-t_spawn * M_a_seas)
          SB_age[2, p, j - 1] = tmp_fished * WAA[p, spawn_seas, j - 1] * MatAA[p, spawn_seas, j - 1] * exp(-t_spawn * Z_seas)
        }

        # Catch-at-age (Baranov)
        CAA[p, seas, j - 1] = tmp_fished * (landed_F_seas / Z_seas) * (1 - exp(-Z_seas))

        # Mortality and ageing
        if(seas < n_seas) {
          Nspr[1, p, j - 1] = tmp_unfished * exp(-M_a_seas)
          Nspr[2, p, j - 1] = tmp_fished * exp(-Z_seas)
        } else {
          Nspr[1, p, j] = tmp_unfished * exp(-M_a_seas)
          Nspr[2, p, j] = tmp_fished * exp(-Z_seas)
        }

      } # end seas loop
    } # end j loop
  } # end p loop

  # Penultimate ages, catch, and advance to spawning season
  tmp_unfished = Nspr[1,,n_ages - 1]
  tmp_fished = Nspr[2,, n_ages - 1]

  # Catch-at-age for penultimate age
  for(p in 1:n_pop) {
    tmp_fished_caa_p = tmp_fished[p]
    for(seas in 1:n_seas) {
      F_seas = sum(F_fract_flt[seas,] * Fmsy * fish_sel[p, seas, n_ages - 1,] * ret_sel[p, seas, n_ages - 1,]) +
        sum(F_fract_flt[seas,] * Fmsy * fish_sel[p, seas, n_ages - 1,] * (1 - ret_sel[p, seas, n_ages - 1,]) * dmr[seas,])
      landed_F_seas = sum(F_fract_flt[seas, landed_fleets] * Fmsy * fish_sel[p,seas,n_ages - 1, landed_fleets] * ret_sel[p,seas,n_ages - 1,landed_fleets]) # landed F
      Z_seas = natmort[p,seas, n_ages - 1] * seasdur[seas] + F_seas
      CAA[p, seas, n_ages - 1] = tmp_fished_caa_p * (landed_F_seas / Z_seas) * (1 - exp(-Z_seas))
      tmp_fished_caa_p = tmp_fished_caa_p * exp(-Z_seas)
    } # end seas loop
  } # end p loop

  # Spawning season stuff
  if(spawn_seas > 1) {
    for(p in 1:n_pop) {
      for(seas in 1:(spawn_seas - 1)) {
        # Exponential mortality
        M_seas = natmort[p,seas,n_ages - 1] * seasdur[seas]
        tmp_unfished[p] = tmp_unfished[p] * exp(-M_seas)
        tmp_fished[p] = tmp_fished[p] * exp(-(sum(F_fract_flt[seas,] * Fmsy * fish_sel[p, seas, n_ages - 1,] * ret_sel[p, seas, n_ages - 1, ]) +
                                              sum(F_fract_flt[seas,] * Fmsy * fish_sel[p, seas, n_ages - 1,]  * (1 - ret_sel[p, seas, n_ages - 1, ]) * dmr[seas,]) + M_seas))
      } # end seas loop
    } # end p loop
  }

  # Get spawning biomass after mortality decrement
  for(p in 1:n_pop) {
    SB_age[1, p, n_ages - 1] = tmp_unfished[p] * WAA[p,spawn_seas, n_ages - 1] * MatAA[p,spawn_seas, n_ages - 1] *
      exp(-t_spawn * natmort[p,spawn_seas,n_ages - 1] * seasdur[spawn_seas])
    SB_age[2, p, n_ages - 1] = tmp_fished[p] * WAA[p,spawn_seas, n_ages - 1] * MatAA[p,spawn_seas, n_ages - 1] *
      exp(-t_spawn * (natmort[p,spawn_seas,n_ages - 1] * seasdur[spawn_seas] +
                        sum(F_fract_flt[spawn_seas,] * Fmsy * fish_sel[p, spawn_seas, n_ages - 1,] * ret_sel[p, spawn_seas, n_ages - 1, ]) +
                        sum(F_fract_flt[spawn_seas,] * Fmsy * fish_sel[p, spawn_seas, n_ages - 1,] * (1 - ret_sel[p, spawn_seas, n_ages - 1, ]) * dmr[spawn_seas, ])))
  } # end p loop

  # Plus group (scalar, no movement)
  for(p in 1:n_pop) {
    F_annual_penult = 0
    F_annual_plus = 0
    for(seas in 1:n_seas) {
      F_annual_penult = F_annual_penult + sum(F_fract_flt[seas,] * Fmsy * fish_sel[p,seas,n_ages - 1,] * ret_sel[p,seas,n_ages - 1,]) +
        sum(F_fract_flt[seas, ] * Fmsy * fish_sel[p,seas,n_ages - 1, ] * (1 - ret_sel[p,seas,n_ages - 1,]) * dmr[seas,])
      F_annual_plus = F_annual_plus + sum(F_fract_flt[seas,] * Fmsy * fish_sel[p,seas,n_ages,] * ret_sel[p,seas,n_ages,]) +
        sum(F_fract_flt[seas, ] * Fmsy * fish_sel[p,seas,n_ages, ] * (1 - ret_sel[p,seas,n_ages,]) * dmr[seas,])
    } # end seas loop
    M_penult = natmort_annual[p, n_ages - 1]
    M_plus = natmort_annual[p, n_ages]
    Nspr[1, p, n_ages] = Nspr[1, p, n_ages - 1] * exp(-M_penult) / (1 - exp(-M_plus))
    Nspr[2, p, n_ages] = Nspr[2, p, n_ages - 1] * exp(-(M_penult + F_annual_penult)) / (1 - exp(-(M_plus + F_annual_plus)))
  } # end p loop

  # Plus group catch
  tmp_unfished = Nspr[1,, n_ages]
  tmp_fished = Nspr[2,, n_ages]

  # Catch-at-age for plus group
  for(p in 1:n_pop) {
    tmp_fished_caa_p = Nspr[2, p, n_ages]
    for(seas in 1:n_seas) {
      F_seas = sum(F_fract_flt[seas,] * Fmsy * fish_sel[p, seas, n_ages,] * ret_sel[p, seas, n_ages,]) +
        sum(F_fract_flt[seas,] * Fmsy * fish_sel[p, seas, n_ages,] * (1 - ret_sel[p, seas, n_ages,]) * dmr[seas,])
      landed_F_seas = sum(F_fract_flt[seas, landed_fleets] * Fmsy * fish_sel[p,seas,n_ages, landed_fleets] * ret_sel[p,seas,n_ages,landed_fleets]) # landed F
      Z_seas = natmort[p,seas, n_ages] * seasdur[seas] + F_seas
      CAA[p, seas, n_ages] = tmp_fished_caa_p * (landed_F_seas / Z_seas) * (1 - exp(-Z_seas))
      tmp_fished_caa_p = tmp_fished_caa_p * exp(-Z_seas)
    } # end seas loop
  } # end p loop

  # Advance plus group to spawning season
  if(spawn_seas > 1) {
    for(p in 1:n_pop) {
      for(seas in 1:(spawn_seas - 1)) {
        tmp_unfished[p] = tmp_unfished[p] * exp(-natmort[p,seas,n_ages] * seasdur[seas])
        tmp_fished[p] = tmp_fished[p] * exp(-(natmort[p,seas,n_ages] * seasdur[seas] +
                                                sum(F_fract_flt[seas,] * Fmsy * fish_sel[p, seas, n_ages,] * ret_sel[p, seas, n_ages,]) +
                                                sum(F_fract_flt[seas,] * Fmsy * fish_sel[p, seas, n_ages,] * (1 - ret_sel[p, seas, n_ages,]) * dmr[seas,])
                                              ))
      } # end seas loop
    } # end p loop
  }

  for(p in 1:n_pop) {
    SB_age[1, p, n_ages] = tmp_unfished[p] * WAA[p,spawn_seas, n_ages] * MatAA[p,spawn_seas, n_ages] *
      exp(-t_spawn * natmort[p,spawn_seas,n_ages] * seasdur[spawn_seas])
    SB_age[2, p, n_ages] = tmp_fished[p] * WAA[p,spawn_seas, n_ages] * MatAA[p,spawn_seas, n_ages] *
      exp(-t_spawn * (natmort[p,spawn_seas,n_ages] * seasdur[spawn_seas] +
                        sum(F_fract_flt[spawn_seas,] * Fmsy * fish_sel[p, spawn_seas, n_ages,] * ret_sel[p, spawn_seas, n_ages, ]) +
                        sum(F_fract_flt[spawn_seas,] * Fmsy * fish_sel[p, spawn_seas, n_ages,] * (1 - ret_sel[p, spawn_seas, n_ages, ]) * dmr[spawn_seas, ])
                      ))
  } # end p loop

  # Get effective SB after straying
  effective_SB = array(0, n_pop)
  effective_SB0 = array(0, n_pop)
  SB = apply(SB_age[2,,,drop = FALSE], 2, sum)
  SB0 = apply(SB_age[1,,,drop = FALSE], 2, sum)

  # compute effective SSB after straying (divide by n_pop_in_region to preserve mass balance)
  for(p2 in 1:n_pop) {
    r <- natal_region[p2]
    for(p in 1:n_pop) {
      stray_scale <- if(p == p2) 1 else stray_rate[p] / n_pop_in_region[r]
      effective_SB[p2]  <- effective_SB[p2]  + stray_scale * SB[p]
      effective_SB0[p2] <- effective_SB0[p2] + stray_scale * SB0[p]
    } # end p loop
  } # end p2 loop

  # Equilibrium recruitment
  Req = equil_rec_phi(effective_SB, effective_SB0, R0, h, rec_model)

  # Yield calculations
  Yield = array(0, dim = c(n_pop))
  for(p in 1:n_pop) {
    Yield[p] = sum(CAA[p,,] * WAA[p,,]) * Req[p]
  } # end p loop
  obj_fun = -sum(Yield)
  return(list(obj_fun = obj_fun,
              SB_age = SB_age,
              Nspr = Nspr,
              effective_SB = effective_SB,
              effective_SB0 = effective_SB0,
              SB = SB,
              SB0 = SB0,
              Fmsy = Fmsy,
              Yield = Yield,
              Req = Req,
              CAA = CAA))

} # end function

# Global MSY ----------------------------------------------------------------

#' MSY reference point objective for a spatial model with one fishing mortality
#'
#' Computes equilibrium yield across regions and seasons with movement, using one trial
#' fishing mortality shared across regions (scaled by each region's fleet F fractions and
#' selectivity) and equilibrium recruitment under the fitted stock-recruitment curve, and
#' returns the negative yield. Used for single population models only. Yield only includes
#' landings from fleets with \code{is_discard_fleet = 0}, while discard fleets still add to
#' total mortality.
#'
#' @param pars Parameter list with \code{log_Fmsy}, the trial fishing mortality on the log
#'   scale.
#' @param data Data list built by \code{\link{Get_Reference_Points}}, with the inputs of
#'   \code{\link{global_SPR}} for one population (except \code{SPR_x} and the stray
#'   inputs), plus:
#'   \itemize{
#'     \item \code{h}: Steepness, averaged across regions
#'     \item \code{R0}: Unfished recruitment
#'     \item \code{rec_model}: Stock-recruitment curve, \code{1} Beverton-Holt or \code{2}
#'       Ricker
#'     \item \code{is_discard_fleet}: Indicator for fleets left out of the yield
#'       \code{[n_fish_fleets]}
#'   }
#'
#' @return Negative total equilibrium yield.
#'
#' @keywords internal
#' @import RTMB
global_Fmsy <- function(pars,
                          data
) {

  out <- global_Fmsy_quantities(pars$log_Fmsy, data)

  SB_age <- out$SB_age
  Nspr <- out$Nspr
  SBPR_0 <- out$SBPR_0
  SBPR_F <- out$SBPR_F
  Fmsy <- out$Fmsy
  Yield <- out$Yield
  Yield_r <- out$Yield_r
  Req <- out$Req
  SPR <- out$SPR

  RTMB::REPORT(SB_age)
  RTMB::REPORT(Nspr)
  RTMB::REPORT(SBPR_0)
  RTMB::REPORT(SBPR_F)
  RTMB::REPORT(Fmsy)
  RTMB::REPORT(Yield)
  RTMB::REPORT(Yield_r)
  RTMB::REPORT(Req)
  RTMB::REPORT(SPR)

  return(out$obj_fun)

} # end function

#' Quantities behind \code{\link{global_Fmsy}} at one trial fishing mortality
#'
#' Same per-recruit and equilibrium calculations as \code{global_Fmsy}, returned as a list
#' instead of reported, so they can be used inside another objective.
#'
#' @param log_Fmsy Trial fishing mortality on the log scale.
#' @param data Data list, as for \code{global_Fmsy}.
#'
#' @return A list with \code{obj_fun} (the value \code{global_Fmsy} returns) and every
#'   quantity it reports.
#'
#' @keywords internal
#' @noRd
global_Fmsy_quantities <- function(log_Fmsy,
                                     data) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  RTMB::getAll(data, warn = FALSE)

  # an older data list has no rec_model, so default to Beverton-Holt
  if(!exists("rec_model", inherits = FALSE)) rec_model <- 1

  # an older data list has no expm_nsub, so use the exact matrix exponential
  if(!exists("expm_nsub", inherits = FALSE)) expm_nsub <- 0

  # mean recruitment has no stock-recruit curve to maximize yield over, so refuse it here rather
  # than reporting Beverton-Holt numbers
  if(rec_model == 0) stop("rec_model = 0 (mean recruitment) has no stock-recruit curve, so Fmsy is undefined. ",
                          "MSY reference points need rec_model 1 (Beverton-Holt) or 2 (Ricker); use SPR reference points instead.",
                          call. = FALSE)

  # the steps, each season one step unless it is split (move_steps, laid out like Mrate)
  move_steps = data$move_steps
  if(is.null(move_steps)) move_steps = list(seas = seq_len(n_seas), len = rep(1, n_seas), Mrate = Mrate) # each season one step
  ks_spawn = which(move_steps$seas == spawn_seas) # the spawning season's steps

  # exponentitate reference points to "estimate"
  Fmsy = exp(log_Fmsy)

  # Helper to get retained F by region for a given (age, season)
  ret_F_by_region <- function(age, seas) {
    F_region <- numeric(n_regions)
    for(f in seq_len(dim(fish_sel)[length(dim(fish_sel))])) {
      F_region <- F_region + F_fract_flt[, seas, f] * Fmsy * fish_sel[1, , seas, age, f] * ret_sel[1 ,, seas, age, f]
    } # end f loop
    return(F_region)
  }

  # Helper to get discarded F by region for a given (age, season)
  disc_F_by_region <- function(age, seas) {
    F_region <- numeric(n_regions)
    for(f in seq_len(dim(fish_sel)[length(dim(fish_sel))])) {
      F_region <- F_region + F_fract_flt[, seas, f] * Fmsy * fish_sel[1, , seas, age, f] * (1 - ret_sel[1 ,, seas, age, f]) * dmr[,seas,f]
    } # end f loop
    return(F_region)
  }

  # get landed F
  landed_F_by_region <- function(age, seas, is_discard_fleet) {
    F_region <- numeric(n_regions)
    for(f in seq_len(dim(fish_sel)[length(dim(fish_sel))])) {
      if(is_discard_fleet[f] == 0)  F_region <- F_region + F_fract_flt[, seas, f] * Fmsy * fish_sel[1, , seas, age, f] * ret_sel[1,,seas, age, f]
    } # end f loop
    return(F_region)
  }

  SB_age = Nspr = array(0, dim = c(2, n_regions, n_ages)) # 2 slots in rows, for unfished, and fished at Fmsy
  CAA = array(0, c(n_regions, n_seas, n_ages)) # catch at age

  # Set up the initial recruits
  Nspr[1,,1] = rec_region_prop * sex_ratio_f * rec_seas_prop[1]
  Nspr[2,,1] = rec_region_prop * sex_ratio_f * rec_seas_prop[1]

  ## Loop through ages
  for(j in 2:(n_ages - 1)) {
    for(seas in 1:n_seas) {
      step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)

      # get mortality
      ret_F_seas = ret_F_by_region(j - 1, seas)
      disc_F_seas = disc_F_by_region(j - 1, seas)
      landed_F_seas = landed_F_by_region(j - 1, seas, is_discard_fleet)
      M_a_seas = natmort[,seas,j - 1] * seasdur[seas]
      Z_seas = M_a_seas + ret_F_seas + disc_F_seas

      # extract quantities
      tmp_unfished = Nspr[1,, j - 1]
      tmp_fished   = Nspr[2,, j - 1]

      # add in seasonal recruits, apportioned across regions by rec_region_prop to match the initial
      # seeding; dropping it would spread seasons after the first uniformly across regions
      if(seas > 1 && j - 1 == 1) {
        add_rec = rec_seas_prop[seas] * sex_ratio_f * rec_region_prop
        tmp_unfished = tmp_unfished + add_rec
        tmp_fished   = tmp_fished   + add_rec
      }

      ## movement operators for this age. ages that do not move get an identity transition and a
      ## zero generator, which leaves survival unchanged under every move_timing
      if(do_recruits_move == 1 || (do_recruits_move == 0 && j > 2)) {
        tmp_move = Movement[,,seas, j - 1]
        tmp_rate = move_steps$Mrate[,,step_idx,j - 1]
      } else {
        tmp_move = diag(n_regions)
        tmp_rate = array(0, c(n_regions, n_regions, length(step_idx)))
      }

      ## Spawning biomass
      if(seas == spawn_seas) {
        # Propagate to the spawning point; movement and t_spawn mortality applied together
        tmp_unfished_spawn = spawn_state(tmp_unfished, tmp_move, M_a_seas, tmp_rate, seasdur[seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
        tmp_fished_spawn   = spawn_state(tmp_fished,   tmp_move, Z_seas,   tmp_rate, seasdur[seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
        SB_age[1,, j - 1] = tmp_unfished_spawn * WAA[, spawn_seas, j - 1] * MatAA[, spawn_seas, j - 1]
        SB_age[2,, j - 1] = tmp_fished_spawn * WAA[, spawn_seas, j - 1] * MatAA[, spawn_seas, j - 1]
      }

      # catch-at-age, taken where the fish are during the season, so post-movement under move_timing 0,
      # pre-movement under 1. under continuous movement the spatial Baranov integral is used instead
      CAA[,seas, j - 1] = catch_at_age(tmp_fished, tmp_move, Z_seas, tmp_rate, seasdur[seas],
                                       landed_F_seas, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])

      ## Movement, mortality and ageing
      adv_unfished = advance_seas(tmp_unfished, tmp_move, M_a_seas, tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
      adv_fished   = advance_seas(tmp_fished,   tmp_move, Z_seas,   tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])

      if(seas < n_seas) { # Within season mortality
        Nspr[1,, j - 1] = adv_unfished
        Nspr[2,, j - 1] = adv_fished
      } else {
        # Ageing
        Nspr[1,, j] = adv_unfished
        Nspr[2,, j] = adv_fished
      }
    } # end seas loop
  } # end j loop

  # Age n_ages-1 is now at start of year after the loop
  tmp_unfished = Nspr[1,,n_ages - 1]
  tmp_fished = Nspr[2,,n_ages - 1]

  # catch-at-age for the penultimate age. tmp_caa holds the survivors season to season, so each
  # season's catch comes from the fish still alive to be caught in it
  tmp_caa = tmp_fished
  for(seas in 1:n_seas) {
    step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)
    # Compute F and Z for this age/season
    ret_F_seas = ret_F_by_region(n_ages - 1, seas)
    disc_F_seas = disc_F_by_region(n_ages - 1, seas)
    landed_F_seas = landed_F_by_region(n_ages - 1, seas, is_discard_fleet)
    Z_seas = natmort[,seas,n_ages - 1] * seasdur[seas] + ret_F_seas + disc_F_seas
    CAA[,seas, n_ages - 1] = catch_at_age(tmp_caa, Movement[,,seas,n_ages - 1], Z_seas,
                                          move_steps$Mrate[,,step_idx,n_ages - 1], seasdur[seas],
                                          landed_F_seas, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
    tmp_caa = advance_seas(tmp_caa, Movement[,,seas,n_ages - 1], Z_seas,
                           move_steps$Mrate[,,step_idx,n_ages - 1], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
  } # end seas loop

  # advance into spawning season
  if(spawn_seas > 1) {
    for(seas in 1:(spawn_seas - 1)) {
      step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)

      ret_F_seas = ret_F_by_region(n_ages - 1, seas)
      disc_F_seas = disc_F_by_region(n_ages - 1, seas)
      M_seas = natmort[,seas,n_ages - 1] * seasdur[seas]
      Z_seas = M_seas + ret_F_seas + disc_F_seas

      # Apply seasonal movement and mortality together, per move_timing
      tmp_unfished = advance_seas(tmp_unfished, Movement[,,seas,n_ages - 1], M_seas,
                                  move_steps$Mrate[,,step_idx,n_ages - 1], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
      tmp_fished = advance_seas(tmp_fished, Movement[,,seas,n_ages - 1], Z_seas,
                                move_steps$Mrate[,,step_idx,n_ages - 1], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])

    } # end seas loop
  }

  ## Penultimate age spawning biomass; t_spawn mortality folded into spawn_state
  Zu_spawn = natmort[,spawn_seas, n_ages - 1] * seasdur[spawn_seas]
  Zf_spawn = Zu_spawn + ret_F_by_region(n_ages - 1, spawn_seas) + disc_F_by_region(n_ages - 1, spawn_seas)
  tmp_unfished = spawn_state(tmp_unfished, Movement[,, spawn_seas, n_ages - 1], Zu_spawn,
                             move_steps$Mrate[,,ks_spawn,n_ages - 1], seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn])
  tmp_fished   = spawn_state(tmp_fished, Movement[,, spawn_seas, n_ages - 1], Zf_spawn,
                             move_steps$Mrate[,,ks_spawn,n_ages - 1], seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn])
  SB_age[1,, n_ages - 1] = tmp_unfished * WAA[, spawn_seas, n_ages - 1] * MatAA[, spawn_seas, n_ages - 1]
  SB_age[2,, n_ages - 1] = tmp_fished * WAA[, spawn_seas, n_ages - 1] * MatAA[, spawn_seas, n_ages - 1]

  # Get fishing mortality for plus group calculations
  F_penult = F_plus = matrix(0, n_regions, n_seas)
  for(seas in 1:n_seas) {
    F_penult[, seas] = ret_F_by_region(n_ages - 1, seas) + disc_F_by_region(n_ages - 1, seas)
    F_plus[, seas] = ret_F_by_region(n_ages, seas) + disc_F_by_region(n_ages, seas)
  } # end seas loop

  ## Plus group analytical solution
  tmp_trans = build_plus_group_T(
    M_penult = array(natmort[,, n_ages - 1], dim = c(n_regions, n_seas)),
    M_plus = array(natmort[,, n_ages], dim = c(n_regions, n_seas)),
    F_penult   = F_penult,
    F_plus     = F_plus,
    Mov_penult = array(Movement[,,, n_ages - 1], dim = c(n_regions, n_regions, n_seas)),
    Mov_plus   = array(Movement[,,, n_ages], dim = c(n_regions, n_regions, n_seas)),
    n_regions  = n_regions,
    n_seas = n_seas,
    seasdur = seasdur,
    Mrate_penult = array(Mrate[,,, n_ages - 1], dim = c(n_regions, n_regions, n_seas)),
    Mrate_plus   = array(Mrate[,,, n_ages], dim = c(n_regions, n_regions, n_seas)),
    move_steps = list(seas = move_steps$seas, len = move_steps$len, # each step's rates
      Mrate_penult = array(move_steps$Mrate[,,, n_ages - 1], dim = c(n_regions, n_regions, length(move_steps$len))),
      Mrate_plus = array(move_steps$Mrate[,,, n_ages], dim = c(n_regions, n_regions, length(move_steps$len)))),
    move_timing = move_timing,
    expm_nsub = expm_nsub
  )

  plus_group = solve_plus_group(tmp_trans, Nspr[1,, n_ages - 1], Nspr[2,, n_ages - 1], n_regions)
  Nspr[1,, n_ages] = plus_group$unfished
  Nspr[2,, n_ages] = plus_group$fished

  ## Plus group catch, then advance to spawning season
  tmp_unfished = Nspr[1,, n_ages]
  tmp_fished = Nspr[2,, n_ages]

  # Catch-at-age for plus group, taken from the survivors in each season
  tmp_caa = tmp_fished
  for(seas in 1:n_seas) {
    step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)
    ret_F_seas = ret_F_by_region(n_ages, seas)
    disc_F_seas = disc_F_by_region(n_ages, seas)
    landed_F_seas = landed_F_by_region(n_ages, seas, is_discard_fleet)
    Z_seas = natmort[,seas,n_ages] * seasdur[seas] + ret_F_seas + disc_F_seas
    CAA[,seas, n_ages] = catch_at_age(tmp_caa, Movement[,,seas,n_ages], Z_seas,
                                      move_steps$Mrate[,,step_idx,n_ages], seasdur[seas],
                                      landed_F_seas, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
    tmp_caa = advance_seas(tmp_caa, Movement[,,seas,n_ages], Z_seas,
                           move_steps$Mrate[,,step_idx,n_ages], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
  } # end seas loop


  if(spawn_seas > 1) {
    for(seas in 1:(spawn_seas - 1)) {
      step_idx <- which(move_steps$seas == seas) # the season's steps (one when it is not split)

      # get mortality
      M_seas = natmort[,seas,n_ages] * seasdur[seas]
      ret_F_seas = ret_F_by_region(n_ages, seas)
      disc_F_seas = disc_F_by_region(n_ages, seas)
      Z_seas = ret_F_seas + M_seas + disc_F_seas

      # Apply seasonal movement and mortality together, per move_timing
      tmp_unfished = advance_seas(tmp_unfished, Movement[,,seas,n_ages], M_seas,
                                  move_steps$Mrate[,,step_idx,n_ages], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
      tmp_fished = advance_seas(tmp_fished, Movement[,,seas,n_ages], Z_seas,
                                move_steps$Mrate[,,step_idx,n_ages], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])

    } # end seas loop
  }

  ## Plus group spawning biomass; t_spawn mortality folded into spawn_state
  Zu_spawn_plus = natmort[,spawn_seas, n_ages] * seasdur[spawn_seas]
  Zf_spawn_plus = Zu_spawn_plus + ret_F_by_region(n_ages, spawn_seas) + disc_F_by_region(n_ages, spawn_seas)
  tmp_unfished = spawn_state(tmp_unfished, Movement[,, spawn_seas, n_ages], Zu_spawn_plus,
                             move_steps$Mrate[,,ks_spawn,n_ages], seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn])
  tmp_fished   = spawn_state(tmp_fished, Movement[,, spawn_seas, n_ages], Zf_spawn_plus,
                             move_steps$Mrate[,,ks_spawn,n_ages], seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn])
  SB_age[1,, n_ages] = tmp_unfished * WAA[, spawn_seas, n_ages] * MatAA[, spawn_seas, n_ages]
  SB_age[2,, n_ages] = tmp_fished * WAA[, spawn_seas, n_ages] * MatAA[, spawn_seas, n_ages]

  # Get spawning biomass per recruit to get spawning potential ratio
  SBPR_0 = sum(SB_age[1,,])
  SBPR_F = sum(SB_age[2,,])
  SPR = SBPR_F / SBPR_0

  # Get equilibrium recruitment
  Req = equil_rec_phi(SBPR_F, SBPR_0, R0, h, rec_model)

  # Get yield
  Yield = sum(CAA * WAA) * Req
  Yield_r = rowSums(CAA * WAA) * Req

  # compute objective function to get Fmsy
  obj_fun = -Yield
  return(list(obj_fun = obj_fun,
              SB_age = SB_age,
              Nspr = Nspr,
              SBPR_0 = SBPR_0,
              SBPR_F = SBPR_F,
              Fmsy = Fmsy,
              Yield = Yield,
              Yield_r = Yield_r,
              Req = Req,
              SPR = SPR))

} # end function

# Local MSY, Single Population ----------------------------------------------

#' MSY reference point objective for a spatial model with region-specific fishing
#' mortality (single population)
#'
#' Computes total equilibrium yield across regions at trial region-specific fishing
#' mortality rates, and returns the negative yield, which is minimized to find the
#' \eqn{F_{MSY}} values that jointly maximize total yield. Cohorts from each origin region
#' are followed through movement, and equilibrium recruitment by origin region is solved
#' with Newton steps under the fitted stock-recruitment curve. Yield only includes landings
#' from fleets with \code{is_discard_fleet = 0}, while discard fleets still add to total
#' mortality.
#'
#' @param pars Parameter list with \code{log_Fmsy}, the trial fishing mortality for each
#'   region on the log scale \code{[n_regions]}.
#' @param data Data list built by \code{\link{Get_Reference_Points}}, with the inputs of
#'   \code{\link{global_SPR}} for one population (except \code{SPR_x} and the stray
#'   inputs), plus:
#'   \itemize{
#'     \item \code{h}: Steepness \code{[n_regions]}
#'     \item \code{R0}: Unfished recruitment
#'     \item \code{rec_model}: Stock-recruitment curve, \code{1} Beverton-Holt or \code{2}
#'       Ricker
#'     \item \code{newton_steps}: Number of Newton steps for equilibrium recruitment
#'     \item \code{is_discard_fleet}: Indicator for fleets left out of the yield
#'       \code{[n_fish_fleets]}
#'   }
#'
#' @return Negative total equilibrium yield across regions.
#'
#' @keywords internal
#' @import RTMB
local_Fmsy_sglpop <- function(pars,
                                data
) {

  # equilibrium quantities at this Fmsy
  out <- local_Fmsy_sglpop_quantities(pars$log_Fmsy, data)

  Fmsy <- out$Fmsy
  Req_o <- out$Req_o
  Yield_r <- out$Yield_r
  Yield_total <- out$Yield_total
  dg_dReq <- out$dg_dReq
  iter_vec <- out$iter_vec
  SB_fished_mat <- out$SB_fished_mat
  SB_unfished_mat <- out$SB_unfished_mat
  sum_SB_unfished_mat <- out$sum_SB_unfished_mat
  Nspr <- out$Nspr
  SB_age <- out$SB_age
  SB <- out$SB
  SB0 <- out$SB0

  RTMB::REPORT(Fmsy)
  RTMB::REPORT(Req_o)
  RTMB::REPORT(Yield_r)
  RTMB::REPORT(Yield_total)
  RTMB::REPORT(dg_dReq)
  RTMB::REPORT(iter_vec)
  RTMB::REPORT(SB_fished_mat)
  RTMB::REPORT(SB_unfished_mat)
  RTMB::REPORT(sum_SB_unfished_mat)
  RTMB::REPORT(Nspr)
  RTMB::REPORT(SB_age)
  RTMB::REPORT(SB)
  RTMB::REPORT(SB0)

  return(out$obj_fun)

} # end function

#' Quantities behind \code{\link{local_Fmsy_sglpop}} at one trial fishing mortality
#'
#' Same per-recruit and equilibrium calculations as \code{local_Fmsy_sglpop}, returned as a
#' list instead of reported, so they can be used inside another objective.
#'
#' @param log_Fmsy Trial fishing mortality for each region on the log scale.
#' @param data Data list, as for \code{local_Fmsy_sglpop}.
#'
#' @return A list with \code{obj_fun} (the value \code{local_Fmsy_sglpop} returns) and every
#'   quantity it reports.
#'
#' @keywords internal
#' @noRd
local_Fmsy_sglpop_quantities <- function(log_Fmsy,
                                           data) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  RTMB::getAll(data, warn = FALSE)

  # an older data list has no rec_model, so default to Beverton-Holt
  if(!exists("rec_model", inherits = FALSE)) rec_model <- 1

  # an older data list has no expm_nsub, so use the exact matrix exponential
  if(!exists("expm_nsub", inherits = FALSE)) expm_nsub <- 0

  # mean recruitment has no stock-recruit curve to maximize yield over, so refuse it here rather
  # than reporting Beverton-Holt numbers
  if(rec_model == 0) stop("rec_model = 0 (mean recruitment) has no stock-recruit curve, so Fmsy is undefined. ",
                          "MSY reference points need rec_model 1 (Beverton-Holt) or 2 (Ricker); use SPR reference points instead.",
                          call. = FALSE)

  # the steps, each season one step unless it is split (move_steps, laid out like Mrate)
  move_steps = data$move_steps
  if(is.null(move_steps)) move_steps = list(seas = seq_len(n_seas), len = rep(1, n_seas), Mrate = Mrate) # each season one step
  ks_spawn = which(move_steps$seas == spawn_seas) # the spawning season's steps

  # exponentitate reference points
  Fmsy = exp(log_Fmsy)

  # helper function to get f by region for a given age and season (retained)
  ret_F_by_region <- function(age, seas) {
    F_region <- numeric(n_regions)
    for(f in seq_len(dim(fish_sel)[length(dim(fish_sel))])) {
      F_region <- F_region + F_fract_flt[, seas, f] * Fmsy * fish_sel[1, , seas, age, f] * ret_sel[1,,seas, age, f]
    } # end f loop
    return(F_region)
  }

  # helper function to get f by region (discarded)
  disc_F_by_region <- function(age, seas) {
    F_region <- numeric(n_regions)
    for(f in seq_len(dim(fish_sel)[length(dim(fish_sel))])) {
      F_region <- F_region + F_fract_flt[, seas, f] * Fmsy * fish_sel[1, , seas, age, f] * (1 - ret_sel[1,,seas, age, f]) * dmr[,seas, f]
    } # end f loop
    return(F_region)
  }

  # get landed F
  landed_F_by_region <- function(age, seas, is_discard_fleet) {
    F_region <- numeric(n_regions)
    for(f in seq_len(dim(fish_sel)[length(dim(fish_sel))])) {
      if(is_discard_fleet[f] == 0)  F_region <- F_region + F_fract_flt[, seas, f] * Fmsy * fish_sel[1, , seas, age, f] * ret_sel[1,,seas, age, f]
    } # end f loop
    return(F_region)
  }

  # set up containers
  SB_age = Nspr = array(0, dim = c(2, n_regions, n_regions, n_ages)) # 2 slots in rows, for unfished, and fished at Fmsy
  CAA = array(0, c(n_regions, n_regions, n_seas, n_ages)) # catch at age
  Yield_r = array(0, dim = n_regions) # yield by region
  SB_unfished_mat = matrix(0, n_regions, n_regions)  # unfished spawning biomass per recruit
  SB_fished_mat = matrix(0, n_regions, n_regions) # fished spawning biomass per recruit

  # Set up the initial recruits (1 recruit per origin area on the diagonal)
  for(o in 1:n_regions) {
    for(d in 1:n_regions) {
      if(o == d) {
        Nspr[1,o,d,1] = Nspr[2,o,d,1] = sex_ratio_f[o] * rec_seas_prop[1]
      } else {
        Nspr[1,o,d,1] = Nspr[2,o,d,1] = 0
      }
    } # end d loop
  } # end o loop

  ## Loop through ages
  for(j in 2:(n_ages - 1)) {
    for(seas in 1:n_seas) {
      step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)
      for(o in 1:n_regions) {

        # get mortality
        ret_F_seas = ret_F_by_region(j - 1, seas)
        disc_F_seas = disc_F_by_region(j - 1, seas)
        landed_F_seas = landed_F_by_region(j - 1, seas, is_discard_fleet)
        M_seas = natmort[,seas, j - 1] * seasdur[seas]
        Z_seas = ret_F_seas + M_seas + disc_F_seas

        # extract out quantities
        tmp_unfished = Nspr[1, o,, j - 1]
        tmp_fished = Nspr[2, o,, j - 1]

        # add in seasonal recruits
        if(seas > 1 && j - 1 == 1) {
          tmp_unfished[o] = tmp_unfished[o] + rec_seas_prop[seas] * sex_ratio_f[o]
          tmp_fished[o]   = tmp_fished[o]   + rec_seas_prop[seas] * sex_ratio_f[o]
        }

        ## Movement operators for this age. Ages that do not move get an identity
        ## transition and a zero generator, leaving survival unchanged under every timing.
        if(do_recruits_move == 1 || (do_recruits_move == 0 && j > 2)) {
          tmp_move = Movement[,,seas, j - 1]
          tmp_rate = move_steps$Mrate[,,step_idx,j - 1]
        } else {
          tmp_move = diag(n_regions)
          tmp_rate = array(0, c(n_regions, n_regions, length(step_idx)))
        }

        ## Spawning biomass; movement and t_spawn mortality applied together
        if(seas == spawn_seas) {
          tmp_unfished_spawn = spawn_state(tmp_unfished, tmp_move, M_seas, tmp_rate, seasdur[seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
          tmp_fished_spawn   = spawn_state(tmp_fished,   tmp_move, Z_seas, tmp_rate, seasdur[seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
          SB_age[1, o,, j - 1] = tmp_unfished_spawn * WAA[, spawn_seas, j - 1] * MatAA[, spawn_seas, j - 1]
          SB_age[2, o,, j - 1] = tmp_fished_spawn   * WAA[, spawn_seas, j - 1] * MatAA[, spawn_seas, j - 1]
        }

        # Catch-at-age, taken where the fish are during the season per move_timing
        CAA[o,, seas, j - 1] = catch_at_age(tmp_fished, tmp_move, Z_seas, tmp_rate, seasdur[seas],
                                            landed_F_seas, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])

        ## Movement, mortality and ageing
        adv_unfished = advance_seas(tmp_unfished, tmp_move, M_seas, tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
        adv_fished   = advance_seas(tmp_fished,   tmp_move, Z_seas, tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])

        if(seas < n_seas) { # Within season mortality
          Nspr[1, o,, j - 1] = adv_unfished
          Nspr[2, o,, j - 1] = adv_fished
        } else {
          # Ageing
          Nspr[1, o,, j] = adv_unfished
          Nspr[2, o,, j] = adv_fished
        }

      } # end o loop
    } # end seas loop
  } # end j loop

  # Advance penultimate age into spawning season
  tmp_unfished = array(Nspr[1,,, n_ages - 1], dim = c(n_regions, n_regions))
  tmp_fished   = array(Nspr[2,,, n_ages - 1], dim = c(n_regions, n_regions))

  for(o in 1:n_regions) {
    # catch-at-age for the penultimate age. tmp_caa holds this origin cohort's survivors season to
    # season, so each season's catch comes from the fish still alive to be caught in it
    tmp_caa = tmp_fished[o,]
    for(seas in 1:n_seas) {
      step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)
      ret_F_seas = ret_F_by_region(n_ages - 1, seas)
      disc_F_seas = disc_F_by_region(n_ages - 1, seas)
      landed_F_seas = landed_F_by_region(n_ages - 1, seas, is_discard_fleet)
      Z_seas = natmort[,seas, n_ages - 1] * seasdur[seas] + ret_F_seas + disc_F_seas
      CAA[o,, seas, n_ages - 1] = catch_at_age(tmp_caa, Movement[,,seas, n_ages - 1], Z_seas,
                                               move_steps$Mrate[,,step_idx,n_ages - 1], seasdur[seas],
                                               landed_F_seas, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
      tmp_caa = advance_seas(tmp_caa, Movement[,,seas, n_ages - 1], Z_seas,
                             move_steps$Mrate[,,step_idx,n_ages - 1], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
    } # end seas loop
  } # end o loop

  if(spawn_seas > 1) {
    for(o in 1:n_regions) {
      for(seas in 1:(spawn_seas - 1)) {
        step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)

        # get mortality
        M_seas = natmort[,seas, n_ages - 1] * seasdur[seas]
        ret_F_seas = ret_F_by_region(n_ages - 1, seas)
        disc_F_seas = disc_F_by_region(n_ages - 1, seas)

        # Apply seasonal movement and mortality together, per move_timing
        tmp_unfished[o,] = advance_seas(tmp_unfished[o,], Movement[,,seas, n_ages - 1], M_seas,
                                        move_steps$Mrate[,,step_idx,n_ages - 1], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
        tmp_fished[o,]   = advance_seas(tmp_fished[o,], Movement[,,seas, n_ages - 1],
                                        M_seas + ret_F_seas + disc_F_seas,
                                        move_steps$Mrate[,,step_idx,n_ages - 1], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])

      } # end seas loop
    } # end o loop
  }

  ## Advance penultimate age into spawning biomass / season; t_spawn folded in here
  tmp_unfished_spawn = tmp_unfished
  tmp_fished_spawn   = tmp_fished
  Zu_spawn = natmort[,spawn_seas, n_ages - 1] * seasdur[spawn_seas]
  Zf_spawn = Zu_spawn + ret_F_by_region(n_ages - 1, spawn_seas) + disc_F_by_region(n_ages - 1, spawn_seas)
  for(o in 1:n_regions) {
    tmp_unfished_spawn[o,] = spawn_state(tmp_unfished_spawn[o,], Movement[,,spawn_seas, n_ages - 1],
                                         Zu_spawn, move_steps$Mrate[,,ks_spawn,n_ages - 1],
                                         seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn])
    tmp_fished_spawn[o,]   = spawn_state(tmp_fished_spawn[o,], Movement[,,spawn_seas, n_ages - 1],
                                         Zf_spawn, move_steps$Mrate[,,ks_spawn,n_ages - 1],
                                         seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn])
  } # end o loop

  SB_age[1,,, n_ages - 1] = tmp_unfished_spawn * WAA[, spawn_seas, n_ages - 1] * MatAA[, spawn_seas, n_ages - 1]
  SB_age[2,,, n_ages - 1] = tmp_fished_spawn * WAA[, spawn_seas, n_ages - 1] * MatAA[, spawn_seas, n_ages - 1]

  ## Plus group analytical solution
  # Get fishing mortality for penultimate and plus ages
  F_penult = F_plus = matrix(0, n_regions, n_seas)
  for(seas in 1:n_seas) {
    F_penult[, seas] = ret_F_by_region(n_ages - 1, seas) + disc_F_by_region(n_ages - 1, seas)
    F_plus[, seas]   = ret_F_by_region(n_ages, seas) + disc_F_by_region(n_ages, seas)
  } # end seas loop

  # Build transition matrices
  tmp_trans <- build_plus_group_T(
    M_penult = array(natmort[,, n_ages - 1], dim = c(n_regions, n_seas)),
    M_plus = array(natmort[,, n_ages], dim = c(n_regions, n_seas)),
    F_penult   = F_penult,
    F_plus     = F_plus,
    Mov_penult = array(Movement[,,, n_ages - 1], dim = c(n_regions, n_regions, n_seas)),
    Mov_plus   = array(Movement[,,, n_ages],     dim = c(n_regions, n_regions, n_seas)),
    n_regions  = n_regions,
    n_seas     = n_seas,
    seasdur    = seasdur,
    Mrate_penult = array(Mrate[,,, n_ages - 1], dim = c(n_regions, n_regions, n_seas)),
    Mrate_plus   = array(Mrate[,,, n_ages],     dim = c(n_regions, n_regions, n_seas)),
    move_steps = list(seas = move_steps$seas, len = move_steps$len, # each step's rates
      Mrate_penult = array(move_steps$Mrate[,,, n_ages - 1], dim = c(n_regions, n_regions, length(move_steps$len))),
      Mrate_plus = array(move_steps$Mrate[,,, n_ages], dim = c(n_regions, n_regions, length(move_steps$len)))),
    move_timing  = move_timing,
    expm_nsub = expm_nsub)

  for(o in 1:n_regions) {
    # Get and input plus group
    plus_group <- solve_plus_group(tmp_trans, Nspr[1, o,, n_ages - 1], Nspr[2, o,, n_ages - 1], n_regions)
    Nspr[1, o,, n_ages] <- plus_group$unfished
    Nspr[2, o,, n_ages] <- plus_group$fished
  } # end o loop

  ## Plus group, catch, then advance to spawning season
  tmp_unfished = array(Nspr[1,,, n_ages], dim = c(n_regions, n_regions))
  tmp_fished   = array(Nspr[2,,, n_ages], dim = c(n_regions, n_regions))

  for(o in 1:n_regions) {
    # Catch-at-age for plus group, taken from this origin cohort's survivors in each season
    tmp_caa = tmp_fished[o,]
    for(seas in 1:n_seas) {
      step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)
      ret_F_seas = ret_F_by_region(n_ages, seas)
      disc_F_seas = disc_F_by_region(n_ages, seas)
      landed_F_seas = landed_F_by_region(n_ages, seas, is_discard_fleet)
      Z_seas = natmort[,seas, n_ages] * seasdur[seas] + ret_F_seas + disc_F_seas
      CAA[o,, seas, n_ages] = catch_at_age(tmp_caa, Movement[,,seas, n_ages], Z_seas,
                                           move_steps$Mrate[,,step_idx,n_ages], seasdur[seas],
                                           landed_F_seas, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
      tmp_caa = advance_seas(tmp_caa, Movement[,,seas, n_ages], Z_seas,
                             move_steps$Mrate[,,step_idx,n_ages], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
    } # end seas loop
  } # end o loop

  if(spawn_seas > 1) {
    for(o in 1:n_regions) {
      for(seas in 1:(spawn_seas - 1)) {
        step_idx <- which(move_steps$seas == seas) # the season's steps (one when it is not split)

        # get mortality
        M_seas = natmort[,seas, n_ages] * seasdur[seas]
        F_seas = F_plus[, seas]

        # Apply seasonal movement and mortality together, per move_timing
        tmp_unfished[o,] = advance_seas(tmp_unfished[o,], Movement[,,seas, n_ages], M_seas,
                                        move_steps$Mrate[,,step_idx,n_ages], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
        tmp_fished[o,]   = advance_seas(tmp_fished[o,], Movement[,,seas, n_ages], M_seas + F_seas,
                                        move_steps$Mrate[,,step_idx,n_ages], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])

      } # end seas loop
    } # end o loop
  }

  ## Plus group spawning biomass; t_spawn mortality folded into spawn_state
  tmp_unfished_spawn = tmp_unfished
  tmp_fished_spawn   = tmp_fished
  Zu_spawn_plus = natmort[,spawn_seas, n_ages] * seasdur[spawn_seas]
  Zf_spawn_plus = Zu_spawn_plus + F_plus[, spawn_seas]
  for(o in 1:n_regions) {
    tmp_unfished_spawn[o,] = spawn_state(tmp_unfished_spawn[o,], Movement[,,spawn_seas, n_ages],
                                         Zu_spawn_plus, move_steps$Mrate[,,ks_spawn,n_ages],
                                         seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn])
    tmp_fished_spawn[o,]   = spawn_state(tmp_fished_spawn[o,], Movement[,,spawn_seas, n_ages],
                                         Zf_spawn_plus, move_steps$Mrate[,,ks_spawn,n_ages],
                                         seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn])
  } # end o loop

  SB_age[1,,, n_ages] = tmp_unfished_spawn * WAA[, spawn_seas, n_ages] * MatAA[, spawn_seas, n_ages]
  SB_age[2,,, n_ages] = tmp_fished_spawn   * WAA[, spawn_seas, n_ages] * MatAA[, spawn_seas, n_ages]

  # Determine equilibrium recruitment for destination region
  # parse out and compute unfished and fished spawning biomass per recruit
  for(o in 1:n_regions) {
    for(d in 1:n_regions) {
      SB_unfished_mat[o, d] = sum(SB_age[1, o, d, ])  # unfished
      SB_fished_mat[o, d]   = sum(SB_age[2, o, d, ])  # fished at Fmsy
    } # end d loop
  } # end o loop

  # Unfished spawning biomass and recruitment by destination region, the two
  # quantities both stock-recruit curves are parameterized by.
  S0_d = rep(0, n_regions)
  for(d in 1:n_regions) {
    S0_d[d] = sum(SB_unfished_mat[, d] * R0 * rec_region_prop)
  } # end d loop
  R0_d = R0 * rec_region_prop

  # define initial guess to solve for equilibrium recruitment from origin region
  Req_o = R0 * rec_region_prop

  for(nit in seq_len(newton_steps)) {
    # compute equilibrium spawning biomass (SSBR * Req) in destination region
    x_vec = as.numeric(t(SB_fished_mat) %*% Req_o)  # function of equilibrium recruitment in origin region (what we are solving for)
    g_vec = equil_rec_ssb(x_vec, S0_d, R0_d, h, rec_model) # equilibrium recruitment in destination region

    # define root and define Jacobian
    iter_vec = Req_o - g_vec # find values of origin recruitment that are consistent w/ destination recruitment such that pop'n is in equilibrium

    # construct Jacobian for root
    # we need J = df (iter_vec)/dReq = dReq/dReq (or I) - dg/dReq
    # we basically want to know dg / dReq (how does destination equil rec change as origin equil rec change)
    # dg / dReq = (dg / dxk) * (dxk / dReq)
    # to get (dg / dxk), use quotient rule of (BH recruitment)
    # note that dxk / dReq S_2mat * Req = S_2mat
    dg_dxk = equil_rec_ssb_deriv(x_vec, S0_d, R0_d, h, rec_model)
    dg_dReq = matrix(0, n_regions, n_regions)
    for(d in 1:n_regions) {
      dg_dReq[d, ] = dg_dxk[d] * SB_fished_mat[, d] # now compute to see how destination equilibrium rec changes, as origin equil rec changes
    } # end d loop

    # compute jacobian
    J = diag(1, n_regions) - dg_dReq
    delta = solve(J, as.vector(iter_vec)) # get step to move towards solution
    Req_o = Req_o - delta # newton raphson update
  } # end nit loop

  # get destination region yield
  for(d in 1:n_regions) {
    tmp = 0 # define temp variable
    for(seas in 1:n_seas) {
      for(o in 1:n_regions) {
        tmp = tmp + sum(CAA[o, d, seas, ] * WAA[d, seas, ]) * Req_o[o] # get yield to destination
      } # end o loop
    } # end seas loop
    Yield_r[d] = tmp
  } # end d loop

  # Get spawning biomass per recruit summed across origins weighted by rec_region_prop
  SB  <- matrix(0, n_pop, n_regions)
  SB0 <- matrix(0, n_pop, n_regions)
  for(r in 1:n_regions) {
    SB0[1, r] <- sum(SB_unfished_mat[, r] * rec_region_prop)
    SB[1, r]  <- sum(SB_fished_mat[, r]   * rec_region_prop)
  } # end r loop

  # maximize total yield
  Yield_total = sum(Yield_r)
  obj_fun = -Yield_total

  sum_SB_unfished_mat = sum(SB_unfished_mat)
  return(list(obj_fun = obj_fun,
              Fmsy = Fmsy,
              Req_o = Req_o,
              Yield_r = Yield_r,
              Yield_total = Yield_total,
              dg_dReq = dg_dReq,
              iter_vec = iter_vec,
              SB_fished_mat = SB_fished_mat,
              SB_unfished_mat = SB_unfished_mat,
              sum_SB_unfished_mat = sum_SB_unfished_mat,
              Nspr = Nspr,
              SB_age = SB_age,
              SB = SB,
              SB0 = SB0))

} # end function

# Local MSY, Multiple Populations -------------------------------------------

#' MSY reference point objective for a spatial model with region-specific fishing
#' mortality (multiple populations)
#'
#' The multi-population form of \code{\link{local_Fmsy_sglpop}}. Computes total
#' equilibrium yield at trial region-specific fishing mortality rates when populations with
#' different natal regions, movement and stock-recruitment parameters share the same
#' regions, and returns the negative yield. The effective spawning biomass at each natal
#' region includes strays from the other populations, and equilibrium recruitment by
#' population is solved with Newton steps.
#'
#' @param pars Parameter list with \code{log_Fmsy}, the trial fishing mortality for each
#'   region on the log scale \code{[n_regions]}.
#' @param data Data list built by \code{\link{Get_Reference_Points}}, with the inputs of
#'   \code{\link{global_SPR}} (except \code{SPR_x}), plus:
#'   \itemize{
#'     \item \code{h}: Steepness \code{[n_pop x n_regions]}, where the value at each
#'       population's natal region is used
#'     \item \code{R0}: Unfished recruitment \code{[n_pop]}
#'     \item \code{rec_model}: Stock-recruitment curve, \code{1} Beverton-Holt or \code{2}
#'       Ricker
#'     \item \code{newton_steps}: Number of Newton steps for equilibrium recruitment
#'     \item \code{is_discard_fleet}: Indicator for fleets left out of the yield
#'       \code{[n_fish_fleets]}
#'   }
#'
#' @return Negative total equilibrium yield across regions.
#'
#' @keywords internal
#' @import RTMB
local_Fmsy_multipop <- function(pars,
                                  data
) {

  # equilibrium quantities at this Fmsy
  out <- local_Fmsy_multipop_quantities(pars$log_Fmsy, data)

  Fmsy <- out$Fmsy
  Req_o <- out$Req_o
  Yield_pr <- out$Yield_pr
  Yield_total <- out$Yield_total
  iter_vec <- out$iter_vec
  SB_fished_mat <- out$SB_fished_mat
  SB_unfished_mat <- out$SB_unfished_mat
  Nspr <- out$Nspr
  SBPR_unfished <- out$SBPR_unfished
  SBPR_fished <- out$SBPR_fished
  SB_age <- out$SB_age
  SB <- out$SB
  SB0 <- out$SB0

  RTMB::REPORT(Fmsy)
  RTMB::REPORT(Req_o)
  RTMB::REPORT(Yield_pr)
  RTMB::REPORT(Yield_total)
  RTMB::REPORT(iter_vec)
  RTMB::REPORT(SB_fished_mat)
  RTMB::REPORT(SB_unfished_mat)
  RTMB::REPORT(Nspr)
  RTMB::REPORT(SBPR_unfished)
  RTMB::REPORT(SBPR_fished)
  RTMB::REPORT(SB_age)
  RTMB::REPORT(SB)
  RTMB::REPORT(SB0)

  return(out$obj_fun)

} # end function

#' Quantities behind \code{\link{local_Fmsy_multipop}} at one trial fishing mortality
#'
#' Same per-recruit and equilibrium calculations as \code{local_Fmsy_multipop}, returned as
#' a list instead of reported, so they can be used inside another objective.
#'
#' @param log_Fmsy Trial fishing mortality for each region on the log scale.
#' @param data Data list, as for \code{local_Fmsy_multipop}.
#'
#' @return A list with \code{obj_fun} (the value \code{local_Fmsy_multipop} returns) and
#'   every quantity it reports.
#'
#' @keywords internal
#' @noRd
local_Fmsy_multipop_quantities <- function(log_Fmsy,
                                             data) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  RTMB::getAll(data, warn = FALSE)

  # an older data list has no rec_model, so default to Beverton-Holt
  if(!exists("rec_model", inherits = FALSE)) rec_model <- 1

  # an older data list has no expm_nsub, so use the exact matrix exponential
  if(!exists("expm_nsub", inherits = FALSE)) expm_nsub <- 0

  # mean recruitment has no stock-recruit curve to maximize yield over, so refuse it here rather
  # than reporting Beverton-Holt numbers
  if(rec_model == 0) stop("rec_model = 0 (mean recruitment) has no stock-recruit curve, so Fmsy is undefined. ",
                          "MSY reference points need rec_model 1 (Beverton-Holt) or 2 (Ricker); use SPR reference points instead.",
                          call. = FALSE)

  # the steps, each season one step unless it is split (move_steps, laid out like Mrate)
  move_steps = data$move_steps
  if(is.null(move_steps)) move_steps = list(seas = seq_len(n_seas), len = rep(1, n_seas), Mrate = Mrate) # each season one step
  ks_spawn = which(move_steps$seas == spawn_seas) # the spawning season's steps

  # an older data list has no use_spawning_movement, so spawning movement applies only with one season
  if(!exists("use_spawning_movement", inherits = FALSE)) use_spawning_movement <- NULL
  homes = spawn_move_on(use_spawning_movement, n_pop, n_seas) # whether fish move onto their spawning grounds

  # exponentitate reference points
  Fmsy = exp(log_Fmsy)

  # helper function to get f by region for a given age and season
  ret_F_by_region <- function(p, age, seas) {
    F_region <- numeric(n_regions)
    for(f in seq_len(dim(fish_sel)[length(dim(fish_sel))])) {
      F_region <- F_region + F_fract_flt[, seas, f] * Fmsy * fish_sel[p, , seas, age, f] * ret_sel[p,, seas, age, f]
    } # end f loop
    return(F_region)
  }

  disc_F_by_region <- function(p, age, seas) {
    F_region <- numeric(n_regions)
    for(f in seq_len(dim(fish_sel)[length(dim(fish_sel))])) {
      F_region <- F_region + F_fract_flt[, seas, f] * Fmsy * fish_sel[p, , seas, age, f] * (1 - ret_sel[p,, seas, age, f]) * dmr[, seas, f]
    } # end f loop
    return(F_region)
  }

  # get landed F
  landed_F_by_region <- function(p, age, seas, is_discard_fleet) {
    F_region <- numeric(n_regions)
    for(f in seq_len(dim(fish_sel)[length(dim(fish_sel))])) {
      if(is_discard_fleet[f] == 0) {
        F_region <- F_region + F_fract_flt[, seas, f] * Fmsy * fish_sel[p, , seas, age, f] * ret_sel[p,, seas, age, f]
      }
    } # end f loop
    return(F_region)
  }

  # set up containers
  SB_age = Nspr = array(0, dim = c(2, n_pop, n_regions, n_regions, n_ages)) # 2 slots in rows, for unfished, and fished at Fmsy
  CAA = array(0, c(n_pop, n_regions, n_regions, n_seas, n_ages)) # catch at age
  Yield_pr = array(0, dim = c(n_pop, n_regions)) # yield by region
  SB_unfished_mat = array(0, dim = c(n_pop, n_regions, n_regions))  # unfished spawning biomass per recruit
  SB_fished_mat   = array(0, dim = c(n_pop, n_regions, n_regions))  # fished spawning biomass per recruit

  # Set up the initial recruits (1 recruit per natal region / area)
  for(p in 1:n_pop) {
    for(o in 1:n_regions) {
      Nspr[1,p,o,o,1] = Nspr[2,p,o,o,1] = sex_ratio_f[p,o] * rec_seas_prop[p,1] * rec_region_prop[p,o]
    } # end o loop
  } # end p loop

  # Loop through, apply movement first, then decrement recruit
  # Loop through ages, projecting each cohort through the full annual cycle
  for(j in 2:(n_ages - 1)){

    # Project age j-1 through all seasons to become age j
    for(seas in 1:n_seas) {
      step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)

      for(p in 1:n_pop) {
        for(o in 1:n_regions) {

          ret_F_a_seas = ret_F_by_region(p, j - 1, seas)
          disc_F_a_seas = disc_F_by_region(p, j - 1, seas)
          landed_F_a_seas = landed_F_by_region(p, j - 1, seas, is_discard_fleet)
          Z_a_seas = natmort[p,,seas,j - 1] * seasdur[seas] + ret_F_a_seas + disc_F_a_seas

          # Get temporary values from origin region
          tmp_unfished = Nspr[1,p,o,,j - 1]
          tmp_fished = Nspr[2,p,o,,j - 1]

          # add in seasonal recruits
          if(seas > 1 && j - 1 == 1) {
            tmp_unfished[o] = tmp_unfished[o] + rec_seas_prop[p,seas] * sex_ratio_f[p,o] * rec_region_prop[p,o]
            tmp_fished[o]   = tmp_fished[o]   + rec_seas_prop[p,seas] * sex_ratio_f[p,o] * rec_region_prop[p,o]
          }

          # Movement operators for this age; non-moving ages get an identity transition
          # and a zero generator, leaving survival unchanged under every move_timing
          if(do_recruits_move == 1 || (do_recruits_move == 0 && j > 2)) {
            tmp_move = Movement[p,,,seas,j - 1]
            tmp_rate = move_steps$Mrate[p,,,step_idx,j - 1]
          } else {
            tmp_move = diag(n_regions)
            tmp_rate = array(0, c(n_regions, n_regions, length(step_idx)))
          }
          Mu_a_seas = natmort[p,,seas,j - 1] * seasdur[seas]

          # Calculate spawning biomass if this is the spawning season
          if(seas == spawn_seas) {

            # Propagate to the spawning point; movement and t_spawn mortality together
            spawn_move = NULL # natal homing, with several populations
            if(homes) spawn_move = sgl_seas_spawning_movement[p,,,j - 1]
            tmp_unfished_spawn = spawn_state(tmp_unfished, tmp_move, Mu_a_seas, tmp_rate, seasdur[seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx], spawn_move = spawn_move)
            tmp_fished_spawn   = spawn_state(tmp_fished, tmp_move, Z_a_seas, tmp_rate, seasdur[seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx], spawn_move = spawn_move)


            for(d in 1:n_regions) {
              SB_age[1,p,o,d,j - 1] = tmp_unfished_spawn[d] * WAA[p,d,spawn_seas,j - 1] * MatAA[p,d,spawn_seas,j - 1]
              SB_age[2,p,o,d,j - 1] = tmp_fished_spawn[d] * WAA[p,d,spawn_seas,j - 1] * MatAA[p,d,spawn_seas,j - 1]
            } # end d loop
          }

          # Catch-at-age, taken where the fish are during the season per move_timing
          CAA[p,o,,seas,j - 1] = catch_at_age(tmp_fished, tmp_move, Z_a_seas, tmp_rate, seasdur[seas],
                                            landed_F_a_seas, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])

          # Apply movement and mortality together, per move_timing
          adv_unfished = advance_seas(tmp_unfished, tmp_move, Mu_a_seas, tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
          adv_fished   = advance_seas(tmp_fished, tmp_move, Z_a_seas, tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])

          if(seas < n_seas) {
            # Within-season mortality, no ageing yet
            Nspr[1,p,o,,j - 1] = adv_unfished
            Nspr[2,p,o,,j - 1] = adv_fished
          } else {
            # Last season, mortality + ageing
            Nspr[1,p,o,,j] = adv_unfished
            Nspr[2,p,o,,j] = adv_fished
          }

        } # end o loop
      } # end p loop

    } # end seas loop
  } # end j loop

  # Advance penultimate age into spawning season
  for(p in 1:n_pop) {

    tmp_unfished = array(Nspr[1, p,,, n_ages - 1], dim = c(n_regions, n_regions))
    tmp_fished   = array(Nspr[2, p,,, n_ages - 1], dim = c(n_regions, n_regions))

    for(o in 1:n_regions) {
      # catch-at-age for the penultimate age. tmp_caa holds this origin cohort's survivors season to
      # season, so each season's catch comes from the fish still alive to be caught in it
      tmp_caa = tmp_fished[o,]
      for(seas in 1:n_seas) {
        step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)
        ret_F_seas = ret_F_by_region(p, n_ages - 1, seas)
        disc_F_seas = disc_F_by_region(p, n_ages - 1, seas)
        landed_F_seas = landed_F_by_region(p, n_ages - 1, seas, is_discard_fleet)
        Z_seas = natmort[p,,seas, n_ages - 1] * seasdur[seas] + ret_F_seas + disc_F_seas
        CAA[p, o,, seas, n_ages - 1] = catch_at_age(tmp_caa, Movement[p,,,seas, n_ages - 1], Z_seas,
                                                    move_steps$Mrate[p,,,step_idx,n_ages - 1], seasdur[seas],
                                                    landed_F_seas, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
        tmp_caa = advance_seas(tmp_caa, Movement[p,,,seas, n_ages - 1], Z_seas,
                               move_steps$Mrate[p,,,step_idx,n_ages - 1], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
      } # end seas loop
    } # end o loop

    if(spawn_seas > 1) {
      for(o in 1:n_regions) {
        for(seas in 1:(spawn_seas - 1)) {
          step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)

          # get mortality
          M_seas = natmort[p,,seas, n_ages - 1] * seasdur[seas]
          ret_F_seas = ret_F_by_region(p, n_ages - 1, seas)
          disc_F_seas = disc_F_by_region(p, n_ages - 1, seas)

          # Apply seasonal movement and mortality together, per move_timing
          tmp_unfished[o,] = advance_seas(tmp_unfished[o,], Movement[p,,,seas, n_ages - 1], M_seas,
                                          move_steps$Mrate[p,,,step_idx,n_ages - 1], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
          tmp_fished[o,]   = advance_seas(tmp_fished[o,], Movement[p,,,seas, n_ages - 1],
                                          M_seas + ret_F_seas + disc_F_seas,
                                          move_steps$Mrate[p,,,step_idx,n_ages - 1], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])

        } # end seas loop
      } # end o loop
    }

    ## Advance penultimate age into spawning biomass / season; t_spawn folded in here
    tmp_unfished_spawn = tmp_unfished
    tmp_fished_spawn = tmp_fished
    Zu_spawn = natmort[p,,spawn_seas, n_ages - 1] * seasdur[spawn_seas]
    Zf_spawn = Zu_spawn + ret_F_by_region(p, n_ages - 1, spawn_seas) + disc_F_by_region(p, n_ages - 1, spawn_seas)
    for(o in 1:n_regions) {
      spawn_move = NULL # natal homing, with several populations
      if(homes) spawn_move = sgl_seas_spawning_movement[p,,, n_ages - 1]
      tmp_unfished_spawn[o,] = spawn_state(tmp_unfished_spawn[o,], Movement[p,,, spawn_seas, n_ages - 1],
                                           Zu_spawn, move_steps$Mrate[p,,,ks_spawn,n_ages - 1],
                                           seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn], spawn_move = spawn_move)
      tmp_fished_spawn[o,]   = spawn_state(tmp_fished_spawn[o,], Movement[p,,, spawn_seas, n_ages - 1],
                                           Zf_spawn, move_steps$Mrate[p,,,ks_spawn,n_ages - 1],
                                           seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn], spawn_move = spawn_move)

    } # end o loop

    # get spawning biomass
    SB_age[1, p,,, n_ages - 1] = t(t(tmp_unfished_spawn) * WAA[p,, spawn_seas, n_ages - 1] *
                                     MatAA[p,, spawn_seas, n_ages - 1])
    SB_age[2, p,,, n_ages - 1] = t(t(tmp_fished_spawn) * WAA[p,, spawn_seas, n_ages - 1] *
                                     MatAA[p,, spawn_seas, n_ages - 1])

    ## Plus group analytical solution
    # Get fishing mortality for penultimate and plus ages
    F_penult = F_plus = matrix(0, n_regions, n_seas)
    for(seas in 1:n_seas) {
      F_penult[, seas] = ret_F_by_region(p, n_ages - 1, seas) + disc_F_by_region(p, n_ages - 1, seas)
      F_plus[, seas]   = ret_F_by_region(p, n_ages,     seas) + disc_F_by_region(p, n_ages,     seas)
    } # end seas loop

    # Build transition matrices
    tmp_trans <- build_plus_group_T(
      M_penult = array(natmort[p,,, n_ages - 1], dim = c(n_regions, n_seas)),
      M_plus = array(natmort[p,,, n_ages], dim = c(n_regions, n_seas)),
      F_penult   = F_penult,
      F_plus     = F_plus,
      Mov_penult = array(Movement[p,,, , n_ages - 1], dim = c(n_regions, n_regions, n_seas)),
      Mov_plus   = array(Movement[p,,, , n_ages],     dim = c(n_regions, n_regions, n_seas)),
      n_regions  = n_regions,
      n_seas     = n_seas,
      seasdur    = seasdur,
      Mrate_penult = array(Mrate[p,,, , n_ages - 1], dim = c(n_regions, n_regions, n_seas)),
      Mrate_plus   = array(Mrate[p,,, , n_ages],     dim = c(n_regions, n_regions, n_seas)),
      move_steps = list(seas = move_steps$seas, len = move_steps$len, # each step's rates
        Mrate_penult = array(move_steps$Mrate[p,,, , n_ages - 1], dim = c(n_regions, n_regions, length(move_steps$len))),
        Mrate_plus = array(move_steps$Mrate[p,,, , n_ages], dim = c(n_regions, n_regions, length(move_steps$len)))),
      move_timing  = move_timing,
      expm_nsub = expm_nsub)

    for(o in 1:n_regions) {
      # Get and input plus group
      plus_group <- solve_plus_group(tmp_trans, Nspr[1, p, o,, n_ages - 1], Nspr[2, p, o,, n_ages - 1], n_regions)
      Nspr[1, p, o,, n_ages] <- plus_group$unfished
      Nspr[2, p, o,, n_ages] <- plus_group$fished
    } # end o loop

    ## Plus group, catch, then advance to spawning season
    tmp_unfished = array(Nspr[1, p,,, n_ages], dim = c(n_regions, n_regions))
    tmp_fished   = array(Nspr[2, p,,, n_ages], dim = c(n_regions, n_regions))

    for(o in 1:n_regions) {
      # Catch-at-age for plus group, taken from this origin cohort's survivors in each season
      tmp_caa = tmp_fished[o,]
      for(seas in 1:n_seas) {
        step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)
        ret_F_seas = ret_F_by_region(p, n_ages,     seas)
        disc_F_seas = disc_F_by_region(p, n_ages,     seas)
        landed_F_seas = landed_F_by_region(p, n_ages, seas, is_discard_fleet)
        Z_seas = natmort[p,,seas, n_ages] * seasdur[seas] + ret_F_seas + disc_F_seas
        CAA[p, o,, seas, n_ages] = catch_at_age(tmp_caa, Movement[p,,,seas, n_ages], Z_seas,
                                                move_steps$Mrate[p,,,step_idx,n_ages], seasdur[seas],
                                                landed_F_seas, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
        tmp_caa = advance_seas(tmp_caa, Movement[p,,,seas, n_ages], Z_seas,
                               move_steps$Mrate[p,,,step_idx,n_ages], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
      } # end seas loop
    } # end o loop

    if(spawn_seas > 1) {
      for(o in 1:n_regions) {
        for(seas in 1:(spawn_seas - 1)) {
          step_idx <- which(move_steps$seas == seas) # the season's steps (one when it is not split)

          # get mortality
          M_seas = natmort[p,,seas, n_ages] * seasdur[seas]
          F_seas = F_plus[, seas]

          # Apply seasonal movement and mortality together, per move_timing
          tmp_unfished[o,] = advance_seas(tmp_unfished[o,], Movement[p,,,seas, n_ages], M_seas,
                                          move_steps$Mrate[p,,,step_idx,n_ages], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
          tmp_fished[o,]   = advance_seas(tmp_fished[o,], Movement[p,,,seas, n_ages], M_seas + F_seas,
                                          move_steps$Mrate[p,,,step_idx,n_ages], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])

        } # end seas loop
      } # end o loop
    }

    ## Plus group spawning biomass; t_spawn mortality folded into spawn_state
    tmp_unfished_spawn = tmp_unfished
    tmp_fished_spawn = tmp_fished
    Zu_spawn_plus = natmort[p,,spawn_seas, n_ages] * seasdur[spawn_seas]
    Zf_spawn_plus = Zu_spawn_plus + F_plus[, spawn_seas]
    for(o in 1:n_regions) {
      spawn_move = NULL # natal homing, with several populations
      if(homes) spawn_move = sgl_seas_spawning_movement[p,,, n_ages]
      tmp_unfished_spawn[o,] = spawn_state(tmp_unfished_spawn[o,], Movement[p,,, spawn_seas, n_ages],
                                           Zu_spawn_plus, move_steps$Mrate[p,,,ks_spawn,n_ages],
                                           seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn], spawn_move = spawn_move)
      tmp_fished_spawn[o,]   = spawn_state(tmp_fished_spawn[o,], Movement[p,,, spawn_seas, n_ages],
                                           Zf_spawn_plus, move_steps$Mrate[p,,,ks_spawn,n_ages],
                                           seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn], spawn_move = spawn_move)

    } # end o loop

    # get spawning biomass
    SB_age[1, p,,, n_ages] = t(t(tmp_unfished_spawn) * WAA[p,, spawn_seas, n_ages] *
                                 MatAA[p,, spawn_seas, n_ages])
    SB_age[2, p,,, n_ages] = t(t(tmp_fished_spawn) * WAA[p,, spawn_seas, n_ages] *
                                 MatAA[p,, spawn_seas, n_ages])
  } # end p loop

  # Determine equilibrium recruitment for destination region
  # parse out and compute unfished and fished spawning biomass per recruit
  for(p in 1:n_pop) {
    for(o in 1:n_regions) {
      for(d in 1:n_regions) {
        SB_unfished_mat[p, o, d] = sum(SB_age[1, p, o, d, ])  # unfished
        SB_fished_mat[p, o, d]   = sum(SB_age[2, p, o, d, ])  # fished at Fmsy
      } # end d loop
    } # end o loop
  } # end p loop

  # Sum over origins to get total SBPR at each destination by population
  SBPR_fished   <- matrix(0, n_pop, n_regions)  # [p, d]
  SBPR_unfished <- matrix(0, n_pop, n_regions)  # [p, d]
  for(p in 1:n_pop) {
    for(d in 1:n_regions) {
      SBPR_fished[p, d]   <- sum(SB_fished_mat[p,, d])
      SBPR_unfished[p, d] <- sum(SB_unfished_mat[p,, d])
    } # end d loop
  } # end p loop

  # Virgin effective SSB at each pop's natal region
  # divide stray contributions by n_pop_in_region to preserve mass balance
  eff_SSB0_virgin = rep(0, n_pop)
  for(p2 in 1:n_pop) {
    r = natal_region[p2]
    for(p in 1:n_pop) {
      stray_scale = if(p == p2) 1 else stray_rate[p] / n_pop_in_region[r]
      eff_SSB0_virgin[p2] = eff_SSB0_virgin[p2] + stray_scale * SBPR_unfished[p, r] * R0[p]
    } # end p loop
  } # end p2 loop

  h_p <- h[cbind(1:n_pop, natal_region)]   # steepness at each population's natal region

  # define initial guess to solve for equilibrium recruitment from origin region
  Req_o <- R0

  for(nit in seq_len(newton_steps)) {

    # Effective fished SSB at each pop's natal region
    # divide stray contributions by n_pop_in_region to preserve mass balance
    eff_SSB_fished <- rep(0, n_pop)
    for(p2 in 1:n_pop) {
      r <- natal_region[p2]
      for(p in 1:n_pop) {
        stray_scale <- if(p == p2) 1 else stray_rate[p] / n_pop_in_region[r]
        eff_SSB_fished[p2] <- eff_SSB_fished[p2] + stray_scale * SBPR_fished[p, r] * Req_o[p]
      } # end p loop
    } # end p2 loop

    # BH equilibrium total recruitment per pop
    g_vec <- equil_rec_ssb(eff_SSB_fished, eff_SSB0_virgin, R0, h_p, rec_model)

    # find values of origin recruitment consistent w/ destination recruitment such that pop'n is in equilibrium
    iter_vec = Req_o - g_vec

    # Jacobian: dg/deff = (A*B) / (B + C*x)^2, then chain rule through eff_SSB_fished
    dg_deff <- equil_rec_ssb_deriv(eff_SSB_fished, eff_SSB0_virgin, R0, h_p, rec_model)
    J <- diag(n_pop)
    for(p2 in 1:n_pop) {
      r <- natal_region[p2]
      for(p in 1:n_pop) {
        stray_scale <- if(p == p2) 1 else stray_rate[p] / n_pop_in_region[r]
        J[p2, p] <- J[p2, p] - dg_deff[p2] * stray_scale * SBPR_fished[p, r]
      } # end p loop
    } # end p2 loop
    Req_o <- Req_o - solve(J, iter_vec) # newton raphson update

  } # end newton steps

  # get destination region yield
  for(d in 1:n_regions) {
    for(p in 1:n_pop) {
      tmp <- 0
      for(seas in 1:n_seas) {
        for(o in 1:n_regions) {
          tmp <- tmp + sum(CAA[p, o, d, seas, ] * WAA[p, d, seas, ]) * rec_region_prop[p, o] * Req_o[p]
        } # end o loop
      } # end seas loop
      Yield_pr[p,d] <- tmp
    } # end p loop
  } # end d loop

  # Get spawning biomass per recruit summed across origins (SBPR already sums origins in SBPR_fished/unfished)
  SB  <- matrix(0, n_pop, n_regions)
  SB0 <- matrix(0, n_pop, n_regions)
  for(p in 1:n_pop) {
    for(r in 1:n_regions) {
      SB[p, r]  <- SBPR_fished[p, r]
      SB0[p, r] <- SBPR_unfished[p, r]
    } # end r loop
  } # end p loop

  # maximize total yield
  Yield_total = sum(Yield_pr)
  obj_fun = -Yield_total
  return(list(obj_fun = obj_fun,
              Fmsy = Fmsy,
              Req_o = Req_o,
              Yield_pr = Yield_pr,
              Yield_total = Yield_total,
              iter_vec = iter_vec,
              SB_fished_mat = SB_fished_mat,
              SB_unfished_mat = SB_unfished_mat,
              Nspr = Nspr,
              SBPR_unfished = SBPR_unfished,
              SBPR_fished = SBPR_fished,
              SB_age = SB_age,
              SB = SB,
              SB0 = SB0))

} # end function
