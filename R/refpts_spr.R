# Stage 3 of 3: post fit
#
# Spawning biomass per recruit solvers, with single_region_SPR for one region at a time and global_SPR for a
# single fishing mortality shared across regions.

#' SPR reference point objective for a single-region model
#'
#' Computes spawning biomass per recruit, unfished and fished at a trial fishing mortality
#' \eqn{F_x}, and returns \eqn{(SPR - SPR_x)^2}, which is minimized to find
#' \eqn{F_{SPR_x}}. Multiple populations are linked through stray rates, but there is no
#' movement. Fishing mortality includes the retained catch and the fraction \code{dmr} of
#' discards that die.
#'
#' @param pars Parameter list with \code{log_F_x}, the trial fishing mortality on the log
#'   scale.
#' @param data Data list built by \code{\link{Get_Reference_Points}} for one region, with
#'   the dimensions, season timing (\code{seasdur}, \code{spawn_seas}, \code{t_spawn}),
#'   fleet F fractions (\code{F_fract_flt}), female selectivity and retention
#'   (\code{fish_sel}, \code{ret_sel}), discard mortality (\code{dmr}), \code{natmort},
#'   \code{WAA}, \code{MatAA}, \code{sex_ratio_f}, \code{rec_seas_prop}, the stray inputs
#'   (\code{stray_rate}, \code{natal_region}, \code{n_pop_in_region}) and the target
#'   \code{SPR_x}.
#'
#' @return \eqn{(SPR - SPR_x)^2}, which is zero at \eqn{F = F_{SPR_x}}.
#'
#' @seealso \code{\link{Get_Reference_Points}}
#' @keywords internal
#' @import RTMB

# Single Region SPR ---------------------------------------------------------

single_region_SPR <- function(pars, data) {

  out <- single_region_SPR_quantities(pars$log_F_x, data)

  SB_age <- out$SB_age
  Nspr <- out$Nspr
  effective_SB0 <- out$effective_SB0
  effective_SB <- out$effective_SB
  F_x <- out$F_x
  SB <- out$SB
  SB0 <- out$SB0

  RTMB::REPORT(SB_age)
  RTMB::REPORT(Nspr)
  RTMB::REPORT(effective_SB0)
  RTMB::REPORT(effective_SB)
  RTMB::REPORT(F_x)
  RTMB::REPORT(SB)
  RTMB::REPORT(SB0)

  return(out$obj_fun)

} # end function

#' Quantities behind \code{\link{single_region_SPR}} at one trial fishing mortality
#'
#' Same per-recruit calculations as \code{single_region_SPR}, returned as a list instead of
#' reported, so they can be used inside another objective.
#'
#' @param log_F_x Trial fishing mortality on the log scale.
#' @param data Data list, as for \code{single_region_SPR}.
#'
#' @return A list with \code{obj_fun} (the value \code{single_region_SPR} returns) and every
#'   quantity it reports.
#'
#' @keywords internal
#' @noRd
single_region_SPR_quantities <- function(log_F_x, data) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  RTMB::getAll(data, warn = FALSE)

  F_x = exp(log_F_x) # Exponentiate reference point
  SB_age = Nspr = array(0, dim = c(2, n_pop, n_ages)) # 2 slots in rows, for unfished, and fished at F_x

  # Set up the initial recruits
  for(p in 1:n_pop) {
    Nspr[, p, 1] <- sex_ratio_f[p] * rec_seas_prop[p, 1] * get_settle_scale(natmort[p,1,1], seasdur[1], data$rec_settle_frac[p,1])
  } # end p loop

  # annual total, read by the plus group series which steps a whole year
  natmort_annual = collapse_natmort_annual(natmort, seasdur, seas_dim = 2)

  ## Loop through ages
  for(p in 1:n_pop) {
    for(j in 2:(n_ages - 1)) {
      for(seas in 1:n_seas) {

        # compute mortality
        F_seas = sum(F_fract_flt[seas, ] * F_x * fish_sel[p,seas,j - 1, ] * ret_sel[p,seas,j - 1,]) + # retained F
          sum(F_fract_flt[seas, ] * F_x * fish_sel[p,seas,j - 1, ] * (1 - ret_sel[p,seas,j - 1,]) * dmr[seas,]) # discard F
        M_seas = natmort[p,seas, j - 1] * seasdur[seas]
        Z_seas = F_seas + M_seas

        # get recruits out
        tmp_unfished = Nspr[1,p, j - 1]
        tmp_fished   = Nspr[2,p, j - 1]

        # add in seasonal recruits
        if(seas > 1 && j - 1 == 1) {
          add_rec = rec_seas_prop[p,seas] * sex_ratio_f[p] * get_settle_scale(natmort[p,seas,1], seasdur[seas], data$rec_settle_frac[p,seas])
          tmp_unfished = tmp_unfished + add_rec
          tmp_fished = tmp_fished   + add_rec
        }

        ## Spawning biomass
        if(seas == spawn_seas) {
          SB_age[1, p, j - 1] = tmp_unfished * WAA[p, spawn_seas, j - 1] *
            MatAA[p, spawn_seas, j - 1] * exp(-t_spawn * M_seas)
          SB_age[2, p, j - 1] = tmp_fished * WAA[p, spawn_seas, j - 1] *
            MatAA[p, spawn_seas, j - 1] * exp(-t_spawn * Z_seas)
        }

        ## Mortality and ageing
        if(seas < n_seas) { # Within season mortality
          Nspr[1, p, j - 1] = tmp_unfished * exp(-M_seas)
          Nspr[2, p, j - 1] = tmp_fished * exp(-Z_seas)
        } else {
          # Ageing
          Nspr[1, p,  j] = tmp_unfished * exp(-M_seas)
          Nspr[2, p,  j] = tmp_fished * exp(-Z_seas)
        }

      } # end seas loop
    } # end j loop
  } # end p loop

  # Advance penultimate age to spawning season
  tmp_unfished = Nspr[1,,n_ages - 1]
  tmp_fished = Nspr[2,,n_ages - 1]

  if(spawn_seas > 1) {
    for(p in 1:n_pop) {
      for(seas in 1:(spawn_seas - 1)) {

        # Apply seasonal mortality
        tmp_unfished[p] = tmp_unfished[p] * exp(-(natmort[p,seas,n_ages - 1] * seasdur[seas]))
        tmp_fished[p] = tmp_fished[p] * exp(-(natmort[p,seas,n_ages - 1] * seasdur[seas] +
                                                sum(F_fract_flt[seas,] * F_x * fish_sel[p,seas,n_ages - 1,] * ret_sel[p,seas,n_ages - 1, ]) +
                                                sum(F_fract_flt[seas,] * F_x * fish_sel[p,seas,n_ages - 1,] * (1 - ret_sel[p,seas,n_ages - 1, ]) * dmr[seas,])))
      } # end seas loop
    } # end p loop
  }

  # Get spawning biomass of penultimate age
  for(p in 1:n_pop) {
    SB_age[1, p, n_ages - 1] = tmp_unfished[p] * WAA[p,spawn_seas, n_ages - 1] * MatAA[p,spawn_seas, n_ages - 1] *
      exp(-t_spawn * natmort[p,spawn_seas,n_ages - 1] * seasdur[spawn_seas])
    SB_age[2, p, n_ages - 1] = tmp_fished[p] * WAA[p,spawn_seas, n_ages - 1] * MatAA[p,spawn_seas, n_ages - 1] *
      exp(-t_spawn * (natmort[p,spawn_seas,n_ages - 1] * seasdur[spawn_seas] +
                        sum(F_fract_flt[spawn_seas,] * F_x * fish_sel[p,spawn_seas,n_ages - 1,] * ret_sel[p,spawn_seas,n_ages - 1, ]) +
                        sum(F_fract_flt[spawn_seas,] * F_x * fish_sel[p,spawn_seas,n_ages - 1,] * (1 - ret_sel[p,spawn_seas,n_ages - 1, ]) * dmr[spawn_seas,])))
  } # end p loop

  # Plus group (scalar, no movement)
  for(p in 1:n_pop) {
    F_annual_penult = 0
    F_annual_plus = 0
    for(seas in 1:n_seas) {
      F_annual_penult = F_annual_penult + sum(F_fract_flt[seas,] * F_x * fish_sel[p,seas,n_ages - 1,] * ret_sel[p,seas,n_ages - 1,]) +
        sum(F_fract_flt[seas, ] * F_x * fish_sel[p,seas,n_ages - 1, ] * (1 - ret_sel[p,seas,n_ages - 1,]) * dmr[seas,])
      F_annual_plus = F_annual_plus + sum(F_fract_flt[seas,] * F_x * fish_sel[p,seas,n_ages,] * ret_sel[p,seas,n_ages,]) +
        sum(F_fract_flt[seas, ] * F_x * fish_sel[p,seas,n_ages, ] * (1 - ret_sel[p,seas,n_ages,]) * dmr[seas,])
    } # end seas loop
    M_penult = natmort_annual[p,n_ages - 1]
    M_plus = natmort_annual[p,n_ages]
    Nspr[1,p,n_ages] = Nspr[1,p,n_ages - 1] * exp(-M_penult) / (1 - exp(-M_plus))
    Nspr[2,p,n_ages] = Nspr[2,p,n_ages - 1] * exp(-(M_penult + F_annual_penult)) / (1 - exp(-(M_plus + F_annual_plus)))
  } # end p loop

  # Advance plus group to spawning season
  tmp_unfished = Nspr[1,,n_ages]
  tmp_fished = Nspr[2,,n_ages]

  if(spawn_seas > 1) {
    for(p in 1:n_pop) {
      for(seas in 1:(spawn_seas - 1)) {

        # Apply seasonal mortality
        tmp_unfished[p] = tmp_unfished[p] * exp(-(natmort[p,seas,n_ages] * seasdur[seas]))
        tmp_fished[p] = tmp_fished[p] * exp(-(natmort[p,seas,n_ages] * seasdur[seas] +
                                                sum(F_fract_flt[seas,] * F_x * fish_sel[p,seas,n_ages,] * ret_sel[p,seas,n_ages, ]) +
                                                sum(F_fract_flt[seas,] * F_x * fish_sel[p,seas,n_ages,] * (1 - ret_sel[p,seas,n_ages, ]) * dmr[seas,])))

      } # end seas loop
    } # end p loop
  }

  ## Plus group spawning biomass
  for(p in 1:n_pop) {
    SB_age[1,p,n_ages] = tmp_unfished[p] * WAA[p,spawn_seas, n_ages] * MatAA[p,spawn_seas, n_ages] *
      exp(-t_spawn * natmort[p,spawn_seas,n_ages] * seasdur[spawn_seas])
    SB_age[2,p,n_ages] = tmp_fished[p] * WAA[p,spawn_seas, n_ages] * MatAA[p,spawn_seas, n_ages] *
      exp(-t_spawn * (natmort[p,spawn_seas,n_ages] * seasdur[spawn_seas] +
                        sum(F_fract_flt[spawn_seas,] * F_x * fish_sel[p,spawn_seas,n_ages,] * ret_sel[p,spawn_seas,n_ages, ]) +
                        sum(F_fract_flt[spawn_seas,] * F_x * fish_sel[p,spawn_seas,n_ages,] * (1 - ret_sel[p,spawn_seas,n_ages, ]) * dmr[spawn_seas,])))
  } # end p loop

  # Get effective SB after straying
  effective_SB = array(0, n_pop)
  effective_SB0 = array(0, n_pop)

  # Get spawning biomass per recruit by population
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

  # Get spawning biomass per recruit to get spawning potential ratio
  SPR = sum(effective_SB) / sum(effective_SB0)
  if(!is.null(data$pop_rec_prop)) SPR = sum(data$pop_rec_prop * SB) / sum(data$pop_rec_prop * SB0) # one stock, each population weighted by its recruits
  sprpen =  (SPR - SPR_x)^2

  return(list(obj_fun = sprpen,
              SB_age = SB_age,
              Nspr = Nspr,
              effective_SB0 = effective_SB0,
              effective_SB = effective_SB,
              F_x = F_x,
              SB = SB,
              SB0 = SB0))

} # end function

# Global SPR ----------------------------------------------------------------

#' SPR reference point objective for a spatial model
#'
#' Computes spawning biomass per recruit across regions and seasons with movement, using one
#' trial fishing mortality \eqn{F_x} shared across regions (scaled by each region's fleet F
#' fractions and selectivity), and returns \eqn{(SPR - SPR_x)^2}. When \code{n_pop > 1},
#' the effective spawning biomass at each natal region includes strays from the other
#' populations. The plus group is solved with \code{\link{build_plus_group_T}} and
#' \code{\link{solve_plus_group}}.
#'
#' @param pars Parameter list with \code{log_F_x}, the trial fishing mortality on the log
#'   scale.
#' @param data Data list built by \code{\link{Get_Reference_Points}}, with the same inputs
#'   as \code{\link{single_region_SPR}} but by region, plus \code{Movement}, \code{Mrate},
#'   \code{move_timing}, \code{expm_nsub}, \code{do_recruits_move}, \code{rec_region_prop}
#'   and \code{sgl_seas_spawning_movement}, applied when \code{\link{spawn_move_on}} is true
#'   for the list's \code{use_spawning_movement}.
#'
#' @return \eqn{(SPR - SPR_x)^2}, which is zero at \eqn{F = F_{SPR_x}}.
#'
#' @keywords internal
#' @import RTMB
global_SPR <- function(pars,
                         data
) {

  out <- global_SPR_quantities(pars$log_F_x, data)

  SPR <- out$SPR
  effective_SB0 <- out$effective_SB0
  effective_SB <- out$effective_SB
  F_x <- out$F_x
  SB <- out$SB
  SB0 <- out$SB0
  Nspr <- out$Nspr
  SB_age <- out$SB_age

  RTMB::REPORT(SPR)
  RTMB::REPORT(effective_SB0)
  RTMB::REPORT(effective_SB)
  RTMB::REPORT(F_x)
  RTMB::REPORT(SB)
  RTMB::REPORT(SB0)
  RTMB::REPORT(Nspr)
  RTMB::REPORT(SB_age)

  return(out$obj_fun)

} # end function

#' Quantities behind \code{\link{global_SPR}} at one trial fishing mortality
#'
#' Same per-recruit calculations as \code{global_SPR}, returned as a list instead of
#' reported, so they can be used inside another objective.
#'
#' @param log_F_x Trial fishing mortality on the log scale.
#' @param data Data list, as for \code{global_SPR}.
#'
#' @return A list with \code{obj_fun} (the value \code{global_SPR} returns) and every
#'   quantity it reports.
#'
#' @keywords internal
#' @noRd
global_SPR_quantities <- function(log_F_x,
                                    data) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  RTMB::getAll(data, warn = FALSE)

  # a season's rates, or its steps' rates in order when seasons are split into steps (laid out like Mrate)
  move_steps = data$move_steps
  if(is.null(move_steps)) move_steps = list(seas = seq_len(n_seas), len = rep(1, n_seas), Mrate = Mrate) # each season one step
  ks_spawn = which(move_steps$seas == spawn_seas) # the spawning season's steps

  # an older data list has no expm_nsub, so use the exact matrix exponential
  if(!exists("expm_nsub", inherits = FALSE)) expm_nsub <- 0

  # an older data list has no use_spawning_movement, so spawning movement applies only with one season
  if(!exists("use_spawning_movement", inherits = FALSE)) use_spawning_movement <- NULL
  homes = spawn_move_on(use_spawning_movement, n_pop, n_seas) # whether fish move onto their spawning grounds

  F_x = exp(log_F_x) # Exponentiate reference points

  # helper function to get retained f by region for a given age and season
  ret_F_by_region <- function(p, age, seas) {
    F_region <- numeric(n_regions)
    for(f in seq_len(dim(fish_sel)[length(dim(fish_sel))])) {
      F_region <- F_region + (F_fract_flt[, seas, f] * F_x * fish_sel[p, , seas, age, f] * ret_sel[p,,seas,age,f])
    } # end f loop
    return(F_region)
  }

  # helper function to get discarded f by region for a given age and season
  disc_F_by_region <- function(p, age, seas) {
    F_region <- numeric(n_regions)
    for(f in seq_len(dim(fish_sel)[length(dim(fish_sel))])) {
      F_region <- F_region + (F_fract_flt[, seas, f] * F_x * fish_sel[p, , seas, age, f] * (1 - ret_sel[p,,seas,age,f]) * dmr[, seas, f])
    } # end f loop
    return(F_region)
  }

  SB_age = Nspr = array(0, dim = c(2, n_pop, n_regions, n_ages)) # 2 slots in rows, for unfished, and fished at Fmsy

  # Set up the initial recruits
  for(p in 1:n_pop) {
    Nspr[2,p,,1] = Nspr[1,p,,1] = rec_region_prop[p,] * sex_ratio_f[p,] * rec_seas_prop[p,1] *
      get_settle_scale(natmort[p,,1,1], seasdur[1], data$rec_settle_frac[p,1])
  } # end p loop

  ## Loop through ages
  for(p in 1:n_pop) {
    for(j in 2:(n_ages - 1)) {
      for(seas in 1:n_seas) {
        step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)

        # get mortality
        ret_F_seas = ret_F_by_region(p,j - 1, seas)
        disc_F_seas = disc_F_by_region(p,j - 1, seas)
        M_seas = natmort[p,,seas, j - 1] * seasdur[seas]
        Z_seas = ret_F_seas + M_seas + disc_F_seas

        # extract out quantities
        tmp_unfished = Nspr[1,p,, j - 1]
        tmp_fished = Nspr[2,p,, j - 1]

        # add in seasonal recruits
        if(seas > 1 && j - 1 == 1) {
          add = rec_seas_prop[p, seas] * sex_ratio_f[p, ] * rec_region_prop[p, ] *
            get_settle_scale(natmort[p,,seas,1], seasdur[seas], data$rec_settle_frac[p,seas])
          tmp_unfished = tmp_unfished + add
          tmp_fished = tmp_fished + add
        }

        ## movement operators for this age. ages that do not move get an identity transition and a
        ## zero generator, which leaves survival unchanged under every move_timing
        if(do_recruits_move == 1 || (do_recruits_move == 0 && j > 2)) {
          tmp_move = Movement[p,,,seas, j - 1]
          tmp_rate = move_steps$Mrate[p,,,step_idx,j - 1]
        } else {
          tmp_move = diag(n_regions)
          tmp_rate = array(0, c(n_regions, n_regions, length(step_idx)))
        }

        ## Spawning biomass
        if(seas == spawn_seas) {

          # Propagate to the spawning point; movement and t_spawn mortality are applied
          # together so the spawning location is consistent with move_timing.
          spawn_move = NULL # natal homing, with several populations
          if(homes) spawn_move = sgl_seas_spawning_movement[p,,,j - 1]
          tmp_unfished_spawn = spawn_state(tmp_unfished, tmp_move, M_seas, tmp_rate, seasdur[seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx], spawn_move = spawn_move)
          tmp_fished_spawn   = spawn_state(tmp_fished,   tmp_move, Z_seas, tmp_rate, seasdur[seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx], spawn_move = spawn_move)


          # Get spawning biomass per recruit
          SB_age[1,p,, j - 1] = tmp_unfished_spawn * WAA[p,, spawn_seas, j - 1] * MatAA[p,, spawn_seas, j - 1]
          SB_age[2,p,, j - 1] = tmp_fished_spawn * WAA[p,, spawn_seas, j - 1] * MatAA[p,, spawn_seas, j - 1]

        }

        ## Movement, mortality and ageing
        adv_unfished = advance_seas(tmp_unfished, tmp_move, M_seas, tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
        adv_fished   = advance_seas(tmp_fished,   tmp_move, Z_seas, tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])

        if(seas < n_seas) { # Within season mortality
          Nspr[1,p,, j - 1] = adv_unfished
          Nspr[2,p,, j - 1] = adv_fished
        } else {
          # Ageing
          Nspr[1,p,, j] = adv_unfished
          Nspr[2,p,, j] = adv_fished
        }
      } # end seas loop
    } # end j loop
  } # end p loop

  # Advance penultimate age into spawning season
  tmp_unfished = array(Nspr[1,,,n_ages - 1], dim = c(n_pop, n_regions))
  tmp_fished = array(Nspr[2,,,n_ages - 1], dim = c(n_pop, n_regions))

  if(spawn_seas > 1) {
    for(p in 1:n_pop) {
      for(seas in 1:(spawn_seas - 1)) {
        step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)

        # Get mortality
        M_seas = natmort[p,,seas,n_ages - 1] * seasdur[seas]
        ret_F_seas = ret_F_by_region(p, n_ages - 1, seas)
        disc_F_seas = disc_F_by_region(p, n_ages - 1, seas)

        # Apply seasonal movement and mortality together, per move_timing
        tmp_unfished[p,] = advance_seas(tmp_unfished[p,], Movement[p,,,seas,n_ages - 1],
                                        M_seas, move_steps$Mrate[p,,,step_idx,n_ages - 1], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
        tmp_fished[p,]   = advance_seas(tmp_fished[p,], Movement[p,,,seas,n_ages - 1],
                                        M_seas + ret_F_seas + disc_F_seas,
                                        move_steps$Mrate[p,,,step_idx,n_ages - 1], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])

      } # end seas loop
    } # end p loop
  }

  ## Advance penultimate age into spawning biomass / season
  tmp_unfished_spawn = tmp_unfished
  tmp_fished_spawn = tmp_fished
  for(p in 1:n_pop) {
    # Propagate to the spawning point; t_spawn mortality is folded in here rather than
    # applied to SB_age below, so that continuous movement can redistribute spawners.
    Zu_spawn = natmort[p,,spawn_seas, n_ages - 1] * seasdur[spawn_seas]
    Zf_spawn = Zu_spawn + ret_F_by_region(p, n_ages - 1, spawn_seas) + disc_F_by_region(p, n_ages - 1, spawn_seas)
    spawn_move = NULL # natal homing, with several populations
    if(homes) spawn_move = sgl_seas_spawning_movement[p,,,n_ages - 1]
    tmp_unfished_spawn[p,] = spawn_state(tmp_unfished_spawn[p,], Movement[p,,, spawn_seas, n_ages - 1],
                                         Zu_spawn, move_steps$Mrate[p,,,ks_spawn,n_ages - 1], seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn], spawn_move = spawn_move)
    tmp_fished_spawn[p,]   = spawn_state(tmp_fished_spawn[p,], Movement[p,,, spawn_seas, n_ages - 1],
                                         Zf_spawn, move_steps$Mrate[p,,,ks_spawn,n_ages - 1], seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn], spawn_move = spawn_move)

  } # end p loop

  for(p in 1:n_pop) {
    SB_age[1,p,, n_ages - 1] = tmp_unfished_spawn[p,] * WAA[p,, spawn_seas, n_ages - 1] * MatAA[p,, spawn_seas, n_ages - 1]
    SB_age[2,p,, n_ages - 1] = tmp_fished_spawn[p,] * WAA[p,, spawn_seas, n_ages - 1] * MatAA[p,, spawn_seas, n_ages - 1]
  } # end p loop

  ## Plus group analytical solution
  for(p in 1:n_pop) {

    F_penult = F_plus = matrix(0, n_regions, n_seas)
    for(seas in 1:n_seas) {
      F_penult[,seas] = ret_F_by_region(p, n_ages - 1, seas) + disc_F_by_region(p, n_ages - 1, seas)
      F_plus[,seas] = ret_F_by_region(p, n_ages, seas) + disc_F_by_region(p, n_ages, seas)
    } # end seas loop

    tmp_trans <- build_plus_group_T(
      M_penult = array(natmort[p,,, n_ages - 1], dim = c(n_regions, n_seas)),
      M_plus = array(natmort[p,,, n_ages], dim = c(n_regions, n_seas)),
      F_penult   = F_penult,
      F_plus     = F_plus,
      Mov_penult = array(Movement[p,,,, n_ages - 1], dim = c(n_regions, n_regions, n_seas)),
      Mov_plus   = array(Movement[p,,,, n_ages], dim = c(n_regions, n_regions, n_seas)),
      n_regions  = n_regions,
      n_seas = n_seas,
      seasdur = seasdur,
      Mrate_penult = array(Mrate[p,,,, n_ages - 1], dim = c(n_regions, n_regions, n_seas)),
      Mrate_plus   = array(Mrate[p,,,, n_ages], dim = c(n_regions, n_regions, n_seas)),
      move_steps = list(seas = move_steps$seas, len = move_steps$len, # each step's rates
        Mrate_penult = array(move_steps$Mrate[p,,,, n_ages - 1], dim = c(n_regions, n_regions, length(move_steps$len))),
        Mrate_plus = array(move_steps$Mrate[p,,,, n_ages], dim = c(n_regions, n_regions, length(move_steps$len)))),
      move_timing = move_timing,
      expm_nsub = expm_nsub
    )

    plus_group <- solve_plus_group(tmp_trans, Nspr[1, p,, n_ages - 1], Nspr[2, p,, n_ages - 1], n_regions)
    Nspr[1, p,, n_ages] <- plus_group$unfished
    Nspr[2, p,, n_ages] <- plus_group$fished
  } # end p loop


  ## Plus group, advance to spawning season
  tmp_unfished = array(Nspr[1,,,n_ages], dim = c(n_pop, n_regions))
  tmp_fished = array(Nspr[2,,,n_ages], dim = c(n_pop, n_regions))

  if(spawn_seas > 1) {
    for(p in 1:n_pop) {
      for(seas in 1:(spawn_seas - 1)) {
        step_idx <- which(move_steps$seas == seas) # the season's steps (one when it is not split)
        F_seas_plus = ret_F_by_region(p, n_ages, seas) + disc_F_by_region(p, n_ages, seas)
        M_seas_plus = natmort[p,,seas,n_ages] * seasdur[seas]
        tmp_unfished[p,] = advance_seas(tmp_unfished[p,], Movement[p,,,seas,n_ages],
                                        M_seas_plus, move_steps$Mrate[p,,,step_idx,n_ages], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
        tmp_fished[p,]   = advance_seas(tmp_fished[p,], Movement[p,,,seas,n_ages],
                                        M_seas_plus + F_seas_plus,
                                        move_steps$Mrate[p,,,step_idx,n_ages], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
      } # end seas loop
    } # end p loop
  }

  # Extract temporary variables out
  tmp_unfished_spawn = tmp_unfished
  tmp_fished_spawn = tmp_fished

  ## Plus group spawning biomass
  for(p in 1:n_pop) {
    # As for the penultimate age, t_spawn mortality is folded into the propagation
    # so that continuous movement can redistribute spawners before spawning.
    Zu_spawn_plus = natmort[p,,spawn_seas,n_ages] * seasdur[spawn_seas]
    Zf_spawn_plus = Zu_spawn_plus + ret_F_by_region(p, n_ages, spawn_seas) + disc_F_by_region(p, n_ages, spawn_seas)
    spawn_move = NULL # natal homing, with several populations
    if(homes) spawn_move = sgl_seas_spawning_movement[p,,,n_ages]
    tmp_unfished_spawn[p,] = spawn_state(tmp_unfished_spawn[p,], Movement[p,,, spawn_seas, n_ages],
                                         Zu_spawn_plus, move_steps$Mrate[p,,,ks_spawn,n_ages], seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn], spawn_move = spawn_move)
    tmp_fished_spawn[p,]   = spawn_state(tmp_fished_spawn[p,], Movement[p,,, spawn_seas, n_ages],
                                         Zf_spawn_plus, move_steps$Mrate[p,,,ks_spawn,n_ages], seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn], spawn_move = spawn_move)

  } # end p loop

  # Get spawning biomass per recruit
  for(p in 1:n_pop) {
    SB_age[1,p,,n_ages] = tmp_unfished_spawn[p,] * WAA[p,,spawn_seas,n_ages] * MatAA[p,,spawn_seas,n_ages]
    SB_age[2,p,,n_ages] = tmp_fished_spawn[p,] * WAA[p,,spawn_seas,n_ages] * MatAA[p,,spawn_seas,n_ages]
  } # end p loop

  # Get effective SB after straying
  effective_SB = array(0, dim = n_pop)
  effective_SB0 = array(0, dim = n_pop)
  SB = apply(SB_age[2,,,,drop = FALSE], 2:3, sum)
  SB0 = apply(SB_age[1,,,,drop = FALSE], 2:3, sum)

  # accumulate effective SSB at each population's natal region across all source populations,
  # dividing by n_pop_in_region to preserve mass balance when populations share a natal region
  for(p2 in 1:n_pop) {
    r <- natal_region[p2]
    for(p in 1:n_pop) {
      stray_scale <- if(p == p2) 1 else stray_rate[p] / n_pop_in_region[r]
      effective_SB[p2]  <- effective_SB[p2]  + stray_scale * SB[p,  r]
      effective_SB0[p2] <- effective_SB0[p2] + stray_scale * SB0[p, r]
    } # end p loop
  } # end p2 loop

  # Get spawning biomass per recruit to get spawning potential ratio
  SPR = if(n_pop == 1) sum(SB) / sum(SB0) else sum(effective_SB) / sum(effective_SB0)
  if(!is.null(data$pop_rec_prop)) SPR = sum(data$pop_rec_prop * SB) / sum(data$pop_rec_prop * SB0) # one stock, each population weighted by its recruits
  sprpen = (SPR - SPR_x)^2
  return(list(obj_fun = sprpen,
              SPR = SPR,
              effective_SB0 = effective_SB0,
              effective_SB = effective_SB,
              F_x = F_x,
              SB = SB,
              SB0 = SB0,
              Nspr = Nspr,
              SB_age = SB_age))

} # end function
