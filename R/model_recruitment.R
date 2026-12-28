# Stage 2 of 3: objective function
#
# Deterministic recruitment, mean or Beverton Holt, apportioned across regions and seasons. Beverton
# Holt solves unfished spawning biomass per recruit here, stepping through model_transition.R.

#' Scale recruits up to the start of the season they settle in
#'
#' Recruits that settle partway through a season enter the numbers at age at its start.
#' They are scaled up by the natural mortality between the start of the season and
#' settlement, so natural mortality alone brings them back to the number that settle.
#'
#' @param natmort_rec Natural mortality of the first age in the season, rate per year.
#' @param seasdur Duration of the season, fraction of a year.
#' @param rec_settle_frac Fraction of the season elapsed at settlement. \code{NULL} is the
#'   start of the season.
#'
#' @return The scalar on the recruits, with the length of \code{natmort_rec}, or \code{1}
#'   when \code{rec_settle_frac} is \code{NULL}.
#'
#' @keywords internal
get_settle_scale <- function(natmort_rec, seasdur, rec_settle_frac) {
  if(is.null(rec_settle_frac)) return(1)
  return(exp(natmort_rec * seasdur * rec_settle_frac))
} # end function

#' Seasonal proportions of recruitment in every year
#'
#' Seasonal proportions in each year, from the proportions by season and their deviations.
#' Each proportion is multiplied by \eqn{\exp(\epsilon)}, with no deviation for the first
#' season, and the products are divided by their sum. A season with no recruits stays at zero.
#'
#' @param rec_seas_prop Seasonal proportions \code{[n_pop x n_seas]}, or already by year
#'   \code{[n_pop x n_yrs x n_seas]}.
#' @param n_yrs Number of years.
#' @param rec_seas_prop_devs Deviations \code{[n_pop x n_yrs x (n_seas - 1)]}, for seasons
#'   after the first (default = \code{NULL}, the same proportions in every year).
#'
#' @return Seasonal proportions \code{[n_pop x n_yrs x n_seas]}.
#'
#' @keywords internal
get_rec_seas_prop <- function(rec_seas_prop, n_yrs, rec_seas_prop_devs = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  if(length(dim(rec_seas_prop)) == 3) return(rec_seas_prop) # already by year

  n_pop <- dim(rec_seas_prop)[1]
  n_seas <- dim(rec_seas_prop)[2]
  prop_by_yr <- array(0, dim = c(n_pop, n_yrs, n_seas))

  for(p in 1:n_pop) {
    for(y in 1:n_yrs) {
      if(is.null(rec_seas_prop_devs)) {
        prop_by_yr[p,y,] <- rec_seas_prop[p,]
      } else {
        tmp_prop <- rec_seas_prop[p,] * exp(c(0, rec_seas_prop_devs[p,y,]))
        prop_by_yr[p,y,] <- tmp_prop / sum(tmp_prop)
      }
    } # end y loop
  } # end p loop

  return(prop_by_yr)

} # end function

#' Seasonal proportions of recruitment before their yearly deviations
#'
#' Takes the deviations of the first year back out of that year's proportions, which gives
#' the proportions every year deviates from.
#'
#' @param rec_seas_prop Seasonal proportions \code{[n_pop x n_yrs x n_seas]}, or
#'   \code{[n_pop x n_seas]} when they are the same in every year.
#' @param rec_seas_prop_devs Deviations \code{[n_pop x n_yrs x (n_seas - 1)]}, or
#'   \code{NULL} when there are none.
#'
#' @return Seasonal proportions \code{[n_pop x n_seas]}.
#'
#' @keywords internal
remove_rec_seas_prop_devs <- function(rec_seas_prop, rec_seas_prop_devs) {
  if(length(dim(rec_seas_prop)) == 2) return(rec_seas_prop) # the same in every year
  n_pop <- dim(rec_seas_prop)[1]
  base_prop <- array(0, dim = c(n_pop, dim(rec_seas_prop)[3]))
  for(p in 1:n_pop) {
    tmp_prop <- rec_seas_prop[p,1,] * exp(-c(0, rec_seas_prop_devs[p,1,]))
    base_prop[p,] <- tmp_prop / sum(tmp_prop)
  } # end p loop
  return(base_prop)
} # end function

#' Seasonal proportions of recruitment averaged over some years
#'
#' @param rec_seas_prop Seasonal proportions \code{[n_pop x n_yrs x n_seas]}, or
#'   \code{[n_pop x n_seas]} when they are the same in every year.
#' @param yrs Years to average over.
#'
#' @return Seasonal proportions \code{[n_pop x n_seas]}.
#'
#' @keywords internal
avg_rec_seas_prop <- function(rec_seas_prop, yrs) {
  if(length(dim(rec_seas_prop)) == 2) return(rec_seas_prop) # the same in every year
  prop_dim <- dim(rec_seas_prop)
  avg_prop <- avg_over_years(rec_seas_prop, 2, yrs)
  dim(avg_prop) <- prop_dim[c(1, 3)]
  return(avg_prop)
} # end function

#' Proportions of the recruits by population in every year
#'
#' Population proportions in each year, from the proportions and their deviations. Each
#' proportion is multiplied by \eqn{\exp(\epsilon)}, with no deviation for the first
#' population, and the products are divided by their sum.
#'
#' @param rec_pop_prop Proportion of the recruits in each population \code{[n_pop]}.
#' @param rec_pop_prop_devs Deviations \code{[(n_pop - 1) x n_yrs]}, for populations after
#'   the first.
#'
#' @return Population proportions \code{[n_pop x n_yrs]}.
#'
#' @keywords internal
get_rec_pop_prop <- function(rec_pop_prop, rec_pop_prop_devs) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  n_pop <- length(rec_pop_prop)
  n_yrs <- dim(rec_pop_prop_devs)[2]
  prop_by_yr <- array(0, dim = c(n_pop, n_yrs))

  for(y in 1:n_yrs) {
    tmp_prop <- rec_pop_prop * exp(c(0, rec_pop_prop_devs[,y]))
    prop_by_yr[,y] <- tmp_prop / sum(tmp_prop)
  } # end y loop

  return(prop_by_yr)

} # end function

#' Proportions of the recruits by population before their yearly deviations
#'
#' Takes the deviations of the first year back out of that year's proportions, which gives
#' the proportions every year deviates from.
#'
#' @param rec_pop_prop Population proportions \code{[n_pop x n_yrs]}, or \code{[n_pop]}
#'   when they are the same in every year.
#' @param rec_pop_prop_devs Deviations \code{[(n_pop - 1) x n_yrs]}, or \code{NULL} when
#'   there are none.
#'
#' @return Population proportions \code{[n_pop]}.
#'
#' @keywords internal
remove_rec_pop_prop_devs <- function(rec_pop_prop, rec_pop_prop_devs) {
  if(length(dim(rec_pop_prop)) != 2) return(rec_pop_prop) # the same in every year
  tmp_prop <- rec_pop_prop[,1] * exp(-c(0, rec_pop_prop_devs[,1]))
  return(tmp_prop / sum(tmp_prop))
} # end function

#' Virgin recruitment split over populations by their mean proportions in some years
#'
#' The stock-recruitment curve keeps the proportions without deviations, and this is what
#' splits its recruits over populations at equilibrium.
#'
#' @param R0 Virgin recruitment \code{[n_pop]}.
#' @param rec_pop_prop Population proportions \code{[n_pop x n_yrs]}, or \code{[n_pop]}
#'   when they are the same in every year, which returns \code{R0}.
#' @param yrs Years to average over.
#'
#' @return Virgin recruitment \code{[n_pop]}, with the same total.
#'
#' @keywords internal
split_R0_by_pop <- function(R0, rec_pop_prop, yrs) {
  if(length(dim(rec_pop_prop)) != 2) return(R0) # the same in every year
  avg_prop <- as.vector(avg_over_years(rec_pop_prop, 2, yrs))
  return(sum(R0) * avg_prop)
} # end function

#' Spawning biomass per recruit, by origin and destination region
#'
#' Computes the unfished and fished spawning biomass per recruit behind the Beverton-Holt
#' and Ricker curves in \code{\link{Get_Det_Recruitment}}, by projecting one recruit per
#' origin region through every age, season and the plus group. This depends only on
#' mortality, selectivity and movement (not on \code{R0}, spawning biomass or the year),
#' so a caller that keeps these fixed across years (see \code{det_rec_args} in
#' \code{\link{Simulate_Pop_Static}}) can build it once and pass it to
#' \code{Get_Det_Recruitment} as \code{sbpr_table}.
#'
#' @inheritParams Get_Det_Recruitment
#'
#' @return List of \code{phi0} and \code{phiF}, the unfished and fished spawning biomass
#'   per recruit at \code{R0 = 1}, as a matrix \code{[n_pop x n_regions]} under
#'   \code{rec_dd = 0}, and a single value under \code{rec_dd = 1}.
#'   \code{Get_Det_Recruitment} scales these by \code{R0} to give \code{S0} and \code{SF}.
#'
#' @keywords internal
#' @import RTMB
Get_SBPR_Table <- function(rec_dd,
                          rec_region_prop,
                          rec_seas_prop,
                          n_pop,
                          n_regions,
                          n_ages,
                          n_fish_fleets,
                          WAA,
                          MatAA,
                          natmort,
                          Movement,
                          sgl_seas_spawning_movement,
                          do_recruits_move,
                          t_spawn,
                          init_F,
                          dmr,
                          fish_sel,
                          ret_sel,
                          n_seas,
                          spawn_seas,
                          seasdur,
                          sexratio_f,
                          Mrate = NULL,
                          move_timing = 0,
                          expm_nsub = 0,
                          use_spawning_movement = NULL,
                          move_steps = NULL,
                          rec_settle_frac = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  homes = spawn_move_on(use_spawning_movement, n_pop, n_seas) # whether fish move onto their spawning grounds

  # the steps, each season one step unless it is split (move_steps)
  if(is.null(move_steps)) move_steps = list(seas = seq_len(n_seas), len = rep(1, n_seas), Mrate = Mrate) # each season one step
  ks_spawn = which(move_steps$seas == spawn_seas) # the spawning season's steps

  # local density dependence, or several populations on one curve, which are added up in Get_Det_Recruitment
  if(rec_dd == 0 || n_pop > 1) {

    # Calculate unexploited naa per recruit by origin area and destination area
    SB_fished_age = Nspr_fished = SB_age = Nspr = array(0, dim = c(n_pop, n_regions, n_regions, n_ages))
    SB_fished_mat = SB_unfished_mat = array(0, c(n_pop, n_regions, n_regions))

    # Set up the initial recruits (1 recruit per area)
    for(p in 1:n_pop) {
      for(o in 1:n_regions) {
        for(d in 1:n_regions) {

          if(o == d) {
            Nspr_fished[p,o,d,1] = Nspr[p,o,d,1] = sexratio_f[p,o] * rec_region_prop[p,o] * rec_seas_prop[p,1] *
              get_settle_scale(natmort[p,o,1,1], seasdur[1], rec_settle_frac[p,1]) # apportion recruits in the first season
          } else {
            Nspr_fished[p,o,d,1] = Nspr[p,o,d,1] = 0
          }

        } # end d loop
      } # end o loop
    } # end p loop

    # Loop through ages, projecting each cohort through the full annual cycle
    for(j in 2:(n_ages - 1)){

      # Project age j-1 through all seasons to become age j
      for(seas in 1:n_seas) {
        step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)

        for(p in 1:n_pop) {
          for(o in 1:n_regions) {

            # Get temporary values from origin region
            tmp_unfished = Nspr[p,o,,j - 1]
            tmp_fished = Nspr_fished[p,o,,j - 1]

            # add in seasonal recruits
            if(seas > 1 && j - 1 == 1) {
              add_rec = rec_seas_prop[p,seas] * sexratio_f[p,o] * rec_region_prop[p,o] *
                get_settle_scale(natmort[p,o,seas,1], seasdur[seas], rec_settle_frac[p,seas])
              tmp_unfished[o] = tmp_unfished[o] + add_rec
              tmp_fished[o]   = tmp_fished[o]   + add_rec
            }

            # Movement operators for this age; non-moving ages get an identity transition and a zero generator
            if(do_recruits_move == 1 || (do_recruits_move == 0 && j > 2)) {
              tmp_move = Movement[p,,,seas,j - 1]
              tmp_rate = move_steps$Mrate[p,,,step_idx,j - 1]
            } else {
              tmp_move = diag(n_regions)
              tmp_rate = array(0, c(n_regions, n_regions, length(step_idx)))
            }

            # Total mortality for this season, by region
            Zu_seas = natmort[p,,seas,j - 1] * seasdur[seas]
            Zf_seas = Zu_seas + rowSums(array(init_F[,seas,] * (fish_sel[p,,seas,j - 1,] * ret_sel[p,,seas,j - 1,] +
                                                                  fish_sel[p,,seas,j - 1,] * (1 - ret_sel[p,,seas,j - 1,]) * dmr[,seas,]),
                                              dim = c(n_regions, n_fish_fleets)))

            # Calculate spawning biomass if this is the spawning season
            if(seas == spawn_seas) {

              # Propagate to the spawning point; movement and t_spawn mortality applied together
              spawn_move = NULL # natal homing, with several populations
              if(homes) spawn_move = sgl_seas_spawning_movement[p,,,j - 1]
              tmp_unfished_spawn = spawn_state(tmp_unfished, tmp_move, Zu_seas, tmp_rate, seasdur[seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx], spawn_move = spawn_move)
              tmp_fished_spawn = spawn_state(tmp_fished, tmp_move, Zf_seas, tmp_rate, seasdur[seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx], spawn_move = spawn_move)


              # Get spawning biomass per recruit by age
              for(d in 1:n_regions) {
                SB_age[p,o,d,j - 1] = tmp_unfished_spawn[d] * WAA[p,d,spawn_seas,j - 1] * MatAA[p,d,spawn_seas,j - 1]
                SB_fished_age[p,o,d,j - 1] = tmp_fished_spawn[d] * WAA[p,d,spawn_seas,j - 1] * MatAA[p,d,spawn_seas,j - 1]
              } # end d loop
            }

            # Apply movement and mortality together, per move_timing
            adv_unfished = advance_seas(tmp_unfished, tmp_move, Zu_seas, tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
            adv_fished   = advance_seas(tmp_fished, tmp_move, Zf_seas, tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])

            if(seas < n_seas) {
              # Within-season mortality, no ageing yet
              Nspr[p,o,,j - 1] = adv_unfished
              Nspr_fished[p,o,,j - 1] = adv_fished
            } else {
              # Last season, mortality + ageing
              Nspr[p,o,,j] = adv_unfished
              Nspr_fished[p,o,,j] = adv_fished
            }

          } # end o loop
        } # end p loop

      } # end seas loop
    } # end j loop

    # Now calculate spawning biomass for penultimate age (n_ages-1)
    for(p in 1:n_pop) {
      for(o in 1:n_regions) {

        # Age n_ages-1 is now at start of year after the loop
        tmp_unfished = Nspr[p,o,,n_ages - 1]
        tmp_fished = Nspr_fished[p,o,,n_ages - 1]

        if(spawn_seas > 1) {
          for(seas in 1:(spawn_seas - 1)) {
            step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)

            # Apply seasonal movement and mortality together, per move_timing
            Zu_seas = natmort[p,,seas,n_ages - 1] * seasdur[seas]
            Zf_seas = Zu_seas + rowSums(array(init_F[,seas,] * (fish_sel[p,,seas,n_ages - 1,] * ret_sel[p,,seas,n_ages - 1,] +
                                                                  fish_sel[p,,seas,n_ages - 1,] * (1 - ret_sel[p,,seas,n_ages - 1,]) * dmr[,seas,]),
                                              dim = c(n_regions, n_fish_fleets)))
            tmp_unfished = advance_seas(tmp_unfished, Movement[p,,,seas,n_ages - 1], Zu_seas,
                                        move_steps$Mrate[p,,,step_idx,n_ages - 1], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
            tmp_fished = advance_seas(tmp_fished, Movement[p,,,seas,n_ages - 1], Zf_seas,
                                      move_steps$Mrate[p,,,step_idx,n_ages - 1], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
          } # end seas loop
        }

        # Propagate into the spawning season; t_spawn mortality folded in below
        Zu_spawn = natmort[p,,spawn_seas,n_ages - 1] * seasdur[spawn_seas]
        Zf_spawn = Zu_spawn + rowSums(array(init_F[,spawn_seas,] * (fish_sel[p,,spawn_seas,n_ages - 1,] * ret_sel[p,,spawn_seas,n_ages - 1,] +
                                                                      fish_sel[p,,spawn_seas,n_ages - 1,] * (1 - ret_sel[p,,spawn_seas,n_ages - 1,]) * dmr[,spawn_seas,]),
                                            dim = c(n_regions, n_fish_fleets)))
        spawn_move = NULL # natal homing, with several populations
        if(homes) spawn_move = sgl_seas_spawning_movement[p,,,n_ages - 1]
        tmp_unfished_spawn = spawn_state(tmp_unfished, Movement[p,,,spawn_seas,n_ages - 1], Zu_spawn,
                                         move_steps$Mrate[p,,,ks_spawn,n_ages - 1], seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn], spawn_move = spawn_move)
        tmp_fished_spawn = spawn_state(tmp_fished, Movement[p,,,spawn_seas,n_ages - 1], Zf_spawn,
                                       move_steps$Mrate[p,,,ks_spawn,n_ages - 1], seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn], spawn_move = spawn_move)


        # Calculate spawning biomass
        for(d in 1:n_regions) {
          SB_age[p,o,d,n_ages - 1] = tmp_unfished_spawn[d] * WAA[p,d,spawn_seas,n_ages - 1] * MatAA[p,d,spawn_seas,n_ages - 1]
          SB_fished_age[p,o,d,n_ages - 1] = tmp_fished_spawn[d] * WAA[p,d,spawn_seas,n_ages - 1] * MatAA[p,d,spawn_seas,n_ages - 1]
        } # end d loop
      } # end o loop
    } # end p loop

    # Set up analytical solution for plus group
    for(p in 1:n_pop) {

      # Build FULL annual transition for penultimate and plus ages
      T_plus_fished = T_penult_fished = T_plus_unfished = T_penult_unfished = diag(n_regions)

      # Loop through all seasons to build annual transition matrix
      for(seas in 1:n_seas) {
        step_idx <- which(move_steps$seas == seas) # the season's steps (one when it is not split)
        # Fished mortality components
        F_penult = rowSums(array(init_F[,seas,] * (fish_sel[p,,seas,n_ages - 1,] * ret_sel[p,,seas,n_ages - 1,] +
                           fish_sel[p,,seas,n_ages - 1,] * (1 - ret_sel[p,,seas,n_ages - 1,]) * dmr[,seas,]),
                                 dim = c(n_regions, n_fish_fleets)))
        F_plus = rowSums(array(init_F[,seas,] * (fish_sel[p,,seas,n_ages,] * ret_sel[p,,seas,n_ages,] +
                         fish_sel[p,,seas,n_ages,] * (1 - ret_sel[p,,seas,n_ages,]) * dmr[,seas,]),
                               dim = c(n_regions, n_fish_fleets)))

        # Column-convention seasonal operators (build_seas_operator returns row convention) composed left-to-right so that season 1 is applied first
        Zu_penult = natmort[p,,seas,n_ages - 1] * seasdur[seas] # unfished and fished mortality, penultimate and plus ages
        Zu_plus = natmort[p,,seas,n_ages] * seasdur[seas]
        T_penult_unfished = t(build_seas_operator(Movement[p,,,seas,n_ages - 1], Zu_penult, move_steps$Mrate[p,,,step_idx,n_ages - 1], seasdur[seas], move_timing,
                                                  expm_nsub = expm_nsub, len = move_steps$len[step_idx])) %*% T_penult_unfished
        T_plus_unfished = t(build_seas_operator(Movement[p,,,seas,n_ages], Zu_plus, move_steps$Mrate[p,,,step_idx,n_ages], seasdur[seas], move_timing,
                                                expm_nsub = expm_nsub, len = move_steps$len[step_idx])) %*% T_plus_unfished
        T_penult_fished = t(build_seas_operator(Movement[p,,,seas,n_ages - 1], Zu_penult + F_penult, move_steps$Mrate[p,,,step_idx,n_ages - 1], seasdur[seas], move_timing,
                                                expm_nsub = expm_nsub, len = move_steps$len[step_idx])) %*% T_penult_fished
        T_plus_fished = t(build_seas_operator(Movement[p,,,seas,n_ages], Zu_plus + F_plus, move_steps$Mrate[p,,,step_idx,n_ages], seasdur[seas], move_timing,
                                              expm_nsub = expm_nsub, len = move_steps$len[step_idx])) %*% T_plus_fished
      } # end seas loop

      for(o in 1:n_regions) {

        # Solve for equilibrium plus group (at start of year)
        source_unfished = T_penult_unfished %*% Nspr[p,o,,n_ages - 1]
        Nspr[p,o,,n_ages] = solve(diag(n_regions) - T_plus_unfished, source_unfished)
        source_fished = T_penult_fished %*% Nspr_fished[p,o,,n_ages - 1]
        Nspr_fished[p,o,,n_ages] = solve(diag(n_regions) - T_plus_fished, source_fished)

      } # end o loop
    } # end p loop

    # Now calculate spawning biomass for plus age (n_ages)
    for(p in 1:n_pop) {
      for(o in 1:n_regions) {

        # Age n_ages-1 is now at start of year after the loop
        tmp_unfished = Nspr[p,o,,n_ages]
        tmp_fished = Nspr_fished[p,o,,n_ages]

        if(spawn_seas > 1) {
          for(seas in 1:(spawn_seas - 1)) {
            step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)

            # Apply seasonal movement and mortality together, per move_timing
            Zu_seas = natmort[p,,seas,n_ages] * seasdur[seas]
            Zf_seas = Zu_seas + rowSums(array(init_F[,seas,] * (fish_sel[p,,seas,n_ages,] * ret_sel[p,,seas,n_ages,] +
                                                                  fish_sel[p,,seas,n_ages,] * (1 - ret_sel[p,,seas,n_ages,]) * dmr[,seas,]),
                                              dim = c(n_regions, n_fish_fleets)))
            tmp_unfished = advance_seas(tmp_unfished, Movement[p,,,seas,n_ages], Zu_seas,
                                        move_steps$Mrate[p,,,step_idx,n_ages], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
            tmp_fished = advance_seas(tmp_fished, Movement[p,,,seas,n_ages], Zf_seas,
                                      move_steps$Mrate[p,,,step_idx,n_ages], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])

          } # end seas loop
        }

        # Propagate into the spawning season; t_spawn mortality folded in below
        Zu_spawn = natmort[p,,spawn_seas,n_ages] * seasdur[spawn_seas]
        Zf_spawn = Zu_spawn + rowSums(array(init_F[,spawn_seas,] * (fish_sel[p,,spawn_seas,n_ages,] * ret_sel[p,,spawn_seas,n_ages,] +
                                                                      fish_sel[p,,spawn_seas,n_ages,] * (1 - ret_sel[p,,spawn_seas,n_ages,]) * dmr[,spawn_seas,]),
                                            dim = c(n_regions, n_fish_fleets)))
        spawn_move = NULL # natal homing, with several populations
        if(homes) spawn_move = sgl_seas_spawning_movement[p,,,n_ages]
        tmp_unfished_spawn = spawn_state(tmp_unfished, Movement[p,,,spawn_seas,n_ages], Zu_spawn,
                                         move_steps$Mrate[p,,,ks_spawn,n_ages], seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn], spawn_move = spawn_move)
        tmp_fished_spawn = spawn_state(tmp_fished, Movement[p,,,spawn_seas,n_ages], Zf_spawn,
                                       move_steps$Mrate[p,,,ks_spawn,n_ages], seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn], spawn_move = spawn_move)


        # Calculate spawning biomass
        for(d in 1:n_regions) {
          SB_age[p,o,d,n_ages] = tmp_unfished_spawn[d] * WAA[p,d,spawn_seas,n_ages] * MatAA[p,d,spawn_seas,n_ages]
          SB_fished_age[p,o,d,n_ages] = tmp_fished_spawn[d] * WAA[p,d,spawn_seas,n_ages] * MatAA[p,d,spawn_seas,n_ages]
        } # end d loop

      } # end o loop
    } # end p loop

    # parse out and compute spawning biomass per recruit at R0 = 1
    phi0 = phiF = array(0, dim = c(n_pop, n_regions))
    for(p in 1:n_pop) {
      for(o in 1:n_regions) {
        for(d in 1:n_regions) {
          # unfished
          SB_unfished_mat[p, o, d] = sum(SB_age[p, o, d, 1:n_ages])
          # fished
          SB_fished_mat[p, o, d] = sum(SB_fished_age[p, o, d, 1:n_ages])
        } # end d
      } # end o
    } # end p

    for(p in 1:n_pop) {
      for(d in 1:n_regions) {
        phi0[p,d] = sum(SB_unfished_mat[p,,d]) # unfished
        phiF[p,d] = sum(SB_fished_mat[p,,d]) # fished
      } # end d
    } # end p loop

  } else { # rec_dd == 1, global density dependence

    # Setup containers
    SB_fished_age = SB_age = Nspr_fished = Nspr = array(0, dim = c(n_regions, n_ages))

    # Initial recruits, 1 recruit globally, split by rec_region_prop and seasonal recruitment
    Nspr[,1] = rec_region_prop[1,] * sexratio_f[1,] * rec_seas_prop[1,1] * get_settle_scale(natmort[1,,1,1], seasdur[1], rec_settle_frac[1,1])
    Nspr_fished[,1] = Nspr[,1]

    ## Loop through ages
    for(j in 2:(n_ages - 1)) {
      for(seas in 1:n_seas) {
        step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)

        tmp_unfished = Nspr[, j - 1]
        tmp_fished   = Nspr_fished[, j - 1]

        # apportion seasonal recruits
        if(seas > 1 && j - 1 == 1) {
          add_rec = rec_seas_prop[1,seas] * sexratio_f[1,] * rec_region_prop[1,] *
            get_settle_scale(natmort[1,,seas,1], seasdur[seas], rec_settle_frac[1,seas])
          tmp_unfished = tmp_unfished + add_rec
          tmp_fished = tmp_fished + add_rec
        }

        ## Movement operators for this age; non-moving ages get an identity transition and a zero generator
        if(do_recruits_move == 1 || (do_recruits_move == 0 && j > 2)) {
          tmp_move = Movement[1,,,seas, j - 1]
          tmp_rate = move_steps$Mrate[1,,,step_idx,j - 1]
        } else {
          tmp_move = diag(n_regions)
          tmp_rate = array(0, c(n_regions, n_regions, length(step_idx)))
        }

        # Total mortality for this season, by region
        Zu_seas = natmort[1,,seas, j - 1] * seasdur[seas]
        Zf_seas = Zu_seas + rowSums(array(init_F[,seas,] * (fish_sel[1,,seas,j - 1,] * ret_sel[1,,seas,j - 1,] +
                                                              fish_sel[1,,seas,j - 1,] * (1 - ret_sel[1,,seas,j - 1,]) * dmr[,seas,]),
                                          dim = c(n_regions, n_fish_fleets)))

        ## Spawning biomass
        if(seas == spawn_seas) {
          tmp_unfished_spawn = spawn_state(tmp_unfished, tmp_move, Zu_seas, tmp_rate, seasdur[seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
          tmp_fished_spawn = spawn_state(tmp_fished, tmp_move, Zf_seas, tmp_rate, seasdur[seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
          SB_age[, j - 1] = tmp_unfished_spawn * WAA[1,, spawn_seas, j - 1] * MatAA[1,, spawn_seas, j - 1]
          SB_fished_age[, j - 1] = tmp_fished_spawn * WAA[1,, spawn_seas, j - 1] * MatAA[1,, spawn_seas, j - 1]
        }

        ## Movement, mortality and ageing
        adv_unfished = advance_seas(tmp_unfished, tmp_move, Zu_seas, tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
        adv_fished   = advance_seas(tmp_fished, tmp_move, Zf_seas, tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])

        if(seas < n_seas) { # Within season mortality
          Nspr[, j - 1] = adv_unfished
          Nspr_fished[, j - 1] = adv_fished
        } else {
          # Ageing
          Nspr[, j] = adv_unfished
          Nspr_fished[, j] = adv_fished
        }
      } # end seas loop
    } # end j loop

    # Age n_ages-1 is now at start of year after the loop
    tmp_unfished = Nspr[,n_ages - 1]
    tmp_fished = Nspr_fished[,n_ages - 1]

    if(spawn_seas > 1) {
      for(seas in 1:(spawn_seas - 1)) {
        step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)

        # Apply seasonal movement and mortality together, per move_timing
        Zu_seas = natmort[1,,seas,n_ages - 1] * seasdur[seas]
        Zf_seas = Zu_seas + rowSums(array(init_F[,seas,] * (fish_sel[1,,seas,n_ages - 1,] * ret_sel[1,,seas,n_ages - 1,] +
                                                              fish_sel[1,,seas,n_ages - 1,] * (1 - ret_sel[1,,seas,n_ages - 1,]) * dmr[,seas,]),
                                          dim = c(n_regions, n_fish_fleets)))
        tmp_unfished = advance_seas(tmp_unfished, Movement[1,,,seas,n_ages - 1], Zu_seas,
                                    move_steps$Mrate[1,,,step_idx,n_ages - 1], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
        tmp_fished = advance_seas(tmp_fished, Movement[1,,,seas,n_ages - 1], Zf_seas,
                                  move_steps$Mrate[1,,,step_idx,n_ages - 1], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])

      } # end seas loop
    } # end if spawn_seas > 1

    ## Penultimate age spawning biomass; t_spawn mortality folded into spawn_state
    Zu_spawn = natmort[1,,spawn_seas, n_ages - 1] * seasdur[spawn_seas]
    Zf_spawn = Zu_spawn + rowSums(array(init_F[,spawn_seas,] * (fish_sel[1,,spawn_seas,n_ages - 1,] * ret_sel[1,,spawn_seas,n_ages - 1,] +
                                                                  fish_sel[1,,spawn_seas,n_ages - 1,] * (1 - ret_sel[1,,spawn_seas,n_ages - 1,]) * dmr[,spawn_seas,]),
                                        dim = c(n_regions, n_fish_fleets)))
    tmp_unfished = spawn_state(tmp_unfished, Movement[1,,, spawn_seas, n_ages - 1], Zu_spawn,
                               move_steps$Mrate[1,,,ks_spawn,n_ages - 1], seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn])
    tmp_fished = spawn_state(tmp_fished, Movement[1,,, spawn_seas, n_ages - 1], Zf_spawn,
                             move_steps$Mrate[1,,,ks_spawn,n_ages - 1], seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn])
    SB_age[, n_ages - 1] = tmp_unfished * WAA[1,, spawn_seas, n_ages - 1] * MatAA[1,, spawn_seas, n_ages - 1]
    SB_fished_age[, n_ages - 1] = tmp_fished * WAA[1,, spawn_seas, n_ages - 1] * MatAA[1,, spawn_seas, n_ages - 1]

    ## Plus group analytical solution
    T_plus_fished = T_penult_fished = T_plus_unfished = T_penult_unfished = diag(n_regions)

    for(seas in 1:n_seas) {
      step_idx <- which(move_steps$seas == seas) # the season's steps (one when it is not split)
      # Total mortality by region for each age
      Zg_penult_u = natmort[1,,seas, n_ages - 1] * seasdur[seas]
      Zg_plus_u   = natmort[1,,seas, n_ages] * seasdur[seas]
      Zg_penult_f = Zg_penult_u + rowSums(array(init_F[,seas,] * (fish_sel[1,,seas,n_ages - 1,] * ret_sel[1,,seas,n_ages - 1,] +
                                                                    fish_sel[1,,seas,n_ages - 1,] * (1 - ret_sel[1,,seas,n_ages - 1,]) * dmr[,seas,]),
                                                dim = c(n_regions, n_fish_fleets)))
      Zg_plus_f = Zg_plus_u + rowSums(array(init_F[,seas,] * (fish_sel[1,,seas,n_ages,] * ret_sel[1,,seas,n_ages,] +
                                                                fish_sel[1,,seas,n_ages,] * (1 - ret_sel[1,,seas,n_ages,]) * dmr[,seas,]),
                                            dim = c(n_regions, n_fish_fleets)))

      # Get transition matrices. build_seas_operator returns row convention, so transpose
      # into the column convention this recursion uses; composed so season 1 applies first.
      T_penult_unfished = t(build_seas_operator(Movement[1,,,seas,n_ages - 1], Zg_penult_u, move_steps$Mrate[1,,,step_idx,n_ages - 1], seasdur[seas], move_timing,
                                                expm_nsub = expm_nsub, len = move_steps$len[step_idx])) %*% T_penult_unfished
      T_plus_unfished = t(build_seas_operator(Movement[1,,,seas,n_ages], Zg_plus_u, move_steps$Mrate[1,,,step_idx,n_ages], seasdur[seas], move_timing,
                                              expm_nsub = expm_nsub, len = move_steps$len[step_idx])) %*% T_plus_unfished
      T_penult_fished = t(build_seas_operator(Movement[1,,,seas,n_ages - 1], Zg_penult_f, move_steps$Mrate[1,,,step_idx,n_ages - 1], seasdur[seas], move_timing,
                                              expm_nsub = expm_nsub, len = move_steps$len[step_idx])) %*% T_penult_fished
      T_plus_fished = t(build_seas_operator(Movement[1,,,seas,n_ages], Zg_plus_f, move_steps$Mrate[1,,,step_idx,n_ages], seasdur[seas], move_timing,
                                            expm_nsub = expm_nsub, len = move_steps$len[step_idx])) %*% T_plus_fished
    } # end seas loop

    source_unfished = T_penult_unfished %*% Nspr[, n_ages - 1]
    source_fished   = T_penult_fished %*% Nspr_fished[, n_ages - 1]

    Nspr[, n_ages] = solve(diag(n_regions) - T_plus_unfished, source_unfished)
    Nspr_fished[, n_ages] = solve(diag(n_regions) - T_plus_fished, source_fished)

    tmp_unfished = Nspr[,n_ages]
    tmp_fished = Nspr_fished[,n_ages]

    if(spawn_seas > 1) {
      for(seas in 1:(spawn_seas - 1)) {
        step_idx <- which(move_steps$seas == seas) # the season's steps (one when it is not split)

        # Apply seasonal movement and mortality together, per move_timing
        Zu_seas = natmort[1,,seas,n_ages] * seasdur[seas]
        Zf_seas = Zu_seas + rowSums(array(init_F[,seas,] * (fish_sel[1,,seas,n_ages,] * ret_sel[1,,seas,n_ages,] +
                                                              fish_sel[1,,seas,n_ages,] * (1 - ret_sel[1,,seas,n_ages,]) * dmr[,seas,]),
                                          dim = c(n_regions, n_fish_fleets)))
        tmp_unfished = advance_seas(tmp_unfished, Movement[1,,,seas,n_ages], Zu_seas,
                                    move_steps$Mrate[1,,,step_idx,n_ages], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
        tmp_fished = advance_seas(tmp_fished, Movement[1,,,seas,n_ages], Zf_seas,
                                  move_steps$Mrate[1,,,step_idx,n_ages], seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
      } # end seas loop
    }

    ## plus group spawning biomass. spawn_state applies the spawning season movement step and the t_spawn discount, ordered by move_timing
    Zu_spawn_plus = natmort[1,,spawn_seas, n_ages] * seasdur[spawn_seas]
    Zf_spawn_plus = Zu_spawn_plus +
      rowSums(array(init_F[,spawn_seas,] * (fish_sel[1,,spawn_seas,n_ages,] * ret_sel[1,,spawn_seas,n_ages,] +
                                              fish_sel[1,,spawn_seas,n_ages,] * (1 - ret_sel[1,,spawn_seas,n_ages,]) * dmr[,spawn_seas,]),
                    dim = c(n_regions, n_fish_fleets)))
    tmp_unfished_spawn = spawn_state(tmp_unfished, Movement[1,,, spawn_seas, n_ages], Zu_spawn_plus,
                                     move_steps$Mrate[1,,,ks_spawn,n_ages], seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn])
    tmp_fished_spawn   = spawn_state(tmp_fished, Movement[1,,, spawn_seas, n_ages], Zf_spawn_plus,
                                     move_steps$Mrate[1,,,ks_spawn,n_ages], seasdur[spawn_seas], t_spawn, move_timing, expm_nsub = expm_nsub, len = move_steps$len[ks_spawn])
    SB_age[, n_ages] = tmp_unfished_spawn * WAA[1,, spawn_seas, n_ages] * MatAA[1,, spawn_seas, n_ages]
    SB_fished_age[, n_ages] = tmp_fished_spawn * WAA[1,, spawn_seas, n_ages] * MatAA[1,, spawn_seas, n_ages]

    # Get global spawning biomass per recruit (scalar) at R0 = 1
    phi0 = sum(SB_age[,1:n_ages])
    phiF = sum(SB_fished_age[,1:n_ages])
  }

  return(list(phi0 = phi0, phiF = phiF))

} # end function

#' Deterministic recruitment
#'
#' Recruitment by population and region under mean, Beverton-Holt or Ricker recruitment,
#' split among regions by the recruitment proportions. Unfished spawning biomass per
#' recruit is computed by projecting one recruit through every age and season (see
#' \code{\link{Get_SBPR_Table}}). The equations are in the model equations vignette.
#'
#' @param recruitment_model Recruitment model: \code{0} = mean recruitment, \code{1} =
#'   Beverton-Holt, \code{2} = Ricker.
#' @param rec_dd Recruitment density dependence: \code{0} = within each population or
#'   region, \code{1} = shared across regions (only when \code{n_pop = 1}).
#' @param y Year index.
#' @param rec_lag Lag in years between spawning and recruitment. \code{1} uses
#'   \code{SSB_vals} from that many years before, and \code{0} uses the same year's
#'   spawning biomass, which the caller must compute from survivors only.
#' @param R0 Unfished recruitment by population \code{[n_pop]}.
#' @param rec_region_prop Proportion of recruitment in each region
#'   \code{[n_pop x n_regions]}.
#' @param rec_seas_prop Proportion of recruitment in each season \code{[n_pop x n_seas]}.
#'   Must be zero before \code{spawn_seas} when \code{rec_lag = 0}.
#' @param h Steepness \code{[n_pop x n_regions]}.
#' @param n_pop Number of populations.
#' @param n_regions Number of regions.
#' @param n_ages Number of ages (including the plus group).
#' @param n_fish_fleets Number of fishery fleets.
#' @param WAA Weight at age \code{[n_pop x n_regions x n_seas x n_ages]}.
#' @param MatAA Maturity at age \code{[n_pop x n_regions x n_seas x n_ages]}.
#' @param natmort Natural mortality as a rate per year in each season
#'   \code{[n_pop x n_regions x n_seas x n_ages]}.
#' @param SSB_vals Spawning biomass \code{[n_pop x n_regions x n_years]}.
#' @param Movement Seasonal movement
#'   \code{[n_pop x n_regions (from) x n_regions (to) x n_seas x n_ages]}.
#' @param sgl_seas_spawning_movement Spawning movement onto natal grounds when
#'   \code{n_pop > 1} \code{[n_pop x n_regions (from) x n_regions (to) x n_ages]}, applied
#'   when \code{\link{spawn_move_on}} is true.
#' @param stray_rate Stray rate by population, which scales each other population's
#'   contribution to recruitment in a natal region.
#' @param do_recruits_move Whether recruits move in their first year (\code{0} or
#'   \code{1}).
#' @param t_spawn Fraction of the spawning season elapsed before spawning.
#' @param init_F Initial fishing mortality \code{[n_regions x n_seas x n_fish_fleets]}.
#' @param dmr Discard mortality rate in the first year
#'   \code{[n_regions x n_seas x n_fish_fleets]}.
#' @param fish_sel Total fishery selectivity
#'   \code{[n_pop x n_regions x n_seas x n_ages x n_fish_fleets]}.
#' @param ret_sel Retained fishery selectivity
#'   \code{[n_pop x n_regions x n_seas x n_ages x n_fish_fleets]}.
#' @param n_seas Number of seasons.
#' @param spawn_seas Season in which spawning occurs.
#' @param natal_region Natal region of each population \code{[n_pop]}.
#' @param seasdur Season durations, as fractions of a year \code{[n_seas]}.
#' @param sexratio_f Female proportion of recruits \code{[n_pop x n_regions]}.
#' @param Mrate Instantaneous movement rates
#'   \code{[n_pop x n_regions (from) x n_regions (to) x n_seas x n_ages]}
#'   (default = \code{NULL}). Required under \code{move_timing = 2}.
#' @param move_steps The steps, with each one's season (\code{seas}), share of its season (\code{len}) and rates
#'   (\code{Mrate}, laid out as \code{Mrate} with the steps in place of the seasons) (default = \code{NULL}, each
#'   season one step at \code{Mrate}).
#' @param move_timing Order of movement and mortality within a season
#'   (default = \code{0}). See \code{\link{build_seas_operator}}.
#' @param expm_nsub How the matrix exponential is computed under \code{move_timing = 2}
#'   (default = \code{0}). See \code{\link{mat_exp}}.
#' @param sbpr_table The list from \code{\link{Get_SBPR_Table}} (default = \code{NULL},
#'   built from the other arguments). A caller that runs this repeatedly with everything
#'   but \code{R0}, \code{SSB_vals} and \code{y} kept fixed (the usual case across years)
#'   can build the table once and pass it here.
#' @param use_spawning_movement Whether \code{sgl_seas_spawning_movement} applies, as in
#'   \code{\link{spawn_move_on}} (default = \code{NULL}).
#' @param stray_rate_yrs Stray rate of each year's spawners \code{[n_pop x n_years]}, with the
#'   years of \code{SSB_vals} (default = \code{NULL}, \code{stray_rate} in every year).
#' @param rec_settle_frac Fraction of each season elapsed when its recruits settle
#'   \code{[n_pop x n_seas]} (default = \code{NULL}, the start of the season). See
#'   \code{\link{get_settle_scale}}.
#'
#' @return Recruitment \code{[n_pop x n_regions]}.
#'
#' @keywords internal
Get_Det_Recruitment <- function(recruitment_model,
                                rec_dd,
                                y,
                                rec_lag,
                                R0,
                                rec_region_prop,
                                rec_seas_prop,
                                h,
                                n_pop,
                                n_regions,
                                n_ages,
                                n_fish_fleets,
                                WAA,
                                MatAA,
                                natmort,
                                SSB_vals,
                                Movement,
                                sgl_seas_spawning_movement,
                                stray_rate,
                                do_recruits_move,
                                t_spawn,
                                init_F,
                                dmr,
                                fish_sel,
                                ret_sel,
                                n_seas,
                                spawn_seas,
                                natal_region,
                                seasdur,
                                sexratio_f,
                                Mrate = NULL,
                                move_timing = 0,
                                expm_nsub = 0,
                                sbpr_table = NULL,
                                use_spawning_movement = NULL,
                                move_steps = NULL,
                                stray_rate_yrs = NULL,
                                rec_settle_frac = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  if(recruitment_model == 0) {
    rec = array(0, dim = c(n_pop, n_regions))
    for(p in 1:n_pop) {
      rec[p,] = R0[p] * rec_region_prop[p,] # mean recruitment apportioned across n_pop and n_regions
    } # end p loop
  }

  # Stock-Recruit Curves ----------------------------------------------------
  if(recruitment_model %in% c(1, 2)) { # BH or Ricker (uses SBPR0 calcs)

    # Storage for recruitment, S0, and SF (equilibrium fished)
    rec = S0 = SF = array(0, dim = c(n_pop, n_regions))

    # Ricker log-slope, derived from steepness as log(4h / (1 - h)) - Dorn parameterization
    ricker_alpha = function(hh) log(4 * hh / (1 - hh))

    # Get SBPR per recruit quantities
    if(is.null(sbpr_table)) sbpr_table = Get_SBPR_Table(
      rec_dd = rec_dd, rec_region_prop = rec_region_prop, rec_seas_prop = rec_seas_prop,
      n_pop = n_pop, n_regions = n_regions, n_ages = n_ages, n_fish_fleets = n_fish_fleets,
      WAA = WAA, MatAA = MatAA, natmort = natmort, Movement = Movement,
      sgl_seas_spawning_movement = sgl_seas_spawning_movement, do_recruits_move = do_recruits_move,
      t_spawn = t_spawn, init_F = init_F, dmr = dmr, fish_sel = fish_sel, ret_sel = ret_sel,
      n_seas = n_seas, spawn_seas = spawn_seas, seasdur = seasdur, sexratio_f = sexratio_f,
      Mrate = Mrate, move_timing = move_timing, expm_nsub = expm_nsub, use_spawning_movement = use_spawning_movement,
      move_steps = move_steps, rec_settle_frac = rec_settle_frac
    )

    # Recover S0/SF (equilibrium spawning biomass per recruit) by scaling the table by R0
    if(rec_dd == 0 || n_pop > 1) {
      for(p in 1:n_pop) {
        S0[p,] = sbpr_table$phi0[p,] * R0[p] # unfished
        SF[p,] = sbpr_table$phiF[p,] * R0[p] # fished
      } # end p loop
    } else { # rec_dd == 1, global density dependence, S0/SF collapse to scalars
      S0 = sbpr_table$phi0 * R0[1]
      SF = sbpr_table$phiF * R0[1]
    }

    # SSB behind this year's recruitment. under age-0 recruitment this is the current year's SSB
    if(y <= rec_lag) SSB = SF else SSB = array(SSB_vals[,,y - rec_lag], dim = c(n_pop, n_regions))

    # Get recruitment based on SSB and R0
    # Single population recruitment
    if(n_pop == 1) {
      for(r in 1:n_regions) {

        # Local Density Dependence (using h[1,r] b/c steepness is region-specific)
        if(rec_dd == 0) {
          local_R0 = R0[1] * rec_region_prop[1,r] # get local R0 based on recruitment proportions
          if(recruitment_model == 1) rec[1,r] = (4 * h[1,r] * local_R0 * SSB[1,r]) / ((1 - h[1,r]) * S0[1,r] + (5 * h[1,r] - 1) * SSB[1,r])
          if(recruitment_model == 2) {
            rel_SSB = SSB[1,r] / S0[1,r] # depletion drives the Ricker, so R0 and S0 stay local
            rec[1,r] = local_R0 * rel_SSB * exp(ricker_alpha(h[1,r]) * (1 - rel_SSB))
          }
        }

        # Global Density Dependence (using h[1,1] b/c steepness is global )
        if(rec_dd == 1) {
          if(recruitment_model == 1) rec[1,r] = (4 * h[1,1] * R0[1] * sum(SSB)) / ((1 - h[1,1]) * S0 + (5 * h[1,1] - 1) * sum(SSB)) * rec_region_prop[1,r]
          if(recruitment_model == 2) {
            rel_SSB = sum(SSB) / S0 # S0 is a scalar here b/c density dependence is global
            rec[1,r] = R0[1] * rel_SSB * exp(ricker_alpha(h[1,1]) * (1 - rel_SSB)) * rec_region_prop[1,r]
          }
        }

      } # end r loop
    }

    # More than 1 population, each on its own curve or all on one (using h[p,p] since a given population has the same steepness)
    if(n_pop > 1) {

      # count number of populations in a given region
      n_pop_in_region = array(0, dim = n_regions)
      for(p in 1:n_pop) {
        n_pop_in_region[natal_region[p]] = n_pop_in_region[natal_region[p]] + 1
      } # end p loop

      effective_SSB = array(0, dim = n_pop)
      effective_S0  = array(0, dim = n_pop)

      # stray rate of the year these fish spawned
      stray_rate_y = if(y <= rec_lag || is.null(stray_rate_yrs)) stray_rate else stray_rate_yrs[,y - rec_lag]

      for(p2 in 1:n_pop) {
        for(p in 1:n_pop) {
          if(p == p2) {
            # Own population contribution - no stray scaling
            effective_SSB[p2] = effective_SSB[p2] + SSB[p, natal_region[p2]]
            effective_S0[p2]  = effective_S0[p2]  + S0[p, natal_region[p2]]
          } else {
            n_receivers = n_pop_in_region[natal_region[p2]] # get number of populations in a givenr egion
            # cross-population contribution scaled by stray_rate. SSB[p, natal_region[p2]] already reflects skip spawning, and stray_rate[p] sets what fraction contributes here
            effective_SSB[p2] = effective_SSB[p2] + (stray_rate_y[p] / n_receivers) * SSB[p, natal_region[p2]]
            effective_S0[p2]  = effective_S0[p2]  + (stray_rate[p] / n_receivers) * S0[p, natal_region[p2]]
          }
        } # end p loop
      } # end p2 loop

      # one curve reads the spawning biomass of every population and region, and R0 has each population's proportion of it
      if(rec_dd == 1) {
        effective_SSB[] = sum(SSB)
        effective_S0[] = sum(S0)
      }

      for(p in 1:n_pop) {
        if(recruitment_model == 1) rec[p,] = (4 * h[p, natal_region[p]] * R0[p] * effective_SSB[p]) /
          ((1 - h[p, natal_region[p]]) * effective_S0[p] + (5 * h[p, natal_region[p]] - 1) * effective_SSB[p]) * rec_region_prop[p,]
        if(recruitment_model == 2) {
          rel_SSB = effective_SSB[p] / effective_S0[p]
          rec[p,] = R0[p] * rel_SSB * exp(ricker_alpha(h[p, natal_region[p]]) * (1 - rel_SSB)) * rec_region_prop[p,]
        }
      } # end p loop
    }

  } # end Beverton-Holt and Ricker

  # resampling
  if(recruitment_model == 999) rec = NA

  # coerce into array at the end
  rec = array(rec, dim = c(n_pop, n_regions))

  return(rec)

} # end function
