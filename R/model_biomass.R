# Stage 2 of 3: objective function
#
# Calculate spawning and total biomass derived from an abundance array. biom_at_spawn does the calculation and
# the three wrappers slice their own state into it.

#' Biomass at spawning for one year and season
#'
#' Computes total biomass, spawning biomass, dynamic unfished spawning biomass and
#' effective spawning biomass at the spawning time. The same calculation is used in the
#' model, the projection and the operating model.
#'
#' @param NAA_s Numbers at age at the start of the season
#'   \code{[n_pop x n_regions x 1 x 1 x n_ages x n_sexes]}.
#' @param NAA0_s Unfished numbers at age, with the same dimensions.
#' @param WAA_s Weight at age, with the same dimensions.
#' @param MatAA_s Maturity at age, with the same dimensions.
#' @param ZAA_s Total mortality over the season, with the same dimensions.
#' @param natmort_s Natural mortality rate, with the same dimensions.
#' @param spawn_move_s Natal homing movement
#'   \code{[n_pop x n_regions x n_regions x 1 x n_ages x n_sexes]}, given when
#'   \code{\link{spawn_move_on}} is true and \code{NULL} when fish spawn where they are.
#' @param stray_rate_y This year's stray rates \code{[n_pop]}, only used by a model with
#'   more than one population (\code{NULL} otherwise).
#' @param t_spawn Fraction of the season elapsed at spawning.
#' @param seasdur_seas Duration of this season, as a fraction of the year.
#' @param n_seas,n_pop,n_regions,n_ages,n_sexes Model dimensions.
#' @param natal_region Natal region of each population.
#' @param Movement_s Movement
#'   \code{[n_pop x n_regions x n_regions x 1 x 1 x n_ages x n_sexes]}
#'   (default = \code{NULL}, when movement does not happen at spawning).
#' @param Mrate_s The season's steps' movement rates
#'   \code{[n_pop x n_regions x n_regions x 1 x n_steps x n_ages x n_sexes]} (default = \code{NULL}). A season
#'   not split into steps is one step.
#' @param move_timing Order of movement and mortality within a season
#'   (default = \code{0}). Under \code{0} movement has already happened, while under
#'   \code{1} and \code{2} the fish are advanced to the spawning time with
#'   \code{\link{spawn_state}}, which also applies the mortality up to spawning.
#' @param do_recruits_move Whether age-1 fish move (default = \code{1}).
#' @param expm_nsub How the matrix exponential is computed (default = \code{0}). See
#'   \code{\link{mat_exp}}.
#' @param len_s Each of the season's steps' share of it (default = \code{1}, the season is one step).
#' @param pool_pops Whether every population is on one stock-recruitment curve, so that
#'   \code{eff_SSB_y} is the spawning biomass of all of them (default = \code{FALSE}).
#'
#' @return List of \code{Total_Biom_y}, \code{SSB_y}, \code{Dynamic_SSB0_y} and
#'   \code{eff_SSB_y}.
#'
#' @keywords internal
#' @import RTMB
biom_at_spawn = function(
  NAA_s,
  NAA0_s,
  WAA_s,
  MatAA_s,
  ZAA_s,
  natmort_s,
  spawn_move_s,
  stray_rate_y,
  t_spawn,
  seasdur_seas,
  n_seas,
  n_pop,
  n_regions,
  n_ages,
  n_sexes,
  natal_region,
  Movement_s = NULL,
  Mrate_s = NULL,
  move_timing = 0,
  do_recruits_move = 1,
  expm_nsub = 0,
  len_s = 1,
  pool_pops = FALSE
) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  tmp_NAA_spawn = NAA_s
  tmp_NAA0_spawn = NAA0_s

  # propagate to the spawning point. a no-op under move_timing == 0, where movement already ran;
  # under 1 and 2 spawners advance through part of the season and the discount below is skipped
  if(move_timing != 0 && n_regions > 1) {
    for(p in 1:n_pop) {
      for(a in 1:n_ages) {
        moves = (do_recruits_move == 1 || a > 1)
        for(s in 1:n_sexes) {
          tmp_move = if(moves) Movement_s[p,,,1,1,a,s] else diag(n_regions)
          tmp_rate = if(moves) Mrate_s[p,,,1,,a,s] else array(0, c(n_regions, n_regions, length(len_s)))
          tmp_NAA_spawn[p,,1,1,a,s] = spawn_state(tmp_NAA_spawn[p,,1,1,a,s], tmp_move,
                                                  ZAA_s[p,,1,1,a,s], tmp_rate, seasdur_seas, t_spawn, move_timing, expm_nsub = expm_nsub, len = len_s)
          tmp_NAA0_spawn[p,,1,1,a,s] = spawn_state(tmp_NAA0_spawn[p,,1,1,a,s], tmp_move,
                                                   natmort_s[p,,1,1,a,s] * seasdur_seas, tmp_rate, seasdur_seas, t_spawn, move_timing, expm_nsub = expm_nsub, len = len_s)
        } # end s loop
      } # end a loop
    } # end p loop
  }

  # If fish move onto their spawning grounds before spawning biomass is counted
  if(!is.null(spawn_move_s)) {
    # Get NAA during spawning
    for(p in 1:n_pop) {
      for(a in 1:n_ages) {
        for(s in 1:n_sexes) {
          tmp_NAA_spawn[p,,1,1,a,s] = tmp_NAA_spawn[p,,1,1,a,s] %*% spawn_move_s[p,,,1,a,s]
          tmp_NAA0_spawn[p,,1,1,a,s] = tmp_NAA0_spawn[p,,1,1,a,s] %*% spawn_move_s[p,,,1,a,s]
        } # end s loop
      } # end a loop
    } # end p loop
  }

  # Mortality discount up to spawning. Already folded into spawn_state above when
  # move_timing != 0, so it collapses to 1 in that case to avoid applying it twice.
  spawn_disc_Z = if(move_timing == 0 || n_regions == 1) exp(-ZAA_s * t_spawn) else 1
  spawn_disc_Z_f = if(move_timing == 0 || n_regions == 1) exp(-ZAA_s[,, 1, 1, , 1,drop = FALSE] * t_spawn) else 1

  # Total Biomass
  Total_Biom_y = apply(tmp_NAA_spawn *
                         WAA_s *
                         spawn_disc_Z, c(1,2), sum)

  # Spawning Stock Biomass
  SSB_y = apply(tmp_NAA_spawn[,, 1, 1, , 1,drop = FALSE] *
                  WAA_s[,, 1, 1, , 1,drop = FALSE] *
                  MatAA_s[,, 1, 1, , 1,drop = FALSE] *
                  spawn_disc_Z_f, c(1,2), sum)

  # Get dynamic B0
  SSB0_array = tmp_NAA0_spawn[,, 1, 1, , 1,drop = FALSE] * WAA_s[,, 1, 1, , 1, drop = FALSE] * MatAA_s[,, 1, 1, , 1, drop = FALSE]
  if(move_timing == 0 || n_regions == 1) {
    mort_spawn = exp(-natmort_s[,, 1, 1, , 1, drop = FALSE] * t_spawn * seasdur_seas)
    mort_spawn = array(mort_spawn, dim = dim(SSB0_array)) # coerce array
  } else {
    mort_spawn = 1
  }
  Dynamic_SSB0_y = apply(SSB0_array * mort_spawn, c(1,2), sum) # Dynamic B0

  if(n_sexes == 1) { # If single sex model, multiply SSB calculations by 0.5
    SSB_y = SSB_y * 0.5
    Dynamic_SSB0_y = Dynamic_SSB0_y * 0.5
  }

  # Accumulate effective SSB at each population's natal region
  # across all source populations (captures stray contributions)
  eff_SSB_y = array(0, dim = n_pop)
  if(n_pop > 1) {

    # get number of pops in a given region
    n_pop_in_region = array(0, dim = n_regions)
    for(p in 1:n_pop) {
      n_pop_in_region[natal_region[p]] = n_pop_in_region[natal_region[p]] + 1
    } # end p loop

    for(p2 in 1:n_pop) {
      for(p in 1:n_pop) {
        if(p == p2) {
          eff_SSB_y[p2] = eff_SSB_y[p2] + SSB_y[p, natal_region[p2]]
        } else {
          n_receivers = n_pop_in_region[natal_region[p2]]
          eff_SSB_y[p2] = eff_SSB_y[p2] + (stray_rate_y[p] / n_receivers) * SSB_y[p, natal_region[p2]]
        }
      } # end p loop
    } # end p2 loop
    if(pool_pops) eff_SSB_y[] = sum(SSB_y) # one curve reads every population and region
  } else {
    eff_SSB_y[1] = sum(SSB_y[1,])
  }

  return(list(
    Total_Biom_y = Total_Biom_y,
    SSB_y = SSB_y,
    Dynamic_SSB0_y = Dynamic_SSB0_y,
    eff_SSB_y = eff_SSB_y
  ))

} # end function

#' Compute biomass
#'
#' Computes the biomass quantities at spawning for year \code{y} and season \code{seas}
#' (always the spawning season), using \code{\link{biom_at_spawn}}.
#'
#' @param y Year index.
#' @param seas Season index.
#' @param NAA,NAA0 Fished and unfished numbers at age
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]}.
#' @param WAA,MatAA,ZAA,natmort Weight, maturity, total mortality and natural mortality
#'   rate at age, with the same dimensions.
#' @param t_spawn Fraction of the season elapsed at spawning.
#' @param seasdur Season durations.
#' @param n_seas,n_pop,n_regions,n_ages,n_sexes Model dimensions.
#' @param sgl_seas_spawning_movement Natal homing movement
#'   \code{[n_pop x n_regions x n_regions x n_yrs x n_ages x n_sexes]}.
#' @param natal_region Natal region of each population.
#' @param stray_rate Stray rates \code{[n_pop x n_yrs]}.
#' @param Movement,Mrate Movement and movement rates
#'   \code{[n_pop x n_regions x n_regions x n_yrs x n_seas x n_ages x n_sexes]}
#'   (default = \code{NULL}).
#' @param move_timing,do_recruits_move,expm_nsub Movement timing, whether age-1 fish move,
#'   and how the matrix exponential is computed, as in \code{\link{biom_at_spawn}}.
#' @param use_spawning_movement Whether \code{sgl_seas_spawning_movement} applies, as in
#'   \code{\link{spawn_move_on}} (default = \code{NULL}).
#' @param move_steps The steps, with each one's season (\code{seas}), share of its season (\code{len}) and rates
#'   (\code{Mrate}, laid out as \code{Mrate} with the steps in place of the seasons) (default = \code{NULL}, each
#'   season one step at \code{Mrate}).
#' @param pool_pops Whether every population is on one stock-recruitment curve, so that
#'   \code{eff_SSB_y} is the spawning biomass of all of them (default = \code{FALSE}).
#'
#' @return List of \code{Total_Biom_y}, \code{SSB_y}, \code{Dynamic_SSB0_y} and
#'   \code{eff_SSB_y}.
#' @keywords internal
compute_biom_y = function(
  y,
  seas,
  NAA,
  NAA0,
  WAA,
  MatAA,
  ZAA,
  natmort,
  t_spawn,
  seasdur,
  n_seas,
  n_pop,
  n_regions,
  n_ages,
  n_sexes,
  sgl_seas_spawning_movement,
  natal_region,
  stray_rate,
  Movement = NULL,
  Mrate = NULL,
  move_timing = 0,
  do_recruits_move = 1,
  expm_nsub = 0,
  use_spawning_movement = NULL,
  move_steps = NULL,
  pool_pops = FALSE
) {

  # which kinds of movement happen before spawning
  propagates = move_timing != 0 && n_regions > 1 # if movement happening
  homes = spawn_move_on(use_spawning_movement, n_pop, n_seas) # if there is natal homing here
  if(is.null(move_steps)) move_steps = list(seas = seq_len(n_seas), len = rep(1, n_seas), Mrate = Mrate) # each season one step
  step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)

  return(biom_at_spawn(
    NAA_s = NAA[,,y,seas,,, drop = FALSE],
    NAA0_s = NAA0[,,y,seas,,, drop = FALSE],
    WAA_s = WAA[,,y,seas,,, drop = FALSE],
    MatAA_s = MatAA[,,y,seas,,, drop = FALSE],
    ZAA_s = ZAA[,,y,seas,,, drop = FALSE],
    natmort_s = natmort[,,y,seas,,, drop = FALSE],
    spawn_move_s = if(homes) sgl_seas_spawning_movement[,,,y,,, drop = FALSE] else NULL,
    stray_rate_y = if(n_pop > 1) stray_rate[,y] else NULL,
    t_spawn = t_spawn,
    seasdur_seas = seasdur[seas],
    n_seas = n_seas,
    n_pop = n_pop,
    n_regions = n_regions,
    n_ages = n_ages,
    n_sexes = n_sexes,
    natal_region = natal_region,
    Movement_s = if(propagates) Movement[,,,y,seas,,, drop = FALSE] else NULL,
    Mrate_s = if(propagates) move_steps$Mrate[,,,y,step_idx,,, drop = FALSE] else NULL,
    move_timing = move_timing,
    do_recruits_move = do_recruits_move,
    expm_nsub = expm_nsub,
    len_s = move_steps$len[step_idx],
    pool_pops = pool_pops
  ))

} # end function

#' Whether fish move onto their spawning grounds before spawning biomass is counted
#'
#' The spawning movement in \code{sgl_seas_spawning_movement} only applies with more than one
#' population. \code{use_spawning_movement} turns it on or off. A list built before that switch
#' existed has none, and then the movement applies only in a single-season model, as it always did.
#'
#' @param use_spawning_movement \code{1} to apply the spawning movement, \code{0} not to, or
#'   \code{NULL} to apply it only when \code{n_seas = 1}.
#' @param n_pop,n_seas Number of populations and seasons.
#'
#' @return \code{TRUE} or \code{FALSE}.
#' @keywords internal
spawn_move_on = function(use_spawning_movement, n_pop, n_seas) {
  if(is.null(use_spawning_movement)) use_spawning_movement = as.numeric(n_seas == 1) # lists built before the switch
  return(n_pop > 1 && use_spawning_movement == 1)
} # end function
