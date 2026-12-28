# Operating model
#
# The operating model's true population dynamics. Simulate_Pop_Static drives the year loop and calls
# into sim_observations.R once the true state for a year exists.

# Initial Age Structure and Recruitment -------------------------------------

#' Initialize the age structure for a replicate
#'
#' Draws (or reads) the initial age deviations and calls \code{\link{Get_Init_NAA}} for the
#' fished and unfished numbers at age in year 1, season 1. Called once per replicate at
#' \code{y = 1} by \code{\link{run_annual_cycle}}.
#'
#' @details
#' Deviations are shared as in the estimation model, with one draw per population when
#' \code{n_pop > 1}, or one per region when \code{n_pop = 1} and \code{init_dd = 0}. Across
#' sexes, \code{InitDevs_sex_spec = "est_shared_s"} (default) draws one curve for all sexes,
#' while \code{"est_all"} draws one per sex. Here, the draw scales \code{init_devs_z} from
#' \code{\link{Setup_sim_env}}. Under \code{InitDevs_ages} in \code{\link{Setup_Sim_Rec}},
#' an age left out is zero and a shared age takes the draw at its first age. An
#' \code{ln_InitDevs_input} is used as is, and populations with \code{R0 = 0} get zero
#' deviations.
#'
#' @param y Year index, which must be \code{1}.
#' @param sim Replicate index.
#' @param sim_env Simulation environment from \code{\link{Setup_sim_env}}, modified in place
#'   (\code{ln_InitDevs}, \code{NAA} and \code{NAA0}).
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
generate_initial_age_structure <- function(y,
                                           sim,
                                           sim_env) {

  sim_env$y   <- y
  sim_env$sim <- sim
  # note that inside with() R finds sim_env in this environment before the script that built it, so name this environment inside itself.
  sim_env$sim_env <- sim_env

  with(sim_env, {
    tmp_ln_init_devs <- NULL
    for(p in 1:n_pop) {

      # reset deviations for each population (draws for each popn)
      if(n_pop > 1) tmp_ln_init_devs <- NULL

      for(r in 1:n_regions) {

        # if local DD and n_pop = 1, reset deviations for each region (draws for each region, but if n_pop > 1,
        # shares deviations across regions withn a given population)
        if(n_pop == 1 && init_dd == 0) tmp_ln_init_devs <- NULL

        if(exists("ln_InitDevs_input")) { # if exists in environment, then use input
          tmp_ln_init_devs <- array(ln_InitDevs_input[p,r,,,sim], dim = c(n_ages - 1, n_sexes))
        } else { # simulate new initial age devs otherwise

          # get init devs
          sigma_idx <- ifelse(n_pop == 1 && rec_dd == 0, r, natal_region[p])
          # Draw the deviations. Under est_shared_s one curve is drawn and every sex reads it; under est_all each sex draws its own
          init_sex_spec <- if(exists("InitDevs_sex_spec")) InitDevs_sex_spec else "est_shared_s"

          if(is.null(tmp_ln_init_devs)) {
            n_dev_draws <- if(init_sex_spec == "est_all") n_sexes else 1
            init_sigma <- exp(ln_sigmaR[1,p,sigma_idx])

            # an ar1 settles at its stationary sd, as does year one for recdevs
            if(RecDevs_model == 3) init_sigma <- init_sigma / sqrt(1 - RecDevs_rho[p,r]^2)

            # do some bias correction here
            init_bc_pe <- if(exists("bias_correct_pe")) bias_correct_pe else 1
            init_center <- if(init_bc_pe == 0 || RecDevs_model == 2) 0 else -init_sigma^2 / 2 # a walk's initial ages take none, as its recruitment does
            # standard normals from Setup_sim_env
            if(is.null(sim_env$init_devs_z)) {
              init_z <- stats::rnorm(n_dev_draws * (n_ages - 1))
            } else {
              init_z <- as.vector(sim_env$init_devs_z[p,r,,seq_len(n_dev_draws),sim])
            }
            init_draws <- init_center + init_sigma * init_z
            tmp_ln_init_devs <- array(init_draws, dim = c(n_ages - 1, n_sexes)) # recycled across sexes when one curve was drawn

            # InitDevs_ages, where an age left out is zero, and a shared age takes the draw at its first age
            age_idx <- sim_env$init_devs_age_idx
            if(!is.null(age_idx)) {
              tmp_ln_init_devs <- tmp_ln_init_devs[age_idx, , drop = FALSE]
              tmp_ln_init_devs[is.na(age_idx), ] <- 0
            }
          }
        }

        # input age deviations
        if(R0[p,r,1,sim] != 0) {
          sim_env$ln_InitDevs[p,r,,,sim] <- tmp_ln_init_devs
        } else {
          sim_env$ln_InitDevs[p,r,,,sim] <- 0
        }

      } # end r loop
    } # end p loop


    # Get initial fished NAA
    Init_Fished_NAA = Get_Init_NAA(
      init_age_strc = init_age_strc, # initial age structure
      init_iter = n_ages * 5, # if init_age_strc == 0, number of iterations to run
      n_pop = n_pop, # number of populations
      n_regions = n_regions, # regions
      n_sexes = n_sexes, # sexes
      n_ages = n_ages, # ages
      n_seas = n_seas, # seasons
      n_fish_fleets = n_fish_fleets, # number of fishery fleets
      seasdur = seasdur,  # fracion of time in season
      natmort = array(natmort[,,1,,,,sim], dim = c(n_pop, n_regions, n_seas, n_ages, n_sexes)), # natural mortality in first year
      init_F = init_F, # initial F applied (0 for unfished)\
      dmr = array(dmr[,1,,,sim], dim = c(n_regions, n_seas, n_fish_fleets)), # discard mortality rate
      fish_sel = array(fish_sel[,,1,,,,,sim], dim = c(n_pop, n_regions, n_seas, n_ages, n_sexes, n_fish_fleets)), # total fishery selectivity in first year
      ret_sel = array(ret_sel[,,1,,,,,sim], dim = c(n_pop, n_regions, n_seas, n_ages, n_sexes, n_fish_fleets)), # retained selectivity in first year
      R0_r = if(use_rinit == 0) array(R0[,,1,sim], dim = c(n_pop, n_regions)) else array(rinit[,,sim], dim = c(n_pop, n_regions)), # regional mean or virgin recruitment
      rec_seas_prop = get_sim_rec_seas_prop(sim_env, 1, sim), # recruitment seasonal apportionment in first year
      rec_settle_frac = sim_env$rec_settle_frac, # when in the season recruits settle
      sexratio = array(sexratio[,,1,,sim], dim = c(n_pop, n_regions, n_sexes)), # sex ratio in first year
      Movement = array(Movement[,,,1,,,,sim], dim = c(n_pop, n_regions, n_regions, n_seas, n_ages, n_sexes)), # movement in first year
      do_recruits_move = do_recruits_move, # whether recruits move
      ln_InitDevs = array(ln_InitDevs[,,,,sim], dim = c(n_pop, n_regions, n_ages - 1, n_sexes)), # initial deviations
      # Movement / mortality sequencing must match the estimation model, otherwise the
      # operating model's initial age structure is built under a different set of dynamics
      Mrate = if(is.null(Mrate)) NULL else array(Mrate[,,,1,,,,sim], dim = c(n_pop, n_regions, n_regions, n_seas, n_ages, n_sexes)), # rates in first year
      move_steps = if(is.null(move_steps)) NULL else list(seas = move_steps$seas, len = move_steps$len, # each step's rates in first year
                                                          Mrate = array(move_steps$Mrate[,,,1,,,,sim], dim = c(n_pop, n_regions, n_regions, length(move_steps$len), n_ages, n_sexes))),
      move_timing = move_timing,
      expm_nsub = expm_nsub # matrix exponential the annual cycle uses
    )

    # Get initial unfished NAA
    Init_Unfished_NAA = Get_Init_NAA(
      init_age_strc = init_age_strc, # initial age structure
      init_iter = n_ages * 5, # if init_age_strc == 0, number of iterations to run
      n_pop = n_pop, # number of populations
      n_regions = n_regions, # regions
      n_sexes = n_sexes, # sexes
      n_ages = n_ages, # ages
      natmort = array(natmort[,,1,,,,sim], dim = c(n_pop, n_regions, n_seas, n_ages, n_sexes)), # natural mortality in first year
      init_F = array(0, dim = c(n_regions, n_seas, n_fish_fleets)), # initial F applied (0 for unfished)
      dmr = array(0, dim = c(n_regions, n_seas, n_fish_fleets)), # dmr applied (0 for unfished)
      n_seas = n_seas, # seasons
      n_fish_fleets = n_fish_fleets, # number of fishery fleets
      seasdur = seasdur,  # fracion of time in season
      rec_seas_prop = get_sim_rec_seas_prop(sim_env, 1, sim), # recruitment seasonal apportionment in first year
      rec_settle_frac = sim_env$rec_settle_frac, # when in the season recruits settle
      fish_sel = array(fish_sel[,,1,,,,,sim], dim = c(n_pop, n_regions, n_seas, n_ages, n_sexes, n_fish_fleets)), # total fishery selectivity in first year
      ret_sel = array(ret_sel[,,1,,,,,sim], dim = c(n_pop, n_regions, n_seas, n_ages, n_sexes, n_fish_fleets)), # retained selectivity in first year
      R0_r = if(use_rinit == 0) array(R0[,,1,sim], dim = c(n_pop, n_regions)) else array(rinit[,,sim], dim = c(n_pop, n_regions)), # regional mean or virgin recruitment
      sexratio = array(sexratio[,,1,,sim], dim = c(n_pop, n_regions, n_sexes)), # sex ratio in first year
      Movement = array(Movement[,,,1,,,,sim], dim = c(n_pop, n_regions, n_regions, n_seas, n_ages, n_sexes)), # movement in first year
      do_recruits_move = do_recruits_move, # whether recruits move
      ln_InitDevs = array(ln_InitDevs[,,,,sim], dim = c(n_pop, n_regions, n_ages - 1, n_sexes)), # initial deviations
      Mrate = if(is.null(Mrate)) NULL else array(Mrate[,,,1,,,,sim], dim = c(n_pop, n_regions, n_regions, n_seas, n_ages, n_sexes)), # rates in first year
      move_steps = if(is.null(move_steps)) NULL else list(seas = move_steps$seas, len = move_steps$len, # each step's rates in first year
                                                          Mrate = array(move_steps$Mrate[,,,1,,,,sim], dim = c(n_pop, n_regions, n_regions, length(move_steps$len), n_ages, n_sexes))),
      move_timing = move_timing,
      expm_nsub = expm_nsub # matrix exponential the annual cycle uses
    )

    # Input into model arrays and assign back to simulation environment (first year and first season)
    sim_env$NAA[,,1,1,,,sim] = Init_Fished_NAA
    sim_env$NAA0[,,1,1,,,sim] = Init_Unfished_NAA

  })

} # end function

#' Draw the recruitment deviations for a year
#'
#' Writes each population and region's log recruitment deviation into
#' \code{sim_env$ln_RecDevs[, , y, sim]}, scaling \code{rec_devs_z} from
#' \code{\link{Setup_sim_env}} so the deviations do not depend on the observation draws.
#' Under \code{rec_lag = 0}, \code{\link{run_annual_cycle}} draws year \code{y}'s deviations
#' at the end of year \code{y - 1}, so catch advice for year \code{y} can be converted to F
#' knowing its recruits.
#'
#' @details
#' \itemize{
#'   \item Every region of every population draws its own deviation, unless a fit shares them
#'     (see \code{\link{get_fit_rec_devs_draws}}), and populations with \code{R0 = 0} get
#'     zero deviations
#'   \item \code{RecDevs_model} sets the mean of the draw: zero for iid, the previous year's
#'     deviation for a random walk, and \code{RecDevs_rho} times it for an AR1
#'   \item Only iid and AR1 deviations are bias corrected, since a random walk has no
#'     stationary variance
#'   \item A year covered by \code{Rec_input} draws nothing, and a year covered by
#'     \code{ln_RecDevs_input} uses those deviations
#' }
#'
#' @param y Year index.
#' @param sim Replicate index.
#' @param sim_env Simulation environment from \code{\link{Setup_sim_env}}, modified in place
#'   (\code{ln_RecDevs}).
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
draw_sim_rec_devs <- function(y,
                              sim,
                              sim_env) {

  sim_env$y    <- y
  sim_env$sim  <- sim
  # inside with() R finds sim_env in this environment before the script that built it, so name this
  # environment inside itself. it is the same object under a second name, not a copy
  sim_env$sim_env <- sim_env

  with(sim_env, {

    # whether to switch sigmaR
    sigmaR_switch_use <- if(exists("sigmaR_switch")) sigmaR_switch else 1

    # a year read from Rec_input has its deviation backed out of the input instead
    use_rec_input <- exists("Rec_input") && (y <= dim(Rec_input)[3])
    tmp_ln_rec_devs <- NULL

    # which regions rec devs are zero or not
    use_dev_input <- !use_rec_input && !is.null(sim_env$ln_RecDevs_input) && y <= dim(sim_env$ln_RecDevs_input)[3]
    if(use_dev_input) sim_env$ln_RecDevs[,,y,sim] <- ln_RecDevs_input[,,y,sim] * (R0[,,y,sim] != 0)

    if(!use_rec_input && !use_dev_input) {
      for(p in 1:n_pop) {

        # reset deviations for each population (draws for each popn)
        if(n_pop > 1) tmp_ln_rec_devs <- NULL

        for(r in 1:n_regions) {

          # if local DD and n_pop = 1, reset deviations for each region (draws for each region)
          if(n_pop == 1 && rec_dd == 0) tmp_ln_rec_devs <- NULL

          # get rec devs
          sigma_idx <- ifelse(n_pop == 1 && rec_dd == 0, r, natal_region[p])
          sigmaR_yr <- exp(ln_sigmaR[if(y < sigmaR_switch_use) 1 else 2, p, sigma_idx]) # early or late sigma, by year

          # setup bias correction here
          bc_pe <- if(exists("bias_correct_pe")) bias_correct_pe else 1 # for backwards compatibility
          # rw has no stationary variance to correct against
          if(bc_pe == 0) {
            rec_corr <- 0 # no correction
          } else if(RecDevs_model == 1) {
            rec_corr <- sigmaR_yr^2 / 2 # iid
          } else if(RecDevs_model == 3) {
            rec_corr <- sigmaR_yr^2 / (2 * (1 - RecDevs_rho[p,r]^2)) # ar1
          } else {
            rec_corr <- 0
          }
          dev_mu <- if(is.null(sim_env$rec_devs_center)) -rec_corr else sim_env$rec_devs_center[p,r] # the fit's own mean, when its penalty is about that
          dev_sd <- sigmaR_yr

          if(RecDevs_model != 1 && y > 1) {
            prev_dev <- sim_env$ln_RecDevs[p,r,y - 1,sim]
            dev_mu <- if(RecDevs_model == 2) prev_dev else -rec_corr + RecDevs_rho[p,r] * (prev_dev + rec_corr) # the ar1 step about that center
          }

          # get staionary marginal for ar1
          if(RecDevs_model == 3 && y == 1) dev_sd <- dev_sd / sqrt(1 - RecDevs_rho[p,r]^2)

          # if using a dsem, rec devs already drawn, otherwise, scale the innovation Setup_sim_env drew for this cell
          dsem_cell <- dsem_drawn$ln_RecDevs[p,r,y]
          if(dsem_cell) {
            tmp_ln_rec_devs <- sim_env$ln_RecDevs[p,r,y,sim]
          } else if(is.null(sim_env$rec_devs_z)) {
            tmp_ln_rec_devs <- stats::rnorm(1, dev_mu, dev_sd) # an environment Setup_sim_env did not build
          } else {
            tmp_ln_rec_devs <- dev_mu + dev_sd * sim_env$rec_devs_z[p,r,y,sim]
          }

          # input devs here
          if(R0[p,r,y,sim] != 0) {
            sim_env$ln_RecDevs[p,r,y,sim] <- tmp_ln_rec_devs
          } else {
            sim_env$ln_RecDevs[p,r,y,sim] <- 0
          }

        } # end r loop
      } # end p loop

      # regions or populations that share a deviation in the fit take one draw
      if(!is.null(sim_env$rec_devs_cell)) sim_env$ln_RecDevs[,,y,sim] <- as.vector(sim_env$ln_RecDevs[,,y,sim])[rec_devs_cell] * as.vector(R0[,,y,sim] != 0)
    } # end if not Rec_input
  })

  return(invisible(NULL))

} # end function


#' How a fit shares and centers its recruitment deviations
#'
#' A closed loop draws recruitment deviations past the fit with
#' \code{\link{draw_sim_rec_devs}}. These are the regions and populations that take the same
#' deviation in the fit, and the mean its penalty is centered on under
#' \code{RecDevs_pen_center = "own_mean"}.
#'
#' @param data,pars,rep Data, parameter and report lists from the fit.
#'
#' @return A list with \code{cell} \code{[n_pop x n_regions]}, which is the same number for
#'   populations and regions that share a deviation, and \code{center}
#'   \code{[n_pop x n_regions]}, the mean of the deviations, or \code{NULL} when the penalty is
#'   centered on the bias-corrected mean.
#'
#' @keywords internal
get_fit_rec_devs_draws <- function(data, pars, rep) {

  ln_RecDevs <- pars$ln_RecDevs
  n_pop <- dim(ln_RecDevs)[1]
  n_regions <- dim(ln_RecDevs)[2]
  n_dev_yrs <- dim(ln_RecDevs)[3]

  # map of the deviations. the same number is the same parameter, and NA is a fixed deviation
  if(is.null(data$map_ln_RecDevs)) {
    map <- array(seq_along(ln_RecDevs), dim = dim(ln_RecDevs)) # no map, so none are shared
  } else {
    map <- array(data$map_ln_RecDevs, dim = dim(ln_RecDevs))
  }

  # Which populations and regions share a deviation --------------------------
  # cell numbers the populations and regions, and each one starts with its own number, i.e. its own draw.
  # those that share a deviation all take the number of the first of them, so they get the same draw
  cell <- array(seq_len(n_pop * n_regions), dim = c(n_pop, n_regions))
  est_yrs <- which(apply(!is.na(map), 3, any)) # years with an estimated deviation

  if(length(est_yrs) > 0) {

    # sharing is read from the last estimated year, since the draws carry on from there
    map_last_yr <- array(map[,,max(est_yrs)], dim = c(n_pop, n_regions))
    map_last_yr[rep$rec_region_prop == 0] <- NA # no recruits here, so nothing to share

    for(p in 1:n_pop) {
      for(r in 1:n_regions) {
        if(is.na(map_last_yr[p,r])) next # fixed or without recruits, so it keeps its own number
        sharing <- which(map_last_yr == map_last_yr[p,r]) # everyone with this deviation, itself included
        cell[p,r] <- sharing[1]
      } # end r loop
    } # end p loop

  } # end if any deviations are estimated

  # Mean the draws are centered on -------------------------------------------
  # only when the penalty is centered on the deviations' own mean. it is the mean of the estimated
  # deviations in the years under the late sigmaR, which is the sigmaR the draws use
  center <- NULL
  if(isTRUE(data$RecDevs_pen_center == 1)) {

    first_late_yr <- if(is.null(data$sigmaR_switch)) 1 else data$sigmaR_switch
    late_yrs <- first_late_yr:n_dev_yrs
    center <- array(0, dim = c(n_pop, n_regions))

    for(p in 1:n_pop) {
      for(r in 1:n_regions) {
        is_est <- as.numeric(!is.na(map[p,r,late_yrs])) # one if estimated, zero if fixed
        center[p,r] <- dev_own_mean(ln_RecDevs[p,r,late_yrs], is_est)
      } # end r loop
    } # end p loop

  } # end if centered on their own mean

  return(list(cell = cell, center = center))

} # end function


#' One replicate's recruitment deviations, drawn from the fit's penalty
#'
#' Deviations over the first \code{n_cond_yrs} years are the fit's. After them, every
#' deviation the fit penalizes is drawn from the penalty in
#' \code{\link{get_rec_devs_penalty}}, which are iid deviations about the bias-corrected mean (or the
#' fit's own mean under \code{RecDevs_pen_center = 1}), a random walk from the previous
#' year, or an AR1 about its bias-corrected mean. Each sd is divided by
#' \eqn{\sqrt{w}}, where \eqn{w} is the cell's \code{Wt_Rec}.
#'
#' Deviations the fit does not penalize keep the fit's value, including those mapped off, the first
#' years under \code{dont_pen_recdev_first}, a random walk's first year under its diffuse
#' start, a zero weight, or a region with no recruits. Cells sharing a level get one draw,
#' and years past the fit's deviations are zero, as in the estimation model.
#'
#' @param data Data list from the fitted model, or one replicate's version of it.
#' @param pars Parameter list from the fitted model, or one replicate's version of it.
#' @param rep Report list from the fitted model, or one replicate's version of it.
#' @param n_cond_yrs Number of years whose deviations stay at the fit's.
#' @param n_yrs Number of years in the operating model.
#' @param map_RecDevs The fit's map for \code{ln_RecDevs}, with \code{NA} for fixed cells
#'   (default = \code{NULL}, every cell estimated).
#'
#' @return Log recruitment deviations \code{[n_pop x n_regions x n_yrs]}.
#'
#' @keywords internal
rec_devs_past_fit <- function(data, pars, rep, n_cond_yrs, n_yrs, map_RecDevs = NULL) {

  fit_devs <- pars$ln_RecDevs
  n_pop <- dim(fit_devs)[1]
  n_regions <- dim(fit_devs)[2]
  n_fit_dev_yrs <- dim(fit_devs)[3]
  n_dev_yrs <- min(n_fit_dev_yrs, n_yrs)
  devs <- array(0, dim = c(n_pop, n_regions, n_yrs)) # years past the fit's deviations take none
  devs[,,seq_len(n_dev_yrs)] <- fit_devs[,,seq_len(n_dev_yrs)]

  # the penalty's own switch and sharing, every cell its own level when the fit gives none
  if(is.null(data$map_ln_RecDevs)) {
    pen_map <- array(seq_along(fit_devs), dim = dim(fit_devs))
  } else {
    pen_map <- array(data$map_ln_RecDevs, dim = dim(fit_devs))
  }
  if(!is.null(map_RecDevs)) pen_map[is.na(array(map_RecDevs, dim = dim(fit_devs)))] <- NA # a data list not yet synced to the map still penalizes them
  pen_wt <- array(if(is.null(data$Wt_Rec)) 1 else data$Wt_Rec, dim = dim(fit_devs))
  PE_model <- if(is.null(data$RecDevs_model)) 1 else data$RecDevs_model
  own_mean <- isTRUE(data$RecDevs_pen_center == 1)
  init_sd <- if(is.null(data$RecDevs_rw_init_sigma)) 5 else data$RecDevs_rw_init_sigma
  sigmaR_switch <- if(is.null(data$sigmaR_switch)) 1 else data$sigmaR_switch
  if(is.null(pars$RecDevs_rho)) {
    rho <- array(0, dim = c(n_pop, n_regions))
  } else {
    rho <- array(rho_trans(pars$RecDevs_rho), dim = c(n_pop, n_regions))
  }
  ramp <- rep$bias_ramp
  shared_draw <- list() # the value each shared penalty level drew

  for(y in seq_len(n_dev_yrs)) {

    if(y <= n_cond_yrs) next # the fit's own year

    for(p in seq_len(n_pop)) {
      for(r in seq_len(n_regions)) {

        # unpenalized cells keep the fit's value, and a shared level takes the draw it already made
        no_recruits <- isTRUE(data$rec_region_prop_spec == 1) && rep$rec_region_prop[p,r] == 0
        if(is.na(pen_map[p,r,y]) || pen_wt[p,r,y] == 0 || no_recruits) next
        level <- as.character(pen_map[p,r,y])
        if(!is.null(shared_draw[[level]])) {
          devs[p,r,y] <- shared_draw[[level]]
          next
        }

        regime <- if(y < sigmaR_switch) 1 else 2
        sigma <- exp(pars$ln_sigmaR[regime,p,r])
        draw_sd <- sigma / sqrt(pen_wt[p,r,y])

        # independent, about the bias-corrected mean or the fit's own mean over the regime's years
        if(PE_model == 1) {
          regime_yrs <- if(regime == 1) seq_len(sigmaR_switch - 1) else sigmaR_switch:n_fit_dev_yrs
          if(own_mean) {
            center <- dev_own_mean(fit_devs[p,r,regime_yrs], as.numeric(!is.na(pen_map[p,r,regime_yrs])))
          } else {
            center <- -sigma^2 / 2 * ramp[y]
          }
          devs[p,r,y] <- stats::rnorm(1, center, draw_sd)
        }

        # a walk steps from the previous calendar year, and a diffuse first year leaves the level to the fit
        if(PE_model == 2) {
          if(y == 1 && !is.na(init_sd)) next
          devs[p,r,y] <- stats::rnorm(1, if(y == 1) 0 else devs[p,r,y - 1], draw_sd)
        }

        # an ar1 about its centered mean, year one at the stationary sd
        if(PE_model == 3) {
          center <- -sigma^2 / (2 * (1 - rho[p,r]^2)) * ramp[y]
          if(y == 1) {
            devs[p,r,y] <- stats::rnorm(1, center, draw_sd / sqrt(1 - rho[p,r]^2))
          } else {
            sigma_prev <- exp(pars$ln_sigmaR[if(y - 1 < sigmaR_switch) 1 else 2, p, r])
            center_prev <- -sigma_prev^2 / (2 * (1 - rho[p,r]^2)) * ramp[y - 1]
            devs[p,r,y] <- stats::rnorm(1, center + rho[p,r] * (devs[p,r,y - 1] - center_prev), draw_sd)
          }
        }

        shared_draw[[level]] <- devs[p,r,y]

      } # end r loop
    } # end p loop
  } # end y loop

  return(devs)

} # end rec_devs_past_fit

#' One replicate's initial age deviations, drawn from the fit's penalty
#'
#' Each initial age deviation the fit penalizes is drawn from the penalty in
#' \code{\link{get_init_devs_penalty}}, about the bias-corrected mean at the year the age
#' was born (no correction under a random walk), or the fit's own mean under
#' \code{InitDevs_pen_center = 1}. The sd is the early recruitment sd (its stationary value
#' under an AR1) divided by \eqn{\sqrt{w}}, where \eqn{w} is the cell's \code{Wt_Init_Rec}.
#' Under \code{Use_init_sex_pen}, a later sex is drawn from both penalties, given the first
#' sex's draw.
#'
#' Deviations the fit does not penalize keep the fit's value, which is all of them under
#' \code{equil_init_age_strc} \code{0} or \code{4} or \code{Use_InitDevs_pen = 0}, and cells
#' sharing a level get one draw.
#'
#' @param data Data list from the fitted model, or one replicate's version of it.
#' @param pars Parameter list from the fitted model, or one replicate's version of it.
#' @param rep Report list from the fitted model, or one replicate's version of it.
#' @param map_InitDevs The fit's map for \code{ln_InitDevs}, with \code{NA} for fixed cells
#'   (default = \code{NULL}, every cell estimated).
#'
#' @return Initial age deviations \code{[n_pop x n_regions x (n_ages - 1) x n_sexes]}.
#'
#' @keywords internal
init_devs_past_fit <- function(data, pars, rep, map_InitDevs = NULL) {

  fit_devs <- pars$ln_InitDevs
  if(length(dim(fit_devs)) == 3) fit_devs <- array(fit_devs, dim = c(dim(fit_devs), 1)) # one curve shared by every sex
  devs <- fit_devs
  structure <- if(is.null(data$equil_init_age_strc)) 2 else data$equil_init_age_strc
  if(!structure %in% c(1, 2, 3) || isTRUE(data$Use_InitDevs_pen == 0)) return(devs) # nothing penalized, so nothing to draw from

  dev_dim <- dim(fit_devs)
  n_init_ages <- dev_dim[3]
  n_init_sexes <- dev_dim[4]
  # the ages the penalty covers, with the first age of each shared age, as get_init_devs_penalty reads them
  shared <- data$init_age_devs_shared
  if(structure == 1) {
    init_idx <- seq_len(length(data$ages) - 2)
  } else if(structure == 2) {
    init_idx <- seq_len(n_init_ages)
  } else {
    init_idx <- which(!is.na(shared) & !duplicated(shared))
  }

  # which cells the penalty reads, how they share, and the weight it takes
  pen_use <- array(0, dim = dev_dim)
  if(is.null(data$init_devs_pen_use)) pen_use[,,,1] <- 1 else pen_use[] <- data$init_devs_pen_use
  if(is.null(data$map_ln_InitDevs)) {
    pen_map <- array(seq_along(fit_devs), dim = dev_dim)
  } else {
    pen_map <- array(data$map_ln_InitDevs, dim = dev_dim)
  }
  if(!is.null(map_InitDevs)) pen_map[is.na(array(map_InitDevs, dim = dev_dim))] <- NA # a data list not yet synced to the map
  pen_wt <- array(if(is.null(data$Wt_Init_Rec)) 1 else data$Wt_Init_Rec, dim = dev_dim)
  PE_model <- if(is.null(data$RecDevs_model)) 1 else data$RecDevs_model
  ramp <- if(is.null(rep$init_bias_ramp)) rep(rep$bias_ramp[1], n_init_ages) else rep$init_bias_ramp
  sex_tie <- isTRUE(data$Use_init_sex_pen == 1) && n_init_sexes > 1
  shared_draw <- list() # the value each shared level drew

  for(p in seq_len(dev_dim[1])) {
    for(r in seq_len(dev_dim[2])) {

      if(isTRUE(data$rec_region_prop_spec == 1) && rep$rec_region_prop[p,r] == 0) next # no recruits, no penalty

      # the early sigma, stationary under an ar1, and the center the penalty reads at each age
      sigma <- exp(pars$ln_sigmaR[1,p,r])
      if(PE_model == 3) sigma <- sigma / sqrt(1 - rho_trans(pars$RecDevs_rho[p,r])^2)
      if(isTRUE(data$InitDevs_pen_center == 1)) {
        center <- rep(dev_own_mean(fit_devs[p,r,init_idx,], pen_use[p,r,init_idx,]), length(init_idx))
      } else if(PE_model == 2) {
        center <- rep(0, length(init_idx))
      } else {
        center <- -sigma^2 / 2 * ramp[init_idx]
      }

      for(s in seq_len(n_init_sexes)) {
        for(k in seq_along(init_idx)) {

          a <- init_idx[k]
          if(is.na(pen_map[p,r,a,s])) next # fixed, so the fit's value
          level <- as.character(pen_map[p,r,a,s])
          if(!is.null(shared_draw[[level]])) {
            devs[p,r,a,s] <- shared_draw[[level]] # a sex or region sharing a drawn parameter
            next
          }
          if(pen_use[p,r,a,s] == 0 || pen_wt[p,r,a,s] == 0) next # estimated but unpenalized

          draw_mean <- center[k]
          draw_sd <- sigma / sqrt(pen_wt[p,r,a,s])

          # a later sex tied to the first, using the product of both normals, given the first sex's draw
          if(sex_tie && s > 1) {
            tie_sd <- exp(data$ln_sigma_init_sex)
            precision <- 1 / draw_sd^2 + 1 / tie_sd^2
            draw_mean <- (draw_mean / draw_sd^2 + devs[p,r,a,1] / tie_sd^2) / precision
            draw_sd <- sqrt(1 / precision)
          }

          devs[p,r,a,s] <- stats::rnorm(1, draw_mean, draw_sd)
          shared_draw[[level]] <- devs[p,r,a,s]

        } # end k loop
      } # end s loop
    } # end r loop
  } # end p loop

  # the later ages of a shared age read the same parameter as its first age, so they take its draw
  for(level in names(shared_draw)) {
    devs[!is.na(pen_map) & as.character(pen_map) == level] <- shared_draw[[level]]
  } # end level loop

  return(devs)

} # end init_devs_past_fit

#' Deterministic recruitment for a year
#'
#' Recruitment from the stock-recruitment curve, before deviations, at the spawning biomass
#' in \code{SSB_vals}. This lets the recruits from a trial F's spawning biomass be computed
#' without running the year.
#'
#' @param y Year index.
#' @param sim Replicate index.
#' @param sim_env Simulation environment from \code{\link{Setup_sim_env}}, modified in place
#'   (\code{sbpr_table_cache}).
#' @param SSB_vals Spawning biomass \code{[n_pop x n_regions x n_yrs]}.
#'
#' @return Deterministic recruitment \code{[n_pop x n_regions]}.
#'
#' @keywords internal
sim_det_recruitment <- function(y,
                                sim,
                                sim_env,
                                SSB_vals) {

  sim_env$y    <- y
  sim_env$sim  <- sim
  sim_env$det_rec_SSB <- SSB_vals # the with() block below cannot see this function's arguments
  # inside with() R finds sim_env in this environment before the script that built it, so name this
  # environment inside itself. it is the same object under a second name, not a copy
  sim_env$sim_env <- sim_env

  with(sim_env, {

    # get R0 proportion
    rec_region_prop_y <- array(t(apply(R0[,,y,sim, drop = FALSE], c(1), function(x) x / sum(x))), dim = c(n_pop, n_regions))

    # whether or not we need sbpr table
    needs_sbpr_rebuild <- recruitment_opt %in% c(1, 2) && (
      is.null(sim_env$sbpr_table_cache) ||
      sim_env$sbpr_table_cache$sim != sim ||
      !isTRUE(all.equal(sim_env$sbpr_table_cache$rec_region_prop, rec_region_prop_y))
    )

    # rebuild sbpr table
    if(needs_sbpr_rebuild) {
      sim_env$sbpr_table_cache <- list(
        sim = sim,
        rec_region_prop = rec_region_prop_y,
        table = Get_SBPR_Table(
          rec_dd = rec_dd,
          rec_region_prop = rec_region_prop_y,
          rec_seas_prop = get_sim_rec_seas_prop(sim_env, SR_ref_yr, sim),
          rec_settle_frac = sim_env$rec_settle_frac,
          n_pop = n_pop,
          n_regions = n_regions,
          n_ages = n_ages,
          n_fish_fleets = n_fish_fleets,
          WAA = array(WAA[,,SR_ref_yr,,,1,sim], dim = c(n_pop, n_regions, n_seas, n_ages)),
          MatAA = array(MatAA[,,SR_ref_yr,,,1,sim], dim = c(n_pop, n_regions, n_seas, n_ages)),
          natmort = array(natmort[,,SR_ref_yr,,,1,sim], dim = c(n_pop, n_regions, n_seas, n_ages)),
          Movement = array(Movement[,,,SR_ref_yr,,,1,sim], dim = c(n_pop, n_regions, n_regions, n_seas, n_ages)),
          sgl_seas_spawning_movement = array(sgl_seas_spawning_movement[,,,SR_ref_yr,,1,sim], dim = c(n_pop, n_regions, n_regions, n_ages)),
          use_spawning_movement = sim_env$use_spawning_movement,
          do_recruits_move = do_recruits_move,
          t_spawn = t_spawn,
          init_F = init_F,
          dmr = array(dmr[,SR_ref_yr,,,sim], dim = c(n_regions, n_seas, n_fish_fleets)),
          fish_sel = array(fish_sel[,,SR_ref_yr,,,1,,sim], dim = c(n_pop, n_regions, n_seas, n_ages, n_fish_fleets)),
          ret_sel = array(ret_sel[,,SR_ref_yr,,,1,,sim], dim = c(n_pop, n_regions, n_seas, n_ages, n_fish_fleets)),
          n_seas = n_seas,
          spawn_seas = spawn_seas,
          seasdur = seasdur,
          sexratio_f = if(n_sexes == 1) array(0.5, dim = c(n_pop, n_regions)) else array(sexratio[,,SR_ref_yr,1,sim], dim = c(n_pop, n_regions)),
          Mrate = if(is.null(Mrate)) NULL else array(Mrate[,,,SR_ref_yr,,,1,sim], dim = c(n_pop, n_regions, n_regions, n_seas, n_ages)),
          move_steps = if(is.null(move_steps)) NULL else list(seas = move_steps$seas, len = move_steps$len, Mrate = array(move_steps$Mrate[,,,SR_ref_yr,,,1,sim], dim = c(n_pop, n_regions, n_regions, length(move_steps$len), n_ages))), # each step's rates, if seasons are split
          move_timing = move_timing,
          expm_nsub = expm_nsub
        )
      )
    }

    # whether we need to use sbpr table
    sbpr_table_use <- if(recruitment_opt %in% c(1, 2)) sim_env$sbpr_table_cache$table else NULL

    # Get deterministic recruitment
    tmp_det_rec <- Get_Det_Recruitment(recruitment_model = recruitment_opt,
                                       rec_dd = rec_dd,
                                       y = y,
                                       rec_lag = rec_lag,
                                       R0 = apply(R0[,,y,sim, drop = FALSE], 1, sum), # sum to get global R0
                                       rec_region_prop = rec_region_prop_y,
                                       rec_seas_prop = get_sim_rec_seas_prop(sim_env, SR_ref_yr, sim),
                                       rec_settle_frac = sim_env$rec_settle_frac,
                                       h = array(h[,,y,sim], dim = c(n_pop, n_regions)),
                                       n_pop = n_pop,
                                       n_regions = n_regions,
                                       n_ages = n_ages,
                                       natal_region = natal_region,

                                       # every input to unfished SSB0 is taken at SR_ref_yr, female quantities only
                                       sexratio_f = if(n_sexes == 1) array(0.5, dim = c(n_pop, n_regions)) else array(sexratio[,,SR_ref_yr,1,sim], dim = c(n_pop, n_regions)),
                                       WAA = array(WAA[,,SR_ref_yr,,,1,sim], dim = c(n_pop, n_regions, n_seas, n_ages)),
                                       MatAA = array(MatAA[,,SR_ref_yr,,,1,sim], dim = c(n_pop, n_regions, n_seas, n_ages)),
                                       natmort = array(natmort[,,SR_ref_yr,,,1,sim], dim = c(n_pop, n_regions, n_seas, n_ages)),
                                       stray_rate = array(stray_rate[,SR_ref_yr,sim], dim = c(n_pop)),
                                       stray_rate_yrs = array(stray_rate[,,sim], dim = dim(stray_rate)[1:2]), # strays of each year's spawners
                                       Movement = array(Movement[,,,SR_ref_yr,,,1,sim], dim = c(n_pop, n_regions, n_regions, n_seas, n_ages)),
                                       sgl_seas_spawning_movement = array(sgl_seas_spawning_movement[,,,SR_ref_yr,,1,sim], dim = c(n_pop, n_regions, n_regions, n_ages)),
                                       use_spawning_movement = sim_env$use_spawning_movement,
                                       SSB_vals = det_rec_SSB,
                                       n_fish_fleets = n_fish_fleets,
                                       t_spawn = t_spawn,
                                       n_seas = n_seas,
                                       spawn_seas = spawn_seas,
                                       seasdur = seasdur,
                                       do_recruits_move = do_recruits_move,
                                       init_F = init_F, # initial F applied
                                       dmr = array(dmr[,SR_ref_yr,,,sim], dim = c(n_regions, n_seas, n_fish_fleets)), # discard mortality rate
                                       fish_sel = array(fish_sel[,,SR_ref_yr,,,1,,sim], dim = c(n_pop, n_regions, n_seas, n_ages, n_fish_fleets)), # total fishery selectivity at SR_ref_yr
                                       ret_sel = array(ret_sel[,,SR_ref_yr,,,1,,sim], dim = c(n_pop, n_regions, n_seas, n_ages, n_fish_fleets)), # retained fishery selectivity at SR_ref_yr
                                       Mrate = if(is.null(Mrate)) NULL else array(Mrate[,,,SR_ref_yr,,,1,sim], dim = c(n_pop, n_regions, n_regions, n_seas, n_ages)),
                                       move_steps = if(is.null(move_steps)) NULL else list(seas = move_steps$seas, len = move_steps$len, Mrate = array(move_steps$Mrate[,,,SR_ref_yr,,,1,sim], dim = c(n_pop, n_regions, n_regions, length(move_steps$len), n_ages))), # each step's rates, if seasons are split
                                       move_timing = move_timing,
                                       expm_nsub = expm_nsub,
                                       sbpr_table = sbpr_table_use
                                       )

    tmp_det_rec * get_sim_rec_pop_scale(sim_env, y, sim) # this year's split over populations
  })

} # end function

#' Generate recruitment for a year
#'
#' Multiplies deterministic recruitment from \code{\link{sim_det_recruitment}} by the
#' year's deviations from \code{\link{draw_sim_rec_devs}}, apportions it across sexes and
#' seasons, and writes it into age 1 of \code{NAA} and \code{NAA0}. A \code{Rec_input}
#' covering year \code{y} is used instead, with its deviation backed out.
#'
#' @param y Year index.
#' @param sim Replicate index.
#' @param sim_env Simulation environment from \code{\link{Setup_sim_env}}, modified in place
#'   (\code{ln_RecDevs}, \code{Rec}, \code{NAA} and \code{NAA0}).
#' @param seas Season recruitment first enters (default = \code{1}). Under
#'   \code{rec_lag = 0}, this is called with \code{seas = spawn_seas}, the first season
#'   this year's own spawning biomass is known (see \code{\link{apply_pop_dy}}).
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
generate_recruitment <- function(y,
                                 sim,
                                 sim_env,
                                 seas = 1) {

  # this year's deviations. under rec_lag 0 run_annual_cycle drew them at the end of last year
  if(sim_env$rec_lag != 0 || y == 1) draw_sim_rec_devs(y, sim, sim_env)
  tmp_det_rec <- sim_det_recruitment(y, sim, sim_env, SSB_vals = array(sim_env$SSB[,,,sim], dim = c(sim_env$n_pop, sim_env$n_regions, sim_env$n_yrs)))

  sim_env$y    <- y
  sim_env$sim  <- sim
  sim_env$seas <- seas
  # inside with() R finds sim_env in this environment before the script that built it, so name this
  # environment inside itself. it is the same object under a second name, not a copy
  sim_env$sim_env <- sim_env
  sim_env$tmp_det_rec <- tmp_det_rec

  with(sim_env, {

    # if Rec_input exists and year index is within bounds
    use_rec_input <- exists("Rec_input") && (y <= dim(Rec_input)[3])

    for(p in 1:n_pop) {
      for(r in 1:n_regions) {

        if(use_rec_input) { # if jut using recruitment input

          tmp_total_rec <- Rec_input[p,r,y,sim]

          if(isTRUE(tmp_det_rec[p,r] > 0) && tmp_total_rec > 0) { # back out the true ln Rec Devs from a conditioned fit if needed
            sim_env$ln_RecDevs[p,r,y,sim] <- log(tmp_total_rec / tmp_det_rec[p,r]) # the deviation the fit held, correction already inside it
          } else {
            sim_env$ln_RecDevs[p,r,y,sim] <- 0
          }

        } else {

          # apply deviation to determinstic rec
          tmp_total_rec <- tmp_det_rec[p,r] * exp(sim_env$ln_RecDevs[p,r,y,sim])
        }

        # input recruitment into the season it first enters the population
        for(s in 1:n_sexes) {
          sim_env$NAA[p,r,y,seas,1,s,sim] <- tmp_total_rec * get_sim_rec_seas_prop(sim_env, y, sim)[p,seas] * sexratio[p,r,y,s,sim] *
            get_settle_scale(natmort[p,r,y,seas,1,s,sim], seasdur[seas], sim_env$rec_settle_frac[p,seas])
        } # end s loop

        sim_env$Rec[p,r,y,sim] <- tmp_total_rec # Save annual recruitment estimates
        sim_env$NAA0[p,r,y,seas,1,,sim] = NAA[p,r,y,seas,1,,sim] # populate unfished NAA

      } # end r loop
    } # end p loop
  })

} # end function

# Biomass -------------------------------------------------------------------

#' Spawning biomass quantities for one year
#'
#' Slices the operating model's state at year \code{y}, the spawning season and replicate
#' \code{sim}, and passes it to \code{\link{biom_at_spawn}}, which the estimation model and
#' projections also use.
#'
#' @param y Year index.
#' @param seas Season index (the spawning season).
#' @param sim Replicate index.
#' @param sim_env Simulation environment.
#' @param NAA_s Numbers at age \code{[n_pop x n_regions x 1 x 1 x n_ages x n_sexes]} to use
#'   in place of the stored ones, for a trial F (default = \code{NULL}, read from
#'   \code{sim_env}).
#' @param ZAA_s Total mortality at age, dimensioned as \code{NAA_s}, for a trial F
#'   (default = \code{NULL}, read from \code{sim_env}).
#'
#' @return List of \code{Total_Biom_y}, \code{SSB_y}, \code{Dynamic_SSB0_y} and
#'   \code{eff_SSB_y}.
#'
#' @keywords internal
compute_biom_y_sim <- function(y, seas, sim, sim_env, NAA_s = NULL, ZAA_s = NULL) {

  n_pop <- sim_env$n_pop
  n_regions <- sim_env$n_regions
  n_seas <- sim_env$n_seas
  move_timing <- if(is.null(sim_env$move_timing)) 0 else sim_env$move_timing

  # drop sim dimension
  drop_sim <- function(x) {
    dim(x) <- dim(x)[-length(dim(x))]
    return(x)
  }

  propagates <- move_timing != 0 && n_regions > 1 # whether movement happens
  homes <- spawn_move_on(sim_env$use_spawning_movement, n_pop, n_seas) # whether homing happens
  # each season one step unless it is split
  if(is.null(sim_env$move_steps)) {
    seas_steps <- list(seas = seq_len(sim_env$n_seas), len = rep(1, sim_env$n_seas), Mrate = sim_env$Mrate)
  } else {
    seas_steps <- sim_env$move_steps
  }
  step_idx <- which(seas_steps$seas == seas) # the season's steps

  return(biom_at_spawn(
    NAA_s = if(is.null(NAA_s)) drop_sim(sim_env$NAA[,,y,seas,,,sim, drop = FALSE]) else NAA_s,
    NAA0_s = drop_sim(sim_env$NAA0[,,y,seas,,,sim, drop = FALSE]),
    WAA_s = drop_sim(sim_env$WAA[,,y,seas,,,sim, drop = FALSE]),
    MatAA_s = drop_sim(sim_env$MatAA[,,y,seas,,,sim, drop = FALSE]),
    ZAA_s = if(is.null(ZAA_s)) drop_sim(sim_env$ZAA[,,y,seas,,,sim, drop = FALSE]) else ZAA_s,
    natmort_s = drop_sim(sim_env$natmort[,,y,seas,,,sim, drop = FALSE]),
    spawn_move_s = if(homes) drop_sim(sim_env$sgl_seas_spawning_movement[,,,y,,,sim, drop = FALSE]) else NULL,
    stray_rate_y = if(n_pop > 1) sim_env$stray_rate[,y,sim] else NULL,
    t_spawn = sim_env$t_spawn,
    seasdur_seas = sim_env$seasdur[seas],
    n_seas = n_seas,
    n_pop = n_pop,
    n_regions = n_regions,
    n_ages = sim_env$n_ages,
    n_sexes = sim_env$n_sexes,
    natal_region = sim_env$natal_region,
    Movement_s = if(propagates) drop_sim(sim_env$Movement[,,,y,seas,,,sim, drop = FALSE]) else NULL,
    Mrate_s = if(propagates) drop_sim(seas_steps$Mrate[,,,y,step_idx,,,sim, drop = FALSE]) else NULL,
    len_s = seas_steps$len[step_idx],
    move_timing = move_timing,
    do_recruits_move = sim_env$do_recruits_move,
    expm_nsub = if(is.null(sim_env$expm_nsub)) 0 else sim_env$expm_nsub,
    pool_pops = n_pop > 1 && isTRUE(sim_env$rec_dd == 1) # every population on one stock-recruit curve
  ))

} # end function

# Annual Cycle --------------------------------------------------------------

#' Apply population dynamics within a year
#'
#' Runs the season loop for year \code{y}, with recruitment apportioned to later seasons,
#' movement, mortality, ageing into the next year, and the spawning biomass quantities. The
#' fished and unfished populations are tracked together, and numbers before and after
#' movement are stored in \code{NAA_bef} and \code{NAA_aft}.
#'
#' Note that under \code{rec_lag = 0}, recruitment depends on this year's own spawning
#' biomass, so \code{\link{generate_recruitment}} is called from here at
#' \code{spawn_seas}, as in the estimation model.
#'
#' @param y Year index.
#' @param sim Replicate index.
#' @param sim_env Simulation environment from \code{\link{Setup_sim_env}}, modified in place
#'   (\code{ZAA}, \code{NAA}, \code{NAA0}, \code{NAA_bef}, \code{NAA_aft},
#'   \code{Total_Biom}, \code{SSB}, \code{Dynamic_SSB0} and \code{eff_SSB}).
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
apply_pop_dy <- function(y, sim, sim_env) {

  sim_env$y   <- y
  sim_env$sim <- sim
  # inside with() R finds sim_env in this environment before the script that built it, so name this
  # environment inside itself. it is the same object under a second name, not a copy
  sim_env$sim_env <- sim_env

  with(sim_env, {

    for(seas in 1:n_seas) {

      # apportion recruitment across seasons already known from earlier this year.
      # under rec_lag == 0 spawn_seas generates and inserts its own share below
      if(if(rec_lag != 0) seas > 1 else seas > spawn_seas) {
        for(p in 1:n_pop) {
          for(r in 1:n_regions) {
            for(s in 1:n_sexes) {

              # accumulate recruits - fished
              sim_env$NAA[p,r,y,seas,1,s,sim] <- NAA[p,r,y,seas,1,s,sim] +
                Rec[p,r,y,sim] * get_sim_rec_seas_prop(sim_env, y, sim)[p,seas] * sexratio[p,r,y,s,sim] *
                get_settle_scale(natmort[p,r,y,seas,1,s,sim], seasdur[seas], sim_env$rec_settle_frac[p,seas])

              # accumulate recruits - unfished
              sim_env$NAA0[p,r,y,seas,1,s,sim] <- NAA0[p,r,y,seas,1,s,sim] +
                Rec[p,r,y,sim] * get_sim_rec_seas_prop(sim_env, y, sim)[p,seas] * sexratio[p,r,y,s,sim] *
                get_settle_scale(natmort[p,r,y,seas,1,s,sim], seasdur[seas], sim_env$rec_settle_frac[p,seas])

            } # end s loop
          } # end r loop
        } # end p loop
      }

      # Mortality and Ageing
      tmp_Fmort <- array(Fmort[,y,seas,,sim], dim = c(n_regions, n_fish_fleets))
      tmp_dmr <- array(dmr[,y,seas,,sim], dim = c(n_regions, n_fish_fleets))
      tmp_natmort <- array((natmort[,,y,seas,,,sim] * seasdur[seas]), dim = c(n_pop, n_regions, n_ages, n_sexes))

      for(p in 1:n_pop) {

        # Get retained catch selectivity
        tmp_fish_sel <- array(fish_sel[p,,y,seas,,,,sim], dim = c(n_regions, n_ages, n_sexes, n_fish_fleets)) # total selectivtiy
        tmp_ret_sel <- array(ret_sel[p,,y,seas,,,,sim], dim = c(n_regions, n_ages, n_sexes, n_fish_fleets)) # retained selectivity
        tmp_ret_FAA <- apply(sweep(tmp_fish_sel * tmp_ret_sel, c(1,4), tmp_Fmort, "*"), c(1,2,3), sum) # apply Frate to retained selectivity
        tmp_ret_FAA <- array(tmp_ret_FAA, dim = c(n_regions, n_ages, n_sexes)) # reshape

        # Get discarded catch selectivity
        tmp_disc_FAA <- apply(sweep(tmp_fish_sel * (1 - tmp_ret_sel), c(1,4), tmp_Fmort * tmp_dmr, "*"), c(1,2,3), sum) # apply Frate and dmr to discarded selectivity

        # Get natural mortality
        tmp_MAA <- array(tmp_natmort[p,,,,drop = FALSE], dim = c(n_regions, n_ages, n_sexes)) # reshape natural mortality

        # Get total mortality
        sim_env$ZAA[p,,y,seas,,,sim] <- tmp_MAA + tmp_ret_FAA + tmp_disc_FAA
      } # end p loop

      # Movement
      # Record values prior to movement
      NAA_bef[,,y,seas,,,sim] = NAA[,,y,seas,,,sim]

      # Movement is applied at the start of the season only under move_timing == 0; under
      # timings 1 and 2 it is folded into the mortality/ageing step at the end of the season.
      if(n_regions > 1 && move_timing == 0) {
        for(p in 1:n_pop) {

          if(do_recruits_move == 0) { # Recruits don't move
            for(a in 2:n_ages) { # apply movement after ageing processes - start movement at age 2
              for(s in 1:n_sexes) {
                sim_env$NAA[p,,y,seas,a,s,sim] <- t(NAA[p,,y,seas,a,s,sim]) %*% Movement[p,,,y,seas,a,s,sim] # Fished
                sim_env$NAA0[p,,y,seas,a,s,sim] <- t(NAA0[p,,y,seas,a,s,sim]) %*% Movement[p,,,y,seas,a,s,sim] # Unfished
              } # end s loop
            } # end a loop
          } # end if recruits don't move

          if(do_recruits_move == 1) { # Recruits move here
            for(a in 1:n_ages) {
              for(s in 1:n_sexes) {
                sim_env$NAA[p,,y,seas,a,s,sim] <- t(NAA[p,,y,seas,a,s,sim]) %*% Movement[p,,,y,seas,a,s,sim] # Fished
                sim_env$NAA0[p,,y,seas,a,s,sim] <- t(NAA0[p,,y,seas,a,s,sim]) %*% Movement[p,,,y,seas,a,s,sim] # Unfished
              } # end s loop
            } # end a loop
          } # end if
        } # end p loop

        # Record values after movement
        NAA_aft[,,y,seas,,,sim] = NAA[,,y,seas,,,sim]

      } # only compute if spatial

      # Compute Biomass Quantities + Recruitment (rec_lag == 0 only) --------
      if(rec_lag == 0 && seas == spawn_seas) {

        # SSB from survivors only, used to feed generate_recruitment() below.
        spawn_biom <- compute_biom_y_sim(y, seas, sim, sim_env)
        sim_env$SSB[,, y, sim] <- spawn_biom$SSB_y

        generate_recruitment(y, sim, sim_env, seas = spawn_seas)

        # Recruits just generated above missed this season's movement step so apply movement if needed.
        # Only under move_timing == 0; timings 1 and 2 pick them up in the end-of-season step.
        if(do_recruits_move == 1 && n_regions > 1 && move_timing == 0) {
          for(p in 1:n_pop) {
            for(s in 1:n_sexes) {
              sim_env$NAA[p,,y,seas,1,s,sim] <- t(NAA[p,,y,seas,1,s,sim]) %*% Movement[p,,,y,seas,1,s,sim]
              sim_env$NAA0[p,,y,seas,1,s,sim] <- t(NAA0[p,,y,seas,1,s,sim]) %*% Movement[p,,,y,seas,1,s,sim]
            } # end s loop
          } # end p loop
          NAA_aft[,,y,seas,1,,sim] <- NAA[,,y,seas,1,,sim]
        }

        # Recompute now that this year's recruits are included
        spawn_biom <- compute_biom_y_sim(y, seas, sim, sim_env)
        sim_env$Total_Biom[,, y, sim] <- spawn_biom$Total_Biom_y
        sim_env$SSB[,, y, sim] <- spawn_biom$SSB_y
        sim_env$Dynamic_SSB0[,,y,sim] <- spawn_biom$Dynamic_SSB0_y
        sim_env$eff_SSB[,y,sim] <- spawn_biom$eff_SSB_y

      } # end if rec_lag == 0 && seas == spawn_seas

      # Post-season state at every age, before the ageing shift. Under move_timing == 0
      # movement was applied above, so this reduces to the original elementwise survival.
      if(move_timing == 0 || n_regions == 1) {
        # array() guards against R dropping length-1 pop/region/sex dimensions
        sstep_NAA <- array(NAA[,,y,seas,1:n_ages,,sim] * exp(-ZAA[,,y,seas,1:n_ages,,sim]),
                           dim = c(n_pop, n_regions, n_ages, n_sexes))
        sstep_NAA0 <- array(NAA0[,,y,seas,1:n_ages,,sim] * exp(-(tmp_natmort[,,1:n_ages,])),
                            dim = c(n_pop, n_regions, n_ages, n_sexes))
      } else {
        sstep_NAA <- array(0, dim = c(n_pop, n_regions, n_ages, n_sexes))
        sstep_NAA0 <- array(0, dim = c(n_pop, n_regions, n_ages, n_sexes))
        # each season one step unless it is split
        if(is.null(move_steps)) {
          seas_steps <- list(seas = seq_len(n_seas), len = rep(1, n_seas), Mrate = Mrate)
        } else {
          seas_steps <- move_steps
        }
        step_idx <- which(seas_steps$seas == seas) # the season's steps
        for(p in 1:n_pop) {
          for(a in 1:n_ages) {
            moves <- (do_recruits_move == 1 || a > 1)
            for(s in 1:n_sexes) {
              tmp_move <- if(moves) Movement[p,,,y,seas,a,s,sim] else diag(n_regions)
              if(moves) {
                tmp_rate <- seas_steps$Mrate[p,,,y,step_idx,a,s,sim]
              } else {
                tmp_rate <- array(0, c(n_regions, n_regions, length(step_idx)))
              }
              sstep_NAA[p,,a,s] <- advance_seas(NAA[p,,y,seas,a,s,sim], tmp_move, ZAA[p,,y,seas,a,s,sim],
                                                tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = seas_steps$len[step_idx])
              sstep_NAA0[p,,a,s] <- advance_seas(NAA0[p,,y,seas,a,s,sim], tmp_move, tmp_natmort[p,,a,s],
                                                 tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = seas_steps$len[step_idx])
            } # end s loop
          } # end a loop
        } # end p loop
        # Movement happens at season end under these timings, so record it here
        NAA_aft[,,y,seas,,,sim] <- sstep_NAA
      }

      if(seas < n_seas) { # Within year seasonal mortality
        sim_env$NAA[,,y,seas + 1,1:n_ages,,sim] = sstep_NAA # fished
        sim_env$NAA0[,,y,seas + 1,1:n_ages,,sim] <- sstep_NAA0 # unfished

        # State-space numbers at age at a within-year boundary, where the estimation model
        # applies it, on the survival and movement step, with no ageing shift
        if(sim_env$NAA_re > 0) {
          sim_env$NAA_pred[,,y,seas + 1,,,sim] = sim_env$NAA[,,y,seas + 1,,,sim]
          fac <- exp(sim_env$naa_eta[,,y,seas + 1,,])
          sim_env$NAA[,,y,seas + 1,,,sim] = sim_env$NAA[,,y,seas + 1,,,sim] * fac
          sim_env$NAA0[,,y,seas + 1,,,sim] = sim_env$NAA0[,,y,seas + 1,,,sim] * fac
        }
      } else {
        # Advance into the next year, season 1
        sim_env$NAA[,,y + 1,1,2:n_ages,,sim] = sstep_NAA[,,1:(n_ages - 1),] # fished
        sim_env$NAA[,,y + 1,1,n_ages,,sim] = NAA[,,y + 1,1,n_ages,,sim] + sstep_NAA[,,n_ages,] # Acuumulate plus group (fished)
        sim_env$NAA0[,,y + 1,1,2:n_ages,,sim] = sstep_NAA0[,,1:(n_ages - 1),] # fished
        sim_env$NAA0[,,y + 1,1,n_ages,,sim] = NAA0[,,y + 1,1,n_ages,,sim] + sstep_NAA0[,,n_ages,] # Acuumulate plus group (unfished)

        # State-space numbers at age, applied where the estimation model applies it, after the plus
        # group accumulates, at the year boundary, with the unfished numbers taking the same factor
        if(sim_env$NAA_re > 0 && (y + 1) <= n_yrs) {
          sim_env$NAA_pred[,,y + 1,1,,,sim] = sim_env$NAA[,,y + 1,1,,,sim]
          fac <- exp(sim_env$naa_eta[,,y + 1,1,,])
          sim_env$NAA[,,y + 1,1,,,sim] = sim_env$NAA[,,y + 1,1,,,sim] * fac
          sim_env$NAA0[,,y + 1,1,,,sim] = sim_env$NAA0[,,y + 1,1,,,sim] * fac
        }
      }

      # Compute Biomass Quantities (rec_lag != 0, unchanged original timing)
      if(rec_lag != 0 && seas == spawn_seas) {
        spawn_biom <- compute_biom_y_sim(y, seas, sim, sim_env)
        sim_env$Total_Biom[,, y, sim] <- spawn_biom$Total_Biom_y
        sim_env$SSB[,, y, sim] <- spawn_biom$SSB_y
        sim_env$Dynamic_SSB0[,,y,sim] <- spawn_biom$Dynamic_SSB0_y
        sim_env$eff_SSB[,y,sim] <- spawn_biom$eff_SSB_y
      } # if season = spawning season
    } # end seas loop
  })

} # end function


#' Run the annual cycle for a year
#'
#' Runs the operating model for year \code{y} and replicate \code{sim}, in order, starting with initial
#' age structure and first-year recruitment at \code{y = 1}, population dynamics, fishery
#' catch, indices and compositions, survey indices and compositions, tag releases and
#' recaptures (when \code{use_conv_fish_tagging = 1}), and next year's recruitment.
#'
#' Note that under \code{rec_lag = 0}, recruitment depends on year \code{y}'s own spawning
#' biomass, so it is generated inside \code{\link{apply_pop_dy}} instead. Its deviations are
#' still drawn here at the end of the year before, so a catch target for that year can be
#' converted to F knowing its recruits.
#'
#' @param y Year index.
#' @param sim Replicate index.
#' @param sim_env Simulation environment from \code{\link{Setup_sim_env}}, modified in place.
#'
#' @return \code{invisible(NULL)}.
#'
#' @importFrom stats rnorm rmultinom
#' @export run_annual_cycle
#' @family Simulation Setup
run_annual_cycle <- function(y,
                             sim,
                             sim_env) {

  if(y == 1) {

    # note that some innovations are drawn before hand (in y = 1 here)
    if(isTRUE(sim_env$NAA_re > 0)) {

      # a joint self test gives each replicate its own sd and correlations
      naa_process <- sim_env$naa_process_by_sim[[sim]]
      for(setting in names(naa_process)) {
        sim_env[[setting]] <- naa_process[[setting]]
      } # end setting loop
      sim_env$naa_eta <- draw_naa_innovations(sim_env, sim) # get naa PE
      if(!is.null(sim_env$naa_eta_input)) { # if provided input eta
        n_cond <- dim(sim_env$naa_eta_input)[3]
        eta_dim <- dim(sim_env$naa_eta)
        sim_env$naa_eta[,,seq_len(n_cond),,,] <- array(sim_env$naa_eta_input[,,seq_len(n_cond),,,,sim], dim = c(eta_dim[1], eta_dim[2], n_cond, eta_dim[4], eta_dim[5], eta_dim[6]))
      }

      # if drawing own eta
      drawn <- sim_env$dsem_drawn$naa_eta_all
      if(!is.null(drawn) && any(drawn)) sim_env$naa_eta[drawn] <- array(sim_env$naa_eta_all[,,,,,,sim], dim = dim(drawn))[drawn]
      sim_env$naa_eta_all[,,,,,,sim] <- sim_env$naa_eta
    }

    draw_sim_q_devs(sim, sim_env)  # get catchability deviations
    generate_initial_age_structure(y = 1, sim, sim_env) # Initialize age structure
  }

  # growth kept cohort by cohort takes this year's start of year numbers, as the fit's population loop does
  if(!is.null(sim_env$growth_state) && y >= sim_growth_args(sim_env)$growth_cohort_styr) advance_sim_growth_year(y, sim, sim_env)
  if(y == 1 && sim_env$rec_lag != 0) generate_recruitment(y = 1, sim, sim_env) # Get recruitment in the first year

  apply_pop_dy(y, sim, sim_env) # Apply population dynamics (movement, mortality, and biomass calculations)
  generate_fishery_catch_comp_idx(y, sim, sim_env) # Get Fishery Catches, Compositions, and Indices
  generate_survey_comp_idx(y, sim, sim_env) # Get Fishery Catches, Compositions, and Indices

  if(any(sim_env$use_conv_fish_tagging == 1)) {
    release_conv_tags(y, sim, sim_env) # Release conventional tags
    generate_fishery_conv_tags_recap(y, sim, sim_env) # Generate fishery conventional tag recaptures
  }

  if(y < sim_env$n_yrs && sim_env$rec_lag != 0) generate_recruitment(y = y + 1, sim, sim_env) # Get recruitment in the following year
  if(y < sim_env$n_yrs && sim_env$rec_lag == 0) draw_sim_rec_devs(y = y + 1, sim, sim_env) # next year's deviations, so catch advice for it can see its recruits


  return(invisible(NULL))

} # end function

#' Simulate a population without feedback
#'
#' Simulates a spatial, sex- and age-structured population with no feedback loop, so
#' fishing mortality is fixed as supplied in \code{sim_list}. This sets up the simulation
#' environment with \code{\link{Setup_sim_env}} and runs \code{\link{run_annual_cycle}} over
#' all years and replicates.
#'
#' @param sim_list Simulation list from the \code{Setup_Sim_*} functions.
#' @param output_path Path to save the output list as an RDS file (default = \code{NULL},
#'   not saved).
#'
#' @return List of simulated values and outputs, with replicates last:
#'   \describe{
#'     \item{Population}{\code{NAA}, \code{NAA0}, \code{SSB}, \code{Dynamic_SSB0},
#'       \code{eff_SSB}, \code{Rec}, \code{ZAA}, \code{tot_FAA} and the biological inputs
#'       the operating model ran on.}
#'     \item{Deviations}{\code{ln_RecDevs}, \code{ln_InitDevs}, \code{naa_eta},
#'       \code{ln_fish_q_devs}, \code{ln_srv_q_devs}, \code{ln_F_devs},
#'       \code{logit_dmr_devs}, \code{ln_fishsel_devs}, \code{ln_retsel_devs},
#'       \code{ln_srvsel_devs} and their \code{_bin_devs}, \code{move_devs},
#'       \code{ln_growth_devs} and \code{ln_growth_semipar_devs}, named as in the
#'       estimation model and \code{NULL} where none were drawn.}
#'     \item{Fishery}{True and observed catch, discards and indices (\code{TrueCatch},
#'       \code{ObsCatch}, \code{ObsFishIdx}, ...), compositions, and the true catch and
#'       discards at age and length (\code{CAA}, \code{CAL}, \code{DAA}, \code{DAL}).}
#'     \item{Survey}{True and observed indices, compositions, and the true index at age and
#'       length (\code{SrvIAA}, \code{SrvIAL}).}
#'     \item{At-age data}{\code{CatchAA}, \code{DiscardAA} and \code{SrvIdxAA} as
#'       \code{True*} and \code{Obs*}, with their \code{Use*} indicators and \code{_SE}
#'       arrays.}
#'     \item{Tagging}{Tag releases, availability, and predicted and observed recaptures.}
#'     \item{Dimensions}{\code{n_regions}, \code{n_pop}, \code{n_yrs}, \code{n_ages} and the
#'       other dimensions. \code{n_years} is a copy of \code{n_yrs}.}
#'   }
#'   Observed data also have population-specific (\code{_pop}) versions.
#'
#' @export Simulate_Pop_Static
#' @family Simulation Setup

# Entry Point ---------------------------------------------------------------

Simulate_Pop_Static <- function(sim_list,
                                output_path = NULL) {

  # Setup simulation environment
  sim_env <- Setup_sim_env(sim_list)

  # Start Simulation
  for(sim in 1:sim_env$n_sims) {
    for(y in 1:sim_env$n_yrs) {
      # Run annual cycle here
      run_annual_cycle(y = y, sim = sim, sim_env = sim_env)
    } # end y loop
  } # end sim loop

  # fishing mortality at age by fleet, the retained catch plus the discards that die, as the estimation model reports it
  tot_FAA <- array(0, dim = dim(sim_env$fish_sel))
  for(p in seq_len(sim_env$n_pop)) {
    for(a in seq_len(sim_env$n_ages)) {
      for(s in seq_len(sim_env$n_sexes)) {
        sel <- array(sim_env$fish_sel[p,,,,a,s,,], dim = dim(sim_env$Fmort)) # region, year, season, fleet, replicate
        ret <- array(sim_env$ret_sel[p,,,,a,s,,], dim = dim(sim_env$Fmort))
        tot_FAA[p,,,,a,s,,] <- sim_env$Fmort * sel * (ret + (1 - ret) * sim_env$dmr)
      } # end s loop
    } # end a loop
  } # end p loop

  # Output simulation outputs as a list
  sim_out <- list(init_F = sim_env$init_F,
                  Fmort = sim_env$Fmort,
                  tot_FAA = tot_FAA,
                  dmr = sim_env$dmr,
                  ln_sigmaC = sim_env$ln_sigmaC,
                  ln_sigmaC_pop = sim_env$ln_sigmaC_pop,
                  ln_sigmaD = sim_env$ln_sigmaD,
                  ln_sigmaD_pop = sim_env$ln_sigmaD_pop,
                  fish_sel = sim_env$fish_sel,
                  ret_sel = sim_env$ret_sel,
                  fish_q = sim_env$fish_q,
                  srv_q = sim_env$srv_q, # note already scaled by catchability deviations
                  ln_fish_q_devs = sim_env$ln_fish_q_devs,
                  ln_srv_q_devs = sim_env$ln_srv_q_devs,
                  # the drawn deviations of each process, NULL where none were drawn
                  ln_F_devs = sim_env$ln_F_devs,
                  logit_dmr_devs = sim_env$logit_dmr_devs,
                  ln_fishsel_devs = sim_env$ln_fishsel_devs,
                  ln_fishsel_bin_devs = sim_env$ln_fishsel_bin_devs,
                  ln_retsel_devs = sim_env$ln_retsel_devs,
                  ln_retsel_bin_devs = sim_env$ln_retsel_bin_devs,
                  ln_srvsel_devs = sim_env$ln_srvsel_devs,
                  ln_srvsel_bin_devs = sim_env$ln_srvsel_bin_devs,
                  move_devs = sim_env$move_devs,
                  ln_growth_devs = sim_env$ln_growth_devs,
                  ln_growth_semipar_devs = sim_env$ln_growth_semipar_devs,
                  ln_RecDevs = sim_env$ln_RecDevs,
                  dsem_x_sim = sim_env$dsem_x_sim, # the dsem grid every replicate was drawn on, NULL without one
                  dsem_cov_obs_sim = sim_env$dsem_cov_obs_sim, # dsem covariate observations a refit reads
                  naa_eta = sim_env$naa_eta_all,
                  NAA_pred = sim_env$NAA_pred,
                  ln_InitDevs = sim_env$ln_InitDevs,
                  natmort = sim_env$natmort,
                  ZAA = sim_env$ZAA,
                  sexratio = sim_env$sexratio,
                  R0 = sim_env$R0,
                  Rec = sim_env$Rec,
                  natal_region = sim_env$natal_region,
                  WAA = sim_env$WAA,
                  rec_seas_prop = sim_env$rec_seas_prop,
                  rec_seas_prop_devs = sim_env$rec_seas_prop_devs,
                  rec_pop_prop_devs = sim_env$rec_pop_prop_devs, # NULL where the population proportions are the same in every year
                  rec_settle_frac = sim_env$rec_settle_frac, # NULL where recruits settle at the start of every season
                  WAA_fish = sim_env$WAA_fish,
                  WAA_disc = sim_env$WAA_disc, # weight of the discarded fish, NULL where they weigh the same as the landed ones
                  WAA_srv = sim_env$WAA_srv,
                  MatAA = sim_env$MatAA,
                  h = sim_env$h,
                  do_recruits_move = sim_env$do_recruits_move,
                  ln_sigmaR = sim_env$ln_sigmaR,
                  Movement = sim_env$Movement,
                  Mrate = sim_env$Mrate,
                  Mrate_step = if(is.null(sim_env$move_steps)) NULL else sim_env$move_steps$Mrate, # each step's rates, if seasons are split
                  move_timing = sim_env$move_timing,
                  expm_nsub = if(is.null(sim_env$expm_nsub)) 0 else sim_env$expm_nsub,
                  sgl_seas_spawning_movement = sim_env$sgl_seas_spawning_movement,
                  use_spawning_movement = sim_env$use_spawning_movement,
                  NAA = sim_env$NAA,
                  NAA_bef = sim_env$NAA_bef,
                  NAA_aft = sim_env$NAA_aft,
                  NAA0 = sim_env$NAA0,
                  Dynamic_SSB0 = sim_env$Dynamic_SSB0,
                  SSB = sim_env$SSB,
                  eff_SSB = sim_env$eff_SSB,
                  stray_rate = sim_env$stray_rate,
                  t_spawn = sim_env$t_spawn,
                  Total_Biom = sim_env$Total_Biom,

                  # Aggregated fishery obs
                  TrueCatch = sim_env$TrueCatch,
                  TrueCatchAA = sim_env$TrueCatchAA, ObsCatchAA = sim_env$ObsCatchAA,
                  TrueDiscardAA = sim_env$TrueDiscardAA, ObsDiscardAA = sim_env$ObsDiscardAA,
                  TrueSrvIdxAA = sim_env$TrueSrvIdxAA, ObsSrvIdxAA = sim_env$ObsSrvIdxAA,
                  TrueCatchAA_pop = sim_env$TrueCatchAA_pop, ObsCatchAA_pop = sim_env$ObsCatchAA_pop,
                  TrueDiscardAA_pop = sim_env$TrueDiscardAA_pop, ObsDiscardAA_pop = sim_env$ObsDiscardAA_pop,
                  TrueSrvIdxAA_pop = sim_env$TrueSrvIdxAA_pop, ObsSrvIdxAA_pop = sim_env$ObsSrvIdxAA_pop,
                  # the at-age use flags and reported errors, which simulation_data_to_SPoRC hands to a refit
                  UseCatchAA = sim_env$UseCatchAA, ObsCatchAA_SE = sim_env$ObsCatchAA_SE,
                  UseDiscardAA = sim_env$UseDiscardAA, ObsDiscardAA_SE = sim_env$ObsDiscardAA_SE,
                  UseSrvIdxAA = sim_env$UseSrvIdxAA, ObsSrvIdxAA_SE = sim_env$ObsSrvIdxAA_SE,
                  UseCatchAA_pop = sim_env$UseCatchAA_pop, ObsCatchAA_pop_SE = sim_env$ObsCatchAA_pop_SE,
                  UseDiscardAA_pop = sim_env$UseDiscardAA_pop, ObsDiscardAA_pop_SE = sim_env$ObsDiscardAA_pop_SE,
                  UseSrvIdxAA_pop = sim_env$UseSrvIdxAA_pop, ObsSrvIdxAA_pop_SE = sim_env$ObsSrvIdxAA_pop_SE,
                  ObsCatch = sim_env$ObsCatch,
                  ObsFishIdx = sim_env$ObsFishIdx,
                  TrueFishIdx = sim_env$TrueFishIdx,
                  ObsFishIdx_SE = sim_env$ObsFishIdx_SE,
                  ObsFishAgeComps = sim_env$ObsFishAgeComps,
                  ObsFishLenComps = sim_env$ObsFishLenComps,
                  ObsFish_caal = sim_env$ObsFish_caal,
                  ObsSrv_caal = sim_env$ObsSrv_caal,
                  ISS_Fish_caal = sim_env$ISS_Fish_caal,
                  ISS_Srv_caal = sim_env$ISS_Srv_caal,
                  do_fish_caal = sim_env$do_fish_caal,
                  do_srv_caal = sim_env$do_srv_caal,

                  # Aggregated fishery discards
                  TrueDiscard = sim_env$TrueDiscard,
                  ObsDiscard = sim_env$ObsDiscard,
                  ObsFishAgeComps_discard = sim_env$ObsFishAgeComps_discard,
                  ObsFishLenComps_discard = sim_env$ObsFishLenComps_discard,

                  # Population-specific fishery obs
                  TrueCatch_pop = sim_env$TrueCatch_pop,
                  ObsCatch_pop = sim_env$ObsCatch_pop,
                  ObsFishIdx_pop = sim_env$ObsFishIdx_pop,
                  TrueFishIdx_pop = sim_env$TrueFishIdx_pop,
                  ObsFishAgeComps_pop = sim_env$ObsFishAgeComps_pop,
                  ObsFishIdx_pop_SE = sim_env$ObsFishIdx_pop_SE,
                  ObsFishLenComps_pop = sim_env$ObsFishLenComps_pop,

                  # Population-specific fishery discards
                  TrueDiscard_pop = sim_env$TrueDiscard_pop,
                  ObsDiscard_pop = sim_env$ObsDiscard_pop,
                  ObsFishAgeComps_discard_pop = sim_env$ObsFishAgeComps_discard_pop,
                  ObsFishLenComps_discard_pop = sim_env$ObsFishLenComps_discard_pop,

                  # True fishery compositions
                  CAA = sim_env$CAA,
                  CAL = sim_env$CAL,

                  # True Discards
                  DAA = sim_env$DAA,
                  DAL = sim_env$DAL,

                  # Aggregated survey obs
                  ObsSrvIdx = sim_env$ObsSrvIdx,
                  TrueSrvIdx = sim_env$TrueSrvIdx,
                  ObsSrvIdx_SE = sim_env$ObsSrvIdx_SE,
                  SrvIAA = sim_env$SrvIAA,
                  SrvIAL = sim_env$SrvIAL,
                  srv_sel = sim_env$srv_sel,
                  srv_q = sim_env$srv_q,
                  ObsSrvAgeComps = sim_env$ObsSrvAgeComps,
                  ObsSrvLenComps = sim_env$ObsSrvLenComps,

                  # Population-specific survey obs
                  ObsSrvIdx_pop = sim_env$ObsSrvIdx_pop,
                  TrueSrvIdx_pop = sim_env$TrueSrvIdx_pop,
                  ObsSrvIdx_pop_SE = sim_env$ObsSrvIdx_pop_SE,
                  ObsSrvAgeComps_pop = sim_env$ObsSrvAgeComps_pop,
                  ObsSrvLenComps_pop = sim_env$ObsSrvLenComps_pop,

                  # Tagging
                  conv_tag_release_indicator = as.matrix(sim_env$conv_tag_release_indicator),
                  conv_tag_fish_reporting = sim_env$conv_tag_fish_reporting,
                  conv_tagged_fish = sim_env$conv_tagged_fish,
                  conv_tagged_fish_attr = sim_env$conv_tagged_fish_attr,
                  ln_init_conv_tag_mort = sim_env$ln_init_conv_tag_mort,
                  ln_conv_tag_shed = sim_env$ln_conv_tag_shed,
                  conv_tag_fish_avail = sim_env$conv_tag_fish_avail,
                  use_conv_fish_tagging = sim_env$use_conv_fish_tagging,
                  pred_conv_tag_fish_recap = sim_env$pred_conv_tag_fish_recap,
                  obs_conv_tag_fish_recap = sim_env$obs_conv_tag_fish_recap,

                  # Composition infrastructure
                  SizeAgeTrans = if(!is.null(sim_env$SizeAgeTrans)) sim_env$SizeAgeTrans else NULL,
                  SizeAgeTrans_fish = if(!is.null(sim_env$SizeAgeTrans_fish)) sim_env$SizeAgeTrans_fish else NULL,
                  SizeAgeTrans_srv = if(!is.null(sim_env$SizeAgeTrans_srv)) sim_env$SizeAgeTrans_srv else NULL,
                  AgeingError = sim_env$AgeingError,
                  AgeingError_fish = if(!is.null(sim_env$AgeingError_fish)) sim_env$AgeingError_fish else NULL,
                  AgeingError_srv = if(!is.null(sim_env$AgeingError_srv)) sim_env$AgeingError_srv else NULL,
                  LenBinMap = sim_env$LenBinMap,
                  CAAL_LenBinMap = sim_env$CAAL_LenBinMap,
                  ISS_FishAgeComps = sim_env$ISS_FishAgeComps,
                  ISS_FishLenComps = sim_env$ISS_FishLenComps,
                  ISS_SrvAgeComps = sim_env$ISS_SrvAgeComps,
                  ISS_SrvLenComps = sim_env$ISS_SrvLenComps,
                  ISS_FishAgeComps_pop = sim_env$ISS_FishAgeComps_pop,
                  ISS_FishLenComps_pop = sim_env$ISS_FishLenComps_pop,
                  ISS_SrvAgeComps_pop = sim_env$ISS_SrvAgeComps_pop,
                  ISS_SrvLenComps_pop = sim_env$ISS_SrvLenComps_pop,

                  # Discard composition ISS
                  ISS_FishAgeComps_discard = sim_env$ISS_FishAgeComps_discard,
                  ISS_FishLenComps_discard = sim_env$ISS_FishLenComps_discard,
                  ISS_FishAgeComps_discard_pop = sim_env$ISS_FishAgeComps_discard_pop,
                  ISS_FishLenComps_discard_pop = sim_env$ISS_FishLenComps_discard_pop,

                  # Dimensions
                  n_sims = sim_env$n_sims,
                  n_regions = sim_env$n_regions,
                  n_pop = sim_env$n_pop,
                  n_years = sim_env$n_yrs,
                  n_yrs = sim_env$n_yrs,
                  n_ages = sim_env$n_ages,
                  n_seas = sim_env$n_seas,
                  seasdur = sim_env$seasdur,
                  spawn_seas = sim_env$spawn_seas,
                  n_lens = if(!is.null(sim_env$n_lens)) sim_env$n_lens else NULL,
                  n_obs_lens = sim_env$n_obs_lens,
                  n_caal_lens = sim_env$n_caal_lens,
                  n_sexes = sim_env$n_sexes,
                  n_fish_fleets = sim_env$n_fish_fleets,
                  n_srv_fleets = sim_env$n_srv_fleets
  )

  # save RDS file
  if(!is.null(output_path)) saveRDS(sim_out, file = output_path)

  return(sim_out)

} # end f
