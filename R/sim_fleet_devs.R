# Operating model
#
# Fishing mortality, discard mortality and selectivity deviations drawn from the processes the fit
# penalizes, and the fleet arrays rebuilt from them through the estimation model's own functions.

#' Selectivity prefixes for each fleet type
#'
#' Prefixes of the selectivity deviation parameters for fishery (\code{"fishsel"}),
#' retention (\code{"retsel"}) and survey (\code{"srvsel"}) selectivity.
#'
#' @keywords internal
sim_sel_prefixes <- c(fish = "fishsel", ret = "retsel", srv = "srvsel")

#' Arguments to Get_Selex_Array for one fleet type
#'
#' The same call the estimation model makes for fishery, retention or survey selectivity,
#' read from the fit's data list and a parameter list.
#'
#' @param type \code{"fish"}, \code{"ret"} or \code{"srv"}.
#' @param data Data list from the fitted model.
#' @param pars Parameter list.
#'
#' @return Named list of \code{\link{Get_Selex_Array}} arguments.
#'
#' @keywords internal
sim_selex_args <- function(type, data, pars) {

  # names of this platform's fields
  stem <- sim_sel_prefixes[[type]] # fishsel, retsel or srvsel
  selex_type <- data[[paste0(type, "_selex_type")]]
  return(list(selex_type = selex_type,
              bins = if(isTRUE(selex_type == 1)) data$lens else data$ages, # selectivity at length runs over length bins
              sel_blocks = data[[paste0(type, "_sel_blocks")]],
              sel_model = data[[paste0(type, "_sel_model")]],
              fixed_sel_pars = pars[[paste0(type, "_fixed_sel_pars")]],
              cont_tv_sel = data[[paste0("cont_tv_", type, "_sel")]],
              ln_seldevs = pars[[paste0("ln_", stem, "_devs")]],
              use_fixed_sel = data[[paste0("use_fixed_", type, "_sel")]],
              bin_devs = pars[[paste0("ln_", stem, "_bin_devs")]],
              bin_dev_bins = data[[paste0(type, "_sel_bin_dev_bins")]],
              sel_norm_bins = data[[paste0(type, "_sel_norm_bins")]],
              sex_par_offset = data[[paste0(stem, "_sex_par_offset")]],
              sex_scale_offset = data[[paste0(stem, "_sex_scale_offset")]],
              sex_apical_offset = data[[paste0(stem, "_sex_apical_offset")]],
              sex_scale = pars[[paste0("ln_", stem, "_sex_scale")]],
              nselbins = data[[paste0(type, "_sel_bicubic_nselbins")]],
              dbnrml_raw = data[[paste0(type, "_dbnrml_raw")]],
              dbnrml_startbin = data[[paste0(type, "_dbnrml_startbin")]],
              devs_additive = data[[paste0(type, "_sel_devs_additive")]],
              zero_bins = data[[paste0(type, "_sel_zero_bins")]],
              sel_mean_std = data[[paste0(type, "_sel_mean_std")]],
              sel_input = data[[paste0(type, "_sel_input")]],
              bicubic_Wbin = data[[paste0(type, "_sel_bicubic_Wbin")]],
              bicubic_Wyr = data[[paste0(type, "_sel_bicubic_Wyr")]],
              bicubic_binnodes = data[[paste0(type, "_sel_bicubic_binnodes")]],
              bicubic_yrnodes = data[[paste0(type, "_sel_bicubic_yrnodes")]],
              n_pop = data$n_pop,
              n_regions = data$n_regions,
              n_yrs = length(data$years),
              n_proj_yrs_devs = if(is.null(data$n_proj_yrs_devs)) 0 else data$n_proj_yrs_devs,
              n_seas = data$n_seas,
              n_ages = length(data$ages),
              n_lens = length(data$lens),
              n_sexes = data$n_sexes,
              n_fleets = if(type == "srv") data$n_srv_fleets else data$n_fish_fleets))

} # end function

#' Set up fleet deviations for the operating model
#'
#' Sets up fishing mortality, discard mortality and selectivity deviations in the operating
#' model. These are drawn for each replicate, and the fleet arrays rebuilt from them, by
#' \code{\link{draw_sim_fleet_devs}} in \code{\link{Setup_sim_env}}. Deviations are kept
#' at the fit over \code{n_cond_yrs} and drawn in the fitted years after them.
#'
#' @details
#' \itemize{
#'   \item Selectivity deviations are drawn wherever the fit has time-varying selectivity,
#'     from the process \code{\link{Get_PE_loglik}} penalizes, as growth and movement
#'     deviations are. Selectivity at length (\code{*_selex_type = 1}) is drawn at length,
#'     and selectivity at age is the curve read through each replicate's own size-age
#'     transition matrix
#'   \item F and discard mortality deviations are drawn by default only when they are random
#'     effects. As fixed effects, their penalty is usually a loose constraint
#'     (\code{sigmaF = 1} by default), and drawing from it would replace the fitted F with
#'     noise. They are kept at the fit when the penalty is turned off or centered on the
#'     deviations' own mean
#'   \item A penalty weighted by \code{Wt_F}, \code{Wt_D} or \code{*_pe_wt} is drawn as the
#'     same process with its variance divided by the weight
#'   \item When the operating model runs past the fit, as in a closed loop, selectivity
#'     deviations are drawn in those years as well. F and discard mortality deviations are
#'     not, since the harvest control rule sets F in those years
#' }
#'
#' @param sim_list Simulation list with \code{n_yrs}, \code{n_sims}, \code{Fmort},
#'   \code{dmr} and the selectivity arrays already set.
#' @param data Data list from the fitted model.
#' @param pars Parameter list at the fitted values.
#' @param random Character vector of random effects in the fit (default = \code{NULL}).
#' @param pars_by_sim List of parameter lists, one per replicate, when each replicate has
#'   its own parameter draw (\code{sim_type = "joint"} in
#'   \code{\link{simulation_self_test}}) (default = \code{NULL}, \code{pars} for all).
#' @param F_devs_draw Which F and discard mortality deviations are drawn
#'   (default = \code{"random"}). Options:
#'   \itemize{
#'     \item \code{"random"}: Only when they are random effects in \code{random}
#'     \item \code{"all"}: Also when they are fixed effects, drawn from their penalty
#'   }
#'
#' @return Updated \code{sim_list} with \code{fleet_devs_on} (which of \code{F},
#'   \code{dmr}, \code{fish}, \code{ret} and \code{srv} are drawn), \code{fleet_dev_data}
#'   and \code{fleet_dev_pars}, or unchanged when nothing is drawn.
#'
#' @export Setup_Sim_Fleet_Devs
#' @family Simulation Setup
Setup_Sim_Fleet_Devs <- function(sim_list, data, pars, random = NULL, pars_by_sim = NULL, F_devs_draw = c("random", "all")) {

  F_devs_draw <- match.arg(F_devs_draw)
  is_est <- function(map) !is.null(map) && any(!is.na(map)) # whether any deviation is estimated

  # F and discard mortality deviations, when integrated out or asked for as fixed effects, and only
  # where the penalty is a density
  F_pen_off <- !isTRUE(data$Use_F_pen == 1) || isTRUE(data$Wt_F == 0)
  F_on <- ("ln_F_devs" %in% random || F_devs_draw == "all") && is_est(data$map_ln_F_devs)
  if(F_on && (F_pen_off || isTRUE(data$Fdev_pen_center == 1))) {
    message("Setup_Sim_Fleet_Devs: ln_F_devs would be drawn, but its penalty is ", if(F_pen_off) "off" else "centered on the deviations' own mean",
            ", which is not a density to draw from, so F keeps the fit's deviations.")
    F_on <- FALSE
  }
  dmr_on <- ("logit_dmr_devs" %in% random || F_devs_draw == "all") && is_est(data$map_logit_dmr_devs)
  if(dmr_on && (!isTRUE(data$Use_dmr_pen == 1) || isTRUE(data$Wt_D == 0))) {
    message("Setup_Sim_Fleet_Devs: logit_dmr_devs would be drawn, but its penalty is off, so discard mortality keeps the fit's deviations.")
    dmr_on <- FALSE
  }

  # selectivity deviations wherever the fit varies selectivity
  sel_on <- c(fish = FALSE, ret = FALSE, srv = FALSE)
  for(type in names(sel_on)) {
    stem <- sim_sel_prefixes[[type]]
    varies <- any(data[[paste0("cont_tv_", type, "_sel")]] > 0) && is_est(data[[paste0("map_ln_", stem, "_devs")]])
    bin_varies <- any(data[[paste0("cont_tv_", stem, "_bin_devs")]] > 0) && is_est(data[[paste0("map_ln_", stem, "_bin_devs")]])
    sel_on[[type]] <- varies || bin_varies
  } # end type loop

  if(!F_on && !dmr_on && !any(sel_on)) return(sim_list)

  # the data each draw reads, and the parameters, one list per replicate under a joint self test
  sim_list$fleet_devs_on <- c(F = F_on, dmr = dmr_on, sel_on)
  sim_list$fleet_dev_data <- data
  fleet_par_names <- c(
    "ln_F_mean", "ln_F_devs", "ln_sigmaF", "Fdev_rho", # fishing mortality
    "logit_dmr_mean", "logit_dmr_devs", "ln_sigma_dmr", # discard mortality
    "fish_fixed_sel_pars", "ln_fishsel_devs", "ln_fishsel_bin_devs", "ln_fishsel_sex_scale", "fishsel_pe_pars", "fishsel_bin_devs_pe_pars", # total selectivity
    "ret_fixed_sel_pars", "ln_retsel_devs", "ln_retsel_bin_devs", "ln_retsel_sex_scale", "retsel_pe_pars", "retsel_bin_devs_pe_pars", # retained selectivity
    "srv_fixed_sel_pars", "ln_srvsel_devs", "ln_srvsel_bin_devs", "ln_srvsel_sex_scale", "srvsel_pe_pars", "srvsel_bin_devs_pe_pars" # survey selectivity
  )

  # keep only the fleet parameters
  if(is.null(pars_by_sim)) pars_by_sim <- list(pars)
  fleet_dev_pars <- vector("list", length(pars_by_sim))
  for(i in seq_along(pars_by_sim)) {
    keep_names <- intersect(names(pars_by_sim[[i]]), fleet_par_names)
    fleet_dev_pars[[i]] <- pars_by_sim[[i]][keep_names]
  } # end i loop
  sim_list$fleet_dev_pars <- fleet_dev_pars

  return(sim_list)

} # end function

#' Draw an F deviation series from the estimation model's process
#'
#' The reverse of \code{\link{Get_Fdev_PE_loglik}} for one region, season and fleet. Only
#' estimated years are drawn, and a gap between them is bridged over the years elapsed. A
#' random walk's first year keeps the replicate's own value, since the estimation model
#' gives it a diffuse \eqn{N(0, 5)}, while an AR1 starts at its stationary sd.
#'
#' @param devs The fit's deviations over years.
#' @param is_est Whether each year's deviation is estimated.
#' @param PE_model Process: \code{1} iid, \code{2} random walk, \code{3} AR1.
#' @param sigma Process sd.
#' @param rho AR1 correlation, natural scale.
#' @param n_cond Number of leading years that keep the fit's deviations.
#'
#' @return \code{devs} with the estimated years after \code{n_cond} drawn.
#'
#' @keywords internal
draw_F_dev_series <- function(devs, is_est, PE_model, sigma, rho, n_cond) {

  last_y <- NA # the previous estimated year
  for(y in which(is_est)) {
    if(y > n_cond) {
      if(PE_model == 1) devs[y] <- stats::rnorm(1, 0, sigma)
      if(PE_model == 2 && !is.na(last_y)) devs[y] <- stats::rnorm(1, devs[last_y], sigma * sqrt(y - last_y)) # the diffuse first year keeps its value
      if(PE_model == 3) {
        if(is.na(last_y)) {
          devs[y] <- stats::rnorm(1, 0, sigma / sqrt(1 - rho^2)) # stationary
        } else {
          gap <- y - last_y # elapsed years
          devs[y] <- stats::rnorm(1, rho^gap * devs[last_y], sigma * sqrt((1 - rho^(2 * gap)) / (1 - rho^2)))
        }
      } # end ar1
    } # end if drawn
    last_y <- y
  } # end y loop
  return(devs)

} # end function

#' Process error parameters at a penalty weight
#'
#' A penalty multiplied by \code{wt} is the density of the same process with its variance
#' divided by \code{wt}. Each log sd is lowered by \code{log(wt) / 2} under iid, random walk
#' or separable AR1, and the 3D GMRF log variance by \code{log(wt)}. Correlations are
#' unchanged.
#'
#' @param pe_pars Process error parameters for one region and fleet \code{[1 x 1 x n_pars x
#'   n_sexes]}.
#' @param PE_model Process code, as in \code{\link{Get_PE_loglik}}.
#' @param wt Penalty weight.
#'
#' @return \code{pe_pars} at that weight.
#'
#' @keywords internal
pe_pars_at_weight <- function(pe_pars, PE_model, wt) {
  if(wt == 1) return(pe_pars)
  if(PE_model %in% c(1, 2)) pe_pars[] <- pe_pars - 0.5 * log(wt) # every slot is a log sd
  if(PE_model == 5) pe_pars[,,4,] <- pe_pars[,,4,] - 0.5 * log(wt) # log sd
  if(PE_model %in% c(3, 4)) pe_pars[,,4,] <- pe_pars[,,4,] - log(wt) # log variance
  return(pe_pars)
} # end function

#' Draw one fleet type's selectivity deviations
#'
#' Each region and fleet's surface is drawn by \code{\link{draw_growth_pe_surface}} under
#' that cell's process, with region in place of population. A level shared over regions,
#' sexes, bins or fleets then takes the value drawn at its first cell, where the penalty
#' reads its sd.
#'
#' @param PE_codes Process codes \code{[n_regions x n_fleets]}, or \code{[n_fleets]}
#'   shared by every region.
#' @param map Deviation levels \code{[n_regions x n_yrs x n_bins x n_sexes x n_fleets]},
#'   \code{NA} where fixed.
#' @param pe_pars Process error parameters \code{[n_regions x n_pars x n_sexes x n_fleets]}.
#' @param fit_devs The fit's deviations, dimensioned as \code{map}.
#' @param bins Bins the correlated forms run over.
#' @param n_cond Number of leading years that keep the fit's deviations.
#' @param pe_wt Penalty weight for each fleet (default = \code{NULL}). A fleet at zero has no
#'   penalty and keeps the fit's deviations.
#' @param rw_init_sigma Sd the estimation model gives a random walk's first year, by fleet,
#'   or \code{NA} for the random walk's own sd (default = \code{NULL}, \code{NA} for all).
#'
#' @return Array dimensioned as \code{map}.
#'
#' @keywords internal
draw_sel_dev_surface <- function(PE_codes, map, pe_pars, fit_devs, bins, n_cond, pe_wt = NULL, rw_init_sigma = NULL) {

  map_dim <- dim(map)
  n_fleets <- map_dim[5]
  if(is.null(dim(PE_codes))) PE_codes <- matrix(PE_codes, map_dim[1], n_fleets, byrow = TRUE) # one code per fleet, every region
  if(is.null(pe_wt)) pe_wt <- rep(1, n_fleets)
  devs <- fit_devs

  for(f in seq_len(n_fleets)) {
    if(pe_wt[f] == 0) next # no penalty, nothing to draw from
    for(r in seq_len(map_dim[1])) {
      if(PE_codes[r,f] == 0 || all(is.na(map[r,,,,f]))) next
      pe_rf <- pe_pars_at_weight(array(pe_pars[r,,,f], dim = c(1, 1, dim(pe_pars)[2:3])), PE_codes[r,f], pe_wt[f])
      drawn <- draw_growth_pe_surface(PE_model = PE_codes[r,f],
                                      map = array(map[r,,,,f], dim = c(1, 1, map_dim[2:4])),
                                      pe_pars = pe_rf,
                                      bins = bins,
                                      fit_devs = array(fit_devs[r,,,,f], dim = c(1, 1, map_dim[2:4])),
                                      n_cond = n_cond,
                                      rw_init_sigma = if(is.null(rw_init_sigma)) NA else rw_init_sigma[f])
      devs[r,,,,f] <- drawn[1,1,,,]
    } # end r loop
  } # end f loop

  # a shared level takes its first cell's value everywhere it appears, across fleets too under est_shared_f_x
  for(level in sort(unique(as.vector(map)))) {
    cells <- which(map == level)
    devs[cells] <- devs[cells[1]]
  } # end level loop

  return(devs)

} # end function

#' Write one replicate's redrawn selectivity at length into the operating model
#'
#' Writes the curve into the length compositions selected at length and, when growth is
#' rebuilt, into what \code{\link{take_sim_growth_years}} reads through each replicate's own
#' size-age transition matrix. Without a growth rebuild, selectivity at age is formed here
#' from the operating model's size-age transition matrix, as in the estimation model. So is
#' the weight at age of a fleet that weighs the fish it selects (\code{fish_waa_selected} or
#' \code{srv_waa_selected}). When selectivity and retention are both at length, redrawing either
#' one also changes the share of the catch retained (\code{\link{get_ret_at_age}}) and the
#' weights of the landed and discarded fish.
#'
#' @param sim_env Simulation environment. With selectivity and retention both at length it
#'   needs \code{fish_sel_l} and \code{ret_sel_l}, set in \code{\link{Setup_Sim_Fishing}}.
#' @param type \code{"fish"}, \code{"ret"} or \code{"srv"}.
#' @param sel_l Selectivity at length \code{[n_regions x n_yrs x n_lens x n_sexes x
#'   n_fleets]}.
#' @param yrs Fitted years to write.
#' @param sim Replicate index.
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
sim_sel_at_length <- function(sim_env, type, sel_l, yrs, sim) {

  sel_l_name <- paste0(type, "_sel_l")
  if(!is.null(sim_env[[sel_l_name]])) sim_env[[sel_l_name]][,yrs,,,,sim] <- sel_l[,yrs,,,,drop = FALSE] # length comps selected at length

  # a growth rebuild reads the curve through each replicate's own keys
  if(!is.null(sim_env$growth_args) || !is.null(sim_env$dsem_growth_args)) {
    if(is.null(sim_env$growth_length_sel_by_sim)) sim_env$growth_length_sel_by_sim <- rep(list(sim_env$growth_length_sel), sim_env$n_sims)
    sim_env$growth_length_sel_by_sim[[sim]][[sel_l_name]][,yrs,,,] <- sel_l[,yrs,,,,drop = FALSE]
    return(invisible(NULL))
  }

  # a fishery that selects and retains at length needs both curves, whichever one was redrawn
  data <- sim_env$fleet_dev_data
  both_at_length <- type != "srv" && isTRUE(data$fish_selex_type == 1) && isTRUE(data$ret_selex_type == 1)
  if(both_at_length && (is.null(sim_env$fish_sel_l) || is.null(sim_env$ret_sel_l))) {
    stop("Selectivity and retention are both at length, so redrawing either one needs both curves. ",
         "Supply fish_sel_l_input and ret_sel_l_input to Setup_Sim_Fishing.")
  }

  zero_ages <- data[[paste0(type, "_sel_zero_ages")]] # ages each fleet does not select, NULL for none

  # fleets whose weight at age is that of the fish they select
  waa_name <- if(type == "srv") "WAA_srv" else "WAA_fish"
  waa_selected <- if(type == "srv") data$srv_waa_selected else data$fish_waa_selected
  weigh_selected <- any(waa_selected == 1)

  # this replicate's arrays [pop, region, year, season, age, sex, fleet], written back once after the loops
  sel_name <- paste0(type, "_sel")
  one_sim_dim <- dim(sim_env[[sel_name]])[-8]
  sel_at_age <- array(sim_env[[sel_name]][,,,,,,,sim], dim = one_sim_dim)
  if(both_at_length) ret_at_age <- array(sim_env$ret_sel[,,,,,,,sim], dim = one_sim_dim)
  if(weigh_selected) {
    len_mid <- growth_len_mid(data$growth_len_lower)
    waa <- array(sim_env[[waa_name]][,,,,,,,sim], dim = one_sim_dim)
    if(both_at_length) {
      if(is.null(sim_env$WAA_disc)) sim_env$WAA_disc <- sim_env$WAA_fish
      waa_disc <- array(sim_env$WAA_disc[,,,,,,,sim], dim = one_sim_dim)
    }
  }

  # otherwise through the keys the operating model was given, the fleet's own or the shared one
  key_name <- if(type == "srv") "SizeAgeTrans_srv" else "SizeAgeTrans_fish"
  for(p in seq_len(sim_env$n_pop)) {
    for(r in seq_len(sim_env$n_regions)) {
      for(y in yrs) {
        for(seas in seq_len(sim_env$n_seas)) {
          for(s in seq_len(sim_env$n_sexes)) {
            for(f in seq_len(dim(sel_l)[5])) {

              # [len, age]
              if(!is.null(sim_env[[key_name]])) {
                key <- sim_env[[key_name]][p,r,y,seas,,,s,f,sim]
              } else {
                key <- sim_env$SizeAgeTrans[p,r,y,seas,,,s,sim]
              }

              # selectivity at age. retention averages over the lengths the fleet takes
              sel_at_age[p,r,y,seas,,s,f] <- sel_l[r,y,,s,f] %*% key
              if(!is.null(zero_ages)) sel_at_age[p,r,y,seas,which(zero_ages[,f] == 1),s,f] <- 0
              if(both_at_length) {
                taken_l <- sim_env$fish_sel_l[r,y,,s,f,sim]
                kept_l <- sim_env$ret_sel_l[r,y,,s,f,sim]
                ret_at_age[p,r,y,seas,,s,f] <- get_ret_at_age(key, kept_l, sel_l = taken_l)
              }

              # weight of the fish selected, with the landed and discarded ones apart under retention at length
              if(weigh_selected && waa_selected[f] == 1) {
                w_mid <- data$wt_len_pars[p,r,s,1] * len_mid^data$wt_len_pars[p,r,s,2]
                if(both_at_length) {
                  waa[p,r,y,seas,,s,f] <- get_selected_waa(key, taken_l * kept_l, w_mid)
                  waa_disc[p,r,y,seas,,s,f] <- get_selected_waa(key, taken_l * (1 - kept_l), w_mid)
                } else {
                  waa[p,r,y,seas,,s,f] <- get_selected_waa(key, sel_l[r,y,,s,f], w_mid)
                }
              }

            } # end f loop
          } # end s loop
        } # end seas loop
      } # end y loop
    } # end r loop
  } # end p loop

  # write this replicate back
  sim_env[[sel_name]][,,,,,,,sim] <- sel_at_age
  if(both_at_length) sim_env$ret_sel[,,,,,,,sim] <- ret_at_age
  if(weigh_selected) sim_env[[waa_name]][,,,,,,,sim] <- waa
  if(weigh_selected && both_at_length) sim_env$WAA_disc[,,,,,,,sim] <- waa_disc

  return(invisible(NULL))

} # end function

#' Draw fleet deviations for every replicate and rebuild the fleet arrays
#'
#' Draws F deviations from the process in \code{\link{Get_Fdev_PE_loglik}}, discard
#' mortality deviations as iid, and selectivity deviations from the process in
#' \code{\link{Get_PE_loglik}}, each kept at the fit over \code{n_cond_yrs}. F and discard
#' mortality are rebuilt in the drawn cells as \code{exp(ln_F_mean + ln_F_devs)} and
#' \code{plogis(logit_dmr_mean + logit_dmr_devs)}, and selectivity with
#' \code{\link{Get_Selex_Array}}. Years past the fit draw selectivity deviations on from the
#' last fitted year (\code{\link{extend_devs_past_fit}}), stored as
#' \code{ln_<type>sel_devs_proj}. A bicubic surface keeps its last fitted year's
#' selectivity past the fit.
#'
#' @param sim_env Simulation environment with what \code{\link{Setup_Sim_Fleet_Devs}}
#'   stored, \code{n_yrs}, \code{n_sims} and \code{n_cond_yrs} (\code{NULL} or \code{0}
#'   draws every fitted year).
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
draw_sim_fleet_devs <- function(sim_env) {

  data <- sim_env$fleet_dev_data
  devs_on <- sim_env$fleet_devs_on
  n_sims <- sim_env$n_sims
  n_yrs <- min(sim_env$n_yrs, length(data$years)) # fitted years the operating model runs
  n_cond <- min(n_yrs, if(is.null(sim_env$n_cond_yrs)) 0 else sim_env$n_cond_yrs) # years that keep the fit's deviations
  yrs <- seq_len(n_yrs)

  for(sim in seq_len(n_sims)) {

    # all replicates share one parameter list, unless a joint self-test gave each its own
    if(length(sim_env$fleet_dev_pars) == 1) {
      pars <- sim_env$fleet_dev_pars[[1]]
    } else {
      pars <- sim_env$fleet_dev_pars[[sim]]
    }

    # F deviations, each region, season and fleet's estimated years in sequence
    if(devs_on[["F"]]) {
      if(sim == 1) sim_env$ln_F_devs <- array(0, dim = c(dim(pars$ln_F_devs), n_sims))
      F_devs <- pars$ln_F_devs
      is_est <- !is.na(data$map_ln_F_devs)
      F_wt <- if(is.null(data$Wt_F)) 1 else data$Wt_F # the penalty's weight, a density at the sd over its root
      for(r in seq_len(dim(F_devs)[1])) {
        for(seas in seq_len(dim(F_devs)[3])) {
          for(f in seq_len(dim(F_devs)[4])) {
            rho <- if(data$Fdev_model == 3) rho_trans(pars$Fdev_rho[r,seas,f]) else 0
            F_devs[r,yrs,seas,f] <- draw_F_dev_series(F_devs[r,yrs,seas,f], is_est[r,yrs,seas,f], data$Fdev_model, exp(pars$ln_sigmaF[r,seas,f]) / sqrt(F_wt), rho, n_cond)
            for(y in which(is_est[r,yrs,seas,f] & yrs > n_cond)) {
              sim_env$Fmort[r,y,seas,f,sim] <- exp(pars$ln_F_mean[r,seas,f] + F_devs[r,y,seas,f])
            } # end y loop
          } # end f loop
        } # end seas loop
      } # end r loop
      sim_env$ln_F_devs[,,,,sim] <- F_devs
    } # end F deviations

    # discard mortality deviations, iid
    if(devs_on[["dmr"]]) {
      if(sim == 1) sim_env$logit_dmr_devs <- array(0, dim = c(dim(pars$logit_dmr_devs), n_sims))
      dmr_devs <- pars$logit_dmr_devs
      dmr_wt <- if(is.null(data$Wt_D)) 1 else data$Wt_D
      drawn <- !is.na(data$map_logit_dmr_devs) & slice.index(dmr_devs, 2) > n_cond & slice.index(dmr_devs, 2) <= n_yrs
      for(cell in which(drawn)) {
        idx <- arrayInd(cell, dim(dmr_devs)) # region, year, season, fleet
        dmr_devs[cell] <- stats::rnorm(1, 0, exp(pars$ln_sigma_dmr[idx[1],idx[3],idx[4]]) / sqrt(dmr_wt))
        sim_env$dmr[idx[1],idx[2],idx[3],idx[4],sim] <- stats::plogis(pars$logit_dmr_mean[idx[1],idx[3],idx[4]] + dmr_devs[cell])
      } # end cell loop
      sim_env$logit_dmr_devs[,,,,sim] <- dmr_devs
    } # end discard mortality deviations

    # selectivity, each fleet type's deviations then the array rebuilt from them
    for(type in names(sim_sel_prefixes)) {
      if(!devs_on[[type]]) next
      stem <- sim_sel_prefixes[[type]]
      dev_name <- paste0("ln_", stem, "_devs")
      bin_name <- paste0("ln_", stem, "_bin_devs")
      if(sim == 1) {
        sim_env[[dev_name]] <- array(0, dim = c(dim(pars[[dev_name]]), n_sims))
        sim_env[[bin_name]] <- array(0, dim = c(dim(pars[[bin_name]]), n_sims))
      }
      args <- sim_selex_args(type, data, pars)
      # the fit's projected years are kept when every fitted year is, so a closed loop has the same draws with and without them
      n_cond_sel <- if(n_cond == n_yrs) dim(pars[[dev_name]])[2] else n_cond
      args$ln_seldevs <- draw_sel_dev_surface(PE_codes = data[[paste0("cont_tv_", type, "_sel")]],
                                              map = data[[paste0("map_", dev_name)]],
                                              pe_pars = pars[[paste0(stem, "_pe_pars")]],
                                              fit_devs = pars[[dev_name]],
                                              bins = data[[paste0(stem, "_devs_min_shared_bins")]],
                                              n_cond = n_cond_sel,
                                              pe_wt = data[[paste0(stem, "_pe_wt")]],
                                              rw_init_sigma = data[[paste0(stem, "_rw_init_sigma")]])
      args$bin_devs <- draw_sel_dev_surface(PE_codes = data[[paste0("cont_tv_", stem, "_bin_devs")]],
                                            map = data[[paste0("map_", bin_name)]],
                                            pe_pars = pars[[paste0(stem, "_bin_devs_pe_pars")]],
                                            fit_devs = pars[[bin_name]],
                                            bins = seq_len(dim(pars[[bin_name]])[3]),
                                            n_cond = n_cond_sel,
                                            rw_init_sigma = data[[paste0(stem, "_bin_devs_rw_init_sigma")]])
      selex <- do.call(Get_Selex_Array, args)
      if(isTRUE(data[[paste0(type, "_selex_type")]] == 1)) {
        sim_sel_at_length(sim_env, type, selex$sel_l, yrs, sim)
      } else {
        sim_env[[paste0(type, "_sel")]][,,yrs,,,,,sim] <- selex$sel[,,yrs,,,,,drop = FALSE]
      }
      sim_env[[dev_name]][,,,,,sim] <- args$ln_seldevs
      sim_env[[bin_name]][,,,,,sim] <- args$bin_devs

      # years past the fit, drawn on from the fitted ones; a bicubic surface has no year weights there
      n_proj_om <- sim_env$n_yrs - length(data$years)
      if(n_proj_om > 0 && !any(data[[paste0(type, "_sel_model")]] == 8)) {
        draw_sel_devs_past_fit(sim_env, type, data, pars, args, selex, n_proj_om, sim)
      }
    } # end type loop

  } # end sim loop

  return(invisible(NULL))

} # end function

#' Extend a fleet's deviations and levels past the fit
#'
#' The fitted years keep their deviations and levels. Each year past the fit starts at zero
#' with the sharing of the last fitted year that estimates a deviation, under new levels,
#' so \code{\link{draw_sel_dev_surface}} draws it fresh.
#'
#' @param devs Deviations \code{[n_regions x n_yrs x n_bins x n_sexes x n_fleets]} over at
#'   least the fitted years.
#' @param map Deviation levels, dimensioned as \code{devs}, \code{NA} where fixed.
#' @param n_fit Number of fitted years.
#' @param n_total Number of years in the operating model.
#'
#' @return List with \code{devs} and \code{map} over \code{n_total} years.
#'
#' @keywords internal
extend_devs_past_fit <- function(devs, map, n_fit, n_total) {

  fit_yrs <- seq_len(n_fit)
  ext_dim <- dim(devs)
  ext_dim[2] <- n_total
  ext_devs <- array(0, dim = ext_dim)
  ext_map <- array(NA, dim = ext_dim)
  ext_devs[,fit_yrs,,,] <- devs[,fit_yrs,,,,drop = FALSE]
  if(is.null(map) || all(is.na(map))) return(list(devs = ext_devs, map = ext_map)) # nothing estimated, nothing drawn
  ext_map[,fit_yrs,,,] <- map[,fit_yrs,,,,drop = FALSE]

  # the last fitted year with an estimated deviation sets the sharing every projection year copies
  est_yrs <- which(apply(!is.na(map[,fit_yrs,,,,drop = FALSE]), 2, any))
  if(!length(est_yrs)) return(list(devs = ext_devs, map = ext_map))
  last_pattern <- map[,max(est_yrs),,,,drop = FALSE]
  level_step <- max(map, na.rm = TRUE) # keeps each projection year's levels apart from the fit's and from each other's
  for(y in n_fit + seq_len(n_total - n_fit)) {
    ext_map[,y,,,] <- last_pattern + level_step * (y - n_fit)
  } # end y loop

  return(list(devs = ext_devs, map = ext_map))

} # end extend_devs_past_fit

#' Draw one replicate's selectivity deviations past the fit
#'
#' Draws the deviations on from the replicate's fitted ones under the fitted process and
#' rebuilds selectivity with \code{\link{Get_Selex_Array}} over the fitted and projection
#' years, with the projection years using the terminal year's blocks and model. Each region,
#' sex and fleet's projection years are then scaled so the terminal fitted year matches
#' the fit.
#'
#' @param sim_env Simulation environment.
#' @param type \code{"fish"}, \code{"ret"} or \code{"srv"}.
#' @param data Data list from the fitted model.
#' @param pars This replicate's parameter list.
#' @param args The \code{\link{Get_Selex_Array}} arguments the fitted years were rebuilt
#'   with, with the replicate's deviations.
#' @param selex Selectivity from that rebuild.
#' @param n_proj_om Number of years the operating model runs past the fit.
#' @param sim Replicate index.
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
draw_sel_devs_past_fit <- function(sim_env, type, data, pars, args, selex, n_proj_om, sim) {

  stem <- sim_sel_prefixes[[type]]
  dev_name <- paste0("ln_", stem, "_devs")
  bin_name <- paste0("ln_", stem, "_bin_devs")
  n_fit <- length(data$years)
  n_total <- n_fit + n_proj_om
  proj_yrs <- n_fit + seq_len(n_proj_om)

  # the deviations, on from the replicate's fitted ones
  sel_ext <- extend_devs_past_fit(args$ln_seldevs, data[[paste0("map_", dev_name)]], n_fit, n_total)
  proj_args <- args
  proj_args$n_proj_yrs_devs <- n_proj_om # Get_Selex_Array reads the terminal year's blocks past the fit
  proj_args$ln_seldevs <- draw_sel_dev_surface(PE_codes = data[[paste0("cont_tv_", type, "_sel")]],
                                               map = sel_ext$map,
                                               pe_pars = pars[[paste0(stem, "_pe_pars")]],
                                               fit_devs = sel_ext$devs,
                                               bins = data[[paste0(stem, "_devs_min_shared_bins")]],
                                               n_cond = n_fit,
                                               pe_wt = data[[paste0(stem, "_pe_wt")]])
  if(!is.null(args$bin_devs)) {
    bin_ext <- extend_devs_past_fit(args$bin_devs, data[[paste0("map_", bin_name)]], n_fit, n_total)
    proj_args$bin_devs <- draw_sel_dev_surface(PE_codes = data[[paste0("cont_tv_", stem, "_bin_devs")]],
                                               map = bin_ext$map,
                                               pe_pars = pars[[paste0(stem, "_bin_devs_pe_pars")]],
                                               fit_devs = bin_ext$devs,
                                               bins = seq_len(dim(args$bin_devs)[3]),
                                               n_cond = n_fit)
  }
  proj <- do.call(Get_Selex_Array, proj_args)

  # keep the projection draws
  proj_name <- paste0(dev_name, "_proj")
  dev_dim <- dim(proj_args$ln_seldevs) # region, year, bin, sex, fleet
  if(is.null(sim_env[[proj_name]])) sim_env[[proj_name]] <- array(0, dim = c(dev_dim[1], n_proj_om, dev_dim[3:5], sim_env$n_sims))
  sim_env[[proj_name]][,,,,,sim] <- proj_args$ln_seldevs[,proj_yrs,,,,drop = FALSE]

  # scale each region, sex and fleet's projection years to the fit's standardization, then write them
  if(isTRUE(data[[paste0(type, "_selex_type")]] == 1)) {
    sel_l <- proj$sel_l # [region, year, len, sex, fleet]
    for(r in seq_len(dim(sel_l)[1])) {
      for(s in seq_len(dim(sel_l)[4])) {
        for(f in seq_len(dim(sel_l)[5])) {
          to_fit <- sum(selex$sel_l[r,n_fit,,s,f]) / sum(sel_l[r,n_fit,,s,f]) # 1 unless the form is centered over its years
          if(is.finite(to_fit)) sel_l[r,proj_yrs,,s,f] <- sel_l[r,proj_yrs,,s,f] * to_fit
        } # end f loop
      } # end s loop
    } # end r loop
    sim_sel_at_length(sim_env, type, sel_l, proj_yrs, sim)
  } else {
    sel <- proj$sel # [pop, region, year, season, age, sex, fleet]
    for(p in seq_len(dim(sel)[1])) {
      for(r in seq_len(dim(sel)[2])) {
        for(seas in seq_len(dim(sel)[4])) {
          for(s in seq_len(dim(sel)[6])) {
            for(f in seq_len(dim(sel)[7])) {
              to_fit <- sum(selex$sel[p,r,n_fit,seas,,s,f]) / sum(sel[p,r,n_fit,seas,,s,f]) # 1 unless the form is centered over its years
              if(is.finite(to_fit)) sel[p,r,proj_yrs,seas,,s,f] <- sel[p,r,proj_yrs,seas,,s,f] * to_fit
            } # end f loop
          } # end s loop
        } # end seas loop
      } # end r loop
    } # end p loop
    sim_env[[paste0(type, "_sel")]][,,proj_yrs,,,,,sim] <- sel[,,proj_yrs,,,,,drop = FALSE]
  }

  return(invisible(NULL))

} # end draw_sel_devs_past_fit
