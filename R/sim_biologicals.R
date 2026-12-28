# Operating model
#
# Growth and movement deviations drawn from the processes the fit penalizes, and both rebuilt from the
# deviation arrays by the fit's own functions, so a draw reaches weight at age, selectivity and movement.

#' Arguments of a model function from the data and parameter lists
#'
#' Matches each argument of \code{fn} by name, taking a value in \code{...} first, then the
#' parameter list, then the data list. Arguments found nowhere keep the function's own
#' default.
#'
#' @param fn A model function, such as \code{\link{Get_Growth}}.
#' @param data Data list from the fitted model.
#' @param pars Parameter list at the fitted values.
#' @param ... Values for arguments the lists do not have, or have under another name.
#'
#' @return Named list for \code{do.call(fn, ...)}.
#'
#' @keywords internal
match_model_args <- function(fn, data, pars, ...) {

  matched <- list(...)
  for(name in setdiff(names(formals(fn)), names(matched))) { # get function arg names
    if(!is.null(pars[[name]])) {
      matched[[name]] <- pars[[name]] # if matching pars then input
    } else if(!is.null(data[[name]])) {
      matched[[name]] <- data[[name]] # if matching data then input
    }
  } # end name loop

  return(matched)

} # end function

#' Rebuild growth for every replicate from its deviations
#'
#' Runs the fit's \code{\link{Get_Growth}} at each replicate's \code{ln_growth_devs} and
#' \code{ln_growth_semipar_devs}, and writes the result through
#' \code{\link{take_sim_growth_years}}. Under cohort growth, only the years before
#' \code{growth_cohort_styr} are built here, and the rest are advanced one year at a time
#' by \code{\link{advance_sim_growth_year}} from \code{growth_state}.
#'
#' @param sim_env Simulation environment with \code{growth_args} from
#'   \code{\link{Setup_Sim_Growth_RE}} or \code{dsem_growth_args} from
#'   \code{\link{Setup_Sim_DSEM}}, and the deviation arrays with replicates last.
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
derive_sim_growth <- function(sim_env) {

  growth_args <- sim_growth_args(sim_env)
  cohort_growth <- isTRUE(growth_args$growth_tv_type == 1)
  if(cohort_growth) sim_env$growth_state <- vector("list", sim_env$n_sims)

  # the fit builds the years before the propagation starts up front and advances the rest
  built_yrs <- if(cohort_growth) seq_len(max(1, growth_args$growth_cohort_styr - 1)) else seq_len(sim_env$n_yrs)

  for(sim in seq_len(sim_env$n_sims)) {
    growth_args <- sim_growth_args(sim_env, sim)
    growth_args$ln_growth_devs <- sim_growth_devs(sim_env, "ln_growth_devs", sim)
    growth_args$ln_growth_semipar_devs <- sim_growth_devs(sim_env, "ln_growth_semipar_devs", sim)
    growth <- do.call(Get_Growth, growth_args)
    take_sim_growth_years(sim_env, sim, growth, built_yrs)
    if(cohort_growth) sim_env$growth_state[[sim]] <- growth
  } # end sim loop

  return(invisible(NULL))

} # end function

#' One replicate's growth deviations
#'
#' @param sim_env Simulation environment.
#' @param par_name \code{"ln_growth_devs"} or \code{"ln_growth_semipar_devs"}.
#' @param sim Replicate index.
#'
#' @return The five-dimensional array \code{\link{Get_Growth}} takes, or \code{NULL} when
#'   the operating model has no such array.
#'
#' @keywords internal
sim_growth_devs <- function(sim_env, par_name, sim) {
  devs <- sim_env[[par_name]]
  if(is.null(devs)) return(NULL)
  return(array(devs[,,,,,sim], dim = dim(devs)[-6]))
} # end function

#' Advance one replicate's cohort growth by a year
#'
#' Runs the fit's \code{\link{Get_Growth_Year}} at this replicate's deviations and its own
#' numbers at age at the start of the year. Called from \code{\link{run_annual_cycle}}
#' before anything else in the year, as in the estimation model.
#'
#' @param y Year index.
#' @param sim Replicate index.
#' @param sim_env Simulation environment with \code{growth_state} from
#'   \code{\link{derive_sim_growth}}.
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
advance_sim_growth_year <- function(y, sim, sim_env) {

  growth_args <- sim_growth_args(sim_env, sim)
  growth_args <- growth_args[names(growth_args) %in% names(formals(Get_Growth_Year))]
  growth_args$ln_growth_devs <- sim_growth_devs(sim_env, "ln_growth_devs", sim)
  growth_args$ln_growth_semipar_devs <- sim_growth_devs(sim_env, "ln_growth_semipar_devs", sim)
  NAA_y <- array(sim_env$NAA[,,y,1,,,sim], dim = c(sim_env$n_pop, sim_env$n_regions, sim_env$n_ages, sim_env$n_sexes))

  growth <- do.call(Get_Growth_Year, c(growth_args, list(growth = sim_env$growth_state[[sim]], y = y, NAA_y = NAA_y)))
  sim_env$growth_state[[sim]] <- growth
  take_sim_growth_years(sim_env, sim, growth, y)

  return(invisible(NULL))

} # end function

#' Write years of one replicate's growth into the operating model
#'
#' Writes weight at age, the size-age transition matrix, and what the estimation model
#' forms from them in \code{\link{compute_mortality_year}}, which are the weight of what each fleet
#' selects, and under selectivity at length, each fleet's selectivity at age. A fleet that also
#' retains at length keeps the share \code{\link{get_ret_at_age}} gives, and its discarded fish
#' have their own weight at age, \code{WAA_disc}. Weight at age is left as is when it is
#' supplied as data (\code{derive_waa = 0}).
#'
#' @param sim_env Simulation environment with \code{growth_length_sel} from
#'   \code{\link{Setup_Sim_Growth_RE}} or \code{\link{Setup_Sim_DSEM}}.
#' @param sim Replicate index.
#' @param growth Growth list from \code{\link{Get_Growth}} or
#'   \code{\link{Get_Growth_Year}}.
#' @param yrs Years to write.
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
take_sim_growth_years <- function(sim_env, sim, growth, yrs) {

  # growth settings and selectivity at length for this replicate
  growth_args <- sim_growth_args(sim_env, sim)
  if(!is.null(sim_env$growth_length_sel_by_sim)) {
    length_sel <- sim_env$growth_length_sel_by_sim[[sim]]
  } else {
    length_sel <- sim_env$growth_length_sel
  }
  len_mid <- growth_len_mid(growth_args$growth_len_lower)
  n_pop <- sim_env$n_pop
  n_regions <- sim_env$n_regions
  n_seas <- sim_env$n_seas
  n_sexes <- sim_env$n_sexes

  for(y in yrs) {

    # age-length keys
    if(!is.null(sim_env$SizeAgeTrans_fish)) sim_env$SizeAgeTrans_fish[,,y,,,,,,sim] <- growth$SizeAgeTrans_fish[,,y,,,,,]
    if(!is.null(sim_env$SizeAgeTrans_srv)) sim_env$SizeAgeTrans_srv[,,y,,,,,,sim] <- growth$SizeAgeTrans_srv[,,y,,,,,]

    # weight at age, reweighted by selectivity at length where a fleet asks for it
    if(!is.null(growth$WAA)) {
      WAA_fish <- growth$WAA_fish
      WAA_srv <- growth$WAA_srv
      if(length_sel$fish_selex_type == 1 && any(length_sel$fish_waa_selected == 1)) {
        WAA_fish <- growth_selected_waa_year(WAA_fish, growth$SizeAgeTrans_fish, length_sel$fish_sel_l, growth_args$wt_len_pars, len_mid, length_sel$fish_waa_selected, y, n_pop, n_regions, n_seas, n_sexes, ret_sel_l = length_sel$ret_sel_l)
        if(length_sel$ret_selex_type == 1) { # retention at length too, so the fish discarded weigh less than the fish landed
          WAA_disc <- growth_selected_waa_year(growth$WAA_fish, growth$SizeAgeTrans_fish, length_sel$fish_sel_l, growth_args$wt_len_pars, len_mid, length_sel$fish_waa_selected, y, n_pop, n_regions, n_seas, n_sexes, ret_sel_l = length_sel$ret_sel_l, discarded = TRUE)
          if(is.null(sim_env$WAA_disc)) sim_env$WAA_disc <- sim_env$WAA_fish
          sim_env$WAA_disc[,,y,,,,,sim] <- WAA_disc[,,y,,,,]
        }
      }
      if(length_sel$srv_selex_type == 1 && any(length_sel$srv_waa_selected == 1)) WAA_srv <- growth_selected_waa_year(WAA_srv, growth$SizeAgeTrans_srv, length_sel$srv_sel_l, growth_args$wt_len_pars, len_mid, length_sel$srv_waa_selected, y, n_pop, n_regions, n_seas, n_sexes)
      sim_env$WAA[,,y,,,,sim] <- growth$WAA[,,y,,,]
      sim_env$WAA_fish[,,y,,,,,sim] <- WAA_fish[,,y,,,,]
      sim_env$WAA_srv[,,y,,,,,sim] <- WAA_srv[,,y,,,,]
    }

    # selectivity at length read through this replicate's key, one curve per fleet, sex, season and origin
    for(p in 1:n_pop) {
      for(r in 1:n_regions) {
        for(seas in 1:n_seas) {
          for(s in 1:n_sexes) {
            if(length_sel$fish_selex_type == 1 || length_sel$ret_selex_type == 1) {
              for(f in seq_len(dim(growth$SizeAgeTrans_fish)[8])) {
                key <- growth$SizeAgeTrans_fish[p,r,y,seas,,,s,f]
                if(length_sel$fish_selex_type == 1) {
                  sim_env$fish_sel[p,r,y,seas,,s,f,sim] <- length_sel$fish_sel_l[r,y,,s,f] %*% key
                  if(!is.null(length_sel$fish_sel_zero_ages)) sim_env$fish_sel[p,r,y,seas,which(length_sel$fish_sel_zero_ages[,f] == 1),s,f,sim] <- 0 # ages the fleet does not select
                }
                if(length_sel$ret_selex_type == 1) {
                  taken_l <- if(length_sel$fish_selex_type == 1) length_sel$fish_sel_l[r,y,,s,f] else NULL # retention averages over the lengths taken
                  sim_env$ret_sel[p,r,y,seas,,s,f,sim] <- get_ret_at_age(key, length_sel$ret_sel_l[r,y,,s,f], sel_l = taken_l)
                }
              } # end f loop
            }
            if(length_sel$srv_selex_type == 1) {
              for(sf in seq_len(dim(growth$SizeAgeTrans_srv)[8])) {
                sim_env$srv_sel[p,r,y,seas,,s,sf,sim] <- length_sel$srv_sel_l[r,y,,s,sf] %*% growth$SizeAgeTrans_srv[p,r,y,seas,,,s,sf]
                if(!is.null(length_sel$srv_sel_zero_ages)) sim_env$srv_sel[p,r,y,seas,which(length_sel$srv_sel_zero_ages[,sf] == 1),s,sf,sim] <- 0 # ages the survey does not select
              } # end sf loop
            }
          } # end s loop
        } # end seas loop
      } # end r loop
    } # end p loop

  } # end y loop

  return(invisible(NULL))

} # end function

#' Growth arguments the operating model rebuilds growth with
#'
#' Uses \code{growth_args} from \code{\link{Setup_Sim_Growth_RE}} when the fit penalizes
#' its growth deviations, and \code{dsem_growth_args} from \code{\link{Setup_Sim_DSEM}}
#' otherwise. A replicate with its own parameter draw uses its own.
#'
#' @param sim_env Simulation environment.
#' @param sim Replicate index, or \code{NULL} for the arguments all replicates share
#'   (default = \code{NULL}).
#'
#' @return Named list of \code{\link{Get_Growth}} arguments, or \code{NULL}.
#'
#' @keywords internal
sim_growth_args <- function(sim_env, sim = NULL) {
  if(!is.null(sim) && !is.null(sim_env$growth_args_by_sim)) return(sim_env$growth_args_by_sim[[sim]])
  if(!is.null(sim_env$growth_args)) sim_env$growth_args else sim_env$dsem_growth_args
} # end function

#' Selectivity at length for the rebuilt size-age transition matrices
#'
#' Gets the reported selectivity at length, extended to the operating model's years, and
#' which fleets weight their catch by what they select.
#'
#' @param data Data list from the fitted model.
#' @param rep Report list from the fitted model, only needed under selectivity at length.
#' @param n_sim_yrs Number of years in the operating model.
#'
#' @return List with the three selectivity type indicators, the selected weight indicators,
#'   the ages the fishery and survey do not select (\code{NULL} for none) and the fishery,
#'   retention and survey selectivity at length.
#'
#' @keywords internal
sim_growth_length_sel <- function(data, rep, n_sim_yrs) {

  # set sel at length true
  sel_at_length <- c(fish = isTRUE(data$fish_selex_type == 1),
                     ret = isTRUE(data$ret_selex_type == 1),
                     srv = isTRUE(data$srv_selex_type == 1))

  if(any(sel_at_length) && is.null(rep)) {
    stop("The fit has selectivity at length, so rebuilding growth in the operating model needs rep, ",
         "the fit's report, for the selectivity at length the rebuilt keys are read through.")
  }

  sel_length_arrays <- list()
  for(sel_name in names(sel_at_length)[sel_at_length]) {
    sel_array <- rep[[paste0(sel_name, "_sel_l")]] # [region, year, len, sex, fleet]
    n_rep_yrs <- dim(sel_array)[2]
    if(n_rep_yrs > n_sim_yrs) sel_array <- sel_array[,seq_len(n_sim_yrs),,,,drop = FALSE]
    if(n_rep_yrs < n_sim_yrs) sel_array <- extend_years(sel_array, n_sim_yrs - n_rep_yrs, 2, "last")
    sel_length_arrays[[sel_name]] <- sel_array
  } # end sel_name loop

  # return arguments
  return(list(fish_selex_type = as.integer(sel_at_length[["fish"]]),
              ret_selex_type = as.integer(sel_at_length[["ret"]]),
              srv_selex_type = as.integer(sel_at_length[["srv"]]),
              fish_waa_selected = if(is.null(data$fish_waa_selected)) 0 else data$fish_waa_selected,
              srv_waa_selected = if(is.null(data$srv_waa_selected)) 0 else data$srv_waa_selected,
              fish_sel_zero_ages = data$fish_sel_zero_ages,
              srv_sel_zero_ages = data$srv_sel_zero_ages,
              fish_sel_l = sel_length_arrays$fish,
              ret_sel_l = sel_length_arrays$ret,
              srv_sel_l = sel_length_arrays$srv))

} # end function

#' Set up growth deviations for the operating model
#'
#' Sets up what each replicate needs to rebuild growth from its own deviations, including the fit's
#' time-varying and semi-parametric growth settings, deviation maps, process error
#' parameters, \code{\link{Get_Growth}} arguments and, under selectivity at length, the
#' reported selectivity at length. When the fit penalizes its own growth deviations,
#' \code{\link{draw_sim_growth_devs}} keeps the fit's values over \code{n_cond_yrs} and
#' draws the years after them in \code{\link{Setup_sim_env}}. Nothing is set up when a dsem
#' holds or links a growth deviation (\code{\link{Setup_Sim_DSEM}} does this instead), when
#' growth is supplied as data, or when growth has no deviations.
#'
#' @param sim_list Simulation list with \code{n_yrs} and \code{n_sims}.
#' @param data Data list from the fitted model.
#' @param pars Parameter list at the fitted values.
#' @param rep Report list from the fitted model (default = \code{NULL}). Required under
#'   selectivity at length.
#' @param pars_by_sim List of parameter lists, one per replicate, when each replicate has
#'   its own parameter draw (\code{sim_type = "joint"} in
#'   \code{\link{simulation_self_test}}) (default = \code{NULL}, \code{pars} for all).
#' @param rep_by_sim List of report lists, one per replicate, used with
#'   \code{pars_by_sim} (default = \code{NULL}, \code{rep} for all).
#'
#' @return Updated \code{sim_list} with \code{growth_args} and the growth deviation
#'   settings.
#'
#' @export Setup_Sim_Growth_RE
Setup_Sim_Growth_RE <- function(sim_list, data, pars, rep = NULL, pars_by_sim = NULL, rep_by_sim = NULL) {

  # return if no growth model
  if(is.null(data$growth_model) || data$growth_model == 0) return(sim_list)

  # return if no tv devs
  tv_devs_on <- !is.null(data$growth_tv_model) && any(data$growth_tv_model > 0)
  semipar_devs_on <- isTRUE(data$growth_semipar > 0)
  if(!tv_devs_on && !semipar_devs_on) return(sim_list)

  # return if using dsem
  dsem_holds <- isTRUE(any(data$growth_tv_dsem == 1)) || isTRUE(data$growth_semipar_dsem == 1) ||
    isTRUE(any(data$dsem_link_par %in% c("ln_growth_devs", "ln_growth_semipar_devs")))
  if(dsem_holds) return(sim_list)

  # return if not using dsem to get devs
  for(name in c("growth_tv_model", "growth_semipar", "growth_semipar_bins", "map_ln_growth_devs", "map_ln_growth_semipar_devs", "growth_rw_init_sigma")) {
    sim_list[[name]] <- data[[name]]
  } # end name loop
  sim_list$growth_pe_pars <- pars$growth_pe_pars
  sim_list$growth_args <- match_model_args(Get_Growth, data, pars, n_yrs = sim_list$n_yrs)
  sim_list$growth_length_sel <- sim_growth_length_sel(data, rep, sim_list$n_yrs)

  # replicates on their own parameter draws rebuild growth from their own
  if(!is.null(pars_by_sim)) {
    sim_list$growth_args_by_sim <- sim_list$growth_pe_pars_by_sim <- vector("list", sim_list$n_sims)
    for(sim in seq_len(sim_list$n_sims)) {
      sim_list$growth_args_by_sim[[sim]] <- match_model_args(Get_Growth, data, pars_by_sim[[sim]], n_yrs = sim_list$n_yrs)
      sim_list$growth_pe_pars_by_sim[[sim]] <- pars_by_sim[[sim]]$growth_pe_pars
    } # end sim loop
  }
  if(!is.null(rep_by_sim)) {
    sim_list$growth_length_sel_by_sim <- vector("list", sim_list$n_sims)
    for(sim in seq_len(sim_list$n_sims)) {
      sim_list$growth_length_sel_by_sim[[sim]] <- sim_growth_length_sel(data, rep_by_sim[[sim]], sim_list$n_yrs)
    } # end sim loop
  }
  return(sim_list)

} # end function

#' Extend a deviation map over the operating model's years
#'
#' Years past the fit are active in every column the fit varies, under new levels that
#' follow the sharing of that column's last active fitted year. Years the operating model
#' does not run are dropped.
#'
#' @param map Deviation levels \code{[n_pop x n_regions x n_yrs x n_bins x n_sexes]},
#'   \code{NA} where fixed.
#' @param n_yrs Number of years in the operating model.
#'
#' @return The map with \code{n_yrs} years.
#'
#' @keywords internal
sim_map_over_years <- function(map, n_yrs) {

  map_dim <- dim(map)
  if(map_dim[3] >= n_yrs) return(map[,,seq_len(n_yrs),,,drop = FALSE])
  map_out <- array(NA_real_, dim = c(map_dim[1:2], n_yrs, map_dim[4:5]))
  map_out[,,seq_len(map_dim[3]),,] <- map
  top_level <- if(all(is.na(map))) 0 else max(map, na.rm = TRUE)
  for(bin in seq_len(map_dim[4])) {
    active_yrs <- which(apply(map[,,,bin,,drop = FALSE], 3, function(m) any(!is.na(m))))
    if(length(active_yrs) == 0) next
    for(extra_yr in seq_len(n_yrs - map_dim[3])) {
      map_out[,,map_dim[3] + extra_yr,bin,] <- map[,,max(active_yrs),bin,] + top_level * extra_yr
    } # end extra_yr loop
  } # end bin loop
  return(map_out)

} # end function

#' Draw a deviation surface from the estimation model's process
#'
#' The reverse of \code{\link{Get_PE_loglik}}. A shared level is drawn once, at the sd the
#' penalty reads it at. Under iid, every level is drawn independently, and under a random
#' walk, each level steps from the year before. The 3D GMRF and separable AR1 draw each
#' population, region and sex's surface over years and \code{bins} from the precision,
#' conditional on the fixed cells. The first \code{n_cond} years keep the fit's deviations,
#' and later years are drawn given them.
#'
#' @param PE_model Process error code, as in \code{\link{Get_PE_loglik}}.
#' @param map Deviation levels \code{[n_pop x n_regions x n_yrs x n_bins x n_sexes]},
#'   \code{NA} where fixed.
#' @param pe_pars Process error parameters \code{[n_pop x n_regions x n_pars x n_sexes]},
#'   the half of \code{growth_pe_pars} the form reads.
#' @param bins Bins the correlated forms run over.
#' @param fit_devs The fit's deviations, dimensioned as \code{map}, only read in the first
#'   \code{n_cond} years (default = \code{NULL}).
#' @param n_cond Number of leading years that keep the fit's deviations
#'   (default = \code{0}, every year drawn).
#' @param rw_init_sigma Sd the estimation model gives a random walk's first year
#'   (default = \code{NULL}, the random walk's own sd). When supplied, that year keeps the
#'   replicate's own value.
#'
#' @return Array dimensioned as \code{map}. Fixed cells keep the fit's value, or zero when
#'   no fit is given.
#'
#' @keywords internal
draw_growth_pe_surface <- function(PE_model, map, pe_pars, bins, fit_devs = NULL, n_cond = 0, rw_init_sigma = NULL) {

  if(is.null(rw_init_sigma)) rw_init_sigma <- NA # the random walk's own sd

  map_dim <- dim(map)
  devs <- array(0, dim = map_dim)
  if(!is.null(fit_devs)) devs[is.na(map)] <- fit_devs[is.na(map)] # a fixed cell keeps its value, which a walk or field steps from
  if(n_cond > 0) devs[,,seq_len(n_cond),,] <- fit_devs[,,seq_len(n_cond),,] # conditioned years are the fit's
  levels <- sort(unique(as.vector(map))) # sort drops the fixed cells
  if(length(levels) == 0) return(devs)

  if(PE_model %in% c(1, 2)) {
    levels <- levels[order(arrayInd(match(levels, map), map_dim)[,3])] # by year, whichever way the fit numbered them
    for(level in levels) {
      level_cells <- which(map == level)
      first_cell <- arrayInd(level_cells[1], map_dim) # the slot the penalty reads this level at
      p <- first_cell[1]; r <- first_cell[2]; y <- first_cell[3]; bin <- first_cell[4]; s <- first_cell[5]
      sigma <- exp(pe_pars[p,r,bin,s])
      if(y <= n_cond) {
        draw <- fit_devs[p,r,y,bin,s] # conditioned years keep the fit's deviation
      } else if(PE_model == 2 && y == 1 && !is.na(rw_init_sigma) && !is.null(fit_devs)) {
        draw <- fit_devs[p,r,y,bin,s] # a diffuse start keeps its value
      } else if(PE_model == 1 || y == 1) {
        draw <- stats::rnorm(1, 0, sigma)
      } else {
        draw <- devs[p,r,y - 1,bin,s] + stats::rnorm(1, 0, sigma) # walks on from the year before, the fit's when conditioned
      }
      devs[level_cells] <- draw
    } # end level loop
    return(devs)
  } # end iid or random walk

  # one surface per population, region and sex, following the specified form's precision matrix
  for(p in seq_len(map_dim[1])) {
    for(r in seq_len(map_dim[2])) {
      for(s in seq_len(map_dim[5])) {
        map_slice <- array(map[p,r,,bins,s], dim = c(map_dim[3], length(bins))) # [year, bin]
        if(all(is.na(map_slice))) next
        fit_slice <- array(devs[p,r,,bins,s], dim = c(map_dim[3], length(bins))) # [year, bin], the fit's in conditioned and fixed cells, zero elsewhere
        if(PE_model == 5) {
          rho_bin <- rho_trans(pe_pars[p,r,1,s])
          rho_year <- rho_trans(pe_pars[p,r,2,s])
          marginal_sd <- exp(pe_pars[p,r,4,s]) / sqrt(1 - rho_year^2) / sqrt(1 - rho_bin^2) # marginal sd from the conditional one
          precision <- kronecker(ar1_precision(length(bins), rho_bin), ar1_precision(map_dim[3], rho_year)) / marginal_sd^2 # year fastest
          is_free <- !is.na(as.vector(map_slice))
          nodes <- as.vector(fit_slice)
          node_year <- rep(seq_len(map_dim[3]), times = length(bins))
        } else {
          precision <- Get_3d_precision(length(bins), map_dim[3], pe_pars[p,r,1,s], pe_pars[p,r,2,s], pe_pars[p,r,3,s], pe_pars[p,r,4,s],
                                        Var_Type = if(PE_model == 3) 0 else 1) # bin fastest
          precision <- as.matrix(precision)
          precision <- (precision + t(precision)) / 2
          is_free <- !is.na(as.vector(t(map_slice)))
          nodes <- as.vector(t(fit_slice))
          node_year <- rep(seq_len(map_dim[3]), each = length(bins))
        }
        # the free cells given the known ones (fixed cells at their values, the fit's in conditioned years) have the precision's
        # free block, centered on the conditional mean
        is_free <- is_free & node_year > n_cond
        if(any(is_free)) {
          free_precision <- precision[is_free, is_free, drop = FALSE]
          cond_mean <- -solve(free_precision, precision[is_free, !is_free, drop = FALSE] %*% nodes[!is_free])
          nodes[is_free] <- as.vector(cond_mean) + backsolve(chol(free_precision), stats::rnorm(sum(is_free)))
        }
        if(PE_model == 5) {
          devs[p,r,,bins,s] <- matrix(nodes, map_dim[3], length(bins))
        } else {
          devs[p,r,,bins,s] <- t(matrix(nodes, length(bins), map_dim[3]))
        }
      } # end s loop
    } # end r loop
  } # end p loop

  return(devs)

} # end function

#' Draw growth deviations for every replicate and rebuild growth
#'
#' Draws each time-varying growth parameter and the semi-parametric surface with
#' \code{\link{draw_growth_pe_surface}}, at the fitted process error parameters. The fit's
#' maps decide what is drawn. Fixed cells stay at zero, a shared level gets one draw, and
#' years past the fit are active. The first \code{n_cond_yrs} years keep the fit's
#' deviations (or the replicate's own draw under a joint self-test). Growth is then
#' rebuilt with \code{\link{derive_sim_growth}}.
#'
#' @param sim_env Simulation environment with what \code{\link{Setup_Sim_Growth_RE}}
#'   stored, \code{n_yrs}, \code{n_sims} and \code{n_cond_yrs} (\code{NULL} or \code{0}
#'   draws every year).
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
draw_sim_growth_devs <- function(sim_env) {

  # get dimensions
  growth_args <- sim_env$growth_args
  n_yrs <- sim_env$n_yrs
  n_sims <- sim_env$n_sims
  if(is.null(sim_env$growth_tv_model)) {
    growth_tv_model <- rep(0, dim(growth_args$ln_growth_devs)[4])
  } else {
    growth_tv_model <- sim_env$growth_tv_model
  }
  growth_semipar <- if(is.null(sim_env$growth_semipar)) 0 else sim_env$growth_semipar
  rw_init_sigma <- if(is.null(sim_env$growth_rw_init_sigma)) NA else sim_env$growth_rw_init_sigma

  # get mapping stuff
  map_tv_devs <- sim_map_over_years(sim_env$map_ln_growth_devs, n_yrs)
  map_semipar_devs <- sim_map_over_years(sim_env$map_ln_growth_semipar_devs, n_yrs)
  if(is.null(sim_env$growth_semipar_bins)) {
    bins <- seq_len(dim(map_semipar_devs)[4])
  } else {
    bins <- sim_env$growth_semipar_bins
  }
  tv_dim <- dim(map_tv_devs)
  semipar_dim <- dim(map_semipar_devs)

  # do draws of growth devs
  n_cond <- min(n_yrs, if(is.null(sim_env$n_cond_yrs)) 0 else sim_env$n_cond_yrs) # years that take the fit's deviations
  tv_devs <- array(0, dim = c(tv_dim, n_sims))
  semipar_devs <- array(0, dim = c(semipar_dim, n_sims))
  for(sim in seq_len(n_sims)) {

    # the deviations the first n_cond_yrs years keep, and the process error after them. the fit's, or this
    # replicate's own draw under a joint self test. zero past the fit's years
    growth_args_sim <- sim_growth_args(sim_env, sim)
    # [pop, region, slot, sex, half]
    if(!is.null(sim_env$growth_pe_pars_by_sim)) {
      pe_pars <- sim_env$growth_pe_pars_by_sim[[sim]]
    } else {
      pe_pars <- sim_env$growth_pe_pars
    }
    fit_tv_devs <- array(0, dim = tv_dim)
    fit_semipar_devs <- array(0, dim = semipar_dim)
    if(any(growth_tv_model > 0)) {
      fit_yrs <- seq_len(min(n_yrs, dim(growth_args_sim$ln_growth_devs)[3]))
      fit_tv_devs[,,fit_yrs,,] <- growth_args_sim$ln_growth_devs[,,fit_yrs,,]
    }
    if(growth_semipar > 0) {
      fit_yrs <- seq_len(min(n_yrs, dim(growth_args_sim$ln_growth_semipar_devs)[3]))
      fit_semipar_devs[,,fit_yrs,,] <- growth_args_sim$ln_growth_semipar_devs[,,fit_yrs,,]
    }

    # one column wide surface per varying parameter, its sd in that parameter's time-varying slot
    for(par_idx in which(growth_tv_model > 0)) {
      pe_par <- array(pe_pars[,,par_idx,,1], dim = c(tv_dim[1:2], 1, tv_dim[5]))
      tv_devs[,,,par_idx,,sim] <- draw_growth_pe_surface(growth_tv_model[par_idx], map_tv_devs[,,,par_idx,,drop = FALSE], pe_par, 1,
                                                         fit_devs = fit_tv_devs[,,,par_idx,,drop = FALSE], n_cond = n_cond, rw_init_sigma = rw_init_sigma)
    } # end par_idx loop
    if(growth_semipar > 0) semipar_devs[,,,,,sim] <- draw_growth_pe_surface(growth_semipar, map_semipar_devs, array(pe_pars[,,,,2], dim = dim(pe_pars)[1:4]), bins,
                                                                            fit_devs = fit_semipar_devs, n_cond = n_cond, rw_init_sigma = rw_init_sigma)
  } # end sim loop

  # return stuff
  sim_env$ln_growth_devs <- tv_devs
  sim_env$ln_growth_semipar_devs <- semipar_devs
  derive_sim_growth(sim_env)
  return(invisible(NULL))

} # end function

#' One replicate's movement setting
#'
#' The replicate's own setting under a joint self-test, otherwise the one all replicates
#' share, with \code{move_args} falling back on the dsem's.
#'
#' @param sim_env Simulation environment.
#' @param name \code{"move_args"}, \code{"move_devs_fit"}, \code{"move_pe_pars"},
#'   \code{"move_pop_corr_pars"}, \code{"move_seas_corr_pars"} or
#'   \code{"move_sex_corr_pars"}.
#' @param sim Replicate index.
#'
#' @return The setting.
#'
#' @keywords internal
sim_move_setting <- function(sim_env, name, sim) {
  if(!is.null(sim_env$move_by_sim)) return(sim_env$move_by_sim[[sim]][[name]])
  if(name == "move_args" && is.null(sim_env$move_args)) return(sim_env$dsem_move_args)
  return(sim_env[[name]])
} # end function

#' Rebuild movement for every replicate from its deviations
#'
#' Runs the fit's \code{\link{Get_Movement}} at each replicate's \code{move_devs} and writes
#' the movement matrix (and the rate matrix under continuous movement).
#'
#' @param sim_env Simulation environment with \code{move_args} from
#'   \code{\link{Setup_Sim_Movement}} or \code{dsem_move_args} from
#'   \code{\link{Setup_Sim_DSEM}}, and \code{move_devs} with replicates last.
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
derive_sim_movement <- function(sim_env) {

  for(sim in seq_len(sim_env$n_sims)) {
    move_args <- sim_move_setting(sim_env, "move_args", sim)
    move_args$move_devs <-array(sim_env$move_devs[,,,,,,,sim], dim = dim(sim_env$move_devs)[-8])
    movement <- do.call(Get_Movement, move_args)
    sim_env$Movement[,,,,,,,sim] <- movement$Movement
    if(!is.null(sim_env$Mrate) && !is.null(movement$Mrate)) sim_env$Mrate[,,,,,,,sim] <- movement$Mrate
    if(!is.null(sim_env$move_steps) && !is.null(movement$move_steps)) sim_env$move_steps$Mrate[,,,,,,,sim] <- movement$move_steps$Mrate # each step's rates
  } # end sim loop

  return(invisible(NULL))

} # end function

#' Set up movement deviations for the operating model
#'
#' Sets up what each replicate needs to rebuild movement from its own deviations, including the fit's
#' movement settings, deviation map, process error and correlation parameters,
#' \code{\link{Get_Movement}} arguments and fitted deviations. When the fit penalizes its
#' own movement deviations, \code{\link{draw_sim_move_devs}} keeps the fit's values over
#' \code{n_cond_yrs} and draws the years after them in \code{\link{Setup_sim_env}}. When a
#' dsem holds or links them, \code{\link{Setup_Sim_DSEM}} draws them instead. Nothing is set
#' up when the fit has no movement deviations or movement is fixed.
#'
#' @param sim_list Simulation list with \code{n_yrs}, \code{n_sims} and \code{expm_nsub}.
#' @param data Data list from the fitted model.
#' @param pars Parameter list at the fitted values.
#' @param pars_by_sim List of parameter lists, one per replicate, when each replicate has
#'   its own parameter draw (\code{sim_type = "joint"} in
#'   \code{\link{simulation_self_test}}) (default = \code{NULL}, \code{pars} for all).
#'
#' @return Updated \code{sim_list} with \code{move_args} and the movement deviation
#'   settings.
#'
#' @export Setup_Sim_Movement
Setup_Sim_Movement <- function(sim_list, data, pars, pars_by_sim = NULL) {

  if(is.null(data$map_move_devs) || all(is.na(data$map_move_devs)) || isTRUE(data$use_fixed_movement == 1)) return(sim_list) # no deviations to draw

  n_fit_yrs <- length(data$years)
  n_sim_yrs <- sim_list$n_yrs
  for(name in c("move_pop_re", "move_year_re", "move_seas_re", "move_age_re", "move_sex_re", "move_dsem", "move_pairs", "map_move_devs",
              "move_pe_block", "move_pop_block", "move_year_block", "move_seas_block", "move_age_block", "move_sex_block")) sim_list[[name]] <- data[[name]]
  for(name in c("move_pe_pars", "move_pop_corr_pars", "move_seas_corr_pars", "move_sex_corr_pars")) {
    sim_list[[name]] <- pars[[name]]
  } # end name loop
  sim_list$move_devs_fit <- pars$move_devs # the conditioned years reproduce these

  # movement keeps the fit's year count so covariates stop at the data, as the dsem route does
  sim_list$move_args <- match_model_args(Get_Movement, data, pars,
                                         n_yrs = min(n_fit_yrs, n_sim_yrs),
                                         n_proj_yrs_devs = max(0, n_sim_yrs - n_fit_yrs),
                                         n_ages = length(data$ages),
                                         expm_nsub = if(is.null(data$move_expm_nsub)) 0 else data$move_expm_nsub)

  # replicates on their own parameter draws rebuild movement from their own
  if(!is.null(pars_by_sim)) {
    sim_list$move_by_sim <- vector("list", sim_list$n_sims)
    for(sim in seq_len(sim_list$n_sims)) {
      pars_sim <- pars_by_sim[[sim]]
      sim_list$move_by_sim[[sim]] <- list(
        move_args = match_model_args(Get_Movement, data, pars_sim,
                                     n_yrs = min(n_fit_yrs, n_sim_yrs),
                                     n_proj_yrs_devs = max(0, n_sim_yrs - n_fit_yrs),
                                     n_ages = length(data$ages),
                                     expm_nsub = if(is.null(data$move_expm_nsub)) 0 else data$move_expm_nsub),
        move_devs_fit = pars_sim$move_devs, # the conditioned years reproduce these
        move_pe_pars = pars_sim$move_pe_pars,
        move_pop_corr_pars = pars_sim$move_pop_corr_pars,
        move_seas_corr_pars = pars_sim$move_seas_corr_pars,
        move_sex_corr_pars = pars_sim$move_sex_corr_pars
      )
    } # end sim loop
  }
  return(sim_list)

} # end function

#' Draw movement deviations for every replicate and rebuild movement
#'
#' The first \code{n_cond_yrs} years keep the fit's deviations (or the replicate's own draw
#' under a joint self-test), and later years are drawn from the process the estimation
#' model penalizes, with an AR1 over ages where that dimension is \code{"ar1"}, an unstructured
#' correlation across populations, seasons or sexes where a dimension is \code{"us"}, and
#' independent otherwise. An AR1 over years continues from the last conditioned year, and
#' with no conditioned years the whole series is drawn from its stationary distribution.
#' One value is drawn per block of each dimension, as the estimation model's map shares
#' them, and cells the map fixes stay at zero. Movement is then rebuilt with
#' \code{\link{derive_sim_movement}}.
#'
#' @param sim_env Simulation environment with what \code{\link{Setup_Sim_Movement}} stored,
#'   \code{n_yrs}, \code{n_sims} and \code{n_cond_yrs} (\code{NULL} or \code{0} draws every
#'   year).
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
draw_sim_move_devs <- function(sim_env) {

  fit_dims <- dim(sim_env$move_args$move_devs) # [pop, from, to, year, season, age, sex] of the fit
  n_years_fit <- fit_dims[4]
  n_years_sim <- sim_env$n_yrs
  n_sims <- sim_env$n_sims
  move_pairs <- sim_env$move_pairs
  n_cond <- min(n_years_sim, if(is.null(sim_env$n_cond_yrs)) 0 else sim_env$n_cond_yrs) # years that take the fit's deviations
  drawn_years <- if(n_cond < n_years_sim) (n_cond + 1):n_years_sim else integer(0) # years drawn after them
  year_ar1 <- sim_env$move_year_re == 2
  year_shared <- sim_env$move_year_re == 0

  # the conditioned years are the fit's, for every replicate
  move_devs <- array(0, dim = c(fit_dims[1:3], n_years_sim, fit_dims[5:7], n_sims))
  for(sim in seq_len(n_sims)) {
    move_devs[,,,seq_len(n_cond),,,,sim] <- sim_move_setting(sim_env, "move_devs_fit", sim)[,,,seq_len(n_cond),,,] # each replicate's own draw under a joint self test
  } # end sim loop
  if(length(drawn_years) == 0) {
    sim_env$move_devs <- move_devs
    derive_sim_movement(sim_env)
    return(invisible(NULL))
  }

  # the block of every level, with the fit's year blocks extended so projection years stay active
  year_block <- sim_env$move_year_block[seq_len(min(n_years_fit, n_years_sim))]
  if(n_years_sim > n_years_fit) {
    extra <- (n_years_fit + 1):n_years_sim
    year_block <- c(year_block, if(year_shared) rep(1, length(extra)) else max(year_block, na.rm = TRUE) + seq_along(extra))
  }
  blocks <- list(pop = sim_env$move_pop_block, season = sim_env$move_seas_block, age = sim_env$move_age_block, sex = sim_env$move_sex_block)
  active <- list() # the levels that hold a deviation
  take <- list() # the drawn block each active level reads
  reads <- list() # the level the map is read at for each block
  n_blocks <- c(pop = 0, season = 0, age = 0, sex = 0) # number of blocks
  for(dim_name in c("pop", "season", "age", "sex")) {
    tmp_block <- blocks[[dim_name]] # block of every level
    active[[dim_name]] <- which(!is.na(tmp_block))
    take[[dim_name]] <- tmp_block[!is.na(tmp_block)]
    n_blocks[dim_name] <- max(c(0, tmp_block), na.rm = TRUE)
    reads[[dim_name]] <- match(seq_len(n_blocks[dim_name]), tmp_block) # first level of each block
  } # end dim_name loop
  drawn_year_blocks <- unique(year_block[drawn_years][!is.na(year_block[drawn_years])]) # the year blocks drawn, in order
  active_years <- drawn_years[!is.na(year_block[drawn_years])]
  take_year <- match(year_block[active_years], drawn_year_blocks)
  n_drawn_years <- length(drawn_year_blocks)
  read_year <- pmin(match(drawn_year_blocks, year_block), n_years_fit) # the map has the fit's years only
  last_cond_year <- if(n_cond > 0) max(which(!is.na(year_block[seq_len(n_cond)])), 0) else 0 # the year an ar1 continues from

  # the factors that color each dim, ar1 over ages, unstructured over populations, seasons and sexes, identity otherwise
  ar1_chol <- function(n, rho) if(n == 1 || rho == 0) diag(n) else t(chol(rho^abs(outer(1:n, 1:n, "-"))))
  us_or_identity <- function(code, pars, n) if(code == 2) build_us_chol(pars, n) else diag(n)

  for(b in seq_len(max(sim_env$move_pe_block))) {

    # the pairs in this block, each drawn on its own, and which drawn cells the map estimates
    pairs_drawn <- which(sim_env$move_pe_block == b)
    n_pairs_drawn <- length(pairs_drawn)
    n_drawn <- c(n_pairs_drawn, n_blocks[["pop"]], n_drawn_years, n_blocks[["season"]], n_blocks[["age"]], n_blocks[["sex"]]) # [pair, pop, year, season, age, sex]
    estimated <- array(FALSE, dim = n_drawn)
    for(j in 1:n_pairs_drawn) {
      region_from <- move_pairs[pairs_drawn[j], 1]
      region_to <- move_pairs[pairs_drawn[j], 2]
      estimated[j,,,,,] <- !is.na(sim_env$map_move_devs[reads$pop, region_from, region_to, read_year, reads$season, reads$age, reads$sex, drop = FALSE])
    } # end j loop
    if(!any(estimated)) next # nothing estimated in this block
    region_from <- move_pairs[pairs_drawn[1], 1] # the pair this block's process error is read at
    region_to <- move_pairs[pairs_drawn[1], 2]
    continues <- year_ar1 && last_cond_year > 0 # the ar1 runs on from the fit's last year rather than restarting

    for(sim in 1:n_sims) {

      # this replicate's correlations and marginal sd, either the fit's, or its own draw under a joint self test
      move_pe_pars <- sim_move_setting(sim_env, "move_pe_pars", sim)
      chol_pop <- us_or_identity(sim_env$move_pop_re, sim_move_setting(sim_env, "move_pop_corr_pars", sim), n_blocks[["pop"]])
      chol_season <- us_or_identity(sim_env$move_seas_re, sim_move_setting(sim_env, "move_seas_corr_pars", sim), n_blocks[["season"]])
      chol_sex <- us_or_identity(sim_env$move_sex_re, sim_move_setting(sim_env, "move_sex_corr_pars", sim), n_blocks[["sex"]])
      rho_year <- if(year_ar1) rho_trans(move_pe_pars[region_from, region_to, 3]) else 0
      rho_age <- if(sim_env$move_age_re == 2) rho_trans(move_pe_pars[region_from, region_to, 2]) else 0
      sd_marginal <- exp(move_pe_pars[region_from, region_to, 1]) / sqrt(1 - rho_year^2) / sqrt(1 - rho_age^2)
      chol_age <- ar1_chol(n_blocks[["age"]], rho_age)
      chol_year <- if(year_ar1 && !continues) ar1_chol(n_drawn_years, rho_year) else diag(n_drawn_years)

      # the last conditioned year's deviation, per drawn cell
      move_devs_fit <- sim_move_setting(sim_env, "move_devs_fit", sim)
      last_fit <- array(0, dim = n_drawn[-3])
      if(last_cond_year > 0) {
        for(j in 1:n_pairs_drawn) {
          last_fit[j,,,,] <- move_devs_fit[reads$pop, move_pairs[pairs_drawn[j], 1], move_pairs[pairs_drawn[j], 2], last_cond_year, reads$season, reads$age, reads$sex, drop = FALSE]
        } # end j loop
      }

      # color a standard normal array along each dim, in the drawn order [pair, pop, year, season, age, sex]
      draw <- array(stats::rnorm(prod(n_drawn)), dim = n_drawn)
      draw <- color_naa_dim(draw, chol_pop, 2)
      draw <- color_naa_dim(draw, chol_year, 3)
      draw <- color_naa_dim(draw, chol_season, 4)
      draw <- color_naa_dim(draw, chol_age, 5)
      draw <- color_naa_dim(draw, chol_sex, 6)
      draw <- sd_marginal * draw

      # an ar1 continuing from the fit, where each year is rho times the year before plus an innovation of sd sqrt(1 - rho^2)
      if(continues) {
        previous <- last_fit
        for(y in 1:n_drawn_years) {
          previous <- rho_year * previous + sqrt(1 - rho_year^2) * array(draw[,,y,,,], dim = n_drawn[-3])
          draw[,,y,,,] <- previous
        } # end y loop
      }
      if(year_shared && last_cond_year > 0) {
        for(y in 1:n_drawn_years) {
          draw[,,y,,,] <- last_fit # one deviation shared across years continues unchanged
        } # end y loop
      }
      draw[!estimated] <- 0 # a cell the map fixes stays at zero

      # every pair takes its own draw, and every active level reads its block's
      for(j in 1:n_pairs_drawn) {
        move_devs[active$pop, move_pairs[pairs_drawn[j], 1], move_pairs[pairs_drawn[j], 2], active_years, active$season, active$age, active$sex, sim] <-
          draw[j, take$pop, take_year, take$season, take$age, take$sex, drop = FALSE]
      } # end j loop
    } # end sim loop

  } # end b loop

  sim_env$move_devs <- move_devs
  derive_sim_movement(sim_env)
  return(invisible(NULL))

} # end function
