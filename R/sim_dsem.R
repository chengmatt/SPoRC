# Operating model
#
# Draws dsem series (covariates and linked deviations) for each replicate in Setup_sim_env

#' Set up dsem series in the operating model
#'
#' Sets up dynamic structural equation model (dsem) series in a simulation list, either from
#' a fit or from scratch. From a fit, users supply \code{data} and \code{pars}, and the
#' operating model draws from the fitted arrows at their estimates, either for every year or
#' with the fitted years kept at their estimates (\code{condition_on_fit = TRUE}). From
#' scratch, users supply \code{dsem_arrows} and \code{dsem_values}, and the operating model
#' draws from those arrows at those values, which is how a self-test sets its truth.
#'
#' @details
#' Each linked series is written into the array the operating model reads:
#' \itemize{
#'   \item Recruitment into \code{ln_RecDevs}. Linking recruitment also replaces
#'     \code{ln_sigmaR} with the series' marginal sd under the arrows, so the initial age
#'     deviations are drawn at the same sd the fit assumes. A moderated variance arrow on
#'     recruitment leaves \code{ln_sigmaR} as given
#'   \item Catchability into \code{ln_fish_q_devs} or \code{ln_srv_q_devs}, which scale the
#'     block mean catchability in \code{\link{draw_sim_q_devs}}
#'   \item Numbers at age into \code{naa_eta_all}, as the log state minus its deterministic
#'     prediction
#'   \item Growth and movement into arrays built here (fitted years at their estimates and
#'     later years at zero), after which the fit's \code{Get_Growth} or
#'     \code{Get_Movement} is rerun for each replicate. Cohort growth
#'     (\code{growth_tv_type = 1}) is advanced one year at a time in
#'     \code{\link{run_annual_cycle}}
#' }
#' From scratch, only recruitment, numbers at age and catchability can be linked. A numbers
#' at age series needs \code{\link{Setup_Sim_NAA_state}} called first, and a catchability
#' series needs its fleet set to \code{"dsem"} in \code{\link{Setup_Sim_q_devs}}.
#'
#' @param sim_list Simulation list from the \code{Setup_Sim_*} functions or
#'   \code{\link{condition_closed_loop_simulations}}.
#' @param data Data list from the fitted model, set up with \code{\link{Setup_Mod_DSEM}}
#'   (default = \code{NULL}, from scratch).
#' @param pars Parameter list at the fitted values, from \code{\link{get_optim_param_list}}
#'   or \code{obj$env$parList()} (default = \code{NULL}, from scratch).
#' @param rep Report list from the fitted model (default = \code{NULL}). Required for a
#'   numbers at age series, whose innovations are taken from \code{NAA_pred}, and for a
#'   growth series under selectivity at length.
#' @param dsem_cov_use Indicator for the years each covariate is observed in the simulation
#'   \code{[n_yrs x n_covariates]} (default = \code{NULL}). By default, fitted years follow
#'   the fitted pattern and later years are all observed, or every year is observed from
#'   scratch.
#' @param condition_on_fit Whether fitted years are kept at their estimates and only later
#'   years are drawn (\code{TRUE}), or every year is drawn (\code{FALSE})
#'   (default = \code{FALSE}).
#' @param dsem_arrows From scratch, the arrow lines naming covariates and deviation series,
#'   one per element or one per line of a string (default = \code{NULL}).
#' @param dsem_values From scratch, a named vector with the value of every arrow parameter,
#'   sds on the natural scale, e.g., \code{c(b_env = 0.5, rho_env = 0.6, sd_env = 1,
#'   sd_rec = 0.8)} (default = \code{NULL}).
#' @param pars_by_sim List of parameter lists, one per replicate, so the fitted years use
#'   each replicate's own draw (default = \code{NULL}, \code{pars} for all).
#' @param rep_by_sim List of report lists, one per replicate, used with \code{pars_by_sim}
#'   (default = \code{NULL}, \code{rep} for all).
#' @param dsem_processes From scratch, the processes the arrows can name, in any combination
#'   (default = \code{"rec"}). Options:
#'   \itemize{
#'     \item \code{"rec"}: Recruitment deviations
#'     \item \code{"NAA"}: Numbers at age
#'     \item \code{"fish_q"}: Fishery catchability
#'     \item \code{"srv_q"}: Survey catchability
#'   }
#' @param dsem_cov_mu From scratch, a named vector of covariate means, one per covariate
#'   (default = \code{NULL}, zero).
#' @param dsem_cov_obs_sd From scratch, a named vector of each covariate's observation error
#'   on its family's scale, which is the sd for \code{"normal"}, the CV for \code{"gamma"}, the
#'   log-scale sd for \code{"lognormal"} and the dispersion for \code{"tweedie"}
#'   (default = \code{NULL}, \code{NA}, observed without error).
#' @param dsem_cov_family From scratch, a named vector of the family each covariate's
#'   observations are drawn from, as \code{dsem_family} in \code{\link{Setup_Mod_DSEM}}
#'   (default = \code{NULL}, \code{"normal"} where \code{dsem_cov_obs_sd} is given and
#'   \code{"fixed"} otherwise). Options:
#'   \itemize{
#'     \item \code{"fixed"}: Observed without error
#'     \item \code{"normal"}: Normal
#'     \item \code{"bernoulli"}: 0/1 observations
#'     \item \code{"poisson"}: Counts
#'     \item \code{"gamma"}: Positive values
#'     \item \code{"lognormal"}: Positive values
#'     \item \code{"tweedie"}: Non-negative values with zeros
#'     \item \code{"gaussian_fixed_sd"}: Normal, with one known sd from
#'       \code{dsem_cov_obs_sd} for every year
#'   }
#'   Under a link other than the identity, \code{dsem_cov_mu} and the arrows are on the
#'   link scale.
#' @param dsem_cov_tweedie_p From scratch, a named vector of tweedie powers between 1 and 2
#'   (default = \code{NULL}, \code{1.5}).
#' @param dsem_cov_link From scratch, a named vector of links, \code{"identity"},
#'   \code{"log"}, \code{"logit"} or \code{"cloglog"}, as \code{dsem_link} in
#'   \code{\link{Setup_Mod_DSEM}} (default = \code{NULL}, each family's own).
#' @param mod_var_logscale From scratch, whether a moderated sd is the exponential of its
#'   series, passed to \code{\link{read_dsem_arrows}} (default = \code{FALSE}).
#' @param dsem_variance From scratch, what an sd line means, passed to
#'   \code{\link{read_dsem_arrows}} as \code{variance} (default = \code{"conditional"}).
#'   Options:
#'   \itemize{
#'     \item \code{"conditional"}: The innovation sd
#'     \item \code{"diagonal"}, \code{"marginal"}: The series' marginal sd
#'   }
#'   From a fit, the data list's setting is used.
#'
#' @return Updated \code{sim_list} with the dsem arrows, values and observation pattern,
#'   and the deviation arrays and growth or movement arguments the operating model needs.
#'
#' @references Thorson, J. T., Andrews, A. G., Essington, T. E., and Large, S. I. 2024.
#'   Dynamic structural equation models synthesize ecosystem dynamics constrained by
#'   ecological mechanisms. Methods in Ecology and Evolution, 15: 744-755.
#'   \doi{10.1111/2041-210X.14289}
#'
#'   Thorson, J. T. dsem: Dynamic structural equation models. R package.
#'   \url{https://james-thorson-noaa.github.io/dsem/}
#'
#' @seealso \code{\link{Setup_Mod_DSEM}}
#'
#' @export
Setup_Sim_DSEM <- function(sim_list,
                           data = NULL,
                           pars = NULL,
                           rep = NULL,
                           dsem_cov_use = NULL,
                           condition_on_fit = FALSE,
                           dsem_arrows = NULL,
                           dsem_values = NULL,
                           pars_by_sim = NULL,
                           rep_by_sim = NULL,
                           dsem_processes = "rec",
                           dsem_cov_mu = NULL,
                           dsem_cov_obs_sd = NULL,
                           dsem_cov_family = NULL,
                           dsem_cov_tweedie_p = NULL,
                           dsem_cov_link = NULL,
                           mod_var_logscale = FALSE,
                           dsem_variance = "conditional") {

  # From Scratch ------------------------------------------------------------

  # if no fit is provided, build data and parameter lists from the arrows and values
  if(is.null(data)) {

    if(is.null(dsem_arrows) || is.null(dsem_values)) {
      stop("Give data and pars from a fit, or dsem_arrows and dsem_values to write the dsem from scratch.")
    }

    if(condition_on_fit) stop("There is no fit to condition on when the dsem is written from scratch.")

    scratch <- scratch_dsem_fit(sim_list = sim_list,
                                dsem_arrows = dsem_arrows,
                                dsem_values = dsem_values,
                                dsem_processes = dsem_processes,
                                dsem_cov_mu = dsem_cov_mu,
                                dsem_cov_obs_sd = dsem_cov_obs_sd,
                                mod_var_logscale = mod_var_logscale,
                                dsem_variance = dsem_variance,
                                dsem_cov_family = dsem_cov_family,
                                dsem_cov_tweedie_p = dsem_cov_tweedie_p,
                                dsem_cov_link = dsem_cov_link)

    data <- scratch$data
    pars <- scratch$pars

  } # end if written from scratch

  # Options -----------------------------------------------------------------

  n_fit_yrs <- length(data$years) # years the fit covers
  n_sim_yrs <- sim_list$n_yrs # years the operating model runs
  n_cov <- length(data$dsem_cov_var_idx)

  process_table <- dsem_process_table()
  table_par <- rep("", length(process_table)) # parameter name of each process
  for(i in seq_along(process_table)) {
    table_par[i] <- process_table[[i]]$par
  } # end i loop
  link_entry <- process_table[match(data$dsem_link_par, table_par)] # process for each linked series

  growth_linked <- any(data$dsem_link_par %in% c("ln_growth_devs", "ln_growth_semipar_devs"))
  move_linked <- any(data$dsem_link_par == "move_devs")
  naa_linked <- any(data$dsem_link_par == "ln_NAA")
  sel_at_length <- c(fish = isTRUE(data$fish_selex_type == 1), # isTRUE since older data lists don't have this
                     ret = isTRUE(data$ret_selex_type == 1),
                     srv = isTRUE(data$srv_selex_type == 1))

  # Input Validation --------------------------------------------------------

  if(is.null(data$dsem_model)) {
    stop("obj was not set up with Setup_Mod_DSEM, so there is no dsem to simulate from.")
  }

  if(sim_list$n_pop != data$n_pop || sim_list$n_regions != data$n_regions) {
    stop("sim_list and obj have different populations or regions.")
  }

  if(condition_on_fit && n_sim_yrs < n_fit_yrs) {
    stop("Conditioning on the fit needs the operating model to run at least the fitted years.")
  }

  if(!is.null(dsem_cov_use) && !identical(dim(dsem_cov_use), c(as.integer(n_sim_yrs), as.integer(n_cov)))) {
    stop("dsem_cov_use should be [", n_sim_yrs, ", ", n_cov,
         "], one row per simulated year and one column per covariate.")
  }

  if(naa_linked && !isTRUE(sim_list$NAA_re > 0)) {
    stop("The dsem links the numbers at age state, but the operating model runs it deterministic ",
         "(NAA_re is off). Condition the simulation with the state on so the drawn cells have ",
         "somewhere to go.")
  }

  if(naa_linked && is.null(rep$NAA_pred) && !isTRUE(data$dsem_from_scratch)) {
    stop("The dsem links the numbers at age state, so Setup_Sim_DSEM needs rep, the fit's report, ",
         "to measure the fitted state against its prediction (ln_NAA - log(NAA_pred)).")
  }

  if(growth_linked && any(sel_at_length) && is.null(rep)) {
    stop("The dsem links a growth series and the fit has selectivity at length, so Setup_Sim_DSEM ",
         "needs rep, the fit's report, for the selectivity at length the rebuilt keys are read through.")
  }

  # Defaults for Unsupplied Inputs ------------------------------------------

  if(is.null(dsem_cov_use)) {

    dsem_cov_use <- matrix(1, n_sim_yrs, n_cov) # start with all years observed
    fit_rows <- 1:min(n_fit_yrs, n_sim_yrs)

    # use observed years from the fit
    if(!isTRUE(data$dsem_from_scratch)) {
      dsem_cov_use[fit_rows,] <- as.numeric(!is.na(data$dsem_cov_obs[fit_rows,,drop = FALSE]))
    }

  } # end if no pattern was given

  # Populate Sim List ------------------------------------------------

  sim_list$dsem_model <- data$dsem_model
  sim_list$dsem_beta <- pars$dsem_beta
  sim_list$ln_dsem_sd <- pars$ln_dsem_sd
  sim_list$dsem_mu <- pars$dsem_mu
  sim_list$ln_dsem_obs_sd <- pars$ln_dsem_obs_sd
  sim_list$logit_dsem_tweedie_p <- pars$logit_dsem_tweedie_p # NULL in older fits

  # sigmaR comes from the arrows if rec is a dsem (used for initial age devs)
  if("rec" %in% data$dsem_declared && !is.null(sim_list$ln_sigmaR)) {

    arrow_value <- as.numeric(get_dsem_arrow_values(pars$dsem_beta, pars$ln_dsem_sd, data$dsem_model))

    for(s in which(data$dsem_link_par == "ln_RecDevs")) {
      if(!isTRUE(data$dsem_link_sd_arrow[s] > 0)) next # keep original sigmaR if sd is moderated
      pop <- data$dsem_link_idx[[s]][1]
      region <- data$dsem_link_idx[[s]][2]
      sim_list$ln_sigmaR[,pop,region] <- log(arrow_value[data$dsem_link_sd_arrow[s]])
    } # end s loop

  } # end if recruitment is declared

  sim_list$dsem_cov_family <- data$dsem_cov_family
  if(is.null(data$dsem_cov_link)) {
    sim_list$dsem_cov_link <- dsem_default_link(data$dsem_cov_family)
  } else {
    sim_list$dsem_cov_link <- data$dsem_cov_link
  }
  sim_list$dsem_cov_var_idx <- data$dsem_cov_var_idx

  # get known sds for gaussian_fixed_sd (use last value for years past the fit)
  sim_list$dsem_cov_fixed_sd <- matrix(NA, n_sim_yrs, n_cov)

  if(!is.null(data$dsem_cov_fixed_sd)) {
    for(k in seq_len(n_cov)) {

      given <- data$dsem_cov_fixed_sd[,k] # sds from the fit
      if(all(is.na(given))) next # no fixed sds

      fit_rows <- 1:min(nrow(data$dsem_cov_fixed_sd), n_sim_yrs)
      sim_list$dsem_cov_fixed_sd[fit_rows,k] <- given[fit_rows]
      sim_list$dsem_cov_fixed_sd[is.na(sim_list$dsem_cov_fixed_sd[,k]),k] <- given[max(which(!is.na(given)))]

    } # end k loop
  } # end if the fit has fixed sds

  # get indexing for linked series
  for(field_name in c("dsem_link_par", "dsem_link_col", "dsem_link_row", "dsem_link_cell", "dsem_link_idx", "dsem_link_yr_dim")) {
    sim_list[[field_name]] <- data[[field_name]]
  } # end field_name loop

  dsem_link_sim_par <- rep("", length(link_entry)) # operating model array for each series
  for(s in seq_along(link_entry)) {
    dsem_link_sim_par[s] <- link_entry[[s]]$sim_par
  } # end s loop
  sim_list$dsem_link_sim_par <- dsem_link_sim_par
  sim_list$dsem_cov_use <- dsem_cov_use
  sim_list$dsem_n_cond_yrs <- if(condition_on_fit) n_fit_yrs else 0 # number of years conditioned on the fit

  # What a Conditioned Draw Is Given ----------------------------------------

  # figure out which cells are known (observed covariates and years before a series starts)
  x_known <- matrix(FALSE, n_sim_yrs, length(data$dsem_model$variables))
  for(k in seq_len(n_cov)) {
    x_known[dsem_cov_use[,k] == 1, data$dsem_cov_var_idx[k]] <- TRUE
  } # end k loop
  for(s in seq_along(data$dsem_link_par)) {
    x_known[seq_len(min(data$dsem_link_row[[s]]) - 1), data$dsem_link_col[s]] <- TRUE
  } # end s loop
  sim_list$dsem_x_known <- x_known

  # get first grid row of each series (year 2 for NAA), same as the estimation model
  start_row <- rep(1, length(data$dsem_model$variables))
  for(s in seq_along(data$dsem_link_par)) {
    start_row[data$dsem_link_col[s]] <- min(data$dsem_link_row[[s]])
  } # end s loop
  sim_list$dsem_start_row <- start_row

  # figure out whether to bias correct (no bias ramp with dsem)
  bc_pe_fit <- if(is.null(sim_list$bias_correct_pe)) 1 else sim_list$bias_correct_pe
  rec_linked <- any(data$dsem_link_par == "ln_RecDevs")
  rec_devs_model <- if(is.null(data$RecDevs_model)) 1 else data$RecDevs_model # iid if there is no fit

  sim_list$rec_corr_on <- dsem_rec_correction_on(rec_linked, rec_devs_model, bc_pe_fit)
  sim_list$rec_margvar_on <- dsem_rec_margvar_on(rec_linked, rec_devs_model) # for initial age devs

  # initial age devs use the marginal variance of recruitment, same as the estimation model
  if(isTRUE(sim_list$rec_margvar_on) && "rec" %in% data$dsem_declared && !is.null(sim_list$ln_sigmaR)) {

    init_mu_grid <- matrix(0, n_sim_yrs, length(data$dsem_model$variables)) # mean of each series
    for(k in seq_len(n_cov)) {
      init_mu_grid[,data$dsem_cov_var_idx[k]] <- pars$dsem_mu[data$dsem_cov_var_idx[k]]
    } # end k loop

    init_margvar <- get_dsem_margvar(dsem_beta = pars$dsem_beta, # path coefficients
                                     ln_dsem_sd = pars$ln_dsem_sd, # log sds
                                     x_grid = init_mu_grid, # series at their means
                                     dsem_model = data$dsem_model, # arrows
                                     dsem_cells = get_dsem_cells(data$dsem_model, n_sim_yrs, start_row), # arrow indexing
                                     known_cell = as.vector(x_known)) # known cells

    for(s in which(data$dsem_link_par == "ln_RecDevs")) {
      if(!is.null(data$dsem_link_settles) && data$dsem_link_settles[s] == 0) next # use ln_sigmaR if no stationary variance
      pop <- data$dsem_link_idx[[s]][1]
      region <- data$dsem_link_idx[[s]][2]
      last_fit_row <- max(data$dsem_link_row[[s]][data$dsem_link_row[[s]] <= n_fit_yrs])
      sim_list$ln_sigmaR[,pop,region] <- log(sqrt(as.numeric(init_margvar[last_fit_row,data$dsem_link_col[s]])))
    } # end s loop

  } # end if recruitment is linked

  # function to get fitted values for each series
  one_x_fit <- function(par_fit, rep_fit) {

    x_fit <- matrix(0, n_fit_yrs, length(data$dsem_model$variables))
    for(k in seq_len(n_cov)) {
      x_fit[,data$dsem_cov_var_idx[k]] <- par_fit$dsem_x[1:n_fit_yrs,data$dsem_cov_var_idx[k]]
    } # end k loop

    for(s in seq_along(data$dsem_link_par)) {

      fit_rows <- data$dsem_link_row[[s]][data$dsem_link_row[[s]] <= n_fit_yrs]
      cells <- data$dsem_link_cell[[s]][seq_along(fit_rows)]
      value <- par_fit[[data$dsem_link_par[s]]][cells]

      # NAA deviations are the state minus its prediction
      if(data$dsem_link_par[s] == "ln_NAA" && !is.null(rep_fit$NAA_pred)) value <- value - log(rep_fit$NAA_pred[cells])

      x_fit[fit_rows,data$dsem_link_col[s]] <- value

    } # end s loop

    return(x_fit)

  } # end one_x_fit

  # get fitted values (by replicate if pars_by_sim is provided)
  if(is.null(pars_by_sim)) {
    sim_list$dsem_x_fit <- one_x_fit(pars, rep)
  } else {
    dsem_x_fit <- array(0, dim = c(n_fit_yrs, length(data$dsem_model$variables), length(pars_by_sim)))
    for(i in seq_along(pars_by_sim)) {
      tmp_rep <- if(is.null(rep_by_sim)) rep else rep_by_sim[[i]]
      dsem_x_fit[,,i] <- one_x_fit(pars_by_sim[[i]], tmp_rep)
    } # end i loop
    sim_list$dsem_x_fit <- dsem_x_fit
  } # end if one grid per replicate

  # Deviation Arrays the Operating Model Lacks ------------------------------

  # add growth and movement devs to sim_list if linked (years past the fit start at zero)
  build_pars <- c(if(growth_linked) c("ln_growth_devs", "ln_growth_semipar_devs"), if(move_linked) "move_devs")

  for(par_name in build_pars) {

    if(!is.null(sim_list[[par_name]]) || is.null(pars[[par_name]])) next # skip if already there or not in the fit
    dev_array <- pars[[par_name]]
    yr_dim <- which(process_table[[match(par_name, table_par)]]$dim_names == "Yr")
    n_fit_dev_yrs <- dim(dev_array)[yr_dim]

    # remove extra years
    if(n_fit_dev_yrs > n_sim_yrs) dev_array <- truncate_years(dev_array, n_sim_yrs, yr_dim)

    if(n_fit_dev_yrs < n_sim_yrs) dev_array <- extend_years(dev_array, n_sim_yrs - n_fit_dev_yrs, yr_dim, "zeros")
    sim_list[[par_name]] <- array(dev_array, dim = c(dim(dev_array), sim_list$n_sims)) # replicate dim last

  } # end par_name loop

  # get arguments for growth
  if(growth_linked) sim_list$dsem_growth_args <- match_model_args(Get_Growth, data, pars, n_yrs = n_sim_yrs)

  # get selectivity at length for growth calculations
  if(growth_linked) sim_list$growth_length_sel <- sim_growth_length_sel(data, rep, n_sim_yrs)

  # get arguments for movement (covariates stop at the last year of data, same as projections)
  if(move_linked) {
    sim_list$dsem_move_args <- match_model_args(Get_Movement, data, pars,
                                               n_yrs = min(n_fit_yrs, n_sim_yrs),
                                               n_proj_yrs_devs = max(0, n_sim_yrs - n_fit_yrs),
                                               n_ages = length(data$ages),
                                               expm_nsub = if(is.null(data$move_expm_nsub)) 0 else data$move_expm_nsub)
  }

  # whether or not q dsem can be drawn ... (since can have 0 sd in q series)
  check_q_dsem_drawable(sim_list)

  return(sim_list)

} # end function

#' Data and parameter lists for a dsem written from scratch
#'
#' Stands in for a fit when the operating model sets its own dsem. The arrows are read
#' against the operating model's arrays, with every cell estimated, and the values given
#' become the parameters. Only recruitment, numbers at age and catchability can be named.
#'
#' @param sim_list Simulation list with the dimensions and arrays.
#' @param dsem_arrows,dsem_values,dsem_processes,dsem_cov_mu,dsem_cov_obs_sd,mod_var_logscale,dsem_variance,dsem_cov_family,dsem_cov_tweedie_p,dsem_cov_link
#'   As in \code{\link{Setup_Sim_DSEM}}.
#'
#' @return List with \code{data} and \code{pars} holding the dsem fields
#'   \code{\link{Setup_Sim_DSEM}} reads from a fit.
#'
#' @keywords internal
scratch_dsem_fit <- function(sim_list,
                             dsem_arrows,
                             dsem_values,
                             dsem_processes,
                             dsem_cov_mu,
                             dsem_cov_obs_sd,
                             mod_var_logscale,
                             dsem_variance = "conditional",
                             dsem_cov_family = NULL,
                             dsem_cov_tweedie_p = NULL,
                             dsem_cov_link = NULL) {

  # The Operating Model's Arrays, Read as a Fit's ---------------------------

  # growth and movement need a fit, since these aren't in the operating model by default
  if(!all(dsem_processes %in% c("rec", "NAA", "fish_q", "srv_q"))) {
    stop("From scratch the arrows can name recruitment, the numbers at age and catchability only; ",
         "growth and movement need a fit's data and pars.")
  }

  n_yrs <- sim_list$n_yrs

  # set up like an input_list for get_dsem_link (no replicate dim)
  fit_input <- list(data = list(n_pop = sim_list$n_pop,
                                n_regions = sim_list$n_regions,
                                years = seq_len(n_yrs),
                                n_proj_yrs_devs = 0),
                    par = list(),
                    map = list()) # no map, so all estimated

  fit_input$par$ln_RecDevs <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, n_yrs))

  for(prefix in c("fish", "srv")) {

    if(!paste0(prefix, "_q") %in% dsem_processes) next

    # check that catchability deviations are set up
    if(is.null(sim_list[[paste0(prefix, "_q_model")]])) {
      stop("The arrows name ", prefix, " catchability, but the operating model holds no ", prefix,
           "_q_model, so the drawn series would sit in an array nothing reads. Call Setup_Sim_q_devs ",
           "with ", prefix, "_q_model = 'dsem' first.")
    }

    fit_input$par[[paste0("ln_", prefix, "_q_devs")]] <- array(0, dim = c(sim_list$n_regions, n_yrs,
                                                                         sim_list[[paste0("n_", prefix, "_fleets")]]))

  } # end prefix loop

  if("NAA" %in% dsem_processes) {

    if(!isTRUE(sim_list$NAA_re > 0)) {
      stop("The arrows name the numbers at age state, but the operating model runs it deterministic. ",
           "Call Setup_Sim_NAA_state first.")
    }

    fit_input$par$ln_NAA <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, n_yrs,
                                             sim_list$n_seas, sim_list$n_ages, sim_list$n_sexes))
    fit_input$data$naa_re_yrs <- sim_list$naa_re_yrs # years, seasons, and ages of the state
    fit_input$data$naa_re_seas <- sim_list$naa_re_seas
    fit_input$data$naa_re_ages <- sim_list$naa_re_ages

  } # end if the state is named

  dsem_arrows <- paste(dsem_arrows, collapse = "\n") # collapse into one string
  arrow_text <- paste(sub("#.*$", "", strsplit(dsem_arrows, "\n")[[1]]), collapse = " ") # remove comments
  link <- get_dsem_link(fit_input, dsem_processes, arrow_text, n_yrs)

  if(length(link$name) == 0) {
    stop("No deviation series appears in dsem_arrows. The series available are: ",
         paste(utils::head(link$offered, 20), collapse = ", "), ".")
  }

  # Covariates the Arrows Name ----------------------------------------------

  # figure out which names in the arrows are covariates
  tokens <- unique(unlist(regmatches(arrow_text, gregexpr("[A-Za-z][A-Za-z0-9_.]*", arrow_text))))
  if(is.null(dsem_cov_mu)) {
    cov_names <- setdiff(tokens, c(link$offered, "NA", names(dsem_values)))
  } else {
    cov_names <- names(dsem_cov_mu)
  }

  if(is.null(dsem_cov_mu)) dsem_cov_mu <- stats::setNames(rep(0, length(cov_names)), cov_names)
  if(is.null(dsem_cov_obs_sd)) dsem_cov_obs_sd <- stats::setNames(rep(NA, length(cov_names)), cov_names)

  if(!all(cov_names %in% names(dsem_cov_obs_sd))) {
    stop("dsem_cov_obs_sd needs one entry per covariate: ", paste(cov_names, collapse = ", "))
  }

  variables <- c(cov_names, link$name) # covariates first, then linked series
  dsem_model <- read_dsem_arrows(dsem_arrows, variables, mod_var_logscale = mod_var_logscale, variance = dsem_variance)

  # Values for Every Arrow --------------------------------------------------

  par_names <- c(dsem_model$beta_names, dsem_model$ln_sd_names)

  if(!all(par_names %in% names(dsem_values))) {
    stop("dsem_values needs every arrow parameter: ", paste(setdiff(par_names, names(dsem_values)), collapse = ", "))
  }

  if(any(dsem_values[dsem_model$ln_sd_names] <= 0)) {
    stop("An sd in dsem_values must be positive; sds are given on the natural scale.")
  }

  # get family of each covariate (normal if an sd is provided, fixed if not)
  if(is.null(dsem_cov_family)) {
    dsem_cov_family <- stats::setNames(ifelse(is.na(dsem_cov_obs_sd[cov_names]), "fixed", "normal"), cov_names)
  }

  family_code <- unname(dsem_family_codes[dsem_cov_family[cov_names]])

  if(any(is.na(family_code))) {
    stop("dsem_cov_family should name every covariate with one of '",
         paste(names(dsem_family_codes), collapse = "', '"), "'.")
  }

  needs_sd <- family_code %in% c(1, 4, 5, 6, 7) & is.na(dsem_cov_obs_sd[cov_names]) # all families except fixed, bernoulli, and poisson

  if(any(needs_sd)) {
    stop("dsem_cov_obs_sd is needed for a normal (sd), gamma (CV), gaussian_fixed_sd (sd), ",
         "lognormal (sd of the log) or tweedie (dispersion) covariate: ",
         paste(cov_names[needs_sd], collapse = ", "))
  }

  if(is.null(dsem_cov_link)) {
    link_code <- dsem_default_link(family_code)
  } else {
    link_code <- unname(dsem_link_codes[dsem_cov_link[cov_names]])
  }

  if(any(is.na(link_code))) {
    stop("dsem_cov_link should name every covariate with one of '",
         paste(names(dsem_link_codes), collapse = "', '"), "'.")
  }

  if(is.null(dsem_cov_tweedie_p)) dsem_cov_tweedie_p <- stats::setNames(rep(1.5, length(cov_names)), cov_names)
  tweedie_p <- ifelse(is.na(dsem_cov_tweedie_p[cov_names]), 1.5, dsem_cov_tweedie_p[cov_names])

  if(any(family_code == 7 & (tweedie_p <= 1 | tweedie_p >= 2))) {
    stop("dsem_cov_tweedie_p needs a power strictly between 1 and 2 for every tweedie covariate.")
  }

  # Populate the Data List --------------------------------------------------

  link_col <- match(link$name, variables) # grid column of each linked series

  # get known sds for gaussian_fixed_sd
  cov_fixed_sd <- matrix(NA, n_yrs, length(cov_names))
  for(k in seq_along(cov_names)) {
    if(family_code[k] == 5) cov_fixed_sd[,k] <- dsem_cov_obs_sd[cov_names[k]]
  } # end k loop

  data <- list(years = seq_len(n_yrs),
               n_pop = sim_list$n_pop,
               n_regions = sim_list$n_regions,
               dsem_from_scratch = TRUE, # no fit
               dsem_model = dsem_model,
               dsem_n_grid_yrs = n_yrs,
               dsem_var_names = variables,
               dsem_cov_obs = matrix(NA, n_yrs, length(cov_names), dimnames = list(NULL, cov_names)),
               dsem_cov_var_idx = match(cov_names, variables),
               dsem_cov_family = family_code,
               dsem_cov_link = link_code,
               dsem_cov_fixed_sd = cov_fixed_sd,
               dsem_link_par = link$par,
               dsem_link_col = link_col,
               dsem_link_row = link$grid_row,
               dsem_link_cell = link$cell,
               dsem_link_idx = link$idx,
               dsem_link_yr_dim = link$yr_dim,
               dsem_link_sd_arrow = get_dsem_link_sd_arrow(dsem_model, link_col),
               dsem_link_settles = get_dsem_link_settles(dsem_model, link_col, get_dsem_link_sd_arrow(dsem_model, link_col)),
               dsem_declared = unique(link$label))

  # Populate the Parameter List ---------------------------------------------

  mu <- rep(0, length(variables)) # deviations have a mean of zero
  mu[match(cov_names, variables)] <- dsem_cov_mu[cov_names]

  pars <- list(dsem_beta = unname(dsem_values[dsem_model$beta_names]),
               ln_dsem_sd = unname(log(dsem_values[dsem_model$ln_sd_names])), # log since given on natural scale
               dsem_mu = mu,
               dsem_x = matrix(rep(mu, each = n_yrs), n_yrs, length(variables)), # set at means
               ln_dsem_obs_sd = unname(ifelse(is.na(dsem_cov_obs_sd[cov_names]), 0, log(dsem_cov_obs_sd[cov_names]))),
               logit_dsem_tweedie_p = unname(stats::qlogis(tweedie_p - 1)))

  pars$ln_RecDevs <- fit_input$par$ln_RecDevs
  if(!is.null(fit_input$par$ln_NAA)) pars$ln_NAA <- fit_input$par$ln_NAA
  for(par_name in q_dev_par_names()) {
    if(!is.null(fit_input$par[[par_name]])) pars[[par_name]] <- fit_input$par[[par_name]]
  } # end par_name loop

  return(list(data = data, pars = pars))

} # end function

#' Draw the dsem grid year by year
#'
#' Used under a moderated arrow, where there is no single covariance to draw from. Each year
#' is drawn in the order of \code{series_order}, each cell from the cells pointing into it
#' plus an innovation. Known years are kept as they are.
#'
#' @param dsem_model Output of \code{\link{read_dsem_arrows}}.
#' @param arrow_value Arrow values, from \code{\link{get_dsem_arrow_values}}.
#' @param mu_grid Series means \code{[n_yrs x n_series]}.
#' @param n_sims Number of replicates.
#' @param n_cond Number of leading years kept at \code{x_known} (default = \code{0}).
#' @param x_known Values for the known years \code{[n_yrs x n_series]}
#'   (default = \code{NULL}).
#' @param start_row First year of each series, which sits at its mean before then
#'   (default = \code{NULL}, the first year for every series).
#'
#' @return Array \code{[n_yrs x n_series x n_sims]}.
#'
#' @keywords internal
draw_dsem_recursive <- function(dsem_model,
                                arrow_value,
                                mu_grid,
                                n_sims,
                                n_cond = 0,
                                x_known = NULL,
                                start_row = NULL) {

  arrows <- dsem_model$arrows
  n_yrs <- nrow(mu_grid)
  n_vars <- length(dsem_model$variables)
  if(is.null(start_row)) start_row <- rep(1, n_vars) # all series start in the first year

  if(is.null(dsem_model$series_order)) stop("Same-year paths form a loop, so there is no order to draw the series in.")
  if(any(arrows$lag < 0)) stop("An arrow reads a later year, so the grid cannot be drawn forward in time. Draw from the precision instead.")

  x <- array(0, dim = c(n_yrs, n_vars, n_sims))
  if(n_cond > 0) {
    for(sim in 1:n_sims) {
      x[1:n_cond,,sim] <- x_known[1:n_cond,]
    } # end sim loop
  }

  for(yr in seq_len(n_yrs)) {

    if(yr <= n_cond) next # conditioned years

    for(j in dsem_model$series_order) {

      value <- rep(mu_grid[yr,j], n_sims)

      # stays at the mean before a series starts
      if(yr < start_row[j]) {
        x[yr,j,] <- value
        next
      }

      # add in paths (coefficient * deviation from the mean for the series it comes from)
      for(i in which(arrows$type == "path" & arrows$to_idx == j)) {
        if(yr - arrows$lag[i] < 1) next # no earlier years
        coef <- if(arrows$mod_idx[i] > 0) x[yr,arrows$mod_idx[i],] else arrow_value[i] # get coefficient (from the grid if moderated)
        value <- value + coef * (x[yr - arrows$lag[i],arrows$from_idx[i],] - mu_grid[yr - arrows$lag[i],arrows$from_idx[i]])
      } # end i loop

      i_sd <- which(arrows$type == "sd" & arrows$to_idx == j) # sd arrow

      # get sd (from the grid if moderated)
      if(arrows$mod_idx[i_sd] > 0) {
        sd_yr <- x[yr,arrows$mod_idx[i_sd],]
        if(isTRUE(dsem_model$mod_var_logscale)) sd_yr <- exp(sd_yr)
      } else {
        sd_yr <- arrow_value[i_sd]
      }

      x[yr,j,] <- value + stats::rnorm(n_sims, 0, abs(sd_yr))

    } # end j loop
  } # end yr loop

  return(x)

} # end function

#' Draw dsem series for every replicate
#'
#' Draws the year by series grid for all replicates up front, which gives the same draws
#' across management procedures since the series do not depend on the harvest. When
#' \code{bias_correct_pe} is on, a linked recruitment cell is drawn about minus half its
#' variance given the known cells (\code{\link{get_dsem_margvar}}). Fills
#' \code{dsem_x_sim} \code{[n_yrs x n_series x n_sims]}, every linked array (with
#' \code{dsem_drawn} marking the cells) and \code{dsem_cov_obs_sim} \code{[n_yrs x
#' n_covariates x n_sims]} (\code{NA} where not observed), then rebuilds growth and
#' movement.
#'
#' @param sim_env Simulation environment from \code{\link{Setup_sim_env}}, built from a list
#'   set up by \code{\link{Setup_Sim_DSEM}}.
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
draw_dsem_sim <- function(sim_env) {

  n_yrs <- sim_env$n_yrs
  n_sims <- sim_env$n_sims
  n_vars <- length(sim_env$dsem_model$variables)
  n_cov <- length(sim_env$dsem_cov_var_idx)
  n_cond <- sim_env$dsem_n_cond_yrs

  # Means Over the Grid -----------------------------------------------------

  # get mean of each series (0 for linked deviations)
  mu_grid <- matrix(0, n_yrs, n_vars)
  for(k in seq_len(n_cov)) {
    mu_grid[,sim_env$dsem_cov_var_idx[k]] <- sim_env$dsem_mu[sim_env$dsem_cov_var_idx[k]]
  } # end k loop

  # extract out indexing stuff
  rec_links <- which(sim_env$dsem_link_par == "ln_RecDevs")
  rec_col <- sim_env$dsem_link_col[rec_links]

  do_rec_corr <- length(rec_col) > 0 && isTRUE(sim_env$rec_corr_on) # whether to bias correct
  mod_arrows <- sim_env$dsem_model$arrows$mod_idx > 0
  has_mod <- any(mod_arrows)

  # can't bias correct if recruitment feeds back into the series moderating it
  if(do_rec_corr && has_mod) {

    arrows <- sim_env$dsem_model$arrows
    series_rec_reaches <- rec_col

    repeat {
      leaving_reached <- arrows$type == "path" & arrows$from_idx %in% series_rec_reaches
      new_reaches <- unique(c(series_rec_reaches, arrows$to_idx[leaving_reached]))
      if(length(new_reaches) == length(series_rec_reaches)) break
      series_rec_reaches <- new_reaches
    } # end repeat

    circular_moderators <- intersect(unique(arrows$mod_idx[mod_arrows]), series_rec_reaches)

    if(length(circular_moderators) > 0) {
      stop("The moderating series ", paste(sim_env$dsem_model$variables[circular_moderators], collapse = ", "),
           " reads recruitment forward, so the variance the bias correction needs depends on the ",
           "deviations the correction shifts. Moderate on a series recruitment does not reach, or ",
           "turn the correction off with bias_correct_pe = 'none'.")
    }

  } # end if a moderated correction has to be checked

  if(do_rec_corr && !has_mod) {

    margvar <- get_dsem_margvar(dsem_beta = sim_env$dsem_beta, # path coefficients
                                ln_dsem_sd = sim_env$ln_dsem_sd, # log sds
                                x_grid = mu_grid, # series at their means
                                dsem_model = sim_env$dsem_model, # arrows
                                dsem_cells = get_dsem_cells(sim_env$dsem_model, n_yrs, sim_env$dsem_start_row), # arrow indexing
                                known_cell = as.vector(sim_env$dsem_x_known)) # known cells

    # subtract for bias correction
    mu_grid[,rec_col] <- mu_grid[,rec_col] - 0.5 * as.matrix(margvar[,rec_col,drop = FALSE])

  } # end if the correction is on

  # Draw Every Replicate ----------------------------------------------------

  # get fitted years to condition on (by replicate for a joint self test)
  dsem_x_fit <- sim_env$dsem_x_fit
  one_grid_per_sim <- length(dim(dsem_x_fit)) == 3

  x_known <- array(0, dim = c(n_yrs, n_vars, n_sims))
  if(n_cond > 0) {
    for(sim in seq_len(n_sims)) {
      x_known[1:n_cond,,sim] <- if(one_grid_per_sim) dsem_x_fit[1:n_cond,,sim] else dsem_x_fit[1:n_cond,]
    } # end sim loop
  } # end if conditioning on the fit

  if(any(sim_env$dsem_model$arrows$mod_idx > 0)) {

    # no single covariance if arrows are moderated, so draw year by year
    arrow_value <- get_dsem_arrow_values(sim_env$dsem_beta, sim_env$ln_dsem_sd, sim_env$dsem_model)

    if(one_grid_per_sim) {
      x_sim <- array(0, dim = c(n_yrs, n_vars, n_sims))
      for(sim in seq_len(n_sims)) {
        x_sim[,,sim] <- draw_dsem_recursive(dsem_model = sim_env$dsem_model, # arrows
                                            arrow_value = arrow_value, # arrow coefficients
                                            mu_grid = mu_grid, # means
                                            n_sims = 1, # number of replicates
                                            n_cond = n_cond, # years conditioned on the fit
                                            x_known = x_known[,,sim], # fitted years
                                            start_row = sim_env$dsem_start_row) # first year of each series
      } # end sim loop
    } else {
      x_sim <- draw_dsem_recursive(dsem_model = sim_env$dsem_model, # arrows
                                   arrow_value = arrow_value, # arrow coefficients
                                   mu_grid = mu_grid, # means
                                   n_sims = n_sims, # number of replicates
                                   n_cond = n_cond, # years conditioned on the fit
                                   x_known = x_known[,,1], # fitted years
                                   start_row = sim_env$dsem_start_row) # first year of each series
    } # end if one grid per replicate

  } else {

    cells <- get_dsem_cells(sim_env$dsem_model, n_yrs, sim_env$dsem_start_row)
    any_project <- length(cells$unobs_idx) > 0
    any_dropped <- length(cells$obs_idx) < cells$n_cells # any cells with no density (sd of zero or before a series starts)

    # get precision (series with an sd of zero aren't in here and are filled in later)
    parts <- get_dsem_matrices(dsem_beta = sim_env$dsem_beta, # path coefficients
                               ln_dsem_sd = sim_env$ln_dsem_sd, # log sds
                               dsem_model = sim_env$dsem_model, # arrows
                               dsem_cells = cells, # arrow indexing
                               x_grid = mu_grid, # series at their means
                               need_Vinv = !any_dropped, # inverse covariance
                               need_V = any_dropped && cells$has_cov) # covariance

    solve_mat <- get_dsem_solve_mat(parts$IminusB, cells)
    Q_oo <- get_dsem_Q_oo(parts$IminusB, parts, solve_mat, cells)

    known <- matrix(FALSE, n_yrs, n_vars)
    if(n_cond > 0) known[1:n_cond,] <- TRUE
    known_cell <- which(as.vector(known)) # stacked by series

    obs <- cells$obs_idx # cells with process error
    known_obs <- match(intersect(known_cell, obs), obs)
    x_sim <- matrix(x_known, n_yrs * n_vars, n_sims)

    # stays at the mean before a series starts
    early_cell <- setdiff(seq_len(cells$n_cells), c(obs, cells$unobs_idx))
    x_sim[early_cell,] <- as.vector(mu_grid)[early_cell]

    # draw all years that are not conditioned on, given the fitted years (if any)
    grid_mean <- as.vector(mu_grid)[obs]

    if(one_grid_per_sim) {
      # each replicate has its own fitted years
      for(sim in seq_len(n_sims)) {
        fitted_years <- as.vector(x_known[,,sim])[obs[known_obs]]
        dsem_cond <- get_dsem_conditional(Q = Q_oo, mu_cell = grid_mean, known_cell = known_obs, x_known = fitted_years)
        x_sim[obs[dsem_cond$unknown_cell],sim] <- draw_dsem_conditional(dsem_cond, 1)
      } # end sim loop

    } else {
      # same fitted years for all replicates
      fitted_years <- as.vector(x_known[,,1])[obs[known_obs]]
      dsem_cond <- get_dsem_conditional(Q = Q_oo, mu_cell = grid_mean, known_cell = known_obs, x_known = fitted_years)
      x_sim[obs[dsem_cond$unknown_cell],] <- draw_dsem_conditional(dsem_cond, n_sims)
    } # end if one grid per replicate

    # fill in series with an sd of zero
    if(any_project) {
      for(sim in seq_len(n_sims)) {
        x_sim[,sim] <- as.vector(set_dsem_solved_cells(x_grid = matrix(x_sim[,sim], n_yrs, n_vars), # drawn series
                                                        mu_grid = mu_grid, # means
                                                        solve_mat = solve_mat, # solves for cells with an sd of zero
                                                        dsem_cells = cells)) # arrow indexing
      } # end sim loop
    } # end if anything solved out

    x_sim <- array(x_sim, dim = c(n_yrs, n_vars, n_sims))
  } # end if any moderated arrow

  # bias correct after the draws if arrows are moderated, since variance differs by replicate
  if(do_rec_corr && has_mod) {

    grid_cells <- get_dsem_cells(sim_env$dsem_model, n_yrs, sim_env$dsem_start_row)
    drawn_yrs <- setdiff(seq_len(n_yrs), seq_len(n_cond)) # years that were drawn

    for(sim in seq_len(n_sims)) {

      margvar_sim <- get_dsem_margvar(dsem_beta = sim_env$dsem_beta, # path coefficients
                                      ln_dsem_sd = sim_env$ln_dsem_sd, # log sds
                                      x_grid = x_sim[,,sim], # drawn series
                                      dsem_model = sim_env$dsem_model, # arrows
                                      dsem_cells = grid_cells, # arrow indexing
                                      known_cell = as.vector(sim_env$dsem_x_known)) # known cells

      for(s in rec_links) {

        link_col <- sim_env$dsem_link_col[s]
        correction <- 0.5 * as.numeric(margvar_sim[,link_col])

        if(length(drawn_yrs) > 0) x_sim[drawn_yrs,link_col,sim] <- x_sim[drawn_yrs,link_col,sim] - correction[drawn_yrs]

      } # end s loop

    } # end sim loop

  } # end if the correction is a replicate's own

  sim_env$dsem_x_sim <- x_sim

  # Write Each Series Into Its Array ----------------------------------------
  # replicate is always the last dim
  for(s in seq_along(sim_env$dsem_link_par)) {

    par_name <- sim_env$dsem_link_sim_par[s]

    if(is.null(sim_env[[par_name]])) {
      stop("The dsem links ", sim_env$dsem_link_par[s], " but the operating model holds no ",
           par_name, " array to write it into.")
    }

    dims <- dim(sim_env[[par_name]])
    fit_dims <- dims[-length(dims)] # remove replicate dim
    stride <- cumprod(c(1, fit_dims[-length(fit_dims)])) # for indexing into the flattened array
    yr_dim <- sim_env$dsem_link_yr_dim[s]
    idx <- sim_env$dsem_link_idx[[s]]

    grid_row <- sim_env$dsem_link_row[[s]]
    grid_row <- c(grid_row, if(max(grid_row) < n_yrs) (max(grid_row) + 1):n_yrs) # add simulated years
    grid_row <- grid_row[grid_row <= fit_dims[yr_dim]]

    for(y in grid_row) {
      idx[yr_dim] <- y
      cell <- 1 + sum((idx - 1) * stride) # cell for this year in the first replicate
      sim_env[[par_name]][cell + (seq_len(n_sims) - 1) * prod(fit_dims)] <- x_sim[y,sim_env$dsem_link_col[s],]
      sim_env$dsem_drawn[[par_name]][cell] <- TRUE
    } # end y loop

  } # end s loop

  # Covariate Observations --------------------------------------------------

  # draw covariate observations
  cov_obs <- array(NA, dim = c(n_yrs, n_cov, n_sims))

  for(k in seq_len(n_cov)) {
    state <- x_sim[,sim_env$dsem_cov_var_idx[k],,drop = FALSE] # [year, 1, sim]
    if(is.null(sim_env$logit_dsem_tweedie_p)) {
      tweedie_p <- 1.5
    } else {
      tweedie_p <- 1 + stats::plogis(sim_env$logit_dsem_tweedie_p[k])
    }
    if(is.null(sim_env$dsem_cov_link)) {
      link <- dsem_default_link(sim_env$dsem_cov_family[k])
    } else {
      link <- sim_env$dsem_cov_link[k]
    }
    fixed_sd <- if(is.null(sim_env$dsem_cov_fixed_sd)) NULL else sim_env$dsem_cov_fixed_sd[,k]
    observed <- draw_dsem_cov_obs(state = state, # drawn series
                                  family = sim_env$dsem_cov_family[k], # covariate family
                                  link = link, # covariate link
                                  obs_sd = exp(sim_env$ln_dsem_obs_sd[k]), # observation sd
                                  tweedie_p = tweedie_p, # tweedie power
                                  fixed_sd = fixed_sd) # known sds
    observed[sim_env$dsem_cov_use[,k] == 0,,] <- NA # not observed
    cov_obs[,k,] <- observed[,1,]

  } # end k loop

  sim_env$dsem_cov_obs_sim <- cov_obs

  # get growth and movement from drawn deviations
  if(!is.null(sim_env$dsem_growth_args)) derive_sim_growth(sim_env)
  if(!is.null(sim_env$dsem_move_args)) derive_sim_movement(sim_env)

  return(invisible(NULL))

} # end function

#' Conditional distribution of unknown cells in a Gaussian Markov random field
#'
#' For \eqn{x \sim N(\mu, Q^{-1})} split into unknown cells \eqn{u} and known cells \eqn{k},
#' \eqn{x_u \mid x_k \sim N(\mu_u - Q_{uu}^{-1} Q_{uk} (x_k - \mu_k), Q_{uu}^{-1})}.
#'
#' @param Q Sparse precision matrix.
#' @param mu_cell Mean of every cell.
#' @param known_cell Indices of the known cells.
#' @param x_known Values of the known cells, in the order of \code{known_cell}.
#'
#' @return List with \code{unknown_cell}, \code{cond_mean} and \code{chol_uu}, the sparse
#'   Cholesky factor of \eqn{Q_{uu}}.
#'
#' @keywords internal
get_dsem_conditional <- function(Q,
                                 mu_cell,
                                 known_cell,
                                 x_known) {

  unknown_cell <- setdiff(seq_len(nrow(Q)), known_cell)
  Q_uu <- Matrix::forceSymmetric(Q[unknown_cell, unknown_cell, drop = FALSE]) # precision of the unknown cells given the known
  chol_uu <- Matrix::Cholesky(Q_uu, LDL = FALSE, perm = TRUE) # P Q_uu t(P) = L t(L)
  cond_mean <- mu_cell[unknown_cell] # unconditional mean if nothing is known

  if(length(known_cell) > 0) {
    Q_uk <- Q[unknown_cell, known_cell, drop = FALSE] # precision between unknown and known cells
    shift <- Matrix::solve(chol_uu, Q_uk %*% (x_known - mu_cell[known_cell]), system = "A") # Q_uu^-1 Q_uk (x_k - mu_k)
    cond_mean <- cond_mean - as.vector(shift)
  } # end if any cell is known

  return(list(unknown_cell = unknown_cell, cond_mean = cond_mean, chol_uu = chol_uu))

} # end function

#' Draw unknown cells from their conditional distribution
#'
#' @param dsem_cond Output of \code{\link{get_dsem_conditional}}.
#' @param n_sims Number of draws.
#'
#' @return Matrix \code{[n_unknown_cells x n_sims]}.
#'
#' @keywords internal
draw_dsem_conditional <- function(dsem_cond,
                                  n_sims) {

  n_unknown <- length(dsem_cond$cond_mean)
  std_devs <- matrix(stats::rnorm(n_unknown * n_sims), n_unknown, n_sims) # independent standard normals
  scaled_devs <- Matrix::solve(dsem_cond$chol_uu, std_devs, system = "Lt") # t(L)^-1 z
  dev <- Matrix::solve(dsem_cond$chol_uu, scaled_devs, system = "Pt") # t(P) t(L)^-1 z, covariance Q_uu^-1

  return(dsem_cond$cond_mean + as.matrix(dev))

} # end function

#' Draw covariate observations from their family and link
#'
#' One draw per cell, with the state through the link as the mean, as
#' \code{\link{get_dsem_obs_nLL}} evaluates it. The \code{"fixed"} family returns the state.
#'
#' @param state Link-scale cells \code{[n_yrs x 1 x n_sims]}.
#' @param family Family code, as in \code{\link{Setup_Mod_DSEM}}.
#' @param link Link code.
#' @param obs_sd Observation error on the family's scale.
#' @param tweedie_p Tweedie power between 1 and 2.
#' @param fixed_sd Known sd for each year under \code{"gaussian_fixed_sd"}
#'   (default = \code{NULL}).
#'
#' @return Array dimensioned as \code{state}.
#'
#' @keywords internal
draw_dsem_cov_obs <- function(state,
                              family,
                              link,
                              obs_sd,
                              tweedie_p,
                              fixed_sd = NULL) {

  n <- length(state)

  # get mean on natural scale
  mu <- switch(as.character(link),
               "1" = exp(state), # log
               "2" = stats::plogis(state), # logit
               "3" = 1 - exp(-exp(state)), # complementary log log
               state)

  drawn <- switch(as.character(family),
                  "0" = state, # fixed
                  "1" = mu + stats::rnorm(n, 0, obs_sd), # normal
                  "2" = stats::rbinom(n, 1, mu), # bernoulli
                  "3" = stats::rpois(n, mu), # poisson
                  "4" = stats::rgamma(n, shape = 1 / obs_sd^2, scale = mu * obs_sd^2), # gamma, obs_sd the CV
                  "5" = mu + stats::rnorm(n, 0, rep(fixed_sd, length.out = n)), # normal with a known sd per year
                  "6" = exp(log(mu) + stats::rnorm(n, 0, obs_sd)), # lognormal, obs_sd the sd of the log
                  "7" = draw_tweedie(mu, obs_sd, tweedie_p), # tweedie, obs_sd the dispersion
                  stop("Unknown dsem covariate family code ", family))

  return(array(as.numeric(drawn), dim = dim(state)))

} # end function

#' Draw from a tweedie distribution
#'
#' A tweedie with power between 1 and 2 is drawn as a poisson number of gamma jumps, with
#' mean \eqn{\mu} and variance \eqn{\phi \mu^p}. No jumps gives a zero.
#'
#' @param mu Means, one per draw.
#' @param phi Dispersion.
#' @param p Power between 1 and 2.
#'
#' @return Numeric vector with one draw per mean.
#'
#' @keywords internal
draw_tweedie <- function(mu,
                         phi,
                         p) {

  mu <- as.numeric(mu)
  n_jump <- stats::rpois(length(mu), mu^(2 - p) / (phi * (2 - p))) # number of jumps
  drawn <- stats::rgamma(length(mu), shape = n_jump * (2 - p) / (p - 1), scale = phi * (p - 1) * mu^(p - 1))
  drawn[n_jump == 0] <- 0 # zero if no jumps

  return(drawn)

} # end function
