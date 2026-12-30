# Operating model
#
# Builds the environment the operating model runs inside. Keeping simulation state in its own
# environment lets the annual cycle helpers update shared arrays without threading them through.

#' Set up the simulation environment
#'
#' Constructs a new environment holding every object in \code{sim_list}, along with the
#' SPoRC functions \code{\link{run_annual_cycle}} uses, so the annual cycle can update the
#' simulation arrays in place.
#'
#' @param sim_list Simulation list from the \code{Setup_Sim_*} functions. Under
#'   \code{move_timing = 2} it can hold \code{move_steps}, for seasons split into steps (see
#'   \code{move_steps} in \code{\link{Setup_Mod_Movement}}), a list with each step's season and
#'   share of it (\code{seas}, \code{len}, as in a fit's \code{data$move_step_dat}) and its rates
#'   (\code{Mrate} \code{[n_pop x region from x region to x n_yrs x n_steps x n_ages x n_sexes x
#'   n_sims]}); the self test and closed loop take them from the fit. It can also hold
#'   \code{WAA_disc}, the weight at age of the fish each fleet discards, dimensioned as
#'   \code{WAA_fish}, for a fleet that selects and retains at length; the self test and closed
#'   loop take it from the fit, and without it discards weigh the same as landings.
#'
#' @return A new environment with every element of \code{sim_list} and the simulation
#'   functions. It also holds the standard normals each replicate's process error is scaled
#'   from, drawn here unless \code{sim_list} supplies them:
#'   \describe{
#'     \item{\code{rec_devs_z}}{\code{[n_pop x n_regions x n_yrs x n_sims]}}
#'     \item{\code{init_devs_z}}{\code{[n_pop x n_regions x (n_ages - 1) x n_sexes x
#'       n_sims]}, when no \code{ln_InitDevs_input} is supplied}
#'     \item{\code{naa_z}}{\code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x
#'       n_sims]}, under state-space numbers at age}
#'     \item{\code{fish_q_z}, \code{srv_q_z}}{Dimensioned as \code{fish_q} and
#'       \code{srv_q}, when a fleet has iid, random walk or AR1 catchability deviations}
#'   }
#'
#' @export Setup_sim_env
#' @family Simulation Setup
#'
#' @examples
#' \dontrun{
#' sim_env <- Setup_sim_env(sim_list)
#' }
Setup_sim_env <- function(sim_list) {

  # Guard movement stuff
  if(is.null(sim_list$move_timing)) sim_list$move_timing <- 0
  if(is.null(sim_list$expm_nsub)) sim_list$expm_nsub <- 0

  sim_env <- new.env(parent = parent.frame()) # define new environment for simulation

  # Get SPoRC functions in simulation environment
  sim_env$generate_initial_age_structure <- generate_initial_age_structure
  sim_env$generate_recruitment <- generate_recruitment
  sim_env$apply_pop_dy <- apply_pop_dy
  sim_env$compute_biom_y_sim <- compute_biom_y_sim
  sim_env$generate_fishery_catch_comp_idx <- generate_fishery_catch_comp_idx
  sim_env$generate_survey_comp_idx <- generate_survey_comp_idx
  sim_env$release_conv_tags <- release_conv_tags
  sim_env$generate_fishery_conv_tags_recap <- generate_fishery_conv_tags_recap
  sim_env$Get_Det_Recruitment <- Get_Det_Recruitment
  sim_env$Get_Init_NAA <- Get_Init_NAA
  sim_env$predict_sim_fish_iss_fmort <- predict_sim_fish_iss_fmort
  sim_env$rho_trans <- rho_trans
  sim_env$simulate_comps <- simulate_comps
  sim_env$simulate_caal <- simulate_caal
  sim_env$simulate_conv_tag_fish_recaptures <- simulate_conv_tag_fish_recaptures

  # bound here like the helpers above, because the annual cycle's with() blocks cannot find these
  # functions on their own
  sim_env$draw_index_obs <- draw_index_obs
  sim_env$resolve_idx_factor <- resolve_idx_factor
  sim_env$get_idx_cv_sd <- get_idx_cv_sd
  sim_env$get_sim_rec_seas_prop <- get_sim_rec_seas_prop
  sim_env$get_sim_rec_pop_scale <- get_sim_rec_pop_scale
  sim_env$get_settle_scale <- get_settle_scale
  sim_env$draw_naa_innovations <- draw_naa_innovations
  sim_env$color_naa_dim <- color_naa_dim
  sim_env$Get_3d_precision <- Get_3d_precision
  sim_env$draw_at_age_sources <- draw_at_age_sources
  sim_env$sim_discard_waa <- sim_discard_waa
  sim_env$collapse_seas_discards <- collapse_seas_discards
  sim_env$redraw_year_total_comps <- redraw_year_total_comps
  sim_env$seas_agg_season <- seas_agg_season

  # index sd, season aggregation and season operators, reached from the same with() blocks
  sim_env$combine_idx_sd <- combine_idx_sd
  sim_env$build_idx_sd <- build_idx_sd
  sim_env$collapse_seas_obs <- collapse_seas_obs
  sim_env$get_fish_idx_seas_wt <- get_fish_idx_seas_wt
  sim_env$integrate_seas_abundance <- integrate_seas_abundance
  sim_env$survey_state <- survey_state
  sim_env$advance_seas <- advance_seas
  sim_env$seas_operator_and_integral <- seas_operator_and_integral
  sim_env$Get_SBPR_Table <- Get_SBPR_Table
  sim_env$get_tag_mort <- get_tag_mort
  sim_env$marginalize_conv_fish_tags <- marginalize_conv_fish_tags

  # the tag season steps the estimation model shares (model_obs_tagging.R)
  sim_env$get_tag_cohorts_at_liberty <- get_tag_cohorts_at_liberty
  sim_env$get_tag_shed_group <- get_tag_shed_group
  sim_env$start_tag_cohort_season <- start_tag_cohort_season
  sim_env$move_tag_cohorts <- move_tag_cohorts
  sim_env$end_tag_cohort_season <- end_tag_cohort_season

  # state-space numbers at age; lists built before the option existed have none of it
  if(is.null(sim_list$NAA_re)) sim_list$NAA_re <- 0
  if(is.null(sim_list$sigmaNAA)) sim_list$sigmaNAA <- 0
  if(is.null(sim_list$naa_rho)) sim_list$naa_rho <- c(age = 0, year = 0, cohort = 0)
  for(opt_name in c("NAA_re_pop", "NAA_re_region", "NAA_re_sex", "NAA_re_season")) {
    if(is.null(sim_list[[opt_name]])) sim_list[[opt_name]] <- 0
  } # end opt_name loop
  for(opt_name in c("naa_pop_corr", "naa_region_corr", "naa_sex_corr", "naa_season_corr")) {
    if(is.null(sim_list[[opt_name]])) sim_list[[opt_name]] <- 0
  } # end opt_name loop
  if(is.null(sim_list$naa_re_ages)) sim_list$naa_re_ages <- if(isTRUE(sim_list$n_ages > 1)) 2:sim_list$n_ages else integer(0)
  if(is.null(sim_list$naa_re_yrs)) sim_list$naa_re_yrs <- if(isTRUE(sim_list$n_yrs > 1)) 2:sim_list$n_yrs else integer(0)
  if(is.null(sim_list$naa_re_seas)) sim_list$naa_re_seas <- 1

  # the estimated part of each index sd; lists built before the option existed draw at the reported errors
  for(data_name in c("FishIdx", "FishIdx_pop", "SrvIdx", "SrvIdx_pop")) {
    n_fleets <- if(grepl("^Fish", data_name)) sim_list$n_fish_fleets else sim_list$n_srv_fleets
    if(is.null(n_fleets)) next # a list with no such fleets draws no index
    if(is.null(sim_list[[paste0("sigma", data_name, "_form")]])) sim_list[[paste0("sigma", data_name, "_form")]] <- 0
    if(is.null(sim_list[[paste0("ln_sigma", data_name)]])) sim_list[[paste0("ln_sigma", data_name)]] <- rep(0, n_fleets)
  } # end data_name loop

  # recruitment deviation process error; lists built before the option existed drew independently
  if(is.null(sim_list$RecDevs_model)) sim_list$RecDevs_model <- 1
  if(is.null(sim_list$RecDevs_rho)) sim_list$RecDevs_rho <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions))

  # an operating model built without a fit has no natal homing movement, so fish spawn in their natal region as in Setup_Mod_Rec
  if(is.null(sim_list$sgl_seas_spawning_movement) && !is.null(sim_list$natal_region)) {
    spawn_move <- array(data = 0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_regions, sim_list$n_yrs, sim_list$n_ages, sim_list$n_sexes, sim_list$n_sims)) # [pop, from, to, year, age, sex, sim]
    for(p in seq_len(sim_list$n_pop)) {
      spawn_move[p, , sim_list$natal_region[p], , , , ] <- 1 # all fish of population p spawn in its natal region
    } # end p loop
    sim_list$sgl_seas_spawning_movement <- spawn_move
  }

  # output into simulation environment
  list2env(sim_list, envir = sim_env)

  # seasons split into steps, under move_timing = 2 only, with each step's season, share of it and rates [pop, from, to, year, step, age, sex, sim]
  sim_env$move_steps <- if(sim_env$move_timing == 2) sim_env$move_steps else NULL # NULL when not given
  if(!is.null(sim_env$move_steps) && dim(sim_env$move_steps$Mrate)[5] != length(sim_env$move_steps$len)) {
    stop("move_steps$Mrate has ", dim(sim_env$move_steps$Mrate)[5], " steps but move_steps$len has ", length(sim_env$move_steps$len), ".")
  }

  # State-space containers live here rather than in Simulate_Pop_Static
  naa_dims <- c(sim_env$n_pop, sim_env$n_regions, sim_env$n_yrs, sim_env$n_seas, sim_env$n_ages, sim_env$n_sexes, sim_env$n_sims)
  if(length(naa_dims) == 7 && all(is.finite(naa_dims))) {
    sim_env$naa_eta_all <- array(0, dim = naa_dims)
    sim_env$NAA_pred <- array(0, dim = naa_dims)
  }

  # catchability deviations; lists built before the option existed have none, so every fleet is "none"
  for(prefix in c("fish", "srv")) {
    n_fleets <- sim_env[[paste0("n_", prefix, "_fleets")]]
    if(is.null(n_fleets) || is.null(sim_env[[paste0(prefix, "_q")]])) next
    if(is.null(sim_env[[paste0(prefix, "_q_model")]])) sim_env[[paste0(prefix, "_q_model")]] <- rep(1, n_fleets)
    if(is.null(sim_env[[paste0("sigma_", prefix, "_q")]])) sim_env[[paste0("sigma_", prefix, "_q")]] <- array(0, dim = c(sim_env$n_regions, n_fleets))
    if(is.null(sim_env[[paste0(prefix, "_q_rho")]])) sim_env[[paste0(prefix, "_q_rho")]] <- array(0, dim = c(sim_env$n_regions, n_fleets))

    # a self test or closed loop supplies the fit's own deviations here; everything else starts at zero
    devs_name <- paste0("ln_", prefix, "_q_devs")
    q_dim <- dim(sim_env[[paste0(prefix, "_q")]])
    if(is.null(sim_env[[devs_name]])) {
      sim_env[[devs_name]] <- array(0, dim = q_dim)
    } else if(!identical(dim(sim_env[[devs_name]]), q_dim)) {
      stop(devs_name, " is [", paste(dim(sim_env[[devs_name]]), collapse = ", "), "] and ", prefix, "_q is [",
           paste(q_dim, collapse = ", "), "]. The deviations must sit on the same region, year, fleet and ",
           "replicate grid as the catchability they scale.")
    }

  } # end prefix loop

  # dsem stuff
  sim_env$dsem_drawn <- list()
  for(entry in dsem_process_table()) {
    if(is.null(sim_env[[entry$sim_par]])) next
    dims <- dim(sim_env[[entry$sim_par]])
    sim_env$dsem_drawn[[entry$sim_par]] <- array(FALSE, dim = dims[-length(dims)]) # every dim but the replicate
  } # end entry loop

  # draw F, discard mortality and selectivity devs, before any of any growth rebuild that reads selectivity at length
  if(!is.null(sim_env$fleet_devs_on)) draw_sim_fleet_devs(sim_env)

  # standardized residuals of the at-age fleets whose ages are correlated, all drawn before the first year
  draw_sim_at_age_corr(sim_env)

  # multivariate normal index errors over each fleet's covariance, all drawn before the first year
  draw_sim_idx_mvn(sim_env)

  # the conditioning years reproduce the fit's reported catchability, so a dsem does not rewrite them
  q_devs_cond <- list(
    ln_fish_q_devs = sim_env$ln_fish_q_devs, # fishery
    ln_srv_q_devs = sim_env$ln_srv_q_devs # survey
  )
  if(!is.null(sim_env$dsem_model)) draw_dsem_sim(sim_env)
  n_cond_q <- as.integer(if(is.null(sim_env$n_cond_yrs)) 0 else sim_env$n_cond_yrs)
  for(name in names(q_devs_cond)) {
    if(is.null(q_devs_cond[[name]]) || n_cond_q < 1) next
    cond_yr <- seq_len(min(n_cond_q, dim(q_devs_cond[[name]])[2]))
    sim_env[[name]][,cond_yr,,] <- q_devs_cond[[name]][,cond_yr,,,drop = FALSE]
  } # end name loop

  check_q_dsem_drawable(sim_env) # check to see if dsem can do draws

  # message treatment of dsem linked rec devs and how impacts init age devs
  if(is.null(sim_env$ln_InitDevs_input) && !is.null(sim_env$ln_sigmaR)) {
    init_sd <- exp(as.vector(sim_env$ln_sigmaR[1,,]))
    if(length(unique(signif(init_sd, 6))) == 1) {
      sd_text <- signif(init_sd[1], 4)
    } else {
      sd_text <- paste0(signif(min(init_sd), 4), " to ", signif(max(init_sd), 4))
    }
    bc_pe <- if(is.null(sim_env$bias_correct_pe)) 1 else sim_env$bias_correct_pe
    rec_linked <- !is.null(sim_env$dsem_link_par) && any(sim_env$dsem_link_par == "ln_RecDevs")
    message("Setup_sim_env: ln_InitDevs_input is NULL, so every replicate draws its own initial age ",
            "deviations from N(", if(bc_pe == 0) "0" else "-sigma^2/2", ", sigma) at sigma = ", sd_text,
            if(rec_linked) ", the recruitment series' settled value under the arrows, which is what the fit's penalty reads"
            else ", the early ln_sigmaR",
            ". Pass zeros to Setup_Sim_Rec for a population that starts in equilibrium, or a fit's deviations to condition on it.")
  } # end if the initial deviations are drawn

  # draw move devs if not using dsem
  if(!is.null(sim_env$move_args) && !isTRUE(sim_env$move_dsem == 1) && !isTRUE(any(sim_env$dsem_link_par == "move_devs"))) draw_sim_move_devs(sim_env)

  # draw growth devs if not using dsem
  growth_dsem <- !is.null(sim_env$dsem_growth_args) || isTRUE(any(sim_env$dsem_link_par %in% c("ln_growth_devs", "ln_growth_semipar_devs")))
  if(!is.null(sim_env$growth_args) && !growth_dsem) draw_sim_growth_devs(sim_env)

  # standard normals for every replicate's recruitment, initial age, numbers at age and catchability deviations, drawn before the loop so procedures run at one seed see the same process error
  draw_sim_normals(sim_env, "rec_devs_z", c(sim_env$n_pop, sim_env$n_regions, sim_env$n_yrs, sim_env$n_sims)) # [pop, region, year, sim]
  if(is.null(sim_env$ln_InitDevs_input)) draw_sim_normals(sim_env, "init_devs_z", c(sim_env$n_pop, sim_env$n_regions, sim_env$n_ages - 1, sim_env$n_sexes, sim_env$n_sims)) # [pop, region, age, sex, sim]
  if(sim_env$NAA_re > 0) draw_sim_normals(sim_env, "naa_z", c(sim_env$n_pop, sim_env$n_regions, sim_env$n_yrs, sim_env$n_seas, sim_env$n_ages, sim_env$n_sexes, sim_env$n_sims)) # [pop, region, year, season, age, sex, sim]
  for(prefix in c("fish", "srv")) {
    q_array <- sim_env[[paste0(prefix, "_q")]]
    q_drawn <- any(sim_env[[paste0(prefix, "_q_model")]] %in% 2:4) # iid, rw and ar1 draw; none and dsem do not since q draws are done via dsem
    if(q_drawn && !is.null(q_array)) draw_sim_normals(sim_env, paste0(prefix, "_q_z"), dim(q_array)) # [region, year, fleet, sim]
  } # end prefix loop

  # deviations of the seasonal recruitment proportions, and the proportions they give in every year
  if(get_rec_prop_model_name(sim_env$rec_seas_prop_model) != "none") draw_sim_rec_seas_prop_devs(sim_env)

  # deviations of the population recruitment proportions
  if(get_rec_prop_model_name(sim_env$rec_pop_prop_model) != "none") draw_sim_rec_pop_prop_devs(sim_env)

  # movement stuff
  if(is.null(sim_env$Mrate)) sim_env$Mrate <- NULL
  if(sim_env$move_timing == 2 && is.null(sim_env$Mrate)) stop("move_timing == 2 (continuous movement) requires Mrate, the instantaneous rate matrix, in the simulation list.")

  return(sim_env)

} # end function

#' Seasonal recruitment proportions of one year and replicate
#'
#' @param sim_env Simulation environment.
#' @param y Year index.
#' @param sim Replicate index.
#'
#' @return Seasonal proportions \code{[n_pop x n_seas]}.
#'
#' @keywords internal
get_sim_rec_seas_prop <- function(sim_env, y, sim) {
  if(length(dim(sim_env$rec_seas_prop)) == 3) return(array(sim_env$rec_seas_prop[,,sim], dim = c(sim_env$n_pop, sim_env$n_seas))) # the same in every year
  return(array(sim_env$rec_seas_prop[,y,,sim], dim = c(sim_env$n_pop, sim_env$n_seas)))
} # end function

#' Name of the process for yearly deviations of the recruitment proportions
#'
#' @param model \code{rec_seas_prop_model} or \code{rec_pop_prop_model}, as a name or its code
#'   (1 = none, 2 = iid, 3 = rw, 4 = ar1). \code{NULL} is read as none.
#'
#' @return \code{"none"}, \code{"iid"}, \code{"rw"} or \code{"ar1"}.
#'
#' @keywords internal
get_rec_prop_model_name <- function(model) {
  if(is.null(model)) return("none")
  model <- convert_to_name(model, list(none = 1, iid = 2, rw = 3, ar1 = 4), "The model for the recruitment proportions")
  if(!model %in% c("none", "iid", "rw", "ar1")) stop("The model for the recruitment proportions must be 'none', 'iid', 'rw' or 'ar1'.")
  return(model)
} # end function

#' Draw the deviations of the seasonal recruitment proportions
#'
#' Draws every year after the conditioning years for all replicates, and puts them on the
#' seasonal proportions, which then have a year dimension. In a self-test, cells the fit keeps fixed
#' (\code{rec_seas_prop_devs_est}) keep the fit's value, and a random walk or AR1 starts at the
#' first estimated year.
#'
#' @param sim_env Simulation environment, modified in place.
#'
#' @return \code{invisible(NULL)}. Sets \code{rec_seas_prop_devs} and
#'   \code{rec_seas_prop} \code{[n_pop x n_yrs x n_seas x n_sims]}.
#'
#' @keywords internal
draw_sim_rec_seas_prop_devs <- function(sim_env) {

  dims <- dim(sim_env$rec_seas_prop_devs) # population, year, season less the first, replicate
  n_yrs <- dims[2]
  n_cond <- as.integer(if(is.null(sim_env$n_cond_yrs)) 0 else min(sim_env$n_cond_yrs, n_yrs))
  model <- get_rec_prop_model_name(sim_env$rec_seas_prop_model) # "iid", "rw" or "ar1"
  draw_sim_normals(sim_env, "rec_seas_prop_z", dims) # standard normals, scaled below
  prop_by_yr <- array(0, dim = c(sim_env$n_pop, n_yrs, sim_env$n_seas, sim_env$n_sims))

  for(sim in 1:dims[4]) {
    for(p in 1:dims[1]) {

      # seasons this population recruits in. the first has no deviation, since the others are relative to it
      rec_seas <- which(sim_env$rec_seas_prop[p,,sim] > 0)
      seas_with_devs <- rec_seas[-1]

      for(k in 1:dims[3]) {

        seas <- k + 1 # deviations are stored from season two on

        # no recruits in this season, or the first season with them, so no deviation
        if(!seas %in% seas_with_devs) {
          sim_env$rec_seas_prop_devs[p,,k,sim] <- 0
          next
        }

        # sd, correlation and the deviations so far, for this population and season
        sigma <- sim_env$sigma_rec_seas_prop[p,k,sim]
        rho <- sim_env$rec_seas_prop_rho[p,k,sim] # only read by an ar1
        devs <- sim_env$rec_seas_prop_devs[p,,k,sim]

        # years with an estimated deviation, all of them unless a self test says otherwise
        is_est <- rep(TRUE, n_yrs)
        if(!is.null(sim_env$rec_seas_prop_devs_est)) is_est <- sim_env$rec_seas_prop_devs_est[p,,k]
        first_est <- which(is_est)[1] # first year of the series

        for(y in seq_len(n_yrs)) {
          if(y <= n_cond) next # years in the fit keep the fit's deviation
          if(!is_est[y]) next # years the fit does not estimate keep their value

          # mean and sd of this year's deviation
          if(model == "iid") { # around zero in every year
            dev_mu <- 0
            dev_sd <- sigma
          }
          if(model == "rw") { # around last year's deviation, and around zero in the first year
            dev_mu <- if(y == first_est) 0 else devs[y - 1]
            dev_sd <- sigma
          }
          if(model == "ar1") { # around rho times last year's deviation. the first year has the sd of the whole series
            dev_mu <- if(y == first_est) 0 else rho * devs[y - 1]
            dev_sd <- if(y == first_est) sigma / sqrt(1 - rho^2) else sigma
          }

          devs[y] <- dev_mu + dev_sd * sim_env$rec_seas_prop_z[p,y,k,sim] # scale the standard normal drawn earlier
        } # end y loop
        sim_env$rec_seas_prop_devs[p,,k,sim] <- devs

      } # end k loop
    } # end p loop

    # put this replicate's deviations on its proportions, which then differ by year
    for(p in 1:dims[1]) {
      for(y in 1:n_yrs) prop_by_yr[p,y,,sim] <- add_rec_prop_devs(prop = sim_env$rec_seas_prop[p,,sim], devs = sim_env$rec_seas_prop_devs[p,y,,sim])
    } # end p loop
  } # end sim loop
  sim_env$rec_seas_prop <- prop_by_yr

  return(invisible(NULL))

} # end function

#' Each population's proportion of the recruits relative to that without deviations
#'
#' @param sim_env Simulation environment.
#' @param y Year index.
#' @param sim Replicate index.
#'
#' @return Multiplier for the recruits of each population \code{[n_pop]}, ones when the
#'   proportions are the same in every year.
#'
#' @keywords internal
get_sim_rec_pop_scale <- function(sim_env, y, sim) {
  if(is.null(sim_env$rec_pop_prop_devs)) return(rep(1, sim_env$n_pop))
  base_prop <- apply(sim_env$R0[,,y,sim,drop = FALSE], 1, sum) / sum(sim_env$R0[,,y,sim])
  return(add_rec_prop_devs(prop = base_prop, devs = sim_env$rec_pop_prop_devs[,y,sim]) / base_prop)
} # end function

#' Proportions of the recruits by population over some years of one replicate
#'
#' @param sim_env Simulation environment.
#' @param yrs Year indices.
#' @param sim Replicate index.
#'
#' @return Population proportions \code{[n_pop x length(yrs)]}, or \code{NULL} when they are
#'   the same in every year.
#'
#' @keywords internal
get_sim_rec_pop_prop <- function(sim_env, yrs, sim) {
  if(is.null(sim_env$rec_pop_prop_devs)) return(NULL)
  prop_by_yr <- array(0, dim = c(sim_env$n_pop, length(yrs)))
  for(i in seq_along(yrs)) {
    R0_y <- apply(sim_env$R0[,,yrs[i],sim,drop = FALSE], 1, sum)
    prop_by_yr[,i] <- R0_y / sum(R0_y) * get_sim_rec_pop_scale(sim_env, yrs[i], sim)
  } # end i loop
  return(prop_by_yr)
} # end function

#' Draw the deviations of the population recruitment proportions
#'
#' Draws every year after the conditioning years for all replicates. In a self-test, cells the
#' fit keeps fixed (\code{rec_pop_prop_devs_est}) keep the fit's value, and a random walk or
#' AR1 starts at the first estimated year.
#'
#' @param sim_env Simulation environment, modified in place.
#'
#' @return \code{invisible(NULL)}. Sets \code{rec_pop_prop_devs}
#'   \code{[(n_pop - 1) x n_yrs x n_sims]}.
#'
#' @keywords internal
draw_sim_rec_pop_prop_devs <- function(sim_env) {

  dims <- dim(sim_env$rec_pop_prop_devs) # population less the first, year, replicate
  n_yrs <- dims[2]
  n_cond <- as.integer(if(is.null(sim_env$n_cond_yrs)) 0 else min(sim_env$n_cond_yrs, n_yrs))
  model <- get_rec_prop_model_name(sim_env$rec_pop_prop_model) # "iid", "rw" or "ar1"
  draw_sim_normals(sim_env, "rec_pop_prop_z", dims) # standard normals, scaled below

  for(sim in 1:dims[3]) {
    for(k in 1:dims[1]) { # population k + 1, since the first has no deviation

      # sd, correlation and the deviations so far, for this population
      sigma <- sim_env$sigma_rec_pop_prop[k,sim]
      rho <- sim_env$rec_pop_prop_rho[k,sim] # only read by an ar1
      devs <- sim_env$rec_pop_prop_devs[k,,sim]

      # years with an estimated deviation, all of them unless a self test says otherwise
      is_est <- rep(TRUE, n_yrs)
      if(!is.null(sim_env$rec_pop_prop_devs_est)) is_est <- sim_env$rec_pop_prop_devs_est[k,]
      first_est <- which(is_est)[1] # first year of the series

      for(y in seq_len(n_yrs)) {
        if(y <= n_cond) next # years in the fit keep the fit's deviation
        if(!is_est[y]) next # years the fit does not estimate keep their value

        # mean and sd of this year's deviation
        if(model == "iid") { # around zero in every year
          dev_mu <- 0
          dev_sd <- sigma
        }
        if(model == "rw") { # around last year's deviation, and around zero in the first year
          dev_mu <- if(y == first_est) 0 else devs[y - 1]
          dev_sd <- sigma
        }
        if(model == "ar1") { # around rho times last year's deviation. the first year has the sd of the whole series
          dev_mu <- if(y == first_est) 0 else rho * devs[y - 1]
          dev_sd <- if(y == first_est) sigma / sqrt(1 - rho^2) else sigma
        }

        devs[y] <- dev_mu + dev_sd * sim_env$rec_pop_prop_z[k,y,sim] # scale the standard normal drawn earlier
      } # end y loop
      sim_env$rec_pop_prop_devs[k,,sim] <- devs

    } # end k loop
  } # end sim loop

  return(invisible(NULL))

} # end function

#' Standard normals for one process, drawn once for every replicate
#'
#' Draws \code{sim_env[[name]]} as standard normals unless the simulation list already
#' supplies it, and stops if a supplied one has other dimensions. The draw functions scale
#' these by the process mean and sd, so process deviations do not depend on the
#' observation draws before them.
#'
#' @param sim_env Simulation environment, modified in place.
#' @param name Name the normals are stored under.
#' @param dims Dimensions, with replicates last.
#'
#' @return \code{invisible(NULL)}.
#'
#' @keywords internal
draw_sim_normals <- function(sim_env, name, dims) {
  if(is.null(sim_env[[name]])) sim_env[[name]] <- array(data = stats::rnorm(n = prod(dims)), dim = dims)
  if(!identical(as.numeric(dim(sim_env[[name]])), as.numeric(dims))) stop("sim_list$", name, " must have dimensions [", paste(dims, collapse = ", "), "].")
  return(invisible(NULL))
} # end function
