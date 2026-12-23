# Stage 3 of 3: simulation
#
# Catchability deviations in the operating model

#' Set up catchability deviations for the operating model
#'
#' Sets up process error in annual catchability for each fleet, following
#' \code{fish_q_model} and \code{srv_q_model} in the estimation model. Catchability in
#' replicate \eqn{i} is \eqn{q_{r,y,f} \exp(\epsilon_{r,y,f,i})}, where \eqn{q} is the mean
#' from \code{\link{Setup_Sim_Fishing}} and \code{\link{Setup_Sim_Survey}}. Conditioning
#' years use the fit's deviations, so a random walk or AR1 in the projection continues
#' from the fit's last deviation.
#'
#' @param sim_list Simulation list, with \code{fish_q} and \code{srv_q} already set.
#' @param fish_q_model Catchability deviation model for each fishery fleet
#'   \code{[n_fish_fleets]} (default = \code{NULL}, \code{"none"} for all). Options:
#'   \itemize{
#'     \item \code{"none"}: No deviations
#'     \item \code{"iid"}: Independent deviations
#'     \item \code{"rw"}: Random walk
#'     \item \code{"ar1"}: AR1
#'     \item \code{"dsem"}: Nothing is drawn here, and the series comes from
#'       \code{\link{Setup_Sim_DSEM}}
#'   }
#' @param srv_q_model Catchability deviation model for each survey fleet
#'   \code{[n_srv_fleets]}, with the options of \code{fish_q_model}
#'   (default = \code{NULL}, \code{"none"} for all).
#' @param sigma_fish_q Sd of the fishery catchability deviations, log scale
#'   \code{[n_regions x n_fish_fleets]} or \code{[n_regions x n_fish_fleets x n_sims]}, or
#'   one value for all (default = \code{0}).
#' @param sigma_srv_q Sd of the survey catchability deviations, log scale
#'   \code{[n_regions x n_srv_fleets]} or \code{[n_regions x n_srv_fleets x n_sims]}, or
#'   one value for all (default = \code{0}).
#' @param fish_q_rho AR1 correlation of the fishery catchability deviations, natural scale,
#'   dimensioned as \code{sigma_fish_q} (default = \code{0}). Only read under
#'   \code{"ar1"}.
#' @param srv_q_rho AR1 correlation of the survey catchability deviations, natural scale,
#'   dimensioned as \code{sigma_srv_q} (default = \code{0}). Only read under \code{"ar1"}.
#' @param fish_q_rw_init_sigma Sd the estimation model gives the first estimated year of a
#'   fishery random walk (\code{fish_q_rw_init_sigma} there) (default = \code{NULL}). When
#'   supplied, that year keeps each replicate's own deviation. Under \code{NULL}, it is
#'   drawn from zero at the random walk sd.
#' @param srv_q_rw_init_sigma Sd the estimation model gives the first estimated year of a
#'   survey random walk, as \code{fish_q_rw_init_sigma} (default = \code{NULL}).
#'
#' @return Updated \code{sim_list} with the catchability deviation settings.
#'
#' @export
Setup_Sim_q_devs <- function(sim_list,
                             fish_q_model = NULL,
                             srv_q_model = NULL,
                             sigma_fish_q = 0,
                             sigma_srv_q = 0,
                             fish_q_rho = 0,
                             srv_q_rho = 0,
                             fish_q_rw_init_sigma = NULL,
                             srv_q_rw_init_sigma = NULL) {

  forms <- c("none", "iid", "rw", "ar1", "dsem") # catchability forms

  for(prefix in c("fish", "srv")) {

    # figure out if fishery sor survey
    n_fleets <- sim_list[[paste0("n_", prefix, "_fleets")]]
    model <- if(prefix == "fish") fish_q_model else srv_q_model
    sigma <- if(prefix == "fish") sigma_fish_q else sigma_srv_q
    rho <- if(prefix == "fish") fish_q_rho else srv_q_rho
    init_sigma <- if(prefix == "fish") fish_q_rw_init_sigma else srv_q_rw_init_sigma

    # if left null no model form (none)
    if(is.null(model)) model <- rep("none", n_fleets)
    if(length(model) != n_fleets) stop(prefix, "_q_model should hold one value per fleet (", n_fleets, ").")
    if(!all(model %in% forms)) stop(prefix, "_q_model should be one of: ", paste(forms, collapse = ", "), ".")
    if(any(rho < -1) || any(rho >= 1)) stop(prefix, "_q_rho must sit inside (-1, 1). An ar1 at one or beyond has no stationary variance.")

    # put stuff into sim list, one value per region and fleet or one per replicate as well
    dims <- c(sim_list$n_regions, n_fleets)
    for(x in list(sigma, rho)) {
      if(length(dim(x)) == 3 && !identical(as.numeric(dim(x)), as.numeric(c(dims, sim_list$n_sims)))) {
        stop("A per-replicate ", prefix, " catchability sigma or rho must be [n_regions, n_fleets, n_sims] = [", paste(c(dims, sim_list$n_sims), collapse = ", "), "].")
      }
    } # end x loop
    sim_list[[paste0(prefix, "_q_model")]] <- match(model, forms)
    sim_list[[paste0("sigma_", prefix, "_q")]] <- if(length(dim(sigma)) == 3) sigma else array(sigma, dim = dims)
    sim_list[[paste0(prefix, "_q_rho")]] <- if(length(dim(rho)) == 3) rho else array(rho, dim = dims)
    sim_list[[paste0(prefix, "_q_rw_init_sigma")]] <- if(is.null(init_sigma)) NA else init_sigma[1]

  } # end prefix loop

  # the conditioning years take catchability from the fit's own values, so no process error is drawn there
  n_cond <- as.integer(if(is.null(sim_list$n_cond_yrs)) 0 else sim_list$n_cond_yrs)
  if(isTRUE(n_cond >= sim_list$n_yrs) && any(c(sim_list$fish_q_model, sim_list$srv_q_model) > 1)) {
    stop("Every one of the ", sim_list$n_yrs, " operating model years is a conditioning year, where catchability ",
         "is read from the fit, so a catchability process error would never be drawn. Run the operating model ",
         "past the conditioning years, or leave the q models at 'none'.")
  }

  return(sim_list)

} # end function

#' Split a fit's reported catchability into its mean and deviations
#'
#' The reported catchability is \eqn{\exp(\ln q_{blk} + \epsilon)}. The mean is the level
#' the process error starts from, and the deviations are what the conditioning years
#' reproduce. A fleet with catchability solved from the index has no \code{ln_q}, so its
#' reported value is its mean.
#'
#' @param rep_q Reported catchability \code{[n_regions x n_yrs x n_fleets]}.
#' @param ln_q Block catchability, log scale \code{[n_regions x n_blocks x n_fleets]}.
#' @param q_blocks Block index \code{[n_regions x n_yrs x n_fleets]}.
#' @param q_type Whether each fleet's catchability is estimated (\code{0}) or solved from
#'   the index (nonzero) \code{[n_fleets]} (default = \code{NULL}, all estimated).
#'
#' @return List with \code{q_mean} and \code{devs}, both \code{[n_regions x n_yrs x
#'   n_fleets]}.
#'
#' @keywords internal
split_reported_q <- function(rep_q, ln_q, q_blocks, q_type = NULL) {

  n_regions <- dim(rep_q)[1]
  n_yrs <- dim(rep_q)[2]
  n_fleets <- dim(rep_q)[3]
  if(is.null(q_type)) q_type <- rep(0, n_fleets)

  q_mean <- rep_q # an analytic fleet is its own mean

  for(f in 1:n_fleets) {
    if(q_type[f] != 0) next
    for(r in 1:n_regions) {
      q_mean[r,,f] <- exp(ln_q[r,q_blocks[r,,f],f])
    } # end r loop
  } # end f loop

  devs <- log(rep_q) - log(q_mean)
  devs[!is.finite(devs)] <- 0 # a fleet kept at zero catchability has no deviation to read

  return(list(q_mean = q_mean, devs = devs))

} # end function

#' Stop on a catchability dsem series the operating model cannot draw
#'
#' A dsem series with its sd fixed at zero has no innovation, so its cells cannot be drawn
#' from the precision and come back \code{NaN}. Catchability is the only process allowed
#' such a series (\code{\link{Setup_Mod_DSEM}} refuses it elsewhere), and conditioning years
#' are read from the fit, so this stops when the operating model runs past the
#' conditioning years.
#'
#' @param sim_list Simulation list, or the environment \code{\link{Setup_sim_env}} built
#'   from it.
#'
#' @return \code{NULL}, invisibly. Called for the error.
#'
#' @keywords internal
check_q_dsem_drawable <- function(sim_list) {

  if(is.null(sim_list$dsem_model) || !any(sim_list$dsem_model$project_k)) return(invisible(NULL))
  n_cond <- as.integer(if(is.null(sim_list$n_cond_yrs)) 0 else sim_list$n_cond_yrs)

  for(s in seq_along(sim_list$dsem_link_par)) {

    if(!sim_list$dsem_link_par[s] %in% q_dev_par_names()) next
    if(!isTRUE(sim_list$dsem_model$project_k[sim_list$dsem_link_col[s]])) next
    n_yrs <- sim_list$n_yrs
    if(is.null(n_yrs) || n_yrs <= n_cond) next

    n_draw <- n_yrs - n_cond
    stop(sim_list$dsem_model$variables[sim_list$dsem_link_col[s]], " has its sd fixed at zero, so it is a solved ",
         "series with no innovation to draw from, and the operating model runs ", n_draw, " year",
         if(n_draw > 1) "s" else "", " past the ", n_cond, " conditioning years. Those years would come back NaN ",
         "rather than a catchability. Give the series an sd line, a small one if the effect is meant to stay a ",
         "regression, or run the operating model over the conditioning years alone, where the series is read from ",
         "the fit rather than drawn.")

  } # end s loop

  return(invisible(NULL))

} # end function

#' Draw one replicate's catchability deviations and apply them
#'
#' Called at the start of each replicate. Conditioning years keep the fit's deviations, a
#' cell drawn by a dsem keeps that value, and every other year is drawn from the
#' replicate's standard normals (\code{<prefix>_q_z} from \code{\link{Setup_sim_env}}), so a
#' random walk or AR1 continues from the fit's last deviation. A fleet with a dsem series is
#' drawn whatever its own \code{<prefix>_q_model}. In a self-test, cells the fit keeps
#' fixed (\code{<prefix>_q_devs_est}) keep the fit's value, and a random walk or AR1 starts
#' at the fleet's first estimated year.
#'
#' @param sim Replicate index.
#' @param sim_env Simulation environment.
#'
#' @return Nothing. \code{sim_env$fish_q} and \code{sim_env$srv_q} are scaled by the
#'   deviations, which are also stored.
#'
#' @keywords internal
draw_sim_q_devs <- function(sim, sim_env) {

  for(prefix in c("fish", "srv")) {

    q_model <- sim_env[[paste0(prefix, "_q_model")]]
    devs_name <- paste0("ln_", prefix, "_q_devs")
    drawn <- sim_env$dsem_drawn[[devs_name]]
    devs_in <- sim_env[[devs_name]]
    if(is.null(q_model) || (all(q_model == 1) && !any(drawn) && all(devs_in == 0))) next

    q_name <- paste0(prefix, "_q")
    base_name <- paste0(prefix, "_q_base")
    q_z <- sim_env[[paste0(prefix, "_q_z")]] # standard normals from Setup_sim_env, [region, year, fleet, sim]

    # the mean catchability before any deviation, kept so a replicate does not scale the last one
    if(is.null(sim_env[[base_name]])) sim_env[[base_name]] <- sim_env[[q_name]]

    n_regions <- sim_env$n_regions
    n_yrs <- dim(sim_env[[q_name]])[2]
    n_fleets <- dim(sim_env[[q_name]])[3]
    sigma <- sim_env[[paste0("sigma_", prefix, "_q")]]
    rho <- sim_env[[paste0(prefix, "_q_rho")]]
    init_sigma <- sim_env[[paste0(prefix, "_q_rw_init_sigma")]]
    diffuse_start <- !is.null(init_sigma) && !is.na(init_sigma[1]) # the penalty leaves a walk's first year to the data
    if(length(dim(sigma)) == 3) sigma <- array(sigma[,,sim], dim = dim(sigma)[1:2]) # this replicate's own
    if(length(dim(rho)) == 3) rho <- array(rho[,,sim], dim = dim(rho)[1:2])
    est <- sim_env[[paste0(prefix, "_q_devs_est")]] # cells the fit estimates, or NULL for every cell
    n_cond <- as.integer(if(is.null(sim_env$n_cond_yrs)) 0 else min(sim_env$n_cond_yrs, n_yrs))

    for(f in 1:n_fleets) {

      fleet_drawn <- !is.null(drawn) && any(drawn[,,f])
      if(q_model[f] == 1 && !fleet_drawn && all(devs_in[,,f,] == 0)) next

      for(r in 1:n_regions) {

        devs <- devs_in[r,,f,sim] # the conditioning years already hold the fit's own deviations
        is_est <- if(is.null(est)) rep(TRUE, n_yrs) else c(est[r,,f], rep(TRUE, max(0, n_yrs - dim(est)[2])))
        first_est <- which(is_est)[1] # where a walk or ar1 starts

        for(y in seq_len(n_yrs)) {
          if(y <= n_cond) next # read from the fit rather than drawn
          if(fleet_drawn && isTRUE(drawn[r,y,f])) next # a dsem wrote this cell
          if(q_model[f] %in% c(1, 5)) { devs[y] <- 0; next } # no innovation of its own to draw
          if(!is_est[y]) next # fixed in the fit, so it keeps the fit's value
          if(q_model[f] == 3 && y == first_est && diffuse_start) next # a diffuse first year keeps the replicate's own value
          if(q_model[f] == 2 || y == first_est) {
            dev_mu <- 0
          } else if(q_model[f] == 3) {
            dev_mu <- devs[y - 1]
          } else {
            dev_mu <- rho[r,f] * devs[y - 1]
          }
          dev_sd <- if(q_model[f] == 4 && y == first_est) sigma[r,f] / sqrt(1 - rho[r,f]^2) else sigma[r,f] # an ar1 starts at its stationary spread
          std_dev <- if(is.null(q_z)) stats::rnorm(1) else q_z[r,y,f,sim] # drawn here on an environment Setup_sim_env did not build
          devs[y] <- dev_mu + dev_sd * std_dev
        } # end y loop

        sim_env[[devs_name]][r,,f,sim] <- devs
        sim_env[[q_name]][r,,f,sim] <- sim_env[[base_name]][r,,f,sim] * exp(devs)

      } # end r loop
    } # end f loop
  } # end prefix loop

  return(invisible(NULL))

} # end function
