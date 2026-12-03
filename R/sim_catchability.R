# Stage 3 of 3: simulation
#
# Catchability deviations in the operating model

#' Set up catchability deviations for the operating model
#'
#' Gives each fleet a process error on annual catchability, matching
#' \code{srv_q_model} and \code{fish_q_model} in the estimation setup.
#' Catchability in replicate \eqn{i} becomes
#' \eqn{q_{r,y,f} \exp(\epsilon_{r,y,f,i})}, where \eqn{q} is the mean
#' \code{Setup_Sim_Fishery} and \code{Setup_Sim_Survey} supplied.
#'
#' Conditioning years read their deviations from the fit and draw nothing, so a
#' random walk or ar1 in the projection continues from the fit's last
#' deviation rather than restarting at zero.
#'
#' @param sim_list List of operating model inputs, with \code{fish_q} and
#'   \code{srv_q} already set.
#' @param fish_q_model,srv_q_model Character vectors, one per fleet, of
#'   \code{"none"} (default), \code{"iid"}, \code{"rw"}, \code{"ar1"} or
#'   \code{"dsem"}. A \code{"dsem"} fleet draws nothing here and takes its
#'   series from \code{\link{Setup_Sim_DSEM}}.
#' @param sigma_fish_q,sigma_srv_q Numeric arrays
#'   \code{[n_regions, n_fleets]} of deviation standard deviations on the log
#'   scale, or a single value used for every region and fleet. Default zero.
#'   An array \code{[n_regions, n_fleets, n_sims]} gives each replicate its own.
#' @param fish_q_rho,srv_q_rho Numeric arrays \code{[n_regions, n_fleets]} of
#'   ar1 correlations on the natural scale, read only under \code{"ar1"}.
#'   Default zero. An array \code{[n_regions, n_fleets, n_sims]} gives each
#'   replicate its own.
#' @param fish_q_rw_init_sigma,srv_q_rw_init_sigma The sd the estimation model
#'   gives a walk's first estimated year (\code{*_q_rw_init_sigma} there). Under
#'   a value that year keeps each replicate's own deviation, since a diffuse start
#'   leaves the level to the data; under \code{NA} (default) it is drawn at the
#'   walk's own sd from zero, as the penalty reads it.
#'
#' @return \code{sim_list} with the deviation settings stored.
#'
#' @export
Setup_Sim_q_devs <- function(sim_list,
                             fish_q_model = NULL,
                             srv_q_model = NULL,
                             sigma_fish_q = 0,
                             sigma_srv_q = 0,
                             fish_q_rho = 0,
                             srv_q_rho = 0,
                             fish_q_rw_init_sigma = NA,
                             srv_q_rw_init_sigma = NA) {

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
      if(length(dim(x)) == 3 && !identical(as.numeric(dim(x)), as.numeric(c(dims, sim_list$n_sims))))
        stop("A per-replicate ", prefix, " catchability sigma or rho must be [n_regions, n_fleets, n_sims] = [", paste(c(dims, sim_list$n_sims), collapse = ", "), "].")
    }
    sim_list[[paste0(prefix, "_q_model")]] <- match(model, forms)
    sim_list[[paste0("sigma_", prefix, "_q")]] <- if(length(dim(sigma)) == 3) sigma else array(sigma, dim = dims)
    sim_list[[paste0(prefix, "_q_rho")]] <- if(length(dim(rho)) == 3) rho else array(rho, dim = dims)
    sim_list[[paste0(prefix, "_q_rw_init_sigma")]] <- if(is.null(init_sigma)) NA else init_sigma[1]

  } # end prefix loop

  # the conditioning years take catchability from the fit's own values, so no process error is drawn there
  n_cond <- as.integer(if(is.null(sim_list$n_cond_yrs)) 0 else sim_list$n_cond_yrs)
  if(isTRUE(n_cond >= sim_list$n_yrs) && any(c(sim_list$fish_q_model, sim_list$srv_q_model) > 1))
    stop("Every one of the ", sim_list$n_yrs, " operating model years is a conditioning year, where catchability ",
         "is read from the fit, so a catchability process error would never be drawn. Run the operating model ",
         "past the conditioning years, or leave the q models at 'none'.")

  return(sim_list)

} # end function

#' Split a fit's reported catchability into its mean and its deviations
#'
#' The reported catchability is \eqn{\exp(\ln q_{blk} + \epsilon)}. The mean is
#' the level a process error walks from, the deviations are what the
#' conditioning years reproduce, and an analytically solved fleet reads no
#' \code{ln_q} so its reported value is already its mean.
#'
#' @param rep_q Reported catchability \code{[region, year, fleet]}.
#' @param ln_q Log block catchability \code{[region, block, fleet]}.
#' @param q_blocks Block index \code{[region, year, fleet]}.
#' @param q_type Integer vector \code{[fleet]}, zero where catchability is
#'   estimated and non-zero where it is solved from the index.
#'
#' @return List of \code{q_mean} and \code{devs}, both
#'   \code{[region, year, fleet]}.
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
    for(r in 1:n_regions) q_mean[r,,f] <- exp(ln_q[r,q_blocks[r,,f],f])
  } # end f loop

  devs <- log(rep_q) - log(q_mean)
  devs[!is.finite(devs)] <- 0 # a fleet kept at zero catchability has no deviation to read

  return(list(q_mean = q_mean, devs = devs))

} # end function

#' Dont allow a catchability series the operating model cannot draw
#'
#' A dsem series given an sd of zero is solved out: it has no innovation of its
#' own, the objective works it out from its covariates, and the fitted
#' deviation parameter stays at zero. \code{\link{draw_dsem_sim}} draws the
#' unknown cells from the field's precision, which a series with no variance
#' has no finite entry in, so every cell it has to draw comes back \code{NaN}.
#'
#' Catchability is the only process a solved series is allowed on, since
#' \code{\link{Setup_Mod_DSEM}} refuses one everywhere else, and the
#' conditioning years are read from the fit rather than drawn. So the one case
#' with cells left to draw is a solved catchability series on an operating
#' model that runs past the conditioning period, and that is what this refuses.
#'
#' @param sim_list Simulation list, or the environment
#'   \code{\link{Setup_sim_env}} built from one.
#'
#' @return Nothing. Called for its refusal.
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
#' Called at the start of each replicate. Conditioning years keep the fit's own
#' deviations, a cell a dsem drew keeps that value, and every other year is this
#' replicate's own innovation, so a random walk or ar1 continues from the fit's
#' last deviation rather than restarting at zero. Each innovation scales the
#' standard normal \code{<prefix>_q_z[r, y, f, sim]} that \code{\link{Setup_sim_env}}
#' drew, or one drawn here on an environment it did not build.
#'
#' A fleet a dsem wrote for is drawn whatever its own \code{<prefix>_q_model}
#' says, so the series reaches catchability rather than an array nothing reads.
#'
#' A self test also stores \code{<prefix>_q_devs_est}, \code{[region, year,
#' fleet]}, TRUE where the fit estimates a deviation. A cell the fit keeps fixed
#' keeps the fit's value, and a walk or ar1 starts at the fleet's first
#' estimated year, as the penalty does. A walk whose first year the fit gives a
#' diffuse start (\code{<prefix>_q_rw_init_sigma}) keeps that year at the
#' replicate's own deviation and steps on from it.
#'
#' @param sim Replicate index.
#' @param sim_env Simulation environment.
#'
#' @return Nothing. \code{sim_env$fish_q} and \code{sim_env$srv_q} are scaled by
#'   the deviations and the deviations themselves are stored.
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
          dev_mu <- if(q_model[f] == 2 || y == first_est) 0 else if(q_model[f] == 3) devs[y - 1] else rho[r,f] * devs[y - 1]
          dev_sd <- if(q_model[f] == 4 && y == first_est) sigma[r,f] / sqrt(1 - rho[r,f]^2) else sigma[r,f] # an ar1 starts at its stationary spread
          z <- if(is.null(q_z)) stats::rnorm(1) else q_z[r,y,f,sim] # drawn here on an environment Setup_sim_env did not build
          devs[y] <- dev_mu + dev_sd * z
        } # end y loop

        sim_env[[devs_name]][r,,f,sim] <- devs
        sim_env[[q_name]][r,,f,sim] <- sim_env[[base_name]][r,,f,sim] * exp(devs)

      } # end r loop
    } # end f loop
  } # end prefix loop

  return(invisible(NULL))

} # end function
