# Operating model
#
# Self testing. Simulates from known parameters, fits back, and compares. simulation_data_to_SPoRC
# turns operating model output into the data and par lists fit_model expects.

#' Warn when the estimation and operating models start from different R0
#'
#' The operating model builds its initial age structure from the \code{R0} block in force
#' in year one, while the estimation model uses \code{R0_ref_block}. If the two differ, the
#' estimation model cannot reproduce the operating model's initial numbers at age, and a
#' self-test measures that gap rather than the feature being tested. Not needed under
#' \code{use_rinit = 1}.
#'
#' @param data Data list from the estimation model.
#' @param where Name of the calling function, for the message.
#'
#' @return \code{NULL}, invisibly. Called for the warning.
#'
#' @keywords internal
warn_R0_ref_block_om <- function(data, where) {

  if(is.null(data$R0_blocks) || isTRUE(data$use_rinit == 1)) return(invisible(NULL))
  ref <- if(is.null(data$R0_ref_block)) 1 else data$R0_ref_block
  yr1 <- unique(as.vector(data$R0_blocks[, 1, , drop = FALSE]))
  if(all(yr1 == ref)) return(invisible(NULL))
  warning(where, ": R0_ref_block is ", ref, " but year one sits in block ",
          paste(yr1, collapse = "/"), ". The operating model starts from the block in force at year one, ",
          "since that R0 both solves its equilibrium and generates its first year's recruitment, while ",
          "the estimation model initializes from the reference block. The two therefore start from ",
          "different numbers at age and the fit cannot recover the operating model. Set R0_ref_block to ",
          "the block covering year one, which is the default, or use_rinit = 1.")
  invisible(NULL)

} # end function

#' Stack one array per replicate
#'
#' @param parts List of arrays of the same shape, one per replicate.
#'
#' @return One array with replicates in the last dimension.
#'
#' @keywords internal
bind_sims <- function(parts) {
  part_dim <- dim(parts[[1]])
  if(is.null(part_dim)) part_dim <- length(parts[[1]])
  return(array(unlist(parts), dim = c(part_dim, length(parts))))
} # end function

#' Make the simulated data near perfect
#'
#' Sets every observation sd to \code{obs_sd} and every nonzero input sample size to
#' \code{iss}, including the population-specific and at-age data sources and the
#' estimated part of an index sd. Process error is left as is. A multivariate normal index
#' keeps its correlations at a marginal sd of \code{obs_sd}, and tag recaptures keep their
#' error.
#'
#' @param sim_list Simulation list after the \code{Setup_Sim_*} functions.
#' @param obs_sd Observation sd to use (default = \code{1e-3}).
#' @param iss Input sample size to use for every composition (default = \code{1e6}).
#'
#' @return \code{sim_list} with its observation error replaced.
#'
#' @keywords internal
make_data_perfect <- function(sim_list, obs_sd = 1e-3, iss = 1e6) {

  ln_sigma_names <- c("ln_sigmaC", "ln_sigmaC_pop", "ln_sigmaD", "ln_sigmaD_pop",
                      "ln_sigmaCAA", "ln_sigmaDAA", "ln_sigmaSrvIdxAA",
                      "ln_sigmaCAA_pop", "ln_sigmaDAA_pop", "ln_sigmaSrvIdxAA_pop",
                      "ln_sigmaFishIdx", "ln_sigmaFishIdx_pop", "ln_sigmaSrvIdx", "ln_sigmaSrvIdx_pop") # the last four are an index sd's estimated part
  se_names <- c("ObsFishIdx_SE", "ObsFishIdx_pop_SE", "ObsSrvIdx_SE", "ObsSrvIdx_pop_SE",
                "ObsCatchAA_SE", "ObsDiscardAA_SE", "ObsSrvIdxAA_SE",
                "ObsCatchAA_pop_SE", "ObsDiscardAA_pop_SE", "ObsSrvIdxAA_pop_SE", "dsem_cov_obs_sd")
  iss_names <- grep("^ISS_", names(sim_list), value = TRUE)

  # catch, discards and the at-age sources take their sd on the log scale
  for(ln_sigma_name in ln_sigma_names) {
    if(is.null(sim_list[[ln_sigma_name]])) next
    sim_list[[ln_sigma_name]][] <- log(obs_sd)
  } # end ln_sigma_name loop

  # the indices take theirs on the natural scale, and a year with no survey stays NA
  for(se_name in se_names) {
    if(is.null(sim_list[[se_name]])) next
    survey_se <- sim_list[[se_name]]
    survey_se[!is.na(survey_se)] <- obs_sd
    sim_list[[se_name]] <- survey_se
  } # end se_name loop

  # a multivariate normal index keeps its correlations, each cell at a marginal sd of obs_sd
  for(mvn_name in c("fish_idx_mvn", "srv_idx_mvn")) {
    for(f in seq_along(sim_list[[mvn_name]])) {
      mvn <- sim_list[[mvn_name]][[f]]
      if(is.null(mvn)) next
      if(!is.null(mvn$chol_lower)) mvn$chol_lower <- obs_sd * mvn$chol_lower / mvn$d # rows of the factor over each cell's sd
      mvn$d[] <- obs_sd
      mvn$d_mean <- obs_sd
      sim_list[[mvn_name]][[f]] <- mvn
    } # end f loop
  } # end mvn_name loop

  # an index with a cv is drawn from it instead
  if(!is.null(sim_list$FishIdx_CV)) sim_list$FishIdx_CV[!is.na(sim_list$FishIdx_CV)] <- obs_sd
  if(!is.null(sim_list$SrvIdx_CV)) sim_list$SrvIdx_CV[!is.na(sim_list$SrvIdx_CV)] <- obs_sd

  # a composition with no fish aged stays at zero, so only the ones with a sample change
  for(iss_name in iss_names) {
    if(is.null(sim_list[[iss_name]])) next
    sample_size <- sim_list[[iss_name]]
    sample_size[sample_size > 0] <- iss
    sim_list[[iss_name]] <- sample_size
  } # end iss_name loop

  return(sim_list)

} # end function

#' Fill failed replicates with NA
#'
#' A replicate that fails to refit becomes an \code{NA} array shaped like one that refit,
#' so the results keep their replicate dimension.
#'
#' @param x List with one result per replicate.
#'
#' @return \code{x} with failed replicates filled.
#'
#' @keywords internal
fill_failed_replicates <- function(x) {

  # a failed replicate is empty or a single NA
  failed <- rep(FALSE, length(x))
  for(i in seq_along(x)) {
    failed[i] <- length(x[[i]]) == 0 || (length(x[[i]]) == 1 && is.na(x[[i]]))
  } # end i loop
  if(!any(failed) || all(failed)) return(x)

  # shape of a replicate that did refit
  template <- x[[which(!failed)[1]]]
  template_dim <- dim(template)
  if(is.null(template_dim)) template_dim <- length(template)

  # fill in failed replicates
  for(i in which(failed)) {
    x[[i]] <- array(NA, dim = template_dim)
  } # end i loop

  return(x)

} # end fill_failed_replicates

#' Set the priors for self-test refits
#'
#' Prior means are not redrawn with the observations, so a prior the fit sits away from
#' pulls every replicate back toward it. This sets the refit priors following
#' \code{prior_means}:
#' \itemize{
#'   \item \code{"assessment"}: Priors as given in the assessment
#'   \item \code{"truth"}: The mean of each catchability, natural mortality, steepness, R0
#'     and selectivity prior is moved to the replicate's true value, with its sd kept. The
#'     mode of each Dirichlet (movement, recruitment apportionment) and mean and sd beta
#'     (stray rate, tag reporting rate) is moved there, with its concentration kept (see
#'     \code{\link{dirichlet_mode_at}} and \code{\link{beta_mode_at}})
#'   \item \code{"off"}: All priors turned off, which leaves a parameter that only a prior
#'     identifies unidentified
#' }
#' A Dirichlet or beta with no interior mode is left as given, as is the symmetric beta on
#' the tag reporting rate. Under \code{prior_jacobian = 1}, the prior together with its
#' Jacobian has no gradient at the true value.
#'
#' @param data Data list from the fitted model.
#' @param prior_means \code{"assessment"}, \code{"truth"} or \code{"off"}.
#' @param pars Parameter list the replicate was simulated from.
#' @param rep Report list the replicate was simulated from.
#'
#' @return \code{data} with its priors set.
#'
#' @keywords internal
self_test_priors <- function(data, prior_means, pars, rep) {

  if(prior_means == "assessment") return(data)

  if(prior_means == "off") {
    prior_flags <- c("Use_fish_q_prior", "Use_srv_q_prior", "Use_M_prior", "Use_h_prior", "use_r0_prior",
                     "Use_fish_selex_prior", "Use_srv_selex_prior", "Use_ret_selex_prior", "Use_Movement_Prior",
                     "use_conv_tag_fishrep_prior", "use_rec_region_prop_prior", "use_rec_seas_prop_prior", "use_rec_pop_prop_prior", "use_stray_rate_prior")
    for(flag in intersect(prior_flags, names(data))) {
      data[[flag]][] <- 0
    } # end flag loop
    return(data)
  }

  # with prior_jacobian on, a natural-scale prior peaks elsewhere on the estimated scale, so each is centered to match
  prior_jacobian <- as.numeric(isTRUE(data$prior_jacobian == 1))

  # catchability, normal on log q with its mean on the natural scale
  for(prefix in c("fish", "srv")) {
    if(!isTRUE(any(data[[paste0("Use_", prefix, "_q_prior")]] == 1))) next
    q_prior <- data[[paste0(prefix, "_q_prior")]]
    ln_q <- pars[[paste0("ln_", prefix, "_q")]]
    for(i in seq_len(nrow(q_prior))) {
      q_prior$mu[i] <- exp(ln_q[q_prior$region[i], q_prior$block[i], q_prior$fleet[i]])
    } # end i loop
    data[[paste0(prefix, "_q_prior")]] <- q_prior
  } # end prefix loop

  # natural mortality, read by block number as the prior is
  if(isTRUE(any(data$Use_M_prior == 1))) {
    n_blks <- dim(pars$ln_M)
    if(length(n_blks) == 5) n_blks <- c(n_blks[1:3], 1, n_blks[4:5]) # ln_M from before seasons, one season block
    blk_pos <- array(seq_along(pars$ln_M), dim = n_blks) # position of each block in ln_M
    for(i in seq_len(nrow(data$M_prior))) {
      seas <- if(is.null(data$M_prior$seasblk)) 1 else data$M_prior$seasblk[i]
      M_idx <- blk_pos[data$M_prior$popblk[i], data$M_prior$regionblk[i], data$M_prior$yearblk[i], seas, data$M_prior$ageblk[i], data$M_prior$sexblk[i]]
      data$M_prior$mu[i] <- exp(pars$ln_M[M_idx])
    } # end i loop
  }

  # steepness and R0, both with their means on the natural scale
  if(isTRUE(any(data$Use_h_prior == 1))) {
    for(i in seq_len(nrow(data$h_prior))) {
      data$h_prior$mu[i] <- rep$h_trans[data$h_prior$pop[i], data$h_prior$region[i]]
    } # end i loop
  }
  if(isTRUE(any(data$use_r0_prior == 1))) {
    for(i in seq_len(nrow(data$r0_prior))) {
      data$r0_prior$mu[i] <- rep$R0[data$r0_prior$pop[i]]
    } # end i loop
  }

  # selectivity, a parameter on the log scale or the selectivity in the first year of its block
  for(prefix in c("fish", "srv", "ret")) {
    if(!isTRUE(any(data[[paste0("Use_", prefix, "_selex_prior")]] == 1))) next
    selex_prior <- data[[paste0(prefix, "_selex_prior")]]
    row_type <- if(is.null(selex_prior$type)) rep("par", nrow(selex_prior)) else selex_prior$type
    for(i in seq_len(nrow(selex_prior))) {
      r <- selex_prior$region[i]
      p <- selex_prior$par[i]
      b <- selex_prior$block[i]
      s <- selex_prior$sex[i]
      f <- selex_prior$fleet[i]
      if(row_type[i] == "value") {
        y <- min(which(data[[paste0(prefix, "_sel_blocks")]][r,,f] == b))
        if(data[[paste0(prefix, "_selex_type")]] == 0) {
          selex_prior$mu[i] <- rep[[paste0(prefix, "_sel")]][1,r,y,1,p,s,f] # selectivity at age
        } else {
          selex_prior$mu[i] <- rep[[paste0(prefix, "_sel_l")]][r,y,p,s,f] # selectivity at length
        }
      } else {
        selex_prior$mu[i] <- exp(pars[[paste0(prefix, "_fixed_sel_pars")]][r,p,b,s,f])
        # with its jacobian a par_normal row peaks above mu on the log scale, so mu sits sd^2 / value below the value
        if(prior_jacobian == 1 && row_type[i] == "par_normal") selex_prior$mu[i] <- selex_prior$mu[i] - selex_prior$sd[i]^2 / selex_prior$mu[i]
      }
    } # end i loop
    data[[paste0(prefix, "_selex_prior")]] <- selex_prior
  } # end prefix loop

  # movement, a Dirichlet on the annual fractions out of a region
  if(isTRUE(data$Use_Movement_Prior == 1) && !is.null(data$Movement_prior)) {
    move_prior <- data$Movement_prior
    # each season one step unless it is split
    if(is.null(rep$Mrate_step) || is.null(data$move_step_dat)) {
      fit_steps <- list(seas = seq_len(data$n_seas), len = rep(1, data$n_seas), Mrate = rep$Mrate)
    } else {
      fit_steps <- list(seas = data$move_step_dat$seas, len = data$move_step_dat$len, Mrate = rep$Mrate_step)
    }
    for(i in seq_len(nrow(move_prior))) {
      p <- move_prior$pop[i]
      r_from <- move_prior$region_from[i]
      y <- move_prior$year[i]
      seas <- move_prior$seas[i]
      a <- move_prior$age[i]
      s <- move_prior$sex[i]
      if(is.null(rep$Mrate)) {
        frac <- rep$Movement[p,r_from,,y,seas,a,s]
        move_jacobian <- prior_jacobian
      } else {
        step_idx <- which(fit_steps$seas == seas) # the season's steps
        frac <- ctmc_year_fractions(fit_steps$Mrate[p,,,y,step_idx,a,s], fit_steps$len[step_idx])[r_from,] # annual fractions out of the region
        move_jacobian <- 0 # CTMC gets no jacobian
      }
      move_prior$alpha[[i]] <- dirichlet_mode_at(move_prior$alpha[[i]], frac, prior_jacobian = move_jacobian)
    } # end i loop
    data$Movement_prior <- move_prior
  }

  # recruitment apportionment over regions, and over the seasons the penalty reads
  if(isTRUE(data$use_rec_region_prop_prior == 1) && !is.null(data$rec_region_prop_prior)) {
    for(i in seq_len(nrow(data$rec_region_prop_prior))) {
      p <- data$rec_region_prop_prior$pop[i]
      alpha <- data$rec_region_prop_prior$alpha[[i]]
      data$rec_region_prop_prior$alpha[[i]] <- dirichlet_mode_at(alpha, rep$rec_region_prop[p,], prior_jacobian = prior_jacobian)
    } # end i loop
  }
  if(isTRUE(data$use_rec_seas_prop_prior == 1) && isTRUE(data$use_fixed_rec_seas_prop == 0) && !is.null(data$rec_seas_prop_prior)) {
    if(isTRUE(data$rec_lag == 0) && isTRUE(data$spawn_seas > 1)) {
      seas_read <- data$spawn_seas:data$n_seas
    } else {
      seas_read <- seq_len(data$n_seas)
    }
    base_rec_seas_prop <- rep$rec_seas_prop
    if(get_rec_prop_model_name(data$rec_seas_prop_model) != "none") base_rec_seas_prop <- rep$base_rec_seas_prop # the prior is on the proportions before any deviations
    for(i in seq_len(nrow(data$rec_seas_prop_prior))) {
      p <- data$rec_seas_prop_prior$pop[i]
      alpha <- data$rec_seas_prop_prior$alpha[[i]]
      data$rec_seas_prop_prior$alpha[[i]] <- dirichlet_mode_at(alpha, base_rec_seas_prop[p,seas_read], prior_jacobian = prior_jacobian)
    } # end i loop
  }

  # recruitment apportionment over populations
  if(isTRUE(data$use_rec_pop_prop_prior == 1)) {
    base_rec_pop_prop <- rep$rec_pop_prop
    if(get_rec_prop_model_name(data$rec_pop_prop_model) != "none") base_rec_pop_prop <- rep$base_rec_pop_prop # before any deviations
    data$rec_pop_prop_prior <- dirichlet_mode_at(data$rec_pop_prop_prior, base_rec_pop_prop, prior_jacobian = prior_jacobian)
  }

  # the stray rate and the tag reporting rate, each a mean and sd beta on the rate the penalty reads
  if(isTRUE(data$use_stray_rate_prior == 1) && !is.null(data$stray_rate_prior)) {
    for(i in seq_len(nrow(data$stray_rate_prior))) {
      stray <- 1e-4 + (1 - 2 * 1e-4) * stats::plogis(pars$stray_rate_pars[data$stray_rate_prior$pop[i], data$stray_rate_prior$block[i]])
      moved <- beta_mode_at(data$stray_rate_prior$mu[i], data$stray_rate_prior$sd[i], stray, prior_jacobian = prior_jacobian)
      data$stray_rate_prior$mu[i] <- moved[1]
      data$stray_rate_prior$sd[i] <- moved[2]
    } # end i loop
  }
  if(isTRUE(data$use_conv_tag_fishrep_prior == 1) && !is.null(data$conv_tag_fishrep_prior)) {
    tag_prior <- data$conv_tag_fishrep_prior
    for(i in which(tag_prior$type == 1)) {
      reporting <- stats::plogis(pars$conv_tag_fish_reporting_pars[tag_prior$region[i], tag_prior$block[i], tag_prior$fleet[i]])
      moved <- beta_mode_at(tag_prior$mu[i], tag_prior$sd[i], reporting, prior_jacobian = prior_jacobian)
      tag_prior$mu[i] <- moved[1]
      tag_prior$sd[i] <- moved[2]
    } # end i loop
    data$conv_tag_fishrep_prior <- tag_prior
  }

  return(data)

} # end self_test_priors

#' Move a Dirichlet prior so its mode is at given fractions
#'
#' The concentration (\code{sum(alpha)}) is kept. A Dirichlet with no interior mode
#' (concentration at or below the number of cells) is returned as given.
#'
#' @param alpha Concentration vector.
#' @param frac Fractions summing to one, the same length as \code{alpha}.
#' @param prior_jacobian Whether the fit adds the Jacobian of the multinomial logit to the
#'   prior (default = \code{0}). Under \code{1}, the mean rather than the mode is moved to
#'   \code{frac}.
#'
#' @return The moved \code{alpha}.
#'
#' @keywords internal
dirichlet_mode_at <- function(alpha, frac, prior_jacobian = 0) {
  if(prior_jacobian == 1) return(sum(alpha) * frac) # mean at frac, concentration kept
  if(sum(alpha) <= length(alpha)) return(alpha)
  return(1 + (sum(alpha) - length(alpha)) * frac)
} # end function

#' Move a mean and sd beta prior so its mode is at a given value
#'
#' The concentration \code{mu * (1 - mu) / sd^2 - 1} is kept, and the mean and sd are
#' recovered as in \code{\link{get_tagrep_prior}}. A beta with no interior mode
#' (concentration at or below two) is returned as given.
#'
#' @param mu Prior mean, natural scale.
#' @param sd Prior sd, natural scale.
#' @param x Value in (0, 1) to move the mode to.
#' @param prior_jacobian Whether the fit adds the Jacobian of the logit to the prior
#'   (default = \code{0}). Under \code{1}, the mean rather than the mode is moved to
#'   \code{x}.
#'
#' @return The moved \code{c(mu, sd)}.
#'
#' @keywords internal
beta_mode_at <- function(mu, sd, x, prior_jacobian = 0) {
  conc <- mu * (1 - mu) / sd^2 - 1
  if(prior_jacobian == 1) return(c(x, sqrt(x * (1 - x) / (conc + 1)))) # mean at x, concentration kept
  if(conc <= 2) return(c(mu, sd))
  mu_new <- (1 + (conc - 2) * x) / conc
  return(c(mu_new, sqrt(mu_new * (1 - mu_new) / (conc + 1))))
} # end function

#' True value of a reported quantity or parameter for one replicate
#'
#' Uses the operating model's value where it holds the quantity under the same name, with
#' replicates in the last dimension, so each replicate is compared with what it was
#' simulated from. Otherwise the fit's value is used. If the fit's array is longer along
#' one dimension (e.g., a projection year), the operating model fills the leading part and
#' the fit the rest. If the operating model's is longer, it is cut to the fit's length.
#'
#' @param om_arr Operating model array, or \code{NULL}.
#' @param fit_arr Value from the fit, or the replicate's draw under a joint self-test.
#' @param sim Replicate index.
#' @param n_sims Number of replicates, which must be the last dimension of \code{om_arr}.
#'
#' @return \code{fit_arr} with the operating model's values filled in.
#'
#' @keywords internal
om_truth <- function(om_arr, fit_arr, sim, n_sims) {

  om_dim <- dim(om_arr)
  n_om <- length(om_dim)
  fit_dim <- if(is.null(dim(fit_arr))) length(fit_arr) else dim(fit_arr)
  if(is.null(om_dim) || is.null(fit_arr) || om_dim[n_om] != n_sims || length(fit_dim) != n_om - 1) return(fit_arr)

  rep_dim <- om_dim[-n_om] # one replicate's shape
  replicate_cells <- array(om_arr[slice.index(om_arr, n_om) == sim], dim = rep_dim)
  if(all(fit_dim == rep_dim)) return(array(replicate_cells, dim = fit_dim))

  # one array runs longer along one dim, the operating model's leading part when it is the longer one
  longer <- which(fit_dim != rep_dim)
  if(length(longer) != 1) return(fit_arr)
  if(fit_dim[longer] < rep_dim[longer]) {
    replicate_arr <- array(replicate_cells, dim = rep_dim)
    return(array(replicate_arr[slice.index(replicate_arr, longer) <= fit_dim[longer]], dim = fit_dim))
  }

  # otherwise the fit's array runs longer, and the operating model fills its leading part
  truth <- array(fit_arr, dim = fit_dim)
  truth[slice.index(truth, longer) <= rep_dim[longer]] <- replicate_cells
  return(truth)

} # end om_truth

#' Seasons the fit holds its year totals in
#'
#' For each data source reported once a year, gets the season flagged in the fit's
#' \code{Use} array in each year, which is where the operating model draws that year's
#' total (\code{seas_agg_slot} in \code{\link{Setup_Sim_Fishing}} and
#' \code{\link{Setup_Sim_Survey}}). Years with no observation use season 1, and years past
#' the fit repeat the last fitted year.
#'
#' @param data Data list from the fitted model.
#' @param n_yrs Number of years in the operating model.
#' @param platform \code{"fish"} or \code{"srv"}.
#'
#' @return Named list of integer matrices \code{[n_yrs x n_fleets]}, one per data source
#'   with a fleet reported once a year.
#'
#' @keywords internal
seas_agg_slot_list <- function(data, n_yrs, platform) {

  # every data source that can be a year total
  if(platform == "fish") {
    data_names <- c("Catch", "Catch_pop", "Discard", "Discard_pop", "FishIdx", "FishIdx_pop",
                                           "FishAgeComps", "FishLenComps", "FishAgeComps_pop", "FishLenComps_pop",
                                           "FishAgeComps_discard", "FishLenComps_discard",
                                           "FishAgeComps_discard_pop", "FishLenComps_discard_pop")
  } else {
    data_names <- c("SrvIdx", "SrvIdx_pop", "SrvAgeComps", "SrvLenComps", "SrvAgeComps_pop", "SrvLenComps_pop")
  }
  n_fleets <- if(platform == "fish") data$n_fish_fleets else data$n_srv_fleets
  slots <- list()

  for(data_name in data_names) {

    seas_agg <- data[[paste0(data_name, "_seas_Type")]]
    use <- data[[paste0("Use", data_name)]]
    if(is.null(seas_agg) || is.null(use) || !any(seas_agg == 1)) next
    pop_source <- grepl("_pop$", data_name) # population leads the use array
    n_fit_yrs <- dim(use)[if(pop_source) 3 else 2]
    slot <- matrix(1, nrow = n_yrs, ncol = n_fleets) # season one unless the fit says otherwise

    # season the fit puts the fleet's year total in
    for(f in which(seas_agg == 1)) {
      for(y in seq_len(n_yrs)) {

        y_fit <- min(y, n_fit_yrs) # past the fit, the last fitted year
        if(pop_source) {
          season_on <- apply(use[,,y_fit,,f,drop = FALSE] == 1, 4, any)
        } else {
          season_on <- apply(use[,y_fit,,f,drop = FALSE] == 1, 3, any)
        }
        seasons <- which(season_on)
        if(length(seasons) > 1) {
          stop("Use", data_name, " puts fleet ", f, "'s year total for year ", y_fit, " in seasons ",
               paste(seasons, collapse = " and "), " across its regions or populations. The operating model ",
               "draws a fleet's year total into one season, so put every region's and population's in the same one.")
        }
        if(length(seasons) == 1) slot[y,f] <- seasons

      } # end y loop
    } # end f loop

    slots[[data_name]] <- slot

  } # end data_name loop

  return(slots)

} # end seas_agg_slot_list

#' Parameters each replicate's operating model is run with
#'
#' Under \code{"conditional"}, every replicate uses the fitted parameters, so only the data
#' change. Under \code{"joint"}, each replicate's parameters are drawn from the joint
#' precision at the fitted parameter vector, so each replicate has its own truth. A fit with
#' no random effects uses the inverse of the fixed effect covariance instead.
#'
#' @param sim_type \code{"conditional"} or \code{"joint"}.
#' @param n_sims Number of replicates.
#' @param fit_rep Report list from the fitted model.
#' @param parameters Parameter list the model was built with.
#' @param mapping Mapping list the model was built with.
#' @param sd_rep \code{sdreport} object from the fitted model.
#' @param random Character vector of random effects.
#' @param obj Fitted model object, only needed under \code{"joint"}.
#'
#' @return List with \code{reps} and \code{pars} (one per replicate) and \code{fit_pars}
#'   (the fitted parameters).
#'
#' @keywords internal
sim_draw_views <- function(sim_type, n_sims, fit_rep, parameters, mapping, sd_rep, random, obj) {

  # get fitted pars
  fit_pars <- get_optim_param_list(parameters, mapping, sd_rep, random)

  # conditional sims
  if(sim_type == "conditional")  return(list(reps = rep(list(fit_rep), n_sims), pars = rep(list(fit_pars), n_sims), fit_pars = fit_pars))
  if(is.null(obj)) stop("simulation_self_test: sim_type = 'joint' draws at the fitted parameter vector, so pass obj = the fitted object.")

  # joint sims
  prec <- sd_rep$jointPrecision
  if(is.null(prec)) {
    # sdreport only assembles a joint precision when the fit has random effects. without them the
    # joint distribution is the fixed effects on their own, whose precision is the inverse covariance
    if(length(obj$env$random) > 0) {
      stop("simulation_self_test: sim_type = 'joint' needs sd_rep$jointPrecision, so call RTMB::sdreport(obj, getJointPrecision = TRUE).")
    }
    prec <- solve(sd_rep$cov.fixed)
  }

  # make draws
  draws <- rmvnorm_prec(obj$env$last.par.best, prec, n_sims = n_sims)

  # get report and parameters at each draw
  reps <- vector("list", n_sims)
  pars <- vector("list", n_sims)
  for(i in seq_len(n_sims)) {
    reps[[i]] <- obj$report(draws[,i])
    pars[[i]] <- obj$env$parList(par = draws[,i]) # name the argument, the bare first one is fixed effects only
  } # end i loop

  return(list(reps = reps, pars = pars, fit_pars = fit_pars))

} # end function

#' Data and parameters for one replicate's refit
#'
#' The fit's data with replicate \code{i}'s simulated observations, priors set by
#' \code{\link{self_test_priors}}, data weights set to 1 and observation error set to what
#' the operating model used. Used by both the sequential and parallel runs of
#' \code{\link{simulation_self_test}}.
#'
#' @param i Replicate index.
#' @param data Data list from the fitted model.
#' @param parameters Parameter list from the fitted model.
#' @param prior_means Where the refit's priors are centered, as in
#'   \code{\link{simulation_self_test}}.
#' @param views Each replicate's report and parameters, from \code{\link{sim_draw_views}}.
#' @param sim_obj Simulated data from \code{\link{Simulate_Pop_Static}}.
#' @param sim_list Simulation list the operating model was run from.
#'
#' @return List with \code{data} and \code{pars} for \code{\link{fit_model}}.
#'
#' @keywords internal
self_test_refit_inputs <- function(i, data, parameters, prior_means, views, sim_obj, sim_list) {

  # the fit's data and parameters, with this replicate's priors
  tmp_data <- self_test_priors(data, prior_means, views$pars[[i]], views$reps[[i]])
  tmp_pars <- parameters
  tmp_data$ObsFishIdx <- array(sim_obj$ObsFishIdx[,,,,i], dim = dim(tmp_data$ObsFishIdx))
  tmp_data$ObsSrvIdx <- array(sim_obj$ObsSrvIdx[,,,,i], dim = dim(tmp_data$ObsSrvIdx))
  tmp_data$ObsCatch <- array(sim_obj$ObsCatch[,,,,i], dim = dim(tmp_data$ObsCatch))
  tmp_data$ObsCatch[is.na(data$ObsCatch)] <- NA # a catch the fit had missing stays missing, which keeps its fleet fishing
  tmp_data$ObsFishAgeComps <- array(sim_obj$ObsFishAgeComps[,,,,,,i], dim = dim(tmp_data$ObsFishAgeComps))
  tmp_data$ObsSrvAgeComps  <- array(sim_obj$ObsSrvAgeComps[,,,,,,i], dim = dim(tmp_data$ObsSrvAgeComps))
  if(tmp_data$fit_lengths != 0) {
    tmp_data$ObsFishLenComps <- array(sim_obj$ObsFishLenComps[,,,,,,i], dim = dim(tmp_data$ObsFishLenComps))
    tmp_data$ObsSrvLenComps  <- array(sim_obj$ObsSrvLenComps[,,,,,,i], dim = dim(tmp_data$ObsSrvLenComps))
  }

  # population-specific observations
  if(any(tmp_data$UseFishIdx_pop == 1)) {
    tmp_data$ObsFishIdx_pop <- array(sim_obj$ObsFishIdx_pop[,,,,,i], dim = dim(tmp_data$ObsFishIdx_pop))
  }
  if(any(tmp_data$UseSrvIdx_pop == 1)) {
    tmp_data$ObsSrvIdx_pop <- array(sim_obj$ObsSrvIdx_pop[,,,,,i], dim = dim(tmp_data$ObsSrvIdx_pop))
  }
  if(any(tmp_data$UseFishAgeComps_pop == 1)) {
    tmp_data$ObsFishAgeComps_pop <- array(sim_obj$ObsFishAgeComps_pop[,,,,,,,i], dim = dim(tmp_data$ObsFishAgeComps_pop))
  }
  if(any(tmp_data$UseSrvAgeComps_pop == 1)) {
    tmp_data$ObsSrvAgeComps_pop <- array(sim_obj$ObsSrvAgeComps_pop[,,,,,,,i], dim = dim(tmp_data$ObsSrvAgeComps_pop))
  }
  if(tmp_data$fit_lengths != 0) {
    if(any(tmp_data$UseFishLenComps_pop == 1)) {
      tmp_data$ObsFishLenComps_pop <- array(sim_obj$ObsFishLenComps_pop[,,,,,,,i], dim = dim(tmp_data$ObsFishLenComps_pop))
    }
    if(any(tmp_data$UseSrvLenComps_pop == 1)) {
      tmp_data$ObsSrvLenComps_pop <- array(sim_obj$ObsSrvLenComps_pop[,,,,,,,i], dim = dim(tmp_data$ObsSrvLenComps_pop))
    }
  }
  if(any(tmp_data$UseCatch_pop == 1)) {
    tmp_data$ObsCatch_pop <- array(sim_obj$ObsCatch_pop[,,,,,i], dim = dim(tmp_data$ObsCatch_pop))
  }

  # set up discarding stuff
  if(any(tmp_data$UseDiscard == 1)) {
    tmp_data$ObsDiscard <- array(sim_obj$ObsDiscard[,,,,i], dim = dim(tmp_data$ObsDiscard))
  }
  if(any(tmp_data$UseDiscard_pop == 1)) {
    tmp_data$ObsDiscard_pop <- array(sim_obj$ObsDiscard_pop[,,,,,i], dim = dim(tmp_data$ObsDiscard_pop))
  }
  if(any(tmp_data$UseFishAgeComps_discard == 1)) {
    tmp_data$ObsFishAgeComps_discard <- array(sim_obj$ObsFishAgeComps_discard[,,,,,,i], dim = dim(tmp_data$ObsFishAgeComps_discard))
  }
  if(tmp_data$fit_lengths != 0) {
    if(any(tmp_data$UseFishLenComps_discard == 1)) {
      tmp_data$ObsFishLenComps_discard <- array(sim_obj$ObsFishLenComps_discard[,,,,,,i], dim = dim(tmp_data$ObsFishLenComps_discard))
    }
  }
  if(any(tmp_data$UseFishAgeComps_discard_pop == 1)) {
    tmp_data$ObsFishAgeComps_discard_pop <- array(sim_obj$ObsFishAgeComps_discard_pop[,,,,,,,i], dim = dim(tmp_data$ObsFishAgeComps_discard_pop))
  }
  if(tmp_data$fit_lengths != 0) {
    if(any(tmp_data$UseFishLenComps_discard_pop == 1)) {
      tmp_data$ObsFishLenComps_discard_pop <- array(sim_obj$ObsFishLenComps_discard_pop[,,,,,,,i], dim = dim(tmp_data$ObsFishLenComps_discard_pop))
    }
  }

  # setup tagging data stuff if tagging is done
  if(any(tmp_data$use_conv_fish_tagging == 1)) {
    tmp_data$conv_tagged_fish <- array(sim_obj$conv_tagged_fish[,,,,i], dim = dim(tmp_data$conv_tagged_fish))
    tmp_data$obs_conv_tag_fish_recap <- array(sim_obj$obs_conv_tag_fish_recap[,,,,,,,,i], dim = dim(tmp_data$obs_conv_tag_fish_recap))
    tmp_data$conv_tag_release_indicator <- sim_obj$conv_tag_release_indicator
  }

  # reset weights
  # the data weights go to one, the operating model having drawn at the error they imply; the penalty weights
  # (Wt_Rec, Wt_Init_Rec, Wt_F, Wt_D, *_pe_wt) stay, the operating model having drawn from the weighted penalty's density
  tmp_data$Wt_Tagging <- 1
  tmp_data$Wt_Catch[] <- 1
  tmp_data$Wt_Discard[] <- 1
  tmp_data$Wt_FishAgeComps[] <- 1
  tmp_data$Wt_FishAgeComps_discard[] <- 1
  tmp_data$Wt_FishIdx[] <- 1
  tmp_data$Wt_FishLenComps[] <- 1
  tmp_data$Wt_FishLenComps_discard[] <- 1
  tmp_data$Wt_SrvAgeComps[] <- 1
  tmp_data$Wt_SrvIdx[] <- 1
  tmp_data$Wt_SrvLenComps[] <- 1
  tmp_data$Wt_Catch_pop[] <- 1
  tmp_data$Wt_Discard_pop[] <- 1
  tmp_data$Wt_FishIdx_pop[] <- 1
  tmp_data$Wt_SrvIdx_pop[] <- 1
  tmp_data$Wt_FishAgeComps_pop[] <- 1
  tmp_data$Wt_FishAgeComps_discard_pop[] <- 1
  tmp_data$Wt_SrvAgeComps_pop[] <- 1
  tmp_data$Wt_FishLenComps_pop[] <- 1
  tmp_data$Wt_FishLenComps_discard_pop[] <- 1
  tmp_data$Wt_SrvLenComps_pop[] <- 1

  # input simulated uncertainty
  tmp_pars$ln_sigmaC[] <- sim_list$ln_sigmaC
  tmp_pars$ln_sigmaC_pop[] <- sim_list$ln_sigmaC_pop
  tmp_pars$ln_sigmaD[] <- sim_list$ln_sigmaD
  tmp_pars$ln_sigmaD_pop[] <- sim_list$ln_sigmaD_pop
  tmp_data$ObsFishIdx_SE[] <- sim_list$ObsFishIdx_SE
  tmp_data$ObsSrvIdx_SE[] <- sim_list$ObsSrvIdx_SE
  # only a data source the model fits takes the draws, so an unused one keeps its own shape
  if(!is.null(tmp_data$ObsCatchAA) && !is.null(sim_obj$ObsCatchAA) && any(tmp_data$UseCatchAA == 1)) {
    tmp_data$ObsCatchAA[] <- sim_obj$ObsCatchAA[,,,,,,i]
  }
  if(!is.null(tmp_data$ObsDiscardAA) && !is.null(sim_obj$ObsDiscardAA) && any(tmp_data$UseDiscardAA == 1)) {
    tmp_data$ObsDiscardAA[] <- sim_obj$ObsDiscardAA[,,,,,,i]
  }
  if(!is.null(tmp_data$ObsSrvIdxAA) && !is.null(sim_obj$ObsSrvIdxAA) && any(tmp_data$UseSrvIdxAA == 1)) {
    tmp_data$ObsSrvIdxAA[] <- sim_obj$ObsSrvIdxAA[,,,,,,i]
  }
  # population-specific at-age data sources, wherever the fit observes them
  for(name in c("CatchAA_pop", "DiscardAA_pop", "SrvIdxAA_pop")) {
    if(is.null(tmp_data[[paste0("Obs", name)]]) || !any(tmp_data[[paste0("Use", name)]] == 1)) next
    tmp_data[[paste0("Obs", name)]][] <- sim_obj[[paste0("Obs", name)]][,,,,,,,i]
  } # end name loop
  if(!is.null(tmp_pars$ln_sigmaCAA)) tmp_pars$ln_sigmaCAA[] <- parameters$ln_sigmaCAA
  if(!is.null(tmp_pars$ln_sigmaSrvIdxAA)) tmp_pars$ln_sigmaSrvIdxAA[] <- parameters$ln_sigmaSrvIdxAA
  if(!is.null(tmp_pars$ln_sigmaFishIdx)) tmp_pars$ln_sigmaFishIdx[] <- parameters$ln_sigmaFishIdx
  if(!is.null(tmp_pars$ln_sigmaSrvIdx)) tmp_pars$ln_sigmaSrvIdx[] <- parameters$ln_sigmaSrvIdx
  tmp_data$ISS_FishAgeComps[] <- sim_list$ISS_FishAgeComps[,,,,,i]
  tmp_data$ISS_FishLenComps[] <- sim_list$ISS_FishLenComps[,,,,,i]
  if(any(tmp_data$UseFishAgeComps_discard == 1)) tmp_data$ISS_FishAgeComps_discard[] <- sim_list$ISS_FishAgeComps_discard[,,,,,i]
  if(any(tmp_data$UseFishLenComps_discard == 1)) tmp_data$ISS_FishLenComps_discard[] <- sim_list$ISS_FishLenComps_discard[,,,,,i]
  tmp_data$ISS_SrvAgeComps[] <- sim_list$ISS_SrvAgeComps[,,,,,i]
  tmp_data$ISS_SrvLenComps[] <- sim_list$ISS_SrvLenComps[,,,,,i]
  if(any(tmp_data$UseFishIdx_pop == 1)) tmp_data$ObsFishIdx_pop_SE[] <- sim_list$ObsFishIdx_pop_SE
  if(any(tmp_data$UseSrvIdx_pop == 1)) tmp_data$ObsSrvIdx_pop_SE[] <- sim_list$ObsSrvIdx_pop_SE
  if(any(tmp_data$UseFishAgeComps_pop == 1)) tmp_data$ISS_FishAgeComps_pop[] <- sim_list$ISS_FishAgeComps_pop[,,,,,,i]
  if(any(tmp_data$UseFishLenComps_pop == 1)) tmp_data$ISS_FishLenComps_pop[] <- sim_list$ISS_FishLenComps_pop[,,,,,,i]
  if(any(tmp_data$UseSrvAgeComps_pop == 1)) tmp_data$ISS_SrvAgeComps_pop[] <- sim_list$ISS_SrvAgeComps_pop[,,,,,,i]
  if(any(tmp_data$UseSrvLenComps_pop == 1)) tmp_data$ISS_SrvLenComps_pop[] <- sim_list$ISS_SrvLenComps_pop[,,,,,,i]
  if(any(tmp_data$UseFishAgeComps_discard_pop == 1)) {
    tmp_data$ISS_FishAgeComps_discard_pop[] <- sim_list$ISS_FishAgeComps_discard_pop[,,,,,,i]
  }
  if(any(tmp_data$UseFishLenComps_discard_pop == 1)) {
    tmp_data$ISS_FishLenComps_discard_pop[] <- sim_list$ISS_FishLenComps_discard_pop[,,,,,,i]
  }

  # conditional age-at-length observations
  if(!is.null(tmp_data$UseFish_caal) && any(tmp_data$UseFish_caal == 1)) {
    tmp_data$ObsFish_caal <- array(sim_obj$ObsFish_caal[,,,,,,,i], dim = dim(tmp_data$ObsFish_caal))
    tmp_data$ISS_Fish_caal[] <- sim_list$ISS_Fish_caal[,,,,,,i]
    tmp_data$Wt_Fish_caal[] <- 1
  }
  if(!is.null(tmp_data$UseSrv_caal) && any(tmp_data$UseSrv_caal == 1)) {
    tmp_data$ObsSrv_caal <- array(sim_obj$ObsSrv_caal[,,,,,,,i], dim = dim(tmp_data$ObsSrv_caal))
    tmp_data$ISS_Srv_caal[] <- sim_list$ISS_Srv_caal[,,,,,,i]
    tmp_data$Wt_Srv_caal[] <- 1
  }

  # dsem covariates
  if(!is.null(tmp_data$dsem_model)) {
    tmp_data$dsem_cov_obs <- array(sim_obj$dsem_cov_obs_sim[,,i], dim = dim(tmp_data$dsem_cov_obs))
    for(k in seq_along(tmp_data$dsem_cov_var_idx)) {
      if(tmp_data$dsem_cov_family[k] != 0) next
      seen <- !is.na(tmp_data$dsem_cov_obs[,k])
      tmp_pars$dsem_x[seen,tmp_data$dsem_cov_var_idx[k]] <- tmp_data$dsem_cov_obs[seen,k]
    } # end k loop
  }

  # turn off use flags for blocks the simulated data leave empty in the fitted bins
  tmp_data <- resync_fitted_blocks(tmp_data)

  return(list(data = tmp_data, pars = tmp_pars))

} # end self_test_refit_inputs

#' Conduct a simulation self-test
#'
#' Runs a self-test of a fitted RTMB model by simulating new datasets from the fitted model
#' (the operating model) with \code{\link{Simulate_Pop_Static}}, refitting the estimation
#' model to each dataset, and comparing the estimates to the true values used for
#' simulation. It can be run sequentially or in parallel.
#'
#' @details
#' \itemize{
#'   \item Data weights from the fit are applied to the simulated data (e.g.,
#'     \code{ISS_FishAgeComps} scaled by \code{Wt_FishAgeComps} and \code{ObsSrvIdx_SE}
#'     divided by \code{sqrt(Wt_SrvIdx)}), and are set to 1 when refitting.
#'   \item Penalty weights (\code{Wt_Rec}, \code{Wt_Init_Rec}, \code{Wt_F}, \code{Wt_D},
#'     \code{*_pe_wt}) are kept, and the operating model draws that process at its sd over
#'     the square root of the weight. An estimated sd under a weighted penalty comes back at
#'     that value.
#'   \item The operating model uses the fit's \code{bias_correct_pe},
#'     \code{bias_correct_oe} and \code{sigmaR_switch}.
#'   \item Replicates that fail to refit are stored as \code{NA}.
#' }
#'
#' @param data Data list from the fitted model (\code{$data}).
#' @param parameters Parameter list from the fitted model (\code{$par}).
#' @param mapping Mapping list from the fitted model (\code{$map}).
#' @param random Character vector of random effects.
#' @param rep Report list from the fitted model (\code{$rep}).
#' @param sd_rep \code{sdreport} object from the fitted model, used to get the fitted
#'   parameters with \code{get_optim_param_list}.
#' @param n_sims Number of simulation replicates (required).
#' @param newton_loops Number of Newton loops used when refitting (default = \code{3}).
#' @param do_sdrep Whether to run \code{sdreport} for each refit (default = \code{FALSE}).
#'   Stored in \code{$sd_rep}, with \code{NA} where it fails.
#' @param do_par Whether to run replicates in parallel with \code{future::multisession}
#'   (default = \code{FALSE}).
#' @param obj Fitted model object (default = \code{NULL}). Required under
#'   \code{sim_type = "joint"}, which draws parameters at its parameter vector and reports
#'   through it.
#' @param n_cores Number of cores for parallel runs (default = \code{NULL}, which uses
#'   \code{parallel::detectCores() - 1}).
#' @param output_path Path to save the simulated datasets as an RDS file, passed to
#'   \code{\link{Simulate_Pop_Static}} (default = \code{NULL}, not saved).
#' @param what Names of report quantities in \code{rep} to store from each refit
#'   (default = \code{c("SSB", "Rec")}).
#' @param what_par Names of parameters in \code{parameters} to store from each refit
#'   (default = \code{NULL}, none). Mapped parameters come back at the values the map gave
#'   them.
#' @param perfect_data Whether to simulate near-perfect data, with observation sds set to
#'   0.001 and input sample sizes to 1e6 (default = \code{FALSE}). Process error is left as
#'   is. A correct model should then recover the operating model closely, although a
#'   state-space model generally recovers it only to a few percent, and a process error sd
#'   conditioned on the fit comes back low. The truth for an estimated observation sd is
#'   then 0.001.
#' @param sim_type Type of self-test (default = \code{"conditional"}). Options:
#'   \itemize{
#'     \item \code{"conditional"}: Every replicate is simulated at the fitted parameters and
#'       process deviations, so only the observations are new. This tests how well the data
#'       determine this history, and process error sds generally come back low
#'     \item \code{"joint"}: Each replicate's parameters are drawn from the fit's
#'       uncertainty (\code{sd_rep$jointPrecision}), and process deviations are drawn fresh
#'       at them, so each replicate is a new population with its own truth. This tests bias
#'       in every estimate, including process error sds, and with \code{do_sdrep = TRUE}
#'       whether the standard errors cover the truth
#'   }
#'   Under \code{"joint"}, recruitment and initial deviations are drawn from their penalty
#'   (\code{\link{rec_devs_past_fit}}, \code{\link{init_devs_past_fit}}); numbers at age,
#'   selectivity, catchability, movement, growth and a linked dsem from their processes;
#'   and F and discard mortality deviations when they are random effects. Observation
#'   error and composition parameters stay at the fit. A fit with no random effects uses
#'   the inverse of the fixed effect covariance in place of the joint precision.
#' @param prior_means Where each refit's priors are centered, see
#'   \code{\link{self_test_priors}} (default = \code{"assessment"}). Options:
#'   \itemize{
#'     \item \code{"assessment"}: Priors as given in the assessment, so every replicate is
#'       pulled toward a prior the fit sits away from
#'     \item \code{"truth"}: Catchability, natural mortality, steepness, R0 and selectivity
#'       priors are centered on the replicate's true value with their sd kept, and the mode
#'       of each Dirichlet and beta prior is moved there
#'     \item \code{"off"}: All priors turned off
#'   }
#'
#' @return A list with:
#'   \describe{
#'     \item{one element per name in \code{what}, then \code{what_par}}{Arrays with
#'       replicates in the last dimension.}
#'     \item{\code{sd_rep}}{List of \code{sdreport} objects (\code{NA} for failed
#'       replicates), when \code{do_sdrep = TRUE}.}
#'     \item{\code{truth}}{Each replicate's true values for the same names, from the
#'       operating model where it holds the quantity (\code{\link{om_truth}}) and from the
#'       fit otherwise, e.g., observation error and composition parameters.}
#'   }
#'
#' @export
#' @family Simulation Setup
#'
#' @examples
#' \dontrun{
#' res <- simulation_self_test(
#'   data = obj$data, parameters = obj$par, mapping = obj$map,
#'   random = obj$random, rep = obj$rep, sd_rep = obj$sd_rep,
#'   n_sims = 100, what = c("SSB", "Rec", "Fmort")
#' )
#' str(res$SSB)
#'
#' # parameters drawn from the fit's uncertainty, each replicate compared with its own truth
#' sd_rep <- RTMB::sdreport(fit, getJointPrecision = TRUE)
#' res <- simulation_self_test(
#'   data = fit$data, parameters = par, mapping = map, random = NULL,
#'   rep = fit$rep, sd_rep = sd_rep, obj = fit, n_sims = 100,
#'   what = "SSB", what_par = "ln_global_R0", sim_type = "joint"
#' )
#' rel_err <- (res$SSB - res$truth$SSB) / res$truth$SSB
#' }
simulation_self_test <- function(
  data,
  parameters,
  mapping,
  random,
  rep,
  sd_rep,
  n_sims,
  newton_loops = 3,
  do_sdrep = FALSE,
  do_par = FALSE,
  obj = NULL,
  n_cores = NULL,
  output_path = NULL,
  what = c('SSB', 'Rec'),
  what_par = NULL,
  perfect_data = FALSE,
  sim_type = c("conditional", "joint"),
  prior_means = c("assessment", "truth", "off")
) {

  sim_type <- match.arg(sim_type)
  prior_means <- match.arg(prior_means)
  # conditional keeps every process deviation at the fit; joint draws every one fresh
  n_cond_yrs <- if(sim_type == "joint") 0 else length(data$years)
  warn_R0_ref_block_om(data, "simulation_self_test")

  missing_names <- setdiff(what, names(rep))
  if(length(missing_names) > 0)  stop(paste("The following elements in 'what' are not found in rep:",  paste(missing_names, collapse = ", ")))
  missing_pars <- setdiff(what_par, names(parameters))
  if(length(missing_pars) > 0) stop(paste("The following elements in 'what_par' are not found in parameters:", paste(missing_pars, collapse = ", ")))

  # make draws if joint sim, if conditional, just return the report values
  views <- sim_draw_views(sim_type, n_sims, rep, parameters, mapping, sd_rep, random, obj)
  optim_parameters_list <- views$fit_pars

  # weights become simulation sds as sd / sqrt(wt). a weight of zero means excluded, not infinite
  # error, so excluded cells keep their nominal sd rather than giving Inf and then NaN
  deweight <- function(sd, wt) {
    w <- wt
    w[!is.finite(w) | w <= 0] <- 1
    return(sd / sqrt(w))
  }

  # an index sd with an estimated part (sigma*Idx_form) is drawn unweighted. a weight scales the likelihood, so it
  # cancels from that sd's estimate, which already matches the fit's residual spread
  idx_draw_se <- function(se, wt, form) if(is.null(form) || form == 0) deweight(se, wt) else se

  # data weights left as NA count as zero
  wt_names <- c("Wt_Catch", "Wt_Catch_pop", "Wt_FishAgeComps", "Wt_FishLenComps",
                "Wt_FishAgeComps_discard", "Wt_FishLenComps_discard", "Wt_FishIdx",
                "Wt_FishAgeComps_pop", "Wt_FishLenComps_pop", "Wt_FishAgeComps_discard_pop",
                "Wt_FishLenComps_discard_pop", "Wt_FishIdx_pop", "Wt_SrvAgeComps", "Wt_SrvLenComps",
                "Wt_SrvIdx", "Wt_SrvAgeComps_pop", "Wt_SrvLenComps_pop", "Wt_SrvIdx_pop", "Wt_Tagging")

  for(wt_name in wt_names) {
    if(any(is.na(data[[wt_name]]))) data[[wt_name]][is.na(data[[wt_name]])] <- 0
  } # end wt_name loop

  # Setup Model Dimensions --------------------------------------------------

  # observed ages the operating model draws on, from the first age data the fit uses
  if(any(data$UseFishAgeComps == 1)) {
    n_obs_ages <- dim(data$ObsFishAgeComps)[4]
  } else if(any(data$UseFishAgeComps_pop == 1)) {
    n_obs_ages <- dim(data$ObsFishAgeComps_pop)[5]
  } else if(any(data$UseSrvAgeComps == 1)) {
    n_obs_ages <- dim(data$ObsSrvAgeComps)[4]
  } else if(any(data$UseSrvAgeComps_pop == 1)) {
    n_obs_ages <- dim(data$ObsSrvAgeComps_pop)[5]
  } else if(!is.null(data$UseFish_caal) && any(data$UseFish_caal == 1)) {
    n_obs_ages <- dim(data$ObsFish_caal)[5] # conditional age-at-length holds the observed ages
  } else if(!is.null(data$UseSrv_caal) && any(data$UseSrv_caal == 1)) {
    n_obs_ages <- dim(data$ObsSrv_caal)[5]
  } else {
    n_obs_ages <- dim(data$AgeingError)[3] # otherwise the ageing error's observed ages, which the at-age data sit on
  }

  sim_list <- Setup_Sim_Dim(n_sims = n_sims, # number of simulations
                            n_yrs = length(data$years), # number of years
                            n_regions = data$n_regions,  # number of regions
                            n_ages = length(data$ages), # number of ages
                            n_obs_ages = n_obs_ages, # observed ages
                            n_lens = length(data$lens), # number of lengths
                            # length bins the comps are recorded on
                            n_obs_lens = if(is.null(data$LenBinMap)) length(data$lens) else ncol(data$LenBinMap),
                            n_caal_lens = length(len_bin_labels(data, "CAAL_LenBinMap")), # age-at-length rows, each covering the bins CAAL_LenBinMap gives it
                            n_sexes = data$n_sexes, # number of sexes
                            n_fish_fleets = data$n_fish_fleets, # number of fishery fleets
                            n_srv_fleets = data$n_srv_fleets, # number of survey fleets
                            # Seasonal stuff
                            n_seas = data$n_seas,
                            seasdur = data$seasdur,
                            # Population stuff
                            n_pop = data$n_pop,
                            natal_region = data$natal_region,
                            # the fit's centering of process and observation error, so both sides draw what the other evaluates
                            bias_correct_pe = if(is.null(data$bias_correct_pe)) "rec" else data$bias_correct_pe,
                            bias_correct_oe = if(is.null(data$bias_correct_oe)) 0 else data$bias_correct_oe
  )

  # model dimensions
  n_yrs <- sim_list$n_yrs
  n_pop <- sim_list$n_pop
  n_regions <- sim_list$n_regions
  n_seas <- sim_list$n_seas
  n_sexes <- sim_list$n_sexes
  n_fish_fleets <- sim_list$n_fish_fleets
  n_srv_fleets <- sim_list$n_srv_fleets
  n_ages <- length(data$ages)
  n_lens <- length(data$lens)
  fit_yrs <- seq_along(data$years) # years of the fit

  # Setup Simulation Containers ---------------------------------------------
  sim_list <- Setup_Sim_Containers(sim_list)

  # Catchability. the reported value is the mean times the fit's deviation, and the OM wants those split
  fish_q_input <- array(0, dim = c(n_regions, n_yrs, n_fish_fleets, n_sims)) # mean catchability
  srv_q_input <- array(0, dim = c(n_regions, n_yrs, n_srv_fleets, n_sims))
  ln_fish_q_devs <- array(0, dim = c(n_regions, n_yrs, n_fish_fleets, n_sims)) # deviations from the mean
  ln_srv_q_devs <- array(0, dim = c(n_regions, n_yrs, n_srv_fleets, n_sims))

  for(i in 1:n_sims) {

    # fishery catchability
    tmp_fish_q <- split_reported_q(
      rep_q = views$reps[[i]]$fish_q[,fit_yrs,,drop = FALSE],
      ln_q = views$pars[[i]]$ln_fish_q,
      q_blocks = data$fish_q_blocks[,fit_yrs,,drop = FALSE],
      q_type = data$fish_q_type
    )
    fish_q_input[,,,i] <- tmp_fish_q$q_mean
    ln_fish_q_devs[,,,i] <- tmp_fish_q$devs

    # survey catchability
    tmp_srv_q <- split_reported_q(
      rep_q = views$reps[[i]]$srv_q[,fit_yrs,,drop = FALSE],
      ln_q = views$pars[[i]]$ln_srv_q,
      q_blocks = data$srv_q_blocks[,fit_yrs,,drop = FALSE],
      q_type = data$srv_q_type
    )
    srv_q_input[,,,i] <- tmp_srv_q$q_mean
    ln_srv_q_devs[,,,i] <- tmp_srv_q$devs

  } # end i loop

  # Setup Fishing Processes -------------------------------------------------

  # region-specific catch and discard sds, the fit's over the root of each weight
  ln_sigmaC <- array(NA, dim = c(n_regions, n_yrs, n_seas, n_fish_fleets))
  ln_sigmaD <- array(NA, dim = c(n_regions, n_yrs, n_seas, n_fish_fleets))
  for(r in 1:n_regions) {
    for(f in 1:n_fish_fleets) {
      catch_wt <- if(is.vector(data$Wt_Catch)) data$Wt_Catch else data$Wt_Catch[r,,,f]
      discard_wt <- if(is.vector(data$Wt_Discard)) data$Wt_Discard else data$Wt_Discard[r,,,f]
      ln_sigmaC[r,,,f] <- log(deweight(exp(optim_parameters_list$ln_sigmaC[r,,,f]), catch_wt))
      ln_sigmaD[r,,,f] <- log(deweight(exp(optim_parameters_list$ln_sigmaD[r,,,f]), discard_wt))
    } # end f loop
  } # end r loop

  # population-specific catch and discard sds, likewise
  ln_sigmaC_pop <- array(NA, dim = c(n_pop, n_regions, n_yrs, n_seas, n_fish_fleets))
  ln_sigmaD_pop <- array(NA, dim = c(n_pop, n_regions, n_yrs, n_seas, n_fish_fleets))
  for(p in 1:n_pop) {
    for(r in 1:n_regions) {
      for(f in 1:n_fish_fleets) {
        catch_wt <- if(is.vector(data$Wt_Catch_pop)) data$Wt_Catch_pop else data$Wt_Catch_pop[p,r,,,f]
        discard_wt <- if(is.vector(data$Wt_Discard_pop)) data$Wt_Discard_pop else data$Wt_Discard_pop[p,r,,,f]
        ln_sigmaC_pop[p,r,,,f] <- log(deweight(exp(optim_parameters_list$ln_sigmaC_pop[p,r,,,f]), catch_wt))
        ln_sigmaD_pop[p,r,,,f] <- log(deweight(exp(optim_parameters_list$ln_sigmaD_pop[p,r,,,f]), discard_wt))
      } # end f loop
    } # end r loop
  } # end p loop

  n_obs_om <- sim_list$n_obs_ages # observed ages the operating model draws on
  catch_aa_used <- any(data$UseCatchAA == 1) # whether the fit observes catch at age
  discard_aa_used <- any(data$UseDiscardAA == 1) # discards at age
  srv_idx_aa_used <- any(data$UseSrvIdxAA == 1) # survey index at age
  catch_aa_pop_used <- any(data$UseCatchAA_pop == 1) # population-specific catch at age
  discard_aa_pop_used <- any(data$UseDiscardAA_pop == 1) # population-specific discards at age
  srv_idx_aa_pop_used <- any(data$UseSrvIdxAA_pop == 1) # population-specific survey index at age

  # each replicate's fishing mortality, discard mortality and selectivity over the fit's years
  Fmort_input <- array(0, dim = c(n_regions, n_yrs, n_seas, n_fish_fleets, n_sims))
  dmr_input <- array(0, dim = c(n_regions, n_yrs, n_seas, n_fish_fleets, n_sims))
  fish_sel_input <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes, n_fish_fleets, n_sims))
  ret_sel_input <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes, n_fish_fleets, n_sims))

  # and its selectivity at length, which length comps selected at length read. a fishery that selects and retains at
  # length needs both curves too, since redrawing either one changes the share retained
  use_ret_sel_l <- isTRUE(data$fish_selex_type == 1) && isTRUE(data$ret_selex_type == 1)
  use_fish_sel_l <- any(data$fish_len_comp_sel == 1) || use_ret_sel_l
  fish_sel_l_input <- NULL
  ret_sel_l_input <- NULL
  if(use_fish_sel_l) fish_sel_l_input <- array(0, dim = c(n_regions, n_yrs, n_lens, n_sexes, n_fish_fleets, n_sims))
  if(use_ret_sel_l) ret_sel_l_input <- array(0, dim = c(n_regions, n_yrs, n_lens, n_sexes, n_fish_fleets, n_sims))

  for(i in 1:n_sims) {
    tmp_rep <- views$reps[[i]] # report for this replicate
    Fmort_input[,,,,i] <- tmp_rep$Fmort[,fit_yrs,,]
    dmr_input[,,,,i] <- tmp_rep$dmr[,fit_yrs,,]
    fish_sel_input[,,,,,,,i] <- tmp_rep$fish_sel[,,fit_yrs,,,,]
    ret_sel_input[,,,,,,,i] <- tmp_rep$ret_sel[,,fit_yrs,,,,]
    if(use_fish_sel_l) fish_sel_l_input[,,,,,i] <- tmp_rep$fish_sel_l[,fit_yrs,,,]
    if(use_ret_sel_l) ret_sel_l_input[,,,,,i] <- tmp_rep$ret_sel_l[,fit_yrs,,,]
  } # end i loop

  # setup fishery simulation processes
  sim_list <- Setup_Sim_Fishing(
    sim_list = sim_list,
    ln_sigmaC = ln_sigmaC,
    ln_sigmaC_pop = ln_sigmaC_pop,
    ln_sigmaD = ln_sigmaD,
    ln_sigmaD_pop = ln_sigmaD_pop,
    ln_sigmaCAA = unused_at_age_on_obs_ages(optim_parameters_list$ln_sigmaCAA, catch_aa_used, 1, n_obs_om, log(0.5)),
    ln_sigmaDAA = unused_at_age_on_obs_ages(optim_parameters_list$ln_sigmaDAA, discard_aa_used, 1, n_obs_om, log(0.5)),
    UseCatchAA = unused_at_age_on_obs_ages(data$UseCatchAA, catch_aa_used, 4, n_obs_om),
    UseDiscardAA = unused_at_age_on_obs_ages(data$UseDiscardAA, discard_aa_used, 4, n_obs_om),
    use_catch_aa = data$use_catch_aa,
    use_discard_aa = data$use_discard_aa,
    # the fit's correlation of each fleet's at-age residuals, under the estimation model's names
    AgeObsCorr_catch = data$AgeObsCorr_catch,
    AgeObsCorr_discard = data$AgeObsCorr_discard,
    trans_rho_catch = if(catch_aa_used) optim_parameters_list$trans_rho_catch,
    trans_rho_catch_year = if(catch_aa_used) optim_parameters_list$trans_rho_catch_year,
    trans_rho_catch_us = if(catch_aa_used) optim_parameters_list$trans_rho_catch_us,
    trans_rho_discard = if(discard_aa_used) optim_parameters_list$trans_rho_discard,
    trans_rho_discard_year = if(discard_aa_used) optim_parameters_list$trans_rho_discard_year,
    trans_rho_discard_us = if(discard_aa_used) optim_parameters_list$trans_rho_discard_us,
    # the population-specific at-age data sources and the year totals, as the fit reads them
    CatchAA_seas_Type = data$CatchAA_seas_Type,
    DiscardAA_seas_Type = data$DiscardAA_seas_Type,
    UseCatchAA_pop = if(catch_aa_pop_used) data$UseCatchAA_pop,
    UseDiscardAA_pop = if(discard_aa_pop_used) data$UseDiscardAA_pop,
    ln_sigmaCAA_pop = if(catch_aa_pop_used) optim_parameters_list$ln_sigmaCAA_pop,
    ln_sigmaDAA_pop = if(discard_aa_pop_used) optim_parameters_list$ln_sigmaDAA_pop,
    ObsCatchAA_pop_SE = if(catch_aa_pop_used) data$ObsCatchAA_pop_SE,
    ObsDiscardAA_pop_SE = if(discard_aa_pop_used) data$ObsDiscardAA_pop_SE,
    CatchAA_pop_Type = data$CatchAA_pop_Type,
    DiscardAA_pop_Type = data$DiscardAA_pop_Type,
    CatchAA_pop_LikeType = data$CatchAA_pop_LikeType,
    DiscardAA_pop_LikeType = data$DiscardAA_pop_LikeType,
    CatchAA_pop_sigma_form = data$CatchAA_pop_sigma_form,
    DiscardAA_pop_sigma_form = data$DiscardAA_pop_sigma_form,
    CatchAA_pop_seas_Type = data$CatchAA_pop_seas_Type,
    DiscardAA_pop_seas_Type = data$DiscardAA_pop_seas_Type,
    AgeObsCorr_catch_pop = data$AgeObsCorr_catch_pop,
    AgeObsCorr_discard_pop = data$AgeObsCorr_discard_pop,
    trans_rho_catch_pop = if(catch_aa_pop_used) optim_parameters_list$trans_rho_catch_pop,
    trans_rho_catch_pop_year = if(catch_aa_pop_used) optim_parameters_list$trans_rho_catch_pop_year,
    trans_rho_catch_pop_us = if(catch_aa_pop_used) optim_parameters_list$trans_rho_catch_pop_us,
    trans_rho_discard_pop = if(discard_aa_pop_used) optim_parameters_list$trans_rho_discard_pop,
    trans_rho_discard_pop_year = if(discard_aa_pop_used) optim_parameters_list$trans_rho_discard_pop_year,
    trans_rho_discard_pop_us = if(discard_aa_pop_used) optim_parameters_list$trans_rho_discard_pop_us,
    ObsCatchAA_SE = unused_at_age_on_obs_ages(data$ObsCatchAA_SE, catch_aa_used, 4, n_obs_om),
    ObsDiscardAA_SE = unused_at_age_on_obs_ages(data$ObsDiscardAA_SE, discard_aa_used, 4, n_obs_om),
    CatchAA_Type = data$CatchAA_Type,
    DiscardAA_Type = data$DiscardAA_Type,
    CatchAA_LikeType = data$CatchAA_LikeType,
    DiscardAA_LikeType = data$DiscardAA_LikeType,
    CatchAA_sigma_form = data$CatchAA_sigma_form,
    DiscardAA_sigma_form = data$DiscardAA_sigma_form,
    catch_units = data$catch_units,
    discard_units = data$discard_units,
    # data sources the fitted model reports once a year stay annual
    Catch_seas_Type = data$Catch_seas_Type,
    Catch_pop_seas_Type = data$Catch_pop_seas_Type,
    FishIdx_seas_Type = data$FishIdx_seas_Type,
    FishIdx_pop_seas_Type = data$FishIdx_pop_seas_Type,
    FishAgeComps_seas_Type = data$FishAgeComps_seas_Type,
    Discard_seas_Type = data$Discard_seas_Type,
    Discard_pop_seas_Type = data$Discard_pop_seas_Type,
    FishLenComps_seas_Type = data$FishLenComps_seas_Type,
    FishAgeComps_pop_seas_Type = data$FishAgeComps_pop_seas_Type,
    FishLenComps_pop_seas_Type = data$FishLenComps_pop_seas_Type,
    FishAgeComps_discard_seas_Type = data$FishAgeComps_discard_seas_Type,
    FishLenComps_discard_seas_Type = data$FishLenComps_discard_seas_Type,
    FishAgeComps_discard_pop_seas_Type = data$FishAgeComps_discard_pop_seas_Type,
    FishLenComps_discard_pop_seas_Type = data$FishLenComps_discard_pop_seas_Type,
    seas_agg_slot = seas_agg_slot_list(data, n_yrs, "fish"), # the season each year total sits in
    Fmort_input = Fmort_input,
    dmr_input = dmr_input,
    fish_sel_input = fish_sel_input,
    ret_sel_input = ret_sel_input,
    # length comps selected at length read the fit's selectivity at length
    FishLenComps_sel = if(is.null(data$fish_len_comp_sel)) rep("age", data$n_fish_fleets) else ifelse(data$fish_len_comp_sel == 1, "length", "age"),
    fish_sel_l_input = fish_sel_l_input,
    ret_sel_l_input = ret_sel_l_input,
    fish_q_input = fish_q_input,
    # the reported errors, with any estimated part of the sd drawn on top as the fit forms it
    ObsFishIdx_SE = idx_draw_se(data$ObsFishIdx_SE, data$Wt_FishIdx, data$sigmaFishIdx_form),
    sigmaFishIdx_form = if(is.null(data$sigmaFishIdx_form)) 0 else data$sigmaFishIdx_form,
    ln_sigmaFishIdx = optim_parameters_list$ln_sigmaFishIdx,
    sigmaFishIdx_pop_form = if(is.null(data$sigmaFishIdx_pop_form)) 0 else data$sigmaFishIdx_pop_form,
    ln_sigmaFishIdx_pop = optim_parameters_list$ln_sigmaFishIdx_pop,
    ObsFishIdx_pop_SE = if(any(data$UseFishIdx_pop == 1)) {
      idx_draw_se(data$ObsFishIdx_pop_SE, data$Wt_FishIdx_pop, data$sigmaFishIdx_pop_form)
    } else {
      array(0.2, dim = c(n_pop, n_regions, n_yrs, n_seas, n_fish_fleets))
    },
    fish_idx_type = data$fish_idx_type,
    fish_idx_ages = data$fish_idx_ages, # ages in each index total
    FishIdx_LikeType = if(is.null(data$FishIdx_LikeType)) rep(0, data$n_fish_fleets) else data$FishIdx_LikeType,
    FishIdx_Cov = data$FishIdx_Cov,
    UseFishIdx = data$UseFishIdx,
    init_F_val = rep$init_F,

    # fishery age composition specifications
    comp_fishage_like = data$FishAgeComps_LikeType,
    FishAgeComps_Type = data$FishAgeComps_Type,
    ISS_FishAgeComps = replicate(n_sims, data$ISS_FishAgeComps[,,,,,drop = FALSE] * data$Wt_FishAgeComps),
    ln_FishAge_theta = optim_parameters_list$ln_FishAge_theta[,,,drop = FALSE],
    ln_FishAge_theta_agg = optim_parameters_list$ln_FishAge_theta_agg,
    FishAge_corr_pars_agg = optim_parameters_list$FishAge_corr_pars_agg,
    FishAge_corr_pars = optim_parameters_list$FishAge_corr_pars[,,,,drop = FALSE],

    # fishery length composition specifications
    comp_fishlen_like = data$FishLenComps_LikeType,
    FishLenComps_Type = data$FishLenComps_Type,
    ISS_FishLenComps = replicate(n_sims, data$ISS_FishLenComps[,,,,,drop = FALSE] * data$Wt_FishLenComps),
    ln_FishLen_theta = optim_parameters_list$ln_FishLen_theta[,,,drop = FALSE],
    ln_FishLen_theta_agg = optim_parameters_list$ln_FishLen_theta_agg,
    FishLen_corr_pars_agg = optim_parameters_list$FishLen_corr_pars_agg,
    FishLen_corr_pars = optim_parameters_list$FishLen_corr_pars[,,,,drop = FALSE],

    # population-specific age composition specifications
    comp_fishage_pop_like = data$FishAgeComps_pop_LikeType,
    FishAgeComps_pop_Type = data$FishAgeComps_pop_Type,
    ISS_FishAgeComps_pop = if(any(data$UseFishAgeComps_pop == 1)) {
      replicate(n_sims, data$ISS_FishAgeComps_pop[,,,,,,drop = FALSE] * data$Wt_FishAgeComps_pop)
    } else {
      array(100, dim = c(n_pop, n_regions, n_yrs, n_seas, n_sexes, n_fish_fleets, n_sims))
    },
    ln_FishAge_pop_theta = optim_parameters_list$ln_FishAge_pop_theta[,,,,drop = FALSE],
    ln_FishAge_pop_theta_agg = optim_parameters_list$ln_FishAge_pop_theta_agg,
    FishAge_pop_corr_pars_agg = optim_parameters_list$FishAge_pop_corr_pars_agg,
    FishAge_pop_corr_pars = optim_parameters_list$FishAge_pop_corr_pars[,,,,,drop = FALSE],

    # population-specific length composition specifications
    comp_fishlen_pop_like = data$FishLenComps_pop_LikeType,
    FishLenComps_pop_Type = data$FishLenComps_pop_Type,
    ISS_FishLenComps_pop = if(any(data$UseFishLenComps_pop == 1)) {
      replicate(n_sims, data$ISS_FishLenComps_pop[,,,,,,drop = FALSE] * data$Wt_FishLenComps_pop)
    } else {
      array(100, dim = c(n_pop, n_regions, n_yrs, n_seas, n_sexes, n_fish_fleets, n_sims))
    },
    ln_FishLen_pop_theta = optim_parameters_list$ln_FishLen_pop_theta[,,,,drop = FALSE],
    ln_FishLen_pop_theta_agg = optim_parameters_list$ln_FishLen_pop_theta_agg,
    FishLen_pop_corr_pars_agg = optim_parameters_list$FishLen_pop_corr_pars_agg,
    FishLen_pop_corr_pars = optim_parameters_list$FishLen_pop_corr_pars[,,,,,drop = FALSE],

    # discarded fishery age composition specifications
    comp_fishage_discard_like = data$FishAgeComps_discard_LikeType,
    FishAgeComps_discard_Type = data$FishAgeComps_discard_Type,
    ISS_FishAgeComps_discard = replicate(n_sims, data$ISS_FishAgeComps_discard[,,,,,drop = FALSE] * data$Wt_FishAgeComps_discard),
    ln_FishAge_discard_theta = optim_parameters_list$ln_FishAge_discard_theta[,,,drop = FALSE],
    ln_FishAge_discard_theta_agg = optim_parameters_list$ln_FishAge_discard_theta_agg,
    FishAge_discard_corr_pars_agg = optim_parameters_list$FishAge_discard_corr_pars_agg,
    FishAge_discard_corr_pars = optim_parameters_list$FishAge_discard_corr_pars[,,,,drop = FALSE],

    # discarded fishery length composition specifications
    comp_fishlen_discard_like = data$FishLenComps_discard_LikeType,
    FishLenComps_discard_Type = data$FishLenComps_discard_Type,
    ISS_FishLenComps_discard = replicate(n_sims, data$ISS_FishLenComps_discard[,,,,,drop = FALSE] * data$Wt_FishLenComps_discard),
    ln_FishLen_discard_theta = optim_parameters_list$ln_FishLen_discard_theta[,,,drop = FALSE],
    ln_FishLen_discard_theta_agg = optim_parameters_list$ln_FishLen_discard_theta_agg,
    FishLen_discard_corr_pars_agg = optim_parameters_list$FishLen_discard_corr_pars_agg,
    FishLen_discard_corr_pars = optim_parameters_list$FishLen_discard_corr_pars[,,,,drop = FALSE],

    # discarded population-specific age composition specifications
    comp_fishage_discard_pop_like = data$FishAgeComps_discard_pop_LikeType,
    FishAgeComps_discard_pop_Type = data$FishAgeComps_discard_pop_Type,
    ISS_FishAgeComps_discard_pop = if(any(data$UseFishAgeComps_discard_pop == 1)) {
      replicate(n_sims, data$ISS_FishAgeComps_discard_pop[,,,,,,drop = FALSE] * data$Wt_FishAgeComps_discard_pop)
    } else {
      array(100, dim = c(n_pop, n_regions, n_yrs, n_seas, n_sexes, n_fish_fleets, n_sims))
    },
    ln_FishAge_discard_pop_theta = optim_parameters_list$ln_FishAge_discard_pop_theta[,,,,drop = FALSE],
    ln_FishAge_discard_pop_theta_agg = optim_parameters_list$ln_FishAge_discard_pop_theta_agg,
    FishAge_discard_pop_corr_pars_agg = optim_parameters_list$FishAge_discard_pop_corr_pars_agg,
    FishAge_discard_pop_corr_pars = optim_parameters_list$FishAge_discard_pop_corr_pars[,,,,,drop = FALSE],

    # discarded population-specific length composition specifications
    comp_fishlen_discard_pop_like = data$FishLenComps_discard_pop_LikeType,
    FishLenComps_discard_pop_Type = data$FishLenComps_discard_pop_Type,
    ISS_FishLenComps_discard_pop = if(any(data$UseFishLenComps_discard_pop == 1)) {
      replicate(n_sims, data$ISS_FishLenComps_discard_pop[,,,,,,drop = FALSE] * data$Wt_FishLenComps_discard_pop)
    } else {
      array(100, dim = c(n_pop, n_regions, n_yrs, n_seas, n_sexes, n_fish_fleets, n_sims))
    },
    ln_FishLen_discard_pop_theta = optim_parameters_list$ln_FishLen_discard_pop_theta[,,,,drop = FALSE],
    ln_FishLen_discard_pop_theta_agg = optim_parameters_list$ln_FishLen_discard_pop_theta_agg,
    FishLen_discard_pop_corr_pars_agg = optim_parameters_list$FishLen_discard_pop_corr_pars_agg,
    FishLen_discard_pop_corr_pars = optim_parameters_list$FishLen_discard_pop_corr_pars[,,,,,drop = FALSE],

    # conditional age-at-length specifications; absent on models built
    # before the data source existed, which the defaults leave off
    comp_fish_caal_like = if(is.null(data$Fish_caal_LikeType)) rep(999, n_fish_fleets) else data$Fish_caal_LikeType,
    Fish_caal_Type = if(is.null(data$Fish_caal_Type)) array(999, dim = c(n_yrs, n_fish_fleets)) else data$Fish_caal_Type,
    ISS_Fish_caal = if(!is.null(data$UseFish_caal) && any(data$UseFish_caal == 1)) {
      replicate(n_sims, data$ISS_Fish_caal[,,,,,,drop = FALSE] * data$Wt_Fish_caal)
    } else NULL,
    ln_Fish_caal_theta = optim_parameters_list$ln_Fish_caal_theta,
    ln_Fish_caal_theta_agg = optim_parameters_list$ln_Fish_caal_theta_agg
  )

  # Setup Survey Processes --------------------------------------------------

  # each replicate's survey selectivity over the fit's years
  use_srv_sel_l <- any(data$srv_len_comp_sel == 1) # whether length comps are selected at length
  srv_sel_input <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes, n_srv_fleets, n_sims))
  srv_sel_l_input <- NULL
  if(use_srv_sel_l) srv_sel_l_input <- array(0, dim = c(n_regions, n_yrs, n_lens, n_sexes, n_srv_fleets, n_sims))

  for(i in 1:n_sims) {
    tmp_rep <- views$reps[[i]] # report for this replicate
    srv_sel_input[,,,,,,,i] <- tmp_rep$srv_sel[,,fit_yrs,,,,]
    if(use_srv_sel_l) srv_sel_l_input[,,,,,i] <- tmp_rep$srv_sel_l[,fit_yrs,,,]
  } # end i loop

  sim_list <- Setup_Sim_Survey(
    sim_list = sim_list,
    srv_sel_input = srv_sel_input,
    # length comps selected at length read the fit's selectivity at length
    SrvLenComps_sel = if(is.null(data$srv_len_comp_sel)) rep("age", data$n_srv_fleets) else ifelse(data$srv_len_comp_sel == 1, "length", "age"),
    srv_sel_l_input = srv_sel_l_input,
    srv_q_input = srv_q_input,
    # the reported errors, with any estimated part of the sd drawn on top as the fit forms it
    ObsSrvIdx_SE = idx_draw_se(data$ObsSrvIdx_SE, data$Wt_SrvIdx, data$sigmaSrvIdx_form),
    sigmaSrvIdx_form = if(is.null(data$sigmaSrvIdx_form)) 0 else data$sigmaSrvIdx_form,
    ln_sigmaSrvIdx = optim_parameters_list$ln_sigmaSrvIdx,
    sigmaSrvIdx_pop_form = if(is.null(data$sigmaSrvIdx_pop_form)) 0 else data$sigmaSrvIdx_pop_form,
    ln_sigmaSrvIdx_pop = optim_parameters_list$ln_sigmaSrvIdx_pop,
    # the index at age has its own error by age and fleet, so no weight is applied to it
    ln_sigmaSrvIdxAA = unused_at_age_on_obs_ages(optim_parameters_list$ln_sigmaSrvIdxAA, srv_idx_aa_used, 1, n_obs_om, log(0.5)),
    UseSrvIdxAA = unused_at_age_on_obs_ages(data$UseSrvIdxAA, srv_idx_aa_used, 4, n_obs_om),
    use_srv_idx_aa = data$use_srv_idx_aa,
    AgeObsCorr_srv_idx = data$AgeObsCorr_srv_idx,
    trans_rho_srv_idx = if(srv_idx_aa_used) optim_parameters_list$trans_rho_srv_idx,
    trans_rho_srv_idx_year = if(srv_idx_aa_used) optim_parameters_list$trans_rho_srv_idx_year,
    trans_rho_srv_idx_us = if(srv_idx_aa_used) optim_parameters_list$trans_rho_srv_idx_us,
    SrvIdxAA_seas_Type = data$SrvIdxAA_seas_Type,
    UseSrvIdxAA_pop = if(srv_idx_aa_pop_used) data$UseSrvIdxAA_pop,
    ln_sigmaSrvIdxAA_pop = if(srv_idx_aa_pop_used) optim_parameters_list$ln_sigmaSrvIdxAA_pop,
    ObsSrvIdxAA_pop_SE = if(srv_idx_aa_pop_used) data$ObsSrvIdxAA_pop_SE,
    SrvIdxAA_pop_Type = data$SrvIdxAA_pop_Type,
    SrvIdxAA_pop_LikeType = data$SrvIdxAA_pop_LikeType,
    SrvIdxAA_pop_sigma_form = data$SrvIdxAA_pop_sigma_form,
    SrvIdxAA_pop_seas_Type = data$SrvIdxAA_pop_seas_Type,
    AgeObsCorr_srv_idx_pop = data$AgeObsCorr_srv_idx_pop,
    trans_rho_srv_idx_pop = if(srv_idx_aa_pop_used) optim_parameters_list$trans_rho_srv_idx_pop,
    trans_rho_srv_idx_pop_year = if(srv_idx_aa_pop_used) optim_parameters_list$trans_rho_srv_idx_pop_year,
    trans_rho_srv_idx_pop_us = if(srv_idx_aa_pop_used) optim_parameters_list$trans_rho_srv_idx_pop_us,
    ObsSrvIdxAA_SE = unused_at_age_on_obs_ages(data$ObsSrvIdxAA_SE, srv_idx_aa_used, 4, n_obs_om),
    SrvIdxAA_Type = data$SrvIdxAA_Type,
    SrvIdxAA_LikeType = data$SrvIdxAA_LikeType,
    SrvIdxAA_sigma_form = data$SrvIdxAA_sigma_form,
    ObsSrvIdx_pop_SE = if(any(data$UseSrvIdx_pop == 1)) {
      idx_draw_se(data$ObsSrvIdx_pop_SE, data$Wt_SrvIdx_pop, data$sigmaSrvIdx_pop_form)
    } else {
      array(0.2, dim = c(n_pop, n_regions, n_yrs, n_seas, n_srv_fleets))
    },
    srv_idx_type = data$srv_idx_type,
    srv_idx_ages = data$srv_idx_ages, # ages in each index total
    SrvIdx_LikeType = if(is.null(data$SrvIdx_LikeType)) rep(0, data$n_srv_fleets) else data$SrvIdx_LikeType,
    SrvIdx_Cov = data$SrvIdx_Cov,
    UseSrvIdx = data$UseSrvIdx,
    # data sources the fitted model reports once a year stay annual
    SrvIdx_seas_Type = data$SrvIdx_seas_Type,
    SrvIdx_pop_seas_Type = data$SrvIdx_pop_seas_Type,
    SrvAgeComps_seas_Type = data$SrvAgeComps_seas_Type,
    SrvLenComps_seas_Type = data$SrvLenComps_seas_Type,
    SrvAgeComps_pop_seas_Type = data$SrvAgeComps_pop_seas_Type,
    SrvLenComps_pop_seas_Type = data$SrvLenComps_pop_seas_Type,
    seas_agg_slot = seas_agg_slot_list(data, n_yrs, "srv"), # the season each year total sits in
    t_srv = data$t_srv,

    # survey age composition specifications
    comp_srvage_like = data$SrvAgeComps_LikeType,
    SrvAgeComps_Type = data$SrvAgeComps_Type,
    ISS_SrvAgeComps = replicate(n_sims, data$ISS_SrvAgeComps[,,,,,drop = FALSE] * data$Wt_SrvAgeComps),
    ln_SrvAge_theta = optim_parameters_list$ln_SrvAge_theta[,,,drop = FALSE],
    ln_SrvAge_theta_agg = optim_parameters_list$ln_SrvAge_theta_agg,
    SrvAge_corr_pars_agg = optim_parameters_list$SrvAge_corr_pars_agg,
    SrvAge_corr_pars = optim_parameters_list$SrvAge_corr_pars[,,,,drop = FALSE],

    # survey length composition specifications
    comp_srvlen_like = data$SrvLenComps_LikeType,
    SrvLenComps_Type = data$SrvLenComps_Type,
    ISS_SrvLenComps = replicate(n_sims, data$ISS_SrvLenComps[,,,,,drop = FALSE] * data$Wt_SrvLenComps),
    ln_SrvLen_theta = optim_parameters_list$ln_SrvLen_theta[,,,drop = FALSE],
    ln_SrvLen_theta_agg = optim_parameters_list$ln_SrvLen_theta_agg,
    SrvLen_corr_pars_agg = optim_parameters_list$SrvLen_corr_pars_agg,
    SrvLen_corr_pars = optim_parameters_list$SrvLen_corr_pars[,,,,drop = FALSE],

    # population-specific age composition specifications
    comp_srvage_pop_like = data$SrvAgeComps_pop_LikeType,
    SrvAgeComps_pop_Type = data$SrvAgeComps_pop_Type,
    ISS_SrvAgeComps_pop = if(any(data$UseSrvAgeComps_pop == 1)) {
      replicate(n_sims, data$ISS_SrvAgeComps_pop[,,,,,,drop = FALSE] * data$Wt_SrvAgeComps_pop)
    } else {
      array(100, dim = c(n_pop, n_regions, n_yrs, n_seas, n_sexes, n_srv_fleets, n_sims))
    },
    ln_SrvAge_pop_theta = optim_parameters_list$ln_SrvAge_pop_theta[,,,,drop = FALSE],
    ln_SrvAge_pop_theta_agg = optim_parameters_list$ln_SrvAge_pop_theta_agg,
    SrvAge_pop_corr_pars_agg = optim_parameters_list$SrvAge_pop_corr_pars_agg,
    SrvAge_pop_corr_pars = optim_parameters_list$SrvAge_pop_corr_pars[,,,,,drop = FALSE],

    # population-specific length composition specifications
    comp_srvlen_pop_like = data$SrvLenComps_pop_LikeType,
    SrvLenComps_pop_Type = data$SrvLenComps_pop_Type,
    ISS_SrvLenComps_pop = if(any(data$UseSrvLenComps_pop == 1)) {
      replicate(n_sims, data$ISS_SrvLenComps_pop[,,,,,,drop = FALSE] * data$Wt_SrvLenComps_pop)
    } else {
      array(100, dim = c(n_pop, n_regions, n_yrs, n_seas, n_sexes, n_srv_fleets, n_sims))
    },
    ln_SrvLen_pop_theta = optim_parameters_list$ln_SrvLen_pop_theta[,,,,drop = FALSE],
    ln_SrvLen_pop_theta_agg = optim_parameters_list$ln_SrvLen_pop_theta_agg,
    SrvLen_pop_corr_pars_agg = optim_parameters_list$SrvLen_pop_corr_pars_agg,
    SrvLen_pop_corr_pars = optim_parameters_list$SrvLen_pop_corr_pars[,,,,,drop = FALSE],

    # conditional age-at-length specifications
    comp_srv_caal_like = if(is.null(data$Srv_caal_LikeType)) rep(999, n_srv_fleets) else data$Srv_caal_LikeType,
    Srv_caal_Type = if(is.null(data$Srv_caal_Type)) array(999, dim = c(n_yrs, n_srv_fleets)) else data$Srv_caal_Type,
    ISS_Srv_caal = if(!is.null(data$UseSrv_caal) && any(data$UseSrv_caal == 1)) {
      replicate(n_sims, data$ISS_Srv_caal[,,,,,,drop = FALSE] * data$Wt_Srv_caal)
    } else NULL,
    ln_Srv_caal_theta = optim_parameters_list$ln_Srv_caal_theta,
    ln_Srv_caal_theta_agg = optim_parameters_list$ln_Srv_caal_theta_agg
  )

  # Setup Biological Dynamics -----------------------------------------------

  # each replicate's natural mortality and weight at age over the fit's years
  natmort_input <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes, n_sims))
  WAA_input <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes, n_sims))
  WAA_fish_input <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes, n_fish_fleets, n_sims))
  WAA_srv_input <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes, n_srv_fleets, n_sims))

  # weight at age of the discarded fish, where the fit tells them from the landed ones by length
  use_WAA_disc <- !is.null(rep$WAA_disc)
  if(use_WAA_disc) sim_list$WAA_disc <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes, n_fish_fleets, n_sims))

  # size-age keys per fleet from the growth module, each at its fleet's own timing
  use_SizeAgeTrans_fish <- !is.null(rep$SizeAgeTrans_fish)
  use_SizeAgeTrans_srv <- !is.null(rep$SizeAgeTrans_srv)
  SizeAgeTrans_fish_input <- NULL
  SizeAgeTrans_srv_input <- NULL
  if(use_SizeAgeTrans_fish) SizeAgeTrans_fish_input <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_lens, n_ages, n_sexes, n_fish_fleets, n_sims))
  if(use_SizeAgeTrans_srv) SizeAgeTrans_srv_input <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_lens, n_ages, n_sexes, n_srv_fleets, n_sims))

  for(i in 1:n_sims) {

    tmp_rep <- views$reps[[i]] # report for this replicate

    # natural mortality, with a season dimension if the fit predates it
    tmp_natmort <- expand_natmort_seasons(tmp_rep$natmort, data$n_seas)
    natmort_input[,,,,,,i] <- tmp_natmort[,,fit_yrs,,,]

    # weight at age, derived by the growth module when present, otherwise the data the model was given
    tmp_WAA <- if(is.null(tmp_rep$WAA)) data$WAA else tmp_rep$WAA
    tmp_WAA_fish <- if(is.null(tmp_rep$WAA_fish)) data$WAA_fish else tmp_rep$WAA_fish
    tmp_WAA_srv <- if(is.null(tmp_rep$WAA_srv)) data$WAA_srv else tmp_rep$WAA_srv
    WAA_input[,,,,,,i] <- tmp_WAA[,,fit_yrs,,,]
    WAA_fish_input[,,,,,,,i] <- tmp_WAA_fish[,,fit_yrs,,,,]
    WAA_srv_input[,,,,,,,i] <- tmp_WAA_srv[,,fit_yrs,,,,]
    if(use_WAA_disc) sim_list$WAA_disc[,,,,,,,i] <- tmp_rep$WAA_disc[,,fit_yrs,,,,]

    # size-age keys
    if(use_SizeAgeTrans_fish) SizeAgeTrans_fish_input[,,,,,,,,i] <- tmp_rep$SizeAgeTrans_fish[,,fit_yrs,,,,,]
    if(use_SizeAgeTrans_srv) SizeAgeTrans_srv_input[,,,,,,,,i] <- tmp_rep$SizeAgeTrans_srv[,,fit_yrs,,,,,]

  } # end i loop

  sim_list <- Setup_Sim_Biologicals(
    sim_list = sim_list, # simualtion list
    natmort_input = natmort_input, # natural mortality
    WAA_input = WAA_input, # weight at age
    WAA_fish_input = WAA_fish_input, # fishery weight at age
    WAA_srv_input = WAA_srv_input, # survey weight at age
    MatAA_input = replicate(n = n_sims, data$MatAA[,,fit_yrs,,,,drop = FALSE]), # maturity at age
    AgeingError_input = replicate(n = n_sims, data$AgeingError[fit_yrs,,,drop = FALSE]), # ageing error
    # fleet-specific ageing error, absent from data lists written before it existed,
    # in which case the operating model falls back on the shared matrix
    AgeingError_fish_input = if(is.null(data$AgeingError_fish)) NULL else replicate(n = n_sims, data$AgeingError_fish[fit_yrs,,,,drop = FALSE]),
    AgeingError_srv_input = if(is.null(data$AgeingError_srv)) NULL else replicate(n = n_sims, data$AgeingError_srv[fit_yrs,,,,drop = FALSE]),
    LenBinMap_input = data$LenBinMap, # model length bins onto the recorded ones, as the fit maps them
    CAAL_LenBinMap_input = data$CAAL_LenBinMap, # model length bins each age-at-length row covers
    SizeAgeTrans_input = if(data$fit_lengths == 0 || is.null(data$SizeAgeTrans) || all(is.na(data$SizeAgeTrans))) {
      NULL
    } else {
      replicate(n = n_sims, data$SizeAgeTrans[,,fit_yrs,,,,,drop = FALSE])
    },
    SizeAgeTrans_fish_input = SizeAgeTrans_fish_input, # fishery size-age keys
    SizeAgeTrans_srv_input = SizeAgeTrans_srv_input # survey size-age keys
  )

  # growth deviations, the fit's under conditional, drawn fresh at each replicate's own parameters under joint
  sim_list <- Setup_Sim_Growth_RE(sim_list, data, optim_parameters_list, rep = rep,
                                  pars_by_sim = if(sim_type == "joint") views$pars,
                                  rep_by_sim = if(sim_type == "joint") views$reps)

  # Movement
  tmp_Movement <- vector("list", n_sims)
  tmp_spawning_movement <- vector("list", n_sims)
  for(i in 1:n_sims) {
    tmp_Movement[[i]] <- views$reps[[i]]$Movement[,,,fit_yrs,,,,drop = FALSE]
    tmp_spawning_movement[[i]] <- views$reps[[i]]$sgl_seas_spawning_movement[,,,fit_yrs,,,drop = FALSE]
  } # end i loop
  sim_list$Movement <- bind_sims(tmp_Movement)
  sim_list$sgl_seas_spawning_movement <- bind_sims(tmp_spawning_movement)

  # Movement / mortality sequencing; absent for models built before this option existed
  sim_list$move_timing <- if(is.null(data$move_timing)) 0 else data$move_timing
  # How the matrix exponential is evaluated
  sim_list$expm_nsub <- if(is.null(data$move_expm_nsub)) 0 else data$move_expm_nsub
  # The instantaneous rate matrix only exists for an estimated CTMC, and is only needed for continuous movement
  if(sim_list$move_timing == 2) {
    tmp_Mrate <- vector("list", n_sims)
    for(i in 1:n_sims) {
      tmp_Mrate[[i]] <- views$reps[[i]]$Mrate[,,,fit_yrs,,,,drop = FALSE]
    } # end i loop
    sim_list$Mrate <- bind_sims(tmp_Mrate)

    # each step's rates and the steps, if the fit split its seasons
    if(!is.null(data$move_step_dat) && !is.null(views$reps[[1]]$Mrate_step)) {
      tmp_Mrate_step <- vector("list", n_sims)
      for(i in 1:n_sims) {
        tmp_Mrate_step[[i]] <- views$reps[[i]]$Mrate_step[,,,fit_yrs,,,,drop = FALSE]
      } # end i loop
      sim_list$move_steps <- list(
        seas = data$move_step_dat$seas,
        len = data$move_step_dat$len,
        Mrate = bind_sims(tmp_Mrate_step)
      )
    } # end if seasons are split into steps
  } else {
    sim_list$Mrate <- NULL
  }
  # movement deviations, the fit's under conditional, drawn fresh at each replicate's own parameters under joint
  sim_list <- Setup_Sim_Movement(sim_list, data, optim_parameters_list,
                                 pars_by_sim = if(sim_type == "joint") views$pars)

  # selectivity deviations, and F and discard mortality deviations the fit integrates out, the fit's under conditional and
  # drawn fresh at each replicate's own parameters under joint
  sim_list <- Setup_Sim_Fleet_Devs(sim_list, data, optim_parameters_list, random = random,
                                   pars_by_sim = if(sim_type == "joint") views$pars)

  # Setup Recruitment Processes ---------------------------------------------

  # under joint recruitment and the initial ages are drawn fresh from each replicate's penalty, unless a dsem links them
  draw_rec <- sim_type == "joint" && !("rec" %in% data$dsem_declared)

  # each replicate's steepness, sex ratio, stray rate, recruitment and seasonal recruitment apportionment
  h_input <- array(0, dim = c(n_pop, n_regions, n_yrs, n_sims))
  sexratio_input <- array(0, dim = c(n_pop, n_regions, n_yrs, n_sexes, n_sims))
  stray_rate_input <- array(0, dim = c(n_pop, n_yrs, n_sims))
  fit_Rec <- array(0, dim = c(n_pop, n_regions, n_yrs, n_sims))
  for(i in 1:n_sims) {
    tmp_rep <- views$reps[[i]] # report for this replicate
    h_input[,,,i] <- tmp_rep$h_trans # same steepness in every year
    sexratio_input[,,,,i] <- tmp_rep$sexratio[,,fit_yrs,]
    stray_rate_input[,,i] <- tmp_rep$stray_rate[,fit_yrs]
    fit_Rec[,,,i] <- tmp_rep$Rec[,,fit_yrs]
  } # end i loop

  # Seasonal proportions of recruitment. A joint self test draws new yearly deviations, so the operating
  # model gets the proportions without deviations, plus the sd and correlation to draw them with.
  # Otherwise it gets the fit's proportions as they are, and draws nothing.
  rec_seas_prop_model <- get_rec_prop_model_name(data$rec_seas_prop_model) # "none", "iid", "rw" or "ar1"
  draw_rec_seas_prop <- sim_type == "joint" && rec_seas_prop_model != "none"
  sigma_rec_seas_prop <- rec_seas_prop_rho <- 0
  rec_seas_prop_devs_input <- NULL

  if(draw_rec_seas_prop) {

    rec_seas_prop_input <- array(0, dim = c(n_pop, n_seas, n_sims))
    sigma_rec_seas_prop <- array(0, dim = c(n_pop, n_seas - 1, n_sims))
    rec_seas_prop_rho <- array(0, dim = c(n_pop, n_seas - 1, n_sims))
    rec_seas_prop_devs_input <- array(0, dim = c(n_pop, n_yrs, n_seas - 1, n_sims))

    for(i in 1:n_sims) {
      tmp_pars <- views$pars[[i]] # parameters of this replicate
      sigma_rec_seas_prop[,,i] <- exp(tmp_pars$ln_sigma_rec_seas_prop)
      if(rec_seas_prop_model == "ar1") rec_seas_prop_rho[,,i] <- rho_trans(tmp_pars$rec_seas_prop_rho)
      rec_seas_prop_devs_input[,,,i] <- tmp_pars$rec_seas_prop_devs # drawn over, except where fixed
      rec_seas_prop_input[,,i] <- views$reps[[i]]$base_rec_seas_prop # proportions without the deviations
    } # end i loop

    sim_list$rec_seas_prop_devs_est <- !is.na(data$map_rec_seas_prop_devs) # only estimated deviations are drawn

  } else {

    prop_dim <- dim(views$reps[[1]]$rec_seas_prop) # [pop, season], or [pop, year, season] when they differ by year
    rec_seas_prop_input <- array(0, dim = c(prop_dim, n_sims))
    for(i in 1:n_sims) {
      if(length(prop_dim) == 3) {
        rec_seas_prop_input[,,,i] <- views$reps[[i]]$rec_seas_prop
      } else {
        rec_seas_prop_input[,,i] <- views$reps[[i]]$rec_seas_prop
      }
    } # end i loop

  }

  # Population proportions of recruitment. Their base proportions are already in R0, so only the deviations
  # are passed. A joint self test draws over them, and any other keeps the fit's.
  rec_pop_prop_model <- get_rec_prop_model_name(data$rec_pop_prop_model) # "none", "iid", "rw" or "ar1"
  draw_rec_pop_prop <- sim_type == "joint" && rec_pop_prop_model != "none"
  sigma_rec_pop_prop <- rec_pop_prop_rho <- 0
  rec_pop_prop_devs_input <- NULL

  if(rec_pop_prop_model != "none") {

    sigma_rec_pop_prop <- array(0, dim = c(n_pop - 1, n_sims))
    rec_pop_prop_rho <- array(0, dim = c(n_pop - 1, n_sims))
    rec_pop_prop_devs_input <- array(0, dim = c(n_pop - 1, n_yrs, n_sims))

    for(i in 1:n_sims) {
      tmp_pars <- views$pars[[i]] # parameters of this replicate
      sigma_rec_pop_prop[,i] <- exp(tmp_pars$ln_sigma_rec_pop_prop)
      if(rec_pop_prop_model == "ar1") rec_pop_prop_rho[,i] <- rho_trans(tmp_pars$rec_pop_prop_rho)
      rec_pop_prop_devs_input[,,i] <- tmp_pars$rec_pop_prop_devs
    } # end i loop

    sim_list$rec_pop_prop_devs_est <- !is.na(data$map_rec_pop_prop_devs) # only estimated deviations are drawn

  }

  # under conditional recruitment goes in year by year as the fit has it; under joint drawn deviations go on the stock-recruit curve
  Rec_input <- NULL
  if(sim_type == "conditional") Rec_input <- fit_Rec

  # recruitment and initial age deviations, drawn from each replicate's penalty or kept at the replicate's own
  tmp_RecDevs <- vector("list", n_sims)
  tmp_InitDevs <- vector("list", n_sims)
  if(draw_rec) {
    # initial ages are drawn before recruitment, so a given seed gives the same draws
    for(i in 1:n_sims) {
      tmp_InitDevs[[i]] <- init_devs_past_fit(
        data = data,
        pars = views$pars[[i]],
        rep = views$reps[[i]],
        map_InitDevs = mapping$ln_InitDevs
      )
    } # end i loop
    for(i in 1:n_sims) {
      tmp_RecDevs[[i]] <- rec_devs_past_fit(
        data = data,
        pars = views$pars[[i]],
        rep = views$reps[[i]],
        n_cond_yrs = 0, # draw every year
        n_yrs = n_yrs,
        map_RecDevs = mapping$ln_RecDevs
      )
    } # end i loop
  } else {
    for(i in 1:n_sims) {
      tmp_InitDevs[[i]] <- views$pars[[i]]$ln_InitDevs
    } # end i loop
  } # end if drawing deviations

  ln_RecDevs_input <- NULL
  if(draw_rec) ln_RecDevs_input <- bind_sims(tmp_RecDevs)
  ln_InitDevs_input <- bind_sims(tmp_InitDevs)

  # R0 can have time blocks, so the operating model takes the year-by-year value rather than
  # R0's single reference-block value. identical in an unblocked model
  R0_input <- array(0, dim = c(n_pop, n_regions, n_yrs, n_sims))
  rinit_input <- array(0, dim = c(n_pop, n_regions, n_sims))
  for(i in seq_len(n_sims)) {
    rep_i <- views$reps[[i]]
    if(is.null(rep_i$R0_yr)) {
      R0_by_yr <- matrix(rep_i$R0, n_pop, n_yrs)
    } else {
      R0_by_yr <- matrix(rep_i$R0_yr, n_pop, ncol(rep_i$R0_yr))[, pmin(1:n_yrs, ncol(rep_i$R0_yr)), drop = FALSE] # years past its end take its last year
    }
    for(p in 1:n_pop) {
      for(r in 1:n_regions) {
        R0_input[p,r,,i] <- R0_by_yr[p,] * rep_i$rec_region_prop[p,r]
        rinit_input[p,r,i] <- rep_i$rinit[p] * rep_i$rec_region_prop[p,r]
      } # end r loop
    } # end p loop
  } # end i loop

  sim_list <- Setup_Sim_Rec(
    sim_list = sim_list,
    spawn_seas = data$spawn_seas, # spawning season
    do_recruits_move = data$do_recruits_move, # whether recruits move
    t_spawn = data$t_spawn, # spawn timing
    init_age_strc = data$init_age_strc, # initilaizing age structure
    h_input = h_input, # steepness
    R0_input = R0_input, # R0 by year
    rinit_input = rinit_input,
    use_rinit = data$use_rinit,
    sexratio_input = sexratio_input, # sex ratio
    # the fit's own; recruitment and the initial ages are supplied below, drawn under Wt_Rec and Wt_Init_Rec where they are drawn
    ln_sigmaR = optim_parameters_list$ln_sigmaR,
    sigmaR_switch = if(is.null(data$sigmaR_switch)) 1 else data$sigmaR_switch, # first year on the late sigmaR, as the fit reads it
    Rec_input = Rec_input, # recruitment
    ln_RecDevs_input = ln_RecDevs_input, # recruitment deviations
    ln_InitDevs_input = ln_InitDevs_input, # initial age deviations
    stray_rate_input = stray_rate_input, # stray rates
    use_spawning_movement = data$use_spawning_movement, # whether the spawning movement applies, as in the fit
    rec_seas_prop_input = rec_seas_prop_input, # seasonal recruitment apportionment
    rec_seas_prop_model = if(draw_rec_seas_prop) rec_seas_prop_model else "none", # its yearly deviations, when drawn
    sigma_rec_seas_prop = sigma_rec_seas_prop,
    rec_seas_prop_rho = rec_seas_prop_rho,
    rec_seas_prop_devs_input = rec_seas_prop_devs_input,
    rec_pop_prop_model = if(draw_rec_pop_prop) rec_pop_prop_model else "none", # yearly deviations of the population proportions, when drawn
    sigma_rec_pop_prop = sigma_rec_pop_prop,
    rec_pop_prop_rho = rec_pop_prop_rho,
    rec_pop_prop_devs_input = rec_pop_prop_devs_input,
    rec_settle_frac = data$rec_settle_frac, # when in the season recruits settle

    # Not needed; already specified in Rec_input and ln_InitDevs_input
    recruitment_opt = data$rec_model,
    rec_dd = data$rec_dd,
    init_dd = data$rec_dd,
    rec_lag = data$rec_lag,
    # the per-recruit reference year has to match the fit, or the operating model and the
    # estimation model build S0 from different biology and the self test measures that gap
    SR_ref_yr = if(is.null(data$SR_ref_yr)) 1 else data$SR_ref_yr,
    # the operating model draws recruitment under the process the fit was estimated with
    RecDevs_model = c("iid", "rw", "ar1")[if(is.null(data$RecDevs_model)) 1 else data$RecDevs_model],
    RecDevs_rho = if(is.null(optim_parameters_list$RecDevs_rho)) {
      array(0, dim = c(n_pop, n_regions))
    } else {
      rho_trans(array(optim_parameters_list$RecDevs_rho, dim = c(n_pop, n_regions)))
    }
  )

  # Setup Numbers At Age State ----------------------------------------------
  if(isTRUE(data$NAA_re > 0)) {

    # figure out eta from NAA PE
    naa_codes <- c("none", "iid", "1dar1_a", "1dar1_y", "2dar1", "3dcond", "3dmarg")
    ny_state <- n_yrs
    tmp_eta <- vector("list", n_sims)
    for(i in 1:n_sims) {
      tmp_eta[[i]] <- naa_eta_from_fit(
        ln_NAA = views$pars[[i]]$ln_NAA,
        NAA_pred = views$reps[[i]]$NAA_pred,
        data = data,
        n_yrs = ny_state
      )
    } # end i loop
    eta <- bind_sims(tmp_eta)

    sim_list <- Setup_Sim_NAA_state(
      sim_list = sim_list,
      NAA_re = naa_codes[data$NAA_re + 1],
      NAA_re_ages = data$naa_re_ages,
      NAA_re_years = data$naa_re_yrs[data$naa_re_yrs <= ny_state],
      NAA_re_seasons = data$naa_re_seas,
      naa_eta_input = if(sim_type == "conditional") eta
    )

    # the fit's process, its sd and correlations, and under joint each replicate's own, which its fresh draw reads
    naa_process <- naa_process_from_fit(data, optim_parameters_list)
    sim_list[names(naa_process)] <- naa_process
    if(sim_type == "joint") {
      sim_list$naa_process_by_sim <- vector("list", n_sims)
      for(i in 1:n_sims) {
        sim_list$naa_process_by_sim[[i]] <- naa_process_from_fit(data, views$pars[[i]])
      } # end i loop
    } # end if joint
  }

  # Catchability Stuff -------------------------------------------------
  sim_list$n_cond_yrs <- n_cond_yrs # the leading years whose catchability, movement and growth deviations are the fit's
  sim_list$ln_fish_q_devs <- ln_fish_q_devs
  sim_list$ln_srv_q_devs <- ln_srv_q_devs

  # under joint the process the fit penalizes, with its forms, each replicate's own sigma and correlation, and only the cells it estimates
  if(sim_type == "joint" && any(c(data$fish_q_model, data$srv_q_model) %in% c(2, 3, 4))) {

    # each replicate's own process error parameters
    sigma_fish_q <- vector("list", n_sims)
    sigma_srv_q <- vector("list", n_sims)
    fish_q_rho <- vector("list", n_sims)
    srv_q_rho <- vector("list", n_sims)
    for(i in 1:n_sims) {
      sigma_fish_q[[i]] <- exp(views$pars[[i]]$ln_sigma_fish_q)
      sigma_srv_q[[i]] <- exp(views$pars[[i]]$ln_sigma_srv_q)
      fish_q_rho[[i]] <- rho_trans(views$pars[[i]]$fish_q_rho)
      srv_q_rho[[i]] <- rho_trans(views$pars[[i]]$srv_q_rho)
    } # end i loop

    q_forms <- c("none", "iid", "rw", "ar1", "dsem") # the fit's codes, in order
    sim_list <- Setup_Sim_q_devs(
      sim_list = sim_list,
      fish_q_model = q_forms[data$fish_q_model],
      srv_q_model = q_forms[data$srv_q_model],
      sigma_fish_q = bind_sims(sigma_fish_q),
      sigma_srv_q = bind_sims(sigma_srv_q),
      fish_q_rho = bind_sims(fish_q_rho),
      srv_q_rho = bind_sims(srv_q_rho),
      fish_q_rw_init_sigma = if(is.null(data$fish_q_rw_init_sigma)) NA else data$fish_q_rw_init_sigma,
      srv_q_rw_init_sigma = if(is.null(data$srv_q_rw_init_sigma)) NA else data$srv_q_rw_init_sigma
    )
    # a year outside q_re_years or a region with no index keeps the fit's value
    est_cells <- function(map) if(is.null(map)) NULL else !is.na(map[,fit_yrs,,drop = FALSE])
    sim_list$fish_q_devs_est <- est_cells(data$map_ln_fish_q_devs)
    sim_list$srv_q_devs_est <- est_cells(data$map_ln_srv_q_devs)
  }

  # Setup DSEM --------------------------------------------------------------
  # conditional keeps the dsem's states at the fit; joint draws them fresh from each replicate's own arrows
  if(!is.null(data$dsem_model)) {
    sim_list <- Setup_Sim_DSEM(sim_list, data, optim_parameters_list, rep = rep, condition_on_fit = sim_type == "conditional",
                               pars_by_sim = if(sim_type == "joint") views$pars else NULL,
                               rep_by_sim = if(sim_type == "joint") views$reps else NULL)
  }

  # Setup Tagging -----------------------------------------------------------

  # tags released in each event, and the release table
  if(!is.na(sum(data$conv_tagged_fish))) {
    n_tags_rel_input <- apply(data$conv_tagged_fish, 1, sum)
  } else {
    n_tags_rel_input <- NA
  }
  if(exists("conv_tag_release_indicator", data)) {
    conv_tag_release_indicator <- data$conv_tag_release_indicator
  } else {
    conv_tag_release_indicator <- NA
  }

  # each replicate's tag reporting rates
  conv_tag_fish_reporting_input <- NULL
  if(!is.null(rep$conv_tag_fish_reporting)) {
    tmp_reporting <- vector("list", n_sims)
    for(i in 1:n_sims) {
      tmp_reporting[[i]] <- views$reps[[i]]$conv_tag_fish_reporting
    } # end i loop
    conv_tag_fish_reporting_input <- bind_sims(tmp_reporting)
  }

  sim_list <- Setup_Sim_Tagging(
    sim_list = sim_list, # simulation list
    conv_tag_max_liberty = data$conv_tag_max_liberty, # maximum tag liberty
    conv_tag_t_tagging = data$conv_tag_t_tagging, # time of tagging
    n_tags_rel_input = n_tags_rel_input * data$Wt_Tagging,  # number of tags to release per event
    conv_tag_release_indicator = conv_tag_release_indicator,  # tag release indicator
    ln_init_conv_tag_mort = optim_parameters_list$ln_init_conv_tag_mort,  # inital tagging mortality
    ln_conv_tag_shed = optim_parameters_list$ln_conv_tag_shed, # chronic tag shedding
    conv_tag_fish_reporting_input = conv_tag_fish_reporting_input, # tag reporting rates
    use_conv_fish_tagging = data$use_conv_fish_tagging, # whether or not tagging is used / simulated
    conv_fish_tag_like = data$conv_fish_tag_like, # tag likelihood
    ln_conv_fish_tag_theta = optim_parameters_list$ln_conv_fish_tag_theta, # tag overdispersion, the fit's
    conv_tag_pop_pool = data$conv_tag_pop_pool, # recaptures the fit pools into one count
    conv_tag_age_pool = data$conv_tag_age_pool,
    conv_tag_sex_pool = data$conv_tag_sex_pool,
    # the fit's releases by age, released as they were
    conv_tagged_fish_input = if(!anyNA(data$conv_tagged_fish)) data$conv_tagged_fish * data$Wt_Tagging,
    # a data list built before the setup stored a release platform takes the default
    conv_tag_release_platform = if(is.null(data$conv_tag_release_platform)) {
      default_tag_release_platform(conv_tag_release_indicator)
    } else data$conv_tag_release_platform,
    conv_fish_tag_attr = data$conv_fish_tag_attr # tag attributes
  )

  # the refits read these back out of sim_list, so both sides use the same error
  if(isTRUE(perfect_data)) sim_list <- make_data_perfect(sim_list)


  # Run Simulation ----------------------------------------------------------

  # storage for the report values, then the parameters, then the sdreport
  n_store <- length(what) + length(what_par) + 1
  store_res_list <- vector("list", n_store) # get list
  names(store_res_list) <- c(what, what_par, "sd_rep") # name list
  for(j in seq_along(c(what, what_par))) {
    store_res_list[[j]] <- vector("list", n_sims) # stick in n_sims lists into storage
  } # end j loop
  if(do_sdrep == TRUE) store_res_list[[n_store]] <- vector("list", n_sims)
  sim_obj <- Simulate_Pop_Static(sim_list = sim_list, output_path = output_path) # get simulated datasets

  # simulated comps on other bins than the data would be poured into the wrong cells below, so refuse them
  comp_sources <- c("FishAgeComps", "FishAgeComps_pop", "FishAgeComps_discard", "FishAgeComps_discard_pop",
                    "SrvAgeComps", "SrvAgeComps_pop")
  if(data$fit_lengths != 0) {
    comp_sources <- c(comp_sources, "FishLenComps", "FishLenComps_pop", "FishLenComps_discard", "FishLenComps_discard_pop",
                      "SrvLenComps", "SrvLenComps_pop", "Fish_caal", "Srv_caal")
  }
  for(comp_source in comp_sources) {
    if(!any(data[[paste0("Use", comp_source)]] == 1)) next # not fit, so not written back
    sim_dims <- dim(sim_obj[[paste0("Obs", comp_source)]])
    data_dims <- dim(data[[paste0("Obs", comp_source)]])
    if(!identical(as.numeric(sim_dims[-length(sim_dims)]), as.numeric(data_dims))) {
      stop("simulation_self_test: the operating model drew Obs", comp_source, " as ", paste(sim_dims[-length(sim_dims)], collapse = " x "),
           " but the data are ", paste(data_dims, collapse = " x "), ". The observed age or length bins of the two do not match.")
    }
  } # end comp_source loop

  if(do_par == FALSE) {

    for(i in 1:n_sims) {

      refit_ok <- tryCatch({

        # the replicate's simulated data, with priors, weights and observation error set for the refit
        refit_inputs <- self_test_refit_inputs(i, data, parameters, prior_means, views, sim_obj, sim_list)
        tmp_data <- refit_inputs$data
        tmp_pars <- refit_inputs$pars

        # Fit model
        fit_i <- fit_model(
          data = tmp_data,
          parameters = tmp_pars,
          mapping = mapping,
          random = random,
          newton_loops = newton_loops,
          silent = TRUE
        )

        # Populate results into store list
        for(j in seq_along(what)) {
          store_res_list[[j]][[i]] <- fit_i$rep[[what[j]]]
        } # end j loop
        if(length(what_par) > 0) {
          est_pars <- fit_i$env$parList(par = fit_i$env$last.par.best) # name the argument, the bare first one is fixed effects only
          for(j in seq_along(what_par)) {
            store_res_list[[length(what) + j]][[i]] <- est_pars[[what_par[j]]]
          } # end j loop
        }

        # a failed sdreport is NA
        if(do_sdrep == TRUE) store_res_list[[n_store]][[i]] <- tryCatch(RTMB::sdreport(fit_i), error = function(e) NA)
        TRUE

      }, error = function(e) {
        # Skip failed simulations, saying why
        warning(sprintf("simulation %d failed: %s", i, conditionMessage(e)), call. = FALSE)
        FALSE
      })

      # a failed refit is NA throughout
      if(!refit_ok) {
        for(j in seq_along(c(what, what_par))) {
          store_res_list[[j]][[i]] <- NA
        } # end j loop
        if(do_sdrep == TRUE) store_res_list[[n_store]][[i]] <- NA
      }

    } # end i loop

    # Convert result lists to array
    for(j in seq_along(c(what, what_par))) {
      store_res_list[[j]] <- simplify2array(fill_failed_replicates(store_res_list[[j]]))
    } # end j loop

  } # not doing parallelization

  if(do_par == TRUE) {

    # initialize cores
    if(is.null(n_cores)) n_cores <- parallel::detectCores() - 1
    options(future.globals.maxSize = 5e3 * 1024^2)  # increase parrlalel size
    future::plan(future::multisession, workers = n_cores) # set up cores
    progressr::with_progress({
      p <- progressr::progressor(along = 1:n_sims) # progress bar

      sim_results <- future.apply::future_lapply(1:n_sims, function(i) {

        tryCatch({

          # the replicate's simulated data, with priors, weights and observation error set for the refit
          refit_inputs <- self_test_refit_inputs(i, data, parameters, prior_means, views, sim_obj, sim_list)
          tmp_data <- refit_inputs$data
          tmp_pars <- refit_inputs$pars

          # Fit model
          fit_i <- fit_model(
            data = tmp_data,
            parameters = tmp_pars,
            mapping = mapping,
            random = random,
            newton_loops = newton_loops,
            silent = TRUE
          )

          # Extract what we need and return
          result <- list()
          for(j in seq_along(what)) {
            result[[what[j]]] <- fit_i$rep[[what[j]]]
          } # end j loop
          if(length(what_par) > 0) {
            est_pars <- fit_i$env$parList(par = fit_i$env$last.par.best) # name the argument, the bare first one is fixed effects only
            for(j in seq_along(what_par)) {
              result[[what_par[j]]] <- est_pars[[what_par[j]]]
            } # end j loop
          }

          # a failed sdreport is NA
          if(do_sdrep == TRUE) result[[n_store]] <- tryCatch(RTMB::sdreport(fit_i), error = function(e) NA)

          p() # update progress
          return(result)

        }, error = function(e) {
          # Skip failed simulations, saying why
          warning(sprintf("simulation %d failed: %s", i, conditionMessage(e)), call. = FALSE)
          result <- list()
          for(j in seq_along(what)) {
            result[[what[j]]] <- NA
          } # end j loop
          for(j in seq_along(what_par)) {
            result[[what_par[j]]] <- NA
          } # end j loop
          if(do_sdrep == TRUE) result[[n_store]] <- NA

          p() # update progress
          return(result)
        })

      }, future.seed = TRUE)

      future::plan(future::sequential)  # Reset
    })

    # Populate results from parallel run
    for(i in 1:n_sims) {
      for(j in seq_along(c(what, what_par))) {
        store_res_list[[j]][[i]] <- sim_results[[i]][[c(what, what_par)[j]]]
      } # end j loop
      if(do_sdrep == TRUE) store_res_list[[n_store]][[i]] <- sim_results[[i]][[n_store]]
    } # end i loop

    # Convert result lists to array
    for(j in seq_along(c(what, what_par))) {
      store_res_list[[j]] <- simplify2array(fill_failed_replicates(store_res_list[[j]]))
    } # end j loop
  }

  # truth is the OM's own value where it holds one, else the fit's (under joint the replicate's draw). parameters with
  # no replicate dim in the OM ran at the fit's, and a weighted catch or discard sd at the sd over the root of the weight
  fit_valued_pattern <- paste0("^ln_sigma(C|D|CAA|DAA|SrvIdxAA|FishIdx|SrvIdx)(_pop)?$|_theta(_agg)?$|_corr_pars(_agg)?$",
                               "|^trans_rho_|^ln_conv_tag_shed$|^ln_init_conv_tag_mort$")
  fit_valued <- grepl(fit_valued_pattern, what_par)
  deweighted <- what_par %in% c("ln_sigmaC", "ln_sigmaC_pop", "ln_sigmaD", "ln_sigmaD_pop")
  fit_value <- function(w, j) {
    if(deweighted[j] && !is.null(sim_list[[w]]) && identical(dim(sim_list[[w]]), dim(views$fit_pars[[w]]))) return(sim_list[[w]])
    return(views$fit_pars[[w]])
  }

  # each replicate's true reported quantities
  truth_what <- vector("list", length(what))
  names(truth_what) <- what
  for(j in seq_along(what)) {
    truth_by_sim <- vector("list", n_sims)
    for(i in 1:n_sims) {
      tmp_truth <- om_truth(
        om_arr = sim_obj[[what[j]]],
        fit_arr = views$reps[[i]][[what[j]]],
        sim = i,
        n_sims = n_sims
      )
      if(!is.null(tmp_truth)) truth_by_sim[[i]] <- tmp_truth # assigning NULL would drop the replicate
    } # end i loop
    truth_what[[j]] <- simplify2array(truth_by_sim)
  } # end j loop

  # and true parameters
  truth_par <- vector("list", length(what_par))
  names(truth_par) <- what_par
  for(j in seq_along(what_par)) {
    truth_by_sim <- vector("list", n_sims)
    for(i in 1:n_sims) {
      fit_arr <- if(fit_valued[j]) fit_value(what_par[j], j) else views$pars[[i]][[what_par[j]]]
      tmp_truth <- om_truth(
        om_arr = sim_obj[[what_par[j]]],
        fit_arr = fit_arr,
        sim = i,
        n_sims = n_sims
      )
      if(!is.null(tmp_truth)) truth_by_sim[[i]] <- tmp_truth
    } # end i loop
    truth_par[[j]] <- simplify2array(truth_by_sim)
  } # end j loop

  store_res_list$truth <- c(truth_what, truth_par)

  # perfect data were drawn at make_data_perfect's sd rather than the fit's, so that is the true observation sd
  if(isTRUE(perfect_data)) {
    perfect_sd_names <- c("ln_sigmaC", "ln_sigmaC_pop", "ln_sigmaD", "ln_sigmaD_pop",
                          "ln_sigmaCAA", "ln_sigmaDAA", "ln_sigmaSrvIdxAA",
                          "ln_sigmaCAA_pop", "ln_sigmaDAA_pop", "ln_sigmaSrvIdxAA_pop",
                          "ln_sigmaFishIdx", "ln_sigmaFishIdx_pop", "ln_sigmaSrvIdx", "ln_sigmaSrvIdx_pop")
    for(w in intersect(what_par, perfect_sd_names)) {
      store_res_list$truth[[w]][] <- log(1e-3)
    } # end w loop
  }

  return(store_res_list)

} # end function

#' Extract simulated data into SPoRC estimation model format
#'
#' Subsets the biological, tagging, fishery and survey arrays of a simulation environment
#' to years \code{1:y} and replicate \code{sim}, for use in
#' \code{\link{Setup_Mod_Biologicals}}, \code{\link{Setup_Mod_Catch_and_F}},
#' \code{\link{Setup_Mod_SrvIdx_and_Comps}} and \code{\link{Setup_Mod_Tagging}}. The
#' \code{Use*} indicators are set to 1 where an observation is present and positive.
#'
#' @param sim_env Simulation environment or list from \code{\link{Simulate_Pop_Static}} or
#'   \code{\link{Setup_sim_env}}.
#' @param y Last year to extract, so years \code{1:y} are kept.
#' @param sim Simulation replicate to extract.
#'
#' @return A named list, with \code{y} years in every year dimension:
#'   \describe{
#'     \item{Biologicals}{\code{WAA} \code{[n_pop x n_regions x y x n_seas x n_ages x
#'       n_sexes]}, \code{WAA_fish} and \code{WAA_srv} (with a fleet dimension),
#'       \code{MatAA}, \code{SizeAgeTrans}, \code{AgeingError} \code{[y x n_ages x
#'       n_obs_ages]}, \code{AgeingError_fish} and \code{AgeingError_srv} (\code{NULL} when
#'       fleets share one matrix), \code{LenBinMap} and \code{CAAL_LenBinMap}.}
#'     \item{Tagging}{\code{use_conv_fish_tagging}, \code{conv_tag_release_indicator},
#'       \code{obs_conv_tag_fish_recap}, \code{conv_tagged_fish},
#'       \code{conv_tagged_fish_attr} and \code{n_tag_cohorts}, for cohorts released in
#'       \code{1:y} (\code{NULL} under \code{use_conv_fish_tagging = 0}).}
#'     \item{Catch, discards and indices}{\code{ObsCatch}, \code{ObsDiscard},
#'       \code{ObsFishIdx} and \code{ObsSrvIdx}, with their observation error
#'       (\code{ln_sigmaC}, \code{ln_sigmaD} or \code{_SE}) and \code{Use} arrays. An index
#'       with a coefficient of variation (\code{FishIdx_CV} or \code{SrvIdx_CV}) has a
#'       \code{_SE} of that times the observed index, for years outside of its covariance.}
#'     \item{Compositions}{Fishery and survey age and length compositions
#'       (\code{ObsFishAgeComps}, \code{ObsSrvLenComps}, and so on), with their
#'       \code{ISS_*} and \code{Use*} arrays. Fishery compositions also have
#'       \code{_discard} versions. Length compositions are \code{NULL} when there is no
#'       size-age transition matrix.}
#'     \item{Conditional age-at-length}{\code{ObsFish_caal} and \code{ObsSrv_caal}, with
#'       their \code{ISS_*} and \code{Use*} arrays.}
#'     \item{At-age data}{\code{ObsCatchAA}, \code{ObsDiscardAA} and \code{ObsSrvIdxAA},
#'       with their \code{_SE} arrays and the operating model's own \code{Use} arrays,
#'       since a normal draw can be at or below zero. \code{NULL} when none are
#'       simulated.}
#'   }
#'   Each fishery and survey data source also has a population-specific (\code{_pop})
#'   version.
#'
#' @seealso \code{\link{Setup_Mod_Biologicals}}, \code{\link{Setup_Mod_Catch_and_F}},
#'   \code{\link{Setup_Mod_SrvIdx_and_Comps}}, \code{\link{Setup_Mod_Tagging}},
#'   \code{\link{Simulate_Pop_Static}}, \code{\link{Setup_sim_env}}
#'
#' @export simulation_data_to_SPoRC
#' @family Simulation Setup
simulation_data_to_SPoRC <- function(sim_env,
                                     y,
                                     sim) {

  # model dimensions, over years 1:y
  n_pop <- sim_env$n_pop
  n_regions <- sim_env$n_regions
  n_seas <- sim_env$n_seas
  n_ages <- sim_env$n_ages
  n_lens <- sim_env$n_lens
  n_sexes <- sim_env$n_sexes
  n_fish_fleets <- sim_env$n_fish_fleets
  n_srv_fleets <- sim_env$n_srv_fleets
  n_obs_ages <- dim(sim_env$AgeingError)[3] # observed ages the age data sit on
  n_obs_lens <- if(is.null(sim_env$n_obs_lens)) sim_env$n_lens else sim_env$n_obs_lens # length bins the comps are recorded on
  n_caal_lens <- if(is.null(sim_env$n_caal_lens)) sim_env$n_lens else sim_env$n_caal_lens # age-at-length rows
  yrs <- 1:y
  n_yrs <- length(yrs)
  has_lens <- !is.null(n_lens) # length compositions are extracted only for a model with lengths

  # dims of the extracted arrays
  bio_dim <- c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes)
  fish_dim <- c(n_regions, n_yrs, n_seas, n_fish_fleets) # catch, discards and indices
  srv_dim <- c(n_regions, n_yrs, n_seas, n_srv_fleets)
  fish_aa_dim <- c(n_regions, n_yrs, n_seas, n_obs_ages, n_sexes, n_fish_fleets) # age compositions and at-age data
  srv_aa_dim <- c(n_regions, n_yrs, n_seas, n_obs_ages, n_sexes, n_srv_fleets)
  fish_aa_pop_dim <- c(n_pop, fish_aa_dim)
  srv_aa_pop_dim <- c(n_pop, srv_aa_dim)
  fish_len_dim <- c(n_regions, n_yrs, n_seas, n_obs_lens, n_sexes, n_fish_fleets) # length compositions
  srv_len_dim <- c(n_regions, n_yrs, n_seas, n_obs_lens, n_sexes, n_srv_fleets)
  fish_iss_dim <- c(n_regions, n_yrs, n_seas, n_sexes, n_fish_fleets) # composition sample sizes
  srv_iss_dim <- c(n_regions, n_yrs, n_seas, n_sexes, n_srv_fleets)

  # Biologicals
  WAA <- array(sim_env$WAA[,,yrs,,,,sim, drop = FALSE], dim = bio_dim)
  WAA_fish <- array(sim_env$WAA_fish[,,yrs,,,,,sim, drop = FALSE], dim = c(bio_dim, n_fish_fleets))
  WAA_srv <- array(sim_env$WAA_srv[,,yrs,,,,,sim, drop = FALSE], dim = c(bio_dim, n_srv_fleets))
  MatAA <- array(sim_env$MatAA[,,yrs,,,,sim, drop = FALSE], dim = bio_dim)
  SizeAgeTrans <- if(!is.null(sim_env$SizeAgeTrans)) {
    array(sim_env$SizeAgeTrans[,,yrs,,,,,sim, drop = FALSE], dim = c(n_pop, n_regions, n_yrs, n_seas, n_lens, n_ages, n_sexes))
  } else NULL
  AgeingError <- array(sim_env$AgeingError[yrs,,,sim, drop = FALSE],
                       dim = c(n_yrs, dim(sim_env$AgeingError)[2], dim(sim_env$AgeingError)[3]))
  # the fleet-specific matrices the estimation model reads, peeled to the same years
  AgeingError_fish <- if(is.null(sim_env$AgeingError_fish)) NULL else {
    array(sim_env$AgeingError_fish[yrs,,,,sim, drop = FALSE], dim = c(n_yrs, dim(sim_env$AgeingError_fish)[2:4]))
  }
  AgeingError_srv <- if(is.null(sim_env$AgeingError_srv)) NULL else {
    array(sim_env$AgeingError_srv[yrs,,,,sim, drop = FALSE], dim = c(n_yrs, dim(sim_env$AgeingError_srv)[2:4]))
  }

  # Tagging
  if(any(sim_env$use_conv_fish_tagging == 1)) {
    keep_tag_cohorts <- which(sim_env$conv_tag_release_indicator[,2] %in% yrs)
    conv_tag_release_indicator <- sim_env$conv_tag_release_indicator[keep_tag_cohorts,,drop = FALSE]
    # dims without the replicate, with the cohort dim cut to the cohorts kept
    recap_dim <- dim(sim_env$obs_conv_tag_fish_recap)[-9]
    recap_dim[3] <- length(keep_tag_cohorts)
    tagged_dim <- dim(sim_env$conv_tagged_fish)[-5]
    tagged_dim[1] <- length(keep_tag_cohorts)
    tagged_attr_dim <- dim(sim_env$conv_tagged_fish_attr)[-5]
    tagged_attr_dim[1] <- length(keep_tag_cohorts)
    obs_conv_tag_fish_recap <- array(sim_env$obs_conv_tag_fish_recap[,,keep_tag_cohorts,,,,,,sim, drop = FALSE], dim = recap_dim)
    conv_tagged_fish <- array(sim_env$conv_tagged_fish[keep_tag_cohorts,,,,sim, drop = FALSE], dim = tagged_dim)
    conv_tagged_fish_attr <- array(sim_env$conv_tagged_fish_attr[keep_tag_cohorts,,,,sim, drop = FALSE], dim = tagged_attr_dim)
    n_tag_cohorts <- nrow(conv_tag_release_indicator)
  } else {
    conv_tag_release_indicator = obs_conv_tag_fish_recap = conv_tagged_fish = conv_tagged_fish_attr = n_tag_cohorts = NULL
  }

  # Fishery Landed Catches
  ObsCatch <- array(sim_env$ObsCatch[,yrs,,,sim, drop = FALSE], dim = fish_dim)
  ln_sigmaC <- array(sim_env$ln_sigmaC[,yrs,,, drop = FALSE], dim = fish_dim)
  UseCatch <- array(0, dim = dim(ObsCatch))
  UseCatch[!is.na(ObsCatch) & ObsCatch > 0] <- 1

  # Population-specific catches
  ObsCatch_pop <- array(sim_env$ObsCatch_pop[,,yrs,,,sim, drop = FALSE], dim = c(n_pop, fish_dim))
  UseCatch_pop <- array(0, dim = dim(ObsCatch_pop))
  UseCatch_pop[!is.na(ObsCatch_pop) & ObsCatch_pop > 0] <- 1
  ln_sigmaC_pop <- array(sim_env$ln_sigmaC_pop[,,yrs,,, drop = FALSE], dim = c(n_pop, fish_dim))

  # Discards
  ObsDiscard <- array(sim_env$ObsDiscard[,yrs,,,sim, drop = FALSE], dim = fish_dim)
  ln_sigmaD <- array(sim_env$ln_sigmaD[,yrs,,, drop = FALSE], dim = fish_dim)
  UseDiscard <- array(0, dim = dim(ObsDiscard))
  UseDiscard[!is.na(ObsDiscard) & ObsDiscard > 0] <- 1

  # Population-specific discards
  ObsDiscard_pop <- array(sim_env$ObsDiscard_pop[,,yrs,,,sim, drop = FALSE], dim = c(n_pop, fish_dim))
  ln_sigmaD_pop <- array(sim_env$ln_sigmaD_pop[,,yrs,,, drop = FALSE], dim = c(n_pop, fish_dim))
  UseDiscard_pop <- array(0, dim = dim(ObsDiscard_pop))
  UseDiscard_pop[!is.na(ObsDiscard_pop) & ObsDiscard_pop > 0] <- 1

  # Fishery Indices
  ObsFishIdx <- array(sim_env$ObsFishIdx[,yrs,,,sim, drop = FALSE], dim = fish_dim)
  ObsFishIdx_SE <- array(sim_env$ObsFishIdx_SE[,yrs,,, drop = FALSE], dim = fish_dim)
  UseFishIdx <- array(0, dim = dim(ObsFishIdx))
  UseFishIdx[!is.na(ObsFishIdx) & ObsFishIdx > 0] <- 1

  # fleets with a cv, where the sd is the cv times the observed index outside of the covariance
  for(f in seq_len(n_fish_fleets)) {
    if(is.null(sim_env$FishIdx_CV) || is.na(sim_env$FishIdx_CV[f])) next
    for(r in seq_len(n_regions)) {
      for(yr in yrs) {
        for(seas in seq_len(n_seas)) {
          ObsFishIdx_SE[r,yr,seas,f] <- get_idx_cv_sd(sim_env$fish_idx_mvn[[f]], r, yr, seas, sim_env$FishIdx_CV[f], ObsFishIdx[r,yr,seas,f])
        } # end seas loop
      } # end yr loop
    } # end r loop
  } # end f loop

  # Population-specific fishery indices
  ObsFishIdx_pop <- array(sim_env$ObsFishIdx_pop[,,yrs,,,sim, drop = FALSE], dim = c(n_pop, fish_dim))
  UseFishIdx_pop <- array(0, dim = dim(ObsFishIdx_pop))
  UseFishIdx_pop[!is.na(ObsFishIdx_pop) & ObsFishIdx_pop > 0] <- 1
  ObsFishIdx_pop_SE <- array(sim_env$ObsFishIdx_pop_SE[,,yrs,,, drop = FALSE], dim = c(n_pop, fish_dim))

  # Retained Fishery Compositions
  ObsFishAgeComps <- array(sim_env$ObsFishAgeComps[,yrs,,,,, sim, drop = FALSE], dim = fish_aa_dim)
  ISS_FishAgeComps <- array(sim_env$ISS_FishAgeComps[,yrs,,,, sim, drop = FALSE], dim = fish_iss_dim)
  UseFishAgeComps <- apply(ObsFishAgeComps, c(1,2,3,6), sum)
  UseFishAgeComps[!is.na(UseFishAgeComps) & UseFishAgeComps > 0] <- 1

  ObsFishLenComps <- ISS_FishLenComps <- NULL
  UseFishLenComps <- array(0, dim = fish_dim)
  if(has_lens) {
    ObsFishLenComps <- array(sim_env$ObsFishLenComps[,yrs,,,,, sim, drop = FALSE], dim = fish_len_dim)
    ISS_FishLenComps <- array(sim_env$ISS_FishLenComps[,yrs,,,, sim, drop = FALSE], dim = fish_iss_dim)
    UseFishLenComps <- apply(ObsFishLenComps, c(1,2,3,6), sum)
    UseFishLenComps[!is.na(UseFishLenComps) & UseFishLenComps > 0] <- 1
  }

  # Population-specific retained fishery compositions
  ObsFishAgeComps_pop <- array(sim_env$ObsFishAgeComps_pop[,,yrs,,,,,sim, drop = FALSE], dim = fish_aa_pop_dim)
  ISS_FishAgeComps_pop <- array(sim_env$ISS_FishAgeComps_pop[,,yrs,,,, sim, drop = FALSE], dim = c(n_pop, fish_iss_dim))
  UseFishAgeComps_pop <- apply(ObsFishAgeComps_pop, c(1,2,3,4,7), sum)
  UseFishAgeComps_pop[!is.na(UseFishAgeComps_pop) & UseFishAgeComps_pop > 0] <- 1

  ObsFishLenComps_pop <- ISS_FishLenComps_pop <- NULL
  UseFishLenComps_pop <- array(0, dim = c(n_pop, fish_dim))
  if(has_lens) {
    ObsFishLenComps_pop <- array(sim_env$ObsFishLenComps_pop[,,yrs,,,,,sim, drop = FALSE], dim = c(n_pop, fish_len_dim))
    ISS_FishLenComps_pop <- array(sim_env$ISS_FishLenComps_pop[,,yrs,,,, sim, drop = FALSE], dim = c(n_pop, fish_iss_dim))
    UseFishLenComps_pop <- apply(ObsFishLenComps_pop, c(1,2,3,4,7), sum)
    UseFishLenComps_pop[!is.na(UseFishLenComps_pop) & UseFishLenComps_pop > 0] <- 1
  }

  # Discarded Fishery Compositions
  ObsFishAgeComps_discard <- array(sim_env$ObsFishAgeComps_discard[,yrs,,,,, sim, drop = FALSE], dim = fish_aa_dim)
  ISS_FishAgeComps_discard <- array(sim_env$ISS_FishAgeComps_discard[,yrs,,,, sim, drop = FALSE], dim = fish_iss_dim)
  UseFishAgeComps_discard <- apply(ObsFishAgeComps_discard, c(1,2,3,6), sum)
  UseFishAgeComps_discard[!is.na(UseFishAgeComps_discard) & UseFishAgeComps_discard > 0] <- 1

  ObsFishLenComps_discard <- ISS_FishLenComps_discard <- NULL
  UseFishLenComps_discard <- array(0, dim = fish_dim)
  if(has_lens) {
    ObsFishLenComps_discard <- array(sim_env$ObsFishLenComps_discard[,yrs,,,,, sim, drop = FALSE], dim = fish_len_dim)
    ISS_FishLenComps_discard <- array(sim_env$ISS_FishLenComps_discard[,yrs,,,, sim, drop = FALSE], dim = fish_iss_dim)
    UseFishLenComps_discard <- apply(ObsFishLenComps_discard, c(1,2,3,6), sum)
    UseFishLenComps_discard[!is.na(UseFishLenComps_discard) & UseFishLenComps_discard > 0] <- 1
  }

  # Population-specific discarded fishery compositions
  ObsFishAgeComps_discard_pop <- array(sim_env$ObsFishAgeComps_discard_pop[,,yrs,,,,,sim, drop = FALSE], dim = fish_aa_pop_dim)
  ISS_FishAgeComps_discard_pop <- array(sim_env$ISS_FishAgeComps_discard_pop[,,yrs,,,, sim, drop = FALSE], dim = c(n_pop, fish_iss_dim))
  UseFishAgeComps_discard_pop <- apply(ObsFishAgeComps_discard_pop, c(1,2,3,4,7), sum)
  UseFishAgeComps_discard_pop[!is.na(UseFishAgeComps_discard_pop) & UseFishAgeComps_discard_pop > 0] <- 1

  ObsFishLenComps_discard_pop <- ISS_FishLenComps_discard_pop <- NULL
  UseFishLenComps_discard_pop <- array(0, dim = c(n_pop, fish_dim))
  if(has_lens) {
    ObsFishLenComps_discard_pop <- array(sim_env$ObsFishLenComps_discard_pop[,,yrs,,,,,sim, drop = FALSE], dim = c(n_pop, fish_len_dim))
    ISS_FishLenComps_discard_pop <- array(sim_env$ISS_FishLenComps_discard_pop[,,yrs,,,, sim, drop = FALSE], dim = c(n_pop, fish_iss_dim))
    UseFishLenComps_discard_pop <- apply(ObsFishLenComps_discard_pop, c(1,2,3,4,7), sum)
    UseFishLenComps_discard_pop[!is.na(UseFishLenComps_discard_pop) & UseFishLenComps_discard_pop > 0] <- 1
  }

  # Survey Indices
  ObsSrvIdx <- array(sim_env$ObsSrvIdx[,yrs,,,sim, drop = FALSE], dim = srv_dim)
  ObsSrvIdx_SE <- array(sim_env$ObsSrvIdx_SE[,yrs,,, drop = FALSE], dim = srv_dim)
  UseSrvIdx <- array(0, dim = dim(ObsSrvIdx))
  UseSrvIdx[!is.na(ObsSrvIdx) & ObsSrvIdx > 0] <- 1

  # fleets with a cv, where the sd is the cv times the observed index outside of the covariance
  for(sf in seq_len(n_srv_fleets)) {
    if(is.null(sim_env$SrvIdx_CV) || is.na(sim_env$SrvIdx_CV[sf])) next
    for(r in seq_len(n_regions)) {
      for(yr in yrs) {
        for(seas in seq_len(n_seas)) {
          ObsSrvIdx_SE[r,yr,seas,sf] <- get_idx_cv_sd(sim_env$srv_idx_mvn[[sf]], r, yr, seas, sim_env$SrvIdx_CV[sf], ObsSrvIdx[r,yr,seas,sf])
        } # end seas loop
      } # end yr loop
    } # end r loop
  } # end sf loop

  # Population-specific survey indices
  ObsSrvIdx_pop <- array(sim_env$ObsSrvIdx_pop[,,yrs,,,sim, drop = FALSE], dim = c(n_pop, srv_dim))
  UseSrvIdx_pop <- array(0, dim = dim(ObsSrvIdx_pop))
  UseSrvIdx_pop[!is.na(ObsSrvIdx_pop) & ObsSrvIdx_pop > 0] <- 1
  ObsSrvIdx_pop_SE <- array(sim_env$ObsSrvIdx_pop_SE[,,yrs,,, drop = FALSE], dim = c(n_pop, srv_dim))

  # Survey Compositions
  ObsSrvAgeComps <- array(sim_env$ObsSrvAgeComps[,yrs,,,,, sim, drop = FALSE], dim = srv_aa_dim)
  ISS_SrvAgeComps <- array(sim_env$ISS_SrvAgeComps[,yrs,,,, sim, drop = FALSE], dim = srv_iss_dim)
  UseSrvAgeComps <- apply(ObsSrvAgeComps, c(1,2,3,6), sum)
  UseSrvAgeComps[!is.na(UseSrvAgeComps) & UseSrvAgeComps > 0] <- 1

  ObsSrvLenComps <- ISS_SrvLenComps <- NULL
  UseSrvLenComps <- array(0, dim = srv_dim)
  if(has_lens) {
    ObsSrvLenComps <- array(sim_env$ObsSrvLenComps[,yrs,,,,, sim, drop = FALSE], dim = srv_len_dim)
    ISS_SrvLenComps <- array(sim_env$ISS_SrvLenComps[,yrs,,,, sim, drop = FALSE], dim = srv_iss_dim)
    UseSrvLenComps <- apply(ObsSrvLenComps, c(1,2,3,6), sum)
    UseSrvLenComps[!is.na(UseSrvLenComps) & UseSrvLenComps > 0] <- 1
  }

  # Population-specific survey compositions
  ObsSrvAgeComps_pop <- array(sim_env$ObsSrvAgeComps_pop[,,yrs,,,,,sim, drop = FALSE], dim = srv_aa_pop_dim)
  ISS_SrvAgeComps_pop <- array(sim_env$ISS_SrvAgeComps_pop[,,yrs,,,, sim, drop = FALSE], dim = c(n_pop, srv_iss_dim))
  UseSrvAgeComps_pop <- apply(ObsSrvAgeComps_pop, c(1,2,3,4,7), sum)
  UseSrvAgeComps_pop[!is.na(UseSrvAgeComps_pop) & UseSrvAgeComps_pop > 0] <- 1

  ObsSrvLenComps_pop <- ISS_SrvLenComps_pop <- NULL
  UseSrvLenComps_pop <- array(0, dim = c(n_pop, srv_dim))
  if(has_lens) {
    ObsSrvLenComps_pop <- array(sim_env$ObsSrvLenComps_pop[,,yrs,,,,,sim, drop = FALSE], dim = c(n_pop, srv_len_dim))
    ISS_SrvLenComps_pop <- array(sim_env$ISS_SrvLenComps_pop[,,yrs,,,, sim, drop = FALSE], dim = c(n_pop, srv_iss_dim))
    UseSrvLenComps_pop <- apply(ObsSrvLenComps_pop, c(1,2,3,4,7), sum)
    UseSrvLenComps_pop[!is.na(UseSrvLenComps_pop) & UseSrvLenComps_pop > 0] <- 1
  }

  # Conditional age-at-length, present only when the simulation drew it. The use
  # flag marks length bins that received at least one aged fish.
  if(isTRUE(sim_env$do_fish_caal)) {
    fish_caal_dim <- c(n_regions, n_yrs, n_seas, n_caal_lens, n_obs_ages, n_sexes, n_fish_fleets)
    fish_caal_iss_dim <- c(n_regions, n_yrs, n_seas, n_caal_lens, n_sexes, n_fish_fleets)
    ObsFish_caal <- array(sim_env$ObsFish_caal[,yrs,,,,,,sim, drop = FALSE], dim = fish_caal_dim)
    ISS_Fish_caal <- array(sim_env$ISS_Fish_caal[,yrs,,,,,sim, drop = FALSE], dim = fish_caal_iss_dim)
    UseFish_caal <- apply(ObsFish_caal, c(1,2,3,4,7), sum)
    UseFish_caal[] <- as.numeric(!is.na(UseFish_caal) & UseFish_caal > 0)
  } else {
    ObsFish_caal <- ISS_Fish_caal <- UseFish_caal <- NULL
  }
  if(isTRUE(sim_env$do_srv_caal)) {
    srv_caal_dim <- c(n_regions, n_yrs, n_seas, n_caal_lens, n_obs_ages, n_sexes, n_srv_fleets)
    srv_caal_iss_dim <- c(n_regions, n_yrs, n_seas, n_caal_lens, n_sexes, n_srv_fleets)
    ObsSrv_caal <- array(sim_env$ObsSrv_caal[,yrs,,,,,,sim, drop = FALSE], dim = srv_caal_dim)
    ISS_Srv_caal <- array(sim_env$ISS_Srv_caal[,yrs,,,,,sim, drop = FALSE], dim = srv_caal_iss_dim)
    UseSrv_caal <- apply(ObsSrv_caal, c(1,2,3,4,7), sum)
    UseSrv_caal[] <- as.numeric(!is.na(UseSrv_caal) & UseSrv_caal > 0)
  } else {
    ObsSrv_caal <- ISS_Srv_caal <- UseSrv_caal <- NULL
  }

  # At-age data keep the operating model's use flags, since a normal likelihood can draw a value at or
  # below zero. A data source the operating model never draws comes back NULL.

  # Catch at age
  UseCatchAA <- ObsCatchAA <- ObsCatchAA_SE <- NULL
  if(isTRUE(any(sim_env$UseCatchAA == 1))) {
    UseCatchAA <- array(sim_env$UseCatchAA[,yrs,,,,, drop = FALSE], dim = fish_aa_dim)
    ObsCatchAA <- array(sim_env$ObsCatchAA[,yrs,,,,,sim, drop = FALSE], dim = fish_aa_dim)
    ObsCatchAA_SE <- array(sim_env$ObsCatchAA_SE[,yrs,,,,, drop = FALSE], dim = fish_aa_dim)
  }

  # Discards at age
  UseDiscardAA <- ObsDiscardAA <- ObsDiscardAA_SE <- NULL
  if(isTRUE(any(sim_env$UseDiscardAA == 1))) {
    UseDiscardAA <- array(sim_env$UseDiscardAA[,yrs,,,,, drop = FALSE], dim = fish_aa_dim)
    ObsDiscardAA <- array(sim_env$ObsDiscardAA[,yrs,,,,,sim, drop = FALSE], dim = fish_aa_dim)
    ObsDiscardAA_SE <- array(sim_env$ObsDiscardAA_SE[,yrs,,,,, drop = FALSE], dim = fish_aa_dim)
  }

  # Survey index at age
  UseSrvIdxAA <- ObsSrvIdxAA <- ObsSrvIdxAA_SE <- NULL
  if(isTRUE(any(sim_env$UseSrvIdxAA == 1))) {
    UseSrvIdxAA <- array(sim_env$UseSrvIdxAA[,yrs,,,,, drop = FALSE], dim = srv_aa_dim)
    ObsSrvIdxAA <- array(sim_env$ObsSrvIdxAA[,yrs,,,,,sim, drop = FALSE], dim = srv_aa_dim)
    ObsSrvIdxAA_SE <- array(sim_env$ObsSrvIdxAA_SE[,yrs,,,,, drop = FALSE], dim = srv_aa_dim)
  }

  # Population-specific catch at age
  UseCatchAA_pop <- ObsCatchAA_pop <- ObsCatchAA_pop_SE <- NULL
  if(isTRUE(any(sim_env$UseCatchAA_pop == 1))) {
    UseCatchAA_pop <- array(sim_env$UseCatchAA_pop[,,yrs,,,,, drop = FALSE], dim = fish_aa_pop_dim)
    ObsCatchAA_pop <- array(sim_env$ObsCatchAA_pop[,,yrs,,,,,sim, drop = FALSE], dim = fish_aa_pop_dim)
    ObsCatchAA_pop_SE <- array(sim_env$ObsCatchAA_pop_SE[,,yrs,,,,, drop = FALSE], dim = fish_aa_pop_dim)
  }

  # Population-specific discards at age
  UseDiscardAA_pop <- ObsDiscardAA_pop <- ObsDiscardAA_pop_SE <- NULL
  if(isTRUE(any(sim_env$UseDiscardAA_pop == 1))) {
    UseDiscardAA_pop <- array(sim_env$UseDiscardAA_pop[,,yrs,,,,, drop = FALSE], dim = fish_aa_pop_dim)
    ObsDiscardAA_pop <- array(sim_env$ObsDiscardAA_pop[,,yrs,,,,,sim, drop = FALSE], dim = fish_aa_pop_dim)
    ObsDiscardAA_pop_SE <- array(sim_env$ObsDiscardAA_pop_SE[,,yrs,,,,, drop = FALSE], dim = fish_aa_pop_dim)
  }

  # Population-specific survey index at age
  UseSrvIdxAA_pop <- ObsSrvIdxAA_pop <- ObsSrvIdxAA_pop_SE <- NULL
  if(isTRUE(any(sim_env$UseSrvIdxAA_pop == 1))) {
    UseSrvIdxAA_pop <- array(sim_env$UseSrvIdxAA_pop[,,yrs,,,,, drop = FALSE], dim = srv_aa_pop_dim)
    ObsSrvIdxAA_pop <- array(sim_env$ObsSrvIdxAA_pop[,,yrs,,,,,sim, drop = FALSE], dim = srv_aa_pop_dim)
    ObsSrvIdxAA_pop_SE <- array(sim_env$ObsSrvIdxAA_pop_SE[,,yrs,,,,, drop = FALSE], dim = srv_aa_pop_dim)
  }

  # Return
  return(list(
    # Biologicals
    WAA = WAA,
    WAA_fish = WAA_fish,
    WAA_srv = WAA_srv,
    MatAA = MatAA,
    SizeAgeTrans = SizeAgeTrans,
    AgeingError = AgeingError,
    AgeingError_fish = AgeingError_fish,
    AgeingError_srv = AgeingError_srv,
    LenBinMap = sim_env$LenBinMap,
    CAAL_LenBinMap = sim_env$CAAL_LenBinMap,

    # Tagging
    use_conv_fish_tagging = sim_env$use_conv_fish_tagging,
    conv_tag_release_indicator = conv_tag_release_indicator,
    obs_conv_tag_fish_recap = obs_conv_tag_fish_recap,
    conv_tagged_fish = conv_tagged_fish,
    conv_tagged_fish_attr = conv_tagged_fish_attr,
    n_tag_cohorts = n_tag_cohorts,

    # Aggregated catches
    ObsCatch = ObsCatch,
    ln_sigmaC = ln_sigmaC,
    UseCatch = UseCatch,
    ObsDiscard = ObsDiscard,
    ln_sigmaD = ln_sigmaD,
    UseDiscard = UseDiscard,

    # Population-specific catches
    ObsCatch_pop = ObsCatch_pop,
    ln_sigmaC_pop = ln_sigmaC_pop,
    UseCatch_pop = UseCatch_pop,
    ObsDiscard_pop = ObsDiscard_pop,
    ln_sigmaD_pop = ln_sigmaD_pop,
    UseDiscard_pop = UseDiscard_pop,

    # Aggregated fishery indices
    ObsFishIdx = ObsFishIdx,
    ObsFishIdx_SE = ObsFishIdx_SE,
    UseFishIdx = UseFishIdx,

    # Population-specific fishery indices
    ObsFishIdx_pop = ObsFishIdx_pop,
    ObsFishIdx_pop_SE = ObsFishIdx_pop_SE,
    UseFishIdx_pop = UseFishIdx_pop,

    # Aggregated retained fishery compositions
    ObsFishAgeComps = ObsFishAgeComps,
    ISS_FishAgeComps = ISS_FishAgeComps,
    UseFishAgeComps = UseFishAgeComps,
    ObsFishLenComps = ObsFishLenComps,
    ISS_FishLenComps = ISS_FishLenComps,
    UseFishLenComps = UseFishLenComps,

    # Population-specific retained fishery compositions
    ObsFishAgeComps_pop = ObsFishAgeComps_pop,
    ISS_FishAgeComps_pop = ISS_FishAgeComps_pop,
    UseFishAgeComps_pop = UseFishAgeComps_pop,
    ObsFishLenComps_pop = ObsFishLenComps_pop,
    ISS_FishLenComps_pop = ISS_FishLenComps_pop,
    UseFishLenComps_pop = UseFishLenComps_pop,

    # Aggregated discarded fishery compositions
    ObsFishAgeComps_discard = ObsFishAgeComps_discard,
    ISS_FishAgeComps_discard = ISS_FishAgeComps_discard,
    UseFishAgeComps_discard = UseFishAgeComps_discard,
    ObsFishLenComps_discard = ObsFishLenComps_discard,
    ISS_FishLenComps_discard = ISS_FishLenComps_discard,
    UseFishLenComps_discard = UseFishLenComps_discard,

    # Population-specific discarded fishery compositions
    ObsFishAgeComps_discard_pop = ObsFishAgeComps_discard_pop,
    ISS_FishAgeComps_discard_pop = ISS_FishAgeComps_discard_pop,
    UseFishAgeComps_discard_pop = UseFishAgeComps_discard_pop,
    ObsFishLenComps_discard_pop = ObsFishLenComps_discard_pop,
    ISS_FishLenComps_discard_pop = ISS_FishLenComps_discard_pop,
    UseFishLenComps_discard_pop = UseFishLenComps_discard_pop,

    # Aggregated survey indices
    ObsSrvIdx = ObsSrvIdx,
    ObsSrvIdx_SE = ObsSrvIdx_SE,
    UseSrvIdx = UseSrvIdx,

    # Population-specific survey indices
    ObsSrvIdx_pop = ObsSrvIdx_pop,
    ObsSrvIdx_pop_SE = ObsSrvIdx_pop_SE,
    UseSrvIdx_pop = UseSrvIdx_pop,

    # Aggregated survey compositions
    ObsSrvAgeComps = ObsSrvAgeComps,
    ISS_SrvAgeComps = ISS_SrvAgeComps,
    UseSrvAgeComps = UseSrvAgeComps,
    ObsSrvLenComps = ObsSrvLenComps,
    ISS_SrvLenComps = ISS_SrvLenComps,
    UseSrvLenComps = UseSrvLenComps,

    # Population-specific survey compositions
    ObsSrvAgeComps_pop = ObsSrvAgeComps_pop,
    ISS_SrvAgeComps_pop = ISS_SrvAgeComps_pop,
    UseSrvAgeComps_pop = UseSrvAgeComps_pop,
    ObsSrvLenComps_pop = ObsSrvLenComps_pop,
    ISS_SrvLenComps_pop = ISS_SrvLenComps_pop,
    UseSrvLenComps_pop = UseSrvLenComps_pop,

    # Conditional age-at-length
    ObsFish_caal = ObsFish_caal,
    ISS_Fish_caal = ISS_Fish_caal,
    UseFish_caal = UseFish_caal,
    ObsSrv_caal = ObsSrv_caal,
    ISS_Srv_caal = ISS_Srv_caal,
    UseSrv_caal = UseSrv_caal,

    # At-age data
    ObsCatchAA = ObsCatchAA,
    ObsCatchAA_SE = ObsCatchAA_SE,
    UseCatchAA = UseCatchAA,
    ObsDiscardAA = ObsDiscardAA,
    ObsDiscardAA_SE = ObsDiscardAA_SE,
    UseDiscardAA = UseDiscardAA,
    ObsSrvIdxAA = ObsSrvIdxAA,
    ObsSrvIdxAA_SE = ObsSrvIdxAA_SE,
    UseSrvIdxAA = UseSrvIdxAA,
    ObsCatchAA_pop = ObsCatchAA_pop,
    ObsCatchAA_pop_SE = ObsCatchAA_pop_SE,
    UseCatchAA_pop = UseCatchAA_pop,
    ObsDiscardAA_pop = ObsDiscardAA_pop,
    ObsDiscardAA_pop_SE = ObsDiscardAA_pop_SE,
    UseDiscardAA_pop = UseDiscardAA_pop,
    ObsSrvIdxAA_pop = ObsSrvIdxAA_pop,
    ObsSrvIdxAA_pop_SE = ObsSrvIdxAA_pop_SE,
    UseSrvIdxAA_pop = UseSrvIdxAA_pop
  ))

} # end function
