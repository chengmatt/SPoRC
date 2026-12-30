# At-Age Observation Draws --------------------------------------------------

#' Draw one at-age data source for one region, year, season and fleet
#'
#' Draws an at-age observation as the estimation model reads it, summed over the regions
#' and sexes the fleet reports together, read through the fleet's ageing error onto the
#' observed ages, with the fleet's own likelihood and sd. A data source summed over regions
#' is one value, so it is only drawn at region 1.
#'
#' @param numbers Quantity at model age for this year, season and fleet \code{[n_pop x
#'   n_regions x n_ages x n_sexes]}.
#' @param weight Weight at age, dimensioned as \code{numbers}. Only read when
#'   \code{use_weight = TRUE}.
#' @param use Use indicators \code{[n_regions x n_obs_ages x n_sexes]}.
#' @param se Reported standard errors, dimensioned as \code{use}.
#' @param ln_sigma Observation error sd, log scale \code{[n_obs_ages x n_sexes]}.
#' @param type_code Aggregation code: \code{0} aggregated, \code{1} split by region,
#'   \code{2} split by sex, \code{3} split by region and sex.
#' @param like_code Likelihood code: \code{0} lognormal, \code{1} normal.
#' @param form_code Observation error code: \code{0} the estimated sd alone, \code{1} the
#'   reported SE alone, \code{2} additive, \code{3} in quadrature.
#' @param use_weight Whether the observation is in weight.
#' @param r Region index.
#' @param ageing_error Ageing error matrix for this year and fleet \code{[n_ages x
#'   n_obs_ages]} (default = \code{NULL}, the identity).
#' @param bias_correct_oe Whether a lognormal observation is drawn at its mean
#'   (\code{1}) or median (\code{0}), matching the same setting in the estimation model
#'   (default = \code{0}).
#' @param std_resid Standardized residuals \code{[n_obs_ages x n_sexes]} from
#'   \code{\link{draw_sim_at_age_corr}} for a fleet with correlated ages, scaled here by
#'   each age's sd (default = \code{NULL}, each age drawn independently).
#'
#' @return List with \code{true} and \code{obs}, both \code{[n_obs_ages x n_sexes]}, with
#'   \code{NA} where nothing was drawn.
#'
#' @keywords internal
sim_at_age_cell <- function(numbers, weight, use, se, ln_sigma, type_code, like_code,
                            form_code, use_weight, r, ageing_error = NULL, bias_correct_oe = 0, std_resid = NULL) {

  n_regions <- dim(numbers)[2] # regions
  n_ages <- dim(numbers)[3] # model ages
  n_sexes <- dim(numbers)[4] # sexes
  n_obs_ages <- dim(use)[2] # ages the observations are recorded on

  if(is.null(ageing_error)) ageing_error <- base::diag(n_ages)
  if(!identical(as.integer(dim(ageing_error)), as.integer(c(n_ages, n_obs_ages)))) {
    stop("The ageing error for an at-age draw is ", paste(dim(ageing_error), collapse = " by "),
         " where ", n_ages, " model ages by ", n_obs_ages, " observed ages is expected. Set n_obs_ages ",
         "in Setup_Sim_Dim to the observed ages of AgeingError_input.")
  }

  # whether this fleet reports its regions and sexes apart or summed
  type_split <- at_age_split(type_code)

  # containers, NA where nothing is drawn
  out_true <- array(NA, dim = c(n_obs_ages, n_sexes))
  out_obs <- array(NA, dim = c(n_obs_ages, n_sexes))

  # summed over regions the observation is one number, drawn once
  if(!type_split$region && r != 1) return(list(true = out_true, obs = out_obs))
  region_idx <- if(type_split$region) r else 1:n_regions

  for(s in 1:n_sexes) {

    if(!type_split$sex && s > 1) next # sexes summed, so drawn once
    sex_idx <- if(type_split$sex) s else 1:n_sexes

    # quantity at each model age, summed over the dims this fleet reports together
    at_model_age <- rep(0, n_ages)
    for(a in 1:n_ages) {
      if(use_weight) {
        at_model_age[a] <- sum(numbers[,region_idx,a,sex_idx] * weight[,region_idx,a,sex_idx]) # biomass
      } else {
        at_model_age[a] <- sum(numbers[,region_idx,a,sex_idx]) # numbers
      }
    } # end a loop

    for(a in 1:n_obs_ages) {

      if(use[r,a,s] != 1) next # not observed

      # true value at this observed age, through the ageing error
      read_as <- which(ageing_error[,a] != 0) # model ages read as this observed age
      true_val <- sum(at_model_age[read_as] * ageing_error[read_as,a])
      out_true[a,s] <- true_val

      # observation error sd
      obs_sd <- exp(ln_sigma[a,s]) # estimated sd
      if(form_code != 0) obs_sd <- at_age_obs_sd(se[r,a,s], obs_sd, form_code) # with the reported sd

      # this age's standardized residual, already drawn when ages are correlated
      tmp_resid <- if(is.null(std_resid)) stats::rnorm(1) else std_resid[a,s]

      # draw the observation
      if(like_code == 0) {
        bias_corr <- if(bias_correct_oe == 1) -0.5 * obs_sd^2 else 0 # centered so the truth is its mean
        out_obs[a,s] <- true_val * exp(bias_corr + obs_sd * tmp_resid) # lognormal
      } else {
        out_obs[a,s] <- true_val + obs_sd * tmp_resid # normal
      }

    } # end a loop

  } # end s loop

  return(list(true = out_true, obs = out_obs))

} # end function

#' Write a simulated at-age cell into its true and observed containers
#'
#' @param sim_env Simulation environment.
#' @param data_source Data source, such as \code{"CatchAA"}.
#' @param drawn List from \code{\link{sim_at_age_cell}}.
#' @param r,y,seas,f,sim Region, year, season, fleet and replicate indices.
#' @param p Population index, for a population-specific data source (default = \code{NULL},
#'   the aggregated one).
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
store_at_age_cell <- function(sim_env, data_source, drawn, r, y, seas, f, sim, p = NULL) {

  # names of the true and observed arrays for this data source
  true_name <- paste0("True", data_source)
  obs_name <- paste0("Obs", data_source)

  # only the ages and sexes that were drawn, so the rest keep what they hold
  drawn_cells <- which(!is.na(drawn$true), arr.ind = TRUE)

  for(k in seq_len(nrow(drawn_cells))) {

    a <- drawn_cells[k,1] # observed age
    s <- drawn_cells[k,2] # sex

    if(is.null(p)) {
      # aggregated over populations
      sim_env[[true_name]][r,y,seas,a,s,f,sim] <- drawn$true[a,s]
      sim_env[[obs_name]][r,y,seas,a,s,f,sim] <- drawn$obs[a,s]
    } else {
      # population-specific
      sim_env[[true_name]][p,r,y,seas,a,s,f,sim] <- drawn$true[a,s]
      sim_env[[obs_name]][p,r,y,seas,a,s,f,sim] <- drawn$obs[a,s]
    }

  } # end k loop

  return(invisible(NULL))

} # end function

#' Weight at age of the fish a fleet discards
#'
#' \code{WAA_disc} when the operating model has it, i.e. when a fleet selects and retains at
#' length and weighs the fish it selects (\code{fish_waa_selected = 1}), so the fish discarded
#' at an age are smaller than the fish landed. Otherwise both weigh the same, \code{WAA_fish}.
#'
#' @param sim_env Simulation environment.
#' @param pops,r,y,seas,f,sim Population, region, year, season, fleet and replicate indices.
#'   Populations and regions can be vectors.
#'
#' @return Weight at age, with every dimension of \code{WAA_fish} kept.
#'
#' @keywords internal
sim_discard_waa <- function(sim_env, pops, r, y, seas, f, sim) {
  if(is.null(sim_env$WAA_disc)) return(sim_env$WAA_fish[pops,r,y,seas,,,f,sim, drop = FALSE])
  return(sim_env$WAA_disc[pops,r,y,seas,,,f,sim, drop = FALSE])
} # end function

#' Quantity at model age an at-age data source is drawn from
#'
#' The same quantity the estimation model predicts in \code{\link{get_at_age_prediction}}:
#' catch at age, discards at age (dead discards divided by the discard mortality rate), or
#' survey index at age, in weight when the fleet reports weight. Seasons in
#' \code{seasons} are summed.
#'
#' @param sim_env Simulation environment, after the year's dynamics.
#' @param source \code{"catch"}, \code{"discard"} or \code{"srv_idx"}.
#' @param y Year index.
#' @param seasons Seasons to sum, one for a seasonal data source.
#' @param f Fleet index.
#' @param sim Replicate index.
#'
#' @return Array \code{[n_pop x n_regions x n_ages x n_sexes]}.
#'
#' @keywords internal
at_age_quantity <- function(sim_env, source, y, seasons, f, sim) {

  # container, [pop, region, age, sex]
  at_age_dim <- c(sim_env$n_pop, sim_env$n_regions, sim_env$n_ages, sim_env$n_sexes)
  total_at_age <- array(0, dim = at_age_dim)

  for(seas in seasons) {

    # survey numbers at age, already selected
    if(source == "srv_idx") {
      tmp_at_age <- array(sim_env$SrvIAA[,,y,seas,,,f,sim], dim = at_age_dim)
      in_weight <- FALSE
    }

    # retained catch at age
    if(source == "catch") {
      tmp_at_age <- array(sim_env$CAA[,,y,seas,,,f,sim], dim = at_age_dim)
      in_weight <- sim_env$catch_units[f] != 0
    }

    # discards at age
    if(source == "discard") {
      tmp_at_age <- array(sim_env$DAA[,,y,seas,,,f,sim], dim = at_age_dim)
      for(r in 1:sim_env$n_regions) {
        tmp_at_age[,r,,] <- tmp_at_age[,r,,] / sim_env$dmr[r,y,seas,f,sim] # dead discards raised to all discards
      } # end r loop
      in_weight <- sim_env$discard_units[f] != 0
    }

    # numbers to weight, for a fleet reporting weight
    if(in_weight) {
      if(source == "discard") {
        weight <- sim_discard_waa(sim_env, 1:sim_env$n_pop, 1:sim_env$n_regions, y, seas, f, sim)
      } else {
        weight <- sim_env$WAA_fish[,,y,seas,,,f,sim]
      }
      tmp_at_age <- tmp_at_age * array(weight, dim = at_age_dim)
    }

    total_at_age <- total_at_age + tmp_at_age

  } # end seas loop

  return(total_at_age)

} # end function

#' Draw one fleet's at-age data sources for a region, year and season
#'
#' Draws the aggregated data source, then the population-specific one, from
#' \code{\link{at_age_quantity}}. A fleet whose observation is a year total
#' (\code{_seas_Type}) is drawn in the last season from every season summed, into the
#' season its use indicators name.
#'
#' @param sim_env Simulation environment.
#' @param source \code{"catch"}, \code{"discard"} or \code{"srv_idx"}.
#' @param y,seas,r,f,sim Year, season, region, fleet and replicate indices.
#' @param bias_correct_oe Whether lognormal draws are at their mean (default = \code{0}).
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
draw_at_age_sources <- function(sim_env, source, y, seas, r, f, sim, bias_correct_oe = 0) {

  # names this source goes by in sim_env, and its fleets' ageing error
  if(source == "catch") {
    source_name <- "CatchAA"
    sigma_name <- "ln_sigmaCAA"
    use_fleet <- sim_env$use_catch_aa # whether each fleet has catch at age
    ageing_error <- sim_env$AgeingError_fish
  }
  if(source == "discard") {
    source_name <- "DiscardAA"
    sigma_name <- "ln_sigmaDAA"
    use_fleet <- sim_env$use_discard_aa
    ageing_error <- sim_env$AgeingError_fish
  }
  if(source == "srv_idx") {
    source_name <- "SrvIdxAA"
    sigma_name <- "ln_sigmaSrvIdxAA"
    use_fleet <- sim_env$use_srv_idx_aa
    ageing_error <- sim_env$AgeingError_srv
  }

  tmp_ageing_error <- array(ageing_error[y,,,f,sim], dim = dim(ageing_error)[2:3]) # model age by observed age
  obs_dim <- c(sim_env$n_regions, sim_env$n_obs_ages, sim_env$n_sexes) # use flags and errors sit on the observed ages

  # aggregated over populations first, then population-specific
  for(data_source in c(source_name, paste0(source_name, "_pop"))) {

    pop_source <- data_source != source_name
    use <- sim_env[[paste0("Use", data_source)]]
    if(is.null(use)) next

    # skip a fleet without this data source
    if(pop_source) {
      fleet_on <- any(use[,,,,,,f] == 1)
    } else {
      fleet_on <- !is.null(use_fleet) && use_fleet[f] == 1
    }
    if(!fleet_on) next

    # a year total waits for the last season
    seas_agg <- sim_env[[paste0(data_source, "_seas_Type")]]
    year_total <- !is.null(seas_agg) && seas_agg[f] == 1
    if(year_total && seas != sim_env$n_seas) next

    # seasons summed into the observation, and the season it is stored in
    sum_seas <- seas
    store_seas <- seas
    if(year_total) {
      sum_seas <- 1:sim_env$n_seas
      if(pop_source) {
        store_seas <- which(apply(use[,r,y,,,,f,drop = FALSE] == 1, 4, any)) # the season its flags name
      } else {
        store_seas <- which(apply(use[r,y,,,,f,drop = FALSE] == 1, 3, any))
      }
    }

    # true quantity at age, [pop, region, age, sex]
    true_at_age <- at_age_quantity(sim_env = sim_env,
                                   source = source,
                                   y = y,
                                   seasons = sum_seas,
                                   f = f,
                                   sim = sim)

    # reported and estimated error, every cell
    se_all <- sim_env[[paste0("Obs", data_source, "_SE")]]
    if(pop_source) {
      ln_sigma_all <- sim_env[[paste0(sigma_name, "_pop")]]
      pops <- 1:sim_env$n_pop
    } else {
      ln_sigma_all <- sim_env[[sigma_name]]
      pops <- 0 # one pass, populations summed
    }

    for(tmp_seas in store_seas) {
      for(p in pops) {

        # this population's quantity, use flags and errors
        tmp_se <- NULL # stays NULL when no errors are reported
        if(pop_source) {
          tmp_pop <- p
          tmp_at_age <- array(true_at_age[p,,,], dim = c(1, dim(true_at_age)[-1]))
          tmp_use <- array(use[p,,y,tmp_seas,,,f], dim = obs_dim)
          if(!is.null(se_all)) tmp_se <- array(se_all[p,,y,tmp_seas,,,f], dim = obs_dim)
          tmp_ln_sigma <- array(ln_sigma_all[p,,,f], dim = obs_dim[2:3])
        } else {
          tmp_pop <- NULL
          tmp_at_age <- true_at_age
          tmp_use <- array(use[,y,tmp_seas,,,f], dim = obs_dim)
          if(!is.null(se_all)) tmp_se <- array(se_all[,y,tmp_seas,,,f], dim = obs_dim)
          tmp_ln_sigma <- array(ln_sigma_all[,,f], dim = obs_dim[2:3])
        }

        # residuals drawn beforehand for a fleet with correlated ages, NULL otherwise
        tmp_std_resid <- at_age_cell_std_resid(sim_env = sim_env,
                                               data_source = data_source,
                                               r = r,
                                               y = y,
                                               seas = tmp_seas,
                                               f = f,
                                               sim = sim,
                                               p = tmp_pop)

        # draw the observations at age
        drawn <- sim_at_age_cell(numbers = tmp_at_age,
                                 weight = tmp_at_age, # already in the reported units
                                 use = tmp_use,
                                 se = tmp_se,
                                 ln_sigma = tmp_ln_sigma,
                                 type_code = sim_env[[paste0(data_source, "_Type")]][y,f],
                                 like_code = sim_env[[paste0(data_source, "_LikeType")]][f],
                                 form_code = sim_env[[paste0(data_source, "_sigma_form")]][f],
                                 use_weight = FALSE,
                                 r = r,
                                 ageing_error = tmp_ageing_error,
                                 bias_correct_oe = bias_correct_oe,
                                 std_resid = tmp_std_resid)

        # input into the true and observed arrays
        store_at_age_cell(sim_env = sim_env,
                          data_source = data_source,
                          drawn = drawn,
                          r = r,
                          y = y,
                          seas = tmp_seas,
                          f = f,
                          sim = sim,
                          p = tmp_pop)

      } # end p loop
    } # end tmp_seas loop

  } # end data_source loop

  return(invisible(NULL))

} # end function

#' Standardized at-age residuals for fleets with correlated ages
#'
#' Draws the standardized residuals of fleets with correlated ages for every replicate
#' before the first year, from the form the estimation model uses
#' (\code{\link{get_at_age_nLL}}, \code{\link{get_at_age_2dar1_nLL}}). Under
#' \code{"1dar1"} and \code{"us"}, the ages a year observes are drawn together. Under
#' \code{"2dar1"}, each region, season and sex's observed years by observed ages is one
#' draw. The residuals do not depend on the population, so drawing them first changes
#' nothing else.
#'
#' @param sim_env Simulation environment with the at-age use indicators and what
#'   \code{\link{sim_at_age_corr_setup}} stored.
#'
#' @return \code{invisible(NULL)}. \code{sim_env} gains \code{<data source>_std_resid},
#'   dimensioned as the use indicators with replicates last, for each data source with a
#'   correlated fleet.
#'
#' @keywords internal
draw_sim_at_age_corr <- function(sim_env) {

  # data sources, and the name each one's correlation parameters go by
  data_sources <- c("CatchAA", "DiscardAA", "SrvIdxAA", "CatchAA_pop", "DiscardAA_pop", "SrvIdxAA_pop")
  corr_names <- c("catch", "discard", "srv_idx", "catch_pop", "discard_pop", "srv_idx_pop")

  for(i in 1:length(data_sources)) {

    data_source <- data_sources[i]
    corr_name <- corr_names[i]

    # skip a data source with no correlated fleet
    corr_type <- sim_env[[paste0("AgeObsCorr_", corr_name)]] # 0 none, 1 ar1 ages, 2 unstructured ages, 3 ar1 years and ages
    use <- sim_env[[paste0("Use", data_source)]]
    if(is.null(corr_type) || is.null(use) || all(corr_type == 0)) next

    # dimensions
    pop_source <- grepl("_pop$", data_source)
    if(!pop_source) use <- array(use, dim = c(1, dim(use))) # a single population, so one loop serves both
    use_dim <- dim(use) # pop, region, year, season, observed age, sex, fleet
    n_pop <- use_dim[1]
    n_regions <- use_dim[2]
    n_yrs <- use_dim[3]
    n_seas <- use_dim[4]
    n_obs_ages <- use_dim[5]
    n_sexes <- use_dim[6]
    n_fleets <- use_dim[7]

    # correlation parameters, unconstrained
    trans_rho_age <- array(sim_env[[paste0("trans_rho_", corr_name)]],
                           dim = c(n_pop, n_regions, n_sexes, n_fleets)) # across ages
    trans_rho_year <- array(sim_env[[paste0("trans_rho_", corr_name, "_year")]],
                            dim = c(n_pop, n_regions, n_sexes, n_fleets)) # across years
    us_pars <- sim_env[[paste0("trans_rho_", corr_name, "_us")]]
    us_pars <- array(us_pars, dim = c(dim(us_pars)[1], n_pop, n_regions, n_sexes, n_fleets)) # unstructured, one per pair of ages

    # container
    std_resid <- array(0, dim = c(use_dim, sim_env$n_sims))

    for(sim in 1:sim_env$n_sims) {
      for(f in which(corr_type > 0)) {
        for(p in 1:n_pop) {
          for(r in 1:n_regions) {
            for(seas in 1:n_seas) {
              for(s in 1:n_sexes) {

                # what was observed, year by observed age
                tmp_use <- base::matrix(use[p,r,,seas,,s,f], nrow = n_yrs, ncol = n_obs_ages)
                if(!any(tmp_use == 1)) next
                obs_years <- which(base::rowSums(tmp_use) > 0)
                rho_age <- rho_trans(trans_rho_age[p,r,s,f])

                # ar1 over years and ages, every observed year and age drawn at once
                if(corr_type[f] == 3) {

                  obs_ages <- which(base::colSums(tmp_use) > 0)
                  n_tmp_yrs <- length(obs_years)
                  n_tmp_ages <- length(obs_ages)

                  # correlation over the observed years, and over the observed ages
                  rho_year <- rho_trans(trans_rho_year[p,r,s,f])
                  corr_years <- rho_year^abs(outer(1:n_tmp_yrs, 1:n_tmp_yrs, "-"))
                  corr_ages <- rho_age^abs(outer(1:n_tmp_ages, 1:n_tmp_ages, "-"))

                  # independent normals, then correlated by row (years) and by column (ages)
                  std_normals <- base::matrix(stats::rnorm(n_tmp_yrs * n_tmp_ages), nrow = n_tmp_yrs, ncol = n_tmp_ages)
                  std_resid[p,r,obs_years,seas,obs_ages,s,f,sim] <- t(chol(corr_years)) %*% std_normals %*% chol(corr_ages)

                } else {

                  # correlation across ages
                  if(corr_type[f] == 1) {
                    corr_ages <- rho_age^abs(outer(1:n_obs_ages, 1:n_obs_ages, "-")) # ar1
                  } else {
                    corr_ages <- build_us_corr(us_pars[,p,r,s,f], n_obs_ages) # unstructured
                  }

                  # each observed year's ages drawn together
                  for(y in obs_years) {
                    obs_ages <- which(tmp_use[y,] == 1)
                    chol_lower <- t(chol(corr_ages[obs_ages,obs_ages,drop = FALSE])) # lower Cholesky factor
                    std_resid[p,r,y,seas,obs_ages,s,f,sim] <- as.vector(chol_lower %*% stats::rnorm(length(obs_ages)))
                  } # end y loop

                } # end if ar1 over years and ages

              } # end s loop
            } # end seas loop
          } # end r loop
        } # end p loop
      } # end f loop
    } # end sim loop

    # the aggregated data source's residuals go back to its own shape, without the population dim
    if(!pop_source) std_resid <- array(std_resid, dim = c(use_dim[-1], sim_env$n_sims))
    sim_env[[paste0(data_source, "_std_resid")]] <- std_resid

  } # end i loop

  return(invisible(NULL))

} # end function

#' One cell's standardized at-age residuals
#'
#' @param sim_env Simulation environment.
#' @param data_source \code{"CatchAA"}, \code{"DiscardAA"} or \code{"SrvIdxAA"}, or their
#'   \code{_pop} versions.
#' @param r,y,seas,f,sim Region, year, season, fleet and replicate indices.
#' @param p Population index, for a population-specific data source (default = \code{NULL},
#'   the aggregated one).
#'
#' @return Residuals \code{[n_obs_ages x n_sexes]}, or \code{NULL} for a fleet whose ages
#'   are drawn independently.
#'
#' @keywords internal
at_age_cell_std_resid <- function(sim_env, data_source, r, y, seas, f, sim, p = NULL) {

  # no residuals drawn beforehand for this data source
  std_resid <- sim_env[[paste0(data_source, "_std_resid")]]
  if(is.null(std_resid)) return(NULL)

  # this fleet's ages are independent, so each is drawn on its own
  corr_name <- c(CatchAA = "catch", DiscardAA = "discard", SrvIdxAA = "srv_idx",
                 CatchAA_pop = "catch_pop", DiscardAA_pop = "discard_pop", SrvIdxAA_pop = "srv_idx_pop")[[data_source]]
  if(sim_env[[paste0("AgeObsCorr_", corr_name)]][f] == 0) return(NULL)

  # observed age by sex, population-specific when p is given
  if(is.null(p)) {
    tmp_std_resid <- std_resid[r,y,seas,,,f,sim]
  } else {
    tmp_std_resid <- std_resid[p,r,y,seas,,,f,sim]
  }

  return(base::matrix(tmp_std_resid, nrow = sim_env$n_obs_ages))

} # end function

# Index Error Structures ----------------------------------------------------

#' Convert an index covariance matrix to common-factor parameters
#'
#' A multivariate normal index covariance cannot be drawn one year at a time and does not
#' extend past the years it covers. This decomposes it into a marginal sd and one common
#' factor, \eqn{obs_t = pred_t + d_t (\lambda_t u + \sqrt{1 - \lambda_t^2} e_t)}, with
#' \eqn{u} shared across years and \eqn{e_t} independent. Projection years past the
#' covariance use the mean \eqn{d} and \eqn{\lambda} with the same \eqn{u}.
#'
#' @param cov_mat Covariance matrix over a fleet's observations.
#'
#' @return List with \code{d} (marginal sd of each observation) and \code{lambda} (factor
#'   loading of each observation, between -1 and 1).
#'
#' @keywords internal
cov_to_factor <- function(cov_mat) {

  # covariance to marginal sd and correlation
  marginal_sd <- sqrt(diag(cov_mat))
  corr_mat <- cov_mat / outer(marginal_sd, marginal_sd)

  # loadings on the one common factor, from the leading eigenvector
  eigen_corr <- eigen(corr_mat, symmetric = TRUE)
  lambda <- eigen_corr$vectors[,1] * sqrt(max(eigen_corr$values[1], 0))
  if(mean(lambda) < 0) lambda <- -lambda # sign of an eigenvector is arbitrary
  lambda <- pmin(pmax(lambda, -0.99), 0.99) # keep 1 - lambda^2 strictly positive

  return(list(d = as.vector(marginal_sd), lambda = as.vector(lambda)))

} # end function

#' Set up common-factor draws for multivariate normal index fleets
#'
#' Checks each multivariate normal fleet's covariance against its use indicators with
#' \code{\link{parse_idx_cov}}, decomposes it with \code{\link{cov_to_factor}}, and
#' records each cell's row in the covariance. Rows follow the cells with a use indicator
#' of 1 in array order (region fastest, then year, then season), the same order the
#' estimation model collects the observations in.
#'
#' @param cov_list List of covariance matrices, one per fleet, \code{NULL} for fleets
#'   without one.
#' @param like_type_vals Index likelihood codes \code{[n_fleets]}. Only fleets coded
#'   \code{2} (multivariate normal) are decomposed.
#' @param use_arr Use indicators \code{[n_regions x n_yrs x n_seas x n_fleets]}. The year
#'   dimension can be shorter than the operating model's when projection years extend past
#'   the data.
#' @param n_fleets Number of fleets.
#' @param what Name used in error messages.
#'
#' @return List with one element per fleet, \code{NULL} for fleets that are not
#'   multivariate normal:
#'   \describe{
#'     \item{\code{d}, \code{lambda}}{From \code{\link{cov_to_factor}}.}
#'     \item{\code{row}}{Each cell's row in the covariance \code{[n_regions x n_yrs x
#'       n_seas]}, \code{NA} elsewhere.}
#'     \item{\code{d_mean}, \code{lambda_mean}}{Used for cells outside the covariance.}
#'     \item{\code{chol_lower}}{Lower Cholesky factor of the covariance, used by
#'       \code{\link{draw_sim_idx_mvn}}.}
#'   }
#'
#' @keywords internal
build_idx_factor <- function(cov_list, like_type_vals, use_arr, n_fleets, what) {

  # check each covariance against the cells its fleet observes
  cov_parsed <- parse_idx_cov(cov_list, like_type_vals, use_arr, n_fleets, what)

  # container, NULL for fleets that are not multivariate normal
  idx_factor <- vector("list", n_fleets)

  for(f in seq_len(n_fleets)) {

    if(like_type_vals[f] != 2) next # not multivariate normal

    # sd and loading of each observation
    tmp_factor <- cov_to_factor(cov_mat = cov_parsed[[f]])

    # each observed cell's row in the covariance, NA where nothing is observed
    tmp_use <- array(use_arr[,,,f], dim = dim(use_arr)[1:3])
    cov_row <- array(NA, dim = dim(tmp_use))
    cov_row[which(tmp_use == 1)] <- seq_len(sum(tmp_use == 1))

    idx_factor[[f]] <- list(
      d = tmp_factor$d,
      lambda = tmp_factor$lambda,
      row = cov_row,
      d_mean = mean(tmp_factor$d), # for cells outside the covariance
      lambda_mean = mean(tmp_factor$lambda),
      chol_lower = t(chol(cov_parsed[[f]])) # the full covariance, for the cells it covers
    )

  } # end f loop

  return(idx_factor)

} # end function

#' Factor sd and loading for one simulated index cell
#'
#' A cell inside the covariance gets its own sd and loading. A cell outside it (a
#' projection year, or a cell the fleet was not fit to) gets the mean sd and loading, so
#' the series can be drawn past the end of the data.
#'
#' @param mvn One fleet's element from \code{\link{build_idx_factor}}.
#' @param r,y,seas Region, year and season indices.
#'
#' @return List with \code{d}, \code{lambda}, and \code{row}, the cell's row in the
#'   covariance (\code{NA} outside it).
#'
#' @keywords internal
resolve_idx_factor <- function(mvn, r, y, seas) {

  # inside the covariance, the cell's own sd and loading
  if(y <= dim(mvn$row)[2]) {
    cov_row <- mvn$row[r,y,seas]
    if(!is.na(cov_row)) return(list(d = mvn$d[cov_row], lambda = mvn$lambda[cov_row], row = cov_row))
  }

  # outside it, the mean sd and loading
  return(list(d = mvn$d_mean, lambda = mvn$lambda_mean, row = NA))

} # end function

#' Index sd for a multivariate normal fleet with a coefficient of variation
#'
#' @param mvn One fleet's element from \code{\link{build_idx_factor}}, or \code{NULL} for a
#'   fleet without a covariance.
#' @param r,y,seas Region, year and season indices.
#' @param idx_cv Coefficient of variation.
#' @param idx Index value the coefficient of variation is multiplied by.
#'
#' @return The covariance's sd for a cell it covers, and \code{idx_cv * idx} otherwise.
#'
#' @keywords internal
get_idx_cv_sd <- function(mvn, r, y, seas, idx_cv, idx) {

  if(!is.null(mvn)) {
    idx_factor <- resolve_idx_factor(mvn, r, y, seas)
    if(!is.na(idx_factor$row)) return(idx_factor$d)
  }

  return(idx_cv * idx)

} # end function

#' Draw each multivariate normal index fleet's errors over its covariance
#'
#' The cells a fleet's covariance covers are drawn together for each replicate, as
#' \code{t(chol(Cov)) \%*\% z}, so the draws have the covariance the estimation model
#' uses. Cells outside it (projection years) use the common-factor approximation from
#' \code{\link{cov_to_factor}}.
#'
#' @param sim_env Simulation environment with \code{fish_idx_mvn} or \code{srv_idx_mvn}
#'   from \code{\link{build_idx_factor}}.
#'
#' @return \code{invisible(NULL)}. \code{sim_env} gains \code{fish_idx_mvn_eps} and
#'   \code{srv_idx_mvn_eps}, one matrix \code{[n_rows x n_sims]} per multivariate normal
#'   fleet, \code{NULL} for the others.
#'
#' @keywords internal
draw_sim_idx_mvn <- function(sim_env) {

  for(prefix in c("fish", "srv")) {

    idx_mvn <- sim_env[[paste0(prefix, "_idx_mvn")]]
    idx_errors <- vector("list", length(idx_mvn)) # container, one matrix per fleet

    for(f in seq_along(idx_mvn)) {

      chol_lower <- idx_mvn[[f]]$chol_lower
      if(is.null(chol_lower)) next # not an mvn fleet, or a list built before the full draw existed

      # independent normals, then correlated through the covariance
      n_cells <- nrow(chol_lower)
      std_normals <- base::matrix(stats::rnorm(n_cells * sim_env$n_sims), nrow = n_cells) # cells by replicates
      idx_errors[[f]] <- chol_lower %*% std_normals

    } # end f loop

    sim_env[[paste0(prefix, "_idx_mvn_eps")]] <- idx_errors

  } # end prefix loop

  return(invisible(NULL))

} # end function

#' Draw an observed index under its likelihood
#'
#' Draws an observed index under the same likelihood the estimation model uses for it, so
#' a self-test of a normal or multivariate normal index is not simulated with lognormal
#' error.
#'
#' @param true True index values.
#' @param se Observation error sd, on the log scale for lognormal and the arithmetic scale
#'   for normal. Not used for multivariate normal, which takes its scale from the
#'   covariance.
#' @param like_type Likelihood code: \code{0} lognormal, \code{1} normal, \code{2}
#'   multivariate normal (default = \code{0}).
#' @param d Common-factor sd for this observation, from \code{\link{cov_to_factor}}
#'   (default = \code{NULL}). Required under multivariate normal.
#' @param lambda Common-factor loading for this observation, from
#'   \code{\link{cov_to_factor}} (default = \code{NULL}). Required under multivariate
#'   normal.
#' @param u Shared factor draw for this fleet and replicate, constant across years
#'   (default = \code{NULL}). Required under multivariate normal.
#' @param bias_correct_oe Whether a lognormal observation is drawn at its mean (\code{1})
#'   or median (\code{0}) (default = \code{0}).
#'
#' @return Observed index values, the same length as \code{true}.
#'
#' @keywords internal
draw_index_obs <- function(true, se, like_type = 0, d = NULL, lambda = NULL, u = NULL, bias_correct_oe = 0) {

  n_obs <- length(true)

  # multivariate normal, a shared factor plus independent error
  if(like_type == 2) {
    if(is.null(d) || is.null(lambda) || is.null(u)) stop("A multivariate normal index draw needs d, lambda and u from cov_to_factor().")
    indep_error <- stats::rnorm(n_obs, 0, 1)
    return(true + d * (lambda * u + sqrt(1 - lambda^2) * indep_error))
  }

  # one error per observation, NA where the sd is missing or negative
  obs_sd <- rep_len(se, n_obs)
  valid_sd <- is.finite(obs_sd) & obs_sd >= 0
  obs_error <- rep(NA, n_obs)
  if(any(valid_sd)) obs_error[valid_sd] <- stats::rnorm(sum(valid_sd), 0, obs_sd[valid_sd])

  # normal
  if(like_type == 1) return(true + obs_error)

  # lognormal, centered so the true index is its mean when bias corrected
  bias_corr <- if(isTRUE(bias_correct_oe == 1)) -0.5 * obs_sd^2 else 0
  if(like_type == 0) return(true * exp(obs_error + bias_corr))

} # end function

# Operating model
#
# Generates the data an assessment would see from the operating model's true state, including catch and
# survey compositions and indices, and tag releases and recaptures, each with its own error.

# Composition and Age-at-Length Draws ---------------------------------------

#' Simulate age or length compositions
#'
#' Draws compositions for one region, year, fleet, season and replicate. The expected
#' composition is mapped onto the observed bins first (through ageing error for ages and
#' the length bin map for lengths), so the draw comes from the distribution the estimation
#' model fits. Aggregated compositions are drawn once, at the last region.
#'
#' @param r,y,f,seas,sim Region, year, fleet, season and replicate indices.
#' @param Exp Expected compositions \code{[n_pop x n_regions x n_yrs x n_seas x n_cat x
#'   n_sexes x n_fleets x n_sims]}.
#' @param ISS Input sample sizes \code{[n_regions x n_yrs x n_seas x n_sexes x n_fleets x
#'   n_sims]} (default = \code{NULL}). Read when \code{pop_specific = FALSE}.
#' @param AgeingError Ageing error \code{[n_yrs x n_ages x n_obs_ages x n_sims]}. For length
#'   compositions, the length bin map \code{[n_lens x n_obs_lens]}, or \code{NULL} when
#'   lengths are recorded on the model's bins.
#' @param comp_like Composition likelihood for each fleet \code{[n_fleets]}
#'   (default = \code{NULL}). Options:
#'   \itemize{
#'     \item \code{0}: Multinomial
#'     \item \code{1}: Dirichlet-multinomial
#'     \item \code{2}, \code{3}, \code{4}: Logistic-normal (iid, 1d AR1, 2d AR1)
#'     \item \code{5}, \code{6}, \code{7}: Logistic-normal with empty bins dropped, with the
#'       variance divided by \code{ISS}
#'     \item \code{999}: None
#'   }
#' @param ln_theta Log overdispersion (Dirichlet-multinomial) or log sd (logistic-normal)
#'   \code{[n_regions x n_sexes x n_fleets]} (default = \code{NULL}).
#' @param corr_pars Logistic-normal correlation parameters, unconstrained \code{[n_regions x
#'   n_sexes x n_fleets x n_corr_pars]} (default = \code{NULL}).
#' @param ln_theta_agg \code{ln_theta} for aggregated compositions \code{[n_fleets]}
#'   (default = \code{NULL}).
#' @param corr_pars_agg \code{corr_pars} for aggregated compositions \code{[n_fleets]}
#'   (default = \code{NULL}).
#' @param comp_type Composition type \code{[n_yrs x n_fleets]}: \code{0} aggregated,
#'   \code{1} split by region and sex, \code{2} split by region and joint by sex,
#'   \code{999} none (default = \code{NULL}).
#' @param n_sexes,n_pop,n_regions,n_cat Model dimensions, where \code{n_cat} is the number
#'   of ages or lengths.
#' @param Obs Observed compositions, dimensioned as \code{Exp} with the observed bins in
#'   place of \code{n_cat}.
#' @param pop_specific Whether each population is drawn from its own inputs
#'   (default = \code{FALSE}).
#' @param ISS_pop Population-specific input sample sizes \code{[n_pop x n_regions x n_yrs x
#'   n_seas x n_sexes x n_fleets x n_sims]} (default = \code{NULL}). Read when
#'   \code{pop_specific = TRUE}.
#' @param pop_comp_like \code{comp_like} for population-specific compositions
#'   (default = \code{NULL}).
#' @param pop_comp_type \code{comp_type} for population-specific compositions
#'   (default = \code{NULL}).
#' @param ln_pop_theta \code{ln_theta} for population-specific compositions \code{[n_pop x
#'   n_regions x n_sexes x n_fleets]} (default = \code{NULL}).
#' @param pop_corr_pars \code{corr_pars} for population-specific compositions \code{[n_pop x
#'   n_regions x n_sexes x n_fleets x n_corr_pars]} (default = \code{NULL}).
#' @param ln_pop_theta_agg \code{ln_theta_agg} for population-specific compositions
#'   \code{[n_pop x n_fleets]} (default = \code{NULL}).
#' @param pop_corr_pars_agg \code{corr_pars_agg} for population-specific compositions
#'   \code{[n_pop x n_fleets]} (default = \code{NULL}).
#' @param age_or_len \code{0} for age compositions (ageing error) or \code{1} for length
#'   compositions (length bin map) (default = \code{0}).
#' @param exp_seas Seasons whose expected numbers are summed into the composition drawn in
#'   \code{seas} (default = \code{seas}). Every season for a data source reported as a
#'   year total.
#'
#' @return \code{Obs} with the draws at \code{[r, y, seas, , , f, sim]}, or
#'   \code{[p, r, y, seas, , , f, sim]} under \code{pop_specific = TRUE}.
#'
#' @keywords internal
simulate_comps <- function(r,
                           y,
                           f,
                           seas,
                           sim,
                           Exp,
                           ISS  = NULL,
                           AgeingError,
                           comp_like  = NULL,
                           ln_theta  = NULL,
                           corr_pars  = NULL,
                           ln_theta_agg  = NULL,
                           corr_pars_agg  = NULL,
                           comp_type = NULL,
                           n_sexes,
                           n_pop = NULL,
                           n_regions,
                           n_cat,
                           Obs,
                           pop_specific = FALSE,
                           ISS_pop = NULL,
                           pop_comp_like = NULL,
                           pop_comp_type = NULL,
                           ln_pop_theta = NULL,
                           pop_corr_pars = NULL,
                           ln_pop_theta_agg = NULL,
                           pop_corr_pars_agg = NULL,
                           age_or_len = 0,
                           exp_seas = seas) {

  if(!pop_specific && (comp_type[y,f] == 999 || comp_like[f] == 999)) return(Obs)
  if(pop_specific && (pop_comp_type[y,f] == 999 || pop_comp_like[f] == 999)) return(Obs)

  # ageing error for ages, the length bin map for lengths (NULL when lengths sit on the model bins)
  if(age_or_len == 0) {
    bin_map <- array(AgeingError[y,,,sim], dim = dim(AgeingError)[2:3])
  } else {
    bin_map <- AgeingError
  }

  # map the expected composition onto the recorded bins before the draw, as the fit does. one column per sex
  map_bins <- function(prob) {
    if(is.null(bin_map)) return(prob)
    return(as.vector(t(bin_map) %*% matrix(prob, nrow = nrow(bin_map))))
  }

  # one composition draw. theta and corr are read only by the likelihoods that use them, and any other
  # code returns NULL so nothing is written
  draw_comp <- function(prob, n_samp, like, theta, corr) {

    if(isTRUE(sum(prob) == 0)) return(NULL) # nothing caught here
    exp_props <- prob / sum(prob) # expected proportions

    # multinomial
    if(like == 0) return(stats::rmultinom(n = 1, size = n_samp, prob = exp_props))

    # dirichlet-multinomial
    if(like == 1) return(rdirM(n = 1, N = n_samp, alpha = (theta * n_samp) * exp_props))

    # logistic normal
    if(like %in% 2:7) {
      return(rlogistnormal(exp = exp_props,
                           pars = c(theta, comp_corr_natural(corr, like)), # dispersion, then correlations
                           comp_like = like,
                           n_sexes = n_sexes,
                           ISS = n_samp))
    }

    return(NULL)
  }

  if(pop_specific == FALSE) {

    # split by sex, so each sex is its own sample
    if(comp_type[y,f] == 1) {
      for(s in 1:n_sexes) {
        tmp_prob <- apply(Exp[,r,y,exp_seas,,s,f,sim, drop = FALSE], 5, sum) # expected numbers at age or length
        tmp_prob <- map_bins(tmp_prob) # onto the recorded bins
        drawn <- draw_comp(prob = tmp_prob,
                           n_samp = ISS[r,y,seas,s,f,sim],
                           like = comp_like[f],
                           theta = exp(ln_theta[r,s,f]),
                           corr = corr_pars[r,s,f,])
        if(!is.null(drawn)) {
          Obs[r,y,seas,,s,f,sim] <- array(as.vector(drawn), dim = dim(Obs[r,y,seas,,s,f,sim, drop = FALSE]))
        }
      } # end s loop
    } # end split by sex

    # joint compositions, one sample across the bin by sex stack
    if(comp_type[y,f] == 2) {
      tmp_prob <- apply(Exp[,r,y,exp_seas,,,f,sim, drop = FALSE], c(5,6), sum) # expected numbers, bin by sex
      tmp_prob <- map_bins(tmp_prob) # onto the recorded bins, sex by sex
      drawn <- draw_comp(prob = tmp_prob,
                         n_samp = ISS[r,y,seas,1,f,sim],
                         like = comp_like[f],
                         theta = exp(ln_theta[r,1,f]),
                         corr = corr_pars[r,1,f,])
      if(!is.null(drawn)) {
        Obs[r,y,seas,,,f,sim] <- array(as.vector(drawn), dim = dim(Obs[r,y,seas,,,f,sim, drop = FALSE]))
      }
    } # end joint compositions

    # aggregated across regions and sexes, drawn once when the last region arrives
    if(r == n_regions && comp_type[y,f] == 0) {
      tmp_prob <- apply(Exp[,,y,exp_seas,,,f,sim, drop = FALSE], 5, sum) # expected numbers, every region and sex summed
      if(sum(tmp_prob) > 0) tmp_prob <- tmp_prob / sum(tmp_prob)
      tmp_prob <- map_bins(tmp_prob) # onto the recorded bins
      drawn <- draw_comp(prob = tmp_prob,
                         n_samp = ISS[1,y,seas,1,f,sim],
                         like = comp_like[f],
                         theta = exp(ln_theta_agg[f]),
                         corr = corr_pars_agg[f])
      if(!is.null(drawn)) {
        Obs[1,y,seas,,1,f,sim] <- array(as.vector(drawn), dim = dim(Obs[1,y,seas,,1,f,sim, drop = FALSE]))
      }
    } # end aggregated compositions

  } # end if not pop-specific

  if(pop_specific == TRUE) {
    for(p in 1:n_pop) {

      # split by sex, so each sex is its own sample
      if(pop_comp_type[y,f] == 1) {
        for(s in 1:n_sexes) {
          tmp_prob <- apply(Exp[p,r,y,exp_seas,,s,f,sim, drop = FALSE], 5, sum) # expected numbers at age or length
          tmp_prob <- map_bins(tmp_prob) # onto the recorded bins
          drawn <- draw_comp(prob = tmp_prob,
                             n_samp = ISS_pop[p,r,y,seas,s,f,sim],
                             like = pop_comp_like[f],
                             theta = exp(ln_pop_theta[p,r,s,f]),
                             corr = pop_corr_pars[p,r,s,f,])
          if(!is.null(drawn)) {
            Obs[p,r,y,seas,,s,f,sim] <- array(as.vector(drawn), dim = dim(Obs[p,r,y,seas,,s,f,sim, drop = FALSE]))
          }
        } # end s loop
      } # end split by sex

      # joint compositions, one sample across the bin by sex stack
      if(pop_comp_type[y,f] == 2) {
        tmp_prob <- apply(Exp[p,r,y,exp_seas,,,f,sim, drop = FALSE], c(5,6), sum) # expected numbers, bin by sex
        tmp_prob <- map_bins(tmp_prob) # onto the recorded bins, sex by sex
        drawn <- draw_comp(prob = tmp_prob,
                           n_samp = ISS_pop[p,r,y,seas,1,f,sim],
                           like = pop_comp_like[f],
                           theta = exp(ln_pop_theta[p,r,1,f]),
                           corr = pop_corr_pars[p,r,1,f,])
        if(!is.null(drawn)) {
          Obs[p,r,y,seas,,,f,sim] <- array(as.vector(drawn), dim = dim(Obs[p,r,y,seas,,,f,sim, drop = FALSE]))
        }
      } # end joint compositions

      # aggregated across regions and sexes, drawn once when the last region arrives
      if(r == n_regions && pop_comp_type[y,f] == 0) {
        tmp_prob <- apply(Exp[p,,y,exp_seas,,,f,sim, drop = FALSE], 5, sum) # expected numbers, every region and sex summed
        if(sum(tmp_prob) > 0) tmp_prob <- tmp_prob / sum(tmp_prob)
        tmp_prob <- map_bins(tmp_prob) # onto the recorded bins
        drawn <- draw_comp(prob = tmp_prob,
                           n_samp = ISS_pop[p,1,y,seas,1,f,sim],
                           like = pop_comp_like[f],
                           theta = exp(ln_pop_theta_agg[p,f]),
                           corr = pop_corr_pars_agg[p,f])
        if(!is.null(drawn)) {
          Obs[p,1,y,seas,,1,f,sim] <- array(as.vector(drawn), dim = dim(Obs[p,1,y,seas,,1,f,sim, drop = FALSE]))
        }
      } # end aggregated compositions

    } # end p loop
  } # end if pop-specific

  return(Obs)

} # end function

#' Simulate conditional age-at-length observations
#'
#' Draws one age composition per length bin from the fleet's numbers at length and age,
#' summed over populations and read through the fleet's ageing error. The draw for length
#' bin \eqn{l} is a multinomial (or Dirichlet-multinomial) of \code{ISS[l]} fish across
#' observed ages, which is the conditional \eqn{P(a \mid l)} the estimation model fits.
#' Composition types follow \code{\link{simulate_comps}}.
#'
#' @param r,y,f,seas,sim Region, year, fleet, season and replicate indices.
#' @param Joint Numbers at length and age for this year, season and replicate \code{[n_pop
#'   x n_regions x n_lens x n_ages x n_sexes]}.
#' @param ISS Number of fish aged in each length row \code{[n_regions x n_yrs x n_seas x
#'   n_caal_lens x n_sexes x n_fleets x n_sims]}. A zero skips the row.
#' @param AgeingError Ageing error \code{[n_yrs x n_ages x n_obs_ages x n_sims]}.
#' @param comp_like Likelihood for each fleet: \code{0} multinomial, \code{1}
#'   Dirichlet-multinomial, \code{999} none.
#' @param ln_theta Dirichlet-multinomial log overdispersion \code{[n_regions x n_sexes x
#'   n_fleets]}.
#' @param ln_theta_agg \code{ln_theta} for aggregated compositions \code{[n_fleets]}.
#' @param comp_type Composition type \code{[n_yrs x n_fleets]}, as in
#'   \code{\link{simulate_comps}}.
#' @param n_sexes,n_regions,n_lens Model dimensions.
#' @param Obs Observed conditional age-at-length \code{[n_regions x n_yrs x n_seas x
#'   n_caal_lens x n_obs_ages x n_sexes x n_fleets x n_sims]}.
#' @param CAAL_LenBinMap Indicator matrix \code{[n_lens x n_caal_lens]} of the model length
#'   bins each length row covers (default = \code{NULL}, one row per model bin).
#'
#' @return The updated \code{Obs}.
#'
#' @keywords internal
simulate_caal <- function(r, y, f, seas, sim, Joint, ISS, AgeingError,
                          comp_like, ln_theta, ln_theta_agg, comp_type,
                          n_sexes, n_regions, n_lens, Obs, CAAL_LenBinMap = NULL) {

  if(comp_type[y,f] == 999 || comp_like[f] == 999) return(Obs)
  if(comp_type[y,f] == 0 && r != n_regions) return(Obs) # aggregated, so drawn once when the last region arrives

  # dimensions
  n_pop <- dim(Joint)[1]
  n_caal_lens <- if(is.null(CAAL_LenBinMap)) n_lens else ncol(CAAL_LenBinMap) # age-at-length rows
  tmp_ageing_error <- array(AgeingError[y,,,sim], dim = dim(AgeingError)[2:3]) # model age by observed age
  n_obs_ages <- ncol(tmp_ageing_error)

  # numbers at observed age by region, length row and sex, for the regions this draw reads
  numbers_at_len <- array(0, dim = c(n_regions, n_caal_lens, n_obs_ages, n_sexes))
  tmp_regions <- if(comp_type[y,f] == 0) 1:n_regions else r
  for(rr in tmp_regions) {
    for(l in 1:n_caal_lens) {

      len_bins <- if(is.null(CAAL_LenBinMap)) l else which(CAAL_LenBinMap[,l] != 0) # model length bins this row covers

      for(s in 1:n_sexes) {
        tmp_at_age <- 0 # numbers at model age
        for(p in 1:n_pop) {
          for(len_bin in len_bins) {
            tmp_at_age <- tmp_at_age + Joint[p,rr,len_bin,,s]
          } # end len_bin loop
        } # end p loop
        numbers_at_len[rr,l,,s] <- as.vector(tmp_at_age %*% tmp_ageing_error) # onto the observed ages
      } # end s loop

    } # end l loop
  } # end rr loop

  # one draw of n_samp fish across ages, zeros when no fish are aged or none are there
  draw_ages <- function(numbers, n_samp, ln_theta) {
    n_samp <- round(n_samp)
    if(n_samp <= 0 || sum(numbers) <= 0) return(rep(0, length(numbers)))
    exp_props <- numbers / sum(numbers) # expected proportions
    if(comp_like[f] == 0) return(as.vector(stats::rmultinom(n = 1, size = n_samp, prob = exp_props))) # multinomial
    return(as.vector(rdirM(n = 1, N = n_samp, alpha = (exp(ln_theta) * n_samp) * exp_props))) # dirichlet-multinomial
  }

  for(l in 1:n_caal_lens) {

    # split by region and sex, so each sex in this row is its own sample
    if(comp_type[y,f] == 1) {
      for(s in 1:n_sexes) {
        Obs[r,y,seas,l,,s,f,sim] <- draw_ages(numbers = numbers_at_len[r,l,,s],
                                              n_samp = ISS[r,y,seas,l,s,f,sim],
                                              ln_theta = ln_theta[r,s,f])
      } # end s loop
    } # end split by region and sex

    # joint by sex, one sample across the age by sex stack, age fastest then sex
    if(comp_type[y,f] == 2) {
      drawn <- draw_ages(numbers = as.vector(numbers_at_len[r,l,,]),
                         n_samp = ISS[r,y,seas,l,1,f,sim],
                         ln_theta = ln_theta[r,1,f])
      Obs[r,y,seas,l,,,f,sim] <- array(drawn, dim = c(n_obs_ages, n_sexes))
    } # end joint by sex

    # aggregated, one sample over every region and sex
    if(comp_type[y,f] == 0) {
      tmp_numbers <- 0
      for(rr in 1:n_regions) {
        for(s in 1:n_sexes) {
          tmp_numbers <- tmp_numbers + numbers_at_len[rr,l,,s]
        } # end s loop
      } # end rr loop
      Obs[1,y,seas,l,,1,f,sim] <- draw_ages(numbers = tmp_numbers,
                                            n_samp = ISS[1,y,seas,l,1,f,sim],
                                            ln_theta = ln_theta_agg[f])
    } # end aggregated

  } # end l loop

  return(Obs)

} # end function

# Tag Recapture Draws -------------------------------------------------------

#' Simulate conventional tag recaptures for fishery fleets
#'
#' Draws observed recaptures for one liberty, season and cohort cell from the predicted
#' recaptures. Dimensions not in \code{tag_recaptures_attr} are summed and written into
#' index 1. The release-conditioned forms add a not-recaptured bin before the draw and
#' remove it after, and the recovery-conditioned forms condition on the total predicted
#' recaptures.
#'
#' @param conv_fish_tag_like Likelihood code: \code{0} Poisson, \code{1} negative binomial,
#'   \code{2} release-conditioned multinomial, \code{3} recovery-conditioned multinomial,
#'   \code{4} release-conditioned Dirichlet-multinomial, \code{5} recovery-conditioned
#'   Dirichlet-multinomial.
#' @param tag_recaptures_attr Dimensions resolved in the recapture likelihood, from
#'   \code{"p"}, \code{"a"} and \code{"s"} joined by underscores. Region and fleet are
#'   always resolved.
#' @param conv_tagged_fish Tagged fish released \code{[n_conv_tag_cohorts x n_pop x n_ages
#'   x n_sexes x n_sims]}, the sample size for the release-conditioned forms.
#' @param pred_conv_tag_fish_recap Predicted recaptures \code{[conv_tag_max_liberty x
#'   n_seas x n_conv_tag_cohorts x n_pop x n_regions x n_ages x n_sexes x n_fish_fleets x
#'   n_sims]}.
#' @param obs_conv_tag_fish_recap Observed recaptures, dimensioned as
#'   \code{pred_conv_tag_fish_recap}.
#' @param ln_conv_fish_tag_theta Log overdispersion. The negative binomial size is
#'   \code{exp(ln_conv_fish_tag_theta)}, and the Dirichlet-multinomial concentration is
#'   \code{exp(ln_conv_fish_tag_theta) * N * p}. Not used by the Poisson and multinomial.
#' @param ry,rseas,tc,sim Years at liberty, recovery season, tag cohort and replicate
#'   indices.
#' @param n_pop,n_regions,n_ages,n_sexes,n_fish_fleets Model dimensions.
#' @param tag_pools List of the population, age and sex groups the estimation model pools
#'   recaptures over (\code{conv_tag_pop_pool} and the others) (default = \code{NULL},
#'   each cell drawn on its own). Under the negative binomial, a group with more than one
#'   resolved level is drawn once, into the group's first level.
#' @param tag_fleets Fleets whose recaptures the estimation model fits
#'   (\code{use_conv_fish_tagging = 1}) (default = \code{NULL}, all fleets). The
#'   recovery-conditioned forms draw their total over these fleets only.
#'
#' @return \code{obs_conv_tag_fish_recap} with the draws filled in at \code{[ry, rseas, tc,
#'   , , , , , sim]}, with summed dimensions at index 1.
#'
#' @keywords internal
simulate_conv_tag_fish_recaptures <- function(conv_fish_tag_like,
                                              tag_recaptures_attr,
                                              conv_tagged_fish,
                                              pred_conv_tag_fish_recap,
                                              obs_conv_tag_fish_recap,
                                              ln_conv_fish_tag_theta,
                                              ry,
                                              rseas,
                                              tc,
                                              sim,
                                              n_pop,
                                              n_regions,
                                              n_ages,
                                              n_sexes,
                                              n_fish_fleets,
                                              tag_pools = NULL,
                                              tag_fleets = NULL
                                              ) {

  # get full dimensions of tag recaptures we simulate
  full_dims  <- c(n_pop, n_regions, n_ages, n_sexes, n_fish_fleets)
  attr_parts <- strsplit(tag_recaptures_attr, "_")[[1]]

  # Which of the 5 free dims (pop=1, region=2, age=3, sex=4, fleet=5) to retain
  # Region and fleet are always kept; pop/age/sex kept only if present in attr string
  keep_dims <- c(
    if("p" %in% attr_parts) 1,
    2,                            # region always kept
    if("a" %in% attr_parts) 3,
    if("s" %in% attr_parts) 4,
    5                             # fleet always kept
  )

  # get obs slice indices, full range if dim is kept, fixed at 1 if marginalized out
  pop_idx <- if("p" %in% attr_parts) seq_len(n_pop)   else 1
  age_idx <- if("a" %in% attr_parts) seq_len(n_ages)  else 1
  sex_idx <- if("s" %in% attr_parts) seq_len(n_sexes) else 1
  reg_idx <- seq_len(n_regions)   # always full
  flt_idx <- seq_len(n_fish_fleets) # always full

  # Function to marginalize tag recaptures. If dims == 5, then keep dimensions, otherwise,
  # marginalize and retain the kept dimensions
  marginalize <- function(vals) {
    tmp_vals <- array(vals, dim = full_dims)
    if(length(keep_dims) < 5) tmp_vals <- apply(tmp_vals, keep_dims, sum)
    return(tmp_vals)
  }

  # a negative binomial over a pooled group is one draw, since the sum of several is not the negative
  # binomial the group's count is fit with; an unattended dim is a single group summed into level one
  attended_groups <- function(dim_tag, pool, n_levels) {
    if(!dim_tag %in% attr_parts) return(list(seq_len(n_levels))) # summed into level one
    if(is.null(pool)) return(as.list(seq_len(n_levels))) # one group per level
    return(pool)
  }

  # the groups each dimension is pooled over, and whether any resolved one holds more than one level
  pools <- list(pop = attended_groups("p", tag_pools$pop, n_pop),
                age = attended_groups("a", tag_pools$age, n_ages),
                sex = attended_groups("s", tag_pools$sex, n_sexes))
  pooled_attended <- (("p" %in% attr_parts) && any(lengths(pools$pop) > 1)) ||
                     (("a" %in% attr_parts) && any(lengths(pools$age) > 1)) ||
                     (("s" %in% attr_parts) && any(lengths(pools$sex) > 1))

  # negative binomial with pooled groups, one draw per group into its first level
  if(conv_fish_tag_like == 1 && pooled_attended) {

    tmp_pred_recap <- array(pred_conv_tag_fish_recap[ry, rseas, tc, , , , , , sim], dim = full_dims) # pop, region, age, sex, fleet
    tmp_sim_recap <- array(0, dim = full_dims)

    for(pop_group in pools$pop) {
      for(age_group in pools$age) {
        for(sex_group in pools$sex) {
          for(r in 1:n_regions) {
            for(f in 1:n_fish_fleets) {
              group_mu <- sum(tmp_pred_recap[pop_group, r, age_group, sex_group, f]) # the group's expected recaptures
              tmp_sim_recap[pop_group[1], r, age_group[1], sex_group[1], f] <- stats::rnbinom(n = 1,
                                                                                              mu = group_mu,
                                                                                              size = exp(ln_conv_fish_tag_theta))
            } # end f loop
          } # end r loop
        } # end sex_group loop
      } # end age_group loop
    } # end pop_group loop

    obs_conv_tag_fish_recap[ry, rseas, tc, , , , , , sim] <- tmp_sim_recap
    return(obs_conv_tag_fish_recap)
  } # end pooled negative binomial

  # Poisson or Neg Bin
  if(conv_fish_tag_like %in% c(0, 1)) {
    lambda <- marginalize(pred_conv_tag_fish_recap[ry, rseas, tc, , , , , , sim]) # get lambda / mu parameter

    # simulate
    if(conv_fish_tag_like == 0) {
      tmp_sim_recap <- stats::rpois(n = length(lambda), lambda = lambda)
    } else {
      tmp_sim_recap <- stats::rnbinom(n = length(lambda), mu = lambda, size = exp(ln_conv_fish_tag_theta))
    }

    # input
    obs_conv_tag_fish_recap[ry, rseas, tc, pop_idx, reg_idx, age_idx, sex_idx, flt_idx, sim] <- tmp_sim_recap
  } # end Poisson or negative binomial

  # Multinomial or Dirichlet Multinomial (Release conditioned)
  if(conv_fish_tag_like %in% c(2, 4)) {
    tmp_n_tags_rel <- round(sum(conv_tagged_fish[tc, , , , sim])) # get sample size
    if(tmp_n_tags_rel == 0) return(obs_conv_tag_fish_recap) # no tags released, so none recaptured
    tmp_recap      <- marginalize(pred_conv_tag_fish_recap[ry, rseas, tc, , , , , , sim] / tmp_n_tags_rel) # marginalize
    tmp_probs      <- c(tmp_recap, 1 - sum(tmp_recap)) # get non-recaptured state

    # simulate
    if(conv_fish_tag_like == 2) {
      tmp_sim_recap <- stats::rmultinom(n = 1, size = tmp_n_tags_rel, prob = tmp_probs)
    } else {
      tmp_sim_recap <- rdirM(n = 1, N = tmp_n_tags_rel, alpha = exp(ln_conv_fish_tag_theta) * tmp_n_tags_rel * tmp_probs)
    }

    # Drop the "not recaptured" bin and restore array shape
    tmp_sim_recap <- array(tmp_sim_recap[-length(tmp_sim_recap)], dim(tmp_recap))
    obs_conv_tag_fish_recap[ry, rseas, tc, pop_idx, reg_idx, age_idx, sex_idx, flt_idx, sim] <- tmp_sim_recap
  } # end release conditioned

  # Multinomial or Dirichlet Multinomial (Recovery conditioned)
  if(conv_fish_tag_like %in% c(3, 5)) {
    # the estimation model conditions on the recaptures of the fleets that report tags, so only they share the total
    tmp_pred_recap <- array(pred_conv_tag_fish_recap[ry, rseas, tc, , , , , , sim], dim = full_dims) # pop, region, age, sex, fleet
    reporting <- if(is.null(tag_fleets)) 1:n_fish_fleets else tag_fleets
    not_reporting <- setdiff(1:n_fish_fleets, reporting)
    if(length(not_reporting) > 0) tmp_pred_recap[,,,,not_reporting] <- 0
    tmp_n_tags_recap <- round(sum(tmp_pred_recap)) # get sample size
    if(tmp_n_tags_recap == 0) return(obs_conv_tag_fish_recap) # under half a recapture expected, so none drawn
    tmp_probs        <- marginalize(tmp_pred_recap / tmp_n_tags_recap) # share of the recaptures in each cell

    # simulate
    if(conv_fish_tag_like == 3) {
      tmp_sim_recap <- stats::rmultinom(n = 1, size = tmp_n_tags_recap, prob = c(tmp_probs))
    } else {
      tmp_sim_recap <- rdirM(n = 1, N = tmp_n_tags_recap, alpha = exp(ln_conv_fish_tag_theta) * tmp_n_tags_recap * c(tmp_probs))
    }

    # input
    obs_conv_tag_fish_recap[ry, rseas, tc, pop_idx, reg_idx, age_idx, sex_idx, flt_idx, sim] <- tmp_sim_recap
  } # end recovery conditioned

  return(obs_conv_tag_fish_recap)

} # end function

#' Sum tag counts over the dimensions the recapture likelihood does not resolve
#'
#' Sums population, age and sex dimensions not in \code{tag_recaptures_attr} into index 1
#' and zeros the other indices. Used to match the released tags \code{conv_tagged_fish}
#' to the resolution of the recapture likelihood.
#'
#' @param vals Tag counts, read as \code{[n_pop x n_ages x n_sexes]}.
#' @param tag_recaptures_attr Dimensions resolved, from \code{"p"}, \code{"a"} and
#'   \code{"s"} joined by underscores, as \code{conv_fish_tag_attr} in
#'   \code{\link{Setup_Sim_Tagging}}.
#' @param n_pop Number of populations.
#' @param n_ages Number of ages.
#' @param n_sexes Number of sexes.
#'
#' @return Array \code{[n_pop x n_ages x n_sexes]} with the summed dimensions at index 1.
#'
#' @keywords internal
marginalize_conv_fish_tags <- function(vals,
                                       tag_recaptures_attr,
                                       n_pop,
                                       n_ages,
                                       n_sexes) {

  full_dims  <- c(n_pop, n_ages, n_sexes)
  attr_parts <- strsplit(tag_recaptures_attr, "_")[[1]]
  tmp <- array(vals, dim = full_dims)  # temporary array

  if(!("p" %in% attr_parts) && n_pop > 1) {
    summed        <- apply(tmp, c(2, 3), sum) # collapse pop
    tmp[]         <- 0 # zero out stuff
    tmp[1, , ]  <- summed # input into 1st pop
  }
  if(!("a" %in% attr_parts) && n_ages > 1) {
    summed        <- apply(tmp, c(1, 3), sum) # collapse ages
    tmp[]         <- 0 # zero out
    tmp[, 1, ]  <- summed # input into 1st age
  }
  if(!("s" %in% attr_parts) && n_sexes > 1) {
    summed        <- apply(tmp, c(1, 2), sum)  # collapse sexes
    tmp[]         <- 0 # zero out
    tmp[, , 1]  <- summed # input into 1st sex
  }

  return(tmp)

} # end function

# Annual Observation Generators ---------------------------------------------

#' Generate fishery catch, compositions and indices for a year
#'
#' Computes retained and dead discard catch at age (and at length when there is a
#' size-age transition matrix) for every population, region, season and fleet. Then draws
#' observed catch and discards with lognormal error, fishery indices under their index
#' likelihood, and retained and discard compositions with \code{\link{simulate_comps}}.
#' Composition draws are skipped where \code{Fmort = 0}, and discard compositions also
#' where retention is 1 at every age. Under an \code{"F_pattern"} fill of fishery input
#' sample sizes (see \code{\link{condition_closed_loop_simulations}}), the year's input
#' sample size is predicted from its F with \code{\link{predict_sim_fish_iss_fmort}}.
#'
#' @param y Year index.
#' @param sim Replicate index.
#' @param sim_env Simulation environment from \code{\link{Setup_sim_env}}, modified in place
#'   (\code{CAA}, \code{DAA}, \code{CAL}, \code{DAL}, the true and observed catch,
#'   discards, indices and compositions, and their input sample sizes).
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
generate_fishery_catch_comp_idx <- function(y, sim, sim_env) {

  sim_env$y   <- y
  sim_env$sim <- sim
  sim_env$sim_env <- sim_env # rename to make sure with() finds it

  with(sim_env, {
    use_bias_corr <- if(exists("bias_correct_oe")) bias_correct_oe else 0
    has_fish_key <- exists("SizeAgeTrans_fish") && !is.null(SizeAgeTrans_fish) # a size-age key of the fishery's own
    has_fish_lengths <- (exists("SizeAgeTrans") && !is.null(SizeAgeTrans)) || has_fish_key # catch at length can be formed
    fish_caal_on <- exists("do_fish_caal") && isTRUE(do_fish_caal) # fishery age-at-length is drawn

    for(seas in 1:n_seas) {

      # what's available for removals
      if(move_timing == 2) {
        Avail <- array(0, dim = c(n_pop, n_regions, n_ages, n_sexes))
        seas_steps <- move_steps
        if(is.null(seas_steps)) seas_steps <- list(seas = 1:n_seas, len = rep(1, n_seas), Mrate = Mrate) # each season one step unless it is split
        step_idx <- which(seas_steps$seas == seas) # the season's steps
        for(p in 1:n_pop) {
          for(a in 1:n_ages) {
            for(s in 1:n_sexes) {
              Avail[p,,a,s] <- integrate_seas_abundance(NAA[p,,y,seas,a,s,sim], # numbers at the start of the season
                                                        ZAA[p,,y,seas,a,s,sim], # total mortality
                                                        seas_steps$Mrate[p,,,y,step_idx,a,s,sim], # movement rates
                                                        seasdur[seas], # season duration
                                                        expm_nsub = expm_nsub,
                                                        len = seas_steps$len[step_idx])
            } # end s loop
          } # end a loop
        } # end p loop
      } else {
        Avail <- array(NAA[,,y,seas,,,sim] * (1 - exp(-ZAA[,,y,seas,,,sim])) / ZAA[,,y,seas,,,sim],
                       dim = c(n_pop, n_regions, n_ages, n_sexes))
      }

      # this season's retained catch at length and age, filled region by region and read by the age-at-length draw
      if(fish_caal_on) fish_caal_joint <- array(0, dim = c(n_pop, n_regions, n_lens, n_ages, n_sexes, n_fish_fleets))

      for(r in 1:n_regions) {
        for(f in 1:n_fish_fleets) {

          # this fleet's ageing error, built once and kept in sim_env since it costs a lot to build
          ageing_error_name <- paste0(".AgeingError_fish_cache_", f)
          if(is.null(sim_env[[ageing_error_name]])) {
            sim_env[[ageing_error_name]] <- array(AgeingError_fish[,,,f,], dim = dim(AgeingError))
          }
          AgeingError_f <- sim_env[[ageing_error_name]]

          for(p in 1:n_pop) {

            # Baranov's catch equation for retained and dead discard catch at age
            F_sel_at_age <- Fmort[r,y,seas,f,sim] * fish_sel[p,r,y,seas,,,f,sim] # fishing mortality at age and sex
            sim_env$CAA[p,r,y,seas,,,f,sim] <- (F_sel_at_age * ret_sel[p,r,y,seas,,,f,sim]) * Avail[p,r,,] # retained
            sim_env$DAA[p,r,y,seas,,,f,sim] <- (F_sel_at_age * (1 - ret_sel[p,r,y,seas,,,f,sim]) * dmr[r,y,seas,f,sim]) * Avail[p,r,,] # dead discards

            # catch at length, through the size-age key
            if(has_fish_lengths) {
              for(s in 1:n_sexes) {

                # size-age key, P(len | age), for this population, region, year, season and sex
                if(has_fish_key) {
                  tmp_size_age <- SizeAgeTrans_fish[p,r,y,seas,,,s,f,sim]
                } else {
                  tmp_size_age <- SizeAgeTrans[p,r,y,seas,,,s,sim]
                }
                size_age_key <- matrix(tmp_size_age, n_lens, n_ages) # [len, age]

                if(!isTRUE(sim_env$fish_len_comp_sel[f] == 1)) {
                  # selectivity at age, with the catch at each age spread over length by the key
                  joint_retained <- size_age_key * rep(CAA[p,r,y,seas,,s,f,sim], each = n_lens) # [len, age]
                  joint_discarded <- size_age_key * rep(DAA[p,r,y,seas,,s,f,sim], each = n_lens)
                } else {
                  # selectivity at length, with the fish available at each age spread over length, then selected length by length
                  fished_at_age <- Avail[p,r,,s] * Fmort[r,y,seas,f,sim]
                  fished_at_age[fish_sel[p,r,y,seas,,s,f,sim] == 0] <- 0 # ages the fleet does not select
                  ret_at_len <- if(is.null(sim_env$ret_sel_l)) rep(1, n_lens) else sim_env$ret_sel_l[r,y,,s,f,sim] # retention at length
                  ret_at_age <- if(is.null(sim_env$ret_sel_l)) ret_sel[p,r,y,seas,,s,f,sim] else rep(1, n_ages) # or at age
                  sel_at_len <- sim_env$fish_sel_l[r,y,,s,f,sim]
                  frac_retained <- rep(ret_at_len, n_ages) * rep(ret_at_age, each = n_lens) # fraction retained by length and age, one of the two is 1
                  joint_retained <- (size_age_key * rep(fished_at_age, each = n_lens)) * sel_at_len * frac_retained # [len, age]
                  joint_discarded <- (size_age_key * rep(fished_at_age, each = n_lens)) * sel_at_len * (1 - frac_retained) * dmr[r,y,seas,f,sim]
                }

                # catch at length, retained and discarded
                sim_env$CAL[p,r,y,seas,,s,f,sim] <- rowSums(joint_retained) # retained catch at length
                sim_env$DAL[p,r,y,seas,,s,f,sim] <- rowSums(joint_discarded) # discarded catch at length
                if(fish_caal_on) fish_caal_joint[p,r,,,s,f] <- joint_retained # joint caal

              } # end s loop
            } # end if size-age key

          } # end p loop

          # regional retained catch, in numbers (0) or weight (1)
          if(catch_units[f] == 0) sim_env$TrueCatch[r,y,seas,f,sim] <- sum(CAA[,r,y,seas,,,f,sim])
          if(catch_units[f] == 1) sim_env$TrueCatch[r,y,seas,f,sim] <- sum(CAA[,r,y,seas,,,f,sim] * WAA_fish[,r,y,seas,,,f,sim])
          catch_sd <- exp(ln_sigmaC[r,y,seas,f]) # lognormal sd
          catch_bias_corr <- if(isTRUE(use_bias_corr == 1)) -0.5 * catch_sd^2 else 0 # centers the draw so the true catch is its mean
          sim_env$ObsCatch[r,y,seas,f,sim] <- TrueCatch[r,y,seas,f,sim] * exp(stats::rnorm(1, catch_bias_corr, catch_sd))

          # catch and discards at age, the aggregated and the population-specific data sources
          draw_at_age_sources(sim_env = sim_env,
                              source = "catch",
                              y = y,
                              seas = seas,
                              r = r,
                              f = f,
                              sim = sim,
                              bias_correct_oe = use_bias_corr)
          draw_at_age_sources(sim_env = sim_env,
                              source = "discard",
                              y = y,
                              seas = seas,
                              r = r,
                              f = f,
                              sim = sim,
                              bias_correct_oe = use_bias_corr)

          # population-specific retained catch
          if(catch_units[f] == 0) sim_env$TrueCatch_pop[,r,y,seas,f,sim] <- apply(CAA[,r,y,seas,,,f,sim, drop = FALSE], 1, sum)
          if(catch_units[f] == 1) {
            sim_env$TrueCatch_pop[,r,y,seas,f,sim] <- apply(CAA[,r,y,seas,,,f,sim, drop = FALSE] * WAA_fish[,r,y,seas,,,f,sim, drop = FALSE], 1, sum)
          }
          catch_pop_sd <- exp(ln_sigmaC_pop[,r,y,seas,f]) # lognormal sd, one per population
          catch_pop_bias_corr <- if(isTRUE(use_bias_corr == 1)) -0.5 * catch_pop_sd^2 else 0
          sim_env$ObsCatch_pop[,r,y,seas,f,sim] <- sim_env$TrueCatch_pop[,r,y,seas,f,sim] * exp(stats::rnorm(n_pop, catch_pop_bias_corr, catch_pop_sd))

          # regional discards in numbers (0), weight (1), or the discarded fraction of the catch in numbers (2) or weight (3).
          # dead discards are raised by the discard mortality rate to all discards
          all_discards <- DAA[,r,y,seas,,,f,sim, drop = FALSE] / dmr[r,y,seas,f,sim] # all discards at age
          discard_waa <- sim_discard_waa(sim_env, 1:n_pop, r, y, seas, f, sim) # weight at age of the discarded fish
          if(discard_units[f] == 0) sim_env$TrueDiscard[r,y,seas,f,sim] <- sum(DAA[,r,y,seas,,,f,sim]  / dmr[r,y,seas,f,sim])
          if(discard_units[f] == 1) sim_env$TrueDiscard[r,y,seas,f,sim] <- sum(all_discards * discard_waa)
          if(discard_units[f] == 2) {
            total_catch <- CAA[,r,y,seas,,,f,sim, drop = FALSE] + all_discards # retained plus all discards
            sim_env$TrueDiscard[r,y,seas,f,sim] <- 1 - sum(CAA[,r,y,seas,,,f,sim]) / sum(total_catch)
          }
          if(discard_units[f] == 3) {
            retained_weight <- CAA[,r,y,seas,,,f,sim, drop = FALSE] * WAA_fish[,r,y,seas,,,f,sim, drop = FALSE] # retained catch in weight
            discarded_weight <- all_discards * discard_waa # all discards in weight
            sim_env$TrueDiscard[r,y,seas,f,sim] <- 1 - sum(retained_weight) / sum(retained_weight + discarded_weight)
          }
          discard_sd <- exp(ln_sigmaD[r,y,seas,f]) # lognormal sd
          discard_bias_corr <- if(use_bias_corr == 1) -0.5 * discard_sd^2 else 0 # centers the draw so the true discards are its mean, as for catch
          sim_env$ObsDiscard[r,y,seas,f,sim] <- TrueDiscard[r,y,seas,f,sim] * exp(stats::rnorm(1, discard_bias_corr, discard_sd))

          # population-specific discards, in the same units
          if(discard_units[f] == 0) sim_env$TrueDiscard_pop[,r,y,seas,f,sim] <- apply(all_discards, 1, sum)
          if(discard_units[f] == 1) sim_env$TrueDiscard_pop[,r,y,seas,f,sim] <- apply(all_discards * discard_waa, 1, sum)
          if(discard_units[f] == 2) {
            total_catch_pop <- CAA[,r,y,seas,,,f,sim, drop = FALSE] + all_discards
            tmp_retained <- apply(CAA[,r,y,seas,,,f,sim, drop = FALSE], 1, sum) # retained, by population
            tmp_total <- apply(total_catch_pop, 1, sum) # retained plus discards, by population
            sim_env$TrueDiscard_pop[,r,y,seas,f,sim] <- 1 - tmp_retained / tmp_total
          }
          if(discard_units[f] == 3) {
            retained_weight <- CAA[,r,y,seas,,,f,sim, drop = FALSE] * WAA_fish[,r,y,seas,,,f,sim, drop = FALSE]
            discarded_weight <- all_discards * discard_waa
            tmp_retained <- apply(retained_weight, 1, sum) # retained, by population
            tmp_total <- apply(retained_weight + discarded_weight, 1, sum) # retained plus discards, by population
            sim_env$TrueDiscard_pop[,r,y,seas,f,sim] <- 1 - tmp_retained / tmp_total
          }
          discard_pop_sd <- exp(ln_sigmaD_pop[,r,y,seas,f]) # lognormal sd, one per population
          discard_pop_bias_corr <- if(use_bias_corr == 1) -0.5 * discard_pop_sd^2 else 0
          sim_env$ObsDiscard_pop[,r,y,seas,f,sim] <- sim_env$TrueDiscard_pop[,r,y,seas,f,sim] * exp(stats::rnorm(n_pop, discard_pop_bias_corr, discard_pop_sd))

          # fishery index, from the mean numbers available over the season, the ones the catch is taken from
          tmp_NAA <- array(Avail[,r,,, drop = FALSE], dim = c(n_pop, 1, 1, 1, n_ages, n_sexes, 1))
          idx_ages <- if(is.null(sim_env$fish_idx_ages)) rep(1, n_ages) else sim_env$fish_idx_ages[,f] # 1 for ages in the index total
          tmp_NAA <- tmp_NAA * array(rep(rep(idx_ages, each = n_pop), times = n_sexes), dim = dim(tmp_NAA))
          tmp_exploit_abd <- sweep(tmp_NAA, c(1,5,6), fish_sel[,r,y,seas,,,f,sim, drop = FALSE] * ret_sel[,r,y,seas,,,f,sim, drop = FALSE], "*") # exploitable numbers
          tmp_exploit_biom <- sweep(tmp_exploit_abd, c(1,5,6), WAA_fish[,r,y,seas,,,f,sim, drop = FALSE], "*") # exploitable biomass
          if(fish_idx_type[f] == 0) sim_env$TrueFishIdx[r,y,seas,f,sim] <- fish_q[r,y,f,sim] * sum(tmp_exploit_abd) # abundance index
          if(fish_idx_type[f] == 1) sim_env$TrueFishIdx[r,y,seas,f,sim] <- fish_q[r,y,f,sim] * sum(tmp_exploit_biom) # biomass index

          # observed index. an mvn fleet's cells inside its covariance take the replicate's joint draw;
          # outside it the covariance's factor decomposition, with one factor draw per replicate
          fish_idx_like <- if(exists("FishIdx_LikeType")) FishIdx_LikeType[f] else 0
          if(fish_idx_like == 2) {
            if(is.na(fish_idx_u[f,sim])) sim_env$fish_idx_u[f,sim] <- stats::rnorm(1) # the replicate's factor draw
            fish_idx_cv <- if(exists("FishIdx_CV")) FishIdx_CV[f] else NA
            fish_idx_factor <- if(is.na(fish_idx_cv)) resolve_idx_factor(fish_idx_mvn[[f]], r, y, seas)
            if(!is.na(fish_idx_cv)) { # sd from the cv, and the same correlation among all years
              sim_env$ObsFishIdx[r,y,seas,f,sim] <- draw_index_obs(true = TrueFishIdx[r,y,seas,f,sim],
                                                                   se = NA,
                                                                   like_type = 2,
                                                                   d = get_idx_cv_sd(fish_idx_mvn[[f]], r, y, seas, fish_idx_cv, TrueFishIdx[r,y,seas,f,sim]),
                                                                   lambda = sqrt(FishIdx_Corr[f]),
                                                                   u = fish_idx_u[f,sim]) # shared among years
            } else if(!is.na(fish_idx_factor$row) && !is.null(fish_idx_mvn_eps[[f]])) {
              sim_env$ObsFishIdx[r,y,seas,f,sim] <- TrueFishIdx[r,y,seas,f,sim] + fish_idx_mvn_eps[[f]][fish_idx_factor$row,sim] # inside the covariance
            } else {
              sim_env$ObsFishIdx[r,y,seas,f,sim] <- draw_index_obs(true = TrueFishIdx[r,y,seas,f,sim],
                                                                   se = NA,
                                                                   like_type = 2,
                                                                   d = fish_idx_factor$d, # factor scale
                                                                   lambda = fish_idx_factor$lambda, # factor loading
                                                                   u = fish_idx_u[f,sim]) # shared factor draw
            }
          } else {
            fish_idx_sd <- combine_idx_sd(ObsFishIdx_SE[r,y,seas,f], exp(ln_sigmaFishIdx[f]), sigmaFishIdx_form) # reported and estimated sd
            sim_env$ObsFishIdx[r,y,seas,f,sim] <- draw_index_obs(true = TrueFishIdx[r,y,seas,f,sim],
                                                                 se = fish_idx_sd,
                                                                 like_type = fish_idx_like,
                                                                 bias_correct_oe = use_bias_corr)
          }

          # population-specific index. the covariance describes the regional series only, so an mvn
          # fleet's population data source keeps lognormal error, mirroring the estimation model
          if(fish_idx_type[f] == 0) sim_env$TrueFishIdx_pop[,r,y,seas,f,sim] <- fish_q[r,y,f,sim] * apply(tmp_exploit_abd[,1,1,1,,,1, drop = FALSE], 1, sum) # abundance
          if(fish_idx_type[f] == 1) sim_env$TrueFishIdx_pop[,r,y,seas,f,sim] <- fish_q[r,y,f,sim] * apply(tmp_exploit_biom[,1,1,1,,,1, drop = FALSE], 1, sum) # biomass
          fish_idx_pop_sd <- combine_idx_sd(ObsFishIdx_pop_SE[,r,y,seas,f], exp(ln_sigmaFishIdx_pop[f]), sigmaFishIdx_pop_form)
          sim_env$ObsFishIdx_pop[,r,y,seas,f,sim] <- draw_index_obs(true = sim_env$TrueFishIdx_pop[,r,y,seas,f,sim],
                                                                    se = fish_idx_pop_sd,
                                                                    like_type = if(fish_idx_like == 1) 1 else 0, # normal stays normal, else lognormal
                                                                    bias_correct_oe = use_bias_corr)

          # fishery compositions, only where the fleet fishes. those summed over regions are drawn at the last region
          regions <- if(r == n_regions) seq_len(n_regions) else r
          if(any(Fmort[regions,y,seas,f,sim] > 0)) {

            # retained sample sizes filled by "F_pattern" follow this year's F once feedback starts, for all
            # regions and fleets at once from the years before
            if(exists("ISS_FishAgeComps_fill") && isTRUE(ISS_FishAgeComps_fill == "F_pattern") &&
               isTRUE(run_feedback) && y >= feedback_start_yr + 1) {
              sim_env$ISS_FishAgeComps[,1:y,seas,,,sim] <- predict_sim_fish_iss_fmort(ISS_FishComps = ISS_FishAgeComps,
                                                                                      Fmort = Fmort,
                                                                                      y = y,
                                                                                      seas = seas,
                                                                                      sim = sim)
            }
            if(exists("ISS_FishAgeComps_pop_fill") && isTRUE(ISS_FishAgeComps_pop_fill == "F_pattern") &&
               isTRUE(run_feedback) && y >= feedback_start_yr + 1) {
              for(p in 1:n_pop) {
                # one population, every replicate
                tmp_iss_pop <- array(ISS_FishAgeComps_pop[p,,1:y,,,,, drop = FALSE],
                               dim = c(n_regions, length(1:y), n_seas, n_sexes, n_fish_fleets, n_sims))
                sim_env$ISS_FishAgeComps_pop[p,,1:y,seas,,,sim] <- predict_sim_fish_iss_fmort(ISS_FishComps = tmp_iss_pop,
                                                                                              Fmort = Fmort,
                                                                                              y = y,
                                                                                              seas = seas,
                                                                                              sim = sim)
              } # end p loop
            }
            if(exists("ISS_FishLenComps_fill") && isTRUE(ISS_FishLenComps_fill == "F_pattern") &&
               isTRUE(run_feedback) && y >= feedback_start_yr + 1) {
              sim_env$ISS_FishLenComps[,1:y,seas,,,sim] <- predict_sim_fish_iss_fmort(ISS_FishComps = ISS_FishLenComps,
                                                                                      Fmort = Fmort,
                                                                                      y = y,
                                                                                      seas = seas,
                                                                                      sim = sim)
            }
            if(exists("ISS_FishLenComps_pop_fill") && isTRUE(ISS_FishLenComps_pop_fill == "F_pattern") &&
               isTRUE(run_feedback) && y >= feedback_start_yr + 1) {
              for(p in 1:n_pop) {
                tmp_iss_pop <- array(ISS_FishLenComps_pop[p,,1:y,,,,, drop = FALSE],
                               dim = c(n_regions, length(1:y), n_seas, n_sexes, n_fish_fleets, n_sims))
                sim_env$ISS_FishLenComps_pop[p,,1:y,seas,,,sim] <- predict_sim_fish_iss_fmort(ISS_FishComps = tmp_iss_pop,
                                                                                              Fmort = Fmort,
                                                                                              y = y,
                                                                                              seas = seas,
                                                                                              sim = sim)
              } # end p loop
            }

            # Sample fishery ages (non-population specific, retained compositions)
            sim_env$ObsFishAgeComps <- simulate_comps(r = r,
                                                      y = y,
                                                      seas = seas,
                                                      f = f,
                                                      sim = sim,
                                                      Exp = CAA,
                                                      ISS = ISS_FishAgeComps,
                                                      AgeingError = AgeingError_f,
                                                      comp_like = comp_fishage_like,
                                                      ln_theta = ln_FishAge_theta,
                                                      ln_theta_agg = ln_FishAge_theta_agg,
                                                      corr_pars = FishAge_corr_pars,
                                                      corr_pars_agg = FishAge_corr_pars_agg,
                                                      comp_type = FishAgeComps_Type,
                                                      n_sexes = n_sexes,
                                                      n_regions = n_regions,
                                                      n_cat = n_ages,
                                                      Obs = ObsFishAgeComps,
                                                      pop_specific = FALSE,
                                                      age_or_len = 0)

            # Sample fishery ages (population specific, retained compositions)
            sim_env$ObsFishAgeComps_pop <- simulate_comps(r = r,
                                                          y = y,
                                                          seas = seas,
                                                          f = f,
                                                          sim = sim,
                                                          Exp = CAA,
                                                          ISS_pop = ISS_FishAgeComps_pop,
                                                          AgeingError = AgeingError_f,
                                                          pop_comp_like = comp_fishage_pop_like,
                                                          ln_pop_theta = ln_FishAge_pop_theta,
                                                          ln_pop_theta_agg = ln_FishAge_pop_theta_agg,
                                                          pop_corr_pars = FishAge_pop_corr_pars,
                                                          pop_corr_pars_agg = FishAge_pop_corr_pars_agg,
                                                          pop_comp_type = FishAgeComps_pop_Type,
                                                          n_sexes = n_sexes,
                                                          n_regions = n_regions,
                                                          n_pop = n_pop,
                                                          n_cat = n_ages,
                                                          Obs = ObsFishAgeComps_pop,
                                                          pop_specific = TRUE,
                                                          age_or_len = 0)

            # Sample fishery lengths (retained compositions)
            if(has_fish_lengths) {
              sim_env$ObsFishLenComps <- simulate_comps(r = r,
                                                        y = y,
                                                        seas = seas,
                                                        f = f,
                                                        sim = sim,
                                                        Exp = CAL,
                                                        ISS = ISS_FishLenComps,
                                                        AgeingError = sim_env$LenBinMap, # length bin map, NULL on the model bins
                                                        comp_like = comp_fishlen_like,
                                                        ln_theta = ln_FishLen_theta,
                                                        ln_theta_agg = ln_FishLen_theta_agg,
                                                        corr_pars = FishLen_corr_pars,
                                                        corr_pars_agg = FishLen_corr_pars_agg,
                                                        comp_type = FishLenComps_Type,
                                                        n_sexes = n_sexes,
                                                        n_regions = n_regions,
                                                        n_cat = n_lens,
                                                        Obs = ObsFishLenComps,
                                                        pop_specific = FALSE,
                                                        age_or_len = 1)

              # Sample fishery lengths (population specific)
              sim_env$ObsFishLenComps_pop <- simulate_comps(r = r,
                                                            y = y,
                                                            seas = seas,
                                                            f = f,
                                                            sim = sim,
                                                            Exp = CAL,
                                                            ISS_pop = ISS_FishLenComps_pop,
                                                            AgeingError = sim_env$LenBinMap, # length bin map, NULL on the model bins
                                                            pop_comp_like = comp_fishlen_pop_like,
                                                            ln_pop_theta = ln_FishLen_pop_theta,
                                                            ln_pop_theta_agg = ln_FishLen_pop_theta_agg,
                                                            pop_corr_pars = FishLen_pop_corr_pars,
                                                            pop_corr_pars_agg = FishLen_pop_corr_pars_agg,
                                                            pop_comp_type = FishLenComps_pop_Type,
                                                            n_sexes = n_sexes,
                                                            n_regions = n_regions,
                                                            n_pop = n_pop,
                                                            n_cat = n_lens,
                                                            Obs = ObsFishLenComps_pop,
                                                            pop_specific = TRUE,
                                                            age_or_len = 1)

              # sample fishery conditional age-at-length from this season's retained catch at length and age,
              # built with the catch at length above
              if(fish_caal_on) {
                sim_env$ObsFish_caal <- simulate_caal(
                  r = r,
                  y = y,
                  f = f,
                  seas = seas,
                  sim = sim,
                  Joint = array(fish_caal_joint[,,,,,f], dim = dim(fish_caal_joint)[1:5]), # [pop, region, len, age, sex]
                  ISS = ISS_Fish_caal,
                  AgeingError = AgeingError_f,
                  comp_like = comp_fish_caal_like,
                  ln_theta = ln_Fish_caal_theta,
                  ln_theta_agg = ln_Fish_caal_theta_agg,
                  comp_type = Fish_caal_Type,
                  n_sexes = n_sexes,
                  n_regions = n_regions,
                  n_lens = n_lens,
                  Obs = ObsFish_caal,
                  CAAL_LenBinMap = sim_env$CAAL_LenBinMap # model length bins each row covers
                )
              } # end fishery caal

            } # end if size-age key

            # discard compositions, only where anything is discarded
            if(!all(DAA[,regions,y,seas,,,f,sim] == 0)) {

              # discard sample sizes filled by "F_pattern", as for the retained ones above
              if(exists("ISS_FishAgeComps_discard_fill") && isTRUE(ISS_FishAgeComps_discard_fill == "F_pattern") &&
                 isTRUE(run_feedback) && y >= feedback_start_yr + 1) {
                sim_env$ISS_FishAgeComps_discard[,1:y,seas,,,sim] <- predict_sim_fish_iss_fmort(ISS_FishComps = ISS_FishAgeComps_discard,
                                                                                                Fmort = Fmort,
                                                                                                y = y,
                                                                                                seas = seas,
                                                                                                sim = sim)
              }
              if(exists("ISS_FishAgeComps_discard_pop_fill") && isTRUE(ISS_FishAgeComps_discard_pop_fill == "F_pattern") &&
                 isTRUE(run_feedback) && y >= feedback_start_yr + 1) {
                for(p in 1:n_pop) {
                  tmp_iss_pop <- array(ISS_FishAgeComps_discard_pop[p,,1:y,,,,, drop = FALSE],
                                 dim = c(n_regions, length(1:y), n_seas, n_sexes, n_fish_fleets, n_sims))
                  sim_env$ISS_FishAgeComps_discard_pop[p,,1:y,seas,,,sim] <- predict_sim_fish_iss_fmort(ISS_FishComps = tmp_iss_pop,
                                                                                                        Fmort = Fmort,
                                                                                                        y = y,
                                                                                                        seas = seas,
                                                                                                        sim = sim)
                } # end p loop
              }
              if(exists("ISS_FishLenComps_discard_fill") && isTRUE(ISS_FishLenComps_discard_fill == "F_pattern") &&
                 isTRUE(run_feedback) && y >= feedback_start_yr + 1) {
                sim_env$ISS_FishLenComps_discard[,1:y,seas,,,sim] <- predict_sim_fish_iss_fmort(ISS_FishComps = ISS_FishLenComps_discard,
                                                                                                Fmort = Fmort,
                                                                                                y = y,
                                                                                                seas = seas,
                                                                                                sim = sim)
              }
              if(exists("ISS_FishLenComps_discard_pop_fill") && isTRUE(ISS_FishLenComps_discard_pop_fill == "F_pattern") &&
                 isTRUE(run_feedback) && y >= feedback_start_yr + 1) {
                for(p in 1:n_pop) {
                  tmp_iss_pop <- array(ISS_FishLenComps_discard_pop[p,,1:y,,,,, drop = FALSE],
                                 dim = c(n_regions, length(1:y), n_seas, n_sexes, n_fish_fleets, n_sims))
                  sim_env$ISS_FishLenComps_discard_pop[p,,1:y,seas,,,sim] <- predict_sim_fish_iss_fmort(ISS_FishComps = tmp_iss_pop,
                                                                                                        Fmort = Fmort,
                                                                                                        y = y,
                                                                                                        seas = seas,
                                                                                                        sim = sim)
                } # end p loop
              }

              # Sample fishery ages (non-population specific, discard compositions)
              sim_env$ObsFishAgeComps_discard <- simulate_comps(r = r,
                                                                y = y,
                                                                seas = seas,
                                                                f = f,
                                                                sim = sim,
                                                                Exp = DAA,
                                                                ISS = ISS_FishAgeComps_discard,
                                                                AgeingError = AgeingError_f,
                                                                comp_like = comp_fishage_discard_like,
                                                                ln_theta = ln_FishAge_discard_theta,
                                                                ln_theta_agg = ln_FishAge_discard_theta_agg,
                                                                corr_pars = FishAge_discard_corr_pars,
                                                                corr_pars_agg = FishAge_discard_corr_pars_agg,
                                                                comp_type = FishAgeComps_discard_Type,
                                                                n_sexes = n_sexes,
                                                                n_regions = n_regions,
                                                                n_cat = n_ages,
                                                                Obs = ObsFishAgeComps_discard,
                                                                pop_specific = FALSE,
                                                                age_or_len = 0)

              # Sample fishery ages (population specific, discard compositions)
              sim_env$ObsFishAgeComps_discard_pop <- simulate_comps(r = r,
                                                                    y = y,
                                                                    seas = seas,
                                                                    f = f,
                                                                    sim = sim,
                                                                    Exp = DAA,
                                                                    ISS_pop = ISS_FishAgeComps_discard_pop,
                                                                    AgeingError = AgeingError_f,
                                                                    pop_comp_like = comp_fishage_discard_pop_like,
                                                                    ln_pop_theta = ln_FishAge_discard_pop_theta,
                                                                    ln_pop_theta_agg = ln_FishAge_discard_pop_theta_agg,
                                                                    pop_corr_pars = FishAge_discard_pop_corr_pars,
                                                                    pop_corr_pars_agg = FishAge_discard_pop_corr_pars_agg,
                                                                    pop_comp_type = FishAgeComps_discard_pop_Type,
                                                                    n_sexes = n_sexes,
                                                                    n_regions = n_regions,
                                                                    n_pop = n_pop,
                                                                    n_cat = n_ages,
                                                                    Obs = ObsFishAgeComps_discard_pop,
                                                                    pop_specific = TRUE,
                                                                    age_or_len = 0)

              # discard length compositions, with a size-age key
              if(has_fish_lengths) {
                # Sample fishery lengths (non-population specific, discard compositions)
                sim_env$ObsFishLenComps_discard <- simulate_comps(r = r,
                                                                  y = y,
                                                                  seas = seas,
                                                                  f = f,
                                                                  sim = sim,
                                                                  Exp = DAL,
                                                                  ISS = ISS_FishLenComps_discard,
                                                                  AgeingError = sim_env$LenBinMap, # length bin map, NULL on the model bins
                                                                  comp_like = comp_fishlen_discard_like,
                                                                  ln_theta = ln_FishLen_discard_theta,
                                                                  ln_theta_agg = ln_FishLen_discard_theta_agg,
                                                                  corr_pars = FishLen_discard_corr_pars,
                                                                  corr_pars_agg = FishLen_discard_corr_pars_agg,
                                                                  comp_type = FishLenComps_discard_Type,
                                                                  n_sexes = n_sexes,
                                                                  n_regions = n_regions,
                                                                  n_cat = n_lens,
                                                                  Obs = ObsFishLenComps_discard,
                                                                  pop_specific = FALSE,
                                                                  age_or_len = 1)

                # Sample fishery lengths (population specific, discard compositions)
                sim_env$ObsFishLenComps_discard_pop <- simulate_comps(r = r,
                                                                      y = y,
                                                                      seas = seas,
                                                                      f = f,
                                                                      sim = sim,
                                                                      Exp = DAL,
                                                                      ISS_pop = ISS_FishLenComps_discard_pop,
                                                                      AgeingError = sim_env$LenBinMap, # length bin map, NULL on the model bins
                                                                      pop_comp_like = comp_fishlen_discard_pop_like,
                                                                      ln_pop_theta = ln_FishLen_discard_pop_theta,
                                                                      ln_pop_theta_agg = ln_FishLen_discard_pop_theta_agg,
                                                                      pop_corr_pars = FishLen_discard_pop_corr_pars,
                                                                      pop_corr_pars_agg = FishLen_discard_pop_corr_pars_agg,
                                                                      pop_comp_type = FishLenComps_discard_pop_Type,
                                                                      n_sexes = n_sexes,
                                                                      n_regions = n_regions,
                                                                      n_pop = n_pop,
                                                                      n_cat = n_lens,
                                                                      Obs = ObsFishLenComps_discard_pop,
                                                                      pop_specific = TRUE,
                                                                      age_or_len = 1)

              } # end if size-age key

            } # end if any discards
          } # end if Fmort > 0

        } # end f loop
      } # end r loop
    } # end seas loop

    # fleets reporting once a year keep the year's total in the season the fit holds it in, with the
    # observation error applied to that total rather than to each season
    if(n_seas > 1) {

      catch_agg <- collapse_seas_obs(true_arr = TrueCatch,
                                     obs_arr = ObsCatch,
                                     se_arr = exp(ln_sigmaC),
                                     seas_agg = Catch_seas_Type,
                                     like_type = rep(0, n_fish_fleets),
                                     y = y,
                                     sim = sim,
                                     n_seas = n_seas,
                                     n_regions = n_regions,
                                     n_fleets = n_fish_fleets,
                                     bias_correct_oe = use_bias_corr,
                                     slot = seas_agg_season(sim_env, "Catch", y, n_fish_fleets))
      sim_env$TrueCatch <- catch_agg$true
      sim_env$ObsCatch <- catch_agg$obs

      catch_pop_agg <- collapse_seas_obs(true_arr = sim_env$TrueCatch_pop,
                                         obs_arr = sim_env$ObsCatch_pop,
                                         se_arr = exp(ln_sigmaC_pop),
                                         seas_agg = Catch_pop_seas_Type,
                                         like_type = rep(0, n_fish_fleets),
                                         y = y,
                                         sim = sim,
                                         n_seas = n_seas,
                                         n_regions = n_regions,
                                         n_fleets = n_fish_fleets,
                                         pop = TRUE,
                                         bias_correct_oe = use_bias_corr,
                                         slot = seas_agg_season(sim_env, "Catch_pop", y, n_fish_fleets))
      sim_env$TrueCatch_pop <- catch_pop_agg$true
      sim_env$ObsCatch_pop <- catch_pop_agg$obs

      # discards summed over the year before any fraction is taken
      collapse_seas_discards(sim_env, y, sim, bias_correct_oe = use_bias_corr)

      # a year's fishery index weighs each season by its fishing mortality, as the estimation model does
      fish_idx_seas_wt <- array(1, dim = c(n_regions, n_seas, n_fish_fleets))
      for(r in 1:n_regions) {
        for(f in 1:n_fish_fleets) {
          fish_idx_seas_wt[r,,f] <- get_fish_idx_seas_wt(Fmort[r,y,,f,sim])
        } # end f loop
      } # end r loop

      fish_idx_agg <- collapse_seas_obs(true_arr = sim_env$TrueFishIdx,
                                        obs_arr = sim_env$ObsFishIdx,
                                        se_arr = build_idx_sd(ObsFishIdx_SE, ln_sigmaFishIdx, sigmaFishIdx_form),
                                        seas_agg = FishIdx_seas_Type,
                                        like_type = FishIdx_LikeType,
                                        y = y,
                                        sim = sim,
                                        n_seas = n_seas,
                                        n_regions = n_regions,
                                        n_fleets = n_fish_fleets,
                                        bias_correct_oe = use_bias_corr,
                                        slot = seas_agg_season(sim_env, "FishIdx", y, n_fish_fleets),
                                        seas_wt = fish_idx_seas_wt)
      sim_env$TrueFishIdx <- fish_idx_agg$true
      sim_env$ObsFishIdx <- fish_idx_agg$obs

      fish_idx_pop_agg <- collapse_seas_obs(true_arr = sim_env$TrueFishIdx_pop,
                                            obs_arr = sim_env$ObsFishIdx_pop,
                                            se_arr = build_idx_sd(ObsFishIdx_pop_SE, ln_sigmaFishIdx_pop, sigmaFishIdx_pop_form),
                                            seas_agg = FishIdx_pop_seas_Type,
                                            like_type = FishIdx_LikeType,
                                            y = y,
                                            sim = sim,
                                            n_seas = n_seas,
                                            n_regions = n_regions,
                                            n_fleets = n_fish_fleets,
                                            pop = TRUE,
                                            bias_correct_oe = use_bias_corr,
                                            slot = seas_agg_season(sim_env, "FishIdx_pop", y, n_fish_fleets),
                                            seas_wt = fish_idx_seas_wt)
      sim_env$TrueFishIdx_pop <- fish_idx_pop_agg$true
      sim_env$ObsFishIdx_pop <- fish_idx_pop_agg$obs

      # compositions are redrawn from the year's numbers rather than from one season's
      redraw_year_total_comps(sim_env, "fish", y, sim)

    } # end if more than one season
  }) # end with sim_env

} # end function


#' Season a fleet's year total is drawn into
#'
#' A year total is kept in the season its use indicators name in the fit, which
#' \code{\link{simulation_self_test}} and \code{\link{condition_closed_loop_simulations}}
#' pass to the operating model as \code{seas_agg_slot}. Without it, the total goes in
#' season 1.
#'
#' @param sim_env Simulation environment.
#' @param data_name Data source, such as \code{"Catch"} or \code{"FishAgeComps_pop"}.
#' @param y Year index.
#' @param n_fleets Number of fleets for the data source.
#'
#' @return Season for each fleet \code{[n_fleets]}.
#'
#' @keywords internal
seas_agg_season <- function(sim_env, data_name, y, n_fleets) {

  seas_slot <- sim_env$seas_agg_slot[[data_name]] # year by fleet
  if(is.null(seas_slot)) return(rep(1, n_fleets)) # season 1 without one

  return(seas_slot[y,])

} # end function

#' Collapse a year's seasonal observations into one annual observation
#'
#' A data source set to \code{"aggSeas"} is reported once a year, so the true values are
#' summed over seasons and the observation error is applied once to the total. The total
#' is written into the season in \code{slot}, and the other seasons are set to zero.
#'
#' @param true_arr True values \code{[n_regions x n_yrs x n_seas x n_fleets x n_sims]}, or
#'   with a leading \code{n_pop} dimension.
#' @param obs_arr Observed values, dimensioned as \code{true_arr}.
#' @param se_arr Observation error sd, dimensioned as \code{true_arr} without replicates,
#'   read in the season the total is drawn into.
#' @param seas_agg Whether each fleet's observation is a year total \code{[n_fleets]}.
#' @param like_type Index likelihood for each fleet \code{[n_fleets]}, passed to
#'   \code{\link{draw_index_obs}}.
#' @param y,sim Year and replicate indices.
#' @param n_seas,n_regions,n_fleets Model dimensions.
#' @param pop Whether the arrays have a leading \code{n_pop} dimension
#'   (default = \code{FALSE}).
#' @param bias_correct_oe Whether lognormal draws are at their mean (default = \code{0}).
#' @param slot Season each fleet's total is drawn into, from
#'   \code{\link{seas_agg_season}} (default = season 1 for all).
#' @param seas_wt Weights each season is multiplied by before summing \code{[n_regions x
#'   n_seas x n_fleets]} (default = \code{NULL}, unweighted). A fishery index uses
#'   \code{\link{get_fish_idx_seas_wt}}, as in the estimation model.
#'
#' @return List with the updated \code{true} and \code{obs} arrays.
#'
#' @keywords internal
collapse_seas_obs <- function(true_arr, obs_arr, se_arr, seas_agg, like_type,
                              y, sim, n_seas, n_regions, n_fleets, pop = FALSE, bias_correct_oe = 0,
                              slot = rep(1, n_fleets), seas_wt = NULL) {

  if(!any(seas_agg == 1) || n_seas == 1) return(list(true = true_arr, obs = obs_arr))
  if(is.null(seas_wt)) seas_wt <- array(1, dim = c(n_regions, n_seas, n_fleets))

  for(f in which(seas_agg == 1)) {

    store_seas <- slot[f] # the season the fit holds this fleet's year total in

    for(r in 1:n_regions) {

      if(pop) {

        # one total per population, each season at its weight
        seas_vals <- sweep(matrix(true_arr[,r,y,,f,sim], ncol = n_seas), 2, seas_wt[r,,f], "*")
        year_total <- rowSums(seas_vals)

        # clear the seasons, then input the year's true total
        true_arr[,r,y,,f,sim] <- 0
        true_arr[,r,y,store_seas,f,sim] <- year_total

        # observation error on the total
        obs_arr[,r,y,,f,sim] <- 0
        obs_arr[,r,y,store_seas,f,sim] <- draw_index_obs(true = year_total,
                                                         se = se_arr[,r,y,store_seas,f],
                                                         like_type = like_type[f],
                                                         bias_correct_oe = bias_correct_oe)

      } else {

        # each season at its weight
        year_total <- sum(true_arr[r,y,,f,sim] * seas_wt[r,,f])

        # clear the seasons, then input the year's true total
        true_arr[r,y,,f,sim] <- 0
        true_arr[r,y,store_seas,f,sim] <- year_total

        # observation error on the total
        obs_arr[r,y,,f,sim] <- 0
        obs_arr[r,y,store_seas,f,sim] <- draw_index_obs(true = year_total,
                                                        se = se_arr[r,y,store_seas,f],
                                                        like_type = like_type[f],
                                                        bias_correct_oe = bias_correct_oe)

      } # end if population-specific

    } # end r loop
  } # end f loop

  return(list(true = true_arr, obs = obs_arr))

} # end function

#' A fleet's discards for the year in one region
#'
#' Total discards, or the discarded fraction of the total catch, summed over seasons and
#' populations before any fraction is taken, as \code{\link{get_discard_pred}} in the
#' estimation model.
#'
#' @param sim_env Simulation environment, after the year's dynamics.
#' @param r,y,f,sim Region, year, fleet and replicate indices.
#' @param pops Populations to sum, either all of them for the regional data source, one for the
#'   population-specific one.
#'
#' @return Discards in the fleet's \code{discard_units}.
#'
#' @keywords internal
year_discard_total <- function(sim_env, r, y, f, sim, pops) {

  units <- sim_env$discard_units[f] # 0 numbers, 1 weight, 2 fraction of numbers, 3 fraction of weight
  retained <- 0
  discarded <- 0

  for(seas in seq_len(sim_env$n_seas)) {

    tmp_dmr <- sim_env$dmr[r,y,seas,f,sim]
    if(tmp_dmr == 0) next # nothing discarded dies, so the season adds no discards

    landed_at_age <- sim_env$CAA[pops,r,y,seas,,,f,sim, drop = FALSE]
    discarded_at_age <- sim_env$DAA[pops,r,y,seas,,,f,sim, drop = FALSE] / tmp_dmr # dead discards raised to all discards
    if(units %in% c(1, 3)) { # weight units weigh each fish
      landed_at_age <- landed_at_age * sim_env$WAA_fish[pops,r,y,seas,,,f,sim, drop = FALSE]
      discarded_at_age <- discarded_at_age * sim_discard_waa(sim_env, pops, r, y, seas, f, sim)
    }
    retained <- retained + sum(landed_at_age)
    discarded <- discarded + sum(discarded_at_age)

  } # end seas loop

  if(units %in% c(0, 1)) return(discarded) # numbers or weight

  return(discarded / (retained + discarded)) # fraction of the total catch

} # end function

#' Collapse a year's seasonal discards into one annual observation
#'
#' The discard version of \code{\link{collapse_seas_obs}}. A fleet set to \code{"aggSeas"}
#' gets one lognormal draw a year, from \code{\link{year_discard_total}}, written into the
#' season the fit keeps it in.
#'
#' @param sim_env Simulation environment, after the year's seasonal discards are drawn.
#' @param y,sim Year and replicate indices.
#' @param bias_correct_oe Whether lognormal draws are at their mean (default = \code{0}).
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
collapse_seas_discards <- function(sim_env, y, sim, bias_correct_oe = 0) {

  n_fleets <- sim_env$n_fish_fleets
  discard_seas <- if(is.null(sim_env$Discard_seas_Type)) rep(0, n_fleets) else sim_env$Discard_seas_Type
  if(is.null(sim_env$Discard_pop_seas_Type)) {
    discard_pop_seas <- rep(0, n_fleets)
  } else {
    discard_pop_seas <- sim_env$Discard_pop_seas_Type
  }

  # regional discards, every population summed
  store_seas <- seas_agg_season(sim_env, "Discard", y, n_fleets)
  for(f in which(discard_seas == 1)) {
    for(r in seq_len(sim_env$n_regions)) {

      discard_sd <- exp(sim_env$ln_sigmaD[r,y,store_seas[f],f])
      bias_corr <- if(bias_correct_oe == 1) -0.5 * discard_sd^2 else 0 # centers the draw on the true discards
      year_total <- year_discard_total(sim_env, r, y, f, sim, pops = seq_len(sim_env$n_pop))
      sim_env$TrueDiscard[r,y,,f,sim] <- 0
      sim_env$TrueDiscard[r,y,store_seas[f],f,sim] <- year_total
      sim_env$ObsDiscard[r,y,,f,sim] <- 0
      sim_env$ObsDiscard[r,y,store_seas[f],f,sim] <- year_total * exp(stats::rnorm(1, bias_corr, discard_sd))

    } # end r loop
  } # end f loop

  # population-specific discards, one population at a time
  store_seas <- seas_agg_season(sim_env, "Discard_pop", y, n_fleets)
  for(f in which(discard_pop_seas == 1)) {
    for(r in seq_len(sim_env$n_regions)) {
      for(p in seq_len(sim_env$n_pop)) {

        discard_sd <- exp(sim_env$ln_sigmaD_pop[p,r,y,store_seas[f],f])
        bias_corr <- if(bias_correct_oe == 1) -0.5 * discard_sd^2 else 0
        year_total <- year_discard_total(sim_env, r, y, f, sim, pops = p)
        sim_env$TrueDiscard_pop[p,r,y,,f,sim] <- 0
        sim_env$TrueDiscard_pop[p,r,y,store_seas[f],f,sim] <- year_total
        sim_env$ObsDiscard_pop[p,r,y,,f,sim] <- 0
        sim_env$ObsDiscard_pop[p,r,y,store_seas[f],f,sim] <- year_total * exp(stats::rnorm(1, bias_corr, discard_sd))

      } # end p loop
    } # end r loop
  } # end f loop

  return(invisible(NULL))

} # end function

#' Redraw the compositions a fleet reports once a year
#'
#' A composition set to \code{"aggSeas"} is one draw a year from the expected numbers summed
#' over seasons, as in the estimation model. The draw goes in the season from
#' \code{\link{seas_agg_season}}, at that season's sample size, and the fleet's seasonal
#' draws are cleared.
#'
#' @param sim_env Simulation environment, after the year's seasonal draws.
#' @param platform \code{"fish"} or \code{"srv"}.
#' @param y,sim Year and replicate indices.
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
redraw_year_total_comps <- function(sim_env, platform, y, sim) {

  n_seas <- sim_env$n_seas
  if(n_seas == 1) return(invisible(NULL))
  n_regions <- sim_env$n_regions
  size_age <- if(platform == "fish") sim_env$SizeAgeTrans_fish else sim_env$SizeAgeTrans_srv
  has_lengths <- !is.null(sim_env$SizeAgeTrans) || !is.null(size_age) # length compositions are drawn only with a size-age key

  # each composition source has its observed array, expected numbers, then its sample sizes and likelihood settings
  if(platform == "fish") comp_sources <- list(
    list(obs = "ObsFishAgeComps", exp = "CAA", iss = "ISS_FishAgeComps",
         like = "comp_fishage_like", theta = "ln_FishAge_theta", corr = "FishAge_corr_pars",
         type = "FishAgeComps_Type", pop = FALSE, len = FALSE),
    list(obs = "ObsFishLenComps", exp = "CAL", iss = "ISS_FishLenComps",
         like = "comp_fishlen_like", theta = "ln_FishLen_theta", corr = "FishLen_corr_pars",
         type = "FishLenComps_Type", pop = FALSE, len = TRUE),
    list(obs = "ObsFishAgeComps_pop", exp = "CAA", iss = "ISS_FishAgeComps_pop",
         like = "comp_fishage_pop_like", theta = "ln_FishAge_pop_theta", corr = "FishAge_pop_corr_pars",
         type = "FishAgeComps_pop_Type", pop = TRUE, len = FALSE),
    list(obs = "ObsFishLenComps_pop", exp = "CAL", iss = "ISS_FishLenComps_pop",
         like = "comp_fishlen_pop_like", theta = "ln_FishLen_pop_theta", corr = "FishLen_pop_corr_pars",
         type = "FishLenComps_pop_Type", pop = TRUE, len = TRUE),
    list(obs = "ObsFishAgeComps_discard", exp = "DAA", iss = "ISS_FishAgeComps_discard",
         like = "comp_fishage_discard_like", theta = "ln_FishAge_discard_theta", corr = "FishAge_discard_corr_pars",
         type = "FishAgeComps_discard_Type", pop = FALSE, len = FALSE),
    list(obs = "ObsFishLenComps_discard", exp = "DAL", iss = "ISS_FishLenComps_discard",
         like = "comp_fishlen_discard_like", theta = "ln_FishLen_discard_theta", corr = "FishLen_discard_corr_pars",
         type = "FishLenComps_discard_Type", pop = FALSE, len = TRUE),
    list(obs = "ObsFishAgeComps_discard_pop", exp = "DAA", iss = "ISS_FishAgeComps_discard_pop",
         like = "comp_fishage_discard_pop_like", theta = "ln_FishAge_discard_pop_theta", corr = "FishAge_discard_pop_corr_pars",
         type = "FishAgeComps_discard_pop_Type", pop = TRUE, len = FALSE),
    list(obs = "ObsFishLenComps_discard_pop", exp = "DAL", iss = "ISS_FishLenComps_discard_pop",
         like = "comp_fishlen_discard_pop_like", theta = "ln_FishLen_discard_pop_theta", corr = "FishLen_discard_pop_corr_pars",
         type = "FishLenComps_discard_pop_Type", pop = TRUE, len = TRUE)
  )
  if(platform == "srv") comp_sources <- list(
    list(obs = "ObsSrvAgeComps", exp = "SrvIAA", iss = "ISS_SrvAgeComps",
         like = "comp_srvage_like", theta = "ln_SrvAge_theta", corr = "SrvAge_corr_pars",
         type = "SrvAgeComps_Type", pop = FALSE, len = FALSE),
    list(obs = "ObsSrvLenComps", exp = "SrvIAL", iss = "ISS_SrvLenComps",
         like = "comp_srvlen_like", theta = "ln_SrvLen_theta", corr = "SrvLen_corr_pars",
         type = "SrvLenComps_Type", pop = FALSE, len = TRUE),
    list(obs = "ObsSrvAgeComps_pop", exp = "SrvIAA", iss = "ISS_SrvAgeComps_pop",
         like = "comp_srvage_pop_like", theta = "ln_SrvAge_pop_theta", corr = "SrvAge_pop_corr_pars",
         type = "SrvAgeComps_pop_Type", pop = TRUE, len = FALSE),
    list(obs = "ObsSrvLenComps_pop", exp = "SrvIAL", iss = "ISS_SrvLenComps_pop",
         like = "comp_srvlen_pop_like", theta = "ln_SrvLen_pop_theta", corr = "SrvLen_pop_corr_pars",
         type = "SrvLenComps_pop_Type", pop = TRUE, len = TRUE)
  )

  for(comp_source in comp_sources) {

    data_name <- sub("^Obs", "", comp_source$obs) # the data source, as its seas_Type and seas_agg_slot name it
    seas_agg <- sim_env[[paste0(data_name, "_seas_Type")]]
    if(is.null(seas_agg) || !any(seas_agg == 1) || (comp_source$len && !has_lengths)) next
    store_seas <- seas_agg_season(sim_env, data_name, y, length(seas_agg)) # season each fleet's draw goes in
    n_cat <- if(comp_source$len) sim_env$n_lens else sim_env$n_ages # model bins
    age_or_len <- if(comp_source$len) 1 else 0
    obs <- sim_env[[comp_source$obs]]
    exp_numbers <- sim_env[[comp_source$exp]] # expected numbers at age or length, every season

    for(f in which(seas_agg == 1)) {

      # the fleet's ageing error for ages, the length bin map for lengths
      if(comp_source$len) {
        bin_map <- sim_env$LenBinMap
      } else if(platform == "fish") {
        bin_map <- array(sim_env$AgeingError_fish[,,,f,], dim = dim(sim_env$AgeingError))
      } else {
        bin_map <- array(sim_env$AgeingError_srv[,,,f,], dim = dim(sim_env$AgeingError))
      }

      # clear the season by season draws, then one draw a region from the year's numbers
      if(comp_source$pop) obs[,,y,,,,f,sim] <- 0 else obs[,y,,,,f,sim] <- 0
      for(r in seq_len(n_regions)) {

        # nothing caught or discarded in the year leaves nothing to sample, as the seasonal draws skip it
        pooled_regions <- sim_env[[comp_source$type]][y,f] == 0 # one composition over every region
        sum_regions <- if(pooled_regions) 1:n_regions else r
        year_numbers <- sum(exp_numbers[,sum_regions,y,,,,f,sim])
        if(year_numbers == 0) next

        if(comp_source$pop) {
          obs <- simulate_comps(r = r,
                                y = y,
                                f = f,
                                seas = store_seas[f],
                                sim = sim,
                                Exp = exp_numbers,
                                exp_seas = 1:n_seas, # every season summed
                                ISS_pop = sim_env[[comp_source$iss]],
                                AgeingError = bin_map,
                                pop_comp_like = sim_env[[comp_source$like]],
                                ln_pop_theta = sim_env[[comp_source$theta]],
                                ln_pop_theta_agg = sim_env[[paste0(comp_source$theta, "_agg")]],
                                pop_corr_pars = sim_env[[comp_source$corr]],
                                pop_corr_pars_agg = sim_env[[paste0(comp_source$corr, "_agg")]],
                                pop_comp_type = sim_env[[comp_source$type]],
                                n_sexes = sim_env$n_sexes,
                                n_regions = n_regions,
                                n_pop = sim_env$n_pop,
                                n_cat = n_cat,
                                Obs = obs,
                                pop_specific = TRUE,
                                age_or_len = age_or_len)
        } else {
          obs <- simulate_comps(r = r,
                                y = y,
                                f = f,
                                seas = store_seas[f],
                                sim = sim,
                                Exp = exp_numbers,
                                exp_seas = 1:n_seas, # every season summed
                                ISS = sim_env[[comp_source$iss]],
                                AgeingError = bin_map,
                                comp_like = sim_env[[comp_source$like]],
                                ln_theta = sim_env[[comp_source$theta]],
                                ln_theta_agg = sim_env[[paste0(comp_source$theta, "_agg")]],
                                corr_pars = sim_env[[comp_source$corr]],
                                corr_pars_agg = sim_env[[paste0(comp_source$corr, "_agg")]],
                                comp_type = sim_env[[comp_source$type]],
                                n_sexes = sim_env$n_sexes,
                                n_regions = n_regions,
                                n_cat = n_cat,
                                Obs = obs,
                                pop_specific = FALSE,
                                age_or_len = age_or_len)
        }

      } # end r loop

    } # end f loop

    sim_env[[comp_source$obs]] <- obs

  } # end comp_source loop

  return(invisible(NULL))

} # end function

#' Generate survey indices and compositions for a year
#'
#' Computes survey index at age (\code{SrvIAA}) as \eqn{N s e^{-t_{srv} Z}}, and index at
#' length (\code{SrvIAL}) when there is a size-age transition matrix. Then draws observed
#' survey indices (abundance or biomass, by \code{srv_idx_type}) under their index
#' likelihood, and age and length compositions with \code{\link{simulate_comps}}.
#'
#' @param y Year index.
#' @param sim Replicate index.
#' @param sim_env Simulation environment from \code{\link{Setup_sim_env}}, modified in place
#'   (\code{SrvIAA}, \code{SrvIAL}, \code{TrueSrvIdx}, \code{ObsSrvIdx},
#'   \code{ObsSrvAgeComps}, \code{ObsSrvLenComps} and their \code{_pop} versions).
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
#' @seealso \code{\link{simulate_comps}}, \code{\link{Setup_sim_env}}
generate_survey_comp_idx <- function(y, sim, sim_env) {

  sim_env$y   <- y
  sim_env$sim <- sim
  sim_env$sim_env <- sim_env # rename to make sure with() finds it

  with(sim_env, {
    # simulation lists that predate the observation error correction draw at the median, as before
    use_bias_corr <- if(exists("bias_correct_oe")) bias_correct_oe else 0
    has_srv_key <- exists("SizeAgeTrans_srv") && !is.null(SizeAgeTrans_srv) # a size-age key of the survey's own
    has_srv_lengths <- (exists("SizeAgeTrans") && !is.null(SizeAgeTrans)) || has_srv_key # index at length can be formed
    srv_caal_on <- exists("do_srv_caal") && isTRUE(do_srv_caal) # survey age-at-length is drawn

    for(seas in 1:n_seas) {

      # numbers at survey timing. a survey index is a snapshot inside the season, so under continuous
      # movement the fish are moved and killed part way through it
      if(move_timing == 2) {
        SrvN_sim <- array(0, dim = c(n_pop, n_regions, n_ages, n_sexes, n_srv_fleets))
        seas_steps <- move_steps
        if(is.null(seas_steps)) seas_steps <- list(seas = 1:n_seas, len = rep(1, n_seas), Mrate = Mrate) # each season one step unless it is split
        step_idx <- which(seas_steps$seas == seas) # the season's steps
        for(p in 1:n_pop) {
          for(sf in 1:n_srv_fleets) {
            for(a in 1:n_ages) {
              for(s in 1:n_sexes) {
                SrvN_sim[p,,a,s,sf] <- survey_state(NAA[p,,y,seas,a,s,sim], # numbers at the start of the season
                                                    NULL, # movement matrix, not read under continuous movement
                                                    ZAA[p,,y,seas,a,s,sim], # total mortality
                                                    seas_steps$Mrate[p,,,y,step_idx,a,s,sim], # movement rates
                                                    seasdur[seas], # season duration
                                                    t_srv[,seas,sf], # survey timing
                                                    move_timing,
                                                    expm_nsub = expm_nsub,
                                                    len = seas_steps$len[step_idx])
              } # end s loop
            } # end a loop
          } # end sf loop
        } # end p loop
      }

      # this season's index at length and age, filled region by region and read by the age-at-length draw
      if(srv_caal_on) srv_caal_joint <- array(0, dim = c(n_pop, n_regions, n_lens, n_ages, n_sexes, n_srv_fleets))

      for(r in 1:n_regions) {
        for(sf in 1:n_srv_fleets) {

          # this fleet's ageing error, built once and kept in sim_env since it costs a lot to build
          ageing_error_name <- paste0(".AgeingError_srv_cache_", sf)
          if(is.null(sim_env[[ageing_error_name]])) {
            sim_env[[ageing_error_name]] <- array(AgeingError_srv[,,,sf,], dim = dim(AgeingError))
          }
          AgeingError_sf <- sim_env[[ageing_error_name]]

          for(p in 1:n_pop) {

            # survey index at age, the selected numbers at survey timing
            if(move_timing == 2) {
              sim_env$SrvIAA[p,r,y,seas,,,sf,sim] <- SrvN_sim[p,r,,,sf] * srv_sel[p,r,y,seas,,,sf,sim]
            } else {
              survival_to_srv <- exp(-t_srv[r,seas,sf] * ZAA[p,r,y,seas,,,sim]) # survival to survey timing
              sim_env$SrvIAA[p,r,y,seas,,,sf,sim] <- NAA[p,r,y,seas,,,sim] * srv_sel[p,r,y,seas,,,sf,sim] * survival_to_srv
            }

            # survey index at length, through the size-age key
            if(has_srv_lengths) {
              for(s in 1:n_sexes) {

                # size-age key, P(len | age), for this population, region, year, season and sex
                if(has_srv_key) {
                  tmp_size_age <- SizeAgeTrans_srv[p,r,y,seas,,,s,sf,sim]
                } else {
                  tmp_size_age <- SizeAgeTrans[p,r,y,seas,,,s,sim]
                }
                size_age_key <- matrix(tmp_size_age, n_lens, n_ages) # [len, age]

                if(!isTRUE(sim_env$srv_len_comp_sel[sf] == 1)) {
                  # selectivity at age, with the index at each age spread over length by the key
                  joint_srv <- size_age_key * rep(SrvIAA[p,r,y,seas,,s,sf,sim], each = n_lens)
                } else {
                  # selectivity at length, with the fish present at each age spread over length, then selected length by length
                  if(move_timing == 2) {
                    present_at_age <- SrvN_sim[p,r,,s,sf]
                  } else {
                    present_at_age <- NAA[p,r,y,seas,,s,sim] * exp(-t_srv[r,seas,sf] * ZAA[p,r,y,seas,,s,sim])
                  }
                  present_at_age[srv_sel[p,r,y,seas,,s,sf,sim] == 0] <- 0 # ages the survey does not select
                  joint_srv <- (size_age_key * rep(present_at_age, each = n_lens)) * sim_env$srv_sel_l[r,y,,s,sf,sim] # [len, age]
                }
                sim_env$SrvIAL[p,r,y,seas,,s,sf,sim] <- rowSums(joint_srv) # survey index at length
                if(srv_caal_on) srv_caal_joint[p,r,,,s,sf] <- joint_srv # joint caal

              } # end s loop
            } # end if size-age key

          } # end p loop

          # regional survey index, over the ages the index counts
          idx_ages <- if(is.null(sim_env$srv_idx_ages)) rep(1, n_ages) else sim_env$srv_idx_ages[,sf] # 1 for ages in the index total
          idx_ages_array <- array(rep(rep(idx_ages, each = n_pop), times = n_sexes), dim = c(n_pop, 1, 1, 1, n_ages, n_sexes, 1, 1))
          srv_idx_at_age <- SrvIAA[,r,y,seas,,,sf,sim, drop = FALSE] * idx_ages_array # index numbers at age
          if(srv_idx_type[sf] == 0) sim_env$TrueSrvIdx[r,y,seas,sf,sim] <- srv_q[r,y,sf,sim] * sum(srv_idx_at_age) # abundance index
          if(srv_idx_type[sf] == 1) sim_env$TrueSrvIdx[r,y,seas,sf,sim] <- srv_q[r,y,sf,sim] * sum(srv_idx_at_age * WAA_srv[,r,y,seas,,,sf,sim, drop = FALSE]) # biomass index

          # observed index. an mvn fleet's cells inside its covariance take the replicate's joint draw;
          # outside it the covariance's factor decomposition, with one factor draw per replicate
          srv_idx_like <- if(exists("SrvIdx_LikeType")) SrvIdx_LikeType[sf] else 0
          if(srv_idx_like == 2) {
            if(is.na(srv_idx_u[sf,sim])) sim_env$srv_idx_u[sf,sim] <- stats::rnorm(1) # the replicate's factor draw
            srv_idx_cv <- if(exists("SrvIdx_CV")) SrvIdx_CV[sf] else NA
            srv_idx_factor <- if(is.na(srv_idx_cv)) resolve_idx_factor(srv_idx_mvn[[sf]], r, y, seas)
            if(!is.na(srv_idx_cv)) { # sd from the cv, and the same correlation among all years
              sim_env$ObsSrvIdx[r,y,seas,sf,sim] <- draw_index_obs(true = TrueSrvIdx[r,y,seas,sf,sim],
                                                                   se = NA,
                                                                   like_type = 2,
                                                                   d = get_idx_cv_sd(srv_idx_mvn[[sf]], r, y, seas, srv_idx_cv, TrueSrvIdx[r,y,seas,sf,sim]),
                                                                   lambda = sqrt(SrvIdx_Corr[sf]),
                                                                   u = srv_idx_u[sf,sim]) # shared among years
            } else if(!is.na(srv_idx_factor$row) && !is.null(srv_idx_mvn_eps[[sf]])) {
              sim_env$ObsSrvIdx[r,y,seas,sf,sim] <- TrueSrvIdx[r,y,seas,sf,sim] + srv_idx_mvn_eps[[sf]][srv_idx_factor$row,sim] # inside the covariance
            } else {
              sim_env$ObsSrvIdx[r,y,seas,sf,sim] <- draw_index_obs(true = TrueSrvIdx[r,y,seas,sf,sim],
                                                                   se = NA,
                                                                   like_type = 2,
                                                                   d = srv_idx_factor$d, # factor scale
                                                                   lambda = srv_idx_factor$lambda, # factor loading
                                                                   u = srv_idx_u[sf,sim]) # shared factor draw
            }
          } else {
            srv_idx_sd <- combine_idx_sd(ObsSrvIdx_SE[r,y,seas,sf], exp(ln_sigmaSrvIdx[sf]), sigmaSrvIdx_form) # reported and estimated sd
            sim_env$ObsSrvIdx[r,y,seas,sf,sim] <- draw_index_obs(true = TrueSrvIdx[r,y,seas,sf,sim],
                                                                 se = srv_idx_sd,
                                                                 like_type = srv_idx_like,
                                                                 bias_correct_oe = use_bias_corr)
          }

          # survey index at age, the aggregated and the population-specific data sources
          draw_at_age_sources(sim_env = sim_env,
                              source = "srv_idx",
                              y = y,
                              seas = seas,
                              r = r,
                              f = sf,
                              sim = sim,
                              bias_correct_oe = use_bias_corr)

          # population-specific index. the covariance describes the regional series only, so an mvn
          # fleet's population data source keeps lognormal error, mirroring the estimation model
          if(srv_idx_type[sf] == 0) sim_env$TrueSrvIdx_pop[,r,y,seas,sf,sim] <- srv_q[r,y,sf,sim] * apply(srv_idx_at_age, 1, sum) # abundance
          if(srv_idx_type[sf] == 1) sim_env$TrueSrvIdx_pop[,r,y,seas,sf,sim] <- srv_q[r,y,sf,sim] * apply(srv_idx_at_age * WAA_srv[,r,y,seas,,,sf,sim, drop = FALSE], 1, sum) # biomass
          srv_idx_pop_sd <- combine_idx_sd(ObsSrvIdx_pop_SE[,r,y,seas,sf], exp(ln_sigmaSrvIdx_pop[sf]), sigmaSrvIdx_pop_form)
          sim_env$ObsSrvIdx_pop[,r,y,seas,sf,sim] <- draw_index_obs(true = TrueSrvIdx_pop[,r,y,seas,sf,sim],
                                                                    se = srv_idx_pop_sd,
                                                                    like_type = if(srv_idx_like == 1) 1 else 0, # normal stays normal, else lognormal
                                                                    bias_correct_oe = use_bias_corr)

          # Survey Compositions
          # Sample survey ages
          sim_env$ObsSrvAgeComps <- simulate_comps(r = r,
                                                   y = y,
                                                   f = sf,
                                                   seas = seas,
                                                   sim = sim,
                                                   Exp = SrvIAA,
                                                   ISS = ISS_SrvAgeComps,
                                                   AgeingError = AgeingError_sf,
                                                   comp_like = comp_srvage_like,
                                                   ln_theta = ln_SrvAge_theta,
                                                   ln_theta_agg = ln_SrvAge_theta_agg,
                                                   corr_pars = SrvAge_corr_pars,
                                                   corr_pars_agg = SrvAge_corr_pars_agg,
                                                   comp_type = SrvAgeComps_Type,
                                                   n_sexes = n_sexes,
                                                   n_regions = n_regions,
                                                   n_cat = n_ages,
                                                   Obs = ObsSrvAgeComps,
                                                   age_or_len = 0)

          # Sample survey ages (population specific)
          sim_env$ObsSrvAgeComps_pop <- simulate_comps(r = r,
                                                       y = y,
                                                       seas = seas,
                                                       f = sf,
                                                       sim = sim,
                                                       Exp = SrvIAA,
                                                       ISS_pop = ISS_SrvAgeComps_pop,
                                                       AgeingError = AgeingError_sf,
                                                       pop_comp_like = comp_srvage_pop_like,
                                                       ln_pop_theta = ln_SrvAge_pop_theta,
                                                       ln_pop_theta_agg = ln_SrvAge_pop_theta_agg,
                                                       pop_corr_pars = SrvAge_pop_corr_pars,
                                                       pop_corr_pars_agg = SrvAge_pop_corr_pars_agg,
                                                       pop_comp_type = SrvAgeComps_pop_Type,
                                                       n_sexes = n_sexes,
                                                       n_regions = n_regions,
                                                       n_pop = n_pop,
                                                       n_cat = n_ages,
                                                       Obs = ObsSrvAgeComps_pop,
                                                       pop_specific = TRUE,
                                                       age_or_len = 0)

          # Sample survey lengths
          if(has_srv_lengths) {
            sim_env$ObsSrvLenComps <- simulate_comps(r = r,
                                                     y = y,
                                                     f = sf,
                                                     seas = seas,
                                                     sim = sim,
                                                     Exp = SrvIAL,
                                                     ISS = ISS_SrvLenComps,
                                                     AgeingError = sim_env$LenBinMap, # length bin map, NULL on the model bins
                                                     comp_like = comp_srvlen_like,
                                                     ln_theta = ln_SrvLen_theta,
                                                     ln_theta_agg = ln_SrvLen_theta_agg,
                                                     corr_pars = SrvLen_corr_pars,
                                                     corr_pars_agg = SrvLen_corr_pars_agg,
                                                     comp_type = SrvLenComps_Type,
                                                     n_sexes = n_sexes,
                                                     n_regions = n_regions,
                                                     n_cat = n_lens,
                                                     Obs = ObsSrvLenComps,
                                                     age_or_len = 1)

            # Sample survey lengths (population specific)
            sim_env$ObsSrvLenComps_pop <- simulate_comps(r = r,
                                                         y = y,
                                                         seas = seas,
                                                         f = sf,
                                                         sim = sim,
                                                         Exp = SrvIAL,
                                                         ISS_pop = ISS_SrvLenComps_pop,
                                                         AgeingError = sim_env$LenBinMap, # length bin map, NULL on the model bins
                                                         pop_comp_like = comp_srvlen_pop_like,
                                                         ln_pop_theta = ln_SrvLen_pop_theta,
                                                         ln_pop_theta_agg = ln_SrvLen_pop_theta_agg,
                                                         pop_corr_pars = SrvLen_pop_corr_pars,
                                                         pop_corr_pars_agg = SrvLen_pop_corr_pars_agg,
                                                         pop_comp_type = SrvLenComps_pop_Type,
                                                         n_sexes = n_sexes,
                                                         n_regions = n_regions,
                                                         n_pop = n_pop,
                                                         n_cat = n_lens,
                                                         Obs = ObsSrvLenComps_pop,
                                                         pop_specific = TRUE,
                                                         age_or_len = 1)

            # Sample survey conditional age-at-length from this season's index at length and age, built with
            # the index at length above
            if(srv_caal_on) {
              sim_env$ObsSrv_caal <- simulate_caal(
                r = r,
                y = y,
                f = sf,
                seas = seas,
                sim = sim,
                Joint = array(srv_caal_joint[,,,,,sf], dim = dim(srv_caal_joint)[1:5]), # [pop, region, len, age, sex]
                ISS = ISS_Srv_caal,
                AgeingError = AgeingError_sf,
                comp_like = comp_srv_caal_like,
                ln_theta = ln_Srv_caal_theta,
                ln_theta_agg = ln_Srv_caal_theta_agg,
                comp_type = Srv_caal_Type,
                n_sexes = n_sexes,
                n_regions = n_regions,
                n_lens = n_lens,
                Obs = ObsSrv_caal,
                CAAL_LenBinMap = sim_env$CAAL_LenBinMap # model length bins each row covers
              )
            } # end survey caal

          } # end if size-age key

        } # end sf loop
      } # end r loop
    } # end seas loop

    # surveys reporting once a year keep the year's total in the season the fit holds it in
    if(n_seas > 1) {

      srv_idx_agg <- collapse_seas_obs(true_arr = sim_env$TrueSrvIdx,
                                       obs_arr = sim_env$ObsSrvIdx,
                                       se_arr = build_idx_sd(ObsSrvIdx_SE, ln_sigmaSrvIdx, sigmaSrvIdx_form),
                                       seas_agg = SrvIdx_seas_Type,
                                       like_type = SrvIdx_LikeType,
                                       y = y,
                                       sim = sim,
                                       n_seas = n_seas,
                                       n_regions = n_regions,
                                       n_fleets = n_srv_fleets,
                                       bias_correct_oe = use_bias_corr,
                                       slot = seas_agg_season(sim_env, "SrvIdx", y, n_srv_fleets))
      sim_env$TrueSrvIdx <- srv_idx_agg$true
      sim_env$ObsSrvIdx <- srv_idx_agg$obs

      srv_idx_pop_agg <- collapse_seas_obs(true_arr = sim_env$TrueSrvIdx_pop,
                                           obs_arr = sim_env$ObsSrvIdx_pop,
                                           se_arr = build_idx_sd(ObsSrvIdx_pop_SE, ln_sigmaSrvIdx_pop, sigmaSrvIdx_pop_form),
                                           seas_agg = SrvIdx_pop_seas_Type,
                                           like_type = SrvIdx_LikeType,
                                           y = y,
                                           sim = sim,
                                           n_seas = n_seas,
                                           n_regions = n_regions,
                                           n_fleets = n_srv_fleets,
                                           pop = TRUE,
                                           bias_correct_oe = use_bias_corr,
                                           slot = seas_agg_season(sim_env, "SrvIdx_pop", y, n_srv_fleets))
      sim_env$TrueSrvIdx_pop <- srv_idx_pop_agg$true
      sim_env$ObsSrvIdx_pop <- srv_idx_pop_agg$obs

      # compositions are redrawn from the year's numbers rather than from one season's
      redraw_year_total_comps(sim_env, "srv", y, sim)

    } # end if more than one season

  }) # end with sim_env

} # end function

#' Release conventional tags for a year
#'
#' Spreads each cohort's \code{n_tags} (or \code{n_tags_rel_input}) across populations,
#' ages and sexes in proportion to the numbers at age in the release region
#' (\code{NAA_bef}), times the fleet's selectivity for a fishery or survey platform, rounded
#' to integers. The releases are then summed to the resolution of the recapture likelihood
#' with \code{\link{marginalize_conv_fish_tags}}.
#'
#' @param y Year index.
#' @param sim Replicate index.
#' @param sim_env Simulation environment from \code{\link{Setup_sim_env}}, modified in place
#'   (\code{conv_tagged_fish} and \code{conv_tagged_fish_attr} for each cohort released in
#'   year \code{y}).
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
release_conv_tags <- function(y, sim, sim_env) {

  sim_env$y   <- y
  sim_env$sim <- sim
  sim_env$sim_env <- sim_env # rename to make sure with() finds it

  with(sim_env, {
    for(seas in 1:n_seas) {
      for(r in 1:n_regions) {

        # tag cohorts (release events) in this region, year and season
        tag_rel <- which(conv_tag_release_indicator[,1] == r & conv_tag_release_indicator[,2] == y & conv_tag_release_indicator[,3] == seas)

        # release tags if any events
        if(length(tag_rel) != 0) {

          # tag indexing
          tr <- conv_tag_release_indicator[tag_rel,1] # tag release region
          ty <- conv_tag_release_indicator[tag_rel,2] # tag release year
          tseas <- conv_tag_release_indicator[tag_rel,3] # tag release season
          tag_platform <- conv_tag_release_platform[tag_rel, 1] # tagging platform
          tag_platform_fleet <- as.numeric(conv_tag_release_platform[tag_rel, 2]) # tagging fleet

          # survey or fishery platform, so tags go out in proportion to the numbers the platform's fleet selects
          if(tag_platform[1] %in% c('survey', 'fishery')) {
            on_survey <- tag_platform[1] == 'survey'
            NAA_slice  <- NAA_bef[, tr, ty, tseas, , , sim, drop = FALSE]
            dim(NAA_slice) <- c(n_pop, n_ages, n_sexes)
            NAA_sel <- array(0, dim = c(n_pop, n_ages, n_sexes)) # selected numbers in the release region
            for(p in 1:n_pop) {
              if(on_survey) {
                tmp_sel <- srv_sel[p, tr, ty, tseas, , , tag_platform_fleet, sim]
              } else {
                tmp_sel <- fish_sel[p, tr, ty, tseas, , , tag_platform_fleet, sim]
              }
              sel_slice <- array(tmp_sel, dim = c(n_ages, n_sexes))
              NAA_sel[p,,] <- NAA_slice[p,,] * sel_slice
            } # end p loop
            if(!exists("n_tags_rel_input")) {
              # the release region's share of the selected numbers over every region
              total_selected <- 0
              for(p in 1:n_pop) {
                NAA_denom_p <- array(NAA_bef[p, , ty, tseas, , , sim], dim = c(n_regions, n_ages, n_sexes))
                for(rr in 1:n_regions) {
                  if(on_survey) {
                    tmp_sel <- srv_sel[p, rr, ty, tseas, , , tag_platform_fleet, sim]
                  } else {
                    tmp_sel <- fish_sel[p, rr, ty, tseas, , , tag_platform_fleet, sim]
                  }
                  sel_slice_rr <- array(tmp_sel, dim = c(n_ages, n_sexes))
                  total_selected <- total_selected + sum(NAA_denom_p[rr,,] * sel_slice_rr)
                } # end rr loop
              } # end p loop
              n_tags_rel <- round(sum(NAA_sel) / total_selected * n_tags)
            } else {
              n_tags_rel <- n_tags_rel_input[tag_rel] # releases given by cohort
            }
            tmp_props <- NAA_sel / sum(NAA_sel) # share of the releases by population, age and sex
          }

          # population platform, so tags go out in proportion to the numbers in the release region
          if(tag_platform[1] == 'population') {
            if(!exists("n_tags_rel_input")) {
              n_tags_rel <- round(sum(NAA_bef[,tr,ty,tseas,,,sim]) / sum(NAA_bef[,,ty,tseas,,,sim]) * n_tags) # the region's share of the tags
            } else {
              n_tags_rel <- n_tags_rel_input[tag_rel] # releases given by cohort
            }
            tmp_props <- NAA_bef[, tr, ty, tseas, , , sim] / sum(NAA_bef[, tr, ty, tseas, , , sim]) # share by population, age and sex
          }

          # spread the region's tags across populations, ages and sexes, unless the event's releases are given by age
          if(is.null(sim_env$conv_tagged_fish_input)) {
            given_releases <- NA
          } else {
            given_releases <- sim_env$conv_tagged_fish_input[tag_rel,,,]
          }
          if(!anyNA(given_releases)) {
            tmp_tagged_fish <- array(given_releases, dim = c(n_pop, n_ages, n_sexes))
          } else {
            tmp_tagged_fish <- array(round(tmp_props * n_tags_rel), dim = c(n_pop, n_ages, n_sexes))
          }
          sim_env$conv_tagged_fish[tag_rel, , , , sim] <- tmp_tagged_fish

          # releases at the resolution the recapture likelihood reads
          sim_env$conv_tagged_fish_attr[tag_rel, , , , sim] <- marginalize_conv_fish_tags(
            vals = conv_tagged_fish[tag_rel, , , , sim],
            tag_recaptures_attr = conv_fish_tag_attr[tag_rel],
            n_pop = n_pop,
            n_ages = n_ages,
            n_sexes = n_sexes
          )

        } # end if no tag releases

      } # end r loop
    } # end seas loop
  }) # end with sim_env

} # end function

#' Generate conventional tag recaptures from fisheries for a year
#'
#' For each tag cohort and recovery season in year \code{y}, moves and kills the tagged
#' fish, computes predicted recaptures from the Baranov catch equation, and draws observed
#' recaptures with \code{\link{simulate_conv_tag_fish_recaptures}}. Each season follows
#' the same steps as \code{\link{get_tagging_observation_model}} in the estimation model,
#' including initial tag mortality, chronic shedding, partial-season releases
#' (\code{conv_tag_t_tagging}), reporting rates and the state-space numbers at age factor.
#' Note that recaptures come from the retained catch only.
#'
#' @param y Year index.
#' @param sim Replicate index.
#' @param sim_env Simulation environment from \code{\link{Setup_sim_env}}, modified in place
#'   (\code{conv_tag_fish_avail}, \code{pred_conv_tag_fish_recap},
#'   \code{obs_conv_tag_fish_recap}, \code{conv_tag_fish_surv} and
#'   \code{conv_tag_fish_reported}).
#'
#' @return \code{invisible(NULL)}. \code{sim_env} is modified in place.
#'
#' @keywords internal
generate_fishery_conv_tags_recap <- function(y, sim, sim_env) {

  sim_env$y   <- y
  sim_env$sim <- sim
  sim_env$sim_env <- sim_env # rename to make sure with() finds it

  with(sim_env,{

    # figure out which cohorts have the same tag shedding rates and group them (for efficiency)
    tag_shed_group <- get_tag_shed_group(rep(NA, n_tag_rel_events), ln_conv_tag_shed)

    # state-space numbers at age factor, which tagged fish take as the rest of the population does
    tag_NAA_scalar <- if(isTRUE(NAA_re > 0)) exp(naa_eta) else NULL

    # loop each cohort's mortality and release, every cohort's movement together, then each cohort's ageing, recaptures and draws
    for(rseas in 1:n_seas) {

      # figure out tags at liberty
      cohorts_at_liberty <- get_tag_cohorts_at_liberty(y, rseas, conv_tag_release_indicator, conv_tag_max_liberty)
      if(length(cohorts_at_liberty) == 0) next

      # mortality is the same for every cohort at liberty in this year and season, so work it out once
      tag_mort <- get_tag_mort(
        y = y,
        rseas = rseas,
        n_pop = n_pop,
        n_regions = n_regions,
        n_ages = n_ages,
        n_sexes = n_sexes,
        n_fish_fleets = n_fish_fleets,
        use_conv_fish_tagging = use_conv_fish_tagging,
        Fmort = array(Fmort[,,,,sim], dim = dim(Fmort)[1:4]),
        fish_sel = array(fish_sel[,,,,,,,sim], dim = dim(fish_sel)[1:7]),
        ret_sel = array(ret_sel[,,,,,,,sim], dim = dim(ret_sel)[1:7]),
        dmr = array(dmr[,,,,sim], dim = dim(dmr)[1:4]),
        natmort = array(natmort[,,,,,,sim], dim = dim(natmort)[1:6]),
        seasdur = seasdur
      )

      # Cohort specific containers, with what earlier years at liberty already recorded for each cohort
      tag_avail_cohort <- vector("list", n_tag_rel_events)
      tag_recap_cohort <- vector("list", n_tag_rel_events)
      cohort_seas_vals <- vector("list", n_tag_rel_events)

      # Mortality and release, cohort by cohort
      for(tc in cohorts_at_liberty) {

        # get indexing
        tr <- conv_tag_release_indicator[tc,1] # tag release region
        ty <- conv_tag_release_indicator[tc,2] # tag release year
        tseas <- conv_tag_release_indicator[tc,3] # tag release seasons
        ry <- y - ty + 1 # get tag liberty

        # this cohort's available tags and recaptures
        tag_avail_cohort[[tc]] <- array(conv_tag_fish_avail[, , tc, , , , , sim],
                                        dim = c(conv_tag_max_liberty + 1, n_seas, n_pop, n_regions, n_ages, n_sexes))
        tag_recap_cohort[[tc]] <- array(pred_conv_tag_fish_recap[, , tc, , , , , , sim],
                                        dim = c(conv_tag_max_liberty, n_seas, n_pop, n_regions, n_ages, n_sexes, n_fish_fleets))

        # fish released this season, already apportioned by release_conv_tags
        tmp_tagged_fish <- NULL
        if(ry == 1 && rseas == tseas) tmp_tagged_fish <- array(conv_tagged_fish[tc, , , , sim], dim = c(n_pop, n_ages, n_sexes))

        # start the cohort and associated movement and mortality timing discounting
        season_start <- start_tag_cohort_season(avail_tc = tag_avail_cohort[[tc]], # this cohort's tags
                                                tagged_fish = tmp_tagged_fish, # released fish, release season only
                                                mort = tag_mort, # fishing and natural mortality this season
                                                ry = ry, # years at liberty
                                                rseas = rseas, # season
                                                tr = tr, # release region
                                                tseas = tseas, # release season
                                                ln_conv_tag_shed_tc = ln_conv_tag_shed[tc], # shedding rate
                                                conv_tag_t_tagging_tc = conv_tag_t_tagging[tc], # share of the release season left
                                                ln_init_conv_tag_mort_tc = ln_init_conv_tag_mort[tc], # tag induced mortality
                                                seasdur = seasdur, # season durations
                                                move_timing = move_timing, # movement timing
                                                n_pop = n_pop,
                                                n_ages = n_ages,
                                                n_sexes = n_sexes)
        tag_avail_cohort[[tc]] <- season_start$avail_tc
        cohort_seas_vals[[tc]] <- season_start$seas_vals
      } # end tc loop

      # Movement, every cohort at liberty together
      move_seas <- array(Movement[,,,y,rseas,,,sim], dim = c(n_pop, n_regions, n_regions, n_ages, n_sexes))
      seas_steps <- move_steps
      if(is.null(seas_steps)) seas_steps <- list(seas = 1:n_seas, len = rep(1, n_seas), Mrate = Mrate) # each season one step unless it is split
      step_idx <- which(seas_steps$seas == rseas) # the season's steps
      rate_seas <- NULL # movement rates, only under continuous movement
      if(move_timing == 2) {
        rate_seas <- array(seas_steps$Mrate[,,,y,step_idx,,,sim],
                           dim = c(n_pop, n_regions, n_regions, length(step_idx), n_ages, n_sexes))
      }

      # move cohorts here
      moved <- move_tag_cohorts(tag_avail_cohort = tag_avail_cohort, # each cohort's tags
                                cohort_seas_vals = cohort_seas_vals, # each cohort's values this season
                                cohorts_at_liberty = cohorts_at_liberty, # cohorts at liberty this season
                                rseas = rseas, # season
                                move_seas = move_seas, # movement matrices this season
                                rate_seas = rate_seas, # movement rates this season (move_timing 2)
                                len_seas = seas_steps$len[step_idx], # each of the season's steps' share of it
                                tag_shed_group = tag_shed_group, # shedding groups
                                move_timing = move_timing, # movement timing
                                do_recruits_move = do_recruits_move, # whether age one moves
                                expm_nsub = expm_nsub, # matrix exponential substeps
                                n_pop = n_pop,
                                n_regions = n_regions,
                                n_ages = n_ages,
                                n_sexes = n_sexes)
      tag_avail_cohort <- moved$tag_avail_cohort

      # Survival, ageing, recaptures and the recapture draws, cohort by cohort
      reporting_y <- array(conv_tag_fish_reporting[,y,,sim], dim = c(n_regions, n_fish_fleets))
      for(tc in cohorts_at_liberty) {
        season_end <- end_tag_cohort_season(avail_tc = tag_avail_cohort[[tc]], # this cohort's tags
                                            recap_tc = tag_recap_cohort[[tc]], # this cohort's recaptures
                                            seas_vals = cohort_seas_vals[[tc]], # this cohort's values this season
                                            tag_step = moved$tag_step_cohort[[tc]], # tags at the end of the season
                                            tag_int = moved$tag_int_cohort[[tc]], # tags integrated over the season
                                            y = y, # year
                                            rseas = rseas, # season
                                            n_seas = n_seas, # number of seasons
                                            reporting_y = reporting_y, # reporting rates this year
                                            NAA_scalar = tag_NAA_scalar, # state-space numbers at age factor
                                            move_timing = move_timing, # movement timing
                                            n_pop = n_pop,
                                            n_regions = n_regions,
                                            n_ages = n_ages,
                                            n_sexes = n_sexes,
                                            n_fish_fleets = n_fish_fleets)

        # Store this cohort's tags and predicted recaptures, which the recapture
        # draw below reads
        sim_env$conv_tag_fish_avail[, , tc, , , , , sim] <- season_end$avail_tc
        sim_env$pred_conv_tag_fish_recap[, , tc, , , , , , sim] <- season_end$recap_tc
        ry <- cohort_seas_vals[[tc]]$ry # years at liberty, for the draw


        # Simulate Tag Recoveries
        sim_env$obs_conv_tag_fish_recap <- simulate_conv_tag_fish_recaptures(
          conv_fish_tag_like = conv_fish_tag_like,
          tag_recaptures_attr = conv_fish_tag_attr[tc],
          conv_tagged_fish = conv_tagged_fish,
          pred_conv_tag_fish_recap = pred_conv_tag_fish_recap,
          obs_conv_tag_fish_recap = obs_conv_tag_fish_recap,
          ln_conv_fish_tag_theta = ln_conv_fish_tag_theta,
          ry = ry,
          rseas = rseas,
          tc = tc,
          sim = sim,
          n_pop = n_pop,
          n_regions = n_regions,
          n_ages = n_ages,
          n_sexes = n_sexes,
          n_fish_fleets = n_fish_fleets,
          tag_pools = list(pop = sim_env$conv_tag_pop_pool, age = sim_env$conv_tag_age_pool, sex = sim_env$conv_tag_sex_pool),
          tag_fleets = which(rep_len(use_conv_fish_tagging, n_fish_fleets) == 1) # fleets whose recaptures are fit
        )

      } # end tc loop
    } # end rseas loop
  }) # end with sim_env

} # end function

# Sample Size Prediction ----------------------------------------------------

#' Predict fishery input sample sizes from fishing mortality
#'
#' Predicts a year's fishery input sample size from its F. For each region, sex and fleet,
#' the input sample size is interpolated between the smallest and largest positive values
#' in years \code{1:(y - 1)}, by the ratio of \eqn{F_y} to the largest past \eqn{F} (capped
#' at 1). The mean past value is used when the largest past \eqn{F} is zero, and zero when
#' there are no past values.
#'
#' @param ISS_FishComps Fishery input sample sizes \code{[n_regions x n_yrs x n_seas x
#'   n_sexes x n_fish_fleets x n_sims]}.
#' @param Fmort Fishing mortality \code{[n_regions x n_yrs x n_seas x n_fish_fleets x
#'   n_sims]}.
#' @param y Year index to predict.
#' @param seas Season index.
#' @param sim Replicate index.
#'
#' @return Input sample sizes \code{[n_regions x y x 1 x n_sexes x n_fish_fleets]}, with
#'   past values in years \code{1:(y - 1)} and the prediction in year \code{y}.
#'
#' @keywords internal
predict_sim_fish_iss_fmort <- function(ISS_FishComps,
                                       Fmort,
                                       y,
                                       seas,
                                       sim
                                       ) {

  # dimensions
  dims <- dim(ISS_FishComps)
  n_regions <- dims[1]
  n_seas <- dims[3]
  n_sexes <- dims[4]
  n_fish_fleets <- dims[5]

  # extract temp vars
  tmp_iss <- ISS_FishComps[, 1:(y - 1), seas , , , sim, drop = FALSE]
  tmp_fmort <- Fmort[, 1:(y - 1), seas ,, sim, drop = FALSE]

  # container for the one season being predicted, which the caller writes back into season seas
  iss_container <- array(0, dim = c(n_regions, length(1:y), 1, n_sexes, n_fish_fleets))
  iss_container[, 1:(y - 1), 1, , ] <- ISS_FishComps[, 1:(y - 1), seas , , , sim] # fill in values back

  for(r in 1:n_regions) {
    for(s in 1:n_sexes) {
      for(f in 1:n_fish_fleets) {

        # get ISS and Fmort
        iss_vec <- tmp_iss[r, , 1, s, f, ]
        fmort_vec <- tmp_fmort[r, , 1, f, ]

        # remove zeros/NAs
        valid_idx <- which(iss_vec > 0 & !is.na(iss_vec) & !is.na(fmort_vec))

        if(length(valid_idx) > 0) {

          iss_valid <- iss_vec[valid_idx]
          fmort_valid <- fmort_vec[valid_idx]
          # min and max ISS from conditioning period
          min_iss <- min(iss_valid)
          max_iss <- max(iss_valid)
          # max Fmort from conditioning period
          max_fmort_hist <- max(fmort_valid)
          # new Fmort
          fmort_new <- Fmort[r, y, seas, f, sim]

          # scale ISS proportionally to Fmort relative to historical max
          if(max_fmort_hist > 0 && fmort_new >= 0) {
            # linear scaling between min and max ISS
            scaling_factor <- min(fmort_new / max_fmort_hist, 1)  # cap scaling at 1
            new_iss <- min_iss + scaling_factor * (max_iss - min_iss) # linear scaling
          } else {
            # use mean ISS if conditions not met ...
            new_iss <- mean(iss_valid)
          }
          iss_container[r, y, 1, s, f] <- new_iss

        } else {
          iss_container[r, y, 1, s, f] <- 0 # no past sample sizes
        }

      } # end f loop
    } # end s loop
  } # end r loop

  return(iss_container)

} # end function
