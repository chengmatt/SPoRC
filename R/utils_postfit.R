# Shared helpers
#
# Helpers for working with a fitted object, including convergence checks, parameter estimate tables, the
# parameter list for a refit, marginal AIC, and pulling a report out of MCMC draws.

#' Run convergence checks on a fitted SPoRC model
#'
#' Checks that the joint negative log likelihood is finite, that the largest absolute gradient
#' is below \code{gradient_tol}, that the Hessian is positive definite, and that the standard
#' errors and pairwise correlations of the fixed effects are finite and below \code{se_tol}
#' and \code{corr_tol}. A message names the parameter (or parameter pair) behind each failed
#' check.
#'
#' @param sd_rep Output of \code{RTMB::sdreport} for the fitted model.
#' @param rep Report list from the fitted model, which must contain \code{$jnLL}.
#' @param gradient_tol Largest absolute gradient allowed for any fixed effect
#'   (default = \code{1e-3}).
#' @param se_tol Largest standard error allowed for any fixed effect (default = \code{100}).
#' @param corr_tol Largest absolute correlation allowed between any two fixed effects
#'   (default = \code{0.99}).
#'
#' @return \code{TRUE} if every check passes and \code{FALSE} otherwise, with a message for
#'   each failed check.
#'
#' @export post_optim_sanity_checks
#' @family Utility
post_optim_sanity_checks <- function(sd_rep,
                                     rep,
                                     gradient_tol = 1e-3,
                                     se_tol = 100,
                                     corr_tol = 0.99
                                     ) {

  passed_post_sanity_checks <- TRUE

  # check likelihoods are all finite and not NA
  if(!all(is.finite(rep$jnLL))) {
    message("Found Inf in joint log-likelihood, model is not converged!")
    passed_post_sanity_checks <- FALSE
  }

  # check maximum absolute gradients
  max_abs_grad_ndx <- which.max(abs(sd_rep$gradient.fixed))
  max_abs_grad <- abs(sd_rep$gradient.fixed)[max_abs_grad_ndx]
  if(gradient_tol < max_abs_grad) {
    message("Parameter: ", names(sd_rep$par.fixed)[max_abs_grad_ndx], " had absolute gradient = ", max_abs_grad,
            " which was greater than tolerance ", gradient_tol,". This indicates potential non-convergence according to the tolerance.\n")
    passed_post_sanity_checks <- FALSE
  }

  # check hessian
  if(!sd_rep$pdHess) {
    message("Hessian is not positive definite, model is not converged!")
    passed_post_sanity_checks <- FALSE
  }

  # check if standard errors are finite (if finite, then check other stuff)
  if(!all(is.finite(sqrt(diag(sd_rep$cov.fixed))))) {
    message("Found non finite elements in standard errors of parameters, model is not converged!")
    passed_post_sanity_checks <- FALSE
  } else {
    # check if standard errors are big
    if(max(sqrt(diag(sd_rep$cov.fixed))) > se_tol) {
      message("Parameter: ", names(diag(sd_rep$cov.fixed))[which.max(sqrt(diag(sd_rep$cov.fixed)))], " has a standard error = ",
              max(sqrt(diag(sd_rep$cov.fixed))), " which was greated than tolerance ", se_tol, ". This indicates potential non-convergence according to the tolerance. \n")
      passed_post_sanity_checks <- FALSE
    }

    # check if correlations are big
    corr_mat <- cov2cor(sd_rep$cov.fixed)
    diag(corr_mat) <- "Same" # set diagonal to "Same" to remove from max calculations

    # reshape to dataframe
    corr_df <- reshape2::melt(corr_mat) %>%
      dplyr::filter(value != 'Same') %>%
      dplyr::mutate(value = as.numeric(value))

    if(max(abs(corr_df$value)) > corr_tol) {
      message("Parameter pairs: ", corr_df$Var1[which.max(abs(corr_df$value))], " and ", corr_df$Var2[which.max(abs(corr_df$value))], " have a correlation of ", max(abs(corr_df$value)), ". This indicates potential non-convergence according to the tolerance.")
      passed_post_sanity_checks <- FALSE
    }
  }

  if(passed_post_sanity_checks) {
    message("Successfully passed post-optim-sanity checks\n")
  }

  return(passed_post_sanity_checks)

} # end function

#' Tabulate parameter estimates from a fitted SPoRC model
#'
#' Joins the parameter list, the mapping list and the \code{sdreport} into one table of
#' estimated parameters and one of parameters that were not estimated (mapped off with
#' \code{NA}).
#'
#' @param parameters Parameter list used to build the model.
#' @param mapping The mapping list used to build the model. Parameters not in
#'   \code{mapping} are treated as estimated.
#' @param sd_rep Output of \code{RTMB::sdreport} for the fitted model.
#'
#' @return A list containing:
#'   \describe{
#'     \item{\code{est_pars}}{Data frame of estimated parameters, with \code{Par}
#'       (parameter name), \code{Est_Val} (estimate, on the estimation scale), \code{SE_Val}
#'       (standard error), \code{Abs_Grad_Val} (absolute gradient, \code{NA} for random
#'       effects), \code{Init_Val} (starting value) and \code{Dim1}, \code{Dim2}, \ldots
#'       (array indices of each value).}
#'     \item{\code{non_est_pars}}{Data frame of parameters that were not estimated, with
#'       the same \code{Init_Val} and dimension columns and \code{map = "NE"}.}
#'   }
#'
#' @export get_par_est_info
#' @importFrom stringr str_replace
#' @family Utility
get_par_est_info <- function(parameters, mapping, sd_rep) {

  # get parameter names
  par_names <- reshape2::melt(parameters) %>%
    dplyr::rename_with(~stringr::str_replace(., "^Var(\\d+)$", "Dim\\1")) %>%
    dplyr::rename(Init_Val = value, Par = L1) %>%
    dplyr::group_by(Par) %>%
    # unique parameters based on dimensions of parameter list
    dplyr::mutate(Par_Num = paste(Par, dplyr::row_number(), sep = "_"))

  # get mapping names
  map_names <- reshape2::melt(mapping) %>%
    dplyr::rename(map = value, Par = L1) %>%
    dplyr::group_by(Par) %>%
    dplyr::mutate(Par_Num = paste(Par, dplyr::row_number(), sep = "_"),
                  map = as.character(map), # make character
                  map = ifelse(is.na(map), 'NE', map) # denote NAs as NE (for not estimated instead)
    )

  # join parameter names and mapping names
  par_map_names <- par_names %>%
    dplyr::left_join(map_names, by = c("Par", "Par_Num")) %>%
    dplyr::group_by(Par) %>%
    # make sure to turn NAs (they are estimated, but just were not in the mapping list)
    dplyr::mutate(map = ifelse(is.na(map), as.character(dplyr::row_number()), map))

  # Make sure mapping numbers are sequential to match up with the sdreport
  par_map_names <- par_map_names %>%
    # filter(str_detect(Par, "ln_F_mean")) %>%
    dplyr::group_by(Par) %>%
    dplyr::mutate(map = ifelse(map != 'NE', as.character(cumsum(map != 'NE')), 'NE'),
                  Par_Num_map = paste(Par, map, sep = "_")) # now, make a variable that is consistent with numbering in sdreport

  # sdreport stores the random effect variances, so take the square root
  se_random <- NULL # stays NULL without random effects
  if(!is.null(sd_rep$diag.cov.random)) se_random <- sqrt(sd_rep$diag.cov.random)

  # now, get estimater parameter names and values
  est_names <- data.frame(
    Par = c(names(sd_rep$par.fixed), names(sd_rep$par.random)),
    Est_Val = c(sd_rep$par.fixed, sd_rep$par.random),
    SE_Val = c(sqrt(diag(sd_rep$cov.fixed)), se_random),
    Abs_Grad_Val = c(abs(as.vector(sd_rep$gradient.fixed)), rep(NA, length(sd_rep$diag.cov.random)))
  ) %>%
    dplyr::group_by(Par) %>%
    dplyr::mutate(Par_Num_map = paste(Par, dplyr::row_number(), sep = '_'))

  # join to get estimated parameters, along with initial starting values
  estimated_pars <- est_names %>%
    dplyr::left_join(par_map_names, by = c("Par", "Par_Num_map")) %>%
    dplyr::select(-c(Par_Num))

  # also get non-estimated parameters
  non_estimated_pars <- par_map_names %>%
    dplyr::filter(map == 'NE')

  return(
    list(est_pars = estimated_pars,
         non_est_pars = non_estimated_pars)
  )

} # end function

#' Fill a parameter list with the optimized values
#'
#' Replaces the starting values in \code{parameters} with the estimates in \code{sd_rep},
#' following the sharing in \code{mapping}. Values mapped off with \code{NA} keep their
#' starting values.
#'
#' @param parameters Parameter list used to build the model.
#' @param mapping The mapping list used to build the model.
#' @param sd_rep Output of \code{RTMB::sdreport} for the fitted model.
#' @param random Character vector of random effect names, which are read from
#'   \code{sd_rep$par.random}.
#'
#' @return \code{parameters} with every estimated value replaced by its estimate.
#'
#' @keywords internal
get_optim_param_list <- function(parameters, mapping, sd_rep, random) {

  est_param_names <- names(c(sd_rep$par.fixed, sd_rep$par.random)) # get estimated parameter names

  for(param_name in names(parameters)) {
    map_name <- param_name
    if(map_name %in% names(mapping) && param_name %in% est_param_names) {

      # Get estimated values for this parameter
      if(param_name %in% random) {
        est_values <- sd_rep$par.random[names(sd_rep$par.random) == param_name]
      } else {
        est_values <- sd_rep$par.fixed[names(sd_rep$par.fixed) == param_name]
      }
      param_map_int <- as.integer(mapping[[map_name]])  # codes are 1=level1, 2=level2, etc.
      if(!is.vector(parameters[[param_name]])) param_map_int <- array(param_map_int, dim = dim(parameters[[param_name]]))
      non_na <- !is.na(param_map_int)
      parameters[[param_name]][non_na] <- est_values[param_map_int[non_na]]

      # No mapping - estimated by default
    } else if(param_name %in% est_param_names) {
      # Get estimated values for this parameter
      if(param_name %in% random) {
        est_values <- sd_rep$par.random[names(sd_rep$par.random) == param_name]
      } else {
        est_values <- sd_rep$par.fixed[names(sd_rep$par.fixed) == param_name]
      }
      if(!is.vector(parameters[[param_name]])) {
        parameters[[param_name]] <- array(est_values, dim = dim(parameters[[param_name]])) # not a vector
      } else {
        parameters[[param_name]] <- est_values # vector
      }
    }

  } # end param_name loop

  return(parameters)

} # end function

#' Get report quantities from MCMC posterior draws
#'
#' Drops the warmup iterations, pools the chains, and evaluates the model report at each
#' posterior draw in parallel.
#'
#' @param rtmb_obj RTMB object of the model (from \code{RTMB::MakeADFun}), with a
#'   \code{$report()} function.
#' @param mcmc_obj Posterior from \code{adnuts} or \code{SparseNUTS}, with \code{$samples}
#'   \code{[n_iter x n_chain x n_param]} and \code{$warmup} (number of warmup iterations).
#' @param what Character vector of report quantities to extract, e.g.,
#'   \code{c("SSB", "Rec")} (required).
#' @param n_cores Number of cores to use (required).
#'
#' @return A named list of data frames, one per element of \code{what}. Each is the melted
#'   report quantity for every post-warmup draw, with a \code{posterior_sample} column
#'   giving the draw (\code{1} to \code{n_iter x n_chain}).
#'
#' @export get_model_rep_from_mcmc
#' @family Model Diagnostics
#'
#' @examples
#' \dontrun{
#' model_reports <- get_model_rep_from_mcmc(
#'   rtmb_obj, mcmc_obj,
#'   what = c("SSB", "Rec"),
#'   n_cores = 4
#' )
#' }
get_model_rep_from_mcmc <- function(rtmb_obj, mcmc_obj, what, n_cores) {

  # discard warmup samples
  keep_iter <- setdiff(seq_len(dim(mcmc_obj$samples)[1]), seq_len(mcmc_obj$warmup))
  mcmc_obj$samples <- mcmc_obj$samples[keep_iter,,]

  # define dimensions
  n_iter <- dim(mcmc_obj$samples)[1]
  n_chain <- dim(mcmc_obj$samples)[2]
  n_param <- dim(mcmc_obj$samples)[3]

  # collapse chains and iterations into a single posterior draw
  samples_collapsed <- matrix(mcmc_obj$samples, nrow = n_iter * n_chain, ncol = n_param)
  colnames(samples_collapsed) <- dimnames(mcmc_obj$samples)[[3]] # rename columns
  what_list <- vector("list", length(what)) # create list to store
  names(what_list) <- what # name list

  future::plan(future::multisession, workers = n_cores)
  all_results <- progressr::with_progress({
    p <- progressr::progressor(steps = nrow(samples_collapsed)) # progress
    future.apply::future_lapply(seq_len(nrow(samples_collapsed)), function(idx) {
      tmp_rep <- rtmb_obj$report(par = samples_collapsed[idx, ])
      what_results <- vector("list", length(what)) # empty list
      names(what_results) <- what
      for(what_idx in seq_along(what)) {
        tmp_what <- reshape2::melt(tmp_rep[[what[what_idx]]]) # reshape2 in df
        tmp_what$posterior_sample <- idx # get posterior idx
        what_results[[what_idx]] <- tmp_what # in[ut]
      } # end w loop
      p()  # upd prog
      what_results
    }, future.seed = TRUE)
  })

  # combine results
  what_list <- lapply(what, function(what_idx) dplyr::bind_rows(lapply(all_results, `[[`, what_idx)))
  names(what_list) <- what # rename

  return(what_list)

} # end function

#' Compute marginal AIC
#'
#' Computes \eqn{\mathrm{AIC} = p k + 2 \ell + 2k(k+1)/(n-k-1)}, where \eqn{k} is the
#' number of estimated parameters, \eqn{\ell} is the negative log likelihood at the optimum,
#' \eqn{p} is the penalty per parameter, and \eqn{n} is the sample size. With
#' \code{n = Inf}, the last term is zero and this is the usual marginal AIC.
#'
#' @param opt Output of \code{nlminb} (with \code{$par} and \code{$objective}) or
#'   \code{optim} (with \code{$par} and \code{$value}).
#' @param p Penalty per estimated parameter (default = \code{2}).
#' @param n Sample size for the small sample correction (default = \code{Inf}, no
#'   correction).
#'
#' @return The AIC value (AICc when \code{n} is finite).
#'
#' @export marg_AIC
marg_AIC <- function(opt, p = 2, n = Inf) {
  k <- length(opt[["par"]])
  if(all(c("par","objective") %in% names(opt))) negloglike <- opt[["objective"]]
  if(all(c("par","value") %in% names(opt))) negloglike <- opt[["value"]]
  Return <- p * k + 2 * negloglike + 2 * k * (k + 1) / (n - k - 1)
  return(Return)
} # end function
