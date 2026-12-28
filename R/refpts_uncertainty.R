# Stage 3 of 3: post fit
#
# Uncertainty for reference points. Get_Reference_Points takes estimated quantities in as fixed data, so its
# output has none; a reference point is a deterministic function of the fit. Albertsen and Trijoulet (2020).

#' Flatten a reference point array into a named vector
#'
#' Names each value by the prefix and its array indices (e.g., \code{b_ref_pt_1_2}).
#'
#' @param x Reference point values, as a vector or array.
#' @param prefix Name stem, e.g., \code{"f_ref_pt"}.
#'
#' @return Named numeric vector. A single value is named by the prefix alone.
#'
#' @keywords internal
flatten_refpt <- function(x, prefix) {

  x <- as.array(x)
  if(length(x) == 1) return(stats::setNames(as.numeric(x), prefix)) # one value takes the prefix alone

  # name every value by its indices
  value_idx <- arrayInd(seq_along(x), dim(x)) # indices of every value, one column per dimension
  value_names <- paste0(prefix, "_", apply(value_idx, 1, paste, collapse = "_"))

  return(stats::setNames(as.numeric(x), value_names))

} # end function

#' Joint covariance of the fitted parameters and random effects
#'
#' Returns the covariance of the fixed effects for a model without random effects, or the
#' joint precision of the fixed and random effects otherwise, since the reference points
#' use terminal year quantities that can depend on random effects. The precision is left
#' sparse and is not inverted.
#'
#' @param obj Fitted model from \code{\link{fit_model}}.
#' @param sd_rep \code{sdreport} to reuse (default = \code{NULL}, which uses
#'   \code{obj$sdrep} or computes one). Must include \code{jointPrecision} when the model
#'   has random effects.
#'
#' @return A list with \code{kind} (\code{"cov"} or \code{"prec"}), \code{mat} (the
#'   matrix) and \code{n} (its dimension).
#'
#' @keywords internal
refpt_par_cov <- function(obj, sd_rep = NULL) {

  n_fit_pars <- length(obj$env$last.par.best) # fixed effects, plus random effects if there are any

  # covariance of the fixed effects
  if(is.null(obj$random)) {

    # use the sdreport passed in, then the one stored in the fit, and compute one otherwise
    if(is.null(sd_rep)) sd_rep <- obj$sdrep
    if(is.null(sd_rep)) sd_rep <- RTMB::sdreport(obj)

    if(is.null(sd_rep$cov.fixed) || any(!is.finite(sd_rep$cov.fixed))) {
      stop("cov.fixed is missing or non-finite, so the Hessian is not positive definite. ",
           "Try sdreport(obj, hessian.fixed = obj$he(obj$env$last.par.best)).", call. = FALSE)
    }

    if(nrow(sd_rep$cov.fixed) != n_fit_pars) {
      stop("cov.fixed is ", nrow(sd_rep$cov.fixed), " x ", ncol(sd_rep$cov.fixed), " but the fit has ",
           n_fit_pars, " parameters. The sdreport does not belong to this model.", call. = FALSE)
    }

    return(list(kind = "cov", mat = sd_rep$cov.fixed, n = n_fit_pars))

  } # end fixed effects only

  # joint precision of the fixed and random effects
  if(is.null(sd_rep)) sd_rep <- RTMB::sdreport(obj, getJointPrecision = TRUE)

  if(is.null(sd_rep$jointPrecision)) {
    stop("This fit has random effects. Pass sd_rep = sdreport(obj, getJointPrecision = TRUE).",
         call. = FALSE)
  }

  if(nrow(sd_rep$jointPrecision) != n_fit_pars) {
    stop("jointPrecision is ", nrow(sd_rep$jointPrecision), " x ", ncol(sd_rep$jointPrecision),
         " but the fit has ", n_fit_pars, " parameters and states. The sdreport does not belong to this model.",
         call. = FALSE)
  }

  return(list(kind = "prec", mat = sd_rep$jointPrecision, n = n_fit_pars))

} # end function

#' Draw parameter deviations from the joint covariance
#'
#' Draws multivariate normal deviations with mean zero from the covariance or precision in
#' \code{cov_obj}.
#'
#' @param cov_obj Output of \code{\link{refpt_par_cov}}.
#' @param n_draw Number of draws.
#'
#' @return Matrix of deviations \code{[n_draw x n_par]}.
#'
#' @keywords internal
refpt_draw_devs <- function(cov_obj, n_draw) {

  # standard normal draws, one column per draw
  n_fit_pars <- cov_obj$n
  std_devs <- matrix(stats::rnorm(n_draw * n_fit_pars), nrow = n_fit_pars, ncol = n_draw)

  # sparse Cholesky of the precision, so the dense inverse is not constructed
  if(cov_obj$kind == "prec") {
    chol_prec <- Matrix::Cholesky(cov_obj$mat, super = TRUE)
    tmp_devs <- Matrix::solve(chol_prec, std_devs, system = "Lt") # give the draws their covariance
    tmp_devs <- Matrix::solve(chol_prec, tmp_devs, system = "Pt") # undo the reordering of the sparse Cholesky
    return(t(as.matrix(tmp_devs)))
  } # end if precision

  # a nearly singular covariance fails the Cholesky on rounding alone, so take the eigen square root there
  chol_cov <- tryCatch(chol(cov_obj$mat), error = function(e) {
    eigen_cov <- eigen(cov_obj$mat, symmetric = TRUE)
    return(t(eigen_cov$vectors %*% diag(sqrt(pmax(eigen_cov$values, 0))) %*% t(eigen_cov$vectors)))
  })

  return(t(std_devs) %*% chol_cov)

} # end function

#' Evaluate reference point quantities at a trial parameter vector
#'
#' Rebuilds the report at \code{par_vec}, calls \code{\link{Get_Reference_Points}}, and returns
#' the reference points (and any extra quantities) on the log scale.
#'
#' @param obj Fitted model from \code{\link{fit_model}}.
#' @param par_vec Parameter vector, ordered as \code{obj$env$last.par.best}.
#' @param refpt_args List of arguments passed to \code{\link{Get_Reference_Points}}.
#' @param extra_quantities Function of \code{(rep, refpts)} returning a named vector of
#'   extra positive quantities (default = \code{NULL}).
#' @param keep Names of the quantities to keep (default = \code{NULL}, which keeps all).
#'
#' @return Named numeric vector on the log scale.
#'
#' @keywords internal
eval_refpt_log_quantities <- function(obj,
                                      par_vec,
                                      refpt_args,
                                      extra_quantities = NULL,
                                      keep = NULL) {

  # rebuild derived quantities at these parameters, then solve the reference points
  tmp_rep <- obj$report(par_vec)
  tmp_refpts <- suppressMessages(do.call(Get_Reference_Points, c(list(data = obj$data, rep = tmp_rep), refpt_args)))

  # one named vector of every reference point
  quantities <- c(flatten_refpt(tmp_refpts$f_ref_pt, "f_ref_pt"),
                  flatten_refpt(tmp_refpts$b_ref_pt, "b_ref_pt"),
                  flatten_refpt(tmp_refpts$virgin_b_ref_pt, "virgin_b_ref_pt"),
                  flatten_refpt(tmp_refpts$pop_b_ref_pt, "pop_b_ref_pt"),
                  flatten_refpt(tmp_refpts$virgin_pop_b_ref_pt, "virgin_pop_b_ref_pt"))

  # anything else asked for, e.g. stock status
  if(!is.null(extra_quantities)) {
    tmp_extra <- extra_quantities(tmp_rep, tmp_refpts)
    if(is.null(names(tmp_extra)) || any(names(tmp_extra) == "")) {
      stop("extra_quantities must return a fully named numeric vector.", call. = FALSE)
    }
    quantities <- c(quantities, tmp_extra)
  }

  if(!is.null(keep)) quantities <- quantities[keep]

  return(log(quantities))

} # end function

#' Confidence intervals for reference points
#'
#' Computes standard errors and confidence intervals for the reference points from
#' \code{\link{Get_Reference_Points}}, which only returns point estimates. Intervals use
#' either the delta method or draws from the joint covariance of the fitted model.
#'
#' @details
#' The sensitivity of each log reference point to each parameter is taken by central
#' differences, and the delta method gives its variance from the joint covariance of the
#' fitted model. Intervals are built on the log scale and exponentiated, so they are
#' positive and asymmetric. Note that only estimated quantities contribute. Anything that
#' is fixed (e.g., maturity, natural mortality or steepness) or mapped off adds no
#' uncertainty, so an interval can look tight because what drives it was fixed.
#'
#' @param obj Fitted model from \code{\link{fit_model}}.
#' @param SPR_x Target spawning potential ratio (default = \code{NULL}). Required for the
#'   SPR methods.
#' @param t_spawn Fraction of the spawning season elapsed before spawning
#'   (default = \code{NULL}, which uses the value the model was fitted with).
#' @param sex_ratio_f Female sex ratio at recruitment \code{[n_pop x n_regions]}
#'   (default = \code{NULL}, which uses \code{0.5}).
#' @param calc_rec_st_yr First model year of the mean recruitment (default = \code{1}).
#' @param rec_age Age at recruitment, used as the number of most recent years left out of
#'   the mean recruitment (default = \code{1}).
#' @param calc_rec_yrs Model years to average recruitment over (default = \code{NULL}).
#'   Overrides \code{calc_rec_st_yr} and \code{rec_age} when supplied.
#' @param type Spatial structure, \code{"single_region"} or \code{"multi_region"}
#'   (required).
#' @param what Reference point method (required). See \code{\link{Get_Reference_Points}}.
#' @param n_avg_yrs Number of terminal years that the demographic rates are averaged over
#'   (default = \code{1}).
#' @param local_bh_msy_newton_steps Number of Newton steps used to solve equilibrium
#'   recruitment, as in \code{\link{Get_Reference_Points}} (default = \code{6}).
#' @param is_discard_fleet Indicator for fleets left out of the yield \code{[n_fish_fleets]}
#'   (default = \code{NULL}, which uses \code{0} for all fleets).
#' @param sd_rep \code{sdreport} of the fitted model to reuse (default = \code{NULL}). When
#'   the model has random effects, it must be made with \code{getJointPrecision = TRUE}.
#' @param method Method for the intervals (default = \code{"delta"}). Options:
#'   \itemize{
#'     \item \code{"delta"}: Delta method
#'     \item \code{"mvn"}: Draws parameter vectors from the joint covariance and solves the
#'       reference points for each draw
#'     \item \code{"both"}: Both of the above
#'   }
#'   \code{"mvn"} can be used to check the delta method, e.g., when a reference point is
#'   near \eqn{F_{crash}}.
#' @param rel_step Step for the central differences, as a multiple of each parameter's
#'   standard error (default = \code{1e-3}). Users should check that \code{d} does not
#'   change when this is varied.
#' @param min_step Smallest absolute step for the central differences
#'   (default = \code{1e-7}).
#' @param n_draw Number of draws under \code{method = "mvn"} or \code{"both"}
#'   (default = \code{300}).
#' @param seed Random seed for the draws (default = \code{NULL}).
#' @param level Confidence level (default = \code{0.95}).
#' @param extra_quantities Function of \code{(rep, refpts)} returning a named vector of
#'   extra positive quantities to include, such as stock status (default = \code{NULL}).
#' @param par_subset Names of the parameters to perturb (default = \code{NULL}, which
#'   perturbs all). Can be used to speed up a large model, but every parameter left out is
#'   assumed to have no effect, so a subset should be checked against
#'   \code{method = "mvn"}, which perturbs every parameter.
#'
#' @return A list containing:
#'   \describe{
#'     \item{\code{refpts}}{Data frame of delta method results, with \code{quantity},
#'       \code{est}, \code{log_se}, \code{lwr}, \code{upr} and \code{cv} (\code{NULL} under
#'       \code{method = "mvn"}).}
#'     \item{\code{mvn}}{Data frame of results from the draws, with \code{quantity},
#'       \code{est}, \code{log_sd}, \code{lwr}, \code{upr} and \code{n_draw} (\code{NULL}
#'       under \code{method = "delta"}).}
#'     \item{\code{d}}{Sensitivities of each log quantity to each parameter
#'       \code{[n_quantity x n_par]}.}
#'     \item{\code{log_cov}}{Covariance of the log quantities
#'       \code{[n_quantity x n_quantity]}, used when combining two of them.}
#'     \item{\code{draws}}{Log scale draws that solved \code{[n_draw x n_quantity]}, when
#'       requested.}
#'     \item{\code{n_par}}{Number of parameters perturbed.}
#'     \item{\code{n_zero_par}}{Number of parameters with no effect on any quantity
#'       (including any left out by \code{par_subset}).}
#'     \item{\code{step}}{Absolute step used for each parameter.}
#'   }
#'
#' @references
#' Albertsen, C.M. and Trijoulet, V. (2020). Model-based estimates of reference
#' points in an age-based state-space stock assessment model. Fisheries Research
#' 230, 105618.
#'
#' @export Get_Reference_Point_Uncertainty
#' @family Reference Points and Projections
#'
#' @examples
#' \dontrun{
#' data("dusky_rtmb_model")
#'
#' rp <- Get_Reference_Point_Uncertainty(obj = dusky_rtmb_model, SPR_x = 0.4,
#'                                       type = "single_region", what = "SPR")
#' rp$refpts
#'
#' # have stock status through, so the correlation with the reference point is kept
#' status <- function(rep, refpts) {
#'   ssb <- rep$SSB[1, 1, dim(rep$SSB)[3]]
#'   c(SSB_terminal = ssb, status = ssb / as.numeric(refpts$b_ref_pt))
#' }
#'
#' rp <- Get_Reference_Point_Uncertainty(obj = dusky_rtmb_model, SPR_x = 0.4,
#'                                       type = "single_region", what = "SPR",
#'                                       method = "both", extra_quantities = status)
#' }
Get_Reference_Point_Uncertainty <- function(obj,
                                            SPR_x = NULL,
                                            t_spawn = NULL,
                                            sex_ratio_f = NULL,
                                            calc_rec_st_yr = 1,
                                            rec_age = 1,
                                            calc_rec_yrs = NULL,
                                            type,
                                            what,
                                            n_avg_yrs = 1,
                                            local_bh_msy_newton_steps = 6,
                                            is_discard_fleet = NULL,
                                            sd_rep = NULL,
                                            method = "delta",
                                            rel_step = 1e-3,
                                            min_step = 1e-7,
                                            n_draw = 300,
                                            seed = NULL,
                                            level = 0.95,
                                            extra_quantities = NULL,
                                            par_subset = NULL) {

  method <- match.arg(method, c("delta", "mvn", "both"))

  if(is.null(obj$data) || is.null(obj$report) || is.null(obj$env$last.par.best)) {
    stop("obj must be a fitted model object from fit_model, not a report list.", call. = FALSE)
  }

  # defaults that need the dimensions
  data <- obj$data
  if(is.null(sex_ratio_f)) sex_ratio_f <- array(0.5, dim = c(data$n_pop, data$n_regions))
  if(is.null(is_discard_fleet)) is_discard_fleet <- array(0, dim = data$n_fish_fleets)

  # arguments passed to Get_Reference_Points at every evaluation
  refpt_args <- list(
    SPR_x = SPR_x,
    t_spawn = t_spawn,
    sex_ratio_f = sex_ratio_f,
    calc_rec_st_yr = calc_rec_st_yr,
    rec_age = rec_age,
    calc_rec_yrs = calc_rec_yrs,
    type = type,
    what = what,
    n_avg_yrs = n_avg_yrs,
    local_bh_msy_newton_steps = local_bh_msy_newton_steps,
    is_discard_fleet = is_discard_fleet
  )

  # estimates and their joint covariance (or precision)
  par_est <- obj$env$last.par.best
  n_fit_pars <- length(par_est)
  cov_obj <- refpt_par_cov(obj, sd_rep)

  # steps scale with each parameter's own standard error, so every parameter is
  # probed over the range its uncertainty spans
  if(cov_obj$kind == "cov") {
    par_var <- diag(cov_obj$mat)
  } else {
    par_var <- Matrix::diag(Matrix::solve(cov_obj$mat))
  }
  par_se <- sqrt(pmax(par_var, 0))
  step <- pmax(rel_step * par_se, min_step)

  # base case w/ no perturbation
  base_all <- eval_refpt_log_quantities(obj = obj,
                                        par_vec = par_est,
                                        refpt_args = refpt_args,
                                        extra_quantities = extra_quantities)
  keep <- names(base_all)[is.finite(base_all)] # quantities that solve in the base case

  if(length(keep) == 0) {
    stop("No reference point quantity was finite and positive at the estimates.", call. = FALSE)
  }

  base_log <- base_all[keep]

  # parameters to perturb, all of them unless a subset is asked for
  par_idx <- seq_len(n_fit_pars)
  if(!is.null(par_subset)) {
    par_idx <- which(names(par_est) %in% par_subset)
    if(length(par_idx) == 0) stop("par_subset matched none of the fitted parameter names.", call. = FALSE)
  }

  # central differences of the solved reference point. The criterion curvature is
  # never formed, since the measured movement already has it divided out.
  jacobian <- matrix(0, nrow = length(keep), ncol = n_fit_pars, dimnames = list(keep, names(par_est)))

  for(k in seq_along(par_idx)) {

    j <- par_idx[k] # position in the parameter vector

    # add step
    par_up <- par_est
    par_up[j] <- par_up[j] + step[j]

    # subtract step
    par_down <- par_est
    par_down[j] <- par_down[j] - step[j]

    # what reference points give after perturbation
    log_up <- eval_refpt_log_quantities(obj = obj,
                                        par_vec = par_up,
                                        refpt_args = refpt_args,
                                        extra_quantities = extra_quantities,
                                        keep = keep)
    log_down <- eval_refpt_log_quantities(obj = obj,
                                          par_vec = par_down,
                                          refpt_args = refpt_args,
                                          extra_quantities = extra_quantities,
                                          keep = keep)

    if(any(!is.finite(log_up)) || any(!is.finite(log_down))) {
      stop("Reference point solve failed while perturbing ", names(par_est)[j], ". Try a smaller rel_step.", call. = FALSE)
    }

    # get sensitivity to perturbation (the jacobian)
    jacobian[,j] <- (log_up - log_down) / (2 * step[j])

  } # end k loop

  # get covariance of reference point (weighted variance sum basically)
  if(cov_obj$kind == "cov") {
    log_cov <- jacobian %*% cov_obj$mat %*% t(jacobian) # if covariance
  } else {
    log_cov <- as.matrix(jacobian %*% Matrix::solve(cov_obj$mat, t(jacobian))) # if precision
  }
  dimnames(log_cov) <- list(keep, keep)
  log_se <- sqrt(pmax(diag(log_cov), 0))

  # parameters that move none of the quantities
  no_effect <- apply(jacobian, 2, function(par_effect) all(par_effect == 0))

  # output list
  out <- list(
    refpts = NULL,
    mvn = NULL,
    d = jacobian,
    log_cov = log_cov,
    draws = NULL,
    n_par = length(par_idx),
    n_zero_par = sum(no_effect),
    step = step
  )

  # delta method, built on the log scale and exponentiated
  if(method %in% c("delta", "both")) {
    z_crit <- stats::qnorm(1 - (1 - level) / 2) # normal quantile for the interval
    out$refpts <- data.frame(quantity = keep,
                             est = as.numeric(exp(base_log)),
                             log_se = as.numeric(log_se),
                             lwr = as.numeric(exp(base_log - z_crit * log_se)),
                             upr = as.numeric(exp(base_log + z_crit * log_se)),
                             cv = as.numeric(sqrt(exp(log_se^2) - 1)),
                             row.names = NULL)
  } # end delta method

  # draws from the joint covariance, solving the reference points for each
  if(method %in% c("mvn", "both")) {

    if(!is.null(seed)) set.seed(seed)
    par_devs <- refpt_draw_devs(cov_obj, n_draw)

    # container, a draw that fails to solve stays NA
    draws <- matrix(NA, nrow = n_draw, ncol = length(keep), dimnames = list(NULL, keep))
    for(b in seq_len(n_draw)) {
      draws[b,] <- tryCatch(eval_refpt_log_quantities(obj = obj,
                                                      par_vec = par_est + par_devs[b,],
                                                      refpt_args = refpt_args,
                                                      extra_quantities = extra_quantities,
                                                      keep = keep),
                            error = function(e) rep(NA, length(keep)))
    } # end b loop

    # a draw far enough into the tail can fail to solve, so keep only the usable ones
    solved <- stats::complete.cases(draws)
    draws <- draws[solved,,drop = FALSE]
    out$draws <- draws

    # summarize the draws
    alpha_tail <- (1 - level) / 2 # probability in each tail
    out$mvn <- data.frame(
      quantity = keep,
      est = as.numeric(exp(base_log)),
      log_sd = apply(draws, 2, stats::sd),
      lwr = as.numeric(exp(apply(draws, 2, stats::quantile, probs = alpha_tail))),
      upr = as.numeric(exp(apply(draws, 2, stats::quantile, probs = 1 - alpha_tail))),
      n_draw = nrow(draws),
      row.names = NULL
    )

  } # end mvn draws

  return(out)

} # end function
