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
  if(length(x) == 1) return(stats::setNames(as.numeric(x), prefix))
  idx <- expand.grid(lapply(dim(x), seq_len)) # index grid, one column per dimension
  stats::setNames(as.numeric(x), paste0(prefix, "_", apply(idx, 1, paste, collapse = "_")))
}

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

  m <- length(obj$env$last.par.best)

  if(is.null(obj$random)) {

    sr <- if(!is.null(sd_rep)) sd_rep else if(!is.null(obj$sdrep)) obj$sdrep else RTMB::sdreport(obj)

    if(is.null(sr$cov.fixed) || any(!is.finite(sr$cov.fixed)))
      stop("cov.fixed is missing or non-finite, so the Hessian is not positive definite. ",
           "Try sdreport(obj, hessian.fixed = obj$he(obj$env$last.par.best)).", call. = FALSE)

    if(nrow(sr$cov.fixed) != m)
      stop("cov.fixed is ", nrow(sr$cov.fixed), " x ", ncol(sr$cov.fixed), " but the fit has ",
           m, " parameters. The sdreport does not belong to this model.", call. = FALSE)

    return(list(kind = "cov", mat = sr$cov.fixed, n = m))

  } # end fixed effects only

  sr <- if(!is.null(sd_rep)) sd_rep else RTMB::sdreport(obj, getJointPrecision = TRUE)

  if(is.null(sr$jointPrecision))
    stop("This fit has random effects. Pass sd_rep = sdreport(obj, getJointPrecision = TRUE).",
         call. = FALSE)

  if(nrow(sr$jointPrecision) != m)
    stop("jointPrecision is ", nrow(sr$jointPrecision), " x ", ncol(sr$jointPrecision),
         " but the fit has ", m, " parameters and states. The sdreport does not belong to this model.",
         call. = FALSE)

  list(kind = "prec", mat = sr$jointPrecision, n = m)

}

#' Delta method covariance of derived quantities
#'
#' Computes \eqn{d \Sigma d'}. When \code{cov_obj} holds a precision matrix, it is solved
#' with rather than inverted.
#'
#' @param cov_obj Output of \code{\link{refpt_par_cov}}.
#' @param d Sensitivities of each quantity to each parameter \code{[n_quantity x n_par]}.
#'
#' @return Covariance matrix \code{[n_quantity x n_quantity]}.
#'
#' @keywords internal
refpt_quad_form <- function(cov_obj, d) {
  if(cov_obj$kind == "cov") return(d %*% cov_obj$mat %*% t(d)) # if covariance
  as.matrix(d %*% Matrix::solve(cov_obj$mat, t(d))) # if precision
}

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

  m <- cov_obj$n
  z <- matrix(stats::rnorm(n_draw * m), nrow = m, ncol = n_draw)

  # sparse Cholesky of the precision, so the dense inverse is not constructed
  if(cov_obj$kind == "prec") {
    ch <- Matrix::Cholesky(cov_obj$mat, super = TRUE)
    z <- Matrix::solve(ch, z, system = "Lt")
    return(t(as.matrix(Matrix::solve(ch, z, system = "Pt"))))
  }

  # a nearly singular covariance fails the Cholesky on rounding alone
  R <- tryCatch(chol(cov_obj$mat), error = function(e) {
    ev <- eigen(cov_obj$mat, symmetric = TRUE)
    t(ev$vectors %*% diag(sqrt(pmax(ev$values, 0))) %*% t(ev$vectors))
  })

  t(z) %*% R

}

#' Evaluate reference point quantities at a trial parameter vector
#'
#' Rebuilds the report at \code{p}, calls \code{\link{Get_Reference_Points}}, and returns
#' the reference points (and any extra quantities) on the log scale.
#'
#' @param obj Fitted model from \code{\link{fit_model}}.
#' @param p Parameter vector, ordered as \code{obj$env$last.par.best}.
#' @param refpt_args List of arguments passed to \code{\link{Get_Reference_Points}}.
#' @param extra_quantities Function of \code{(rep, refpts)} returning a named vector of
#'   extra positive quantities (default = \code{NULL}).
#' @param keep Names of the quantities to keep (default = \code{NULL}, which keeps all).
#'
#' @return Named numeric vector on the log scale.
#'
#' @keywords internal
eval_refpt_log_quantities <- function(obj, p, refpt_args, extra_quantities = NULL, keep = NULL) {

  rep_p <- obj$report(p) # rebuild derived quantities at p
  rp <- suppressMessages(do.call(Get_Reference_Points, c(list(data = obj$data, rep = rep_p), refpt_args)))

  out <- c(flatten_refpt(rp$f_ref_pt, "f_ref_pt"),
           flatten_refpt(rp$b_ref_pt, "b_ref_pt"),
           flatten_refpt(rp$virgin_b_ref_pt, "virgin_b_ref_pt"),
           flatten_refpt(rp$pop_b_ref_pt, "pop_b_ref_pt"),
           flatten_refpt(rp$virgin_pop_b_ref_pt, "virgin_pop_b_ref_pt"))

  if(!is.null(extra_quantities)) {
    ex <- extra_quantities(rep_p, rp)
    if(is.null(names(ex)) || any(names(ex) == ""))
      stop("extra_quantities must return a fully named numeric vector.", call. = FALSE)
    out <- c(out, ex)
  }

  if(!is.null(keep)) out <- out[keep]

  log(out)

}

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
#' @param local_bh_msy_newton_steps Number of Newton steps under \code{what = "local_MSY"}
#'   (default = \code{6}).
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

  if(is.null(obj$data) || is.null(obj$report) || is.null(obj$env$last.par.best))
    stop("obj must be a fitted model object from fit_model, not a report list.", call. = FALSE)

  data <- obj$data
  if(is.null(sex_ratio_f)) sex_ratio_f <- array(0.5, dim = c(data$n_pop, data$n_regions))
  if(is.null(is_discard_fleet)) is_discard_fleet <- array(0, dim = data$n_fish_fleets)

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

  p <- obj$env$last.par.best
  m <- length(p)
  cov_obj <- refpt_par_cov(obj, sd_rep)

  # steps scale with each parameter's own standard error, so every parameter is
  # probed over the range its uncertainty spans
  se_p <- if(cov_obj$kind == "cov") sqrt(pmax(diag(cov_obj$mat), 0)) else sqrt(pmax(Matrix::diag(Matrix::solve(cov_obj$mat)), 0))
  step <- pmax(rel_step * se_p, min_step)

  # base case w/ no perturbation
  base_raw <- eval_refpt_log_quantities(obj, p, refpt_args, extra_quantities)
  keep <- names(base_raw)[is.finite(base_raw)] # get values in the base case

  if(length(keep) == 0)
    stop("No reference point quantity was finite and positive at the estimates.", call. = FALSE)

  base <- base_raw[keep]

  idx <- seq_len(m)
  if(!is.null(par_subset)) {
    idx <- which(names(p) %in% par_subset)
    if(length(idx) == 0) stop("par_subset matched none of the fitted parameter names.", call. = FALSE)
  }

  # central differences of the solved reference point. The criterion curvature is
  # never formed, since the measured movement already has it divided out.
  d <- matrix(0, nrow = length(keep), ncol = m, dimnames = list(keep, names(p)))

  for(k in seq_along(idx)) {

    j <- idx[k]

    # subtract step
    pp <- p
    pp[j] <- pp[j] + step[j]

    # add step
    pm <- p
    pm[j] <- pm[j] - step[j]

    # what reference points give after perturbation
    up <- eval_refpt_log_quantities(obj, pp, refpt_args, extra_quantities, keep)
    dn <- eval_refpt_log_quantities(obj, pm, refpt_args, extra_quantities, keep)

    if(any(!is.finite(up)) || any(!is.finite(dn)))
      stop("Reference point solve failed while perturbing ", names(p)[j], ". Try a smaller rel_step.", call. = FALSE)

    # get sensitivity to perturbaiton (the jacobian)
    d[, j] <- (up - dn) / (2 * step[j])

  } # end k loop

  log_cov <- refpt_quad_form(cov_obj, d) # get covariance of reference point (weighted variance sum basically)
  dimnames(log_cov) <- list(keep, keep)
  log_se <- sqrt(pmax(diag(log_cov), 0))
  z <- stats::qnorm(1 - (1 - level) / 2) # get cis

  out <- list(
    refpts = NULL,
    mvn = NULL,
    d = d,
    log_cov = log_cov,
    draws = NULL,
    n_par = length(idx),
    n_zero_par = sum(apply(d, 2, function(col) all(col == 0))),
    step = step
  )

  if(method %in% c("delta", "both")) {
    out$refpts <- data.frame(quantity = keep,
                             est = as.numeric(exp(base)),
                             log_se = as.numeric(log_se),
                             lwr = as.numeric(exp(base - z * log_se)),
                             upr = as.numeric(exp(base + z * log_se)),
                             cv = as.numeric(sqrt(exp(log_se^2) - 1)),
                             row.names = NULL)
  }

  if(method %in% c("mvn", "both")) {

    if(!is.null(seed)) set.seed(seed)
    devs <- refpt_draw_devs(cov_obj, n_draw)

    draws <- matrix(NA, nrow = n_draw, ncol = length(keep), dimnames = list(NULL, keep))
    for(b in seq_len(n_draw)) {
      draws[b, ] <- tryCatch(eval_refpt_log_quantities(obj, p + devs[b, ], refpt_args, extra_quantities, keep),
                             error = function(e) rep(NA, length(keep)))
    } # end b loop

    # a draw far enough into the tail can fail to solve, so keep only the usable ones
    ok <- stats::complete.cases(draws)
    draws <- draws[ok, , drop = FALSE]
    out$draws <- draws
    out$mvn <- data.frame(
      quantity = keep,
      est = as.numeric(exp(base)),
      log_sd = apply(draws, 2, stats::sd),
      lwr = as.numeric(exp(apply(draws, 2, stats::quantile, probs = (1 - level) / 2))),
      upr = as.numeric(exp(apply(draws, 2, stats::quantile, probs = 1 - (1 - level) / 2))),
      n_draw = nrow(draws),
      row.names = NULL
    )

  } # end mvn draws

  out

}
