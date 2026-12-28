# Stage 3 of 3: post fit
#
# Diagnostics for a fitted dsem. dsem_estimates() lists its arrows with their estimates, as summary()
# does for a fit from James Thorson's dsem package, and dsem_total_effect() works out how a change in
# one series spreads to the others over the following years, as total_effect() does there.

#' Get a table of dsem arrow estimates
#'
#' Lists every arrow of a fitted dsem with its estimate, standard error, z value and p
#' value, similar to \code{summary} of a fit from the \code{dsem} package (Thorson et al.
#' 2024). A list of fits gives one table with the fits stacked, so the estimates can be
#' compared across models or across the peels of a retrospective.
#'
#' @param x Model fitted with a dsem (\code{\link{Setup_Mod_DSEM}} then
#'   \code{\link{fit_model}}), or a list of them, such as \code{retro_models} from
#'   \code{\link{do_retrospective}} with \code{return_models = TRUE} (required). Standard
#'   errors are given for the fits that have an \code{sd_rep}.
#'
#' @return Data frame with one row per arrow:
#'   \describe{
#'     \item{\code{model}}{Name of the fit in the list, or its position without names (only
#'       when \code{x} is a list of fits)}
#'     \item{\code{arrow}, \code{type}, \code{lag}, \code{name}}{Arrow as written, whether it
#'       is a \code{"path"}, \code{"sd"} or \code{"cov"}, its lag in years and its parameter
#'       name (\code{NA} when fixed)}
#'     \item{\code{estimate}, \code{se}}{Estimate and standard error, with an sd on the
#'       natural scale. The estimate is \code{NA} for an arrow named after a series, which
#'       changes by year}
#'     \item{\code{z_value}, \code{p_value}}{Two sided test against zero, \code{NA} for an
#'       sd}
#'   }
#'
#' @references Thorson, J. T., Andrews, A. G., Essington, T. E., and Large, S. I. 2024.
#'   Dynamic structural equation models synthesize ecosystem dynamics constrained by
#'   ecological mechanisms. Methods in Ecology and Evolution, 15: 744-755.
#'   \doi{10.1111/2041-210X.14289}
#'
#' @seealso \code{\link{dsem_total_effect}}, \code{\link{plot_dsem_dag}}
#'
#' @export dsem_estimates
#'
#' @examples
#' \dontrun{
#'   dsem_estimates(fit)
#'
#'   # how the paths change as years are removed
#'   retro <- do_retrospective(n_retro = 5, data = fit$data, parameters = fit$parameters,
#'                             mapping = fit$mapping, random = "ln_RecDevs", do_par = FALSE,
#'                             n_cores = 1, do_sdrep = TRUE, return_models = TRUE)
#'   dsem_estimates(retro$retro_models)
#' }
dsem_estimates <- function(x) {

  # a list of fits, one table each with the name of the fit in front
  if(is.null(x$env) && is.list(x) && length(x) > 0) {

    model_names <- names(x)
    if(is.null(model_names)) model_names <- as.character(seq_along(x))
    all_estimates <- NULL

    for(i in seq_along(x)) {
      tmp_estimates <- dsem_estimates(x[[i]])
      all_estimates <- rbind(all_estimates, data.frame(model = model_names[i], tmp_estimates))
    } # end i loop

    return(all_estimates)

  } # end if a list of fits

  if(is.null(x$env) || is.null(x$data$dsem_model)) stop("x should be a model fitted with a dsem (Setup_Mod_DSEM then fit_model), or a list of them.")

  # Estimates ---------------------------------------------------------------
  dsem_model <- x$data$dsem_model
  arrows <- dsem_model$arrows
  n_arrows <- nrow(arrows)
  pars <- x$env$parList(par = x$env$last.par.best) # values at the best fit
  arrow_value <- as.numeric(get_dsem_arrow_values(dsem_beta = pars$dsem_beta, ln_dsem_sd = pars$ln_dsem_sd, dsem_model = dsem_model))
  arrow_value[arrows$mod_idx > 0] <- NA # changes by year, so it has no one value

  # Standard Errors ---------------------------------------------------------
  arrow_se <- rep(NA, n_arrows)

  if(!is.null(x$sd_rep)) {

    fixed_se <- sqrt(diag(x$sd_rep$cov.fixed))
    fixed_names <- rownames(x$sd_rep$cov.fixed)
    beta_se <- fixed_se[fixed_names == "dsem_beta"] # one per level of the map
    ln_sd_se <- fixed_se[fixed_names == "ln_dsem_sd"]

    # map level of each parameter, NA where fixed
    beta_level <- if(is.null(x$env$map$dsem_beta)) seq_along(pars$dsem_beta) else as.integer(x$env$map$dsem_beta)
    ln_sd_level <- if(is.null(x$env$map$ln_dsem_sd)) seq_along(pars$ln_dsem_sd) else as.integer(x$env$map$ln_dsem_sd)

    for(i in seq_len(n_arrows)) {
      if(arrows$par[i] == 0) next # fixed, or named after a series
      if(arrows$type[i] == "sd") arrow_se[i] <- arrow_value[i] * ln_sd_se[ln_sd_level[arrows$par[i]]] # delta method off the log scale
      else arrow_se[i] <- beta_se[beta_level[arrows$par[i]]]
    } # end i loop

  } # end if sdreport

  # Output ------------------------------------------------------------------
  z_value <- arrow_value / arrow_se
  z_value[arrows$type == "sd"] <- NA # an sd is never tested against zero
  arrow_symbol <- ifelse(arrows$type == "path", "->", "<->")

  return(data.frame(arrow = paste(arrows$from, arrow_symbol, arrows$to),
                    type = arrows$type,
                    lag = arrows$lag,
                    name = arrows$name,
                    estimate = arrow_value,
                    se = arrow_se,
                    z_value = z_value,
                    p_value = 2 * stats::pnorm(-abs(z_value))))

} # end function

#' Get the total effect of each dsem series on the others
#'
#' Gives the change in every series of a fitted dsem, year by year, after one series is
#' raised by one unit. The total effect includes the indirect paths through other series
#' and the autoregressive paths, so it shows how large a response is and when it arrives.
#' This is the same calculation as \code{total_effect} in the \code{dsem} package (Thorson
#' et al. 2024), with standard errors added.
#'
#' @details With the path coefficients at lag \eqn{L} in the matrix \eqn{B_L} (rows are the
#' series an arrow points to), and \eqn{d_l} the matrix of units added at lag \eqn{l}, the
#' total effects are
#' \deqn{T_l = (I - B_0)^{-1} \left(d_l + \sum_{L \ge 1} B_L T_{l-L}\right)}
#' Standard errors use the delta method on the covariance of \code{dsem_beta}.
#'
#' Effects are on the scale of the dsem grid. A recruitment, growth or catchability series
#' is a deviation on the log scale, and a covariate with a log or logit link is on its link
#' scale. A covariate that was not standardized gives the effect of one of its own units.
#'
#' @param x Model fitted with a dsem (\code{\link{Setup_Mod_DSEM}} then
#'   \code{\link{fit_model}}) (required).
#' @param n_lags Number of years to follow the change for, where the first is the year of
#'   the change (default = \code{4}, lags 0 to 3).
#' @param type Kind of change (default = \code{"pulse"}). Options:
#'   \itemize{
#'     \item \code{"pulse"}: One unit is added in the first year only
#'     \item \code{"press"}: One unit is added in the first year and every year after. A
#'       series with an autoregressive path builds up past one unit, toward
#'       \eqn{1 / (1 - \rho)}
#'   }
#'   The long-term effect of a press is its value at a large \code{n_lags}, once it has
#'   stopped changing. A random walk never settles.
#' @param sd_rep \code{RTMB::sdreport} of the fitted model, used for the standard errors
#'   (default = \code{NULL}). Taken from \code{x$sd_rep} when the fit has one.
#'
#' @return Data frame with one row per lag and pair of series:
#'   \describe{
#'     \item{\code{lag}}{Years since the change started}
#'     \item{\code{to}, \code{from}}{Series that responds, and the series that was changed}
#'     \item{\code{total_effect}}{Change in \code{to} through every path}
#'     \item{\code{direct_effect}}{Change in \code{to} through the arrow from \code{from}
#'       alone}
#'     \item{\code{total_effect_se}}{Standard error of the total effect, \code{NA} without
#'       an \code{sdreport}}
#'   }
#'
#' @references Thorson, J. T., Andrews, A. G., Essington, T. E., and Large, S. I. 2024.
#'   Dynamic structural equation models synthesize ecosystem dynamics constrained by
#'   ecological mechanisms. Methods in Ecology and Evolution, 15: 744-755.
#'   \doi{10.1111/2041-210X.14289}
#'
#'   Thorson, J. T. dsem: Dynamic structural equation models. R package.
#'   \url{https://james-thorson-noaa.github.io/dsem/}
#'
#'   Champagnat, J., Monnahan, C. C., Sullivan, J. Y., Thorson, J. T., Shotwell, S. K.,
#'   Rogers, L., and Punt, A. E. 2026. Causal models as a scientific framework for
#'   next-generation ecosystem and climate-linked stock assessments. Fish and Fisheries,
#'   27: 942-959.
#'
#' @seealso \code{\link{Setup_Mod_DSEM}}, \code{\link{plot_dsem_dag}}
#'
#' @export dsem_total_effect
#'
#' @examples
#' \dontrun{
#'   # change in recruitment over ten years after a one year change in the covariate
#'   pulse <- dsem_total_effect(fit, n_lags = 10, type = "pulse")
#'   pulse[pulse$from == "env" & pulse$to == "rec", ]
#' }
dsem_total_effect <- function(x,
                              n_lags = 4,
                              type = "pulse",
                              sd_rep = NULL) {

  # Input Validation --------------------------------------------------------
  if(is.null(x$env) || is.null(x$data$dsem_model)) stop("x should be a model fitted with a dsem (Setup_Mod_DSEM then fit_model).")
  if(!is.numeric(n_lags) || length(n_lags) != 1 || is.na(n_lags) || n_lags < 1 || n_lags != round(n_lags)) stop("n_lags should be a whole number of 1 or more.")
  if(!is.character(type) || length(type) != 1 || !type %in% c("pulse", "press")) stop("type should be 'pulse' or 'press'.")

  # Path Values and Their Covariance ----------------------------------------
  pars <- x$env$parList(par = x$env$last.par.best) # values at the best fit
  n_beta <- length(pars$dsem_beta) # number of path and covariance coefficients
  if(is.null(sd_rep) && !is.null(x$sd_rep)) sd_rep <- x$sd_rep # the fit's own sdreport, when it has one
  beta_cov <- NULL

  if(!is.null(sd_rep)) {

    # coefficients that share a map level share a row of the covariance, and a fixed one has none
    beta_map <- x$env$map$dsem_beta
    beta_level <- if(is.null(beta_map)) seq_len(n_beta) else as.integer(beta_map)
    beta_rows <- which(rownames(sd_rep$cov.fixed) == "dsem_beta")
    est_beta <- which(!is.na(beta_level))
    beta_cov <- matrix(0, n_beta, n_beta) # zero for a fixed coefficient
    beta_cov[est_beta,est_beta] <- sd_rep$cov.fixed[beta_rows[beta_level[est_beta]],beta_rows[beta_level[est_beta]]]

  } # end if an sdreport was given

  return(get_dsem_total_effect(dsem_beta = pars$dsem_beta, # path coefficients
                               ln_dsem_sd = pars$ln_dsem_sd, # sds, which the effects do not use
                               dsem_model = x$data$dsem_model, # arrows
                               n_lags = n_lags, # years to follow
                               type = type, # pulse or press
                               beta_cov = beta_cov)) # covariance of the coefficients

} # end function

#' Work out dsem total effects from the path coefficients
#'
#' Helper function used by \code{\link{dsem_total_effect}}. Steps forward one lag at a time,
#' so the matrices stay at the number of series whatever the number of lags.
#'
#' @param dsem_beta Estimated path and covariance coefficients.
#' @param ln_dsem_sd Estimated sds, log scale.
#' @param dsem_model Output of \code{\link{read_dsem_arrows}}.
#' @param n_lags Number of years to follow the change for.
#' @param type \code{"pulse"} or \code{"press"}.
#' @param beta_cov Covariance matrix of \code{dsem_beta} (default = \code{NULL}, no standard
#'   errors).
#'
#' @return Data frame described in \code{\link{dsem_total_effect}}.
#'
#' @keywords internal
get_dsem_total_effect <- function(dsem_beta,
                                  ln_dsem_sd,
                                  dsem_model,
                                  n_lags,
                                  type,
                                  beta_cov = NULL) {

  arrows <- dsem_model$arrows
  variables <- dsem_model$variables
  n_series <- length(variables)
  n_beta <- length(dsem_beta)
  path_arrows <- which(arrows$type == "path") # sds and covariances do not move an effect along

  if(any(arrows$mod_idx[path_arrows] > 0)) stop("A path is named after a series, so its coefficient changes by year and there is no single total effect.")
  if(any(arrows$lag[path_arrows] < 0)) stop("An arrow has a negative lag, so its effect would arrive before the change.")

  # Path Coefficients by Lag ------------------------------------------------
  arrow_value <- as.numeric(get_dsem_arrow_values(dsem_beta = dsem_beta, ln_dsem_sd = ln_dsem_sd, dsem_model = dsem_model))
  max_lag <- max(0, arrows$lag[path_arrows])
  path_mat <- array(0, dim = c(n_series, n_series, max_lag + 1)) # [to, from, lag + 1]
  path_deriv <- array(0, dim = c(n_series, n_series, max_lag + 1, n_beta)) # derivative of path_mat by coefficient

  for(i in path_arrows) {
    path_mat[arrows$to_idx[i],arrows$from_idx[i],arrows$lag[i] + 1] <- arrow_value[i]
    if(arrows$par[i] > 0) path_deriv[arrows$to_idx[i],arrows$from_idx[i],arrows$lag[i] + 1,arrows$par[i]] <- 1 # fixed arrows have none
  } # end i loop

  same_yr_mat <- solve(diag(n_series) - matrix(path_mat[,,1], n_series, n_series)) # spreads a change among series within a year

  # Step Through the Lags ---------------------------------------------------
  total_effect <- array(0, dim = c(n_lags, n_series, n_series)) # [lag + 1, to, from]
  direct_effect <- array(0, dim = c(n_lags, n_series, n_series))
  total_deriv <- array(0, dim = c(n_lags, n_series, n_series, n_beta))

  for(l in seq_len(n_lags)) {

    unit_added <- if(l == 1 || type == "press") diag(n_series) else matrix(0, n_series, n_series)
    from_earlier <- matrix(0, n_series, n_series) # what arrives from earlier years

    for(k in seq_len(min(l, max_lag + 1))) {
      path_k <- matrix(path_mat[,,k], n_series, n_series) # paths at a lag of k - 1
      if(k > 1) from_earlier <- from_earlier + path_k %*% matrix(total_effect[l - k + 1,,], n_series, n_series)
      if(k == l || type == "press") direct_effect[l,,] <- direct_effect[l,,] + path_k # paths that reach a year with a unit added
    } # end k loop

    total_effect[l,,] <- same_yr_mat %*% (unit_added + from_earlier)

    # derivative of the line above by each coefficient
    if(!is.null(beta_cov)) {
      for(b in seq_len(n_beta)) {
        deriv_b <- matrix(0, n_series, n_series)
        for(k in seq_len(min(l, max_lag + 1))) {
          deriv_b <- deriv_b + matrix(path_deriv[,,k,b], n_series, n_series) %*% matrix(total_effect[l - k + 1,,], n_series, n_series)
          if(k > 1) deriv_b <- deriv_b + matrix(path_mat[,,k], n_series, n_series) %*% matrix(total_deriv[l - k + 1,,,b], n_series, n_series)
        } # end k loop
        total_deriv[l,,,b] <- same_yr_mat %*% deriv_b
      } # end b loop
    } # end if standard errors

  } # end l loop

  # Output ------------------------------------------------------------------
  effects <- expand.grid(lag = seq_len(n_lags) - 1, to = variables, from = variables, stringsAsFactors = FALSE)
  effects$total_effect <- as.vector(total_effect)
  effects$direct_effect <- as.vector(direct_effect)
  effects$total_effect_se <- NA

  if(!is.null(beta_cov)) {
    deriv_mat <- matrix(total_deriv, nrow(effects), n_beta) # one row per effect, one column per coefficient
    effects$total_effect_se <- sqrt(rowSums((deriv_mat %*% beta_cov) * deriv_mat)) # delta method
  } # end if standard errors

  return(effects)

} # end function
