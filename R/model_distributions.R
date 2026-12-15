# Stage 2 of 3: objective function
#
# Densities RTMB needs that base R does not differentiate cleanly: symmetric beta, Dirichlet,
# Dirichlet multinomial, logistic normal, and the counts used for tag recaptures.

# Prior Densities -----------------------------------------------------------

#' Symmetric beta log density
#'
#' Returns a symmetric beta log density on \code{[p_lb, p_ub]}, centered on the midpoint.
#' Used as a prior on tag reporting rates to keep them away from the bounds.
#'
#' @param p_val Parameter value, inside \code{(p_lb, p_ub)}.
#' @param p_ub Upper bound.
#' @param p_lb Lower bound.
#' @param p_prsd Concentration of the prior. Larger values give a stronger penalty toward
#'   the midpoint, while smaller values give a more diffuse prior.
#' @param log Whether to return the log density (default = \code{TRUE}).
#'
#' @return The log density (or the density when \code{log = FALSE}).
#'
#' @keywords internal
dbeta_symmetric <- function(p_val, p_ub, p_lb, p_prsd, log = TRUE) {
  # Calculate mu term
  mu <- p_prsd * log((p_ub + p_lb) / 2 - p_lb) - p_prsd * log(0.5)
  # Calculate the prior likelihood components
  term1 <- mu
  term2 <- p_prsd * log(p_val - p_lb + 1e-4)
  term3 <- p_prsd * log(1 - (p_val - p_lb - 1e-4) / (p_ub - p_lb))
  # Combine terms to get final prior likelihood
  nLL <- term1 + term2 + term3
  if(log == TRUE) return(nLL) else return(exp(nLL))
}


#' Dirichlet log density
#'
#' Returns \eqn{\log \Gamma(\sum \alpha) - \sum \log \Gamma(\alpha_k) + \sum (\alpha_k - 1)
#' \log x_k}. Used as a prior on movement rates and on the regional and seasonal
#' apportionment of recruitment.
#'
#' @param x Proportions summing to one, all strictly positive.
#' @param alpha Concentration parameters, the same length as \code{x}.
#' @param log Whether to return the log density (default = \code{TRUE}).
#'
#' @return The log density (or the density when \code{log = FALSE}).
#'
#' @keywords internal
ddirichlet <- function(x, alpha, log = TRUE) {
  logres = lgamma(sum(alpha)) - sum(lgamma(alpha)) + sum((alpha - 1) * log(x))
  if(log == TRUE) return(logres) else return(exp(logres))
} # end function

# Composition Densities -----------------------------------------------------

#' Dirichlet-multinomial log likelihood
#'
#' Dirichlet-multinomial following the parameterization of Thorson et al. (2017), with
#' concentration \eqn{\alpha_k = \theta N \hat{p}_k} and \eqn{\theta = \exp(\ln\theta)}. The
#' effective sample size is \eqn{(1 + \theta N) / (1 + \theta)}, which approaches \eqn{N} as
#' \eqn{\theta} gets large. Non-integer counts are allowed.
#'
#' @param obs Observed proportions, length \eqn{K}.
#' @param pred Predicted proportions, length \eqn{K}, summing to one.
#' @param Ntotal Input sample size \eqn{N}.
#' @param ln_theta Overdispersion parameter, log scale.
#' @param give_log Whether to return the log likelihood (default = \code{TRUE}).
#'
#' @return The log likelihood (or the likelihood when \code{give_log = FALSE}).
#'
#' @keywords internal
ddirmult = function(obs, pred, Ntotal, ln_theta, give_log = TRUE) {
  # Set up function variables
  n_c = length(obs) # number of categories
  p_exp = pred # expected values container
  p_obs = obs # observed values container
  dirichlet_Parm = exp(ln_theta) * Ntotal # Dirichlet alpha parameters

  # set up pdf
  logres = lgamma(Ntotal + 1)
  for(c in 1:n_c) logres = logres - lgamma(Ntotal * p_obs[c] + 1) # integration constant
  logres = logres + lgamma(dirichlet_Parm) - lgamma(Ntotal + dirichlet_Parm) # 2nd term in formula

  for(c in 1:n_c) {
    logres = logres + lgamma(Ntotal * p_obs[c] + dirichlet_Parm * p_exp[c])
    logres = logres - lgamma(dirichlet_Parm * p_exp[c])
  } # end c

  if(give_log == TRUE) return(logres)
  else return(exp(logres))
} # end function

#' Logistic normal log likelihood
#'
#' Applies the additive log ratio transformation to the observed and predicted compositions,
#' with the last bin as the reference, and evaluates a multivariate normal density on the
#' \eqn{K - 1} log ratios.
#'
#' @param obs Observed composition, length \eqn{K}.
#' @param pred Predicted composition, length \eqn{K}. Need not sum to one, since the log
#'   ratios cancel any common scaling.
#' @param Sigma Covariance matrix of the log ratios \code{[(K - 1) x (K - 1)]}.
#' @param give_log Whether to return the log likelihood (default = \code{TRUE}).
#' @param jacobian Whether to subtract \eqn{\sum \log x_k}, which gives a density on the
#'   composition rather than on the log ratios (default = \code{FALSE}).
#'
#' @return The log likelihood (or the likelihood when \code{give_log = FALSE}).
#'
#' @import RTMB
#'
#' @keywords internal
dlogistnormal = function(obs, pred, Sigma, give_log = TRUE, jacobian = FALSE) {
  # do logistic transformation on observed values
  tmp_Obs = log(obs[-length(obs)])
  tmp_Obs = tmp_Obs - log(obs[length(obs)])
  # do logistic transformation on expected values
  mu = log(pred[-length(pred)]) # remove last bin since it's known
  mu = mu - log(pred[length(pred)]) # calculate log ratio
  res = RTMB::dmvnorm(x = as.vector(tmp_Obs), mu = as.vector(mu), Sigma = Sigma, log = give_log)
  # the log ratio maps the simplex onto one fewer dimension, so a density on the
  # composition itself needs that change of variables taken off
  if(jacobian) res = res - sum(log(obs))
  return(res)
}

#' Logistic normal negative log likelihood with zeros dropped
#'
#' Drops the empty bins, renormalizes the observed proportions over the remaining bins, and
#' evaluates the logistic normal on the composition (Jacobian of the log ratio included). The
#' variance is \eqn{\sigma^2 / ISS}, so years with a larger input sample size are fit more
#' tightly. A cell with fewer than two positive bins contributes nothing.
#'
#' @param obs Observed proportions in one cell, zeros included.
#' @param pred Predicted proportions (or numbers on any common scale), matching \code{obs}.
#' @param ln_sigma Standard deviation before scaling by the input sample size, log scale.
#' @param ISS Input sample size of the cell.
#' @param corr_type Correlation across bins (default = \code{0}). Options:
#'   \itemize{
#'     \item \code{0}: Independent bins
#'     \item \code{1}: AR(1) across bins
#'     \item \code{2}: Correlation given by \code{corr_mat} (used for the bin by sex
#'       structure)
#'   }
#' @param trans_rho AR(1) correlation, logit scale, so the correlation is between 0 and 1
#'   (default = \code{0}).
#' @param lag_bins Bin number of each element of \code{obs}, so the AR(1) is spaced by bin
#'   when a composition is fit over a subset of bins (default = \code{NULL}, spaced by
#'   position). Only used when \code{corr_type = 1}.
#' @param corr_mat Correlation matrix over all bins of \code{obs}, which is subset here to
#'   the positive bins (default = \code{NULL}). Required when \code{corr_type = 2}.
#'
#' @return Negative log likelihood of the cell (scalar).
#'
#' @import RTMB
#'
#' @keywords internal
get_logistnormal_miss0_nLL = function(obs, pred, ln_sigma, ISS, corr_type = 0, trans_rho = 0,
                                      lag_bins = NULL, corr_mat = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # bins with nothing in them are dropped, and the observed renormalized over the rest (the change of variables reads
  # it); the expected needs no renormalizing, since its log ratios cancel the sum
  pos = which(as.numeric(obs) > 1e-15)
  n_pos = length(pos)
  if(n_pos < 2) return(0) # one positive bin leaves no log ratio to take

  obs_pos = obs[pos] / sum(obs[pos])
  pred_pos = pred[pos]

  # the sample size enters as a variance scaling, so the parameter is a per fish standard deviation
  var_pos = exp(2 * ln_sigma) / ISS
  n_tr = n_pos - 1

  # a supplied structure is cut to the bins that were seen, then to the transformed length
  if(corr_type == 2) {
    keep = pos[seq_len(n_tr)]
    Sigma = matrix(corr_mat[keep, keep], n_tr, n_tr) * var_pos
    return(-1 * dlogistnormal(obs = obs_pos, pred = pred_pos, Sigma = Sigma, give_log = TRUE, jacobian = TRUE))
  } # end supplied correlation

  # log ratio residuals against the last positive bin, observed minus expected
  resid = (log(obs_pos[1:n_tr]) - log(obs_pos[n_pos])) - (log(pred_pos[1:n_tr]) - log(pred_pos[n_pos]))

  if(corr_type == 0) logres = sum(dnorm(resid, 0, sqrt(var_pos), log = TRUE)) # independent bins, a normal each

  # ar1 across bins without the dense covariance: each residual given the one before is normal, with mean r times it
  # and variance var * (1 - r^2), r = rho^(lag gap). the lags come from which(), so they always increase
  if(corr_type == 1) {
    lags = if(is.null(lag_bins)) pos else lag_bins[pos] # spacing in bins, not in position
    rho = RTMB::plogis(trans_rho)
    logres = dnorm(resid[1], 0, sqrt(var_pos), log = TRUE)
    if(n_tr > 1) {
      for(k in 2:n_tr) {
        r_k = rho^(lags[k] - lags[k - 1]) # correlation across the gap to the previous bin
        logres = logres + dnorm(resid[k], r_k * resid[k - 1], sqrt(var_pos * (1 - r_k^2)), log = TRUE)
      } # end k loop
    }
  } # end ar1 across bins

  -1 * (logres - sum(log(obs_pos))) # the change of variables, as dlogistnormal takes it

} # end get_logistnormal_miss0_nLL

# At-Age Densities ----------------------------------------------------------

#' Negative log likelihood of an at-age observation
#'
#' Normal likelihood used by all at-age data sources (retained and discard catch at age, and
#' the survey index at age, aggregated or by population). Ages within a cell can be
#' independent, AR(1) across ages, or follow an unstructured correlation. For a correlated
#' cell, the whole density is returned in the first age present and the other ages are zero.
#'
#' @param obs_t Observations for the ages present in one cell, on the scale the fleet's
#'   likelihood is fit.
#' @param pred_t Predictions, matching \code{obs_t}.
#' @param sigma Standard deviations, matching \code{obs_t}.
#' @param corr_type Correlation across ages (default = \code{0}). Options:
#'   \itemize{
#'     \item \code{0}: \code{"iid"}, independent ages
#'     \item \code{1}: \code{"1dar1"}, AR(1) across ages
#'     \item \code{2}: \code{"us"}, unstructured correlation
#'   }
#' @param rho AR(1) correlation, natural scale (default = \code{0}). Only used when
#'   \code{corr_type = 1}.
#' @param ages Ages present, used to space the AR(1) when ages are not consecutive
#'   (default = \code{NULL}, spaced by position).
#' @param corr_mat Correlation matrix, already subset to the ages present
#'   (default = \code{NULL}). Only used when \code{corr_type = 2}.
#'
#' @return Negative log likelihood of each age, the same length as \code{obs_t}.
#'
#' @keywords internal
get_at_age_nLL = function(
  obs_t,
  pred_t,
  sigma,
  corr_type = 0,
  rho = 0,
  ages = NULL,
  corr_mat = NULL
) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  n = length(obs_t)
  nLL = rep(0, n)

  # a single observation has no correlation to describe
  if(corr_type == 0 || n == 1) {
    nLL = -1 * RTMB::dnorm(obs_t, pred_t, sigma, TRUE)
    return(nLL)
  }

  resid = obs_t - pred_t

  # ar1 by age
  if(corr_type == 1) {
    if(is.null(ages)) ages = seq_len(n)
    if(all(diff(ages) == 1)) { # consecutive ages are the recursion itself
      nLL[1] = -1 * RTMB::dautoreg(resid, mu = 0, phi = rho, log = TRUE, scale = sigma)
      return(nLL)
    }
    corr_mat = matrix(0, n, n) # gapped ages need the distance stated explicitly
    for(i in 1:n) {
      for(j in 1:n) corr_mat[i,j] = rho^abs(ages[i] - ages[j])
    } # end j loop, end i loop
  }

  # standardizing keeps the standard deviations out of the correlation matrix, so one matrix can be
  # built per fleet and reused
  z = resid / sigma
  nLL[1] = -1 * (RTMB::dmvnorm(z, 0, corr_mat, log = TRUE) - sum(log(sigma)))

  return(nLL)
}

#' Negative log likelihood of at-age observations correlated over age and year
#'
#' Evaluates a separable AR(1) across ages and AR(1) across years (the covariance is the
#' Kronecker product of the two) on a complete block of standardized residuals.
#'
#' @param resid Residuals \code{[year x age]}.
#' @param sigma Standard deviations, the same dimensions as \code{resid}.
#' @param trans_rho_age Correlation between neighboring ages, unconstrained (back-transformed
#'   with \code{\link{rho_trans}}).
#' @param trans_rho_year Correlation between neighboring years, unconstrained
#'   (back-transformed with \code{\link{rho_trans}}).
#'
#' @return Negative log likelihood of the block (scalar).
#'
#' @keywords internal
get_at_age_2dar1_nLL = function(resid, sigma, trans_rho_age, trans_rho_year) {
  z = resid / sigma
  rho_age = rho_trans(trans_rho_age)
  rho_year = rho_trans(trans_rho_year)
  f_year = function(x) RTMB::dautoreg(x, mu = 0, phi = rho_year, log = TRUE)
  f_age = function(x) RTMB::dautoreg(x, mu = 0, phi = rho_age, log = TRUE)
  loglik = RTMB::dseparable(f_year, f_age)(z) - sum(log(sigma))
  return(-1 * loglik)
}

# Index Error and Densities -------------------------------------------------

#' Combine reported index standard errors with an estimated component
#'
#' Returns the total standard deviation used in the index likelihood.
#'
#' @param se Reported standard errors.
#' @param extra Estimated component, natural scale, conformable with \code{se}.
#' @param form How the two are combined. Options:
#'   \itemize{
#'     \item \code{0}: \code{se} unchanged
#'     \item \code{1}: Additive, \code{se + extra}
#'     \item \code{2}: Quadrature, \code{sqrt(se^2 + extra^2)}
#'     \item \code{3}: Replacement, \code{extra} replaces \code{se}
#'   }
#'
#' @return Total standard deviation, the same dimensions as \code{se}.
#'
#' @keywords internal
combine_idx_sd = function(se, extra, form) {
  if(form == 1) return(se + extra)
  if(form == 2) return(sqrt(se^2 + extra^2))
  if(form == 3) return(0 * se + extra) # keeps the shape of se while dropping its values
  se
}

#' Build the total index standard deviation by fleet
#'
#' Applies \code{\link{combine_idx_sd}} to each fleet (the last dimension of \code{se}), for
#' the aggregated arrays \code{[n_regions x n_years x n_seasons x n_fleets]} and the
#' population-specific arrays, which have a leading population dimension.
#'
#' @param se Reported standard errors, with fleet as the last dimension.
#' @param ln_sigma Estimated component for each fleet, log scale.
#' @param form How the two are combined, see \code{\link{combine_idx_sd}}.
#'
#' @return An array with the same dimensions as \code{se}.
#'
#' @keywords internal
build_idx_sd = function(se, ln_sigma, form) {

  "[<-" <- RTMB::ADoverload("[<-")

  if(form == 0 || is.null(se)) return(se)

  d = dim(se)
  n_fleets = d[length(d)]
  out = se

  for(f in 1:n_fleets) {
    extra = exp(ln_sigma[f])
    if(length(d) == 4) out[,,,f] = combine_idx_sd(se[,,,f], extra, form)
    if(length(d) == 5) out[,,,,f] = combine_idx_sd(se[,,,,f], extra, form)
  } # end f loop

  return(out)
}

#' Negative log likelihood of an index
#'
#' Evaluates a lognormal, normal or multivariate normal index likelihood.
#'
#' @param obs Observed index values.
#' @param pred Predicted index values.
#' @param sigma Standard deviations, log scale for the lognormal and arithmetic scale for the
#'   normal. Ignored when \code{like_type = 2}.
#' @param like_type Index likelihood. Options:
#'   \itemize{
#'     \item \code{0}: Lognormal
#'     \item \code{1}: Normal
#'     \item \code{2}: Multivariate normal with a fixed covariance \code{Sigma}, for a
#'       survey that provides a covariance across years
#'   }
#' @param Sigma Covariance matrix (default = \code{NULL}). Required when
#'   \code{like_type = 2}, and must be symmetric and positive definite (checked during setup).
#' @param const Constant added inside the logarithms of the lognormal (default = \code{0}).
#' @param bias_correct_oe Whether to bias-correct the lognormal by subtracting
#'   \eqn{\sigma^2 / 2} from the log prediction (default = \code{0}).
#'
#' @return Negative log likelihood of each observation, the same length as \code{obs}. For
#'   the multivariate normal, the total is in the first element and the rest are zero.
#'
#' @import RTMB
#'
#' @keywords internal
get_index_nLL = function(obs, pred, sigma, like_type, Sigma = NULL, const = 0, bias_correct_oe = 0) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  nLL = rep(0, length(obs))

  # do bias correciton
  oe <- if(bias_correct_oe == 1) 0.5 * sigma^2 else 0
  if(like_type == 0) nLL = -1 * RTMB::dnorm(log(obs + const), log(pred + const) - oe, sigma, TRUE) # lognormal
  if(like_type == 1) nLL = -1 * RTMB::dnorm(obs, pred, sigma, TRUE) # normal

  if(like_type == 2) {
    if(is.null(Sigma)) stop("A multivariate normal index likelihood requires a covariance matrix.") # multivariate normal
    nLL[1] = -1 * RTMB::dmvnorm(as.vector(obs), as.vector(pred), Sigma, log = TRUE)
  }

  return(nLL)
}

# Count Densities -----------------------------------------------------------

#' Negative binomial log likelihood for non-integer counts
#'
#' Negative binomial parameterized by its mean \eqn{\mu} and excess variance
#' \eqn{\sigma^2 - \mu}, with size \eqn{k = \mu^2 / (\sigma^2 - \mu)}. Non-integer counts are
#' allowed.
#'
#' @param x Observed count (can be non-integer).
#' @param log_mu Mean, log scale.
#' @param log_var_minus_mu Excess variance \eqn{\sigma^2 - \mu}, log scale.
#' @param give_log Whether to return the log likelihood (default = \code{TRUE}).
#'
#' @return The log likelihood (or the likelihood when \code{give_log = FALSE}).
#'
#' @keywords internal
dnbinom_robust_noint <- function(x, log_mu, log_var_minus_mu, give_log = TRUE) {
  mu = exp(log_mu)
  var_minus_mu = exp(log_var_minus_mu)
  k = mu^2 / var_minus_mu # get overdispersion
  logres = lgamma(k + x) - lgamma(k) - lgamma(x + 1) + k * log(k) - k * log(mu + k) + x * log(mu) - x * log(mu + k)
  if(give_log) return(logres) else return(exp(logres))
}


#' Poisson log likelihood for non-integer counts
#'
#' Returns \eqn{-\lambda + x \log \lambda - \log \Gamma(x+1)}, the Poisson log likelihood
#' with \code{lgamma} in place of the factorial, so non-integer counts are allowed.
#'
#' @param x Observed count (can be non-integer).
#' @param pred Predicted mean, \eqn{\lambda > 0}.
#' @param give_log Whether to return the log likelihood (default = \code{TRUE}).
#'
#' @return The log likelihood (or the likelihood when \code{give_log = FALSE}).
#'
#' @keywords internal
dpois_noint <- function(x, pred, give_log = TRUE) {
  logres <- -pred + x * log(pred) - lgamma(x + 1)
  if(give_log == TRUE) return(logres) else return(exp(logres))
}

# Prior Parameter Helpers ---------------------------------------------------

#' Shape parameters of a scaled beta prior
#'
#' Converts a mean and standard deviation on \code{[low, high]} to the shape parameters of a
#' beta distribution on \code{[0, 1]}. Used for the beta prior on steepness, which is
#' bounded on \eqn{[0.2, 1]} by default.
#'
#' @param low Lower bound.
#' @param high Upper bound.
#' @param mu Prior mean, on the \code{[low, high]} scale.
#' @param sigma Prior standard deviation, on the \code{[low, high]} scale. The variance
#'   rescaled to \code{[0, 1]} must be less than \eqn{\bar{\mu}(1 - \bar{\mu})}, where
#'   \eqn{\bar{\mu}} is the rescaled mean.
#'
#' @return A vector \code{c(alpha, beta, low, scale)}, where \code{scale = high - low}.
#'
#' @keywords internal
get_beta_scaled_pars <- function(low, high, mu, sigma) {
  # convert mean and sd to alpha and beta
  scale = high - low
  mean = (mu - low) / scale
  var = (sigma / scale) ^ 2
  # stopifnot(var < mean * (1 - mean))
  var = mean * (1 - mean) / var - 1
  # alpha and beta conversion
  a = mean * var
  b = (1 - mean) * var
  return(c(a,b,low,scale))
}

# Seasonal Aggregation of Predictions ----------------------------------------

#' Sum a prediction over the seasons an observation is fit to
#'
#' Returns the prediction for one observation, summed over populations. A data source fit as
#' \code{"aggSeas"} is compared to the total over seasons, while one fit as
#' \code{"spltSeas"} is compared to its own season.
#'
#' @param pred Prediction array \code{[n_pop x n_regions x n_years x n_seasons x n_fleets]}.
#' @param r Region index of the observation.
#' @param y Year index of the observation.
#' @param seas Season index of the observation.
#' @param f Fleet index of the observation.
#' @param seas_agg Whether the observation is a total over seasons (\code{1}) or not
#'   (\code{0}).
#' @param wt Season weights \code{[n_regions x n_years x n_seasons x n_fleets]} applied
#'   before the seasons are summed (default = \code{NULL}, unweighted). A fishery index uses
#'   \code{\link{get_fish_idx_seas_wt}}.
#'
#' @return Predicted value (scalar).
#'
#' @keywords internal
get_seas_pred = function(pred, r, y, seas, f, seas_agg, wt = NULL) {
  if(seas_agg == 0) return(sum(pred[,r,y,seas,f]))
  if(is.null(wt)) return(sum(pred[,r,y,,f]))
  tot = 0
  for(s in seq_len(dim(pred)[4])) tot = tot + sum(pred[,r,y,s,f]) * wt[r,y,s,f] # each season at its weight
  tot
} # end get_seas_pred

#' Season weights for a fishery index reported once a year
#'
#' A yearly fishery CPUE is the year's catch over the year's effort. With fishing mortality
#' proportional to effort, this is each season's index weighted by its fully selected fishing
#' mortality, \eqn{\sum_\tau F_\tau I_\tau / \sum_\tau F_\tau}. A year with no fishing
#' weights seasons equally.
#'
#' @param F_seas Fully selected fishing mortality of one fleet in one region and year, one
#'   value per season.
#'
#' @return Season weights, summing to one.
#'
#' @keywords internal
get_fish_idx_seas_wt = function(F_seas) {
  F_pos = F_seas + 1e-10 # a year with no fishing weighs its seasons equally
  F_pos / sum(F_pos)
} # end get_fish_idx_seas_wt

#' Sum a population-specific prediction over the seasons an observation is fit to
#'
#' Same as \code{\link{get_seas_pred}}, but for one population rather than summed over
#' populations.
#'
#' @param pred Prediction array \code{[n_pop x n_regions x n_years x n_seasons x n_fleets]}.
#' @param p Population index of the observation.
#' @param r Region index of the observation.
#' @param y Year index of the observation.
#' @param seas Season index of the observation.
#' @param f Fleet index of the observation.
#' @param seas_agg Whether the observation is a total over seasons (\code{1}) or not
#'   (\code{0}).
#' @param wt Season weights, as in \code{\link{get_seas_pred}} (default = \code{NULL}).
#'
#' @return Predicted value (scalar).
#'
#' @keywords internal
get_seas_pred_pop = function(pred, p, r, y, seas, f, seas_agg, wt = NULL) {
  if(seas_agg == 0) return(pred[p,r,y,seas,f])
  if(is.null(wt)) return(sum(pred[p,r,y,,f]))
  tot = 0
  for(s in seq_len(dim(pred)[4])) tot = tot + pred[p,r,y,s,f] * wt[r,y,s,f] # each season at its weight
  tot
} # end get_seas_pred_pop

#' Predicted discards for an observation
#'
#' Discards in numbers or weight are summed from \code{PredDiscard} over the populations and
#' seasons the observation covers. A discard fraction is the total discards over the total
#' catch, each summed over those populations and seasons first, since fractions do not add.
#'
#' @param PredDiscard Predicted discards
#'   \code{[n_pop x n_regions x n_years x n_seasons x n_fleets]}.
#' @param CAA Retained catch at age
#'   \code{[n_pop x n_regions x n_years x n_seasons x n_ages x n_sexes x n_fleets]}.
#' @param DAA Dead discards at age, the same dimensions as \code{CAA}.
#' @param dmr Discard mortality rate \code{[n_regions x n_years x n_seasons x n_fleets]},
#'   used to raise dead discards to total discards.
#' @param WAA_fish Fishery weight at age, the same dimensions as \code{CAA}. Only used for a
#'   fraction of weight.
#' @param units Discard units of the fleet (\code{discard_units}). Options:
#'   \itemize{
#'     \item \code{0}: Numbers
#'     \item \code{1}: Weight
#'     \item \code{2}: Fraction of numbers
#'     \item \code{3}: Fraction of weight
#'   }
#' @param pops Populations summed: all populations for a regional observation, or one for a
#'   population-specific observation.
#' @param r Region index of the observation.
#' @param y Year index of the observation.
#' @param seasons Seasons summed: the observation's season, or every season for a yearly
#'   total.
#' @param f Fleet index of the observation.
#'
#' @return Predicted value (scalar).
#'
#' @keywords internal
get_discard_pred = function(PredDiscard, CAA, DAA, dmr, WAA_fish, units, pops, r, y, seasons, f) {

  if(units %in% c(0, 1)) return(sum(PredDiscard[pops,r,y,seasons,f]))

  retained = 0
  discarded = 0
  for(seas in seasons) {
    wt = if(units == 3) WAA_fish[pops,r,y,seas,,,f] else 1 # a fraction of weight weighs each fish
    retained = retained + sum(CAA[pops,r,y,seas,,,f] * wt) # landed
    discarded = discarded + sum(DAA[pops,r,y,seas,,,f] / dmr[r,y,seas,f] * wt) # dead discards raised to all discards
  } # end seas loop

  discarded / (retained + discarded)

} # end get_discard_pred

# Index Likelihoods ---------------------------------------------------------

#' Index likelihoods for fleets not fit on the log scale
#'
#' Fills the regional index likelihood for the normal and multivariate normal fleets.
#' Lognormal fleets are done in \code{\link{eval_index_osa_nLL}}, which must be called after
#' this function, since registering the observations for OSA residuals replaces the
#' untransformed observations. For a multivariate normal fleet, the total is in the first
#' fitted cell and the rest are zero.
#'
#' @param nLL_arr Likelihood array \code{[n_regions x n_years x n_seasons x n_fleets]}.
#' @param Use Indicator array of the cells that are fit.
#' @param Obs Observed index, untransformed.
#' @param Pred Predicted index \code{[n_pop x n_regions x n_years x n_seasons x n_fleets]}.
#' @param SD Index standard deviation.
#' @param LikeType Likelihood code of each fleet, see \code{\link{get_index_nLL}}.
#' @param Cov List of covariance matrices, one per fleet. Only used by the multivariate
#'   normal.
#' @param seas_Type Whether each fleet is fit to a total over seasons.
#' @param const Constant added inside the log, passed to \code{\link{get_index_nLL}}.
#' @param n_fleets Number of fleets.
#' @param bias_correct_oe Passed to \code{\link{get_index_nLL}} (default = \code{0}). Only
#'   affects the lognormal, which is not fit here.
#' @param seas_wt Season weights, as in \code{\link{get_seas_pred}} (default = \code{NULL},
#'   seasons summed unweighted).
#'
#' @return \code{nLL_arr} with the fitted cells filled.
#'
#' @keywords internal
get_index_regional_nLL = function(nLL_arr, Use, Obs, Pred, SD, LikeType, Cov, seas_Type, const, n_fleets, bias_correct_oe = 0, seas_wt = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  for(f in 1:n_fleets) {

    if(LikeType[f] == 0) next # lognormal fleets register OSA observations, so they are done separately
    use_f = array(Use[,,,f], dim = dim(Use)[1:3]) # cells fit for this fleet
    if(!any(use_f == 1)) next # nothing fit for this fleet

    obs_pos_f = which(use_f == 1) # position of each fitted cell
    obs_map_f = arrayInd(obs_pos_f, dim(use_f)) # region, year and season of each
    obs_vec_f = se_vec_f = rep(0, length(obs_pos_f)) # containers
    pred_vec_f = rep(0, length(obs_pos_f)) # container

    # flatten the fitted cells into the vectors the index likelihood reads
    for(i in seq_along(obs_pos_f)) {
      r    = obs_map_f[i, 1] # region
      y    = obs_map_f[i, 2] # year
      seas = obs_map_f[i, 3] # season
      obs_vec_f[i] = Obs[r,y,seas,f] # observed index
      se_vec_f[i] = SD[r,y,seas,f] # index standard deviation
      pred_vec_f[i] = get_seas_pred(Pred, r, y, seas, f, seas_Type[f], seas_wt) # predicted index, summed across populations
    } # end i loop

    tmp_nLL = get_index_nLL(obs_vec_f, pred_vec_f, se_vec_f, LikeType[f], Cov[[f]], const, bias_correct_oe)

    # input into likelihoods
    for(i in seq_along(obs_pos_f)) nLL_arr[obs_map_f[i,1], obs_map_f[i,2], obs_map_f[i,3], f] = tmp_nLL[i]

  } # end f loop

  return(nLL_arr)
} # end get_index_regional_nLL

#' Population-specific index likelihoods on the arithmetic scale
#'
#' Same as \code{\link{get_index_regional_nLL}}, but for the population-specific index and
#' normal fleets only. Multivariate normal fleets are fit on the log scale here, through
#' \code{\link{eval_index_osa_nLL}} with the lognormal fleets.
#'
#' @param nLL_arr Likelihood array \code{[n_pop x n_regions x n_years x n_seasons x n_fleets]}.
#' @param Use Indicator array of the cells that are fit.
#' @param Obs Observed index, untransformed.
#' @param Pred Predicted index \code{[n_pop x n_regions x n_years x n_seasons x n_fleets]}.
#' @param SD Index standard deviation.
#' @param LikeType Likelihood code of each fleet, see \code{\link{get_index_nLL}}.
#' @param seas_Type Whether each fleet is fit to a total over seasons.
#' @param n_fleets Number of fleets.
#' @param seas_wt Season weights, as in \code{\link{get_seas_pred}} (default = \code{NULL}).
#'
#' @return \code{nLL_arr} with the fitted cells filled.
#'
#' @keywords internal
get_index_pop_nLL = function(nLL_arr, Use, Obs, Pred, SD, LikeType, seas_Type, n_fleets, seas_wt = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  for(f in 1:n_fleets) {

    if(LikeType[f] != 1) next # only normal fleets are fit on the arithmetic scale
    use_fp = array(Use[,,,,f], dim = dim(Use)[1:4]) # cells fit for this fleet
    if(!any(use_fp == 1)) next # nothing fit for this fleet

    obs_pos_fp = which(use_fp == 1) # position of each fitted cell
    obs_map_fp = arrayInd(obs_pos_fp, dim(use_fp)) # population, region, year and season of each

    # compute nLL
    for(i in seq_along(obs_pos_fp)) {
      p    = obs_map_fp[i, 1] # population
      r    = obs_map_fp[i, 2] # region
      y    = obs_map_fp[i, 3] # year
      seas = obs_map_fp[i, 4] # season

      nLL_arr[p,r,y,seas,f] = -1 * RTMB::dnorm(Obs[p,r,y,seas,f],
                                               get_seas_pred_pop(Pred, p, r, y, seas, f, seas_Type[f], seas_wt),
                                               SD[p,r,y,seas,f], TRUE)
    } # end i loop
  } # end f loop

  return(nLL_arr)
} # end get_index_pop_nLL

#' Lognormal index likelihoods for observations registered for OSA residuals
#'
#' Evaluated after \code{RTMB::OBS} has replaced the observation vector, so the likelihood
#' uses the same values the residuals are computed from. Observations are flattened and on
#' the log scale.
#'
#' @param nLL_arr Likelihood array, regional or population-specific.
#' @param obs_vec Observations, flattened and log scale, as returned by \code{RTMB::OBS}.
#' @param obs_map Array index of each observation, from \code{arrayInd}.
#' @param Pred Predicted index \code{[n_pop x n_regions x n_years x n_seasons x n_fleets]}.
#' @param SD Index standard deviation, log scale.
#' @param seas_Type Whether each fleet is fit to a total over seasons.
#' @param const Constant added inside the log.
#' @param pop Whether the data source is population-specific.
#' @param bias_correct_oe Whether to bias-correct the lognormal by subtracting
#'   \eqn{\sigma^2 / 2} from the log prediction (default = \code{0}).
#' @param seas_wt Season weights, as in \code{\link{get_seas_pred}} (default = \code{NULL}).
#'
#' @return \code{nLL_arr} with the fitted cells filled.
#'
#' @keywords internal
eval_index_osa_nLL = function(nLL_arr, obs_vec, obs_map, Pred, SD, seas_Type, const, pop, bias_correct_oe = 0, seas_wt = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  for(i in seq_along(obs_vec)) {

    if(pop) {
      p    = obs_map[i, 1] # population
      r    = obs_map[i, 2] # region
      y    = obs_map[i, 3] # year
      seas = obs_map[i, 4] # season
      f    = obs_map[i, 5] # fleet

      oe = if(bias_correct_oe == 1) 0.5 * SD[p,r,y,seas,f]^2 else 0
      nLL_arr[p,r,y,seas,f] = -1 * RTMB::dnorm(obs_vec[i],
                                               log(get_seas_pred_pop(Pred, p, r, y, seas, f, seas_Type[f], seas_wt) + const) - oe,
                                               SD[p,r,y,seas,f], TRUE)
    } else {
      r    = obs_map[i, 1] # region
      y    = obs_map[i, 2] # year
      seas = obs_map[i, 3] # season
      f    = obs_map[i, 4] # fleet

      oe = if(bias_correct_oe == 1) 0.5 * SD[r,y,seas,f]^2 else 0
      nLL_arr[r,y,seas,f] = -1 * RTMB::dnorm(obs_vec[i],
                                             log(get_seas_pred(Pred, r, y, seas, f, seas_Type[f], seas_wt) + const) - oe,
                                             SD[r,y,seas,f], TRUE)
    }
  } # end i loop

  return(nLL_arr)
} # end eval_index_osa_nLL
