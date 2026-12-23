# Stage 2 of 3: objective function
#
# The quantile and randomization routines that turn a fitted composition or tag likelihood into a
# residual that is standard normal under a correct model. Only meaningful inside an OSA evaluation.

#' Squeeze a probability onto the open unit interval
#'
#' Maps values in \eqn{[0, 1]} onto the open interval, so the conditional composition
#' likelihoods never evaluate \code{log(0)} or divide by zero. This is the same as TMB's
#' \code{squeeze()} (with \code{eps} equal to machine epsilon), so the results match
#' WHAM's OSA composition likelihoods.
#'
#' @param u Probabilities in \eqn{[0, 1]}.
#'
#' @return The input mapped into \eqn{(eps, 1 - eps)}.
#' @keywords internal
osa_squeeze <- function(u) {
  eps <- .Machine$double.eps
  return((1 - eps) * (u - 0.5) + 0.5)
} # end function

#' Extract the fixed numeric values of an OSA observation
#'
#' Returns the plain numeric values of an observation, as WHAM's \code{asDouble()} does.
#' These are used for the running remainder of a composition, so that when
#' \code{\link[RTMB]{oneStepPredict}} perturbs one bin, the count in all other bins stays
#' fixed. Otherwise the remainder can become negative and give \code{NaN} densities
#' (mostly with random effects turned off).
#'
#' @param xobs An \code{"osa"} object from \code{oneStepPredict} (with \code{@x} and
#'   \code{@keep}), or a plain numeric vector during fitting.
#'
#' @return Observed counts, as a plain numeric vector.
#' @keywords internal
osa_extract_values <- function(xobs) {
  x <- if(methods::is(xobs, "osa")) xobs@x else xobs
  tmp_values <- try(RTMB:::getValues(x), silent = TRUE)
  if(inherits(tmp_values, "try-error")) tmp_values <- as.numeric(x)
  return(as.numeric(tmp_values))
} # end function

#' Extract the keep indicator from an OSA observation
#' @param xobs An \code{"osa"} object or plain numeric vector.
#' @param n Length of the indicator when it is all ones (plain numeric \code{xobs}).
#' @return Keep indicator vector.
#' @keywords internal
osa_extract_keep <- function(xobs, n) {
  if(methods::is(xobs, "osa")) {
    tmp_keep <- xobs@keep
    if(is.matrix(tmp_keep)) tmp_keep[, 1] else tmp_keep
  } else {
    rep(1, n)
  }
} # end function


#' Extract the lower and upper CDF indicators from an OSA observation
#'
#' Returns the \code{cdf_lower} and \code{cdf_upper} indicators that the \code{"cdf"}
#' method of \code{\link[RTMB]{oneStepPredict}} switches on. For a plain numeric vector
#' (during fitting) these are all zero, so the density is the ordinary likelihood.
#'
#' @param xobs An \code{"osa"} object or plain numeric vector.
#' @param n Length of the indicators when they are all zero (plain numeric \code{xobs}).
#' @return A list with vectors \code{lower} and \code{upper}, and \code{on}, which is
#'   \code{TRUE} only under the \code{"cdf"} method.
#' @keywords internal
osa_extract_cdf <- function(xobs, n) {
  if(methods::is(xobs, "osa")) {
    tmp_keep <- xobs@keep
    if(is.matrix(tmp_keep) && ncol(tmp_keep) >= 3) {
      return(list(lower = tmp_keep[, 2], upper = tmp_keep[, 3], on = TRUE))
    }
  }
  return(list(lower = rep(0, n), upper = rep(0, n), on = FALSE))
} # end function

#' Extract the values from an OSA observation
#' @param xobs An \code{"osa"} object or plain numeric vector.
#' @return Observed values (differentiable for an \code{"osa"} object).
#' @keywords internal
osa_extract_x <- function(xobs) {
  if(methods::is(xobs, "osa")) xobs@x else xobs
} # end function

#' Put an OSA observation into the order it is predicted in
#'
#' \code{\link[RTMB]{oneStepPredict}} predicts observations in the order of its \code{ord}
#' attribute, and the conditional densities below are only correct in that order (RTMB's
#' \code{dmultinom} OSA method and WHAM apply the same reordering). With the ascending
#' subset from \code{\link{osa_keep_subset}} the two orders already agree, so this only
#' matters for a \code{subset} supplied by the user.
#'
#' @param xobs An \code{"osa"} object or plain numeric vector.
#' @param n Length of the observation vector.
#' @return Integer ordering, which is \code{1:n} when there is nothing to reorder.
#' @keywords internal
osa_order <- function(xobs, n) {
  if(!methods::is(xobs, "osa")) return(seq_len(n))
  ord <- attr(xobs@keep, "ord")
  if(is.null(ord)) return(seq_len(n))
  return(order(ord))
} # end function

#' Binomial CDF from the regularized incomplete beta
#'
#' \eqn{P(X \le x) = I_{1-p}(n - x, x + 1)} and \eqn{P(X > x) = I_p(x + 1, n - x)},
#' computed with \code{RTMB::pbeta}. The upper tail is computed directly, because one minus
#' the lower tail rounds to zero for probabilities below about \code{1e-16}. Very large
#' residuals then match between the \code{"cdf"} and \code{"oneStepGeneric"} methods of
#' \code{\link[RTMB]{oneStepPredict}}. If \code{x} is above \code{n}, \code{n - x} is set
#' just above zero, which gives a CDF of one.
#'
#' @param x Count.
#' @param n Number of trials.
#' @param prob Probability of success.
#' @param lower_tail Whether \eqn{P(X \le x)} is returned (default = \code{TRUE}) or
#'   \eqn{P(X > x)}.
#' @return Lower- or upper-tail probability.
#' @keywords internal
osa_pbinom <- function(x, n, prob, lower_tail = TRUE) {
  rest <- n - x
  rest <- 0.5 * (rest + abs(rest)) + .Machine$double.eps
  if(lower_tail) RTMB::pbeta(1 - prob, rest, x + 1) else RTMB::pbeta(prob, x + 1, rest)
} # end function

#' Multinomial log-density for OSA residuals
#'
#' Splits a multinomial over \eqn{A} bins into one binomial per bin. Each bin is a
#' binomial out of the fish left after the earlier bins. The last bin is whatever is left,
#' so it adds nothing to the likelihood. Works with
#' \code{method = "cdf"} and \code{method = "oneStepGeneric"} in
#' \code{\link[RTMB]{oneStepPredict}}.
#'
#' To get the residual for a bin, \code{oneStepPredict} tries different counts in that
#' bin. The number of fish left always comes from the observed counts, so it stays the
#' same whichever count is tried (as in RTMB's \code{dmultinom} OSA method and WHAM).
#' Otherwise the residuals are poorly calibrated, mostly at small sample sizes over many
#' bins.
#'
#' A count above the number of fish left is impossible, so 1000 is taken off the
#' log-density for each extra fish. A log-density of \code{-Inf} is not used because it
#' gives \code{NaN} in the Laplace approximation when the model has random effects.
#'
#' @param xobs An \code{"osa"} object from \code{oneStepPredict}, or a plain numeric count
#'   vector (length \eqn{A}) during fitting.
#' @param p Predicted proportions (length \eqn{A}), normalized here.
#' @param log Whether the log-density is returned (default = \code{TRUE}).
#' @return The (log-)density.
#' @keywords internal
dmultinom_osa <- function(xobs, p, log = TRUE) {

  "[<-" <- RTMB::ADoverload("[<-")
  "c"   <- RTMB::ADoverload("c")

  perm <- osa_order(xobs, length(p))
  xobs <- xobs[perm]
  p    <- p[perm]

  x    <- osa_extract_x(xobs)
  tmp_keep <- osa_extract_keep(xobs, length(p))
  cdfi <- osa_extract_cdf(xobs, length(p))
  l    <- cdfi$lower
  h    <- cdfi$upper
  xval <- osa_extract_values(xobs)          # observed counts, these stay fixed

  n_bins <- length(xval)
  p_x  <- p / (sum(p) + 1e-300)
  Ntot <- sum(xval)

  logres <- 0
  pUsed  <- 0
  for(i in 1:n_bins) {
    if(i != n_bins) {
      q  <- osa_squeeze(p_x[i]) / osa_squeeze(1 - pUsed)
      q  <- osa_squeeze(q)
      # fish left after the earlier bins, from the observed counts
      n_i <- Ntot - sum(xval[seq_len(i - 1)])
      # note that x[i] can't be more than the fish left, so we make those counts zero probability. 1000 is just a big  number, since exp(-1000) is 0 but the log density stays finite (-Inf gives NaN with random effects)
      excess <- 0.5 * (x[i] - n_i + abs(x[i] - n_i))
      logres <- logres + tmp_keep[i] * (RTMB::dbinom(x[i] - excess, size = n_i, prob = q, log = TRUE) - 1000 * excess)
      # only used by method = "cdf", where l adds the log probability of x[i] or fewer fish and h adds the log probability of more than x[i] fish. 1e-300 avoids log(0)
      logres <- logres + l[i] * log(osa_pbinom(x[i], n_i, q) + 1e-300) +
        h[i] * log(osa_pbinom(x[i], n_i, q, lower_tail = FALSE) + 1e-300)
      pUsed  <- osa_squeeze(pUsed + p_x[i])
    } else {
      logres <- logres + tmp_keep[i] * 0       # last bin is whatever is left, so it adds nothing
      cdf <- osa_squeeze(1)                    # and its CDF is 1
      logres <- logres + l[i] * log(cdf) + h[i] * log(1 - cdf)
    }
  } # end i loop
  if(log) logres else exp(logres)

} # end function

#' Beta-binomial log-density
#'
#' A Dirichlet-multinomial with two categories. The number of trials is its own argument,
#' so it stays the same while \code{\link[RTMB]{oneStepPredict}} tries different values of
#' \code{x}. A value of \code{x} above \code{size} is impossible, so 1000 is taken off the
#' log-density for each extra count, as in \code{\link{dmultinom_osa}}.
#'
#' @param x Count in the first category.
#' @param size Number of trials.
#' @param shape1,shape2 Concentration of the first category and of the rest.
#' @return The log-density.
#' @keywords internal
osa_dbetabinom <- function(x, size, shape1, shape2) {

  excess <- 0.5 * (x - size + abs(x - size))   # how far x is above size, zero otherwise
  x_in   <- x - excess
  rest   <- size - x_in
  return(lgamma(size + 1) - lgamma(x_in + 1) - lgamma(rest + 1) +
           lgamma(shape1 + shape2) - lgamma(size + shape1 + shape2) +
           lgamma(x_in + shape1) - lgamma(shape1) +
           lgamma(rest + shape2) - lgamma(shape2) -
           1000 * excess)

} # end function

#' Beta-binomial CDF by summation
#'
#' Sums beta-binomial probabilities over \eqn{0, \ldots, x} and divides by their sum over
#' \eqn{0, \ldots, N}, so the CDF is exactly 1 at \eqn{N} and very small lower tail probabilities stay accurate.
#'
#' @param x Count (the upper limit of the sum, from the observed values).
#' @param N Number of trials.
#' @param alpha First beta-binomial shape.
#' @param beta Second beta-binomial shape.
#' @return Lower-tail CDF value.
#' @keywords internal
osa_pbetabinom <- function(x, N, alpha, beta) {
  x_int <- as.integer(round(osa_extract_values(x)))   # sum up to the observed count
  dens  <- exp(osa_dbetabinom(0:N, N, alpha, beta))
  return(sum(dens[seq_len(min(x_int, N) + 1)]) / sum(dens))
} # end function

#' Dirichlet-multinomial log-density for OSA residuals
#'
#' Same as \code{\link{dmultinom_osa}}, but each bin is a beta-binomial out of the fish
#' left after the earlier bins. Works with \code{method = "cdf"} and
#' \code{method = "oneStepGeneric"} in \code{\link[RTMB]{oneStepPredict}}.
#'
#' @param xobs An \code{"osa"} object from \code{oneStepPredict}, or a plain numeric count
#'   vector (length \eqn{A}) during fitting.
#' @param alpha Concentration parameters (length \eqn{A}), usually
#'   \eqn{\alpha = \hat{p}\,\exp(\ln\theta)\,N_{total}}. Must match the form used in
#'   fitting.
#' @param log Whether the log-density is returned (default = \code{TRUE}).
#' @return The (log-)density.
#' @keywords internal
ddirmult_osa <- function(xobs, alpha, log = TRUE) {

  "[<-" <- RTMB::ADoverload("[<-")
  "c"   <- RTMB::ADoverload("c")

  perm  <- osa_order(xobs, length(alpha))
  xobs  <- xobs[perm]
  alpha <- alpha[perm]

  obs  <- osa_extract_x(xobs)
  tmp_keep <- osa_extract_keep(xobs, length(alpha))
  cdfi <- osa_extract_cdf(xobs, length(alpha))
  l    <- cdfi$lower
  h    <- cdfi$upper
  oval <- osa_extract_values(xobs)          # observed counts, these stay fixed

  n_bins <- length(oval)
  Ntot    <- sum(oval)
  alp_rem <- sum(alpha)

  loglik <- 0
  for(a in 1:n_bins) {
    if(a != n_bins) {
      # fish left after the earlier bins, from the observed counts
      n_a     <- Ntot - sum(oval[seq_len(a - 1)])
      alp_rem <- alp_rem - alpha[a]
      loglik  <- loglik + tmp_keep[a] * osa_dbetabinom(obs[a], n_a, alpha[a], alp_rem)
      # only used by method = "cdf", where l adds the log probability of obs[a] or fewer fish
      # and h adds the log probability of more than obs[a] fish. 1e-300 avoids log(0)
      if(cdfi$on) {
        cdf <- osa_pbetabinom(obs[a], n_a, alpha[a], alp_rem)
        loglik <- loglik + l[a] * log(cdf + 1e-300) + h[a] * log(1 - cdf + 1e-300)
      }
    } else {
      loglik <- loglik + tmp_keep[a] * 0
      if(cdfi$on) loglik <- loglik + l[a] * log(1 + 1e-300) + h[a] * log(1e-300)   # last bin is whatever is left, so its CDF is 1
    }
  } # end a loop
  if(log) loglik else exp(loglik)

} # end function
