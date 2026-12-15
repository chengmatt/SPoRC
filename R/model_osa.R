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
  (1 - eps) * (u - 0.5) + 0.5
}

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
  v <- try(RTMB:::getValues(x), silent = TRUE)
  if(inherits(v, "try-error")) v <- as.numeric(x)
  as.numeric(v)
}

#' Extract the keep indicator from an OSA observation
#' @param xobs An \code{"osa"} object or plain numeric vector.
#' @param n Length of the indicator when it is all ones (plain numeric \code{xobs}).
#' @return Keep indicator vector.
#' @keywords internal
osa_extract_keep <- function(xobs, n) {
  if(methods::is(xobs, "osa")) {
    K <- xobs@keep
    if(is.matrix(K)) K[, 1] else K
  } else rep(1, n)
}


#' Extract the lower and upper CDF indicators from an OSA observation
#'
#' Returns the \code{cdf_lower} and \code{cdf_upper} indicators that the \code{"cdf"}
#' method of \code{\link[RTMB]{oneStepPredict}} switches on. For a plain numeric vector
#' (during fitting) these are all zero, so the density is the ordinary likelihood.
#'
#' @param xobs An \code{"osa"} object or plain numeric vector.
#' @param n Length of the indicators when they are all zero (plain numeric \code{xobs}).
#' @return A list with vectors \code{lower} and \code{upper}.
#' @keywords internal
osa_extract_cdf <- function(xobs, n) {
  if(methods::is(xobs, "osa")) {
    K <- xobs@keep
    if(is.matrix(K) && ncol(K) >= 3) {
      return(list(lower = K[, 2], upper = K[, 3]))
    }
  }
  list(lower = rep(0, n), upper = rep(0, n))
}

#' Extract the values from an OSA observation
#' @param xobs An \code{"osa"} object or plain numeric vector.
#' @return Observed values (differentiable for an \code{"osa"} object).
#' @keywords internal
osa_extract_x <- function(xobs) {
  if(methods::is(xobs, "osa")) xobs@x else xobs
}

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
  order(ord)
}

#' Binomial CDF from the regularized incomplete beta
#'
#' \eqn{P(X \le x) = 1 - I_p(x + 1, n - x)}, as in \code{dists::pbinom} of Trijoulet et
#' al. (2023), computed with \code{RTMB::pbeta}. Since \code{oneStepPredict} evaluates
#' \code{x} above \code{n}, where the CDF is one, the number of trials left is kept just
#' above zero so \code{pbeta} gives one there.
#'
#' @param x Count.
#' @param n Number of trials.
#' @param prob Probability of success.
#' @return Lower-tail CDF value.
#' @keywords internal
osa_pbinom <- function(x, n, prob) {
  rest <- n - x
  rest <- 0.5 * (rest + abs(rest))
  1 - RTMB::pbeta(prob, x + 1, rest + .Machine$double.eps)
}

#' Multinomial log-density for OSA residuals
#'
#' Writes an \eqn{A}-bin multinomial as a sequence of conditional binomials for
#' \code{\link[RTMB]{oneStepPredict}}, following Trijoulet et al. (2023). Each of the
#' first \eqn{A-1} bins is a binomial given the remainder, used according to its
#' \code{keep} element, and the last bin is set by the total. The conditional binomial CDF
#' is also added through \code{cdf_lower} and \code{cdf_upper}, so this works with both
#' \code{method = "cdf"} and \code{method = "oneStepGeneric"}. The number of trials for
#' each bin is the total left after the earlier bins, taken from the observed counts, so
#' it does not change with the value \code{oneStepPredict} evaluates (as in RTMB's
#' \code{dmultinom} OSA method and WHAM). Otherwise the residuals are poorly calibrated,
#' mostly at small sample sizes over many bins.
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
  kk   <- osa_extract_keep(xobs, length(p))
  cdfi <- osa_extract_cdf(xobs, length(p))
  l    <- cdfi$lower
  h    <- cdfi$upper
  xval <- osa_extract_values(xobs)          # frozen values

  A    <- length(xval)
  p_x  <- p / (sum(p) + 1e-300)
  Ntot <- sum(xval)

  logres <- 0
  pUsed  <- 0
  for(i in 1:A) {
    if(i != A) {
      q  <- osa_squeeze(p_x[i]) / osa_squeeze(1 - pUsed)
      q  <- osa_squeeze(q)
      # trials left after the earlier bins: data, so the candidate value cannot move it
      n_i <- Ntot - sum(xval[seq_len(i - 1)])
      logres <- logres + kk[i] * RTMB::dbinom(x[i], size = n_i, prob = q, log = TRUE)
      # analytic conditional CDF hook (Trijoulet dists::pbinom)
      cdf <- osa_squeeze(osa_pbinom(x[i], n_i, q))
      logres <- logres + l[i] * log(cdf) + h[i] * log(1 - cdf)
      pUsed  <- osa_squeeze(pUsed + p_x[i])
    } else {
      logres <- logres + kk[i] * 0            # last bin: density fixed by sum-to-N
      cdf <- osa_squeeze(1)                    # CDF of a determined bin is 1
      logres <- logres + l[i] * log(cdf) + h[i] * log(1 - cdf)
    }
  }
  if(log) logres else exp(logres)
}

#' Beta-binomial log-density
#'
#' A two-category Dirichlet-multinomial, written in terms of the number of trials so that
#' the trials stay fixed while \code{\link[RTMB]{oneStepPredict}} evaluates \code{x} over
#' its range. A value of \code{x} above \code{size} has no probability, which the
#' \code{-lgamma(rest + 1)} term gives, so the shape term is kept at zero there rather
#' than returning \code{NaN}.
#'
#' @param x Count in the first category.
#' @param size Number of trials.
#' @param shape1,shape2 Concentration of the first category and of the rest.
#' @return The log-density.
#' @keywords internal
osa_dbetabinom <- function(x, size, shape1, shape2) {
  rest     <- size - x
  rest_pos <- 0.5 * (rest + abs(rest))
  lgamma(size + 1) - lgamma(x + 1) - lgamma(rest + 1) +
    lgamma(shape1 + shape2) - lgamma(size + shape1 + shape2) +
    lgamma(x + shape1) - lgamma(shape1) +
    lgamma(rest_pos + shape2) - lgamma(shape2)
}

#' Beta-binomial CDF by summation
#'
#' Sums beta-binomial probabilities over \eqn{0, \ldots, x}, as in \code{pbetabinom} of
#' Trijoulet et al. (2023). The result is capped at 1 for rounding error.
#'
#' @param x Count (the upper limit of the sum, from the observed values).
#' @param N Number of trials.
#' @param alpha First beta-binomial shape.
#' @param beta Second beta-binomial shape.
#' @return Lower-tail CDF value.
#' @keywords internal
osa_pbetabinom <- function(x, N, alpha, beta) {
  x_int <- as.integer(round(osa_extract_values(x)))   # summation limit is data
  Fx <- 0
  for(i in 0:x_int) {
    Fx <- Fx + exp(osa_dbetabinom(i, N, alpha, beta))
  }
  # clamp to 1 without an AD comparison
  Fx <- Fx - osa_squeeze(0) * 0   # no-op to keep AD class
  pmin_ad <- function(a, b) 0.5 * (a + b - abs(a - b))
  pmin_ad(Fx, 1)
}

#' Dirichlet-multinomial log-density for OSA residuals
#'
#' Writes an \eqn{A}-bin Dirichlet-multinomial as a sequence of conditional beta-binomials
#' for \code{\link[RTMB]{oneStepPredict}}, following Trijoulet et al. (2023). Each of the
#' first \eqn{A-1} bins is a beta-binomial given the remainder, used according to its
#' \code{keep} element. The conditional beta-binomial CDF is also added through
#' \code{cdf_lower} and \code{cdf_upper}, so this works with both \code{method = "cdf"}
#' and \code{method = "oneStepGeneric"}. The number of trials is kept fixed as in
#' \code{\link{dmultinom_osa}}.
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
  kk   <- osa_extract_keep(xobs, length(alpha))
  cdfi <- osa_extract_cdf(xobs, length(alpha))
  l    <- cdfi$lower
  h    <- cdfi$upper
  oval <- osa_extract_values(xobs)          # frozen values

  A       <- length(oval)
  Ntot    <- sum(oval)
  alp_rem <- sum(alpha)

  loglik <- 0
  for(a in 1:A) {
    if(a != A) {
      # trials left after the earlier bins: data, so the candidate value cannot move it
      n_a     <- Ntot - sum(oval[seq_len(a - 1)])
      alp_rem <- alp_rem - alpha[a]
      loglik  <- loglik + kk[a] * osa_dbetabinom(obs[a], n_a, alpha[a], alp_rem)
      # analytic conditional beta-binomial CDF hook
      cdf <- osa_squeeze(osa_pbetabinom(obs[a], n_a, alpha[a], alp_rem))
      loglik <- loglik + l[a] * log(cdf) + h[a] * log(1 - cdf)
    } else {
      loglik <- loglik + kk[a] * 0
      cdf <- osa_squeeze(1)
      loglik <- loglik + l[a] * log(cdf) + h[a] * log(1 - cdf)
    }
  }
  if(log) loglik else exp(loglik)
}
