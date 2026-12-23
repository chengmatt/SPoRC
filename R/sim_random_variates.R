# Operating model
#
# Random variate generators the operating model needs that base R does not supply, which are logistic normal,
# Dirichlet multinomial and inverse Gaussian recruitment.

# Composition Variates ------------------------------------------------------
#' Put a composition correlation parameter on its natural scale
#'
#' The logistic-normal forms that keep every bin take a correlation between -1 and 1,
#' while the forms that drop empty bins take a positive one, so the operating model draws
#' on the same scale the estimation model fits on.
#'
#' @param pars Correlation parameters, unconstrained.
#' @param comp_like Composition likelihood code for the fleet.
#'
#' @return The correlations on the natural scale.
#'
#' @keywords internal
comp_corr_natural <- function(pars, comp_like) {
  if(comp_like %in% c(5, 6, 7)) stats::plogis(pars) else rho_trans(pars)
} # end comp_corr_natural


#' Simulate from a logistic-normal distribution
#'
#' Draws one composition from a logistic-normal distribution, using the additive log-ratio
#' with the last bin as the reference, so the mean of the underlying multivariate normal is
#' \eqn{\log(p_k / p_K)}. The draw is transformed back so it sums to 1.
#'
#' @param exp Expected proportions, positive and summing to 1. The last bin is the
#'   reference bin.
#' @param pars Covariance parameters, depending on \code{comp_like}:
#'   \itemize{
#'     \item \code{2}, \code{5}: \code{pars[1]}, the sd
#'     \item \code{3}, \code{6}: \code{pars[1]}, the sd, and \code{pars[2]}, the AR1
#'       correlation across bins
#'     \item \code{4}, \code{7}: \code{pars[1]}, the sd, \code{pars[2]}, the AR1
#'       correlation across bins, and \code{pars[3]}, the constant correlation across
#'       sexes
#'   }
#' @param comp_like Covariance structure. Options:
#'   \itemize{
#'     \item \code{2}: Independent bins
#'     \item \code{3}: AR1 across bins
#'     \item \code{4}: AR1 across bins and a constant correlation across sexes
#'     \item \code{5}, \code{6}, \code{7}: As \code{2} to \code{4}, with the variance
#'       divided by \code{ISS}
#'   }
#' @param n_sexes Number of sexes. Only used under \code{comp_like = 4} or \code{7}.
#' @param ISS Input sample size, which divides the variance under \code{comp_like = 5} to
#'   \code{7} (default = \code{NULL}). Required under those forms.
#'
#' @return Numeric vector of proportions summing to 1, the same length as \code{exp}.
#'
#' @importFrom MASS mvrnorm
#' @keywords internal
rlogistnormal <- function(exp,
                          pars,
                          comp_like,
                          n_sexes,
                          ISS = NULL
                          ) {

  # set up expected value vector
  mu <- log(exp[-length(exp)]) # remove last bin since it's known
  mu <- mu - log(exp[length(exp)]) # calculate log ratio

  # if iid logistic normal
  if(comp_like == 2) {
    Sigma <- diag(length(exp) - 1) # set up sigma
    diag(Sigma) <- pars[1]^2 # input parameter
  } # end if iid logistic normal

  # if logistic normal, AR1 by bin
  if(comp_like == 3) {
    Sigma <- get_AR1_CorrMat(length(exp), pars[2]) * (pars[1]^2 / (1 - pars[2]^2))
    Sigma <- Sigma[-nrow(Sigma), -ncol(Sigma)] # remove last row and column
  } # end if iid logistic normal

  # if logistic normal, AR1 by bin, constant correlation by sex
  if(comp_like == 4) {
    Sigma <- kronecker(get_Constant_CorrMat(n_sexes, pars[3]), get_AR1_CorrMat(length(exp) / n_sexes, pars[2])) * (pars[1]^2 / (1 - pars[2]^2) / (1 - pars[3]^2))
    Sigma <- Sigma[-nrow(Sigma), -ncol(Sigma)] # remove last row and column
  }

  # the zeros dropped forms scale the variance by the sample size and force the correlation
  # positive, so the operating model draws the same way the estimation model fits
  if(comp_like %in% c(5, 6, 7)) {
    var_bin <- pars[1]^2 / ISS
    n_tr <- length(exp) - 1
    if(comp_like == 5) Sigma <- diag(n_tr) * var_bin # diag(rep(x, 1)) would read a single variance as a size
    if(comp_like == 6) Sigma <- get_AR1_CorrMat(length(exp), pars[2])[-length(exp), -length(exp)] * var_bin
    if(comp_like == 7) {
      full <- kronecker(get_Constant_CorrMat(n_sexes, pars[3]), get_AR1_CorrMat(length(exp) / n_sexes, pars[2]))
      Sigma <- full[-length(exp), -length(exp)] * var_bin
    }
  } # end if zeros dropped

  x <- MASS::mvrnorm(1, mu, Sigma) # simulate from mvnorm (does not sum to 1) and length k
  p <- exp(x) / (1 + sum(exp(x))) # do additive transformation length k and does not sum to 1
  p <- c(p, 1 - sum(p)) # output now so it sums to 1

  return(p)

} # end function


#' Draw from a Dirichlet-multinomial distribution
#'
#' Each draw samples proportions from a Dirichlet (through gamma variates), then counts from
#' a multinomial with those proportions. In SPoRC, \code{alpha} is generally
#' \eqn{\theta N \hat{p}}, so \eqn{\theta} is the overdispersion.
#'
#' @param n Number of draws.
#' @param N Sample size of each draw. Zero (a year with no sample) returns zeros.
#' @param alpha Dirichlet concentration parameters, none negative. A bin at zero is never
#'   drawn, and all zeros returns zeros.
#'
#' @return Matrix of counts \code{[n_bins x n]}, each column summing to \code{N}.
#'
#' @importFrom stats rgamma rmultinom
#' @keywords internal
rdirM <- function(n, N, alpha) {

  # no sample that year, so nothing to draw (all-zero concentrations would give 0/0)
  if(N <= 0 || sum(alpha) <= 0) return(matrix(0, nrow = length(alpha), ncol = n))

  # Get dirichlet draws
  rdirichlet <- function(alpha) {
    x <- stats::rgamma(length(alpha), shape = alpha, scale = 1)
    return(x / sum(x))
  }

  # Generate DM samples
  result <- replicate(n, {
    p <- rdirichlet(alpha)
    counts <- stats::rmultinom(1, size = N, prob = p)
    as.vector(counts)
  })

  return(result)

} # end function

# Recruitment Variates ------------------------------------------------------

#' Draw recruitment from an inverse Gaussian distribution
#'
#' Draws recruitment from an inverse Gaussian distribution whose parameters come from the
#' arithmetic and harmonic means of a recruitment series (method of moments). Used under
#' \code{recruitment_opt = "inv_gauss"} in \code{\link{Do_Population_Projection}}.
#'
#' @param sims Number of draws.
#' @param recruitment Recruitment series, all positive.
#'
#' @return Numeric vector of \code{sims} recruitment draws.
#'
#' @importFrom stats rnorm runif
#' @keywords internal
rinvgauss_rec <- function(sims,
                          recruitment
                          ) {

  a_meanRec <- mean(recruitment) # get arithmetic mean recruitment
  h_meanRec <- 1 / mean(1 / recruitment) # get harmonic mean recruitment

  # define parameters for inverse gaussian
  gamma <- a_meanRec / h_meanRec
  gi_beta <- a_meanRec
  delta <- 1 / (gamma - 1)

  # Generate random variables with transformation
  psi <- stats::rnorm(sims,0,1)^2 # generate squared random normal
  omega <- gi_beta * (1 + (psi - sqrt(4 * delta * psi + psi^2)) / (2 * delta))
  zeta <- gi_beta * (1 + (psi + sqrt(4 * delta * psi + psi^2)) / (2 * delta))
  gtheta <- gi_beta / (gi_beta + omega)

  unifs <- stats::runif(sims) # generate uniform
  draws <- ifelse(unifs <= gtheta, omega, zeta) # generate random draws based on mixture

  return(draws)

} # end function
