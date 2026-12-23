# Shared helpers
#
# Numerical helpers used inside the objective and the operating model, including correlation matrices, natural
# cubic spline weights, the correlation transform, and the logistic normal covariance.

#' Build an AR(1) correlation matrix
#'
#' Returns an \eqn{n \times n} correlation matrix with element \eqn{(i,j)} equal to
#' \eqn{\rho^{|i-j|}}.
#'
#' @param n Matrix dimension (number of ages or length bins).
#' @param rho Correlation between neighboring bins, in \eqn{(-1, 1)}.
#'
#' @return An \eqn{n \times n} correlation matrix.
#'
#' @keywords internal
#'
#' @examples
#' \dontrun{
#' get_AR1_CorrMat(10, 0.5)
#' }
get_AR1_CorrMat <- function(n, rho) {

  corrMatrix <- matrix(0, nrow = n, ncol = n)
  for(i in 1:n) {
    for(j in 1:n) {
      # Calculate the correlation based on the lag distance
      corrMatrix[i, j] <- rho^(abs(i - j))
    } # end i
  } # end j
  return(corrMatrix)

} # end function

#' Build a constant correlation matrix
#'
#' Returns an \eqn{n \times n} correlation matrix with ones on the diagonal and \eqn{\rho}
#' everywhere else. Used for the correlation across sexes in the 2D logistic normal
#' composition likelihood (\code{comp_like = 4}).
#'
#' @param n Matrix dimension (generally \code{n_sexes}).
#' @param rho Correlation between any two elements, in \eqn{(-1, 1)}.
#'
#' @return An \eqn{n \times n} correlation matrix.
#'
#' @keywords internal
#'
#' @examples
#' \dontrun{
#' get_Constant_CorrMat(2, 0.5)
#' }
get_Constant_CorrMat <- function(n, rho) {

  corrMatrix <- matrix(0, nrow = n, ncol = n)
  for(i in 1:n) {
    for(j in 1:n) {
      if(i != j) {
        corrMatrix[i, j] <- rho
      } else {
        corrMatrix[i, j] <- 1
      }
    } # end i
  } # end j
  return(corrMatrix)

} # end function

#' Build natural cubic spline interpolation weights
#'
#' Returns a weight matrix \eqn{W} such that \code{W \%*\% y_nodes} is the natural cubic
#' spline through \code{y_nodes} at \code{x_nodes}, evaluated at \code{x_out}. \eqn{W}
#' depends only on the node and query positions, so the spline selectivity in
#' \code{\link{Get_Selex}} (\code{Selex_Model == 8}) is a pair of matrix products with the
#' node parameters.
#'
#' @param x_nodes Strictly increasing node positions (generally rescaled to \eqn{[0, 1]}).
#' @param x_out Positions where the spline is evaluated. Values outside
#'   \code{range(x_nodes)} are set to the nearest end node (no extrapolation).
#'
#' @return A weight matrix dimensioned by \code{length(x_out)} and \code{length(x_nodes)}.
#'   With one node this is a column of ones, and with two nodes it gives linear
#'   interpolation.
#'
#' @keywords internal
#'
#' @examples
#' \dontrun{
#' x_nodes <- seq(0, 1, length.out = 4)
#' x_out <- seq(0, 1, length.out = 20)
#' W <- Get_Natural_Cubic_Spline_Weights(x_nodes, x_out)
#' y_nodes <- c(0.1, 0.8, 0.6, 0.3)
#' W %*% y_nodes # interpolated curve at x_out
#' }
Get_Natural_Cubic_Spline_Weights <- function(x_nodes, x_out) {

  n <- length(x_nodes)

  if(n == 1) return(matrix(1, nrow = length(x_out), ncol = 1)) # constant curve

  if(is.unsorted(x_nodes, strictly = TRUE)) stop("x_nodes must be strictly increasing")

  h <- diff(x_nodes) # node spacing, length n - 1

  # Tridiagonal system A %*% M = Rm %*% y for natural (M_1 = M_n = 0) second derivatives
  A <- matrix(0, n, n)
  Rm <- matrix(0, n, n)
  A[1,1] <- 1
  A[n,n] <- 1
  if(n > 2) {
    for(i in 2:(n - 1)) {
      A[i, i - 1] <- h[i - 1]
      A[i, i]   <- 2 * (h[i - 1] + h[i])
      A[i, i + 1] <- h[i]

      Rm[i, i - 1] <- 6 / h[i - 1]
      Rm[i, i]   <- -6 * (1 / h[i - 1] + 1 / h[i])
      Rm[i, i + 1] <- 6 / h[i]
    } # end i loop
  } # end if

  Mmat <- solve(A, Rm) # n x n operator mapping node values y -> second derivatives M

  n_out <- length(x_out)
  W <- matrix(0, n_out, n)
  for(k in 1:n_out) {
    x0 <- min(max(x_out[k], x_nodes[1]), x_nodes[n]) # clamp query to node range (no extrapolation)
    i <- findInterval(x0, x_nodes, all.inside = TRUE) # clamp segment index to innermost segment
    h_i <- h[i]
    t <- (x0 - x_nodes[i]) / h_i
    a <- 1 - t
    b <- t

    row <- (a^3 - a) * h_i^2 / 6 * Mmat[i, ] + (b^3 - b) * h_i^2 / 6 * Mmat[i + 1, ]
    row[i]   <- row[i]   + a
    row[i + 1] <- row[i + 1] + b
    W[k, ] <- row
  } # end k loop

  return(W)

} # end function

#' Transform a real value to a correlation in (-1, 1)
#'
#' Returns \eqn{2 / (1 + e^{-2x}) - 1}, which is used to back-transform correlation
#' parameters (for example, those of the logistic normal composition likelihoods).
#'
#' @param x Unconstrained parameter value (required).
#'
#' @return The transformed value, in \eqn{(-1, 1)}.
#'
#' @export rho_trans
#' @family Utility
rho_trans <- function(x) {
  return(2 / (1 + exp(-2 * x)) - 1) # constraint between -1 and 1
} # end function

#' Build an unstructured correlation matrix
#'
#' Returns an \eqn{n \times n} correlation matrix from \eqn{n(n-1)/2} unconstrained
#' parameters, formed as \eqn{L L^{T}} with \eqn{L} from \code{\link{build_us_chol}}. The
#' matrix is positive definite for any parameter values.
#'
#' @param pars Unconstrained parameters, of length \eqn{n(n-1)/2}.
#' @param n Number of ages.
#'
#' @return An \eqn{n \times n} correlation matrix.
#'
#' @keywords internal
build_us_corr <- function(pars, n) {
  L <- build_us_chol(pars, n)
  return(L %*% t(L))
} # end function

#' Build the Cholesky factor of an unstructured correlation matrix
#'
#' Fills the lower triangle of a matrix (ones on the diagonal) with \code{pars} and scales
#' each row to unit length, which gives the Cholesky factor of a correlation matrix for any
#' parameter values. Used directly where a dimension is decorrelated
#' (\eqn{z = L^{-1} x}) rather than the correlation matrix being formed.
#'
#' @param pars Unconstrained parameters, of length \eqn{n(n-1)/2}.
#' @param n Matrix dimension.
#'
#' @return An \eqn{n \times n} lower triangular matrix with unit-length rows.
#'
#' @keywords internal
build_us_chol <- function(pars, n) {

  "[<-" <- RTMB::ADoverload("[<-")

  if(n == 1) return(matrix(1, 1, 1))

  L = matrix(0, n, n)
  L[1,1] = 1
  k = 1
  for(i in 2:n) {
    L[i,i] = 1
    for(j in 1:(i - 1)) {
      L[i,j] = pars[k]
      k = k + 1
    } # end j loop
  } # end i loop

  for(i in 1:n) {
    L[i,] = L[i,] / sqrt(sum(L[i,]^2)) # unit rows make L a Cholesky factor
  } # end i loop

  return(L)

} # end function

#' Build the logistic normal covariance matrix
#'
#' Returns the covariance matrix \eqn{\Sigma} of a logistic normal composition likelihood,
#' for the correlation structure given by \code{comp_like}.
#'
#' @param comp_like Covariance structure (required). Options:
#'   \itemize{
#'     \item \code{2}: iid, \eqn{\theta^2 I}
#'     \item \code{3}: AR(1) across bins, \eqn{\theta^2 C_{AR1}}
#'     \item \code{4}: Constant correlation across sexes and AR(1) across bins,
#'       \eqn{\theta^2 (C_{sex} \otimes C_{AR1})}
#'   }
#' @param n_bins Number of composition bins, ages or lengths (required).
#' @param n_sexes Number of sexes (required). Only used when \code{comp_like = 4}.
#' @param theta Marginal standard deviation, \eqn{\theta > 0} (required).
#' @param corr_b AR(1) correlation across bins, in \eqn{(-1, 1)} (default = \code{NULL}).
#'   Used when \code{comp_like} is \code{3} or \code{4}.
#' @param corr_s Constant correlation across sexes, in \eqn{(-1, 1)}
#'   (default = \code{NULL}). Used when \code{comp_like = 4}.
#'
#' @return Covariance matrix dimensioned \code{[n_bins x n_bins]} (\code{comp_like} of
#'   \code{2} or \code{3}) or \code{[(n_bins * n_sexes) x (n_bins * n_sexes)]}
#'   (\code{comp_like = 4}).
#'
#' @export get_logistN_Sigma
#' @family Utility
#'
#' @examples
#' \dontrun{
#' # iid
#' get_logistN_Sigma(comp_like = 2, n_bins = 5, n_sexes = NULL, theta = 0.5)
#'
#' # AR(1) across bins
#' get_logistN_Sigma(comp_like = 3, n_bins = 5, n_sexes = NULL,
#'                   theta = 0.5, corr_b = 0.3)
#'
#' # AR(1) across bins x constant across sexes
#' get_logistN_Sigma(comp_like = 4, n_bins = 5, n_sexes = 2,
#'                   theta = 0.5, corr_b = 0.3, corr_s = 0.2)
#' }
get_logistN_Sigma <- function(comp_like,
                              n_bins,
                              n_sexes,
                              theta,
                              corr_b = NULL,
                              corr_s = NULL
                              ) {

  # iid
  if(comp_like == 2) Sigma <- diag(theta^2, nrow = n_bins) # nrow keeps a single bin from being read as a size

  # 1dar1 across
  if(comp_like == 3) {
    # Construct Sigma matrix
    LN_corr_b <- corr_b # correlation by age / length
    Sigma <- get_AR1_CorrMat(n_bins, LN_corr_b)
    Sigma <- Sigma * theta^2
  }

  # 2dar1 across
  if(comp_like == 4) {
    # Construct Sigma matrix
    LN_corr_b <- corr_b
    LN_corr_s <- corr_s
    Sigma <- kronecker(get_Constant_CorrMat(n_sexes, LN_corr_s), get_AR1_CorrMat(n_bins, LN_corr_b))
    Sigma <- Sigma * theta^2
  }

  return(Sigma)

} # end function

#' Matrix exponential of a movement rate matrix
#'
#' Returns \eqn{e^{A}} for an instantaneous rate matrix \eqn{A}, either exactly or with an
#' implicit (backward Euler) approximation. Used by \code{\link{Get_Movement}} and the
#' \code{move_timing = 2} movement steps.
#'
#' @param A Square rate matrix, dense or sparse, already scaled by the time step (this
#'   returns \eqn{e^{A}}, not \eqn{e^{A \Delta}}).
#' @param expm_nsub How the exponential is evaluated (default = \code{0}). \code{0} uses
#'   \code{Matrix::expm}, while a power of two \eqn{n \ge 1} uses backward Euler with
#'   \eqn{n} substeps, which is faster but less accurate.
#'
#' @return A dense matrix with the same dimensions as \code{A}.
#'
#' @keywords internal
#' @import RTMB
mat_exp <- function(A, expm_nsub = 0) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  if(expm_nsub == 0) {
    if(is.matrix(A) && is.numeric(A)) A <- methods::as(A, "sparseMatrix")
    return(as.matrix(Matrix::expm(A)))
  }

  # backwards euler
  A <- as.matrix(A)
  out <- solve(diag(1, nrow(A)) - A / expm_nsub)

  reps <- expm_nsub
  while(reps > 1) {
    out <- out %*% out
    reps <- reps / 2 # keep raising to powerr till done
  } # end reps loop

  return(out)

} # end function

#' Simulate from a multivariate normal given its precision matrix
#'
#' Draws from a multivariate normal with mean \code{mu} and precision \code{prec}. The
#' precision can be dense or sparse, and is converted to a sparse matrix before it is
#' factored.
#'
#' @param mu Mean vector, of length \code{n_pars} (required).
#' @param prec Precision matrix \code{[n_pars x n_pars]}, dense or sparse (required).
#' @param n_sims Number of draws (required).
#'
#' @return A matrix of draws dimensioned by \code{n_pars} and \code{n_sims}.
#' @export rmvnorm_prec
rmvnorm_prec <- function(mu, prec, n_sims) {
  # the "Lt" and "Pt" solves need a sparse factor so need to force ...  a dense one gives wrong draws without an error
  prec <- methods::as(Matrix::forceSymmetric(prec), "CsparseMatrix")
  z <- matrix(rnorm(length(mu) * n_sims), ncol = n_sims)
  L <- Matrix::Cholesky(prec, super = TRUE)
  z <- Matrix::solve(L, z, system = "Lt")
  z <- Matrix::solve(L, z, system = "Pt")
  return(as.matrix(mu + z))
} # end function

#' Precision matrix of a stationary AR(1) with unit marginal variance
#'
#' Returns the inverse of the AR(1) correlation matrix \eqn{\rho^{|i-j|}}, which is
#' tridiagonal.
#'
#' @param n Length of the series.
#' @param rho Correlation between neighboring elements.
#'
#' @return An \eqn{n \times n} tridiagonal precision matrix.
#'
#' @keywords internal
ar1_precision <- function(n, rho) {
  if(n == 1) return(matrix(1, 1, 1))
  precision <- diag(c(1, rep(1 + rho^2, n - 2), 1))
  precision[cbind(1:(n - 1), 2:n)] <- -rho
  precision[cbind(2:n, 1:(n - 1))] <- -rho
  return(precision / (1 - rho^2))
} # end function
