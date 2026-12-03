# Stage 3 of 3: post fit
#
# Runs test for serial correlation in residuals.

#' Runs Test for Residual Randomness
#'
#' Performs a nonparametric runs test to evaluate whether a sequence of
#' residuals is randomly distributed around a reference mean. The function
#' also computes three-sigma control limits used to identify potential
#' residual outliers.
#'
#' The runs test evaluates whether residuals exhibit non-random structure
#' (e.g., positive or negative autocorrelation).
#'
#' @param x Numeric vector of residuals.
#' @param type Character string specifying the assumed mean of the residuals.
#'   If \code{"resid"} (default), the residual mean is assumed to be zero.
#'   Otherwise, the empirical mean of \code{x} is used.
#' @param mixing Character string specifying the alternative hypothesis for
#'   the runs test:
#'   \itemize{
#'     \item \code{"two.sided"}: tests for both positive and negative
#'     autocorrelation (default).
#'     \item \code{"less"}: left-tailed test detecting positive
#'     autocorrelation.
#'   }
#'
#' @returns A list containing:
#' \itemize{
#'   \item \code{sig3lim}: Numeric vector of length two giving the lower and
#'   upper three-sigma control limits for the residuals.
#'   \item \code{p.runs}: P-value from the runs test for randomness.
#' }
#'
#' A small p-value (e.g., \code{< 0.05}) indicates evidence that the residual
#' sequence is not random and may exhibit autocorrelation or other systematic
#' patterns.
#'
#' @export do_runs_test
#' @family Model Diagnostics
do_runs_test <- function(x,
                         type = NULL,
                         mixing = "two.sided"
                         ) {

  if(is.null(type)) type = "resid"
  if(type == "resid") {
    mu = 0}else{mu = mean(x, na.rm = TRUE)}
  alternative = c("two.sided","left.sided")[which(c("two.sided", "less") %in% mixing)]
  # Average moving range
  mr  <- abs(diff(x - mu))
  amr <- mean(mr, na.rm = TRUE)
  # Upper limit for moving ranges
  ulmr <- 3.267 * amr
  # Remove moving ranges greater than ulmr and recalculate amr, Nelson 1982
  mr  <- mr[mr < ulmr]
  amr <- mean(mr, na.rm = TRUE)
  # Calculate standard deviation, Montgomery, 6.33
  stdev <- amr / 1.128
  # Calculate control limits
  lcl <- mu - 3 * stdev
  ucl <- mu + 3 * stdev
  if(nlevels(factor(sign(x))) > 1) {
    # Wald-Wolfowitz runs test on the residual signs around zero, normal approximation
    x_runs <- x[!is.na(x) & x != 0] # residuals of zero have no sign
    n_pos <- sum(x_runs > 0) # residuals above zero
    n_neg <- sum(x_runs < 0) # residuals below zero
    n_tot <- n_pos + n_neg
    n_runs <- length(rle(sign(x_runs))$lengths) # runs of one sign
    runs_mu <- 1 + 2 * n_pos * n_neg / (n_pos + n_neg) # expected number of runs
    runs_var <- 2 * n_pos * n_neg * (2 * n_pos * n_neg - n_pos - n_neg) / (n_tot^2 * (n_tot - 1)) # variance of the number of runs
    p_lower <- stats::pnorm((n_runs - runs_mu) / sqrt(runs_var)) # chance of this few runs or fewer
    if(alternative == "two.sided") runs_pvalue <- 2 * min(p_lower, 1 - p_lower)
    if(alternative == "left.sided") runs_pvalue <- p_lower
    if(is.na(runs_pvalue)) runs_pvalue <- 0.001 # NaN with too few runs for a variance; same floor as the one-sign case
    pvalue = round(runs_pvalue,3)} else {
      pvalue = 0.001
    }
  return(list(sig3lim = c(lcl,ucl),p.runs = pvalue))
}
