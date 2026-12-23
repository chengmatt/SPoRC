# Stage 3 of 3: post fit
#
# Runs test for serial correlation in residuals.

#' Runs test for residual randomness
#'
#' Runs a Wald-Wolfowitz runs test on the signs of a residual series, and computes
#' three-sigma control limits that can be used to identify residual outliers. A small p
#' value (e.g., below 0.05) suggests that the residuals are not random and may be
#' autocorrelated.
#'
#' @param x Numeric vector of residuals.
#' @param type Center of the three-sigma control limits (default = \code{NULL}, treated as
#'   \code{"resid"}). \code{"resid"} assumes a mean of zero, while any other value uses the
#'   mean of \code{x}. The runs test itself always counts runs of signs around zero.
#' @param mixing Alternative hypothesis for the runs test (default = \code{"two.sided"}).
#'   Options:
#'   \itemize{
#'     \item \code{"two.sided"}: Tests for both positive and negative autocorrelation
#'     \item \code{"less"}: Left-tailed test for positive autocorrelation
#'   }
#'
#' @returns A list containing:
#'   \describe{
#'     \item{\code{sig3lim}}{Lower and upper three-sigma control limits.}
#'     \item{\code{p.runs}}{P value from the runs test, rounded to three digits. Set to
#'       0.001 when the residuals all have the same sign or there are too few runs.}
#'   }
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
  moving_range <- abs(diff(x - mu))
  amr <- mean(moving_range, na.rm = TRUE)
  # Upper limit for moving ranges
  ulmr <- 3.267 * amr
  # Remove moving ranges greater than ulmr and recalculate amr, Nelson 1982
  moving_range <- moving_range[moving_range < ulmr]
  amr <- mean(moving_range, na.rm = TRUE)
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

} # end function
