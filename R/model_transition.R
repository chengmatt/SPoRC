# Stage 2 of 3: objective function
#
# What happens to a vector of abundance over one season, and the only route by which fish move
# through time, so movement timing stays the same in the model, reference points and the OM.

#' Build the seasonal transition matrix for movement and mortality
#'
#' Returns the matrix that advances numbers by region across one season, combining
#' movement and total mortality in the order set by \code{move_timing}. The matrix is
#' indexed \code{[from, to]}, as in \code{Movement}, so that \code{N_new = t(N) \%*\% T}.
#'
#' @param Move Movement matrix \code{[n_regions x n_regions]}, indexed \code{[from, to]}
#'   as stored in \code{Movement}. Used under \code{move_timing} 0 and 1.
#' @param Z Total mortality by region for this season, already scaled by the season
#'   duration (as in \code{ZAA}). Zeros give a movement-only step.
#' @param Q Instantaneous movement rate matrix \code{[n_regions x n_regions]}, indexed
#'   \code{[from, to]} as stored in \code{Mrate} (default = \code{NULL}). Required under
#'   \code{move_timing = 2}.
#' @param dur Season duration used to scale \code{Q}, usually \code{seasdur[seas]}
#'   (default = \code{1}). Only used under \code{move_timing = 2}.
#' @param move_timing Order of movement and mortality within a season
#'   (default = \code{0}): \code{0} = movement then mortality, \code{1} = mortality then
#'   movement, \code{2} = continuous (simultaneous) movement and mortality.
#' @param expm_nsub How the matrix exponential is computed under \code{move_timing = 2}
#'   (default = \code{0}): \code{0} uses \code{Matrix::expm}, and a value \eqn{n \ge 1}
#'   uses the implicit backward Euler form \eqn{(I - A/n)^{-n}}. See
#'   \code{\link{mat_exp}}.
#'
#' @return Matrix \code{[n_regions x n_regions]}, indexed \code{[from, to]}.
#'
#' @details
#' With \eqn{s = \exp(-Z)} and movement matrix \eqn{M}, the three forms are
#' \deqn{T_0 = M \, \mathrm{diag}(s), \qquad T_1 = \mathrm{diag}(s) \, M, \qquad
#'       T_2 = \left[\exp\left(Q^\top \Delta - \mathrm{diag}(Z)\right)\right]^\top}
#' where \eqn{\Delta} is \code{dur}. The three give the same result when \code{Z} is the
#' same in every region, when \code{Z} is zero, and when there is no movement.
#'
#' @keywords internal
#' @import RTMB
build_seas_operator <- function(Move, Z, Q = NULL, dur = 1, move_timing = 0, expm_nsub = 0) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  n_regions <- length(Z)

  if(move_timing == 0) {
    # movement then mortality
    Move %*% diag(exp(-Z), n_regions)
  } else if(move_timing == 1) {
    # mortality then movement
    diag(exp(-Z), n_regions) %*% Move
  } else if(move_timing == 2) {
    # continuous: movement and mortality act simultaneously
    if(is.null(Q)) stop("Q (instantaneous rate matrix) is required when move_timing = 2.")
    A_ss <- t(Q) * dur - diag(Z, n_regions) # column convention generator, net of mortality
    t(mat_exp(A_ss, expm_nsub))
  } else stop("move_timing must be 0 (movement then mortality), 1 (mortality then movement), or 2 (continuous).")
}

#' Advance numbers by region across one season
#'
#' Applies the seasonal transition from \code{\link{build_seas_operator}} to a vector of
#' numbers by region. Under \code{move_timing} 0 and 1 the transition matrix is never
#' formed, which keeps the model smaller.
#'
#' @inheritParams build_seas_operator
#' @param N Numbers by region at the start of the season (length \code{n_regions}).
#'
#' @return Numbers by region at the end of the season (length \code{n_regions}).
#'
#' @keywords internal
#' @import RTMB
advance_seas <- function(N, Move, Z, Q = NULL, dur = 1, move_timing = 0, expm_nsub = 0) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  if(move_timing == 0) {
    as.vector(t(N) %*% Move) * exp(-Z)
  } else if(move_timing == 1) {
    as.vector(t(N * exp(-Z)) %*% Move)
  } else {
    as.vector(t(N) %*% build_seas_operator(Move, Z, Q, dur, move_timing, expm_nsub))
  }
}

#' Numbers at spawning within a season
#'
#' Advances numbers by region from the start of a season to the spawning time
#' \code{t_spawn}, in the order set by \code{move_timing}:
#' \itemize{
#'   \item \code{0}: Fish move at the start of the season and spawn where they moved to,
#'     after \code{t_spawn} of the season's mortality
#'   \item \code{1}: Fish spawn where they started, after \code{t_spawn} of the season's
#'     mortality, and move at the end of the season
#'   \item \code{2}: Movement and mortality are applied together up to \code{t_spawn}, so
#'     spawners are partly redistributed
#' }
#'
#' @inheritParams build_seas_operator
#' @param N Numbers by region at the start of the season (length \code{n_regions}).
#' @param t_spawn Fraction of the season elapsed before spawning, between 0 and 1
#'   (default = \code{0}).
#' @param spawn_move Natal homing matrix at spawning \code{[region_from, region_to]}
#'   (default = \code{NULL}, no homing). Under \code{move_timing = 0} fish home after they
#'   move and before the mortality up to spawning, while under 1 and 2 they home after
#'   that mortality. This is the same order as in \code{\link{biom_at_spawn}}.
#'
#' @return Numbers by region at spawning (length \code{n_regions}).
#'
#' @keywords internal
#' @import RTMB
spawn_state <- function(N, Move, Z, Q = NULL, dur = 1, t_spawn = 0, move_timing = 0, expm_nsub = 0, spawn_move = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  if(move_timing == 0) {
    N_spawn <- as.vector(t(N) %*% Move) # moved at the start of the season
    if(!is.null(spawn_move)) N_spawn <- as.vector(t(N_spawn) %*% spawn_move) # home, then die where they spawn
    N_spawn * exp(-t_spawn * Z)
  } else {
    if(move_timing == 1) {
      N_spawn <- N * exp(-t_spawn * Z)
    } else {
      n_regions <- length(Z)
      A_ss <- (t(Q) * dur - diag(Z, n_regions)) * t_spawn
      N_spawn <- as.vector(mat_exp(A_ss, expm_nsub) %*% N)
    }
    if(!is.null(spawn_move)) N_spawn <- as.vector(t(N_spawn) %*% spawn_move) # home after the mortality up to spawning
    N_spawn
  }
}

#' Season-integrated abundance under continuous movement
#'
#' Computes \eqn{\int_0^1 e^{A\tau} d\tau \, N(0)}, the abundance integrated over the
#' season, which the spatial Baranov catch equation needs under \code{move_timing = 2}.
#' Since fish move among regions while they are dying, the usual
#' \eqn{F/Z \, (1 - e^{-Z}) N} form does not hold. The integral runs over the fraction of
#' the season elapsed, since \eqn{A = Q^\top \Delta - \mathrm{diag}(Z)} already includes
#' the season duration. It is taken from one matrix exponential (see
#' \code{\link{seas_operator_and_integral}}).
#'
#' @inheritParams build_seas_operator
#' @param N Numbers by region at the start of the season (length \code{n_regions}).
#'
#' @return Season-integrated abundance by region (length \code{n_regions}). Multiplying by
#'   fishing mortality by region gives catch.
#'
#' @keywords internal
#' @import RTMB
integrate_seas_abundance <- function(N, Z, Q, dur = 1, expm_nsub = 0) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  as.vector(seas_operator_and_integral(Z, Q, dur, expm_nsub)$Integral %*% N)
}

#' Catch at age over one season, by movement timing
#'
#' Applies the catch equation where the fish are during the season: after movement under
#' \code{move_timing = 0}, before movement under \code{move_timing = 1}, and with the
#' season-integrated abundance from \code{\link{integrate_seas_abundance}} under
#' \code{move_timing = 2}.
#'
#' @inheritParams build_seas_operator
#' @param N Numbers by region at the start of the season (length \code{n_regions}).
#' @param F_landed Fishing mortality by region for this season (retained, discarded or
#'   landed, depending on the caller).
#'
#' @return Catch by region (length \code{n_regions}).
#'
#' @keywords internal
#' @import RTMB
catch_at_age <- function(N, Move, Z, Q = NULL, dur = 1, F_landed, move_timing = 0, expm_nsub = 0) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  if(move_timing == 2) {
    F_landed * integrate_seas_abundance(N, Z, Q, dur, expm_nsub)
  } else {
    # under timing 0 movement precedes the fishery; under timing 1 it follows it
    N_at_risk <- if(move_timing == 0) as.vector(t(N) %*% Move) else N
    N_at_risk * (F_landed / Z) * (1 - exp(-Z))
  }
}

#' Seasonal transition and season-integrated abundance from one matrix exponential
#'
#' Returns both the seasonal transition matrix and the season-integrated abundance under
#' \code{move_timing = 2}, from a single matrix exponential of Van Loan's block,
#' \deqn{\exp\left(\begin{bmatrix} A & I \\ 0 & 0\end{bmatrix}\right) =
#'       \begin{bmatrix} e^{A} & \int_0^1 e^{A\tau}d\tau \\ 0 & I\end{bmatrix}.}
#' Every fished region and season needs both, and a matrix exponential is costly to
#' differentiate, so one exponential is used rather than two.
#'
#' @inheritParams build_seas_operator
#'
#' @return A list with
#' \describe{
#'   \item{\code{T}}{Seasonal transition matrix indexed \code{[from, to]}, the same as
#'     \code{build_seas_operator(..., move_timing = 2)}}
#'   \item{\code{Integral}}{\eqn{\int_0^1 e^{A\tau}d\tau}, where \code{Integral \%*\% N}
#'     is the season-integrated abundance}
#' }
#'
#' @keywords internal
#' @import RTMB
seas_operator_and_integral <- function(Z, Q, dur = 1, expm_nsub = 0) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  n_regions <- length(Z)
  A_ss <- t(Q) * dur - diag(Z, n_regions) # column convention generator, net of mortality

  # Van Loan block: [[A, I], [0, 0]], exponentiated to recover both blocks at once
  blk <- matrix(0, 2 * n_regions, 2 * n_regions)
  blk[1:n_regions, 1:n_regions] <- A_ss
  blk[1:n_regions, (n_regions + 1):(2 * n_regions)] <- diag(1, n_regions)
  E <- mat_exp(blk, expm_nsub)

  list(T = t(E[1:n_regions, 1:n_regions]),                          # row convention
       Integral = E[1:n_regions, (n_regions + 1):(2 * n_regions)])  # top-right block
}

#' Numbers at the survey time within a season
#'
#' Advances numbers by region from the start of a season to the survey time \code{t_srv},
#' in the order set by \code{move_timing}. Under \code{move_timing} 0 and 1 fish stay in
#' one region for the season, so this is \eqn{N \exp(-t_{srv} Z)}. Under
#' \code{move_timing = 2} it is \eqn{\exp(A \, t_{srv}) N} with
#' \eqn{A = Q^\top \Delta - \mathrm{diag}(Z)}. When \code{t_srv} differs by region, region
#' \eqn{r} takes element \eqn{r} of the population advanced to its own survey time.
#'
#' @inheritParams build_seas_operator
#' @param N Numbers by region at the start of the season (length \code{n_regions}).
#' @param t_srv Fraction of the season elapsed before the survey, by region
#'   (default = \code{0}). A single value is used for every region.
#'
#' @return Numbers by region at the survey time (length \code{n_regions}).
#'
#' @keywords internal
#' @import RTMB
survey_state <- function(N, Move, Z, Q = NULL, dur = 1, t_srv = 0, move_timing = 0, expm_nsub = 0) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  n_regions <- length(Z)
  if(length(t_srv) == 1) t_srv <- rep(t_srv, n_regions)

  # Movement has already been resolved for this season under the discrete timings,
  # so the fish are stationary and the elementwise discount is exact
  if(move_timing != 2) return(N * exp(-t_srv * Z))

  A_ss <- t(Q) * dur - diag(Z, n_regions) # column convention generator, net of mortality

  # only compute once if all t_srv are the same
  if(all(t_srv == t_srv[1])) return(as.vector(mat_exp(A_ss * t_srv[1], expm_nsub) %*% N))

  # Region-specific survey timing: propagate to each region's own survey time and
  # read off that region's entry
  out <- rep(0, n_regions)
  for(r in 1:n_regions) {
    out[r] <- (mat_exp(A_ss * t_srv[r], expm_nsub) %*% N)[r]
  } # end r loop
  out
}
