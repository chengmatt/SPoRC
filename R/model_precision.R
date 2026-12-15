# Stage 2 of 3: objective function
#
# Builds the precision matrix for correlated deviations over age, year and cohort. Used by the
# process error likelihoods in model_priors_penalties.R.

#' Build the 3D precision matrix over ages, years and cohorts
#'
#' Returns the sparse precision matrix \eqn{Q = (I - B)^{T} \Omega^{-1} (I - B)} of a
#' Gaussian Markov random field over ages and years, where \eqn{B} holds the partial
#' correlations between neighboring ages, years and cohorts, and \eqn{\Omega} is a diagonal
#' variance matrix.
#'
#' @param n_ages Number of ages (or bins).
#' @param n_yrs Number of years.
#' @param pcorr_age Partial correlation between neighboring ages in the same year.
#' @param pcorr_year Partial correlation between neighboring years at the same age.
#' @param pcorr_cohort Partial correlation along the cohort, between cells \eqn{(a-1, y-1)}
#'   and \eqn{(a, y)}.
#' @param ln_var_value Variance, log scale.
#' @param Var_Type Variance parameterization. Options:
#'   \itemize{
#'     \item \code{0}: Marginal (stationary) variance, the same variance in every cell
#'       (slower)
#'     \item \code{1}: Conditional (non-stationary) variance, where every diagonal element
#'       of \eqn{\Omega} is the variance (faster)
#'   }
#'
#' @return A sparse precision matrix dimensioned by \code{n_ages * n_yrs}, used in
#'   \code{RTMB::dgmrf}.
#'
#' @importFrom Matrix sparseMatrix
#' @importFrom methods as
#' @keywords internal
Get_3d_precision <- function(n_ages, n_yrs, pcorr_age, pcorr_year, pcorr_cohort, ln_var_value, Var_Type) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  index = expand.grid(seq_len(n_ages), seq_len(n_yrs)) # create index combinations to loop through
  i = j = x = numeric(0) # initialize posiiton to fill in precision matrix
  var_value = exp(ln_var_value) # transform to normal space

  for(n in seq_len(nrow(index))){
    age = index[n,1] # get age index out of all index combinations
    year = index[n,2] # get year index out of all index combinations
    if(age > 1) {
      i = c(i, n)
      j = c(j, which(index[,1] == (age - 1) & index[,2] == year))
      x = c(x, pcorr_age) # link to the age-adjacent neighbor in the same year
    }
    if(year > 1) {
      i = c(i, n)
      j = c(j, which(index[,1] == age & index[,2] == (year - 1)))
      x = c(x, pcorr_year) # link to the year-adjacent neighbor at the same age
    }
    if(age > 1 && year > 1) {
      i = c(i, n)
      j = c(j, which(index[,1] == (age - 1) & index[,2] == (year - 1)))
      x = c(x, pcorr_cohort) # cohort correlation indexing
    }
  } # end n loop

  # create B path matrix
  B = matrix(0, nrow = n_ages * n_yrs, ncol = n_ages * n_yrs)
  B[cbind(i, j)] = x
  B = as(B, "sparseMatrix")

  # identity matrix
  I = as(diag(1, n_ages * n_yrs, n_ages * n_yrs), "sparseMatrix")

  # Solve Omega recursively for stationary variance (accumulator function)
  if(Var_Type == 0) {
    L = solve(I - B) # solve to get accumulator function for stationary variance
    d = rep(0, nrow(index))
    for(n in seq_len(nrow(index))){
      if(n == 1) {
        d[n] = var_value
      }else{
        cumvar = sum(L[n,seq_len(n - 1)] * d[seq_len(n - 1)] * L[n,seq_len(n - 1)])
        d[n] = (var_value - cumvar) / L[n,n]^2
      }
    } # end n loop
  } # end marginal variance (stationary variance)

  if(Var_Type == 1) d = var_value # conditional variance (non-stationary variance)

  # omega matrix
  Omega_inv = diag(1 / d, n_ages * n_yrs, n_ages * n_yrs)
  Q = as((I - Matrix::t(B)) %*% Omega_inv %*% (I - B), "sparseMatrix") # solve for precision

  return(Q)
}

#' Get the value of each dsem arrow from the parameter vectors
#'
#' A path or covariance line takes its coefficient from \code{dsem_beta}, an sd line takes
#' \code{exp(ln_dsem_sd)}, a line with \code{NA} for its name keeps the value given, and a
#' line named after a series is set to zero (its value changes by year and is read from
#' the grid when the matrices are filled).
#'
#' @param dsem_beta Estimated path and covariance coefficients, one per line.
#' @param ln_dsem_sd Estimated sds, one per sd line, log scale.
#' @param dsem_model Output of \code{\link{read_dsem_arrows}}.
#'
#' @return A vector with one value per arrow, in the order of the arrows.
#'
#' @keywords internal
get_dsem_arrow_values = function(dsem_beta,
                                 ln_dsem_sd,
                                 dsem_model) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  arrows = dsem_model$arrows
  arrow_value = rep(0, nrow(arrows)) # container

  # fill in paths, covariances and sds, one branch each so a fixed arrow is not read again as estimated
  for(i in 1:nrow(arrows)) {
    if(arrows$mod_idx[i] > 0) next # moderated, so its value changes year to year
    else if(arrows$par[i] == 0) arrow_value[i] = arrows$start[i] # fixed arrow
    else if(arrows$type[i] == "sd") arrow_value[i] = exp(ln_dsem_sd[arrows$par[i]]) # sd, estimated on the log scale
    else arrow_value[i] = dsem_beta[arrows$par[i]] # path coefficient or covariance term
  } # end i loop

  return(arrow_value)

} # end function

#' Get the dsem path and innovation matrices
#'
#' Fills \eqn{I - B}, where each path arrow puts its coefficient in \eqn{B}, and the
#' innovation covariance \eqn{V = \Gamma^{T}\Gamma}, where sd lines fill the diagonal of
#' \eqn{\Gamma} and covariance lines fill the off-diagonal. The cells are found once in
#' \code{\link{get_dsem_cells}}, so this function only writes the values. A moderated arrow
#' takes its coefficient in each year from the moderating series in \code{x_grid}.
#'
#' @param dsem_beta Estimated path and covariance coefficients, one per line.
#' @param ln_dsem_sd Estimated sds, one per sd line, log scale.
#' @param dsem_model Output of \code{\link{read_dsem_arrows}}.
#' @param dsem_cells Output of \code{\link{get_dsem_cells}}.
#' @param x_grid Grid values \code{[year x series]}, needed when an arrow is moderated
#'   (default = \code{NULL}).
#' @param need_Vinv Whether to form \eqn{V^{-1}} (default = \code{TRUE}). Should be
#'   \code{FALSE} when a series has an sd of zero, since \eqn{V} is then singular.
#' @param need_V Whether to return \eqn{V} (default = \code{FALSE}).
#'
#' @return A list with \code{IminusB} (sparse \eqn{I - B}), \code{Vinv} (sparse
#'   \eqn{V^{-1}}, or \code{NULL} when not asked for), \code{V} (sparse, only when asked for
#'   and a covariance line is present) and \code{sd_cell} (the innovation sd of each cell, or
#'   \code{NULL} when a covariance line is present).
#'
#' @keywords internal
get_dsem_matrices <- function(dsem_beta,
                              ln_dsem_sd,
                              dsem_model,
                              dsem_cells,
                              x_grid = NULL,
                              need_Vinv = TRUE,
                              need_V = FALSE) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  arrows = dsem_model$arrows
  arrow_value = get_dsem_arrow_values(dsem_beta, ln_dsem_sd, dsem_model)

  if(dsem_cells$has_mod && is.null(x_grid)) {
    stop("An arrow is named after a series, so its value comes from x_grid. Pass x_grid to get_dsem_precision.")
  }

  # get I - B (has the path coeffs)
  IminusB = RTMB::AD(dsem_cells$IminusB$m)
  entry_value = c(1, -arrow_value)[dsem_cells$IminusB$entry_arrow + 1] # entry arrow 0 is the diagonal

  # a moderated path takes the moderating series' value in the year the arrow points to
  path_mod = which(c(0, arrows$mod_idx)[dsem_cells$IminusB$entry_arrow + 1] > 0)

  if(length(path_mod) > 0) {
    mod_series = arrows$mod_idx[dsem_cells$IminusB$entry_arrow[path_mod]] # the series each one is moderated by
    path_mod_cell = (mod_series - 1) * dsem_cells$n_grid_yrs + dsem_cells$IminusB$entry_yr[path_mod] # figure out moderated path cells
    entry_value[path_mod] = -x_grid[path_mod_cell] # add moderated path stuff into entry values
  } # end if any moderated path

  IminusB@x = RTMB::AD(entry_value[dsem_cells$IminusB$slot_entry]) # input path coefficients into I - B

  # the sd and covariance lines fill Gamma
  gamma_value = arrow_value[dsem_cells$Gamma$entry_arrow]
  gamma_mod = which(arrows$mod_idx[dsem_cells$Gamma$entry_arrow] > 0)

  if(length(gamma_mod) > 0) {
    mod_series = arrows$mod_idx[dsem_cells$Gamma$entry_arrow[gamma_mod]]
    gamma_mod_cell = (mod_series - 1) * dsem_cells$n_grid_yrs + dsem_cells$Gamma$entry_yr[gamma_mod]
    gamma_value[gamma_mod] = if(dsem_model$mod_var_logscale) exp(x_grid[gamma_mod_cell]) else x_grid[gamma_mod_cell]
  } # end if any moderated sd or covariance

  # the diagonal / marginal form: each sd line is the marginal sd of its cell
  if(isTRUE(dsem_model$variance %in% c("diagonal", "marginal"))) {

    # setup stuff
    n_cells = dsem_cells$n_cells
    IminusB_dense = matrix(0, n_cells, n_cells)
    IminusB_dense[(dsem_cells$IminusB$entry_col - 1) * n_cells + dsem_cells$IminusB$entry_row] = entry_value
    A = solve(IminusB_dense) # response of every cell to every innovation - solve dense and add back into gamma

    is_sd = arrows$type[dsem_cells$Gamma$entry_arrow] == "sd"
    sd_row = dsem_cells$Gamma$entry_row[is_sd]
    target_var = rep(0, n_cells)
    target_var[sd_row] = gamma_value[is_sd]^2 # the sd line squared, the variance each cell should end up with

    if(!dsem_cells$has_cov || dsem_model$variance == "diagonal") {

      # with independent innovations each cell's variance is (A o A) times them, so invert that
      innovation_var = solve(A*A, target_var)
      gamma_value[is_sd] = sqrt(innovation_var[sd_row])

    } else {

      # marginal version
      Gamma0 = matrix(0, n_cells, n_cells)
      Gamma0[(dsem_cells$Gamma$entry_col - 1) * n_cells + dsem_cells$Gamma$entry_row] = gamma_value
      V0 = t(Gamma0) %*% Gamma0 # the innovation covariance the lines imply, before any scaling
      v0 = diag(V0)
      scale2 = solve(A*A, target_var) / v0 # start with no cross terms

      # do fixed point itegration to solve for marginal variance
      for(iter in 1:15) {
        W = A * rep(sqrt(scale2), each = n_cells) # A D, column k scaled by d_k
        total_var = rowSums((W %*% V0) * W) # diag(A D V0 D t(A)), every cell's variance at this d
        own_var = as.vector((A*A) %*% (scale2 * v0)) # the part without cross terms
        scale2 = solve(A*A, target_var - (total_var - own_var)) / v0
      } # end iter loop

      gamma_value = gamma_value * sqrt(scale2)[dsem_cells$Gamma$entry_col]

    } # end if covariance lines under the marginal form
  } # end if a marginal variance form

  if(!dsem_cells$has_cov) { # no covariance

    sd_cell = rep(0, dsem_cells$n_cells)
    sd_cell[dsem_cells$Gamma$entry_row] = gamma_value
    Vinv = NULL
    V = NULL

    if(need_Vinv) {
      Vinv = RTMB::AD(Matrix::sparseMatrix(i = 1:dsem_cells$n_cells, j = 1:dsem_cells$n_cells, x = 1))
      Vinv@x = RTMB::AD(1 / sd_cell^2) # unit diagonal
    }

  } else {

    # covariance terms -> V = t(Gamma) Gamma
    Gamma = RTMB::AD(dsem_cells$Gamma$m)
    Gamma@x = RTMB::AD(gamma_value[dsem_cells$Gamma$slot_entry])
    V = Matrix::t(Gamma) %*% Gamma # V = t(Gamma) Gamma, so a covariance line sits off the diagonal
    Vinv = if(need_Vinv) solve(V) else NULL # a series with an sd of zero makes V singular, so only its own block inverts
    if(!need_V) V = NULL
    sd_cell = NULL # the innovations are not independent, so leave sd as NULL

  } # end if covariance arrows

  return(list(IminusB = IminusB, Vinv = Vinv, V = V, sd_cell = sd_cell))

} # end function

#' Get the precision matrix of the dsem grid
#'
#' Returns \eqn{Q = (I - B)^{T} V^{-1} (I - B)}, the inverse covariance of the grid (the
#' same form as \code{\link{Get_3d_precision}}).
#'
#' @inheritParams get_dsem_matrices
#'
#' @return A sparse precision matrix dimensioned by \code{n_grid_yrs * n_series}.
#'
#' @keywords internal
get_dsem_precision <- function(dsem_beta,
                               ln_dsem_sd,
                               dsem_model,
                               dsem_cells,
                               x_grid = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  parts <- get_dsem_matrices(dsem_beta, ln_dsem_sd, dsem_model, dsem_cells, x_grid)
  Q <- Matrix::t(parts$IminusB) %*% parts$Vinv %*% parts$IminusB

  return(Q)

} # end function

#' Get the conditional variance of each dsem grid cell
#'
#' Returns the variance of each unknown cell given the known cells (observed covariates and
#' years before a series starts), which is the diagonal of \eqn{(Q_{UU})^{-1}}. This is the
#' \eqn{v} in the \eqn{v/2} lognormal bias correction that keeps recruitment at its mean.
#'
#' @inheritParams get_dsem_matrices
#' @param known_cell Logical vector over the \code{n_grid_yrs * n_series} cells (years
#'   within series), \code{TRUE} where the value is known.
#'
#' @return A matrix of variances \code{[year x series]}, zero in the known cells.
#'
#' @keywords internal
get_dsem_margvar = function(dsem_beta,
                            ln_dsem_sd,
                            x_grid,
                            dsem_model,
                            dsem_cells,
                            known_cell) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  n_grid_yrs = nrow(x_grid)
  any_project = length(dsem_cells$unobs_idx) > 0
  unknown = which(!known_cell & !dsem_cells$project_k) # the cells with a variance to work out to make stationary

  if(length(unknown) == 0) return(matrix(0, n_grid_yrs, ncol(x_grid)))

  parts = get_dsem_matrices(dsem_beta, ln_dsem_sd, dsem_model, dsem_cells, x_grid,
                            need_Vinv = !any_project,
                            need_V = any_project && dsem_cells$has_cov)

  # the same precision the density uses, so the correction and the density agree on each cell's
  # variance. a solved cell has no row of its own and moves with whatever sets it
  Q_oo = get_dsem_Q_oo(parts$IminusB, parts, get_dsem_solve_mat(parts$IminusB, dsem_cells), dsem_cells)
  pos = match(unknown, dsem_cells$obs_idx) # fig out where each unknown cell sits in that precision
  Q_uu = Q_oo[pos,pos,drop = FALSE] # get unknown cells

  # get variance of unknown cells
  var_cell = rep(0, length(known_cell))
  var_cell[unknown] = diag(solve(Q_uu))

  return(matrix(var_cell, n_grid_yrs, ncol(x_grid)))

} # end function

#' Get the matrix that solves the cells with no innovation
#'
#' A series with an sd of zero has no innovation, so its cells \eqn{u} are set by the
#' other cells \eqn{o} through \eqn{x_u - \mu_u = -(I - B)_{uu}^{-1}(I - B)_{uo}(x_o - \mu_o)}.
#' This returns \eqn{(I - B)_{uu}^{-1}(I - B)_{uo}}, kept sparse.
#'
#' @param IminusB Sparse \eqn{I - B}, from \code{\link{get_dsem_matrices}}.
#' @param dsem_cells Output of \code{\link{get_dsem_cells}}.
#'
#' @return A sparse matrix with one row per solved cell and one column per cell with an
#'   innovation, or \code{NULL} when no cells are solved.
#'
#' @keywords internal
get_dsem_solve_mat = function(IminusB,
                         dsem_cells) {

  if(length(dsem_cells$unobs_idx) == 0) return(NULL) # nothing solved out, so nothing to do
  unobs = dsem_cells$unobs_idx
  obs = dsem_cells$obs_idx
  into_solved = IminusB[unobs,obs,drop = FALSE] # arrows into a solved cell from a cell that keeps an innovation

  # no arrow between two solved cells, so their block of I - B is the identity and there is nothing to invert
  if(isTRUE(dsem_cells$solve_uu_identity)) return(into_solved)

  return(solve(IminusB[unobs,unobs,drop = FALSE]) %*% into_solved) # solve to get those cells

} # end function

#' Set the solved dsem cells from the cells with an innovation
#'
#' @param x_grid Grid values \code{[year x series]}.
#' @param mu_grid Series means \code{[year x series]}.
#' @param solve_mat Output of \code{\link{get_dsem_solve_mat}}.
#' @param dsem_cells Output of \code{\link{get_dsem_cells}}.
#'
#' @return \code{x_grid} with every solved cell set.
#'
#' @keywords internal
set_dsem_solved_cells = function(x_grid,
                              mu_grid,
                              solve_mat,
                              dsem_cells) {
  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")
  off_mean = as.vector(x_grid - mu_grid)[dsem_cells$obs_idx] # how far the cells with an innovation sit off their means
  x_grid[dsem_cells$unobs_idx] = as.vector(mu_grid)[dsem_cells$unobs_idx] - as.vector(solve_mat %*% off_mean)
  return(x_grid)

} # end function

#' Get the precision matrix of the dsem cells with an innovation
#'
#' With no solved cells this is \eqn{(I - B)^{T} V^{-1} (I - B)}. When a series has an sd
#' of zero, the solved cells are substituted into the other rows, giving
#' \eqn{S^{T} V_{oo}^{-1} S} with
#' \eqn{S = (I - B)_{oo} - (I - B)_{ou}(I - B)_{uu}^{-1}(I - B)_{uo}}.
#'
#' @param IminusB Sparse \eqn{I - B}, from \code{\link{get_dsem_matrices}}.
#' @param parts The rest of the output of \code{\link{get_dsem_matrices}} (\eqn{V^{-1}},
#'   \eqn{V} or the sds).
#' @param solve_mat Output of \code{\link{get_dsem_solve_mat}}.
#' @param dsem_cells Output of \code{\link{get_dsem_cells}}.
#'
#' @return A sparse precision matrix over the cells with an innovation.
#'
#' @keywords internal
get_dsem_Q_oo = function(IminusB,
                         parts,
                         solve_mat,
                         dsem_cells) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  obs = dsem_cells$obs_idx

  # nothing solved out, so every cell keeps its innovation and the precision stays sparse throughout
  if(length(dsem_cells$unobs_idx) == 0) return(Matrix::t(IminusB) %*% parts$Vinv %*% IminusB)

  # otherwise substitute out the cells with no innovation, sparse at every step
  S = IminusB[obs,obs,drop = FALSE]

  # a solved cell that feeds a cell with an innovation adds what reaches it
  has_ou = is.null(dsem_cells$solve_has_ou) || dsem_cells$solve_has_ou
  if(has_ou) S = S - IminusB[obs,dsem_cells$unobs_idx,drop = FALSE] %*% solve_mat

  # the innovation covariance here is V_oo + C V_uo + V_ou t(C), the two cross terms covering a
  # covariance line onto a solved cell. read_dsem_arrows refuses that line, so they are always zero
  if(is.null(parts$sd_cell)) {

    Vinv_oo = solve(parts$V[obs,obs,drop = FALSE]) # stays sparse outside the series a covariance line ties

  } else {

    Vinv_oo = RTMB::AD(Matrix::sparseMatrix(i = seq_along(obs), j = seq_along(obs), x = 1))
    Vinv_oo@x = RTMB::AD(1 / parts$sd_cell[obs]^2) # independent innovations, so a diagonal

  } # end if covariance lines

  return(Matrix::t(S) %*% Vinv_oo %*% S)

} # end function

#' Assemble the dsem grid
#'
#' Builds the dsem matrices, shifts the means by a first-year offset, and sets the cells of
#' a series with an sd of zero from the cells with an innovation.
#'
#' @inheritParams get_dsem_matrices
#' @param mu_grid Series means \code{[year x series]}.
#' @param delta0 First-year offset for each series (default = \code{NULL}).
#'
#' @return A list with \code{x_grid} (solved cells set), \code{mu_grid} (offsets added),
#'   \code{parts} and \code{solve_mat}.
#'
#' @keywords internal
get_dsem_grid = function(dsem_beta,
                             ln_dsem_sd,
                             x_grid,
                             mu_grid,
                             dsem_model,
                             dsem_cells,
                             delta0 = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # get dimensions
  n_grid_yrs = nrow(x_grid)
  any_project = length(dsem_cells$unobs_idx) > 0 # figure out which ones need projecting

  # a solved series never sets the coefficient on an arrow, so I - B is built from the grid as it stands
  parts = get_dsem_matrices(dsem_beta, ln_dsem_sd, dsem_model, dsem_cells, x_grid,
                            need_Vinv = !any_project, # a solved cell makes V singular, so its block is inverted instead
                            need_V = any_project && dsem_cells$has_cov)

  # an offset in the first year of each series (via delta 0), propagated through all the paths
  if(!is.null(delta0)) {
    delta_cell = rep(0, dsem_cells$n_cells)
    delta_cell[(seq_along(delta0) - 1) * n_grid_yrs + 1] = delta0
    mu_grid = mu_grid + matrix(as.vector(solve(parts$IminusB, delta_cell)), n_grid_yrs, ncol(x_grid))
  }

  # every route hands back the state, whatever the parameters happen to mean, so the objective and the
  # observation densities downstream read one grid
  solve_mat = get_dsem_solve_mat(parts$IminusB, dsem_cells)
  if(any_project) x_grid = set_dsem_solved_cells(x_grid, mu_grid, solve_mat, dsem_cells)

  return(list(x_grid = x_grid, mu_grid = mu_grid, parts = parts, solve_mat = solve_mat))

} # end function

#' Negative log density of the dsem grid
#'
#' The grid is multivariate normal with mean \eqn{\mu} and precision
#' \eqn{Q = (I - B)^{T} V^{-1} (I - B)}, evaluated with \code{RTMB::dgmrf}. When a series
#' has an sd of zero, its cells are solved from the others and the density is on the
#' remaining cells, with the precision from \code{\link{get_dsem_Q_oo}}.
#'
#' @param dsem_beta Estimated path and covariance coefficients, one per line.
#' @param ln_dsem_sd Estimated sds, one per sd line, log scale.
#' @param x_grid Grid values \code{[year x series]}.
#' @param mu_grid Series means \code{[year x series]}: the covariate mean, zero for a
#'   deviation series, and the log deterministic prediction for a numbers at age series.
#' @param dsem_model Output of \code{\link{read_dsem_arrows}}.
#' @param dsem_cells Output of \code{\link{get_dsem_cells}}.
#' @param delta0 First-year offset for each series (default = \code{NULL}).
#' @param grid Output of \code{\link{get_dsem_grid}} for this call, if already computed
#'   (default = \code{NULL}).
#'
#' @return Negative log density (scalar).
#'
#' @keywords internal
get_dsem_nLL = function(dsem_beta,
                        ln_dsem_sd,
                        x_grid,
                        mu_grid,
                        dsem_model,
                        dsem_cells,
                        delta0 = NULL,
                        grid = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # the projection is the same one a caller may already have taken, so reuse it when handed over
  if(is.null(grid)) grid = get_dsem_grid(dsem_beta, ln_dsem_sd, x_grid, mu_grid, dsem_model, dsem_cells, delta0 = delta0)
  obs = dsem_cells$obs_idx # figure out which ones are observed

  # the density is on the cells that keep an innovation, through their precision
  Q_oo = get_dsem_Q_oo(grid$parts$IminusB, grid$parts, grid$solve_mat, dsem_cells)
  dsem_nLL = -RTMB::dgmrf(as.vector(grid$x_grid)[obs], mu = as.vector(grid$mu_grid)[obs], Q = Q_oo, log = TRUE)

  return(dsem_nLL)

} # end function

#' Mean of a dsem covariate observation
#'
#' Applies the inverse link to the grid cells.
#'
#' @param x Grid cells, on the link scale.
#' @param link Link function. Options:
#'   \itemize{
#'     \item \code{0}: Identity
#'     \item \code{1}: Log
#'     \item \code{2}: Logit
#'     \item \code{3}: Complementary log-log
#'   }
#'
#' @return The mean of the observation, on the observed scale.
#'
#' @keywords internal
get_dsem_cov_mean = function(x,
                             link) {

  if(link == 1) return(exp(x)) # log
  if(link == 2) return(1 / (1 + exp(-x))) # logit
  if(link == 3) return(1 - exp(-exp(x))) # cloglog

  return(x) # identity

} # end function

#' Pack dsem covariate observations for OSA residuals
#'
#' Collects the observed cells of every covariate observed with error into one vector per
#' family type, so they can be passed to \code{\link[RTMB]{OBS}}. Families are packed
#' separately because \code{oneStepPredict} uses one support and range for all observations
#' in a call.
#'
#' @param dsem_cov_obs Covariate observations \code{[grid year x covariate]}, \code{NA} in
#'   years a covariate is not observed.
#' @param dsem_cov_family Family code of each covariate.
#' @param family Family type to pack (default = \code{"continuous"}). Options:
#'   \itemize{
#'     \item \code{"continuous"}: Normal, gamma, normal with a fixed sd, and lognormal
#'     \item \code{"bernoulli"}: Bernoulli
#'     \item \code{"poisson"}: Poisson
#'     \item \code{"tweedie"}: Tweedie
#'   }
#'
#' @return A list with \code{vec} (the observations) and \code{map} (the grid year and
#'   covariate of each), or \code{NULL} when no covariate is in the requested family type.
#'
#' @keywords internal
pack_dsem_cov_osa = function(dsem_cov_obs,
                             dsem_cov_family,
                             family = "continuous") {

  # each family whose observations need their own support out of oneStepPredict is packed on its own
  in_family = switch(family, bernoulli = 2, poisson = 3, tweedie = 7, continuous = c(1, 4, 5, 6), NULL)

  if(is.null(in_family)) {
    stop("`family` must be 'continuous', 'bernoulli', 'poisson' or 'tweedie'.")
  }

  use_mat = !is.na(dsem_cov_obs) # the years each covariate is observed in
  use_mat[,!dsem_cov_family %in% in_family] = FALSE # a covariate of another kind sits in another vector

  if(!any(use_mat)) return(NULL) # no covariate of this kind to compute a residual for

  # column major, so the covariates run in order and each one's observed years ascend
  cell = which(use_mat)
  map = arrayInd(cell, dim(use_mat))
  colnames(map) = c("grid_yr", "cov")

  list(vec = dsem_cov_obs[cell], map = map)

} # end function

#' Negative log likelihood of dsem covariate observations
#'
#' The grid cells are passed through the inverse link to get the mean, and the family's
#' density is evaluated about that mean.
#'
#' @param y Observed values (no \code{NA}).
#' @param x Grid cells in the observed years, on the link scale.
#' @param family Observation family. Options:
#'   \itemize{
#'     \item \code{0}: Fixed, no density
#'     \item \code{1}: Normal, estimated sd
#'     \item \code{2}: Bernoulli
#'     \item \code{3}: Poisson
#'     \item \code{4}: Gamma, with shape \eqn{1/CV^2}
#'     \item \code{5}: Normal, known sd for each observation (\code{fixed_sd})
#'     \item \code{6}: Lognormal, with the mean as its median
#'     \item \code{7}: Tweedie
#'   }
#' @param link Link code, as in \code{\link{get_dsem_cov_mean}}.
#' @param obs_sd Observation sd (normal), CV (gamma), log-scale sd (lognormal) or
#'   dispersion (Tweedie). Unused otherwise.
#' @param tweedie_p Tweedie power, in (1, 2). Unused otherwise.
#' @param fixed_sd Known sd of each observation, for family \code{5} (default = \code{NULL}).
#' @param keep OSA residual indicator for each observation (default = \code{1}, every
#'   observation used). Zero for observations not yet reached by one-step-ahead residuals.
#'
#' @return Negative log likelihood (scalar).
#'
#' @keywords internal
get_dsem_obs_nLL = function(y,
                            x,
                            family,
                            link,
                            obs_sd,
                            tweedie_p,
                            fixed_sd = NULL,
                            keep = 1) {

  mu = get_dsem_cov_mean(x, link) # get link fxn

  if(family == 1) return(-sum(keep * RTMB::dnorm(y, mu, obs_sd, TRUE))) # normal
  if(family == 2) return(-sum(keep * RTMB::dbinom(y, 1, mu, TRUE))) # bernoulli
  if(family == 3) return(-sum(keep * RTMB::dpois(y, mu, TRUE))) # poisson
  if(family == 4) return(-sum(keep * RTMB::dgamma(y, shape = 1 / obs_sd^2, scale = mu * obs_sd^2, log = TRUE))) # gamma, obs_sd the CV
  if(family == 5) return(-sum(keep * RTMB::dnorm(y, mu, fixed_sd, TRUE))) # normal with a known sd per observation
  if(family == 6) return(-sum(keep * RTMB::dlnorm(y, log(mu), obs_sd, TRUE))) # lognormal
  if(family == 7) return(-sum(keep * RTMB::dtweedie(y, mu, obs_sd, tweedie_p, TRUE))) # tweedie

  return(0) # fixed values have no density

} # end function
