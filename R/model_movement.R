# Stage 2 of 3: objective function
#
# Turns movement parameters into the movement arrays the dynamics use, for both the unstructured and
# the continuous time parameterizations. Two helpers are shared with setup_movement.R.

#' Names for the CTMC generator bound forms
#'
#' @param x The \code{ctmc_diffusion_bounds} value, as a code (\code{0}, \code{1},
#'   \code{2} or \code{3}) or the matching name (\code{"none"}, \code{"softplus"},
#'   \code{"upwind"} or \code{"sg"}).
#'
#' @return Name of the form, or \code{NA} if \code{x} is not one of the allowed values.
#'
#' @keywords internal
get_ctmc_bound_form <- function(x) {
  forms <- c("none", "softplus", "upwind", "sg") # codes 0, 1, 2 and 3 in this order
  if(is.numeric(x) && length(x) == 1 && x %in% (seq_along(forms) - 1)) return(forms[x + 1])
  if(is.character(x) && length(x) == 1 && x %in% forms) return(x)
  NA
}

#' Get design matrices for CTMC movement
#'
#' Builds the design matrices for the diffusion and preference parts of a continuous time
#' Markov chain (CTMC) movement model from their formulas.
#'
#' @param data A \code{data.frame} of the CTMC covariates, including every variable in
#'   \code{diffusion_formula} and \code{preference_formula}.
#' @param preference_formula Formula for the linear predictor of movement preference
#'   (taxis).
#' @param diffusion_formula Formula for the linear predictor of diffusion rates.
#'
#' @return A list with
#' \describe{
#'   \item{\code{n_theta}}{Number of diffusion parameters (columns of \code{X_zk})}
#'   \item{\code{n_gamma}}{Number of preference parameters (columns of \code{W_zk})}
#'   \item{\code{X_zk}}{Diffusion design matrix}
#'   \item{\code{W_zk}}{Preference (taxis) design matrix}
#' }
#'
#' @keywords internal
get_movement_dp_design_matrix <- function(data,
                                          preference_formula,
                                          diffusion_formula
) {
  X_zk = stats::model.matrix(diffusion_formula, data) # diffusion design matrix
  W_zk = stats::model.matrix(preference_formula, data) # preference design matrix
  return(list(
    n_theta = ncol(X_zk),
    n_gamma = ncol(W_zk),
    X_zk = X_zk,
    W_zk = W_zk
  ))
}

#' Construct movement matrices for unstructured or CTMC movement
#'
#' Computes movement under unstructured (multinomial logit) movement, a continuous time
#' Markov chain (CTMC), or a fixed matrix, and the movement penalty. Fixed movement uses
#' \code{Fixed_Movement} as given, unstructured movement takes a softmax of
#' \code{move_pars + move_devs}, and CTMC movement builds a generator \eqn{Q} from its
#' diffusion and taxis parts and exponentiates it with \code{\link{mat_exp}}. Under CTMC
#' movement, the covariates are taken from year \code{n_yrs} at most, so movement stays at
#' its last historical value through the projection unless \code{ctmc_move_dat} has rows
#' for the projection years.
#'
#' @param move_type Movement type: \code{0} = unstructured, \code{1} = CTMC.
#' @param do_recruits_move Whether recruits (age 1) move: \code{0} = no, \code{1} = yes.
#' @param n_pop,n_regions,n_ages,n_sexes,n_seas Model dimensions.
#' @param n_yrs Number of historical years.
#' @param n_proj_yrs_devs Number of projected years, which extend the year dimension of
#'   the movement array past \code{n_yrs}.
#' @param move_pars Unstructured movement parameters \code{[n_pop x n_regions (from) x
#'   (n_regions - 1) x n_yrs x n_seas x n_ages x n_sexes]}, where the third dimension is
#'   the destinations other than the reference region. Not used under CTMC or fixed
#'   movement.
#' @param move_devs Movement deviations
#'   \code{[n_pop x n_regions x n_dest x n_yrs x n_seas x n_ages x n_sexes]}, indexed on
#'   the actual (possibly projected) year. Under unstructured movement, \code{n_dest} is
#'   the destinations other than the reference region and the deviations are added on the
#'   logit scale. Under CTMC movement, \code{n_dest} is one and the deviations are added
#'   to each region's preference.
#' @param use_fixed_movement Whether movement is estimated (\code{0}) or taken from
#'   \code{Fixed_Movement} (\code{1}).
#' @param Fixed_Movement Fixed movement \code{[n_pop x n_regions (from) x n_regions (to) x
#'   n_yrs x n_seas x n_ages x n_sexes]} (default = \code{NULL}). Used when
#'   \code{use_fixed_movement = 1}.
#' @param ctmc_move_dat Data frame of CTMC covariates, with columns \code{pop},
#'   \code{regions}, \code{years}, \code{seas}, \code{ages}, \code{sexes} and any
#'   covariate in the formulas (default = \code{NULL}). Required under
#'   \code{move_type = 1}.
#' @param preference_formula,diffusion_formula Formulas for the preference (taxis) and
#'   diffusion covariates (default = \code{NULL}). Required under \code{move_type = 1}.
#' @param log_move_diffusion_pars Diffusion parameters (\eqn{\theta_k}) on the log scale,
#'   used as \code{exp(2 * log_theta)}. Required under \code{move_type = 1}.
#' @param move_preference_pars Preference (taxis) parameters (\eqn{\gamma_k}) on the
#'   natural scale. Required under \code{move_type = 1}.
#' @param area_r Region areas \code{[n_regions]}, which scale the diffusion rates.
#'   Required under \code{move_type = 1}.
#' @param adjacency_mat Adjacency matrix \code{[n_regions x n_regions]}, \code{1} for
#'   adjacent regions and \code{0} otherwise. Required under \code{move_type = 1}.
#' @param ctmc_diffusion_bounds How the off-diagonal generator entries are kept
#'   non-negative, with \eqn{d = \gamma_i - \gamma_j} the preference gradient along the
#'   edge from \eqn{j} to \eqn{i} and \eqn{\theta_j} the diffusion rate out of \eqn{j}.
#'   Options:
#'   \itemize{
#'     \item \code{"none"} (\code{0}): \eqn{q = \theta_j + d}, only valid where diffusion
#'       is larger than taxis everywhere
#'     \item \code{"softplus"} (\code{1}): A softplus of \eqn{\theta_j + d} with width
#'       \code{ctmc_diffusion_eps}. An edge where taxis cancels diffusion has a floor of
#'       \code{eps * log(2)}, so the width is also a minimum exchange rate
#'     \item \code{"upwind"} (\code{2}): \eqn{q = \theta_j + \max(d, 0)}, which keeps all
#'       of the diffusion and adds only the downhill half of the taxis
#'     \item \code{"sg"} (\code{3}): Scharfetter-Gummel,
#'       \eqn{q = \theta_j B(-d / \theta_j)} with \eqn{B(x) = x / (e^x - 1)}, which is
#'       positive and smooth everywhere, close to \eqn{\theta_j + d / 2} when
#'       \eqn{d / \theta_j} is small and to upwind when it is large
#'   }
#'   Every form is only evaluated on adjacent regions, so non-adjacent entries stay zero.
#' @param ctmc_diffusion_eps Width of the softplus under
#'   \code{ctmc_diffusion_bounds = "softplus"} (default = \code{0.1}).
#' @param seasdur Season durations \code{[n_seas]}, summing to 1, used to scale the
#'   generator when \code{ctmc_scale_by_seasdur = 1} (default = \code{rep(1, n_seas)}).
#' @param ctmc_scale_by_seasdur Whether the generator is an annual rate scaled by
#'   \code{seasdur[s]} each season (\code{1}) or a rate per season (\code{0})
#'   (default = \code{0}). Only matters under \code{move_type = 1} with \code{n_seas > 1}.
#'   Note that \code{\link{Setup_Mod_Movement}} sets \code{1} by default.
#' @param expm_nsub How the generator is exponentiated (default = \code{0}): \code{0} uses
#'   \code{Matrix::expm}, and \eqn{n \ge 1} uses the implicit backward Euler form
#'   \eqn{(I - Q\Delta/n)^{-n}}, which is cheaper to differentiate but first order. See
#'   \code{\link{mat_exp}}.
#'
#' @return A list with
#' \describe{
#'   \item{\code{Movement}}{Movement \code{[n_pop x n_regions (from) x n_regions (to) x
#'     n_yrs x n_seas x n_ages x n_sexes]}}
#'   \item{\code{Mrate}}{The generator \eqn{Q} with the same dimensions, only filled under
#'     estimated CTMC movement. It is not scaled by season duration, so
#'     \code{seasdur[seas]} is applied where it is combined with mortality (see
#'     \code{build_seas_operator})}
#'   \item{\code{move_pen}}{The movement penalty. Under CTMC movement this is
#'     \eqn{\sum_k \gamma_k^2}, a ridge penalty on the preference parameters, which fixes
#'     their otherwise unidentified level and spread. Zero otherwise}
#' }
#'
#' @details
#' Under CTMC movement, a deviation is added to its own region's preference,
#' \eqn{h_r + \epsilon_r}, before the gradient \eqn{d = h_i - h_j} is taken along each
#' edge. One deviation then changes every edge of that region, raising the rates into it
#' and lowering the rates out of it. Since only differences enter the generator, adding a
#' constant to every region's deviation leaves movement unchanged, and the level is set
#' only by the process error penalty.
#'
#' @keywords internal
Get_Movement <- function(move_type,
                         do_recruits_move,
                         n_pop,
                         n_regions,
                         n_yrs,
                         n_proj_yrs_devs,
                         n_ages,
                         n_sexes,
                         n_seas,
                         move_pars,
                         move_devs,
                         use_fixed_movement,
                         Fixed_Movement = NULL,
                         ctmc_move_dat = NULL,
                         preference_formula = NULL,
                         diffusion_formula = NULL,
                         log_move_diffusion_pars,
                         move_preference_pars,
                         area_r,
                         adjacency_mat,
                         ctmc_diffusion_bounds,
                         ctmc_diffusion_eps = 0.1,
                         seasdur = rep(1, n_seas),
                         ctmc_scale_by_seasdur = 0,
                         expm_nsub = 0
) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  move_pen = 0 # initialize movement penalty if used
  Mrate = NULL # initialize for non-CTMC cases

  dims = list(pop = 1:n_pop,
              from = 1:n_regions,
              to = 1:n_regions,
              years = 1:(n_yrs + n_proj_yrs_devs),
              seas = 1:n_seas,
              ages = 1:n_ages,
              sexes = 1:n_sexes)

  # use fixed movement matrix
  if(use_fixed_movement == 1) {
    Movement = array(Fixed_Movement, dim = sapply(dims, length), dimnames = dims)
  } else if(move_type == 0) { # Unstructured markov movement

    Movement = array(0, dim = sapply(dims, length), dimnames = dims)
    n_move_yrs = n_yrs + n_proj_yrs_devs

    for(p in 1:n_pop) {
      for(r in 1:n_regions) {
        for(y in 1:n_move_yrs) {

          ypar = min(y, n_yrs) # projection years reuse the terminal year's parameters

          # movement out of this origin region in this year (container)
          move_pry = array(0, dim = c(n_regions, n_seas, n_ages, n_sexes))

          for(seas in 1:n_seas) {
            for(a in 1:n_ages) {
              for(s in 1:n_sexes) {

                # the reference region (1) sits at 0 and the remaining regions follow it
                move_tmp = c(0, move_pars[p,r,,ypar,seas,a,s] + move_devs[p,r,,y,seas,a,s])
                move_pry[,seas,a,s] = exp(move_tmp) / sum(exp(move_tmp)) # multinomial logit transform estimated movement

              } # end s loop
            } # end a loop
          } # end seas loop

          Movement[p,r,,y,,,] = move_pry

        } # end y loop
      } # end r loop
    } # end p loop

  } else if(move_type == 1) { # continuous markov chain movement with projection support

    # the deviations sit on a region's preference, one per region, so an array built for the
    # unstructured model would give every region its first destination's deviation
    if(dim(move_devs)[3] != 1) stop("move_devs has ", dim(move_devs)[3], " destinations, and CTMC movement holds its deviations on each region's preference, so that axis must be 1. Rebuild the inputs with Setup_Mod_Movement.")

    # set up dimensions of movement matrix
    Mrate = Movement = array(0, dim = sapply(dims, length),  dimnames = dims)
    loop = expand.grid(dims[-(2:3)]) # get pop, year, age, and sexes to loop through
    if(do_recruits_move == 0) loop = loop[-which(loop$ages == 1),] # remove age 1, if recruits don't move

    # ctmc_move_dat holds one row per pop, region, year, season, age and sex, so rows are found
    # by position. the year axis is sized to the covariates, which may include projection years
    ctmc_key = sapply(c('pop','regions','years','seas','ages','sexes'), function(v) as.integer(ctmc_move_dat[,v])) # convert ctmc dataframe to matrix
    ctmc_row = array(NA, dim = pmax(c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes), apply(ctmc_key, 2, max))) # pmax to get projection year if there are any
    ctmc_row[ctmc_key] = seq_len(nrow(ctmc_move_dat))

    # setup design matrix
    design_mat = get_movement_dp_design_matrix(ctmc_move_dat, preference_formula, diffusion_formula)
    X_zk = design_mat$X_zk # diffusion
    W_zk = design_mat$W_zk # preference

    # diffusion rate from each region
    theta_k = exp(2 * log_move_diffusion_pars) # get diffusion parameter
    theta_z = (X_zk %*% theta_k)[,1] # multiply diffusion parameter by design matrix
    theta_z = theta_z / area_r[ctmc_move_dat[,'regions']]  # scale diffusion matrix by area

    # preference for each region. a formula with no terms (~ 0) gives a zero-column design matrix,
    # which is how pure diffusion is requested, so treat it as zero preference everywhere
    gamma_k = move_preference_pars # get preference parameters
    if(design_mat$n_gamma == 0) gamma_z = rep(0, nrow(ctmc_move_dat))
    else gamma_z = (W_zk %*% gamma_k)[,1] # multiply preference parameters by design matrix

    # ridge on the preference coefficients, applied once; pins both level and spread
    move_pen = move_pen + sum(gamma_k^2)

    # the movement edges, as the destination and origin pairs the adjacency allows. a pair that is not
    # an edge stays exactly zero
    bound_form = get_ctmc_bound_form(ctmc_diffusion_bounds)
    edge_ij = which(adjacency_mat == 1 & diag(1, n_regions) == 0, arr.ind = TRUE)
    edge_to = edge_ij[,1] # destination region
    edge_from = edge_ij[,2] # origin region
    edge_lin = edge_to + (edge_from - 1) * n_regions # linear index into [dest, origin]

    # Make instantaneous diffusion rate matrix
    for(index in seq_len(nrow(loop))){

      # stratum indices. Deviations always use the actual year
      pop_idx = loop$pop[index]
      y_idx = loop$years[index]
      seas_idx = loop$seas[index]
      a_idx = loop$ages[index]
      s_idx = loop$sexes[index]

      # Cap year spline look up parameters at n_yrs
      y_lookup = min(y_idx, n_yrs)

      # rows of ctmc_move_dat holding this stratum, one per region in region order
      which_index = ctmc_row[cbind(pop_idx, 1:n_regions, y_lookup, seas_idx, a_idx, s_idx)]

      # deviations shift a region's own preference, so one moves every edge that touches that region
      pref_s = gamma_z[which_index] + move_devs[pop_idx,,1,y_idx,seas_idx,a_idx,s_idx] # get corresponding gammas
      theta_base = theta_z[which_index] # get corresponding thetas

      d_e = pref_s[edge_to] - pref_s[edge_from]
      t_e = theta_base[edge_from]

      # edge flows, kept non-negative
      if(bound_form == "none") q_e = t_e + d_e
      if(bound_form == "softplus") {
        u_e = t_e + d_e
        eps = ctmc_diffusion_eps # softplus width; softplus(0) = eps * log(2)
        q_e = (u_e + abs(u_e)) / 2 + eps * log1p(exp(-abs(u_e) / eps))   # log1p: a small flow stays positive instead of rounding to 0
      }

      # discontinuous Galerkin (upwind) flux
      if(bound_form == "upwind") q_e = t_e + (d_e + abs(d_e)) / 2

      # Scharfetter-Gummel flux, theta * B(-pe) with pe the edge's Peclet number d / theta, written as y / 2 * coth(y / 2) + pe / 2
      # with y = |pe| kept off 0 so it has a derivative where taxis vanishes, and exp(-y) so it does not overflow at large pe
      if(bound_form == "sg") {
        pe_e = d_e / t_e
        y_e = sqrt(pe_e^2 + 1e-12)
        q_e = t_e * ((y_e + pe_e) / 2 + y_e * exp(-y_e) / (1 - exp(-y_e)))
      }

      # distribute the edge flows back and conserve abundance
      Q_ss = adjacency_mat * 0
      Q_ss[edge_lin] = q_e
      diag(Q_ss) = -1 * Matrix::colSums(Q_ss) # diag to enforce sum to 0
      Q_ss = as(Q_ss, "sparseMatrix") # force sparse

      # Time units for turning the generator into fractions.
      dur = if(ctmc_scale_by_seasdur == 1) seasdur[seas_idx] else 1
      M_ss = mat_exp(Q_ss * dur, expm_nsub) # turn rate matrix into fractions

      # populate matrices
      Movement[pop_idx,,,y_idx,seas_idx,a_idx,s_idx] = t(M_ss)
      Mrate[pop_idx,,,y_idx,seas_idx,a_idx,s_idx] = t(as.matrix(Q_ss))

    } # end index loop
  }

  return(list(Movement = Movement, Mrate = Mrate, move_pen = move_pen))
}
