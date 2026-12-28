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
  return(NA)
} # end function

#' Get design matrices for CTMC movement
#'
#' Builds the design matrices for the diffusion and preference parts of a continuous time
#' Markov chain (CTMC) movement model from their formulas.
#'
#' @param data A \code{data.frame} of the CTMC covariates, including every variable in
#'   \code{diffusion_formula} and \code{preference_formula}. When it has rows for projected
#'   years, \code{model_year} is each row's own year and \code{years} is at most the last
#'   fitted year.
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

  # spline knots and the like come from the fitted years, so covariates for projected years do not change the fit
  fitted = if(is.null(data$model_year)) data else data[data$model_year == data$years,]
  X_zk = stats::model.matrix(stats::terms(stats::model.frame(diffusion_formula, fitted)), data) # diffusion design matrix
  W_zk = stats::model.matrix(stats::terms(stats::model.frame(preference_formula, fitted)), data) # preference design matrix
  return(list(
    n_theta = ncol(X_zk),
    n_gamma = ncol(W_zk),
    X_zk = X_zk,
    W_zk = W_zk
  ))

} # end function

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
#' @param log_move_diffusion_pars Diffusion parameters on the log scale. Each row's diffusion
#'   is \code{exp(2 * X \%*\% log_move_diffusion_pars)}, with \code{X} the
#'   \code{diffusion_formula}'s design matrix (with \code{~ 1} or one factor, a row's
#'   \code{exp(2 * par)}). Required under \code{move_type = 1}.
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
#' @param move_step_dat Seasons split into steps, from \code{\link{make_move_steps}}
#'   (default = \code{NULL}, none). \code{ctmc_move_dat} then holds a row for each step, and
#'   each step gets its own generator.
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
#'   \item{\code{move_steps}}{The steps' seasons (\code{seas}) and shares of their season (\code{len}), and
#'     each step's generator (\code{Mrate}, \code{[n_pop x n_regions (from) x n_regions (to) x n_yrs x n_steps x
#'     n_ages x n_sexes]}). Without \code{move_step_dat} each season is one step at \code{Mrate}; with it,
#'     \code{Movement} is the product of a season's steps in order, and \code{Mrate} their average over the season}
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
                         expm_nsub = 0,
                         move_step_dat = NULL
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

  # use fixed movement matrix, where projected years keep the last year's movement
  if(use_fixed_movement == 1) {
    fixed_dims = replace(sapply(dims, length), 4, n_yrs)
    Movement = array(Fixed_Movement, dim = fixed_dims)[,,,pmin(dims$years, n_yrs),,,,drop = FALSE]
    dimnames(Movement) = dims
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

    # ctmc_move_dat holds one row per pop, region, year, season (or step), age and sex, so rows are found
    # by position. the year axis is sized to the covariates, which may include projection years
    has_steps = !is.null(move_step_dat) # seasons split into steps, each with its own rows
    if(!has_steps && "step" %in% names(ctmc_move_dat)) stop("ctmc_move_dat has a step column but move_step_dat is missing. Pass the data's move_step_dat.")
    n_time = if(has_steps) nrow(move_step_dat) else n_seas
    time_col = if(has_steps) 'step' else 'seas'

    # convert ctmc dataframe to matrix. bound together rather than filled in, since filling in makes it an AD object
    year_col = if('model_year' %in% names(ctmc_move_dat)) 'model_year' else 'years' # each row's own year, when some are projected
    ctmc_key = cbind(
      as.integer(ctmc_move_dat[,'pop']),
      as.integer(ctmc_move_dat[,'regions']),
      as.integer(ctmc_move_dat[,year_col]),
      as.integer(ctmc_move_dat[,time_col]), # season, or step if seasons are split
      as.integer(ctmc_move_dat[,'ages']),
      as.integer(ctmc_move_dat[,'sexes'])
    )
    ctmc_row = array(NA, dim = pmax(c(n_pop, n_regions, n_yrs, n_time, n_ages, n_sexes), apply(ctmc_key, 2, max))) # pmax to get projection year if there are any
    ctmc_row[ctmc_key] = seq_len(nrow(ctmc_move_dat))
    if(has_steps) {
      step_dims = c(dims[1:4], list(steps = seq_len(n_time)), dims[6:7]) # as Mrate, with the steps in place of the seasons
      Mrate_step = array(0, dim = sapply(step_dims, length), dimnames = step_dims) # each step's rates
    }

    # setup design matrix
    design_mat = get_movement_dp_design_matrix(ctmc_move_dat, preference_formula, diffusion_formula)
    X_zk = design_mat$X_zk # diffusion
    W_zk = design_mat$W_zk # preference

    # diffusion rate from each region
    # on the log scale, so any covariate keeps it positive; with ~ 1 or one factor each row is one parameter's exp(2 * par)
    theta_z = exp(2 * (X_zk %*% log_move_diffusion_pars)[,1])
    theta_z = theta_z / area_r[ctmc_move_dat[,'regions']]  # scale diffusion matrix by area

    # preference for each region. a formula with no terms (~ 0) gives a zero-column design matrix,
    # which is how pure diffusion is requested, so treat it as zero preference everywhere
    gamma_k = move_preference_pars # get preference parameters
    if(design_mat$n_gamma == 0) {
      gamma_z = rep(0, nrow(ctmc_move_dat))
    } else {
      gamma_z = (W_zk %*% gamma_k)[,1] # multiply preference parameters by design matrix
    }

    # ridge on the preference coefficients, applied once; pins both level and spread
    move_pen = move_pen + sum(gamma_k^2)

    # the movement edges, as the destination and origin pairs the adjacency allows. a pair that is not
    # an edge stays exactly zero
    bound_form = get_ctmc_bound_form(ctmc_diffusion_bounds)
    edge_ij = which(adjacency_mat == 1 & diag(1, n_regions) == 0, arr.ind = TRUE)
    edge_to = edge_ij[,1] # destination region
    edge_from = edge_ij[,2] # origin region
    edge_lin = edge_to + (edge_from - 1) * n_regions # linear index into [dest, origin]

    # the generator from one stratum's rows of ctmc_move_dat (one per region, in region order), with
    # each region's preference shifted by its deviation. indexed [destination, origin]
    stratum_generator = function(which_index, pref_dev) {

      # deviations shift a region's own preference, so one moves every edge that touches that region
      pref_s = gamma_z[which_index] + pref_dev # get corresponding gammas
      theta_base = theta_z[which_index] # get corresponding thetas

      d_e = pref_s[edge_to] - pref_s[edge_from]
      t_e = theta_base[edge_from]

      # edge flows, kept non-negative
      if(bound_form == "none") q_e = t_e + d_e
      if(bound_form == "softplus") {
        u_e = t_e + d_e
        eps = ctmc_diffusion_eps # softplus width; softplus(0) = eps * log(2)
        q_e = (u_e + abs(u_e)) / 2 + eps * log1p(exp(-abs(u_e) / eps))   # log1p, so a small flow stays positive instead of rounding to 0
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
      return(Q_ss) # dense, since making it sparse takes longer than the exponential
    }

    # Make instantaneous diffusion rate matrix
    for(index in seq_len(nrow(loop))){

      # stratum indices. Deviations always use the actual year
      pop_idx = loop$pop[index]
      y_idx = loop$years[index]
      seas_idx = loop$seas[index]
      a_idx = loop$ages[index]
      s_idx = loop$sexes[index]

      # a year past the covariates takes the last year given
      y_lookup = min(y_idx, dim(ctmc_row)[3])
      pref_dev = move_devs[pop_idx,,1,y_idx,seas_idx,a_idx,s_idx] # each region's deviation this season

      # Time units for turning the generator into fractions.
      dur = if(ctmc_scale_by_seasdur == 1) seasdur[seas_idx] else 1

      if(!has_steps) {
        # one generator for the season, from the rows holding this stratum
        Q_ss = stratum_generator(ctmc_row[cbind(pop_idx, 1:n_regions, y_lookup, seas_idx, a_idx, s_idx)], pref_dev)
        M_ss = mat_exp(Q_ss * dur, expm_nsub) # turn rate matrix into fractions

        # populate matrices
        Movement[pop_idx,,,y_idx,seas_idx,a_idx,s_idx] = t(M_ss)
        Mrate[pop_idx,,,y_idx,seas_idx,a_idx,s_idx] = t(as.matrix(Q_ss))
      } else {
        # the season's steps in order, each with its own generator. the season's movement is their product,
        # and Mrate their average over the season
        M_seas = diag(n_regions)
        Q_avg = matrix(0, n_regions, n_regions)
        for(k in which(move_step_dat$seas == seas_idx)) {
          Q_k = stratum_generator(ctmc_row[cbind(pop_idx, 1:n_regions, y_lookup, k, a_idx, s_idx)], pref_dev)
          M_seas = M_seas %*% t(mat_exp(Q_k * (dur * move_step_dat$len[k]), expm_nsub))
          Q_avg = Q_avg + t(as.matrix(Q_k)) * move_step_dat$len[k]
          Mrate_step[pop_idx,,,y_idx,k,a_idx,s_idx] = t(as.matrix(Q_k))
        } # end k loop
        Movement[pop_idx,,,y_idx,seas_idx,a_idx,s_idx] = M_seas
        Mrate[pop_idx,,,y_idx,seas_idx,a_idx,s_idx] = Q_avg
      }

    } # end index loop
  }

  # the steps, with each one's season, share of its season and rates. a season not split into steps is one step at the
  # season's rates (none without CTMC movement)
  out = list(Movement = Movement, Mrate = Mrate, move_pen = move_pen,
             move_steps = list(seas = seq_len(n_seas), len = rep(1, n_seas), Mrate = Mrate))
  if(move_type == 1 && use_fixed_movement != 1 && !is.null(move_step_dat)) out$move_steps = list(seas = move_step_dat$seas, len = move_step_dat$len, Mrate = Mrate_step)
  return(out)

} # end function
