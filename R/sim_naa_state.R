# State Setup ---------------------------------------------------------------

#' Set up state-space numbers at age in the operating model
#'
#' Turns on process error in the numbers at age (the state) for a simulated population.
#' The deterministic mortality and ageing step is computed first, and the numbers are then
#' multiplied by \eqn{\exp(\eta)}, with \eqn{\eta} drawn from the process described here.
#' The arguments follow the state-space options in \code{\link{Setup_Mod_Biologicals}}, so
#' a simulated population and the model fit to it are set up the same way.
#'
#' @param sim_list Simulation list from \code{\link{Setup_Sim_Dim}}.
#' @param NAA_re State-space process for the numbers at age (default = \code{"none"}).
#'   Options:
#'   \itemize{
#'     \item \code{"none"} (\code{0}): Deterministic numbers at age (state turned off)
#'     \item \code{"iid"} (\code{1}): Independent innovations
#'     \item \code{"1dar1_a"} (\code{2}): AR1 across ages
#'     \item \code{"1dar1_y"} (\code{3}): AR1 across years
#'     \item \code{"2dar1"} (\code{4}): Separable AR1 across ages and years
#'     \item \code{"3dcond"} (\code{5}): Correlated across age, year and cohort, with
#'       \code{sigmaNAA} the conditional sd
#'     \item \code{"3dmarg"} (\code{6}): Correlated across age, year and cohort, with
#'       \code{sigmaNAA} the marginal sd
#'   }
#' @param sigmaNAA Sd of the innovations, as \code{exp(ln_sigmaNAA)} in the estimation
#'   model (default = \code{0.3}). This is the conditional sd, except under
#'   \code{"3dmarg"}. Under the AR1 forms, the marginal sd is larger by
#'   \eqn{1/\sqrt{1 - \rho^2}} for each correlated dimension.
#' @param rho_age Correlation across ages, between -1 and 1 (default = \code{0}). Only read
#'   by the forms that correlate ages.
#' @param rho_year Correlation across years, between -1 and 1 (default = \code{0}). Only
#'   read by the forms that correlate years.
#' @param rho_cohort Correlation across cohorts, between -1 and 1 (default = \code{0}).
#'   Only read by \code{"3dcond"} and \code{"3dmarg"}.
#' @param NAA_re_pop Correlation of the innovations across populations
#'   (default = \code{"iid"}). Options:
#'   \itemize{
#'     \item \code{"iid"} (\code{0}): Independent
#'     \item \code{"us"} (\code{1}): Unstructured correlation, from \code{pop_corr}
#'   }
#' @param NAA_re_region Correlation of the innovations across regions, with the options of
#'   \code{NAA_re_pop} (default = \code{"iid"}).
#' @param NAA_re_sex Correlation of the innovations across sexes, with the options of
#'   \code{NAA_re_pop} (default = \code{"iid"}).
#' @param NAA_re_season Correlation of the innovations across seasons, with the options of
#'   \code{NAA_re_pop} (default = \code{"iid"}).
#' @param pop_corr Correlations across populations under \code{NAA_re_pop = "us"}, a vector
#'   of length \eqn{n(n-1)/2} filling the lower triangle by column (default = \code{0}). A
#'   single value is recycled.
#' @param region_corr Correlations across regions under \code{NAA_re_region = "us"}, as
#'   \code{pop_corr} (default = \code{0}).
#' @param sex_corr Correlations across sexes under \code{NAA_re_sex = "us"}, as
#'   \code{pop_corr} (default = \code{0}).
#' @param season_corr Correlations across seasons under \code{NAA_re_season = "us"}, as
#'   \code{pop_corr} (default = \code{0}).
#' @param NAA_re_ages Age indices the state covers (default = \code{NULL}, the second age
#'   onward).
#' @param NAA_re_years Year indices the state covers (default = \code{NULL}, the second
#'   year onward).
#' @param NAA_re_seasons Seasons the state covers (default = \code{"annual"}). Options:
#'   \itemize{
#'     \item \code{"annual"}: Season 1 only, with deterministic numbers between seasons
#'     \item \code{"all"}: The start of every season
#'     \item An integer vector: Those seasons
#'   }
#' @param naa_eta_input Log-scale state innovations \code{[n_pop x n_regions x n_cond_yrs x
#'   n_seas x n_ages x n_sexes x n_sims]} (default = \code{NULL}, every year drawn).
#'   Supplying a fit's own innovations (\eqn{\ln N - \ln \hat{N}}) makes the operating
#'   model reproduce that fit's numbers at age. Years beyond \code{n_cond_yrs} are still
#'   drawn, as a closed loop past the data needs.
#'
#' @return Updated \code{sim_list} with the state-space settings.
#'
#' @export Setup_Sim_NAA_state
#' @family Simulation Setup
Setup_Sim_NAA_state <- function(sim_list,
                                NAA_re = "none",
                                sigmaNAA = 0.3,
                                rho_age = 0,
                                rho_year = 0,
                                rho_cohort = 0,
                                NAA_re_pop = "iid",
                                NAA_re_region = "iid",
                                NAA_re_sex = "iid",
                                NAA_re_season = "iid",
                                pop_corr = 0,
                                region_corr = 0,
                                sex_corr = 0,
                                season_corr = 0,
                                NAA_re_ages = NULL,
                                NAA_re_years = NULL,
                                NAA_re_seasons = "annual",
                                naa_eta_input = NULL) {

  # option names and their integer codes
  codes <- c(none = 0, iid = 1, `1dar1_a` = 2, `1dar1_y` = 3, `2dar1` = 4, `3dcond` = 5, `3dmarg` = 6)
  margin_codes <- c(iid = 0, us = 1)

  # options can be names or integer codes, so codes become names here
  NAA_re <- convert_to_name(NAA_re, codes, "NAA_re")
  NAA_re_pop <- convert_to_name(NAA_re_pop, margin_codes, "NAA_re_pop")
  NAA_re_region <- convert_to_name(NAA_re_region, margin_codes, "NAA_re_region")
  NAA_re_sex <- convert_to_name(NAA_re_sex, margin_codes, "NAA_re_sex")
  NAA_re_season <- convert_to_name(NAA_re_season, margin_codes, "NAA_re_season")

  if(length(NAA_re) != 1 || !NAA_re %in% names(codes)) {
    stop("NAA_re is '", NAA_re, "'. Valid options: ", paste(unique(names(codes)), collapse = ", "))
  }

  for(name in c("NAA_re_pop", "NAA_re_region", "NAA_re_sex", "NAA_re_season")) {
    tmp_option <- get(name)
    if(length(tmp_option) != 1 || !tmp_option %in% names(margin_codes)) {
      stop(name, " is '", tmp_option, "'. Valid options: iid, us")
    }
  } # end name loop

  # dimensions
  n_ages <- sim_list$n_ages
  n_yrs <- sim_list$n_yrs
  n_seas <- if(is.null(sim_list$n_seas)) 1 else sim_list$n_seas

  # input into simulation list
  sim_list$NAA_re <- codes[[NAA_re]]
  sim_list$sigmaNAA <- sigmaNAA
  sim_list$naa_rho <- c(age = rho_age, year = rho_year, cohort = rho_cohort)
  sim_list$NAA_re_pop <- margin_codes[[NAA_re_pop]]
  sim_list$NAA_re_region <- margin_codes[[NAA_re_region]]
  sim_list$NAA_re_sex <- margin_codes[[NAA_re_sex]]
  sim_list$NAA_re_season <- margin_codes[[NAA_re_season]]
  sim_list$naa_pop_corr <- pop_corr
  sim_list$naa_region_corr <- region_corr
  sim_list$naa_sex_corr <- sex_corr
  sim_list$naa_season_corr <- season_corr

  # the state covers ages two and older in years two onward, as it does in the estimation model, since
  # age one is recruitment and year one at older ages is the initial age structure
  sim_list$naa_re_ages <- if(is.null(NAA_re_ages)) 2:n_ages else NAA_re_ages
  sim_list$naa_re_yrs <- if(is.null(NAA_re_years)) 2:n_yrs else NAA_re_years

  # season one is the year boundary, so it alone reproduces the annual state
  if(identical(NAA_re_seasons, "annual")) {
    sim_list$naa_re_seas <- 1
  } else if(identical(NAA_re_seasons, "all")) {
    sim_list$naa_re_seas <- seq_len(n_seas)
  } else {
    sim_list$naa_re_seas <- sort(unique(as.integer(NAA_re_seasons)))
  }
  if(!all(sim_list$naa_re_seas %in% seq_len(n_seas))) {
    stop("NAA_re_seasons is read as season indices into 1:", n_seas, ", or the strings ",
         "\"annual\" and \"all\". It was: ", paste(NAA_re_seasons, collapse = ", "))
  }

  # innovations supplied rather than drawn. however many years are given are kept and the rest of the
  # run still draws, which is what a closed loop past the data needs
  if(!is.null(naa_eta_input)) {
    eta_dim <- as.integer(dim(naa_eta_input))
    expected_dim <- c(sim_list$n_pop, sim_list$n_regions, NA, n_seas, n_ages, sim_list$n_sexes, sim_list$n_sims)
    if(length(eta_dim) != 7 || !identical(eta_dim[-3], as.integer(expected_dim[-3]))) {
      stop("naa_eta_input should be [", paste(replace(expected_dim, 3, "n_cond_yrs"), collapse = ", "), "], population, ",
           "region, the years to hold, season, age, sex and replicate. It was [", paste(eta_dim, collapse = ", "), "].")
    }
    if(eta_dim[3] > n_yrs) {
      stop("naa_eta_input holds ", eta_dim[3], " years but the operating model runs ", n_yrs, ".")
    }
    sim_list$naa_eta_input <- naa_eta_input
  }

  return(sim_list)

} # end function


#' The fit's numbers at age process, for the operating model
#'
#' Gets the sd of each cell from the fit's sigma blocks, one correlation per dimension of
#' the age-year field (cell parameters averaged before being transformed), and the
#' unstructured correlations across populations, regions, sexes and seasons in the order
#' \code{\link{draw_naa_innovations}} reads them. \code{\link{simulation_self_test}} draws
#' the years after \code{n_cond_yrs} from it, and
#' \code{\link{condition_closed_loop_simulations}} the projection years.
#'
#' @param data Data list from the fitted model.
#' @param pars Parameter list at the fitted values.
#'
#' @return List with \code{sigmaNAA} \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x
#'   n_sexes]} over the fitted years, \code{naa_rho}, \code{NAA_re_pop},
#'   \code{NAA_re_region}, \code{NAA_re_sex}, \code{NAA_re_season}, \code{naa_pop_corr},
#'   \code{naa_region_corr}, \code{naa_sex_corr}, \code{naa_season_corr} and
#'   \code{naa_re_where}.
#'
#' @keywords internal
naa_process_from_fit <- function(data, pars) {

  # the sd each cell's innovation is drawn at, through the fit's blocks
  blocks <- data$naa_sigma_blocks[,,seq_along(data$years),,,,drop = FALSE]
  sigma <- array(exp(pars$ln_sigmaNAA)[as.vector(blocks)], dim = dim(blocks))

  # one correlation per dim of the age-year field, a per-cell parameter averaged first
  pe_pars <- pars$NAA_pe_pars
  if(is.null(pe_pars)) {
    naa_rho <- c(age = 0, year = 0, cohort = 0)
  } else {
    naa_rho <- c(age = rho_trans(mean(pe_pars[,,1,])), year = rho_trans(mean(pe_pars[,,2,])), cohort = rho_trans(mean(pe_pars[,,3,])))
  }

  # unstructured correlations, in the lower-triangle order the draw reads them in
  corr_from <- function(corr_pars, n) {
    if(is.null(corr_pars) || n < 2) return(0)
    corr_mat <- build_us_corr(as.vector(corr_pars), n)
    return(corr_mat[lower.tri(corr_mat)])
  }
  margin_on <- function(opt_name) if(is.null(data[[opt_name]])) 0 else data[[opt_name]]
  n_seas_re <- if(is.null(data$naa_re_seas)) 1 else length(data$naa_re_seas)

  return(list(sigmaNAA = sigma,
              naa_rho = naa_rho,
              NAA_re_pop = margin_on("NAA_re_pop"),
              NAA_re_region = margin_on("NAA_re_region"),
              NAA_re_sex = margin_on("NAA_re_sex"),
              NAA_re_season = margin_on("NAA_re_season"),
              naa_pop_corr = if(margin_on("NAA_re_pop") == 1) corr_from(pars$NAA_pop_corr_pars, data$n_pop) else 0,
              naa_region_corr = if(margin_on("NAA_re_region") == 1) corr_from(pars$NAA_region_corr_pars, data$n_regions) else 0,
              naa_sex_corr = if(margin_on("NAA_re_sex") == 1) corr_from(pars$NAA_sex_corr_pars, data$n_sexes) else 0,
              naa_season_corr = if(margin_on("NAA_re_season") == 1) corr_from(pars$NAA_season_corr_pars, n_seas_re) else 0,
              naa_re_where = data$naa_re_where))

} # end naa_process_from_fit

#' The fit's numbers at age innovations, for the operating model
#'
#' The innovation of a state cell is the fitted state over its prediction on the log scale,
#' \eqn{\ln N - \ln \hat{N}}. Only the years, seasons and ages the fit applies the state to
#' are read, and every other cell is zero.
#'
#' @param ln_NAA Fitted \code{ln_NAA} \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x
#'   n_sexes]}.
#' @param NAA_pred Reported prediction of the numbers at age, dimensioned as
#'   \code{ln_NAA}.
#' @param data Data list from the fitted model, read for \code{naa_re_yrs},
#'   \code{naa_re_seas}, \code{naa_re_ages} and \code{naa_re_where}.
#' @param n_yrs Number of leading years to read.
#'
#' @return Array of innovations \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x
#'   n_sexes]}.
#'
#' @keywords internal
naa_eta_from_fit <- function(ln_NAA, NAA_pred, data, n_yrs) {

  # state and its prediction over the years read
  state <- ln_NAA[,,seq_len(n_yrs),,,,drop = FALSE]
  pred <- NAA_pred[,,seq_len(n_yrs),,,,drop = FALSE]

  # the cells the fit applies the state to
  in_state <- array(FALSE, dim = dim(state))
  in_state[,,data$naa_re_yrs[data$naa_re_yrs <= n_yrs],data$naa_re_seas,data$naa_re_ages,] <- TRUE
  if(!is.null(data$naa_re_where)) in_state <- in_state & as.vector(data$naa_re_where) == 1 # population and region vary first
  read <- in_state & pred > 0

  # innovation, zero everywhere else
  eta <- array(0, dim = dim(state))
  eta[read] <- state[read] - log(pred[read])
  return(eta)

} # end naa_eta_from_fit

# Innovation Draws ----------------------------------------------------------

#' Apply a correlation factor along one dimension of an array
#'
#' Turns independent normals into normals correlated along one dimension, the reverse of
#' what the penalty does.
#'
#' @param x Numeric array.
#' @param L Lower triangular factor of the dimension's correlation matrix.
#' @param dim_idx Dimension to apply it along.
#'
#' @return An array dimensioned as \code{x}.
#'
#' @keywords internal
color_naa_dim <- function(x, L, dim_idx) {
  # put the dimension first, multiply by the factor, then put it back
  x_dim <- dim(x)
  perm <- c(dim_idx, setdiff(seq_along(x_dim), dim_idx))
  x_perm <- aperm(x, perm)
  colored <- L %*% matrix(x_perm, nrow = x_dim[dim_idx])
  return(aperm(array(colored, dim = x_dim[perm]), order(perm)))
} # end function


#' Draw state-space numbers at age innovations
#'
#' Draws \eqn{\eta} for a whole replicate at once, since a separable AR1 or a
#' three-dimensional field correlates the whole span of years. Correlation is applied one
#' dimension at a time with each dimension's Cholesky factor, except under the
#' three-dimensional forms, where age and year are drawn together from the sparse
#' precision.
#'
#' @param sim_env Simulation environment with the settings from
#'   \code{\link{Setup_Sim_NAA_state}}.
#' @param sim Replicate whose standard normals (\code{naa_z[,,,,,,sim]} from
#'   \code{\link{Setup_sim_env}}) are used (default = \code{NULL}). \code{NULL}, or an
#'   environment without \code{naa_z}, draws new ones.
#'
#' @return Array of innovations \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x
#'   n_sexes]}, zero outside the ages, years and seasons the state covers.
#'
#' @keywords internal
draw_naa_innovations <- function(sim_env, sim = NULL) {

  # dimensions and process settings
  n_pop <- sim_env$n_pop
  n_regions <- sim_env$n_regions
  n_sexes <- sim_env$n_sexes
  n_yrs <- sim_env$n_yrs
  n_ages <- sim_env$n_ages
  n_seas <- sim_env$n_seas
  code <- sim_env$NAA_re
  rho <- sim_env$naa_rho

  # standard normals
  if(is.null(sim) || is.null(sim_env$naa_z)) {
    std_devs <- stats::rnorm(n_pop * n_regions * n_yrs * n_seas * n_ages * n_sexes)
  } else {
    std_devs <- sim_env$naa_z[,,,,,,sim]
  }
  eta <- array(std_devs, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes))

  # cholesky factor of an ar1 correlation
  ar1_chol <- function(n, r) if(n == 1 || r == 0) diag(n) else t(chol(r^abs(outer(1:n, 1:n, "-"))))

  if(code %in% c(5, 6)) {
    # the cohort term couples age and year, so those dims come from the joint precision
    Q <- Get_3d_precision(n_ages, n_yrs, rho[["age"]], rho[["year"]], rho[["cohort"]], 0,
                          Var_Type = if(code == 5) 1 else 0)
    chol_prec <- Matrix::Cholesky(methods::as(Matrix::forceSymmetric(Q), "sparseMatrix"), LDL = FALSE)
    for(p in 1:n_pop) {
      for(r in 1:n_regions) {
        for(k in 1:n_seas) {
          for(s in 1:n_sexes) {
            # Get_3d_precision numbers its nodes age fastest, matching a [age, year] layout
            std_devs <- as.vector(t(array(eta[p,r,,k,,s], dim = c(n_yrs, n_ages))))
            eta[p,r,,k,,s] <- t(array(as.vector(Matrix::solve(chol_prec, std_devs, system = "Lt")), dim = c(n_ages, n_yrs)))
          } # end s loop
        } # end k loop
      } # end r loop
    } # end p loop
  } else {
    if(code %in% c(3, 4)) eta <- color_naa_dim(eta, ar1_chol(n_yrs, rho[["year"]]), 3)
    if(code %in% c(2, 4)) eta <- color_naa_dim(eta, ar1_chol(n_ages, rho[["age"]]), 5)
  }

  # correlation across the remaining dims, each an unstructured factor
  us_chol <- function(cor_vals, n) {
    if(n == 1) return(diag(1))
    lower_vals <- rep(cor_vals, length.out = n * (n - 1) / 2)
    corr_mat <- diag(n)
    corr_mat[lower.tri(corr_mat)] <- lower_vals
    corr_mat[upper.tri(corr_mat)] <- t(corr_mat)[upper.tri(corr_mat)]
    return(t(chol(corr_mat)))
  }
  if(isTRUE(sim_env$NAA_re_pop == 1)) eta <- color_naa_dim(eta, us_chol(sim_env$naa_pop_corr, n_pop), 1)
  if(isTRUE(sim_env$NAA_re_region == 1)) eta <- color_naa_dim(eta, us_chol(sim_env$naa_region_corr, n_regions), 2)
  if(isTRUE(sim_env$NAA_re_sex == 1)) eta <- color_naa_dim(eta, us_chol(sim_env$naa_sex_corr, n_sexes), 6)
  # the season correlation spans the active seasons, matching the estimation model's factor
  if(isTRUE(sim_env$NAA_re_season == 1)) {
    step_seas <- sim_env$naa_re_seas
    eta[,,,step_seas,,] <- color_naa_dim(array(eta[,,,step_seas,,], dim = c(n_pop, n_regions, n_yrs, length(step_seas), n_ages, n_sexes)),
                                     us_chol(sim_env$naa_season_corr, length(step_seas)), 4)
  }

  # sigmaNAA is the conditional standard deviation, not the marginal one, so rescale here to get unit variance
  scale <- sim_env$sigmaNAA
  if(code %in% c(2, 4)) scale <- scale / sqrt(1 - rho[["age"]]^2)
  if(code %in% c(3, 4)) scale <- scale / sqrt(1 - rho[["year"]]^2)
  eta <- eta * scale

  # do bias correction
  if(isTRUE(sim_env$bias_correct_pe == 2)) eta <- eta - 0.5 * scale^2 # only if bias correcting "all" processess

  # cells outside the active rectangle stay deterministic
  state_eta <- array(0, dim = dim(eta))
  state_eta[,,sim_env$naa_re_yrs, sim_env$naa_re_seas, sim_env$naa_re_ages,] <-
    eta[,,sim_env$naa_re_yrs, sim_env$naa_re_seas, sim_env$naa_re_ages,]
  if(!is.null(sim_env$naa_re_where)) state_eta <- state_eta * as.vector(sim_env$naa_re_where) # population and region vary first
  return(state_eta)

} # end function
