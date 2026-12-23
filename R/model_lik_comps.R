# Stage 2 of 3: objective function
#
# Composition likelihood assembly for every fishery and survey composition. The OSA packing has to
# be built during the objective evaluation and cannot be reconstructed afterwards.

# Composition Likelihoods ---------------------------------------------------

#' One term of the multinomial log likelihood
#'
#' Returns \code{sum(obs_w * log(props + const))}, where an empty observed bin adds zero
#' (rather than \code{0 * log(0)}, which is \code{NaN} when \code{addtocomp = 0}).
#'
#' @param obs_w Observed proportions used as weights (with or without \code{const} added).
#' @param props Expected or observed proportions inside the logarithm.
#' @param const Composition constant (\code{addtocomp}).
#'
#' @return The sum (scalar).
#'
#' @keywords internal
comp_mltnml_term = function(obs_w, props, const) {
  empty = as.numeric(obs_w) == 0 # an empty bin owes nothing, so keep its log finite
  return(sum(obs_w * log(props + const + empty)))
} # end function

#' Composition likelihood for one year and fleet
#'
#' Returns the negative log likelihood of age or length composition data for one year and
#' fleet, after applying ageing error (or the length bin map) and aggregating the expected
#' composition as \code{Comp_Type} requires.
#'
#' @param Exp Expected composition \code{[n_regions x n_model_bins x n_sexes]} (e.g.,
#'   predicted catch at age).
#' @param Obs Observed composition \code{[n_regions x n_obs_bins x n_sexes]}.
#' @param ISS Input sample size \code{[n_regions x n_sexes]}.
#' @param Wt_Mltnml Multinomial weight on the input sample size \code{[n_regions x n_sexes]}.
#' @param ln_theta_agg Overdispersion (Dirichlet-multinomial) or standard deviation
#'   (logistic normal) of an aggregated composition (\code{Comp_Type = 0}), log scale.
#' @param ln_theta Overdispersion or standard deviation of split and joint compositions
#'   \code{[n_regions x n_sexes]}, log scale.
#' @param LN_corr_pars Logistic normal correlation parameters
#'   \code{[n_regions x n_sexes x 3]} (default = \code{0}).
#' @param LN_corr_pars_agg Logistic normal correlation parameter of an aggregated
#'   composition (default = \code{0}).
#' @param Comp_Type Composition type. Options:
#'   \itemize{
#'     \item \code{0}: Aggregated across sexes and regions
#'     \item \code{1}: Split by sex and region (no implicit sex or region ratio information)
#'     \item \code{2}: Joint across sexes and split by region (implicit sex ratio
#'       information)
#'   }
#' @param Likelihood_Type Composition likelihood. Options:
#'   \itemize{
#'     \item \code{0}: Multinomial
#'     \item \code{1}: Dirichlet-multinomial
#'     \item \code{2}: Logistic normal, independent bins
#'     \item \code{3}: Logistic normal, AR(1) across bins
#'     \item \code{4}: Logistic normal, AR(1) across bins and constant correlation across
#'       sexes (only with \code{Comp_Type = 2})
#'     \item \code{5}: Logistic normal with zeros dropped, independent bins
#'     \item \code{6}: Logistic normal with zeros dropped, AR(1) across bins
#'     \item \code{7}: Logistic normal with zeros dropped, AR(1) across bins and constant
#'       correlation across sexes (only with \code{Comp_Type = 2})
#'   }
#' @param n_regions Number of regions.
#' @param n_model_bins Number of model bins (ages or lengths).
#' @param n_obs_bins Number of observed bins.
#' @param n_sexes Number of sexes.
#' @param age_or_len Composition type: \code{0} for ages and \code{1} for lengths.
#' @param AgeingError Ageing error matrix \code{[n_model_bins x n_obs_bins]} for age
#'   compositions. For length compositions, either \code{NA} (model and observed bins are
#'   the same) or a matrix of the same dimensions that maps model length bins to coarser
#'   observed bins.
#' @param use Whether each region has observations (\code{0} or \code{1}).
#' @param addtocomp Constant added to compositions when zeros are present.
#' @param comp_bins Observed bins the composition is fit over (default = \code{NULL}, all
#'   bins). Observed and expected compositions are restricted to these bins and renormalized
#'   within them. Indices refer to observed bins (after ageing error or the length bin map),
#'   and for joint compositions (\code{Comp_Type = 2}) the bins are dropped from each sex.
#'   Logistic normal correlations are built over all observed bins before the restriction,
#'   so a gap in \code{comp_bins} still counts toward the AR(1) lag.
#' @param comp_const_obs Whether \code{addtocomp} is added to the observed proportions in the
#'   multinomial and Dirichlet-multinomial (default = \code{1}). \code{1} gives a likelihood
#'   whose maximum is at the observed proportions, while \code{0} uses the raw observed
#'   proportions. For the Dirichlet-multinomial, \code{1} can bias \eqn{\theta} upward when
#'   many bins are empty (e.g., conditional age at length), so \code{0} should be used there.
#'
#' @return Negative log likelihood \code{[n_regions x n_sexes]}. An aggregated composition is
#'   in the first element, and a joint composition in the first sex.
#' @keywords internal
Get_Comp_Likelihoods = function(Exp,
                                Obs,
                                ISS,
                                Wt_Mltnml,
                                ln_theta_agg,
                                ln_theta,
                                LN_corr_pars = 0,
                                LN_corr_pars_agg = 0,
                                Comp_Type,
                                Likelihood_Type,
                                n_regions,
                                n_model_bins,
                                n_obs_bins,
                                n_sexes,
                                age_or_len,
                                AgeingError,
                                use,
                                addtocomp,
                                comp_bins = NULL,
                                comp_const_obs = 1
                                ) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  rho_trans = function(x) 2 / (1 + exp(-2 * x)) - 1 # constraint between -1 and 1
  comp_nLL = array(0, dim = c(n_regions, n_sexes)) # initialize nLL here
  const = addtocomp # small constant
  # Filter expectation and observations to regions that have observations
  n_regions_obs_use = sum(use == 1) # get number of regions that have observations

  # Making sure things are correctly formatted (and regions are not dropped)
  Obs = array(Obs, dim = c(n_regions, n_obs_bins, n_sexes))
  dim(Obs) = c(n_regions, n_obs_bins, n_sexes)

  Exp = array(Exp, dim = c(n_regions, n_model_bins, n_sexes)) # using n_obs_bins, because non-square ageing error matrix will collapse to n_obs_bins
  ISS = array(ISS, dim = c(n_regions, n_sexes))
  Wt_Mltnml = array(Wt_Mltnml, dim = c(n_regions, n_sexes))
  ln_theta = array(ln_theta, dim = c(n_regions, n_sexes))
  LN_corr_pars = array(LN_corr_pars, dim = c(n_regions, n_sexes, 3))

  # an aggregated composition is the whole model's, every region and sex summed, so it is read
  # before the per-region inputs are cut down to the regions with observations
  Exp_all = 0
  for(r in 1:n_regions) {
    for(s in 1:n_sexes) {
      Exp_all = Exp_all + Exp[r,,s] # expected numbers by bin
    } # end s loop
  } # end r loop

  # Filter every per-region input down to the regions that have observations, so the
  # loop index r lines up across Obs/Exp/ISS/Wt_Mltnml/ln_theta/LN_corr_pars
  used = which(use == 1)
  Obs = Obs[used,,,drop = FALSE]
  Exp = Exp[used,,,drop = FALSE]
  ISS = ISS[used,,drop = FALSE]
  Wt_Mltnml = Wt_Mltnml[used,,drop = FALSE]
  ln_theta = ln_theta[used,,drop = FALSE]
  LN_corr_pars = LN_corr_pars[used,,,drop = FALSE]

  # Bin restriction here
  fit_bins = if(is.null(comp_bins)) seq_len(n_obs_bins) else comp_bins
  fit_bins_joint = as.vector(outer(fit_bins, (seq_len(n_sexes) - 1) * n_obs_bins, "+"))
  # compared against the full list of bins, not just how many, so a reordered comp_bins still counts
  # as restricted
  restrict = !identical(as.integer(fit_bins), seq_len(n_obs_bins))
  if(restrict) Obs = Obs[,fit_bins,,drop = FALSE]

  # Aggregated comps by sex and region
  if(Comp_Type == 0) {

    # Nothing in the fitted bins means nothing to fit, and normalizing would give
    # NaN. Same guard the split and joint comps have.
    if(!any(is.finite(Obs[1,,1])) || sum(Obs[1,,1], na.rm = TRUE) == 0) return(comp_nLL)

    # Expected age bins get collapsed to observed age bins if ageing error is
    # non-square; length bins likewise when a bin map is handed in
    tmp_Exp = matrix(Exp_all, nrow = 1) # every region and sex
    if(age_or_len == 0 || is.matrix(AgeingError)) tmp_Exp = tmp_Exp %*% AgeingError # apply ageing error, or the length bin map
    tmp_Exp = as.vector(tmp_Exp)

    # Restrict the expectation to the bins being fit, then normalize once. ageing error acts on numbers rather than
    # proportions, so each product depends on one cohort, which keeps the random effects hessian short
    if(restrict) tmp_Exp = tmp_Exp[fit_bins]
    if(!Likelihood_Type %in% 2:7) tmp_Exp = tmp_Exp / sum(tmp_Exp) # normalize, except the logistic normal, whose log ratios cancel the sum

    # Multinomial likelihood
    if(Likelihood_Type == 0) { # Note that this indexes 1 because it's only a single sex and single region
      tmp_Obs = (Obs[1,,1]) / sum(Obs[1,,1]) # Normalize observed values
      ESS = ISS[1,1] * Wt_Mltnml[1,1] # Effective sample size
      obs_w = if(comp_const_obs == 1) tmp_Obs + const else tmp_Obs # add composition constant to observed or not
      comp_nLL[1,1] = -1 * ESS * comp_mltnml_term(obs_w, tmp_Exp, const) # ADMB multinomial likelihood
      comp_nLL[1,1] = comp_nLL[1,1] - -1 * ESS * comp_mltnml_term(obs_w, tmp_Obs, const) # Multinomial offset (subtract offset from actual likelihood)
    } # end if multinomial likelihood

    if(Likelihood_Type == 1) {
      # Normalize observed values
      if(comp_const_obs == 1) {
        tmp_Obs = (Obs[1,,1] + const) / sum(Obs[1,,1] + const)
      } else {
        tmp_Obs = Obs[1,,1] / sum(Obs[1,,1])
      }
      tmp_Exp = (tmp_Exp + const) / (1 + length(tmp_Exp) * const) # Normalize expected values (lgamma can't take 0s), tmp_Exp sums to one
      comp_nLL[1,1] = -1 * ddirmult(obs = tmp_Obs, pred = tmp_Exp, Ntotal = ISS[1,1], ln_theta = ln_theta_agg, TRUE) # Dirichlet Multinomial likelihood
    } # end if dirichlet multinomial

    if(Likelihood_Type == 2) {

      # Dealing with zeros
      tmp_Obs = Obs[1,,1] / sum(Obs[1,,1])
      zeros = which(tmp_Obs == 0)

      # Construct Sigma
      Sigma = diag(exp(ln_theta_agg)^2, nrow = length(tmp_Obs))

      if(length(zeros) > 0) {
        # Remove zeros and renormalize
        tmp_Obs = tmp_Obs[-zeros]
        tmp_Exp = tmp_Exp[-zeros]
        tmp_Obs = tmp_Obs / sum(tmp_Obs)
        # Adjust Sigma
        Sigma = Sigma[-zeros, -zeros]
      }

      Sigma = Sigma[-nrow(Sigma), -ncol(Sigma)] # remove last row and column
      comp_nLL[1,1] = -1 * dlogistnormal(obs = tmp_Obs, pred = tmp_Exp, Sigma = Sigma, TRUE) # Logistic Normal likelihood (iid)
    } # end if logistic normal (iid)

    if(Likelihood_Type == 3) {
      # Dealing with zeros
      tmp_Obs = Obs[1,,1] / sum(Obs[1,,1])
      zeros = which(tmp_Obs == 0)

      # Construct Sigma
      LN_corr_b = rho_trans(LN_corr_pars_agg) # correlation by age / length
      Sigma =  get_AR1_CorrMat(n_obs_bins, LN_corr_b)
      Sigma = Sigma * (exp(ln_theta_agg)^2 / (1 - LN_corr_b^2))
      if(restrict) Sigma = Sigma[fit_bins, fit_bins] # cut to the bins being fit, lags measured over the full range

      if(length(zeros) > 0) {
        # Remove zeros and renormalize
        tmp_Obs = tmp_Obs[-zeros]
        tmp_Exp = tmp_Exp[-zeros]
        tmp_Obs = tmp_Obs / sum(tmp_Obs)
        # Adjust Sigma
        Sigma = Sigma[-zeros, -zeros]
      }

      Sigma = Sigma[-nrow(Sigma), -ncol(Sigma)] # remove last row and column
      comp_nLL[1,1] = -1 * dlogistnormal(obs = tmp_Obs, pred = tmp_Exp, Sigma = Sigma, TRUE) # Logistic Normal likelihood (1dar1)
    } # end if logistic normal (1dar1)

    if(Likelihood_Type %in% c(5,6)) {
      tmp_Obs = Obs[1,,1] / sum(Obs[1,,1]) # normalize observed values
      comp_nLL[1,1] = get_logistnormal_miss0_nLL(obs = tmp_Obs, # observed proportions, zeros included
                                                 pred = tmp_Exp, # expected proportions
                                                 ln_sigma = ln_theta_agg, # standard deviation before the sample size scaling
                                                 ISS = ISS[1,1], # input sample size
                                                 corr_type = if(Likelihood_Type == 6) 1 else 0, # iid or ar1 across bins
                                                 trans_rho = LN_corr_pars_agg, # correlation by age / length
                                                 lag_bins = fit_bins) # spacing measured over the full bin range
    } # end if logistic normal with zeros dropped

  } # end if aggregated comps across sexes and regions

  # 'Split' comps by sex and region (no implicit sex ratio information)
  if(Comp_Type == 1) {
    for(s in 1:n_sexes) {
      for(r in 1:n_regions_obs_use) {

        if(!any(is.finite(Obs[r,,s])) || sum(Obs[r,,s], na.rm = TRUE) == 0) next # skipping zeros since nromalizing would cause Inf
        # Expected Values
        if(age_or_len == 0 || is.matrix(AgeingError)) {
          tmp_Exp = Exp[r,,s] %*% AgeingError # apply ageing error to numbers (ages), or map the length bins
        } else tmp_Exp = Exp[r,,s] # lengths

        # Restrict the expectation to the bins being fit, then normalize once (see the aggregated comps)
        if(restrict) tmp_Exp = tmp_Exp[fit_bins]
        if(!Likelihood_Type %in% 2:7) tmp_Exp = tmp_Exp / sum(tmp_Exp) # normalize, except the logistic normal, whose log ratios cancel the sum

        # Multinomial likelihood
        if(Likelihood_Type == 0) {
          tmp_Obs = (Obs[r,,s]) / sum(Obs[r,,s]) # Normalize observed temporary variable
          ESS = ISS[r,s] * Wt_Mltnml[r,s] # Effective sample size
          obs_w = if(comp_const_obs == 1) tmp_Obs + const else tmp_Obs
          comp_nLL[r,s] = -1 * ESS * comp_mltnml_term(obs_w, tmp_Exp, const) # ADMB multinomial likelihood
          comp_nLL[r,s] = comp_nLL[r,s] - -1 * ESS * comp_mltnml_term(obs_w, tmp_Obs, const) # Multinomial offset (subtract offset from actual likelihood)
        } # end if multinomial likelihood

        if(Likelihood_Type == 1) {
          # Normalize observed temporary variable
          if(comp_const_obs == 1) {
            tmp_Obs = (Obs[r,,s] + const) / sum(Obs[r,,s] + const)
          } else {
            tmp_Obs = Obs[r,,s] / sum(Obs[r,,s])
          }
          tmp_Exp = (tmp_Exp + const) / (1 + length(tmp_Exp) * const) # Normalize expected temporary variable (lgamma can't take 0s), tmp_Exp sums to one
          comp_nLL[r,s] = -1 * ddirmult(tmp_Obs, tmp_Exp, ISS[r,s], ln_theta[r,s], TRUE) # Dirichlet Multinomial likelihood
        } # end if dirichlet multinomial

        if(Likelihood_Type == 2) {

          # Dealing with zeros
          tmp_Obs = Obs[r,,s] / sum(Obs[r,,s])
          zeros = which(tmp_Obs == 0)

          # Construct Sigma
          Sigma = diag(exp(ln_theta[r,s])^2, nrow = length(tmp_Obs))

          if(length(zeros) > 0) {
            # Remove zeros and renormalize
            tmp_Obs = tmp_Obs[-zeros]
            tmp_Exp = tmp_Exp[-zeros]
            tmp_Obs = tmp_Obs / sum(tmp_Obs)
            # Adjust Sigma
            Sigma = Sigma[-zeros, -zeros]
          }

          Sigma = Sigma[-nrow(Sigma), -ncol(Sigma)] # remove last row and column
          comp_nLL[r,s] = -1 * dlogistnormal(obs = tmp_Obs, pred = tmp_Exp, Sigma = Sigma, TRUE) # Logistic Normal likelihood (iid)
        } # end if logistic normal

        if(Likelihood_Type == 3) {
          # Dealing with zeros
          tmp_Obs = Obs[r,,s] / sum(Obs[r,,s])
          zeros = which(tmp_Obs == 0)

          # Construct Sigma
          LN_corr_b = rho_trans(LN_corr_pars[r,s,1]) # correlation by age / length
          Sigma =  get_AR1_CorrMat(n_obs_bins, LN_corr_b)
          Sigma = Sigma * (exp(ln_theta[r,s])^2 / (1 - LN_corr_b^2))
          if(restrict) Sigma = Sigma[fit_bins, fit_bins] # cut to the bins being fit, lags measured over the full range

          if(length(zeros) > 0) {
            # Remove zeros and renormalize
            tmp_Obs = tmp_Obs[-zeros]
            tmp_Exp = tmp_Exp[-zeros]
            tmp_Obs = tmp_Obs / sum(tmp_Obs)
            # Adjust Sigma
            Sigma = Sigma[-zeros, -zeros]
          }

          Sigma = Sigma[-nrow(Sigma), -ncol(Sigma)] # remove last row and column
          comp_nLL[r,s] = -1 * dlogistnormal(obs = tmp_Obs, pred = tmp_Exp, Sigma = Sigma, TRUE) # Logistic Normal likelihood (1dar1)
        } # end if logistic normal (1dar1)

        if(Likelihood_Type %in% c(5,6)) {
          tmp_Obs = Obs[r,,s] / sum(Obs[r,,s]) # normalize observed values
          comp_nLL[r,s] = get_logistnormal_miss0_nLL(obs = tmp_Obs, # observed proportions, zeros included
                                                     pred = tmp_Exp, # expected proportions
                                                     ln_sigma = ln_theta[r,s], # standard deviation before the sample size scaling
                                                     ISS = ISS[r,s], # input sample size
                                                     corr_type = if(Likelihood_Type == 6) 1 else 0, # iid or ar1 across bins
                                                     trans_rho = LN_corr_pars[r,s,1], # correlation by age / length
                                                     lag_bins = fit_bins) # spacing measured over the full bin range
        } # end if logistic normal with zeros dropped

      } # end r loop
    } # end s loop
  } # end if 'Split' comps by sex and region

  # Joint by sex, Split by region
  if(Comp_Type == 2) {
    for(r in 1:n_regions_obs_use) {

      # a region whose fitted block holds no fish contributes nothing, and normalizing it would give
      # Inf. matters more once a bin restriction can empty a block the full composition filled
      if(!any(is.finite(Obs[r,,])) || sum(Obs[r,,], na.rm = TRUE) == 0) next

      # Expected values
      if(age_or_len == 0 || is.matrix(AgeingError)) { # if ages, or lengths with a bin map
        tmp_Exp = as.vector(t(as.vector(Exp[r,,])) %*% kronecker(diag(n_sexes), AgeingError)) # apply ageing error to numbers, or the length bin map
      } else tmp_Exp = as.vector(Exp[r,,]) # lengths

      # Restrict the expectation to the bins being fit, then normalize once (see the aggregated comps)
      if(restrict) tmp_Exp = tmp_Exp[fit_bins_joint]
      if(!Likelihood_Type %in% 2:7) tmp_Exp = tmp_Exp / sum(tmp_Exp) # normalize, except the logistic normal, whose log ratios cancel the sum

      # Multinomial likelihood
      if(Likelihood_Type == 0) { # Indexing by r for a given region since it's 'Split' by region and 1 for sex since it's 'Joint' for sex
        tmp_Obs = as.vector((Obs[r,,]) / sum(Obs[r,,])) # Normalize observed temporary variable
        ESS = ISS[r,1] * Wt_Mltnml[r,1] # Effective sample size
        obs_w = if(comp_const_obs == 1) tmp_Obs + const else tmp_Obs
        comp_nLL[r,1] = -1 * ESS * comp_mltnml_term(obs_w, tmp_Exp, const) # ADMB multinomial likelihood
        comp_nLL[r,1] = comp_nLL[r,1] - -1 * ESS * comp_mltnml_term(obs_w, tmp_Obs, const) # Multinomial offset (subtract offset from actual likelihood)
      } # end if multinomial likelihood

      if(Likelihood_Type == 1) {
        # see the split by sex case for why the constant is optional on the observed side
        # Normalize observed temporary variable
        if(comp_const_obs == 1) {
          tmp_Obs = as.vector((Obs[r,,] + const) / sum(Obs[r,,] + const))
        } else {
          tmp_Obs = as.vector(Obs[r,,] / sum(Obs[r,,]))
        }
        tmp_Exp = (tmp_Exp + const) / (1 + length(tmp_Exp) * const) # normalize temporary expected variable, tmp_Exp sums to one
        comp_nLL[r,1] = -1 * ddirmult(tmp_Obs, tmp_Exp, ISS[r,1], ln_theta[r,1], TRUE) # Dirichlet Multinomial likelihood
      } # end if dirichlet multinomial

      if(Likelihood_Type == 2) {
        # Dealing with zeros
        tmp_Obs = Obs[r,,] / sum(Obs[r,,])
        zeros = which(tmp_Obs == 0)

        # Construct Sigma
        Sigma = diag(exp(ln_theta[r,1])^2, nrow = length(tmp_Obs))

        if(length(zeros) > 0) {
          # Remove zeros and renormalize
          tmp_Obs = tmp_Obs[-zeros]
          tmp_Exp = tmp_Exp[-zeros]
          tmp_Obs = tmp_Obs / sum(tmp_Obs)
          # Adjust Sigma
          Sigma = Sigma[-zeros, -zeros]
        }

        Sigma = Sigma[-nrow(Sigma), -ncol(Sigma)] # remove last row and column

        comp_nLL[r,1] = -1 * dlogistnormal(obs = tmp_Obs, pred = tmp_Exp, Sigma = Sigma, TRUE) # Logistic Normal likelihood (iid)
      } # end if logistic normal (iid)

      if(Likelihood_Type == 3) {

        # Dealing with zeros
        tmp_Obs = Obs[r,,] / sum(Obs[r,,])
        zeros = which(tmp_Obs == 0)

        # Construct Sigma
        LN_corr_b = rho_trans(LN_corr_pars[r,1,1]) # correlation by age / length
        Sigma =  get_AR1_CorrMat(n_obs_bins * n_sexes, LN_corr_b)
        Sigma = Sigma * (exp(ln_theta[r,1])^2 / (1 - LN_corr_b^2))
        if(restrict) Sigma = Sigma[fit_bins_joint, fit_bins_joint] # cut to the bins being fit, lags measured over the full range

        if(length(zeros) > 0) {
          # Remove zeros and renormalize
          tmp_Obs = tmp_Obs[-zeros]
          tmp_Exp = tmp_Exp[-zeros]
          tmp_Obs = tmp_Obs / sum(tmp_Obs)
          # Adjust Sigma
          Sigma = Sigma[-zeros, -zeros]
        }

        Sigma = Sigma[-nrow(Sigma), -ncol(Sigma)] # remove last row and column

        comp_nLL[r,1] = -1 * dlogistnormal(obs = tmp_Obs, pred = tmp_Exp, Sigma = Sigma, TRUE) # Logistic Normal likelihood (1dar1)
      } # end if logistic normal (1dar1)

      if(Likelihood_Type == 4) {

        # Dealing with zeros
        tmp_Obs = Obs[r,,] / sum(Obs[r,,])
        zeros = which(tmp_Obs == 0)

        # Construct Sigma
        LN_corr_b = rho_trans(LN_corr_pars[r,1,1])
        LN_corr_s = rho_trans(LN_corr_pars[r,1,2])
        mat1 = get_Constant_CorrMat(n_sexes, LN_corr_s)
        mat2 = get_AR1_CorrMat(n_obs_bins, LN_corr_b)
        Sigma =  Matrix::kronecker(mat1, mat2)  * (exp(ln_theta[r,1])^2 / (1 - LN_corr_s^2) / (1 - LN_corr_b^2))
        if(restrict) Sigma = Sigma[fit_bins_joint, fit_bins_joint] # cut to the bins being fit, lags measured over the full range

        if(length(zeros) > 0) {
          # Remove zeros and renormalize
          tmp_Obs = tmp_Obs[-zeros]
          tmp_Exp = tmp_Exp[-zeros]
          tmp_Obs = tmp_Obs / sum(tmp_Obs)
          # Adjust Sigma
          Sigma = Sigma[-zeros, -zeros]
        }

        Sigma = Sigma[-nrow(Sigma), -ncol(Sigma)] # remove last bins

        # likelihood
        comp_nLL[r,1] = -1 * dlogistnormal(obs = tmp_Obs, pred = tmp_Exp, Sigma = Sigma, TRUE) # Logistic Normal likelihood (1dar1 by age, constant corr by sex)
      }

      if(Likelihood_Type == 7) {
        tmp_Obs = as.vector(Obs[r,,]) / sum(Obs[r,,]) # normalize the whole bin by sex stack

        # separable over bins and sexes, both correlations positive as the other zeros dropped forms are
        LN_corr_b = RTMB::plogis(LN_corr_pars[r,1,1]) # correlation by age / length
        LN_corr_s = RTMB::plogis(LN_corr_pars[r,1,2]) # correlation across sexes
        corr_full = Matrix::kronecker(get_Constant_CorrMat(n_sexes, LN_corr_s), get_AR1_CorrMat(n_obs_bins, LN_corr_b))
        if(restrict) corr_full = corr_full[fit_bins_joint, fit_bins_joint] # cut to the bins being fit

        comp_nLL[r,1] = get_logistnormal_miss0_nLL(obs = tmp_Obs, # observed proportions, zeros included
                                                   pred = tmp_Exp, # expected proportions
                                                   ln_sigma = ln_theta[r,1], # standard deviation before the sample size scaling
                                                   ISS = ISS[r,1], # input sample size
                                                   corr_type = 2, # the structure above rather than a lag
                                                   corr_mat = corr_full) # cut to the bins seen inside
      } # end if 2d logistic normal with zeros dropped

      if(Likelihood_Type %in% c(5,6)) {
        tmp_Obs = as.vector(Obs[r,,]) / sum(Obs[r,,]) # normalize the whole bin by sex stack
        comp_nLL[r,1] = get_logistnormal_miss0_nLL(obs = tmp_Obs, # observed proportions, zeros included
                                                   pred = tmp_Exp, # expected proportions
                                                   ln_sigma = ln_theta[r,1], # standard deviation before the sample size scaling
                                                   ISS = ISS[r,1], # input sample size
                                                   corr_type = if(Likelihood_Type == 6) 1 else 0, # iid or ar1 across bins
                                                   trans_rho = LN_corr_pars[r,1,1], # correlation by age / length
                                                   lag_bins = fit_bins_joint) # spacing runs along the stack
      } # end if logistic normal with zeros dropped

    } # end r loop
  } # end if 'Joint' comps by sex, but 'Split' by region

  # Input the split-comp results (Comp_Type 1/2) from the compacted region slots
  # 1:n_regions_obs_use, that the loop above wrote to, back to their true region slots.
  if(Comp_Type %in% c(1, 2) && n_regions_obs_use < n_regions) {
    reordered = RTMB::AD(array(0, dim = c(n_regions, n_sexes)))
    dim(reordered) = c(n_regions, n_sexes)
    reordered[used, ] = comp_nLL[seq_len(n_regions_obs_use), ]
    comp_nLL = reordered
  }

  return(comp_nLL) # return negative log likelihood

} # end function

#' Composition likelihood for one-step-ahead residuals
#'
#' Same as \code{\link{Get_Comp_Likelihoods}}, but evaluated on the flat observation vector
#' passed to \code{RTMB::oneStepPredict}, for the multinomial, Dirichlet-multinomial and
#' logistic normal likelihoods (\code{Likelihood_Type} of \code{0} to \code{4}). For the
#' logistic normal, the observations are already transformed to log ratios (last fitted bin
#' dropped) by \code{\link{pack_comp_osa}}, so only the expected values are transformed here.
#'
#' @param Exp Expected proportions \code{[n_regions x n_model_bins x n_sexes]}.
#' @param Obs Flat observation vector, already transformed for the logistic normal.
#' @param ISS Input sample size \code{[n_regions x n_sexes]}.
#' @param ln_theta Overdispersion or standard deviation \code{[n_regions x n_sexes]}, log
#'   scale.
#' @param ln_theta_agg Overdispersion or standard deviation of an aggregated composition,
#'   log scale.
#' @param LN_corr_pars Logistic normal correlation parameters
#'   \code{[n_regions x n_sexes x 3]} (default = \code{0}).
#' @param LN_corr_pars_agg Logistic normal correlation parameter of an aggregated
#'   composition (default = \code{0}).
#' @inheritParams Get_Comp_Likelihoods
#'
#' @return Negative log likelihood \code{[n_regions x n_sexes]}.
#' @keywords internal
Get_Comp_Likelihoods_OSA = function(Exp,
                                    Obs,
                                    ISS,
                                    ln_theta,
                                    ln_theta_agg,
                                    LN_corr_pars = 0,
                                    LN_corr_pars_agg = 0,
                                    Comp_Type,
                                    Likelihood_Type,
                                    n_regions,
                                    n_model_bins,
                                    n_obs_bins,
                                    n_sexes,
                                    age_or_len,
                                    AgeingError,
                                    use,
                                    addtocomp,
                                    comp_bins = NULL) {

  "c"   <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  rho_trans = function(x) 2 / (1 + exp(-2 * x)) - 1
  alr_mu    = function(p) log(p[-length(p)]) - log(p[length(p)])

  # Bin restriction, mirroring Get_Comp_Likelihoods
  fit_bins = if(is.null(comp_bins)) seq_len(n_obs_bins) else comp_bins
  n_fit_bins = length(fit_bins)
  fit_bins_joint = as.vector(outer(fit_bins, (seq_len(n_sexes) - 1) * n_obs_bins, "+"))
  restrict = !identical(as.integer(fit_bins), seq_len(n_obs_bins))

  const = addtocomp
  used  = which(use == 1)          # observed region rows
  n_ru  = length(used)             # n_regions_obs_use

  # comp_nLL AD from birth so subassignment keeps class
  comp_nLL = array(0, dim = c(n_regions, n_sexes))
  comp_nLL = RTMB::AD(comp_nLL)
  dim(comp_nLL) = c(n_regions, n_sexes)

  # predicted quantities, reshaped and cut down to the observed regions, not registered. an aggregated
  # composition is the whole model's, so it is summed over every region and sex first
  Exp          = array(Exp,          dim = c(n_regions, n_model_bins, n_sexes))
  Exp_all      = 0
  for(r in 1:n_regions) {
    for(s in 1:n_sexes) {
      Exp_all = Exp_all + Exp[r,,s] # expected numbers by bin
    } # end s loop
  } # end r loop
  Exp          = Exp[used, , , drop = FALSE]
  ISS          = array(ISS,          dim = c(n_regions, n_sexes))[used, , drop = FALSE]
  ln_theta     = array(ln_theta,     dim = c(n_regions, n_sexes))[used, , drop = FALSE]
  LN_corr_pars = array(LN_corr_pars, dim = c(n_regions, n_sexes, 3))[used, , , drop = FALSE]

  # Comp_Type 0 (aggregated)
  if(Comp_Type == 0) {

    tmp_Exp = Exp_all # every region and sex
    if(age_or_len == 0 || is.matrix(AgeingError)) tmp_Exp = as.vector(matrix(tmp_Exp, nrow = 1) %*% AgeingError)
    if(restrict) tmp_Exp = tmp_Exp[fit_bins]
    tmp_Exp = tmp_Exp / sum(tmp_Exp) # normalize once, after ageing error, as in Get_Comp_Likelihoods
    tmp_Exp = (tmp_Exp + const) / (1 + length(tmp_Exp) * const) # tmp_Exp sums to one

    if(Likelihood_Type == 0) { # Multinomial
      comp_nLL[1,1] = -dmultinom_osa(Obs, tmp_Exp, log = TRUE)
    }
    if(Likelihood_Type == 1) { # Dirichlet-multinomial
      comp_nLL[1,1] = -ddirmult_osa(Obs, tmp_Exp * exp(ln_theta_agg) * ISS[1,1], log = TRUE)
    }
    if(Likelihood_Type %in% c(2,3)) { # Logistic-normal (Obs already ALR)
      if(Likelihood_Type == 2) {
        Sigma = diag(exp(ln_theta_agg)^2, nrow = n_fit_bins)
      } else {
        LN_corr_b = rho_trans(LN_corr_pars_agg)
        Sigma = get_AR1_CorrMat(n_obs_bins, LN_corr_b) * (exp(ln_theta_agg)^2 / (1 - LN_corr_b^2))
        if(restrict) Sigma = Sigma[fit_bins, fit_bins]
      }
      Sigma = Sigma[-nrow(Sigma), -ncol(Sigma)]
      mu = alr_mu(tmp_Exp)
      comp_nLL[1,1] = -RTMB::dmvnorm(x = Obs, mu = mu, Sigma = Sigma, log = TRUE)
    }

  } # end Comp_Type 0

  # Comp_Type 1 (split sex & region)
  if(Comp_Type == 1) {
    for(s in 1:n_sexes) {
      for(r in 1:n_ru) {

        if(age_or_len == 0 || is.matrix(AgeingError)) {
          tmp_Exp = as.vector(Exp[r,,s] %*% AgeingError)
        } else {
          tmp_Exp = Exp[r,,s]
        }
        if(restrict) tmp_Exp = tmp_Exp[fit_bins]
        tmp_Exp = tmp_Exp / sum(tmp_Exp) # normalize once, after ageing error
        tmp_Exp = (tmp_Exp + const) / (1 + length(tmp_Exp) * const) # tmp_Exp sums to one

        if(Likelihood_Type %in% c(0,1)) {
          idx = seq(from = r + (s - 1) * n_ru * n_fit_bins, by = n_ru, length.out = n_fit_bins)
        }
        if(Likelihood_Type %in% c(2,3)) {
          idx = seq(from = r + (s - 1) * n_ru * (n_fit_bins - 1), by = n_ru, length.out = n_fit_bins - 1)
        }
        if(Likelihood_Type == 0) { # Multinomial
          comp_nLL[used[r],s] = -dmultinom_osa(Obs[idx], tmp_Exp, log = TRUE)
        }
        if(Likelihood_Type == 1) { # Dirichlet-multinomial
          comp_nLL[used[r],s] = -ddirmult_osa(Obs[idx], tmp_Exp * exp(ln_theta[r,s]) * ISS[r,s], log = TRUE)
        }
        if(Likelihood_Type %in% c(2,3)) { # Logistic-normal (Obs already ALR)
          if(Likelihood_Type == 2) {
            Sigma = diag(exp(ln_theta[r,s])^2, nrow = n_fit_bins)
          } else {
            LN_corr_b = rho_trans(LN_corr_pars[r,s,1])
            Sigma = get_AR1_CorrMat(n_obs_bins, LN_corr_b) * (exp(ln_theta[r,s])^2 / (1 - LN_corr_b^2))
            if(restrict) Sigma = Sigma[fit_bins, fit_bins]
          }
          Sigma = Sigma[-nrow(Sigma), -ncol(Sigma)]
          mu = alr_mu(tmp_Exp)
          comp_nLL[used[r],s] = -RTMB::dmvnorm(x = Obs[idx], mu = mu, Sigma = Sigma, log = TRUE)
        }

      } # r
    } # s
  } # end Comp_Type 1

  # Comp_Type 2 (joint sex, split region)
  if(Comp_Type == 2) {
    for(r in 1:n_ru) {

      if(age_or_len == 0 || is.matrix(AgeingError)) {
        tmp_Exp = as.vector(t(as.vector(Exp[r,,])) %*% kronecker(diag(n_sexes), AgeingError))
      } else {
        tmp_Exp = as.vector(Exp[r,,])
      }
      if(restrict) tmp_Exp = tmp_Exp[fit_bins_joint]
      tmp_Exp = tmp_Exp / sum(tmp_Exp) # normalize once, after ageing error
      tmp_Exp = (tmp_Exp + const) / (1 + length(tmp_Exp) * const) # tmp_Exp sums to one

      if(Likelihood_Type %in% c(0,1)) {
        idx = seq(from = r, by = n_ru, length.out = n_fit_bins * n_sexes)
      }
      if(Likelihood_Type %in% c(2,3,4)) {
        # joint drops a single reference bin for the whole [bin x sex] stack
        Lred = n_fit_bins * n_sexes - 1
        idx  = seq(from = r, by = n_ru, length.out = Lred)

        if(Likelihood_Type == 2) { # iid
          Sigma = diag(exp(ln_theta[r,1])^2, nrow = n_fit_bins * n_sexes)
        }
        if(Likelihood_Type == 3) { # 1D AR1
          LN_corr_b = rho_trans(LN_corr_pars[r,1,1])
          Sigma = get_AR1_CorrMat(n_obs_bins * n_sexes, LN_corr_b)
          Sigma = Sigma * (exp(ln_theta[r,1])^2 / (1 - LN_corr_b^2))
          if(restrict) Sigma = Sigma[fit_bins_joint, fit_bins_joint]
        }
        if(Likelihood_Type == 4) { # 2D AR1 (age/len x sex)
          LN_corr_b = rho_trans(LN_corr_pars[r,1,1])
          LN_corr_s = rho_trans(LN_corr_pars[r,1,2])
          mat1 = get_Constant_CorrMat(n_sexes, LN_corr_s)
          mat2 = get_AR1_CorrMat(n_obs_bins, LN_corr_b)
          Sigma = Matrix::kronecker(mat1, mat2) * (exp(ln_theta[r,1])^2 / (1 - LN_corr_s^2) / (1 - LN_corr_b^2))
          if(restrict) Sigma = Sigma[fit_bins_joint, fit_bins_joint]
        }
        Sigma = Sigma[-nrow(Sigma), -ncol(Sigma)]  # drop last row/col -> Lred x Lred
        mu = alr_mu(tmp_Exp)                        # ALR of expectation -> length Lred
      }

      if(Likelihood_Type == 0) { # Multinomial
        comp_nLL[used[r],1] = -dmultinom_osa(Obs[idx], tmp_Exp, log = TRUE)
      }
      if(Likelihood_Type == 1) { # Dirichlet-multinomial
        comp_nLL[used[r],1] = -ddirmult_osa(Obs[idx], tmp_Exp * exp(ln_theta[r,1]) * ISS[r,1], log = TRUE)
      }
      if(Likelihood_Type %in% c(2,3,4)) { # Logistic-normal (Obs already ALR)
        comp_nLL[used[r],1] = -RTMB::dmvnorm(x = Obs[idx], mu = mu, Sigma = Sigma, log = TRUE)
      }

    } # r
  } # end Comp_Type 2

  return(comp_nLL)

} # end function

# One Step Ahead Residual Packing -------------------------------------------

#' Pack observed compositions into one vector for OSA residuals
#'
#' Builds the flat observation vector for \code{RTMB::oneStepPredict}, ordered with region
#' fastest and population outermost. Discrete likelihoods are packed as counts (the
#' multinomial as \code{round(prop * ISS * Wt)} and the Dirichlet-multinomial as
#' \code{round(prop * ISS)}). The logistic normal is packed as additive log ratios (after
#' adding \code{addtocomp} and renormalizing), with the last bin as the reference and
#' dropped, since the observations cannot be changed after they are registered.
#'
#' @param ObsArr Observed proportions or counts.
#' @param ISSArr Input sample sizes.
#' @param WtArr Multinomial weights.
#' @param UseArr Indicator of the regions with observations.
#' @param TypeMat Composition type (\code{0}, \code{1} or \code{2}), see
#'   \code{\link{Get_Comp_Likelihoods}}.
#' @param LikeTypeVec Likelihood code of each fleet.
#' @param n_yrs,n_seas,n_fleets,n_sexes Model dimensions.
#' @param addtocomp Constant added to the proportions before they are normalized.
#' @param family Likelihood family to pack (default = \code{"discrete"}).
#'   \code{"discrete"} is the multinomial and Dirichlet-multinomial, while
#'   \code{"continuous"} is the logistic normal.
#' @param pop Whether the arrays have a leading population dimension
#'   (default = \code{FALSE}).
#' @param n_pop Number of populations (default = \code{1}).
#' @param return_labels Whether to also return a data frame labeling each element
#'   (population, region, year, season, fleet, sex, bin, composition type, likelihood type,
#'   family and last in group), used to label residuals in \code{\link{get_osa}}
#'   (default = \code{FALSE}).
#' @param BinsArr Bins each fleet is fit over \code{[n_obs_bins x n_fleets]}, \code{0} or
#'   \code{1} (default = \code{NULL}, all bins). Must be the same array given to
#'   \code{\link{eval_comp_osa}}.
#'
#' @return The observation vector or, when \code{return_labels = TRUE}, a list with
#'   \code{vec} and \code{labels}. \code{NULL} when no fleet uses this family.
#' @keywords internal
pack_comp_osa = function(
  ObsArr,
  ISSArr,
  WtArr,
  UseArr,
  TypeMat,
  LikeTypeVec,
  n_yrs,
  n_seas,
  n_fleets,
  n_sexes,
  addtocomp,
  family = "discrete",
  pop = FALSE,
  n_pop = 1,
  return_labels = FALSE,
  BinsArr = NULL
) {

  "c"   <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  n_obs_bins = if(pop) dim(ObsArr)[5] else dim(ObsArr)[4]

  # observed bins a fleet is fitted over. everything downstream is sized on these, so a restricted
  # fleet packs a shorter block and its ALR reference becomes the last fitted bin
  bins_of = function(f) {
    if(is.null(BinsArr)) return(seq_len(n_obs_bins))
    if(nrow(BinsArr) != n_obs_bins) {
      stop("bin selection array has ", nrow(BinsArr), " rows but the observations have ", n_obs_bins,
           " bins. The *_bins argument must be indexed on the observed bins of the data source it restricts.")
    }
    return(which(BinsArr[,f] == 1))
  }

  fam_of = function(like_type) if(like_type %in% c(0,1)) "discrete" else "continuous"

  # additive log-ratio, drop last element as reference
  alr = function(p) log(p[-length(p)]) - log(p[length(p)])

  # build the per-element label rows for one accepted (p,y,f,seas) group,
  # mirroring the exact element order used to build 'obs_counts' below
  make_labels = function(used, n_ru, comp_type, like_type, p, y, seas, f, len) {
    fit_bins = bins_of(f)   # true observed bin numbers, so labels stay comparable across fleets
    n_bins   = length(fit_bins)
    if(like_type %in% c(0,1)) { # discrete, so every fitted bin is retained
      if(comp_type == 0) {
        region = rep(used[1], n_bins)
        sex = rep(1, n_bins)
        bin = fit_bins
        last_in_group = (bin == fit_bins[n_bins])
      } else {
        region = rep(used, times = n_bins * n_sexes)
        bin    = rep(rep(fit_bins, each = n_ru), times = n_sexes)
        sex    = rep(1:n_sexes, each = n_ru * n_bins)
        if(comp_type == 1) {
          # split by sex, so each (region,sex) is its own independent multinomial,
          # so each has its own redundant/determined bin.
          last_in_group = (bin == fit_bins[n_bins])
        } else {
          # ct == 2, joint by sex, so the whole [bin x sex] stack per region is one multinomial, so only
          # the single last cell is determined, not one per sex
          last_in_group = (bin == fit_bins[n_bins]) & (sex == n_sexes)
        }
      }
    } else { # continuous (LN), where the reference bin is already ALR-dropped during packing
      if(comp_type == 0) {
        region = rep(used[1], n_bins - 1)
        sex = rep(1, n_bins - 1)
        bin = fit_bins[-n_bins]
      } else if(comp_type == 1) {
        region = rep(used, times = (n_bins - 1) * n_sexes)
        bin    = rep(rep(fit_bins[-n_bins], each = n_ru), times = n_sexes)
        sex    = rep(1:n_sexes, each = n_ru * (n_bins - 1))
      } else {
        Lred = n_bins * n_sexes - 1
        region = rep(used, times = Lred)
        pos_in_stack = rep(1:Lred, each = n_ru)
        bin = fit_bins[((pos_in_stack - 1) %% n_bins) + 1]
        sex = ((pos_in_stack - 1) %/% n_bins) + 1
      }
      last_in_group = rep(FALSE, len)
    }
    return(data.frame(
      pop = p,
      region = region,
      year = y,
      season = seas,
      fleet = f,
      sex = sex,
      bin = bin,
      comp_type = comp_type,
      likelihood_type = like_type,
      family = family,
      last_in_group = last_in_group
    ))
  }

  clean = list()
  label_rows = list()
  for(p in 1:n_pop) {
    for(y in 1:n_yrs) {
      for(f in 1:n_fleets) {
        if(fam_of(LikeTypeVec[f]) != family) next
        for(seas in 1:n_seas) {
          use_vec = if(pop) UseArr[p, , y, seas, f] else UseArr[, y, seas, f]
          if(sum(use_vec) >= 1) {
            comp_type = TypeMat[y, f]
            like_type   = LikeTypeVec[f]
            used = which(use_vec == 1)
            n_ru = length(used)
            if(pop) {
              obs_slice = ObsArr[p, used, y, seas, , , f, drop = FALSE]
            } else {
              obs_slice = ObsArr[used, y, seas, , , f, drop = FALSE]
            }
            dim(obs_slice) = c(n_ru, n_obs_bins, n_sexes)

            fit_bins = bins_of(f)
            n_bins   = length(fit_bins)
            if(n_bins < n_obs_bins) obs_slice = obs_slice[, fit_bins, , drop = FALSE]

            if(like_type %in% c(0,1)) {
              # Discrete, so scale to counts
              if(comp_type == 2) {
                # Joint by sex, so the true sample is one joint draw across sexes
                for(rr in 1:n_ru) {
                  r_orig = used[rr]
                  iss = if(pop) ISSArr[p, r_orig, y, seas, 1, f] else ISSArr[r_orig, y, seas, 1, f]
                  wt  = if(pop) WtArr[p, r_orig, y, seas, 1, f]  else WtArr[r_orig, y, seas, 1, f]
                  obs_row = as.vector(obs_slice[rr, , ])             # bin-fastest-then-sex
                  obs_prop = (obs_row + addtocomp) / sum(obs_row + addtocomp)
                  if(like_type == 0) obs_row = round(obs_prop * iss * wt)  # multinomial
                  if(like_type == 1) obs_row = round(obs_prop * iss)       # DM (no Wt)
                  for(s in 1:n_sexes) {
                    obs_slice[rr, , s] = obs_row[((s - 1) * n_bins + 1):(s * n_bins)]
                  } # end s loop
                } # end rr loop
              } else {
                # Aggregated (ct 0) / split by region and sex (ct 1), so each
                # region/sex cell is its own independent sample.
                for(rr in 1:n_ru) {
                  r_orig = used[rr]
                  for(s in 1:n_sexes) {
                    iss = if(pop) ISSArr[p, r_orig, y, seas, s, f] else ISSArr[r_orig, y, seas, s, f]
                    wt  = if(pop) WtArr[p, r_orig, y, seas, s, f]  else WtArr[r_orig, y, seas, s, f]
                    obs_prop = (obs_slice[rr, , s] + addtocomp) / sum(obs_slice[rr, , s] + addtocomp)
                    if(like_type == 0) obs_slice[rr, , s] = round(obs_prop * iss * wt)  # multinomial
                    if(like_type == 1) obs_slice[rr, , s] = round(obs_prop * iss)       # DM (no Wt)
                  } # end s loop
                } # end rr loop
              }
              obs_counts = if(comp_type == 0) as.vector(obs_slice[1, , 1]) else as.vector(obs_slice)

            } else {
              # Continuous (LN), so ALR-transform per block, drop reference bin
              # Layout mirrors the discrete path so the likelihood(just n_bins-1 instead of n_bins):
              #   ct 0: single vector, length n_bins-1
              #   ct 1: [n_ru, n_bins-1, n_sexes] as.vector (region-fastest)
              #   ct 2: per region, ALR of the full [bin x sex] stack (length n_bins*n_sexes-1), region-fastest via seq
              if(comp_type == 0) {
                obs_prop = (obs_slice[1, , 1] + addtocomp) / sum(obs_slice[1, , 1] + addtocomp)
                obs_counts = alr(as.vector(obs_prop))
              } else if(comp_type == 1) {
                # ALR each (region,sex) -> [n_ru, n_bins-1, n_sexes], as.vector col-major
                arr = array(0, dim = c(n_ru, n_bins - 1, n_sexes))
                arr = RTMB::AD(arr)
                dim(arr) = c(n_ru, n_bins - 1, n_sexes)
                for(rr in 1:n_ru) {
                  for(s in 1:n_sexes) {
                    obs_prop = (obs_slice[rr, , s] + addtocomp) / sum(obs_slice[rr, , s] + addtocomp)
                    arr[rr, , s] = alr(as.vector(obs_prop))
                  } # end s loop
                } # end rr loop
                obs_counts = as.vector(arr)          # region-fastest, matches strided idx
              } else {
                # joint, the per region ALR of the [bin x sex] stack, stored [n_ru, n_bins*n_sexes - 1]
                # and as.vector region-fastest, matching the idx = seq(from=r, by=n_ru, ...) below
                Lred = n_bins * n_sexes - 1
                arr = array(0, dim = c(n_ru, Lred))
                arr = RTMB::AD(arr)
                dim(arr) = c(n_ru, Lred)
                for(rr in 1:n_ru) {
                  obs_row = as.vector(obs_slice[rr, , ])           # bin-fastest-then-sex
                  obs_prop = (obs_row + addtocomp) / sum(obs_row + addtocomp)
                  arr[rr, ] = alr(obs_prop)
                } # end rr loop
                obs_counts = as.vector(arr)          # region-fastest
              }
            }

            clean[[length(clean) + 1]] = obs_counts
            if(return_labels) {
              label_rows[[length(label_rows) + 1]] = make_labels(used, n_ru, comp_type, like_type, p, y, seas, f, length(obs_counts))
            }
          }
        } # end seas loop
      } # end f loop
    } # end y loop
  } # end p loop
  if(length(clean) == 0) return(NULL)
  vec = do.call(c, clean)
  if(!return_labels) return(vec)
  return(list(vec = vec, labels = do.call(rbind, label_rows)))

} # end function

#' Composition negative log likelihood from the packed OSA vector
#'
#' Reads the observation vector in the order \code{\link{pack_comp_osa}} packed it, and
#' evaluates the multinomial, Dirichlet-multinomial or logistic normal likelihood of each
#' region, sex, fleet and season. The block lengths read here must match those packed, so
#' \code{BinsArr} must be the same in both.
#'
#' @param nLL_arr Array for the negative log likelihood.
#' @param tracked Flat observation vector, from \code{\link{pack_comp_osa}}.
#' @param ExpArrFn Function of \code{(p, y, seas, f)} that returns the expected composition.
#' @param UseArr Indicator of the regions with observations.
#' @param TypeMat Composition type, see \code{\link{Get_Comp_Likelihoods}}.
#' @param LikeTypeVec Likelihood code of each fleet.
#' @param ISSArr Input sample sizes.
#' @param lnThetaArr Overdispersion or standard deviation of split and joint compositions,
#'   log scale.
#' @param lnThetaAggVec Overdispersion or standard deviation of aggregated compositions, log
#'   scale.
#' @param LNcorrArr Logistic normal correlation parameters of split and joint compositions.
#' @param LNcorrAggVec Logistic normal correlation parameters of aggregated compositions.
#' @param n_regions,n_yrs,n_seas,n_fleets,n_sexes Model dimensions.
#' @param n_model_bins Number of model bins.
#' @param n_obs_bins Number of observed bins.
#' @param age_or_len \code{0} for age and \code{1} for length compositions.
#' @param AgeingErrorFn Function of \code{(y, f)} that returns the ageing error matrix of
#'   that year and fleet, or the length bin map (which ignores both).
#' @param addtocomp Constant added to the proportions before they are normalized.
#' @param BinsArr Bins each fleet is fit over \code{[n_obs_bins x n_fleets]}
#'   (default = \code{NULL}, all bins). Must be the array given to
#'   \code{\link{pack_comp_osa}}.
#' @param family Likelihood family, \code{"discrete"} or \code{"continuous"}
#'   (default = \code{"discrete"}).
#' @param zero_init Whether \code{nLL_arr} is set to zero first (default = \code{TRUE}).
#' @param pop Whether the arrays have a leading population dimension
#'   (default = \code{FALSE}).
#' @param n_pop Number of populations (default = \code{1}).
#'
#' @return \code{nLL_arr} filled with the negative log likelihood.
#' @keywords internal
eval_comp_osa = function(
  nLL_arr,
  tracked,
  ExpArrFn,
  UseArr,
  TypeMat,
  LikeTypeVec,
  ISSArr,
  lnThetaArr,
  lnThetaAggVec,
  LNcorrArr,
  LNcorrAggVec,
  n_regions,
  n_yrs,
  n_seas,
  n_fleets,
  n_sexes,
  n_model_bins,
  n_obs_bins,
  age_or_len,
  AgeingErrorFn,
  addtocomp,
  BinsArr = NULL,
  family = "discrete",
  zero_init = TRUE,
  pop = FALSE,
  n_pop = 1
) {

  "c"   <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  if(is.null(tracked)) return(nLL_arr)

  fam_of = function(like_type) if(like_type %in% c(0,1)) "discrete" else "continuous"

  # Must match pack_comp_osa exactly, or the pointer k walks out of step
  bins_of = function(f) {
    if(is.null(BinsArr)) return(seq_len(n_obs_bins))
    if(nrow(BinsArr) != n_obs_bins) {
      stop("bin selection array has ", nrow(BinsArr), " rows but the observations have ", n_obs_bins,
           " bins. The *_bins argument must be indexed on the observed bins of the data source it restricts.")
    }
    return(which(BinsArr[,f] == 1))
  }

  d = dim(nLL_arr)
  if(zero_init) {
    nLL_arr = RTMB::AD(as.vector(nLL_arr) * 0)
  } else {
    nLL_arr = RTMB::AD(as.vector(nLL_arr))
  }
  dim(nLL_arr) = d

  # loop in the order the observations were packed
  k = 1
  for(p in 1:n_pop) {
    for(y in 1:n_yrs) {
      for(f in 1:n_fleets) {
        if(fam_of(LikeTypeVec[f]) != family) next
        for(seas in 1:n_seas) {

          use_vec = if(pop) UseArr[p, , y, seas, f] else UseArr[, y, seas, f]
          if(sum(use_vec) >= 1) {

            comp_type = TypeMat[y, f]
            like_type   = LikeTypeVec[f]
            n_ru = sum(use_vec == 1)

            fit_bins = bins_of(f)
            n_bins   = length(fit_bins)

            # slice length depends on family + comp type (LN drops ALR reference)
            if(like_type %in% c(0,1)) {
              slice_length = if(comp_type == 0) n_bins else n_ru * n_bins * n_sexes
            } else { # LN
              if(comp_type == 0) {
                slice_length = (n_bins - 1)
              } else if(comp_type == 1) {
                slice_length = n_ru * (n_bins - 1) * n_sexes
              } else {
                slice_length = n_ru * (n_bins * n_sexes - 1)
              }
            }

            active_obs_slice = tracked[seq.int(from = k, length.out = slice_length)]

            tmp_AgeingError = if(is.null(AgeingErrorFn)) NA else AgeingErrorFn(y, f)

            ISS_g          = if(pop) ISSArr[p, , y, seas, , f] else ISSArr[, y, seas, , f]
            ln_theta_g     = if(pop) lnThetaArr[p, , , f]      else lnThetaArr[, , f]
            ln_theta_agg_g = if(pop) lnThetaAggVec[p, f]       else lnThetaAggVec[f]
            LNcorr_g       = if(pop) LNcorrArr[p, , , f, ]     else LNcorrArr[, , f, ]
            LNcorr_agg_g   = if(pop) LNcorrAggVec[p, f]        else LNcorrAggVec[f]

            comp_out = Get_Comp_Likelihoods_OSA(
              Exp = ExpArrFn(p, y, seas, f),
              Obs = active_obs_slice,
              ISS = ISS_g,
              ln_theta = ln_theta_g,
              ln_theta_agg = ln_theta_agg_g,
              LN_corr_pars = LNcorr_g,
              LN_corr_pars_agg = LNcorr_agg_g,
              Comp_Type = comp_type,
              Likelihood_Type = like_type,
              n_regions = n_regions,
              n_model_bins = n_model_bins,
              n_obs_bins = n_obs_bins,
              n_sexes = n_sexes,
              age_or_len = age_or_len,
              AgeingError = tmp_AgeingError,
              use = use_vec,
              addtocomp = addtocomp,
              comp_bins = if(n_bins < n_obs_bins) fit_bins else NULL
            )

            if(pop) {
              nLL_arr[p, , y, seas, , f] = comp_out
            } else {
              nLL_arr[, y, seas, , f]    = comp_out
            }

            k = k + slice_length
          }
        } # end seas loop
      } # end f loop
    } # end y loop
  } # end p loop
  return(nLL_arr)

} # end function

#' Expected composition numbers for the seasons an observation is fit to
#'
#' A composition fit as \code{"aggSeas"} is compared to numbers summed over all seasons of
#' the year before they are made into proportions, while one fit as \code{"spltSeas"} uses
#' its own season.
#'
#' @param ExpArr Predicted numbers
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_bins x n_sexes x n_fleets]}.
#' @param y Year index of the observation.
#' @param seas Season index of the observation.
#' @param f Fleet index of the observation.
#' @param seas_agg Whether the observation is a total over seasons (\code{1}) or not
#'   (\code{0}).
#' @param p Population index (default = \code{NULL}, summed over populations for a regional
#'   data source).
#'
#' @return Predicted numbers \code{[n_regions x n_bins x n_sexes]}.
#'
#' @keywords internal
get_seas_comp_exp = function(ExpArr, y, seas, f, seas_agg, p = NULL) {

  if(is.null(p)) { # regional, summed across populations
    if(seas_agg == 1) {
      apply(ExpArr[,,y,,,,f, drop = FALSE], c(2,5,6), sum)
    } else {
      apply(ExpArr[,,y,seas,,,f, drop = FALSE], 2:7, sum)
    }
  } else {
    if(seas_agg == 1) {
      apply(ExpArr[p,,y,,,,f, drop = FALSE], c(2,5,6), sum)
    } else {
      ExpArr[p,,y,seas,,,f]
    }
  }

} # end get_seas_comp_exp

# Composition Data Source Drivers -------------------------------------------

#' Negative log likelihood of one composition data source
#'
#' Loops over every year, season, fleet (and population, for a population-specific data
#' source) of one composition data source, and calls \code{\link{Get_Comp_Likelihoods}} on
#' each cell that is fit. Used for the retained, discard and survey compositions, for ages
#' and lengths, regional and population-specific.
#'
#' @param nLL_arr Negative log likelihood array
#'   \code{[n_regions x n_yrs x n_seas x n_sexes x n_fleets]}, with a leading population
#'   dimension when \code{pop = TRUE}.
#' @param ObsArr Observed compositions.
#' @param ExpArr Predicted numbers the compositions are formed from (catch, discards or
#'   survey available numbers at age or length).
#' @param UseArr Indicator of the cells that are fit.
#' @param ISSArr Input sample size.
#' @param WtArr Multinomial weight.
#' @param TypeMat Composition type of each year and fleet \code{[n_yrs x n_fleets]}, see
#'   \code{\link{Get_Comp_Likelihoods}}.
#' @param LikeTypeVec Likelihood code of each fleet.
#' @param lnThetaArr Overdispersion or standard deviation of split and joint compositions,
#'   log scale.
#' @param lnThetaAggVec Overdispersion or standard deviation of aggregated compositions, log
#'   scale.
#' @param LNcorrArr Logistic normal correlation parameters of split and joint compositions.
#' @param LNcorrAggVec Logistic normal correlation parameters of aggregated compositions.
#' @param age_or_len \code{0} for age and \code{1} for length compositions.
#' @param n_model_bins Number of model bins (\code{n_ages} or \code{n_lens}).
#' @param comp_bins_spec Bins each fleet is fit over \code{[n_obs_bins x n_fleets]},
#'   \code{0} or \code{1}. All ones fits every bin.
#' @param AgeingErrorArr Ageing error \code{[n_yrs x n_model_bins x n_obs_bins x n_fleets]},
#'   only used for age compositions (default = \code{NULL}).
#' @param LenBinMap_fn Function of \code{(y, f)} that returns the map from model to observed
#'   length bins, only used for length compositions (default returns \code{NA}, where the
#'   observed bins are the model bins).
#' @param n_pop Number of populations.
#' @param n_regions Number of regions.
#' @param n_yrs Number of years.
#' @param n_seas Number of seasons.
#' @param n_fleets Number of fleets.
#' @param n_sexes Number of sexes.
#' @param pop Whether this is a population-specific data source, with a leading population
#'   dimension (default = \code{FALSE}).
#' @param addtocomp Constant added to compositions (default = \code{0}).
#' @param comp_const_obs Whether \code{addtocomp} is added to the observed proportions, see
#'   \code{\link{Get_Comp_Likelihoods}} (default = \code{1}).
#' @param do_internal_comp_osa Whether to evaluate the data source from the OSA observation
#'   vectors with \code{\link{eval_comp_source_osa}} (default = \code{FALSE}).
#' @param tracked_discrete Registered observation vector of the discrete likelihoods, only
#'   used for OSA residuals (default = \code{NULL}).
#' @param tracked_continuous Registered observation vector of the continuous likelihoods,
#'   only used for OSA residuals (default = \code{NULL}).
#' @param seas_agg Whether each fleet is fit to a total over seasons (\code{1}) or to its
#'   own season (\code{0}) (default = \code{0}).
#'
#' @return \code{nLL_arr}, filled.
#' @keywords internal
get_comp_source_nLL = function(
  nLL_arr,
  ObsArr,
  ExpArr,
  UseArr,
  ISSArr,
  WtArr,
  TypeMat,
  LikeTypeVec,
  lnThetaArr,
  lnThetaAggVec,
  LNcorrArr,
  LNcorrAggVec,
  age_or_len,
  n_model_bins,
  comp_bins_spec,
  AgeingErrorArr = NULL,
  LenBinMap_fn = function(y, f) NA,
  n_pop,
  n_regions,
  n_yrs,
  n_seas,
  n_fleets,
  n_sexes,
  pop = FALSE,
  addtocomp = 0,
  comp_const_obs = 1,
  do_internal_comp_osa = FALSE,
  tracked_discrete = NULL,
  tracked_continuous = NULL,
  seas_agg = 0
) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # with nothing fit there are no observations to read, and a model without this data source has none
  if(!any(UseArr == 1)) return(nLL_arr)

  seas_agg = rep_len(seas_agg, n_fleets) # a single setting stands for every fleet

  # observed bins sit one dim later when the data source is population-specific
  n_obs_bins = if(pop) dim(ObsArr)[5] else dim(ObsArr)[4]

  # the OSA route reads the vectors the call site registered rather than looping cells
  if(do_internal_comp_osa == TRUE) {

    osa_nLL = eval_comp_source_osa(
      nLL_arr = nLL_arr, # container
      tracked_discrete = tracked_discrete, # registered discrete observations
      tracked_continuous = tracked_continuous, # registered continuous observations
      ObsArr = ObsArr, # observed compositions
      ExpArr = ExpArr, # predicted numbers
      UseArr = UseArr, # cells that are fit
      TypeMat = TypeMat, # how the compositions are split
      LikeTypeVec = LikeTypeVec, # likelihood for each fleet
      ISSArr = ISSArr, # input sample size
      lnThetaArr = lnThetaArr, # dispersion, split compositions
      lnThetaAggVec = lnThetaAggVec, # dispersion, aggregated compositions
      LNcorrArr = LNcorrArr, # correlation, split compositions
      LNcorrAggVec = LNcorrAggVec, # correlation, aggregated compositions
      age_or_len = age_or_len, # ages or lengths
      n_model_bins = n_model_bins, # model bins
      comp_bins_spec = comp_bins_spec, # bins this data source is fit over
      AgeingErrorArr = AgeingErrorArr, # ageing error
      LenBinMap_fn = LenBinMap_fn, # model bin to observed bin map
      n_pop = n_pop,
      n_regions = n_regions,
      n_yrs = n_yrs,
      n_seas = n_seas,
      n_fleets = n_fleets,
      n_sexes = n_sexes,
      pop = pop, # population-specific or regional
      addtocomp = addtocomp,
      seas_agg = seas_agg # whether the source is fit as a season total
    )

    return(osa_nLL)

  } # end if doing OSA

  # age comps read ageing error, length comps read the length bin map
  ageing_error = function(y, f) if(age_or_len == 0) AgeingErrorArr[y,,,f] else LenBinMap_fn(y, f)

  if(pop) {

    for(p in 1:n_pop) {
      for(y in 1:n_yrs) {
        for(f in 1:n_fleets) {
          for(seas in 1:n_seas) {

            if(sum(UseArr[p,,y,seas,f]) < 1) next # nothing fit in this cell

            nLL_arr[p,,y,seas,,f] = Get_Comp_Likelihoods(
              comp_const_obs = comp_const_obs,
              Exp = get_seas_comp_exp(ExpArr, y, seas, f, seas_agg[f], p), # predicted numbers
              Obs = ObsArr[p,,y,seas,,,f], # observed compositions
              ISS = ISSArr[p,,y,seas,,f], # input sample size
              Wt_Mltnml = WtArr[p,,y,seas,,f], # multinomial weight
              Comp_Type = TypeMat[y,f], # how the compositions are split
              Likelihood_Type = LikeTypeVec[f], # likelihood for this fleet
              ln_theta = lnThetaArr[p,,,f], # dispersion, split compositions
              ln_theta_agg = lnThetaAggVec[p,f], # dispersion, aggregated compositions
              LN_corr_pars = LNcorrArr[p,,,f,], # correlation, split compositions
              LN_corr_pars_agg = LNcorrAggVec[p,f], # correlation, aggregated compositions
              n_regions = n_regions,
              n_sexes = n_sexes,
              age_or_len = age_or_len, # ages or lengths
              AgeingError = ageing_error(y, f), # ageing error or length bin map
              use = UseArr[p,,y,seas,f], # cells that are fit
              n_model_bins = n_model_bins,
              n_obs_bins = n_obs_bins,
              addtocomp = addtocomp,
              comp_bins = fleet_bins_or_null(comp_bins_spec, f) # bins this fleet is fit over
            )

          } # end seas loop
        } # end f loop
      } # end y loop
    } # end p loop

  } else {

    for(y in 1:n_yrs) {
      for(f in 1:n_fleets) {
        for(seas in 1:n_seas) {

          if(sum(UseArr[,y,seas,f]) < 1) next # nothing fit in this cell

          nLL_arr[,y,seas,,f] = Get_Comp_Likelihoods(
            comp_const_obs = comp_const_obs,
            Exp = get_seas_comp_exp(ExpArr, y, seas, f, seas_agg[f]), # predicted numbers, summed across populations
            Obs = ObsArr[,y,seas,,,f], # observed compositions
            ISS = ISSArr[,y,seas,,f], # input sample size
            Wt_Mltnml = WtArr[,y,seas,,f], # multinomial weight
            Comp_Type = TypeMat[y,f], # how the compositions are split
            Likelihood_Type = LikeTypeVec[f], # likelihood for this fleet
            ln_theta = lnThetaArr[,,f], # dispersion, split compositions
            ln_theta_agg = lnThetaAggVec[f], # dispersion, aggregated compositions
            LN_corr_pars = LNcorrArr[,,f,], # correlation, split compositions
            LN_corr_pars_agg = LNcorrAggVec[f], # correlation, aggregated compositions
            n_regions = n_regions,
            n_sexes = n_sexes,
            age_or_len = age_or_len, # ages or lengths
            AgeingError = ageing_error(y, f), # ageing error or length bin map
            use = UseArr[,y,seas,f], # cells that are fit
            n_model_bins = n_model_bins,
            n_obs_bins = n_obs_bins,
            addtocomp = addtocomp,
            comp_bins = fleet_bins_or_null(comp_bins_spec, f) # bins this fleet is fit over
          )

        } # end seas loop
      } # end f loop
    } # end y loop

  } # end regional data source

  return(nLL_arr)

} # end function

#' Pack one composition data source for OSA residuals
#'
#' Builds the two observation vectors for \code{\link[RTMB]{oneStepPredict}}, one for fleets
#' with a discrete likelihood and one for fleets with a continuous likelihood (either is
#' \code{NULL} when no fleet uses that family). The vectors are registered with
#' \code{\link[RTMB]{OBS}} where this function is called, since \code{OBS} names each
#' observation after the variable it is called on, which \code{\link{get_osa}} uses to find
#' each data source.
#'
#' @inheritParams get_comp_source_nLL
#' @return A list with \code{discrete} and \code{continuous}.
#' @keywords internal
pack_comp_source_osa = function(
  ObsArr,
  ISSArr,
  WtArr,
  UseArr,
  TypeMat,
  LikeTypeVec,
  comp_bins_spec,
  n_yrs,
  n_seas,
  n_fleets,
  n_sexes,
  n_pop = 1,
  pop = FALSE,
  addtocomp = 0,
  do_internal_comp_osa = FALSE
) {

  # nothing to register when the direct likelihood is in use, or when nothing is fit
  if(do_internal_comp_osa == FALSE || !any(UseArr == 1)) return(list(discrete = NULL, continuous = NULL))

  BinsArr = bins_or_null(comp_bins_spec) # NULL when the whole bin range is fit

  # fleets on a discrete likelihood
  tracked_discrete = pack_comp_osa(
    ObsArr = ObsArr, # observed compositions
    ISSArr = ISSArr, # input sample size
    WtArr = WtArr, # multinomial weight
    UseArr = UseArr, # cells that are fit
    TypeMat = TypeMat, # how the compositions are split
    LikeTypeVec = LikeTypeVec, # likelihood for each fleet
    n_yrs = n_yrs,
    n_seas = n_seas,
    n_fleets = n_fleets,
    n_sexes = n_sexes,
    addtocomp = addtocomp,
    family = "discrete",
    pop = pop, # population-specific or regional
    n_pop = n_pop,
    BinsArr = BinsArr # bins this data source is fit over
  )

  # fleets on a continuous likelihood
  tracked_continuous = pack_comp_osa(
    ObsArr = ObsArr, # observed compositions
    ISSArr = ISSArr, # input sample size
    WtArr = WtArr, # multinomial weight
    UseArr = UseArr, # cells that are fit
    TypeMat = TypeMat, # how the compositions are split
    LikeTypeVec = LikeTypeVec, # likelihood for each fleet
    n_yrs = n_yrs,
    n_seas = n_seas,
    n_fleets = n_fleets,
    n_sexes = n_sexes,
    addtocomp = addtocomp,
    family = "continuous",
    pop = pop, # population-specific or regional
    n_pop = n_pop,
    BinsArr = BinsArr # bins this data source is fit over
  )

  return(list(discrete = tracked_discrete, continuous = tracked_continuous))

} # end function

#' Evaluate one composition data source from its OSA observation vectors
#'
#' Runs \code{\link{eval_comp_osa}} over the discrete fleets and then the continuous fleets,
#' on the vectors from \code{\link{pack_comp_source_osa}}. The two families are added
#' together in \code{nLL_arr}.
#'
#' @param tracked_discrete Registered observation vector of the discrete likelihoods, or
#'   \code{NULL} when no fleet uses that family.
#' @param tracked_continuous Registered observation vector of the continuous likelihoods, or
#'   \code{NULL} when no fleet uses that family.
#' @inheritParams get_comp_source_nLL
#' @return \code{nLL_arr}, filled.
#' @keywords internal
eval_comp_source_osa = function(
  nLL_arr,
  tracked_discrete,
  tracked_continuous,
  ObsArr,
  ExpArr,
  UseArr,
  TypeMat,
  LikeTypeVec,
  ISSArr,
  lnThetaArr,
  lnThetaAggVec,
  LNcorrArr,
  LNcorrAggVec,
  age_or_len,
  n_model_bins,
  comp_bins_spec,
  AgeingErrorArr = NULL,
  LenBinMap_fn = function(y, f) NA,
  n_pop,
  n_regions,
  n_yrs,
  n_seas,
  n_fleets,
  n_sexes,
  pop = FALSE,
  addtocomp = 0,
  seas_agg = 0
) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  seas_agg = rep_len(seas_agg, n_fleets) # a single setting stands for every fleet

  # a data source with nothing fit never reads its observations
  if(!any(UseArr == 1)) return(nLL_arr)

  BinsArr = bins_or_null(comp_bins_spec) # NULL when the whole bin range is fit
  n_obs_bins = if(pop) dim(ObsArr)[5] else dim(ObsArr)[4] # observed bins sit one dim later for a population data source

  # age comps read ageing error, length comps read the length bin map
  AgeingErrorFn = if(age_or_len == 0) function(y, f) AgeingErrorArr[y,,,f] else LenBinMap_fn

  # predicted numbers in one cell, summed across populations unless the data source is population-specific
  if(pop) {
    ExpArrFn = function(p, y, seas, f) {
      tmp_exp = get_seas_comp_exp(ExpArr, y, seas, f, seas_agg[f], p)
      dim(tmp_exp) = c(n_regions, n_model_bins, n_sexes)
      return(tmp_exp)
    }
  } else {
    ExpArrFn = function(p, y, seas, f) get_seas_comp_exp(ExpArr, y, seas, f, seas_agg[f])
  }

  # discrete fleets zero the container they fill
  if(!is.null(tracked_discrete)) {

    nLL_arr = eval_comp_osa(
      nLL_arr = nLL_arr, # container
      tracked = tracked_discrete, # registered observations
      ExpArrFn = ExpArrFn, # predicted numbers in one cell
      UseArr = UseArr, # cells that are fit
      TypeMat = TypeMat, # how the compositions are split
      LikeTypeVec = LikeTypeVec, # likelihood for each fleet
      ISSArr = ISSArr, # input sample size
      lnThetaArr = lnThetaArr, # dispersion, split compositions
      lnThetaAggVec = lnThetaAggVec, # dispersion, aggregated compositions
      LNcorrArr = LNcorrArr, # correlation, split compositions
      LNcorrAggVec = LNcorrAggVec, # correlation, aggregated compositions
      n_regions = n_regions,
      n_yrs = n_yrs,
      n_seas = n_seas,
      n_fleets = n_fleets,
      n_sexes = n_sexes,
      n_model_bins = n_model_bins, # model bins
      n_obs_bins = n_obs_bins, # observed bins
      age_or_len = age_or_len, # ages or lengths
      AgeingErrorFn = AgeingErrorFn, # ageing error or length bin map
      addtocomp = addtocomp,
      family = "discrete",
      zero_init = TRUE, # whether to zero the container first
      pop = pop, # population-specific or regional
      n_pop = n_pop,
      BinsArr = BinsArr # bins this data source is fit over
    )

  } # end discrete fleets

  # the discrete fleets above already filled nLL_arr, so the continuous ones add into it
  if(!is.null(tracked_continuous)) {

    nLL_arr = eval_comp_osa(
      nLL_arr = nLL_arr, # container
      tracked = tracked_continuous, # registered observations
      ExpArrFn = ExpArrFn, # predicted numbers in one cell
      UseArr = UseArr, # cells that are fit
      TypeMat = TypeMat, # how the compositions are split
      LikeTypeVec = LikeTypeVec, # likelihood for each fleet
      ISSArr = ISSArr, # input sample size
      lnThetaArr = lnThetaArr, # dispersion, split compositions
      lnThetaAggVec = lnThetaAggVec, # dispersion, aggregated compositions
      LNcorrArr = LNcorrArr, # correlation, split compositions
      LNcorrAggVec = LNcorrAggVec, # correlation, aggregated compositions
      n_regions = n_regions,
      n_yrs = n_yrs,
      n_seas = n_seas,
      n_fleets = n_fleets,
      n_sexes = n_sexes,
      n_model_bins = n_model_bins, # model bins
      n_obs_bins = n_obs_bins, # observed bins
      age_or_len = age_or_len, # ages or lengths
      AgeingErrorFn = AgeingErrorFn, # ageing error or length bin map
      addtocomp = addtocomp,
      family = "continuous",
      zero_init = is.null(tracked_discrete), # whether to zero the container first
      pop = pop, # population-specific or regional
      n_pop = n_pop,
      BinsArr = BinsArr # bins this data source is fit over
    )

  } # end continuous fleets

  return(nLL_arr)

} # end function
