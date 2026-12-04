# Stage 2 of 3: objective function
#
# Every prior and penalty in the objective, one small function each. These return positive log
# likelihoods and the objective negates them.

# Selectivity Smoothness ----------------------------------------------------

#' Compute a model-agnostic selectivity smoothness / dome-shape penalty (Positive Scale)
#'
#' Regularization penalty operating directly on a realized selectivity-at-bin-at-year
#' surface, rather than on any particular parameterization's deviations. Because it
#' only ever looks at the resulting selectivity values, it applies uniformly to any
#' selectivity functional form and any fleet, called once per fleet from the
#' "Selectivity Smoothness Penalty" section of \code{SPoRC_rtmb.R}.
#'
#' @param sel_vals Array of selectivity values dimensioned \code{[1, year, bin, sex, 1]}.
#'   Evaluated on the log scale internally.
#' @param wt_bin_curve Non-negative weight on the age/bin curvature penalty: the
#'   sum of squared second differences of log-selectivity across bins, within each
#'   year, normalized by the number of bins. Penalizes jagged (non-smooth)
#'   selectivity-at-age curves. \code{0} (default) disables this term. Requires at
#'   least 3 bins to have any effect.
#' @param wt_bin_diff Non-negative weight on the unconditional bin first-difference
#'   penalty: the sum of squared first differences of log-selectivity across bins,
#'   within each year, normalized by the number of bins. Unlike \code{wt_dome}
#'   (which only penalizes decreases), both increases and decreases contribute. Requires at least 2 bins to have any
#'   effect.
#' @param wt_yr_diff Non-negative weight on the inter-annual first-difference
#'   penalty: the sum of squared first differences of log-selectivity across years,
#'   within each bin, normalized by the number of years. Penalizes abrupt year-to-year jumps in
#'   selectivity-at-bin. \code{0} (default) disables this term. Requires at least 2
#'   years to have any effect.
#' @param wt_yr_curve Non-negative weight on the inter-annual second-difference
#'   (smoothness) penalty: the sum of squared second differences of log-selectivity
#'   across years, within each bin, normalized by the number of years. Penalizes jagged (non-smooth) year-to-year
#'   selectivity trajectories. \code{0} (default) disables this term. Requires at
#'   least 3 years to have any effect.
#' @param wt_dome Non-negative weight on the dome-shape (non-monotonicity) penalty:
#'   for each year, penalizes any decrease in log-selectivity moving from one bin to
#'   the next (i.e. discourages, but does not forbid, dome shaped dynamics. \code{0} (default) disables this term.
#' @param wt_mean_center Non-negative weight on a per-year mean-centering
#'   (sum-to-zero) regularization: for each year, penalizes the squared mean of
#'   log-selectivity across bins. \code{0} (default) disables this term;
#'   set to \code{10000}.
#' @param normalize Logical. If \code{TRUE} (default), \code{wt_bin_curve} is
#'   divided by the number of bins the penalties act over and
#'   \code{wt_yr_diff}/\code{wt_yr_curve} are divided by the number of years.
#'   \code{SPoRC_rtmb.R} always calls this with \code{normalize = TRUE}.
#' @param bin_range Length-two vector giving the first and last bin the
#'   penalties act over, or \code{NULL} (default) for every bin. Restricting the
#'   range is how a shape penalty is confined to the older ages where a curve is
#'   expected to flatten, without constraining the ascending limb.
#'
#' @details Every \code{wt_} argument accepts either a single number applied to
#'   all years, or a vector with one value per year. A per-year vector lets a
#'   penalty act only in the years where selectivity is allowed to change, or
#'   act with a different strength in each year, which is how a random walk with
#'   a year-specific standard deviation is expressed: set the year's weight to
#'   \code{1 / (2 * sigma^2)} and pass \code{normalize = FALSE}. Years whose
#'   weight is zero are skipped entirely.
#'
#' @return Numeric scalar: the positive log-likelihood contribution from the
#'   requested penalty terms. Negated externally to form the negative log-likelihood.
#'
#' @keywords internal
#' @import RTMB
Get_Selex_Smoothness_Penalty <- function(
  sel_vals,
  wt_bin_curve = 0,
  wt_bin_diff = 0,
  wt_yr_diff = 0,
  wt_yr_curve = 0,
  wt_dome = 0,
  wt_mean_center = 0,
  normalize = TRUE,
  bin_range = NULL,
  yr_diff_ref = NULL
) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  loglik = 0 # initialize likelihood (positive scale, negated by the caller)

  n_yrs = dim(sel_vals)[2]
  n_bins = dim(sel_vals)[3]
  n_sexes = dim(sel_vals)[4]

  # a weight is one number for the whole series or one per year, so a penalty can be switched off in
  # some years or made stronger in others
  expand_wt = function(w) if(length(w) == 1) rep(w, n_yrs) else w
  wt_bin_curve = expand_wt(wt_bin_curve)
  wt_bin_diff = expand_wt(wt_bin_diff)
  wt_yr_diff = expand_wt(wt_yr_diff)
  wt_yr_curve = expand_wt(wt_yr_curve)
  wt_dome = expand_wt(wt_dome)
  wt_mean_center = expand_wt(wt_mean_center)

  # bin_range and normalize are either one setting shared by every term or a named list giving each
  # its own, so a shape penalty on the older ages and a walk over every age can be set together
  get_bins = function(term) {
    br = if(is.list(bin_range)) bin_range[[term]] else bin_range
    if(is.null(br)) return(c(1, n_bins))
    c(max(1, br[1]), min(n_bins, br[2]))
  }
  get_norm = function(term) {
    nz = if(is.list(normalize)) normalize[[term]] else normalize
    if(is.null(nz)) TRUE else nz
  }

  bins = get_bins("smooth_bin_curve")
  b_lo = bins[1]
  b_hi = bins[2]
  bin_norm = if(get_norm("smooth_bin_curve")) b_hi - b_lo + 1 else 1
  if(any(wt_bin_curve != 0) && (b_hi - b_lo + 1) >= 3) { # age/bin curvature (second difference across bins)
    for(s in 1:n_sexes) {
      for(y in 1:n_yrs) {
        if(wt_bin_curve[y] == 0) next
        for(b in (b_lo + 1):(b_hi - 1)) {
          bin_penalty = log(sel_vals[1,y,b + 1,s,1]) - 2 * log(sel_vals[1,y,b,s,1]) + log(sel_vals[1,y,b - 1,s,1])
          loglik = loglik - wt_bin_curve[y] / bin_norm * bin_penalty^2
        } # end b loop
      } # end y loop
    } # end s loop
  }

  bins = get_bins("smooth_bin_diff")
  b_lo = bins[1]
  b_hi = bins[2]
  bin_norm = if(get_norm("smooth_bin_diff")) b_hi - b_lo + 1 else 1
  if(any(wt_bin_diff != 0) && (b_hi - b_lo + 1) >= 2) { # unconditional bin first-difference (both directions penalized, unlike wt_dome)
    for(s in 1:n_sexes) {
      for(y in 1:n_yrs) {
        if(wt_bin_diff[y] == 0) next
        for(b in b_lo:(b_hi - 1)) {
          bin_diff_penalty = log(sel_vals[1,y,b,s,1]) - log(sel_vals[1,y,b + 1,s,1])
          loglik = loglik - wt_bin_diff[y] / bin_norm * bin_diff_penalty^2
        } # end b loop
      } # end y loop
    } # end s loop
  }

  bins = get_bins("smooth_yr_diff")
  b_lo = bins[1]
  b_hi = bins[2]
  yr_norm = if(get_norm("smooth_yr_diff")) n_yrs else 1

  # a walk has no previous value in its first year, so that year is usually unpenalized. a reference
  # value instead pulls the first penalized year toward it on the log scale
  yr_ref_first = if(is.null(yr_diff_ref)) 0 else which(wt_yr_diff != 0)[1]
  yr_ref = if(is.null(yr_diff_ref)) NULL else rep(yr_diff_ref, length.out = n_bins)
  if(any(wt_yr_diff != 0) && n_yrs >= 2) { # inter-annual first difference
    for(s in 1:n_sexes) {
      for(b in b_lo:b_hi) {
        for(y in 1:n_yrs) {
          if(wt_yr_diff[y] == 0) next
          if(y == 1 && y != yr_ref_first) next
          prev_sel = if(y == yr_ref_first) yr_ref[b] else log(sel_vals[1,y - 1,b,s,1])
          yr_diff_penalty = log(sel_vals[1,y,b,s,1]) - prev_sel
          loglik = loglik - wt_yr_diff[y] / yr_norm * yr_diff_penalty^2
        } # end y loop
      } # end b loop
    } # end s loop
  }

  bins = get_bins("smooth_yr_curve")
  b_lo = bins[1]
  b_hi = bins[2]
  yr_norm = if(get_norm("smooth_yr_curve")) n_yrs else 1
  if(any(wt_yr_curve != 0) && n_yrs >= 3) { # inter-annual second difference / smoothness
    for(s in 1:n_sexes) {
      for(b in b_lo:b_hi) {
        for(y in 2:(n_yrs - 1)) {
          if(wt_yr_curve[y] == 0) next
          year_penalty = log(sel_vals[1,y + 1,b,s,1]) - 2 * log(sel_vals[1,y,b,s,1]) + log(sel_vals[1,y - 1,b,s,1])
          loglik = loglik - wt_yr_curve[y] / yr_norm * year_penalty^2
        } # end y loop
      } # end b loop
    } # end s loop
  }

  bins = get_bins("smooth_dome")
  b_lo = bins[1]
  b_hi = bins[2]
  if(any(wt_dome != 0) && (b_hi - b_lo + 1) >= 2) { # dome-shape / non-monotonicity, within each year
    for(s in 1:n_sexes) {
      for(y in 1:n_yrs) {
        if(wt_dome[y] == 0) next
        for(b in b_lo:(b_hi - 1)) {
          decrease = max(log(sel_vals[1,y,b,s,1]) - log(sel_vals[1,y,b + 1,s,1]), 0) # only decreases contribute
          loglik = loglik - wt_dome[y] * decrease^2
        } # end b loop
      } # end y loop
    } # end s loop
  }

  if(any(wt_mean_center != 0)) { # per-year mean-centering / sum-to-zero regularization
    bins = get_bins("smooth_mean_center")
    for(s in 1:n_sexes) {
      for(y in 1:n_yrs) {
        if(wt_mean_center[y] == 0) next
        z = mean(log(sel_vals[1,y,bins[1]:bins[2],s,1]))
        loglik = loglik - wt_mean_center[y] * z^2
      } # end y loop
    } # end s loop
  }

  return(loglik)
} # return log likelihood

# Process Error Penalties ---------------------------------------------------

#' Compute Process Error Log-Likelihood for a Deviation Surface (Positive Scale)
#'
#' The positive log-likelihood of a surface of deviations indexed by year and a
#' second dim, under iid, random walk, 3D GMRF (marginal or conditional variance)
#' or separable 2D AR(1) process error. Selectivity deviations use it over years
#' and bins, growth's semi-parametric deviations over years and ages, and a
#' time-varying growth parameter over years alone, a surface one column wide; the
#' argument names read \code{bin} for that second dim throughout. The caller
#' negates the result.
#'
#' @param PE_model Integer process error structure: \code{1} iid, \code{2} random
#'   walk with a diffuse prior at \code{y = 1}, \code{3} and \code{4} the 3D GMRF
#'   on the marginal or conditional variance, \code{5} the separable 2D AR(1) over
#'   bins and years.
#' @param PE_pars Array of process error parameters \code{[1, par_index, sex, 1]},
#'   whose \code{par_index} slots depend on \code{PE_model}. Models 1 and 2 hold a
#'   log standard deviation in slot 1, indexed by bin. Models 3 and 4 hold the
#'   unconstrained partial correlations by bin, year and cohort in slots 1 to 3 and
#'   a log variance in slot 4. Model 5 holds the unconstrained bin and year
#'   correlations in slots 1 and 2 and a log standard deviation in slot 4.
#' @param ln_devs Array of log-scale deviations \code{[1, year, bin, sex, 1]}.
#' @param map_sel_devs Integer array \code{[fleet, year, bin, sex]} mapping the
#'   deviations to estimated parameters. Shared deviations hold the same integer,
#'   and \code{NA} entries are fixed and left out of the likelihood.
#' @param map_sel_devs_full The same map across every unit this penalty is
#'   evaluated over, that unit being the first dim: regions for selectivity,
#'   populations by region for growth. A deviation shared over those units is one
#'   parameter appearing in each of their slices, and this function runs one unit
#'   at a time, so its contribution is divided by the number holding it. Without
#'   the split, a series shared over \code{n} units is penalized \code{n} times, an
#'   implicit \eqn{\sigma / \sqrt{n}}.
#' @param rw_init_sigma Standard deviation given to the first year of a random
#'   walk. A number (5 by default) leaves that year effectively unconstrained;
#'   \code{NA} starts the walk at zero under its own sigma.
#' @param min_sel_devs_shared_bins Integer vector of the reference bin within each
#'   shared deviation group, used to subset the bin dim under process error models
#'   3 to 5. Defaults to \code{1:n_bins} when no bin sharing is set.
#'
#' @return Numeric scalar, the positive log-likelihood, negated by the caller.
#'
#' @keywords internal
#' @import RTMB
Get_PE_loglik <- function(PE_model,
                              PE_pars,
                              ln_devs,
                              map_sel_devs,
                              map_sel_devs_full,
                              min_sel_devs_shared_bins,
                              rw_init_sigma = 5
                              ) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # Note that the likelihood calculations are positive within the function,
  # because it gets converted to negative outside the wrapper function

  loglik = 0 # initialize likelihood

  # find unique selectivity deviations to penalize (sort drops NAs)
  unique_sel_devs = sort(unique(as.vector(map_sel_devs)))

  # Exit out fxn if this region x fleet slice has no estimated deviations at all.
  if(length(unique_sel_devs) == 0) return(loglik)
  n_yrs = dim(map_sel_devs)[2] # get years for indexing

  # a shared deviation is one parameter used by several units, and this runs one unit at a time, so
  # its penalty is divided between them rather than counted once each. dim 1 is the unit
  unit_of = slice.index(map_sel_devs_full, 1) # unit index of every cell
  is_est = !is.na(map_sel_devs_full)
  n_units_sharing = tapply(unit_of[is_est], map_sel_devs_full[is_est],
                           function(x) length(unique(x)))

  if(PE_model %in% c(1, 2)) {

    for(dev_idx in seq_along(unique_sel_devs)) {

      # figure out where unique sel devs first occur
      idx = which(map_sel_devs == unique_sel_devs[dev_idx], arr.ind = TRUE)[1,]
      y = idx[2] # get unique year index
      i = idx[3] # get unique age or parmeter index
      s = idx[4] # get unique sex index
      share = as.numeric(n_units_sharing[as.character(unique_sel_devs[dev_idx])]) # units holding it

      if(PE_model == 1) {
        if(y >= 1) loglik = loglik + RTMB::dnorm(ln_devs[1,y,i,s,1], 0, exp(PE_pars[1,i,s,1]), TRUE) / share
      } # iid process error

      if(PE_model == 2) {
        # the walk needs a distribution for its first year. a wide sigma leaves it unconstrained;
        # NA starts the walk at zero under its own sigma
        if(y == 1) {
          init_sd = if(is.na(rw_init_sigma)) exp(PE_pars[1,i,s,1]) else rw_init_sigma
          loglik = loglik + RTMB::dnorm(ln_devs[1,y,i,s,1], 0, init_sd, TRUE) / share
        }
        else loglik = loglik + RTMB::dnorm(ln_devs[1,y,i,s,1], ln_devs[1,y - 1,i,s,1], exp(PE_pars[1,i,s,1]), TRUE) / share
      } # end random walk process error

    } # end dev_idx loop

  } # end iid or random walk process error

  if(PE_model %in% c(3,4,5)) {

    if(PE_model == 3) Var_Type = 0 # marginal variance
    if(PE_model == 4) Var_Type = 1 # conditional variance

    # get first unique combination
    unique_comb = which(map_sel_devs == unique_sel_devs[1], arr.ind = TRUE)[1,]
    # cbind to get all unique combinations here (cbinding first one, so loop starts at 2)
    for(i in 2:length(unique_sel_devs)) unique_comb = cbind(unique_comb, which(map_sel_devs == unique_sel_devs[i], arr.ind = TRUE)[1,])

    # Next, get unique sex deviations
    unique_s = unique(unique_comb[4,])

    for(idx in seq_along(unique_s)) {

      s = unique_s[idx] # get sex index

      # the density is evaluated once per unit, so divide it between them as the iid and walk forms do
      s_levels = unique_sel_devs[unique_comb[4,] == s] # levels this sex evaluates
      share = max(as.numeric(n_units_sharing[as.character(s_levels)])) # units holding them

      # Construct precision matrix for 3d gmrf
      if(PE_model %in% c(3,4)) {

        # the precision matrix covers the bins actually penalized, one per shared group, not every bin
        Q = Get_3d_precision(n_ages = length(min_sel_devs_shared_bins), # number of ages
                             n_yrs = n_yrs,  # number of years
                             pcorr_age = PE_pars[1,1,s,1], # unconstrained partial correlation by age
                             pcorr_year = PE_pars[1,2,s,1], # unconstrained partial correlation by year
                             pcorr_cohort = PE_pars[1,3,s,1], # unconstrained partial correlation by cohort
                             ln_var_value = PE_pars[1,4,s,1], # log variance
                             Var_Type = Var_Type
                             ) # variance type, == 0 (marginal), == 1 (conditional)

        # apply gmrf likelihood
        eps_ay = as.vector(t(ln_devs[1,,min_sel_devs_shared_bins,s,1])) # convert to vector
        loglik = loglik + RTMB::dgmrf(x = eps_ay, mu = 0, Q = Q, log = TRUE) / share
      } # end if

      # 2dar1 model
      if(PE_model == 5) {
        # Function to constrain values between -1 and 1
        rho_trans = function(x) 2 / (1 + exp(-2 * x)) - 1

        # Extract out varaibles and transform into appropriate space
        eps_ya = ln_devs[1,,min_sel_devs_shared_bins,s,1] # needs to be in matrix format for dseparable
        rho_b = rho_trans(PE_pars[1,1,s,1]) # correlation across bins
        rho_y = rho_trans(PE_pars[1,2,s,1]) # correlation across years
        sigma2 = exp(PE_pars[1,4,s,1])^2 # get sigma

        # Define 2d scale
        scale = sqrt(sigma2) / sqrt(1 - rho_y^2) / sqrt(1 - rho_b^2)

        # Define ar1 separable functions
        f1 = function(x) RTMB::dautoreg(x, mu = 0, phi = rho_y, log = TRUE)
        f2 = function(x) RTMB::dautoreg(x, mu = 0, phi = rho_b, log = TRUE)
        loglik = loglik + RTMB::dseparable(f1, f2)(eps_ya, scale = scale) / share
      } # end if
    } # end idx loop

  } # end 3dgrmf or 2dar1 process error

  return(loglik)
} # return log likelihood

#' A selectivity deviation map laid out by region and fleet
#'
#' The units \code{\link{Get_PE_loglik}} divides a shared deviation's penalty
#' between, one row per region and fleet whose penalty is evaluated. A
#' deviation copied to another fleet under \code{"est_shared_f_x"} is then one
#' parameter held by both fleets and penalized once, as one shared over regions
#' already is.
#'
#' @param map Array \code{[region, year, bin, sex, fleet]} of deviation levels.
#' @param cont_tv Integer array \code{[region, fleet]} of time variation codes.
#' @param pe_wt Penalty weight by fleet; a fleet at zero is not penalized.
#'
#' @return Array \code{[n_regions * n_fleets, year, bin, sex, 1]}, unit
#'   \code{r + (f - 1) * n_regions}, \code{NA} where a unit is not penalized.
#'
#' @keywords internal
sel_devs_by_unit <- function(map, cont_tv, pe_wt) {

  n_regions <- dim(map)[1]
  n_fleets <- dim(map)[5]
  if(is.null(pe_wt)) pe_wt <- rep(1, n_fleets) # lists from before the weight existed
  out <- array(NA, dim = c(n_regions * n_fleets, dim(map)[2:4], 1))
  for(f in seq_len(n_fleets)) {
    for(r in seq_len(n_regions)) {
      if(cont_tv[r,f] == 0 || pe_wt[f] == 0) next # no penalty here
      out[r + (f - 1) * n_regions,,,,1] <- map[r,,,,f]
    } # end r loop
  } # end f loop
  out

} # end function

#' Compute Movement Process Error Log-Likelihood (Positive Scale)
#'
#' The log likelihood of \code{move_devs}, a field over origin-destination
#' pair, population, year, season, age and sex (see
#' \code{\link{do_move_re_mapping}}). Each process error block of pairs is one
#' separable Gaussian density, \code{dseparable} with a factor per dim built
#' from that dim's first level in the block: \code{dautoreg} where the dim is
#' \code{"ar1"}, \code{dmvnorm} with the unstructured correlation where the
#' dim is \code{"us"}, and a standard normal otherwise. The sd in
#' \code{PE_pars} is the conditional one, as \code{ln_sigmaNAA} is for the
#' numbers-at-age state, so for each \code{"ar1"} dim the field is scaled by
#' that sd divided by \code{sqrt(1 - rho^2)}, which gives the marginal sd.
#' With no correlation on any dim, each cell is penalized on its own, and a
#' cell left \code{NA} in \code{map_move_devs} is skipped -- this is how a
#' dsem takes over a single series. With a correlation, a block is evaluated
#' as a whole: skipped when every cell is \code{NA}, refused when only some
#' are. Returns zero when the dsem holds the density (\code{move_dsem = 1})
#' or no deviation is estimated.
#'
#' @param move_year_re,move_age_re Integer codes, \code{0} none, \code{1} iid,
#'   \code{2} ar1.
#' @param move_pop_re,move_seas_re,move_sex_re Integer codes, \code{0} none,
#'   \code{1} iid or blocks, \code{2} unstructured.
#' @param PE_pars Array \code{[n_regions x n_regions_to x 3]} of log
#'   conditional sd, unconstrained age correlation and unconstrained year
#'   correlation, shared within each process error block.
#' @param move_pop_corr_pars,move_seas_corr_pars,move_sex_corr_pars Unconstrained
#'   parameters of the unstructured correlations, read under \code{"us"}.
#' @param move_devs Array \code{[n_pop x n_regions x n_regions_to x n_years x
#'   n_seas x n_ages x n_sexes]} of movement deviations.
#' @param map_move_devs Integer mirror of the deviation map, \code{NA} where a
#'   cell is fixed or a dsem holds it.
#' @param move_pairs Integer matrix, one row per pair, giving its origin and
#'   destination.
#' @param move_pe_block Process error block of every pair.
#' @param move_pop_block,move_year_block,move_seas_block,move_age_block,move_sex_block
#'   Block of every level of the dim, \code{NA} where inactive.
#' @param move_dsem Integer flag; \code{1} when the dsem holds the density.
#'
#' @return Scalar log likelihood (positive scale).
#'
#' @keywords internal
#' @import RTMB
Get_move_PE_loglik <- function(move_year_re,
                               move_age_re,
                               move_pop_re,
                               move_seas_re,
                               move_sex_re,
                               PE_pars,
                               move_pop_corr_pars,
                               move_seas_corr_pars,
                               move_sex_corr_pars,
                               move_devs,
                               map_move_devs,
                               move_pairs,
                               move_pe_block,
                               move_pop_block,
                               move_year_block,
                               move_seas_block,
                               move_age_block,
                               move_sex_block,
                               move_dsem
                               ) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  loglik = 0 # positive here, negated by the objective
  if(move_dsem == 1 || all(is.na(map_move_devs))) return(loglik) # nothing penalized here

  # one representative level per block: the first level that falls in it
  first_of_block = function(block_of) match(seq_len(max(c(0, block_of), na.rm = TRUE)), block_of)
  pops = first_of_block(move_pop_block)
  years = first_of_block(move_year_block)
  seasons = first_of_block(move_seas_block)
  ages = first_of_block(move_age_block)
  sexes = first_of_block(move_sex_block)
  n_pops = length(pops); n_years = length(years); n_seasons = length(seasons); n_ages = length(ages); n_sexes = length(sexes)
  correlated = any(c(move_pop_re, move_year_re, move_seas_re, move_age_re, move_sex_re) == 2)

  # one density factor per dim. each one's correlation matrix is built right here, not deferred,
  # since R's lazy evaluation would otherwise build it inside dseparable's own tape
  f_iid = function(v) sum(RTMB::dnorm(v, 0, 1, TRUE)) # independent, or one block
  f_ar1 = function(rho) { force(rho); function(v) RTMB::dautoreg(v, mu = 0, phi = rho, log = TRUE) }
  f_us = function(pars, k) { C = build_us_corr(pars, k); function(v) RTMB::dmvnorm(v, Sigma = C, log = TRUE) }
  f_pop = if(move_pop_re == 2) f_us(move_pop_corr_pars, n_pops) else f_iid
  f_seas = if(move_seas_re == 2) f_us(move_seas_corr_pars, n_seasons) else f_iid
  f_sex = if(move_sex_re == 2) f_us(move_sex_corr_pars, n_sexes) else f_iid

  for(b in seq_len(max(move_pe_block))) {

    # the pairs in this block, each with its own deviations
    pairs_read = which(move_pe_block == b)
    n_pairs_read = length(pairs_read)

    # the field of this block, [pair, population, year, season, age, sex], and which of its cells are estimated
    eps = array(0, dim = c(n_pairs_read, n_pops, n_years, n_seasons, n_ages, n_sexes))
    estimated = array(FALSE, dim = dim(eps))
    for(j in 1:n_pairs_read) {
      region_from = move_pairs[pairs_read[j], 1]
      region_to = move_pairs[pairs_read[j], 2]
      eps[j,,,,,] = move_devs[pops,region_from,region_to,years,seasons,ages,sexes,drop = FALSE]
      estimated[j,,,,,] = !is.na(map_move_devs[pops,region_from,region_to,years,seasons,ages,sexes,drop = FALSE])
    } # end j loop
    if(!any(estimated)) next # the block is fixed or a dsem holds it
    region_from = move_pairs[pairs_read[1], 1]
    region_to = move_pairs[pairs_read[1], 2]
    sigma = exp(PE_pars[region_from,region_to,1]) # conditional sd, the marginal under an ar1 being larger by 1 / sqrt(1 - rho^2)

    # independent everywhere: each estimated cell on its own, so a single cell can be taken out
    if(!correlated) {
      loglik = loglik + sum(RTMB::dnorm(eps[estimated], 0, sigma, TRUE))
      next
    }
    if(!all(estimated)) stop("map_move_devs leaves some cells of a correlated movement block out of the penalty. A cell left out sits inside that joint density, so it cannot be dropped one at a time. Use iid or block forms on every dim, or leave every cell in.")

    # this block's ar1 correlations and marginal sd, then one separable density over the six dims
    rho_a = if(move_age_re == 2) rho_trans(PE_pars[region_from,region_to,2]) else 0 # age correlation
    rho_y = if(move_year_re == 2) rho_trans(PE_pars[region_from,region_to,3]) else 0 # year correlation
    scale = sigma / sqrt(1 - rho_y^2) / sqrt(1 - rho_a^2) # marginal sd, since dautoreg has unit marginal variance
    f_year = if(move_year_re == 2) f_ar1(rho_y) else f_iid
    f_age = if(move_age_re == 2) f_ar1(rho_a) else f_iid
    loglik = loglik + RTMB::dseparable(f_iid, f_pop, f_year, f_seas, f_age, f_sex)(eps, scale = scale) # pairs independent

  } # end b loop

  return(loglik)
}

#' Compute Fishing Mortality Deviation Process Error Log-Likelihood (Negative Scale)
#'
#' The negative log-likelihood of \code{ln_F_devs} under an iid, random walk or
#' AR1 process. Unlike \code{\link{Get_PE_loglik}} and
#' \code{\link{Get_move_PE_loglik}}, which return one positive scalar for the
#' caller to negate, this returns an already-negated array shaped like
#' \code{ln_F_devs}, zero where catch is not used, matching the
#' \code{Fmort_nLL} reporting.
#'
#' The walk and the AR1 do not need catch-active years to be contiguous: the
#' transition between two active years is taken over the elapsed gap between
#' them, which is the same marginal as estimating deviations for the closed years
#' and integrating them out, and reduces to the single-step transition when the
#' gap is one year.
#'
#' @param PE_model Integer process error structure: \code{1} iid, \code{2} random
#'   walk with the first active year on a diffuse \eqn{N(0, 5)}, \code{3} AR1 with
#'   the first active year drawn from its stationary marginal.
#' @param ln_sigmaF Array \code{[n_regions x n_seas x n_fish_fleets]} of log-scale
#'   process error sd.
#' @param Fdev_rho Array \code{[n_regions x n_seas x n_fish_fleets]} of
#'   unconstrained AR1 partial correlation, transformed to \eqn{(-1, 1)} here and
#'   read under \code{PE_model == 3} only.
#' @param ln_F_devs Array \code{[n_regions x n_years x n_seas x n_fish_fleets]} of
#'   log-scale fishing mortality deviations.
#' @param map_ln_F_devs Array shaped like \code{ln_F_devs} mirroring
#'   \code{$map$ln_F_devs}: an estimation index where a deviation is estimated and
#'   \code{NA} where it is fixed. Only estimated deviations are penalized and they
#'   alone form the active sequence, so a fixed cell is skipped and widens the gap
#'   between the deviations either side of it. \code{\link{do_Fmort_mapping}}
#'   builds it from the catch use indicators, estimating a deviation wherever
#'   aggregated or population-specific catch is used, or where \code{ObsCatch} is
#'   \code{NA}, which is a missing value rather than a real closure; a recorded
#'   zero is a closure and is excluded.
#' @param Fdev_pen_center Integer. \code{1} centers on the deviations' own mean,
#'   \code{0} on zero.
#'
#' @return Array shaped like \code{ln_F_devs} of the negative log-likelihood per
#'   cell.
#'
#' @keywords internal
#' @import RTMB
Get_Fdev_PE_loglik <- function(PE_model, ln_sigmaF, Fdev_rho, ln_F_devs, map_ln_F_devs, Fdev_pen_center = 0) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  rho_trans <- function(x) 2 / (1 + exp(-2 * x)) - 1 # constrain to (-1, 1)

  n_regions <- dim(ln_F_devs)[1]
  n_yrs <- dim(ln_F_devs)[2]
  n_seas <- dim(ln_F_devs)[3]
  n_fish_fleets <- dim(ln_F_devs)[4]

  # only estimated deviations are penalized, so mapping one off by hand removes its penalty too
  is_estimated <- !is.na(map_ln_F_devs)

  Fmort_nLL <- array(0, dim = dim(ln_F_devs))

  for(f in 1:n_fish_fleets) {
    for(r in 1:n_regions) {
      for(seas in 1:n_seas) {

        sigma <- exp(ln_sigmaF[r,seas,f])
        if(PE_model == 3) rho <- rho_trans(Fdev_rho[r,seas,f])

        # centering on the deviations' own mean penalizes only their spread. with a mean-plus-
        # deviations parameterization the mean already holds the level, so it is not penalized twice
        dev_mu <- 0
        if(Fdev_pen_center == 1) {
          act <- which(is_estimated[r,,seas,f])
          if(length(act) > 1) dev_mu <- sum(ln_F_devs[r,act,seas,f]) / length(act)
        }

        last_active_y <- NA # calendar year of the previous active year (NA until the first one)
        for(y in 1:n_yrs) {

          if(!is_estimated[r,y,seas,f]) next # skip cells whose deviation is fixed

          if(PE_model == 1) { # iid
            Fmort_nLL[r,y,seas,f] <- -RTMB::dnorm(ln_F_devs[r,y,seas,f], dev_mu, sigma, TRUE)
          }

          if(PE_model == 2) { # random walk
            if(is.na(last_active_y)) Fmort_nLL[r,y,seas,f] <- -RTMB::dnorm(ln_F_devs[r,y,seas,f], 0, 5, TRUE) # diffuse init
            else {
              d <- y - last_active_y # elapsed years since the previous active year
              Fmort_nLL[r,y,seas,f] <- -RTMB::dnorm(ln_F_devs[r,y,seas,f], ln_F_devs[r,last_active_y,seas,f], sigma * sqrt(d), TRUE)
            }
          }

          if(PE_model == 3) { # ar1
            if(is.na(last_active_y)) Fmort_nLL[r,y,seas,f] <- -RTMB::dnorm(ln_F_devs[r,y,seas,f], 0, sigma / sqrt(1 - rho^2), TRUE) # stationary marginal sd
            else {
              d <- y - last_active_y # elapsed years since the previous active year
              trans_sd <- sigma * sqrt((1 - rho^(2 * d)) / (1 - rho^2))
              Fmort_nLL[r,y,seas,f] <- -RTMB::dnorm(ln_F_devs[r,y,seas,f], rho^d * ln_F_devs[r,last_active_y,seas,f], trans_sd, TRUE)
            }
          }

          last_active_y <- y

        } # end y loop
      } # end seas loop
    } # end r loop
  } # end f loop

  return(Fmort_nLL)
}

# Discard and Selectivity Penalties -----------------------------------------

#' Discard mortality rate deviation penalty
#'
#' IID penalty on every estimated discard mortality rate deviation, called once
#' from the "Discard Mortality Rate (Penalty)" section of \code{SPoRC_rtmb.R}.
#'
#' The penalized set is read off \code{map_logit_dmr_devs} rather than
#' recomputed, so it always matches what is estimated, including deviations
#' mapped off by hand after setup. By default
#' \code{\link{do_dmr_dev_mapping}} estimates a deviation in every cell the
#' objective does not treat as a true closure. Discard observations are not the
#' boundary: \code{dmr} is identified through total mortality (\code{ZAA})
#' wherever a cell is fished and retention is less than one, and it cancels out
#' of \code{PredDiscard} itself.
#'
#' @param logit_dmr_devs Array \code{[region, year, season, fish_fleet]} of
#'   discard mortality rate deviations on the logit scale.
#' @param ln_sigma_dmr Array \code{[region, season, fish_fleet]} of log-sigma
#'   for the deviation penalty.
#' @param map_logit_dmr_devs Array \code{[region, year, season, fish_fleet]}
#'   mirroring \code{$map$logit_dmr_devs}: an estimation index where a deviation
#'   is estimated, \code{NA} where it is fixed.
#' @param n_fish_fleets,n_yrs,n_regions,n_seas Dimension sizes.
#'
#' @return Array \code{[region, year, season, fish_fleet]} of negative
#'   log-likelihood penalties (0 where the deviation is not estimated).
#'
#' @keywords internal
#' @import RTMB
get_dmr_penalty <- function(logit_dmr_devs, ln_sigma_dmr, map_logit_dmr_devs,
                             n_fish_fleets, n_yrs, n_regions, n_seas) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  dmr_nLL <- array(0, dim = dim(logit_dmr_devs))

  # only estimated deviations are penalized, so mapping one off by hand removes its penalty and dmr
  # falls back on logit_dmr_mean
  is_estimated <- !is.na(map_logit_dmr_devs)

  for(f in 1:n_fish_fleets) {
    for(y in 1:n_yrs) {
      for(r in 1:n_regions) {
        for(seas in 1:n_seas) {

          if(is_estimated[r,y,seas,f]) {
            dmr_nLL[r,y,seas,f] <- -RTMB::dnorm(logit_dmr_devs[r,y,seas,f], 0, exp(ln_sigma_dmr[r,seas,f]), TRUE)
          } # end if fished

        } # end seas loop
      } # end r loop
    } # y loop
  } # f loop

  return(dmr_nLL)
}

#' Prior on selectivity, on the parameters or on realized values
#'
#' Shared by the total fishery, retained fishery and survey selectivity prior
#' blocks in \code{SPoRC_rtmb.R}, since all three tables and their parameter
#' arrays are laid out over \code{[region, par, block, sex, fleet]}. Each row is
#' one prior, and its optional \code{type} column says what the row constrains.
#'
#' @param selex_prior Data frame with columns \code{region}, \code{par},
#'   \code{block}, \code{sex}, \code{fleet}, \code{mu}, \code{sd} and optionally
#'   \code{type}, one row per prior. A \code{"par"} row (the default when the
#'   column is absent) is a lognormal prior on one fixed selectivity parameter,
#'   \code{dnorm(pars[region,par,block,sex,fleet], log(mu), sd)}, with \code{mu}
#'   on the natural scale and \code{sd} on the log scale. A \code{"par_normal"}
#'   row is a normal prior on the same parameter on its natural scale,
#'   \code{dnorm(exp(pars[region,par,block,sex,fleet]), mu, sd)}, with \code{mu}
#'   and \code{sd} both on the natural scale, for a parameter estimated on the
#'   log scale such as an age at 50\% selection. A \code{"value"} row is
#'   a normal prior on the realized selectivity at one bin,
#'   \code{dnorm(sel[bin], mu, sd)}, with both on the natural scale; \code{par}
#'   then names the bin on whichever grid the data source is parameterized over,
#'   and the value is read at the first model year of \code{block}, selectivity
#'   being constant within a block. A \code{"value"} row constrains a derived
#'   quantity rather than the parameters, which is the ADMB convention of pinning
#'   survey selectivity at a reference age near one, and expresses statements no
#'   set of independent parameter priors can, such as the rank-one ridge in
#'   (a50, slope) space a logistic curve's value at one age implies.
#' @param fixed_sel_pars Array \code{[region, par, block, sex, fleet]} of fixed
#'   selectivity parameters on the log scale, read by \code{"par"} rows.
#' @param sel Array \code{[pop, region, year, seas, age, sex, fleet]} of realized
#'   age-based selectivity, read by \code{"value"} rows at pop 1 and season 1,
#'   matching the smoothness penalties.
#' @param sel_l Array \code{[region, year, len, sex, fleet]} of realized
#'   length-based selectivity, read by \code{"value"} rows in place of \code{sel}
#'   when the data source is length-based.
#' @param selex_type Integer. \code{0} reads \code{sel}, \code{1} reads
#'   \code{sel_l}.
#' @param sel_blocks Integer array \code{[region, year, fleet]} mapping model
#'   years to selectivity blocks, resolving a \code{"value"} row's \code{block} to
#'   its first year.
#' @param prior_jacobian Integer. \code{1} adds the log-Jacobian of \code{exp()}
#'   to each \code{"par_normal"} row, see \code{\link{Setup_Mod_Dim}}. \code{0}
#'   (default) adds nothing. A \code{"par"} row needs none and a \code{"value"}
#'   row has none.
#' @param jacobian_rows A \code{0} or \code{1} for each row, from
#'   \code{\link{get_prior_jacobian_rows}}, so the Jacobian is added once for
#'   each estimated parameter. \code{NULL} (default) adds it on every
#'   \code{"par_normal"} row.
#'
#' @return Numeric scalar negative log-likelihood, summed over the rows of
#'   \code{selex_prior}.
#'
#' @keywords internal
#' @import RTMB
get_selex_prior <- function(selex_prior, fixed_sel_pars, sel, sel_l, selex_type, sel_blocks, prior_jacobian = 0, jacobian_rows = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # backwards compatibility here
  row_type <- if(is.null(selex_prior$type)) rep("par", nrow(selex_prior)) else selex_prior$type

  nLL <- 0
  for(i in seq_len(nrow(selex_prior))) {
    r <- selex_prior$region[i]
    p <- selex_prior$par[i]
    b <- selex_prior$block[i]
    s <- selex_prior$sex[i]
    f <- selex_prior$fleet[i]
    if(row_type[i] == "value") {
      y <- min(which(sel_blocks[r,,f] == b)) # first model year in the block
      sel_val <- if(selex_type == 0) sel[1,r,y,1,p,s,f] else sel_l[r,y,p,s,f]
      nLL <- nLL - RTMB::dnorm(sel_val, selex_prior$mu[i], selex_prior$sd[i], TRUE)
    } else if(row_type[i] == "par_normal") {
      nLL <- nLL - RTMB::dnorm(exp(fixed_sel_pars[r,p,b,s,f]), selex_prior$mu[i], selex_prior$sd[i], TRUE) # normal on the natural scale, e.g. an age at 50% selection
      add_jacobian <- prior_jacobian == 1 && (is.null(jacobian_rows) || jacobian_rows[i] == 1) # once for each estimated parameter
      if(add_jacobian) nLL <- nLL - fixed_sel_pars[r,p,b,s,f] # log jacobian of exp(), the parameter is estimated on the log scale
    } else {
      nLL <- nLL - RTMB::dnorm(fixed_sel_pars[r,p,b,s,f], log(selex_prior$mu[i]), selex_prior$sd[i], TRUE)
    }
  } # end i loop

  return(nLL)
}

#' Centering penalty on a set of selectivity fixed-effect parameters
#'
#' Penalizes the squared log of the mean exponentiated value of a named set of
#' selectivity parameters, \eqn{w \, (\log \overline{e^{\theta}})^2}. A
#' non-parametric selectivity curve is only identified up to a scalar once
#' catchability or fishing mortality is free to absorb it, and this pins that
#' scalar by pushing the set's average selectivity toward one, which is a softer
#' constraint than fixing a bin outright.
#'
#' Each row of the table names one set, so the penalty applies to the group
#' jointly rather than to each parameter separately. Because the expression
#' averages on the natural scale, it is meant for parameter sets kept on the log
#' scale; a set stored on the logit scale (the non-parametric form, or the
#' asymptote of the asymptotic logistic forms) would not average to anything
#' interpretable as selectivity.
#'
#' @param selex_penalty Data frame with columns \code{region}, \code{fleet},
#'   \code{block}, \code{sex}, \code{par}, and \code{wt}, one row per penalized
#'   set. \code{par} is a list column of integer vectors naming the parameter
#'   indices in the set; \code{wt} is the weight.
#' @param fixed_sel_pars Array \code{[region, par, block, sex, fleet]} of
#'   selectivity fixed effects.
#'
#' @return Numeric scalar negative log-likelihood contribution, summed across
#'   all rows of \code{selex_penalty}.
#'
#' @keywords internal
#' @import RTMB
get_selex_fixed_penalty <- function(selex_penalty, fixed_sel_pars) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  nLL <- 0
  for(i in seq_len(nrow(selex_penalty))) {
    r <- selex_penalty$region[i]
    b <- selex_penalty$block[i]
    s <- selex_penalty$sex[i]
    f <- selex_penalty$fleet[i]
    p <- selex_penalty$par[[i]]
    avgsel <- log(mean(exp(fixed_sel_pars[r,p,b,s,f])))
    nLL <- nLL + selex_penalty$wt[i] * avgsel^2
  } # end i loop

  return(nLL)
}

# Recruitment Penalties -----------------------------------------------------

#' Process error density for one series of deviations
#'
#' The recruitment or catchability deviations of one series are either
#' independent draws about a supplied mean, a random walk, or an AR1 process.
#' The walk and the AR1 always step from the previous year, whether or not that
#' year's deviation is estimated: every year has a value, so a deviation fixed
#' at a value is a year the walk passes through rather than a gap in the
#' series. A year whose own deviation is fixed contributes no density.
#'
#' A walk has no stationary distribution to start from, so year one is given a
#' diffuse normal. An AR1 starts from its stationary marginal standard
#' deviation \eqn{\sigma / \sqrt{1 - \rho^2}}. Fixing year one instead leaves
#' the series with no penalty on its level at all, as SAM's flat prior on the
#' first year does.
#'
#' @param devs Numeric vector of deviations for one series, by year.
#' @param is_est Numeric vector the same length, \code{1} where the deviation is
#'   estimated and \code{0} where it is fixed.
#' @param sigma Numeric vector the same length of standard deviations, so the
#'   early and late regimes can differ. A step reads the standard deviation of
#'   the year it lands on.
#' @param dev_mu Numeric vector the same length of prior means. Only read when
#'   \code{PE_model = 1}, since a walk's mean is the previous deviation.
#' @param PE_model Integer. \code{1} independent, \code{2} random walk,
#'   \code{3} AR1.
#' @param rho AR1 correlation, already on the natural scale. Only read when
#'   \code{PE_model = 3}.
#' @param init_sd Standard deviation given to year one of a random walk. Default
#'   \code{5}, which leaves the level effectively free. \code{NA} instead starts
#'   the walk at zero under its own sigma.
#'
#' @return Numeric vector of negative log-likelihood contributions, zero where
#'   the deviation is fixed.
#'
#' @keywords internal
#' @import RTMB
get_dev_pe_nLL <- function(devs, is_est, sigma, dev_mu, PE_model, rho = 0, init_sd = 5) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  n_yrs <- length(devs)
  nLL <- rep(0, n_yrs) * devs[1] # keep the AD type of the deviations

  for(y in 1:n_yrs) {

    if(is_est[y] == 0) next # skip cells whose deviation is fixed

    if(PE_model == 1) { # independent
      nLL[y] <- -RTMB::dnorm(devs[y], dev_mu[y], sigma[y], TRUE)
    }

    if(PE_model == 2) { # random walk
      if(y == 1) {
        # the walk needs a distribution for year one
        first_sd <- if(is.na(init_sd)) sigma[y] else init_sd
        nLL[y] <- -RTMB::dnorm(devs[y], 0, first_sd, TRUE)
      }
      else nLL[y] <- -RTMB::dnorm(devs[y], devs[y - 1], sigma[y], TRUE)
    }

    if(PE_model == 3) { # ar1
      if(y == 1) nLL[y] <- -RTMB::dnorm(devs[y], dev_mu[y], sigma[y] / sqrt(1 - rho^2), TRUE) # stationary marginal sd
      else nLL[y] <- -RTMB::dnorm(devs[y], dev_mu[y] + rho * (devs[y - 1] - dev_mu[y - 1]), sigma[y], TRUE)
    }

  } # end y loop

  return(nLL)
}


#' Share of one penalty owed by each cell of a mapped deviation array
#'
#' Cells sharing a map level hold one parameter between them, so penalizing
#' every cell would count that parameter once per cell. Each cell takes one over
#' the number of cells at its level, and a cell mapped off takes zero.
#'
#' @param map Numeric array of map levels, \code{NA} where the cell is fixed, or
#'   \code{NULL} when every cell holds its own parameter.
#' @param dims Dimensions the weights are returned on.
#'
#' @return Numeric array of weights over \code{dims}, all ones when \code{map} is
#'   \code{NULL}.
#' @keywords internal
dev_share_weights <- function(map, dims) {
  if(is.null(map)) return(array(1, dim = dims)) # every cell holds its own parameter
  levels_by_cell <- as.vector(map) # one map level per cell, NA where fixed
  cells_at_level <- table(levels_by_cell[!is.na(levels_by_cell)]) # how many cells share each level
  wt <- ifelse(is.na(levels_by_cell), 0, 1 / as.numeric(cells_at_level[as.character(levels_by_cell)]))
  return(array(wt, dim = dims))
}

#' A deviation series' own weighted mean
#'
#' The center a penalty takes when the level of the series is left to the rest
#' of the model rather than fixed at the bias-corrected mean. Penalizing about
#' it constrains only the spread, as a sum of squares about the series' own
#' mean does. Fewer than two penalized cells leaves no spread to
#' measure, so the center falls back to zero.
#'
#' @param devs Vector of deviations, on the log scale.
#' @param wt Numeric vector the same length, zero where the cell is not
#'   penalized.
#'
#' @return The weighted mean, or \code{0} when fewer than two cells are
#'   penalized.
#' @keywords internal
dev_own_mean <- function(devs, wt) {
  if(sum(wt) < 2) return(0) # one cell has no spread of its own to measure
  return(sum(devs * wt) / sum(wt))
}

#' Initial age deviation penalties
#'
#' Population and region specific penalties on the initial age deviations
#' (\code{ln_InitDevs}), plus the tie holding each later sex's curve near the
#' first sex's. Called from \code{\link{get_recruitment_penalty}}.
#'
#' Each penalized deviation is Gaussian on the log scale with the early
#' recruitment sigma, \eqn{-\log \phi(d_{a,s} \mid \mu, \sigma_{R,1})}, where
#'
#' \itemize{
#'   \item \eqn{d_{a,s}} is the deviation at age \eqn{a} and sex \eqn{s}, log scale, estimated.
#'   \item \eqn{\sigma_{R,1} = \exp(\code{ln_sigmaR[1,p,r]})} is the early recruitment sigma, log scale.
#'   \item \eqn{\mu} is the center, either the bias-corrected mean
#'     \eqn{-\sigma_{R,1}^2 b_a / 2} with \eqn{b_a} the bias ramp read at the year age
#'     \eqn{a} was born, or the deviations' own weighted mean pooled over ages and sexes.
#' }
#'
#' @param n_pop,n_regions,n_ages Dimension sizes.
#' @param rec_region_prop_spec Integer switch; when \code{1} and \code{n_pop > 1},
#'   populations and regions with a fixed zero recruitment proportion are skipped.
#'   A single population keeps a small proportion in every region, so nothing is
#'   skipped.
#' @param rec_region_prop Array \code{[pop, region]} of recruitment regional
#'   apportionment.
#' @param equil_init_age_strc Integer switch naming which initial age deviations
#'   are penalized (\code{0}: none, \code{1}: all but the plus group, \code{2}:
#'   all, \code{3}: the shared subset).
#' @param ln_InitDevs Array \code{[pop, region, age, sex]} of initial age
#'   deviations. A 3-D \code{[pop, region, age]} array, the layout before the sex
#'   dim existed, is accepted and treated as one shared curve.
#' @param init_age_devs_shared Integer vector of shared initial age deviation
#'   indices, read when \code{equil_init_age_strc == 3}.
#' @param ln_sigmaR Array \code{[early/late, pop, region]} of log sigma. Initial
#'   ages read the early one.
#' @param bias_ramp Numeric vector \code{[year]} of bias ramp adjustment factors.
#' @param InitDevs_pen_center Integer. \code{1} centers on the deviations' own
#'   weighted mean, \code{0} on the bias-corrected mean.
#' @param init_devs_pen_use Array of 0/1 matching \code{ln_InitDevs}, naming
#'   which cells are penalized. Sexes sharing one parameter keep only the first
#'   sex's copy flagged so the shared parameter is not penalized twice;
#'   sex-specific deviations flag every sex. \code{NULL} penalizes only the first
#'   sex's slice, which is the pre-sex-dim behavior.
#' @param Use_init_sex_pen Integer (0/1). Whether each later sex's deviations are
#'   tied to the first sex's through a Gaussian on their difference at every
#'   penalized age. Only meaningful when the sexes have their own curves.
#' @param ln_sigma_init_sex Log standard deviation of that tie.
#' @param init_sigmaR_dsem,init_sigmaR_dsem_use Array \code{[pop, region]} of the
#'   settled marginal sd of the recruitment series under the arrows, and \code{1} where a
#'   cell reads it in place of \code{ln_sigmaR}. \code{NULL} without a dsem.
#' @param RecDevs_model,RecDevs_rho Recruitment process error form and its
#'   unconstrained AR1 correlation. Under \code{3} the initial ages read the
#'   stationary sd \eqn{\sigma_R / \sqrt{1 - \rho^2}}.
#' @param init_bias_ramp Numeric vector of length \code{n_ages - 1}, the bias
#'   ramp read at the year each initial age was born (deviation index
#'   \code{1 - age}). \code{NULL} reads the first model year's ramp value at
#'   every age.
#' @param map_ln_InitDevs Numeric array matching \code{ln_InitDevs} of map levels
#'   (\code{NA} where fixed). Cells sharing a level hold one parameter and split
#'   one penalty between them. \code{NULL} penalizes every cell in full.
#'
#' @return List with \code{Init_Rec_nLL} (array \code{[pop, region, age, sex]})
#'   and \code{Init_Sex_nLL} (the same layout, the between-sex tie, zero for the
#'   first sex and whenever the tie is off), each holding negative log-likelihood
#'   penalties and zero where nothing is penalized.
#'
#' @keywords internal
#' @import RTMB
get_init_devs_penalty <- function(
  n_pop,
  n_regions,
  n_ages,
  rec_region_prop_spec,
  rec_region_prop,
  equil_init_age_strc,
  ln_InitDevs,
  init_age_devs_shared,
  ln_sigmaR,
  bias_ramp,
  InitDevs_pen_center = 0,
  init_devs_pen_use = NULL,
  Use_init_sex_pen = 0,
  ln_sigma_init_sex = 0,
  init_bias_ramp = NULL,
  map_ln_InitDevs = NULL,
  init_sigmaR_dsem = NULL,
  init_sigmaR_dsem_use = NULL,
  RecDevs_model = 1,
  RecDevs_rho = NULL
) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # the sex dim was added after this array, so a 3-D one is a single shared curve
  if(length(dim(ln_InitDevs)) == 3) ln_InitDevs <- array(ln_InitDevs, dim = c(dim(ln_InitDevs), 1))
  n_init_ages <- dim(ln_InitDevs)[3] # ages an initial deviation is estimated at
  n_init_sexes <- dim(ln_InitDevs)[4] # sexes with their own initial age curve

  # with no flags supplied only the first sex is penalized
  if(is.null(init_devs_pen_use)) {
    init_devs_pen_use <- array(0, dim = dim(ln_InitDevs))
    init_devs_pen_use[,,,1] <- 1
  }

  Init_Rec_nLL <- array(0, dim = dim(ln_InitDevs)) # deviations against their center
  Init_Sex_nLL <- array(0, dim = dim(ln_InitDevs)) # later sexes against the first sex

  # equil_init_age_strc 0 and 4 penalize nothing, so return zeros
  if(!equil_init_age_strc %in% c(1,2,3)) return(list(Init_Rec_nLL = Init_Rec_nLL, Init_Sex_nLL = Init_Sex_nLL))

  # ages the penalty covers: all but the plus group, all of them, or the shared subset
  if(equil_init_age_strc == 1) init_idx <- 1:(n_ages - 2)
  else if(equil_init_age_strc == 2) init_idx <- 1:n_init_ages
  else init_idx <- unique(init_age_devs_shared[!is.na(init_age_devs_shared)])

  # a cell outside the penalty takes no share of it, so drop it from the map before splitting
  init_map_active <- map_ln_InitDevs
  if(!is.null(init_map_active)) {
    init_map_active[init_devs_pen_use == 0] <- NA # sexes that share the first sex's parameter
    unpenalized_ages <- setdiff(seq_len(n_init_ages), init_idx) # ages this setting leaves out
    if(length(unpenalized_ages) > 0) init_map_active[,,unpenalized_ages,] <- NA
  }

  init_wt <- dev_share_weights(init_map_active, dim(ln_InitDevs)) # shared dev splits penalty between shared pars
  # the ramp read at the year each initial age was born, or the first model year's value at every age
  ramp_init <- if(is.null(init_bias_ramp)) rep(bias_ramp[1], length(init_idx)) else init_bias_ramp[init_idx]

  for(p in 1:n_pop) {
    for(r in 1:n_regions) {

      # one population's share is computed from its parameters and is never exactly zero, so it is not tested
      if(n_pop > 1 && rec_region_prop_spec == 1 && as.numeric(rec_region_prop[p,r]) == 0) next # no recruits here, no penalty

      sigma_init <- exp(ln_sigmaR[1,p,r]) # initial ages read the early recruitment sigma

      # an ar1 is the stationary sd, which year one of the recruitment penalty also uses
      if(RecDevs_model == 3 && !is.null(RecDevs_rho)) {
        rho_init <- 2 / (1 + exp(-2 * RecDevs_rho[p,r])) - 1 # constrain to (-1, 1), as the recruitment penalty does
        sigma_init <- sigma_init / sqrt(1 - rho_init^2)
      }

      # use marginal variance of the series for penalty
      if(!is.null(init_sigmaR_dsem) && init_sigmaR_dsem_use[p,r] == 1) sigma_init <- init_sigmaR_dsem[p,r]

      # the center is the deviations' own mean, pooled over ages and sexes, or the bias-corrected mean.
      # also a rw has no stationary variance, so its initial ages take no correction, as its recruitment does not
      if(InitDevs_pen_center == 1) init_mu <- dev_own_mean(ln_InitDevs[p,r,init_idx,], init_devs_pen_use[p,r,init_idx,])
      else if(RecDevs_model == 2) init_mu <- rep(0, length(init_idx))
      else init_mu <- -sigma_init^2 / 2 * ramp_init

      # each sex's curve against that center, at its share of one penalty
      for(s_init in 1:n_init_sexes) {
        init_dnorm <- -RTMB::dnorm(ln_InitDevs[p,r,init_idx,s_init], init_mu, sigma_init, TRUE)
        init_share <- init_devs_pen_use[p,r,init_idx,s_init] * init_wt[p,r,init_idx,s_init] # penalized, and its share
        Init_Rec_nLL[p,r,init_idx,s_init] <- init_dnorm * init_share
      } # end s_init loop

      # and the tie pulling each later sex's curve toward the first sex's at the same ages
      if(Use_init_sex_pen == 1 && n_init_sexes > 1) {
        for(s_init in 2:n_init_sexes) {
          sex_diff <- ln_InitDevs[p,r,init_idx,s_init] - ln_InitDevs[p,r,init_idx,1] # deviation from the first sex
          sex_dnorm <- -RTMB::dnorm(sex_diff, 0, exp(ln_sigma_init_sex), TRUE)
          Init_Sex_nLL[p,r,init_idx,s_init] <- sex_dnorm * init_devs_pen_use[p,r,init_idx,s_init]
        } # end s_init loop
      } # end between-sex tie

    } # end r loop
  } # end p loop

  return(list(Init_Rec_nLL = Init_Rec_nLL, Init_Sex_nLL = Init_Sex_nLL))
}

#' Recruitment deviation penalties
#'
#' Penalties on \code{ln_RecDevs} by population and region, independent or as a
#' process over time. Called from \code{\link{get_recruitment_penalty}}.
#'
#' Under \code{RecDevs_model = 1} the deviations are independent, on an early and
#' a late sigma either side of \code{sigmaR_switch}. Both regimes are the same
#' normal penalty read at a different sigma over different years, with an extra
#' log sigma term when the bias ramp is on; that term is what makes the sigma
#' estimable, since without it a larger sigma always reduces the penalty. Under
#' \code{RecDevs_model = 2} or \code{3} each year is centered on the one before
#' it, so neither the bias ramp nor the own-mean center applies. The equations are
#' in the model equations vignette.
#'
#' @param n_pop,n_regions,n_est_rec_devs Dimension sizes.
#' @param rec_region_prop_spec Integer switch; \code{1} with \code{n_pop > 1} skips
#'   populations and regions with a fixed zero recruitment proportion. A single
#'   population keeps a small proportion in every region, so nothing is skipped.
#' @param rec_region_prop Array \code{[pop, region]} of the regional
#'   apportionment.
#' @param ln_sigmaR Array \code{[early/late, pop, region]} of log sigma.
#' @param bias_ramp Numeric vector \code{[year]} of bias ramp factors, between 0
#'   and 1.
#' @param sigmaR_switch Integer year index the deviations switch from the early to
#'   the late sigma at.
#' @param ln_RecDevs Array \code{[pop, region, year]} of recruitment deviations.
#' @param sigmaR2_early,sigmaR2_late Arrays \code{[pop, region]} of squared sigma,
#'   used for the bias-corrected mean.
#' @param do_rec_bias_ramp Integer switch enabling the bias ramp log sigma term.
#' @param map_ln_RecDevs Array \code{[pop, region, year]} mirroring
#'   \code{map$ln_RecDevs}. \code{NA} cells are fixed rather than estimated and go
#'   unpenalized, and cells sharing a level split one penalty. \code{NULL}
#'   penalizes every cell in full.
#' @param RecDevs_model Integer process error structure: \code{1} independent,
#'   \code{2} random walk, \code{3} AR1.
#' @param RecDevs_rho Array \code{[pop, region]} of unconstrained AR1
#'   correlations, transformed to \eqn{(-1, 1)} here. Read under
#'   \code{RecDevs_model = 3}.
#' @param RecDevs_rw_init_sigma Standard deviation given to year one of a random
#'   walk. Default \code{5}, which leaves the level of the series effectively
#'   free; \code{NA} starts the walk at zero under its own sigma. Read under
#'   \code{RecDevs_model = 2}.
#' @param RecDevs_pen_center Integer. \code{1} centers on the deviations' own
#'   weighted mean, \code{0} on the bias-corrected mean. Read under
#'   \code{RecDevs_model = 1} only.
#'
#' @return Array \code{[pop, region, year]} of negative log-likelihood penalties,
#'   zero where nothing is penalized.
#'
#' @keywords internal
#' @import RTMB
get_rec_devs_penalty <- function(
  n_pop,
  n_regions,
  n_est_rec_devs,
  rec_region_prop_spec,
  rec_region_prop,
  ln_sigmaR,
  bias_ramp,
  sigmaR_switch,
  ln_RecDevs,
  sigmaR2_early,
  sigmaR2_late,
  do_rec_bias_ramp,
  map_ln_RecDevs = NULL,
  RecDevs_model = 1,
  RecDevs_rho = NULL,
  RecDevs_rw_init_sigma = 5,
  RecDevs_pen_center = 0
) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  Rec_nLL <- array(0, dim = dim(ln_RecDevs))

  # a deviation mapped off by hand is fixed rather than estimated, so it loses its penalty too
  is_est <- if(is.null(map_ln_RecDevs)) array(1, dim = dim(ln_RecDevs)) else array(as.numeric(!is.na(map_ln_RecDevs)), dim = dim(ln_RecDevs))
  rec_wt <- dev_share_weights(map_ln_RecDevs, dim(ln_RecDevs)) # a shared deviation splits penalty across pars

  early_idx <- seq_len(sigmaR_switch - 1) # years under the early sigma, empty when the switch is year one
  late_idx <- sigmaR_switch:n_est_rec_devs # years under the late sigma
  pen_idx <- seq_len(n_est_rec_devs) # every year, for a walk or an ar1

  # an all-zero ramp turns the bias correction off in every year
  ramp_is_on <- do_rec_bias_ramp == 1 && any(bias_ramp != 0)

  for(p in 1:n_pop) {
    for(r in 1:n_regions) {

      # one population's share is computed from its parameters and is never exactly zero, so it is not tested
      if(n_pop > 1 && rec_region_prop_spec == 1 && as.numeric(rec_region_prop[p,r]) == 0) next # no recruits here, no penalty

      if(RecDevs_model == 1) {

        # the early and late regimes are the same penalty read at a different sigma over different years
        for(regime in 1:2) {

          idx <- if(regime == 1) early_idx else late_idx
          if(length(idx) == 0) next # no early years when the switch is year one

          ln_sigma <- ln_sigmaR[regime,p,r] # this regime's log sigma
          sigmaR2 <- if(regime == 1) sigmaR2_early[p,r] else sigmaR2_late[p,r] # and its squared sigma

          # the center is the deviations' own mean over these years, or the bias-corrected mean
          if(RecDevs_pen_center == 1) dev_mu <- dev_own_mean(ln_RecDevs[p,r,idx], is_est[p,r,idx])
          else dev_mu <- -sigmaR2 / 2 * bias_ramp[idx]

          Rec_nLL[p,r,idx] <- -RTMB::dnorm(ln_RecDevs[p,r,idx], dev_mu, exp(ln_sigma), TRUE)

          # the log sigma term a bias-corrected year adds. without it sigmaR would not be estimable
          if(ramp_is_on) Rec_nLL[p,r,idx] <- Rec_nLL[p,r,idx] - (1 - 0.5 * bias_ramp[idx]) * ln_sigma

        } # end regime loop

      } # end independent recruitment deviations

      else {

        # setup early and late sigma for recdevs
        sigma_yr <- exp(ln_sigmaR[2,p,r]) * rep(1, n_est_rec_devs)
        if(length(early_idx) > 0) sigma_yr[early_idx] <- exp(ln_sigmaR[1,p,r])
        rho <- if(RecDevs_model == 3) 2 / (1 + exp(-2 * RecDevs_rho[p,r])) - 1 else 0 # constrain ar1 rho to (-1, 1)
        ar1_dev_mu <- rep(0, n_est_rec_devs) # mean of rw series
        if(RecDevs_model == 3) ar1_dev_mu <- -0.5 * sigma_yr^2 / (1 - rho^2) * bias_ramp[pen_idx] # mean of ar1 series

        Rec_nLL[p,r,pen_idx] <- get_dev_pe_nLL(
          devs = ln_RecDevs[p,r,pen_idx],   # the deviations themselves
          is_est = is_est[p,r,pen_idx],     # only estimated years are stepped through
          sigma = sigma_yr,                 # early or late sigma, by year
          dev_mu = ar1_dev_mu,              # stationary mean for an ar1, unused by a walk
          PE_model = RecDevs_model,         # 2 random walk, 3 ar1
          rho = rho,                        # ar1 correlation, natural scale
          init_sd = RecDevs_rw_init_sigma   # sd on the first estimated year of a walk
        )

      } # end random walk or ar1 recruitment deviations

      # drop the penalty on deviations that are fixed rather than estimated
      Rec_nLL[p,r,] <- Rec_nLL[p,r,] * is_est[p,r,] * rec_wt[p,r,]

    } # end r loop
  } # end p loop

  return(Rec_nLL)
}

#' Recruitment and initial age deviation penalties
#'
#' The two deviation penalties from the recruitment section, in one place for
#' the objective: the initial age deviations from
#' \code{\link{get_init_devs_penalty}} and the recruitment deviations from
#' \code{\link{get_rec_devs_penalty}}. Called once from the "Recruitment
#' (Penalty)" section of \code{SPoRC_rtmb.R}.
#'
#' @inheritParams get_init_devs_penalty
#' @inheritParams get_rec_devs_penalty
#'
#' @return List with \code{Init_Rec_nLL} and \code{Init_Sex_nLL} (arrays
#'   \code{[pop, region, age, sex]}) and \code{Rec_nLL} (array \code{[pop,
#'   region, year]}), each holding negative log-likelihood penalties and zero
#'   where nothing is penalized.
#'
#' @keywords internal
#' @import RTMB
get_recruitment_penalty <- function(
  n_pop,
  n_regions,
  n_ages,
  n_est_rec_devs,
  rec_region_prop_spec,
  rec_region_prop,
  equil_init_age_strc,
  ln_InitDevs,
  init_age_devs_shared,
  ln_sigmaR,
  bias_ramp,
  sigmaR_switch,
  ln_RecDevs,
  sigmaR2_early,
  sigmaR2_late,
  do_rec_bias_ramp,
  map_ln_RecDevs = NULL,
  RecDevs_model = 1,
  RecDevs_rho = NULL,
  RecDevs_rw_init_sigma = 5,
  RecDevs_pen_center = 0,
  InitDevs_pen_center = 0,
  init_devs_pen_use = NULL,
  Use_init_sex_pen = 0,
  ln_sigma_init_sex = 0,
  init_bias_ramp = NULL,
  map_ln_InitDevs = NULL,
  init_sigmaR_dsem = NULL,
  init_sigmaR_dsem_use = NULL
) {

  init_pen <- get_init_devs_penalty(
    n_pop = n_pop,
    n_regions = n_regions,
    n_ages = n_ages,
    rec_region_prop_spec = rec_region_prop_spec, # regions with no recruits are skipped
    rec_region_prop = rec_region_prop, # recruitment regional apportionment
    equil_init_age_strc = equil_init_age_strc, # which initial ages are penalized
    ln_InitDevs = ln_InitDevs, # initial age deviations
    init_age_devs_shared = init_age_devs_shared, # shared subset, read under setting 3
    ln_sigmaR = ln_sigmaR, # initial ages read the early sigma
    bias_ramp = bias_ramp, # bias ramp by year
    InitDevs_pen_center = InitDevs_pen_center, # own mean or bias-corrected mean
    init_devs_pen_use = init_devs_pen_use, # cells that are penalized
    Use_init_sex_pen = Use_init_sex_pen, # whether later sexes are tied to the first
    ln_sigma_init_sex = ln_sigma_init_sex, # log sd of that tie
    init_bias_ramp = init_bias_ramp, # ramp read at the year each age was born
    map_ln_InitDevs = map_ln_InitDevs, # map levels, for the shared-penalty split
    init_sigmaR_dsem = init_sigmaR_dsem, # settled marginal sd of the recruitment series under the arrows
    init_sigmaR_dsem_use = init_sigmaR_dsem_use, # cells that read it in place of ln_sigmaR
    RecDevs_model = RecDevs_model, # an ar1 hands the initial ages its stationary sd
    RecDevs_rho = RecDevs_rho
  )

  Rec_nLL <- get_rec_devs_penalty(
    n_pop = n_pop,
    n_regions = n_regions,
    n_est_rec_devs = n_est_rec_devs,
    rec_region_prop_spec = rec_region_prop_spec, # regions with no recruits are skipped
    rec_region_prop = rec_region_prop, # recruitment regional apportionment
    ln_sigmaR = ln_sigmaR, # early and late log sigma
    bias_ramp = bias_ramp, # bias ramp by year
    sigmaR_switch = sigmaR_switch, # year the early regime ends
    ln_RecDevs = ln_RecDevs, # recruitment deviations
    sigmaR2_early = sigmaR2_early, # squared early sigma, for the bias-corrected mean
    sigmaR2_late = sigmaR2_late, # squared late sigma, for the bias-corrected mean
    do_rec_bias_ramp = do_rec_bias_ramp, # whether the ramp's log sigma term is on
    map_ln_RecDevs = map_ln_RecDevs, # map levels, for fixed cells and the shared split
    RecDevs_model = RecDevs_model, # 1 independent, 2 random walk, 3 ar1
    RecDevs_rho = RecDevs_rho, # ar1 correlation, unconstrained scale
    RecDevs_rw_init_sigma = RecDevs_rw_init_sigma, # sd on year one of a walk
    RecDevs_pen_center = RecDevs_pen_center # own mean or bias-corrected mean
  )

  return(list(Init_Rec_nLL = init_pen$Init_Rec_nLL, Init_Sex_nLL = init_pen$Init_Sex_nLL, Rec_nLL = Rec_nLL))
}

#' Penalty on the level of the recruitment series itself
#'
#' Penalizes the log recruitment time series directly, independently of any
#' stock-recruit residual penalty. Under a stock-recruit relationship the
#' deviations are residuals about the predicted curve, so a model that also
#' wants to keep the recruitment series itself from wandering has nowhere to say
#' so; this is that second statement. Centering on the series' own mean penalizes
#' only its variability and leaves its level to the rest of the model.
#'
#' @param Rec Array \code{[pop, region, year]} of recruitment.
#' @param sigma Numeric standard deviation of the penalty.
#' @param center Integer. \code{1} centers on the mean of the log series,
#'   \code{0} centers on zero.
#' @param yrs Integer vector of years the penalty applies over, or \code{NULL}
#'   for every year.
#'
#' @return Array \code{[pop, region, year]} of negative log-likelihood
#'   contributions, zero outside \code{yrs}.
#'
#' @keywords internal
#' @import RTMB
get_rec_level_penalty <- function(Rec, sigma, center = 1, yrs = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  nLL <- array(0, dim = dim(Rec))
  use_y <- if(is.null(yrs)) seq_len(dim(Rec)[3]) else yrs

  for(p in seq_len(dim(Rec)[1])) {
    for(r in seq_len(dim(Rec)[2])) {
      ln_rec <- log(Rec[p,r,use_y])
      mu <- if(center == 1) sum(ln_rec) / length(ln_rec) else 0
      nLL[p,r,use_y] <- -RTMB::dnorm(ln_rec, mu, sigma, TRUE)
    } # end r loop
  } # end p loop

  return(nLL)
}

#' Stock-recruit residual penalty under mean recruitment
#'
#' Compares the recruitment series against a stock-recruit curve without letting
#' the curve generate it. Under \code{rec_model = "mean_rec"} recruitment is
#' \eqn{R_y = \exp(\mu + \varepsilon_y)} and the curve enters only here, as a
#' Gaussian on the log residual \eqn{\log R_y - \log \widehat{R}_y}. That is a
#' different statement from the deviation penalty applied when the curve
#' generates recruitment: there the residual is the parameter, here it is a
#' derived quantity and the deviations remain free.
#'
#' Several AFSC models are written this way to reflect that a weakly determined SR
#' relationship should inform the recruitment series rather than completely dictate it.
#'
#' @param Rec Array \code{[pop, region, year]} of realized recruitment.
#' @param SR_pred Array \code{[pop, region, year]} of the curve's prediction,
#'   computed alongside the population projection.
#' @param sigma Numeric standard deviation of the residual.
#' @param yrs Integer vector of years the penalty applies over, or \code{NULL}
#'   for every year. Years outside it contribute zero and stay free.
#'
#' @return Array \code{[pop, region, year]} of negative log-likelihood
#'   contributions, zero outside \code{yrs}.
#'
#' @keywords internal
#' @import RTMB
get_sr_penalty <- function(Rec, SR_pred, sigma, yrs = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  nLL <- array(0, dim = dim(Rec))
  use_y <- if(is.null(yrs)) seq_len(dim(Rec)[3]) else yrs

  for(p in seq_len(dim(Rec)[1])) {
    for(r in seq_len(dim(Rec)[2])) {
      resid <- log(Rec[p,r,use_y]) - log(SR_pred[p,r,use_y])
      nLL[p,r,use_y] <- -RTMB::dnorm(resid, 0, sigma, TRUE)
    } # end r loop
  } # end p loop

  return(nLL)
}

# Priors --------------------------------------------------------------------

#' Normal prior on log catchability
#'
#' Shared across the fishery and survey catchability prior blocks in
#' \code{SPoRC_rtmb.R}, since both prior tables and their corresponding
#' catchability arrays share the same \code{[region, block, fleet]} layout.
#'
#' @param q_prior Data frame with columns \code{region}, \code{block},
#'   \code{fleet}, \code{mu} (prior mean, natural scale), \code{sd} (prior SD,
#'   log scale), one row per penalized parameter.
#' @param ln_q Array \code{[region, block, fleet]} of log catchability.
#'
#' @return Numeric scalar negative log-likelihood contribution, summed across
#'   all rows of \code{q_prior}.
#'
#' @keywords internal
#' @import RTMB
get_q_prior <- function(q_prior, ln_q) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  nLL <- 0
  for(i in seq_len(nrow(q_prior))) {
    r <- q_prior$region[i]
    b <- q_prior$block[i]
    f <- q_prior$fleet[i]
    nLL <- nLL - sum(RTMB::dnorm(ln_q[r,b,f], log(q_prior$mu[i]), q_prior$sd[i], TRUE))
  } # end i loop

  return(nLL)
}

#' Normal prior on natural mortality
#'
#' Called once from the "Natural Mortality (Prior)" section of
#' \code{SPoRC_rtmb.R}.
#'
#' @param M_prior Data frame with columns \code{popblk}, \code{regionblk},
#'   \code{yearblk}, \code{ageblk}, \code{sexblk} (block numbers, read as
#'   \code{ln_M[popblk, regionblk, yearblk, seasblk, ageblk, sexblk]}),
#'   \code{mu} (prior mean, natural scale), \code{sd} (prior
#'   SD, log scale), one row per penalized parameter. An optional
#'   \code{seasblk} column names the season block the prior applies to; without
#'   it the prior reads the block covering the first season, which is every
#'   season when mortality does not vary within the year.
#' @param ln_M Array of log natural mortality, one value per block combination
#'   and dimensioned by the blocks. A five-dim array without seasons is read as
#'   one season block.
#' @param M_blocks Not read. The prior reads \code{ln_M} by block number.
#'
#' @return Numeric scalar negative log-likelihood contribution, summed across
#'   all rows of \code{M_prior}.
#'
#' @keywords internal
#' @import RTMB
get_natmort_prior <- function(M_prior, ln_M, M_blocks) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # so munging to handle seasons
  n_blks <- dim(ln_M)
  if(length(n_blks) == 5) n_blks <- c(n_blks[1:3], 1, n_blks[4:5]) # ln_M from before seasons, one season block
  blk_pos <- array(seq_along(ln_M), dim = n_blks) # position of each block in ln_M

  nLL <- 0
  for(i in seq_len(nrow(M_prior))) {
    p <- M_prior$popblk[i]
    r <- M_prior$regionblk[i]
    b <- M_prior$yearblk[i]
    a <- M_prior$ageblk[i]
    s <- M_prior$sexblk[i]
    # priors written before seasonal M have no seasblk, so use the first
    seas <- if(is.null(M_prior$seasblk)) 1 else M_prior$seasblk[i]
    idx <- blk_pos[p,r,b,seas,a,s]
    nLL <- nLL + -RTMB::dnorm(ln_M[idx], log(M_prior$mu[i]), M_prior$sd[i], TRUE) # TMB likelihood
  } # end i loop

  return(nLL)
}

#' Scaled beta prior on steepness
#'
#' Called once from the "Steepness (Prior)" section of \code{SPoRC_rtmb.R}.
#'
#' @param h_prior Data frame with optional columns \code{lb} and \code{ub}
#'   giving the beta's support (defaulting to \code{0.2} and \code{1}), and
#'   columns \code{pop}, \code{region}, \code{mu}
#'   (prior mean steepness, natural scale), \code{sd} (prior SD, natural scale)
#'   with one row per penalized parameter.
#' @param h_trans Array \code{[pop, region]} of steepness on its transformed
#'   (0.2, 1) scale.
#' @param prior_jacobian Integer. \code{1} adds the log-Jacobian of the scaled
#'   logit steepness is estimated through, see \code{\link{Setup_Mod_Dim}}.
#'   \code{0} (default) adds nothing.
#' @param jacobian_rows A \code{0} or \code{1} for each row, from
#'   \code{\link{get_prior_jacobian_rows}}, so the Jacobian is added once for
#'   each estimated parameter. \code{NULL} (default) adds it on every row.
#'
#' @return Numeric scalar negative log-likelihood contribution, summed across
#'   all rows of \code{h_prior}.
#'
#' @keywords internal
#' @import RTMB
get_steepness_prior <- function(h_prior, h_trans, prior_jacobian = 0, jacobian_rows = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  nLL <- 0
  for(i in seq_len(nrow(h_prior))) {
    p <- h_prior$pop[i]
    r <- h_prior$region[i]
    # bounding for steepness, but also can be user specified
    lb <- if(is.null(h_prior$lb)) 0.2 else h_prior$lb[i]
    ub <- if(is.null(h_prior$ub)) 1 else h_prior$ub[i]
    beta_pars <- get_beta_scaled_pars(low = lb, high = ub, mu = h_prior$mu[i], sigma = h_prior$sd[i]) # get alpha and beta parameters
    h_trans_i <- (h_trans[p,r] - lb) / (ub - lb) # transform random variable
    nLL <- nLL - RTMB::dbeta(x = h_trans_i, shape1 = beta_pars[1], shape2 = beta_pars[2], log = TRUE) # penalize
    # log jacobian of h = 0.2 + 0.8 * plogis(steepness_h), which is (h - 0.2) * (1 - h) / 0.8
    add_jacobian <- prior_jacobian == 1 && (is.null(jacobian_rows) || jacobian_rows[i] == 1) # once for each estimated parameter
    if(add_jacobian) nLL <- nLL - (log(h_trans[p,r] - 0.2) + log(1 - h_trans[p,r]) - log(1 - 0.2))
  } # end i loop

  return(nLL)
}

#' Dirichlet prior on movement rates
#'
#' Called once from the "Movement Rates (Prior)" section of \code{SPoRC_rtmb.R}.
#'
#' For CTMC movement (\code{move_type = 1}) the prior is placed on the
#' \emph{annual} movement fractions \eqn{\exp(\dot{\mathbf{Q}})}, not on the
#' seasonal fractions \eqn{\exp(\dot{\mathbf{Q}}\,\Delta t)} stored in
#' \code{Movement}. Those differ once \code{ctmc_scale_by_seasdur = 1}, and the
#' difference is not benign: a season's movement matrix approaches the identity as
#' the season shortens, so a fixed \code{alpha} silently becomes a much stronger
#' constraint as \code{n_seas} grows. On a three-region test setup the same
#' \code{alpha = 3} prior cost 1.04 nLL units at \code{n_seas = 1} but 9.91 at
#' \code{n_seas = 12}. Evaluating on the annual matrix makes \code{alpha} mean the
#' same thing regardless of seasonal structure, and matches how such priors are
#' elicited ("what fraction of fish move per year"). Under
#' \code{ctmc_scale_by_seasdur = 0} the two coincide, so nothing changes there.
#'
#' Unstructured movement (\code{move_type = 0}) has no generator; its
#' \code{Movement} entries are transition fractions in their own right and are used
#' directly, unchanged.
#'
#' @param Movement_prior Data frame with columns \code{pop}, \code{region_from},
#'   \code{year}, \code{seas}, \code{age}, \code{sex}, and \code{alpha} (list
#'   column of Dirichlet concentration vectors), one row per penalized
#'   movement-from vector. For CTMC movement, \code{seas} selects which season's
#'   generator supplies the annual fractions.
#' @param Movement Array \code{[pop, region_from, region_to, year, season, age,
#'   sex]} of movement rates.
#' @param Mrate Array of instantaneous movement rates (generator \eqn{\dot{Q}}),
#'   dimensioned like \code{Movement} and stored unscaled by season duration.
#'   \code{NULL} for unstructured movement, in which case \code{Movement} is used
#'   as-is.
#' @param prior_jacobian Integer. \code{1} adds the log-Jacobian of the
#'   multinomial logit to each row of unstructured movement, see
#'   \code{\link{Setup_Mod_Dim}}. CTMC movement has no closed form and gets
#'   none. \code{0} (default) adds nothing.
#' @param jacobian_props For each row, a \code{0} or \code{1} for each
#'   destination, \code{1} where its logit is estimated, from
#'   \code{\link{get_prior_jacobian_rows}}. \code{NULL} (default) takes every
#'   fraction in every row as estimated.
#'
#' @return Numeric scalar negative log-likelihood contribution, summed across
#'   all rows of \code{Movement_prior}.
#'
#' @keywords internal
#' @import RTMB
get_movement_dirichlet_prior <- function(Movement_prior, Movement, Mrate = NULL, prior_jacobian = 0, jacobian_props = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  nLL <- 0
  for(i in seq_len(nrow(Movement_prior))) {
    p <- Movement_prior$pop[i] # population
    region_from <- Movement_prior$region_from[i] # region from
    y <- Movement_prior$year[i] # year
    seas <- Movement_prior$seas[i] # seas
    a <- Movement_prior$age[i] # age
    s <- Movement_prior$sex[i] # sex
    alpha <- Movement_prior$alpha[[i]] # get prior values

    if(is.null(Mrate)) {
      frac <- Movement[p, region_from,,y,seas,a,s] # unstructured: already fractions
    } else {
      # Mrate is stored row-convention (Mrate = t(Q_ss)), and t(expm(t(A))) = expm(A),
      # so exponentiating it directly gives the annual fractions in row convention.
      Q_ss <- methods::as(Mrate[p,,,y,seas,a,s], "sparseMatrix")
      frac <- as.matrix(Matrix::expm(Q_ss))[region_from, ]
    }

    nLL <- nLL - ddirichlet(x = frac, alpha = alpha, log = TRUE) # dirichlet prior

    # log jacobian of the multinomial logit, none for CTMC. the first proportion and any fixed ones enter through their sum
    if(prior_jacobian == 1 && is.null(Mrate)) {
      free_prop <- c(0, rep(1, length(frac) - 1)) # every logit but the first region's estimated
      if(!is.null(jacobian_props)) free_prop <- jacobian_props[[i]] # the logits the map leaves estimated
      if(sum(free_prop) > 0) nLL <- nLL - (sum(log(frac[free_prop == 1])) + log(sum(frac[free_prop == 0])))
    }

  } # end i loop

  return(nLL)
}

#' Normal prior on global R0
#'
#' Called once from the "Recruitment R0 (Prior)" section of \code{SPoRC_rtmb.R}.
#' Returns a scalar contribution added directly (unweighted by \code{Wt_Rec})
#' into the joint negative log-likelihood, alongside the other scalar priors
#' (\code{M_nLL}, \code{h_nLL}, etc.); it is not part of the \code{Rec_nLL}
#' recruitment-deviation array, since it penalizes a single global parameter
#' rather than a per-year deviation.
#'
#' @param r0_prior Data frame with columns \code{pop}, \code{mu} (prior mean R0,
#'   natural scale), \code{sd} (prior SD, log scale), one row per penalized
#'   population.
#' @param ln_global_R0 Vector \code{[pop]} of log mean recruitment (R0).
#'
#' @return Numeric scalar negative log-likelihood contribution, summed across
#'   all rows of \code{r0_prior}.
#'
#' @keywords internal
#' @import RTMB
get_r0_prior <- function(r0_prior, ln_global_R0) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  nLL <- 0
  for(i in seq_len(nrow(r0_prior))) {
    p <- r0_prior$pop[i] # population
    nLL <- nLL - RTMB::dnorm(ln_global_R0[p], log(r0_prior$mu[i]), r0_prior$sd[i], TRUE) # normal prior
  } # end i loop

  return(nLL)
}

#' Dirichlet/beta priors on recruitment apportionment
#'
#' Combines the recruitment regional apportionment prior, seasonal
#' apportionment prior, and stray rate prior, since all three feed the single
#' \code{rec_prop_nLL} accumulator in \code{SPoRC_rtmb.R}. Called once from the
#' "Recruitment Proportions (Prior)" / "Stray Rates (Prior)" sections.
#'
#' @param use_rec_region_prop_prior Integer (0/1) switch for the regional
#'   apportionment prior.
#' @param rec_region_prop_prior Data frame with columns \code{pop} and
#'   \code{alpha} (list column of Dirichlet concentration vectors).
#' @param rec_region_prop Array \code{[pop, region]} of recruitment regional
#'   apportionment.
#' @param use_rec_seas_prop_prior,use_fixed_rec_seas_prop Integer (0/1)
#'   switches; the seasonal apportionment prior is skipped when seasonal
#'   apportionment is fixed rather than estimated.
#' @param rec_seas_prop_prior Data frame with columns \code{pop} and
#'   \code{alpha} (list column of Dirichlet concentration vectors).
#' @param rec_seas_prop Array \code{[pop, season]} of recruitment seasonal
#'   apportionment.
#' @param rec_lag,spawn_seas,n_seas Integers controlling which seasons are
#'   structurally zero (age-0 recruits before the spawning event) and so
#'   excluded from the seasonal Dirichlet prior.
#' @param use_stray_rate_prior Integer (0/1) switch for the stray rate prior.
#' @param stray_rate_prior Data frame with columns \code{pop}, \code{block},
#'   \code{mu} (prior mean, natural scale), \code{sd} (prior SD, natural scale).
#' @param stray_rate_pars Array \code{[pop, block]} of stray rate parameters on
#'   the logit scale.
#' @param prior_jacobian Integer. \code{1} adds the log-Jacobian of the
#'   multinomial logit to each Dirichlet row and of the scaled logit to each
#'   stray rate row, see \code{\link{Setup_Mod_Dim}}. \code{0} (default) adds
#'   nothing.
#' @param rec_region_jacobian_props For each regional apportionment row, a
#'   \code{0} or \code{1} for each region, \code{1} where its logit is
#'   estimated, from \code{\link{get_prior_jacobian_rows}}. \code{NULL}
#'   (default) takes every proportion as estimated.
#' @param rec_seas_jacobian_props The same for each seasonal apportionment
#'   row, over the seasons the prior reads.
#' @param stray_jacobian_rows A \code{0} or \code{1} for each stray rate row,
#'   so the Jacobian is added once for each estimated parameter. \code{NULL}
#'   (default) adds it on every row.
#'
#' @return Numeric scalar negative log-likelihood contribution, summed across
#'   all three prior sources.
#'
#' @keywords internal
#' @import RTMB
get_recruitment_proportion_priors <- function(use_rec_region_prop_prior, rec_region_prop_prior, rec_region_prop,
                                               use_rec_seas_prop_prior, use_fixed_rec_seas_prop, rec_seas_prop_prior,
                                               rec_seas_prop, rec_lag, spawn_seas, n_seas,
                                               use_stray_rate_prior, stray_rate_prior, stray_rate_pars,
                                               prior_jacobian = 0,
                                               rec_region_jacobian_props = NULL,
                                               rec_seas_jacobian_props = NULL,
                                               stray_jacobian_rows = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  nLL <- 0

  if(use_rec_region_prop_prior == 1) { # recruitment regional apportionment
    for(i in seq_len(nrow(rec_region_prop_prior))) {
      p <- rec_region_prop_prior$pop[i] # population
      alpha <- rec_region_prop_prior$alpha[[i]] # get concentration values
      nLL <- nLL - ddirichlet(x = rec_region_prop[p,], alpha = alpha, log = TRUE) # dirichlet prior
      if(prior_jacobian == 1) {
        free_prop <- c(0, rep(1, length(rec_region_prop[p,]) - 1)) # every logit but the first region's estimated
        if(!is.null(rec_region_jacobian_props)) free_prop <- rec_region_jacobian_props[[i]] # the logits the map leaves estimated
        prop <- rec_region_prop[p,]
        if(sum(free_prop) > 0) nLL <- nLL - (sum(log(prop[free_prop == 1])) + log(sum(prop[free_prop == 0]))) # log jacobian of the multinomial logit
      }
    }
  }

  if(use_rec_seas_prop_prior == 1 && use_fixed_rec_seas_prop == 0) { # recruitment seasonal apportionment
    for(i in seq_len(nrow(rec_seas_prop_prior))) { # recruitment seasonal apportionment
      p <- rec_seas_prop_prior$pop[i] # population
      alpha <- rec_seas_prop_prior$alpha[[i]] # get concentration values
      # seasons before spawn_seas are structurally zero (age-0 recruits
      # can't predate the spawning event that produced them); not evaluating then ...
      seas_read <- if(rec_lag == 0 && spawn_seas > 1) spawn_seas:n_seas else 1:n_seas
      nLL <- nLL - ddirichlet(x = rec_seas_prop[p, seas_read], alpha = alpha, log = TRUE) # dirichlet prior
      if(prior_jacobian == 1) {
        free_prop <- c(0, rep(1, length(seas_read) - 1)) # every logit but the first season's estimated
        if(!is.null(rec_seas_jacobian_props)) free_prop <- rec_seas_jacobian_props[[i]] # the logits the map leaves estimated
        prop <- rec_seas_prop[p, seas_read]
        if(sum(free_prop) > 0) nLL <- nLL - (sum(log(prop[free_prop == 1])) + log(sum(prop[free_prop == 0]))) # log jacobian of the multinomial logit
      }
    }
  }

  if(use_stray_rate_prior == 1) {
    for(i in seq_len(nrow(stray_rate_prior))) {
      # extract indices
      p <- stray_rate_prior$pop[i]
      b <- stray_rate_prior$block[i]
      # extract beta pars
      mu <- stray_rate_prior$mu[i]
      sd <- stray_rate_prior$sd[i]
      # derive beta pars
      concentration <- mu * (1 - mu) / sd^2 - 1
      alpha <- mu * concentration
      beta <- (1 - mu) * concentration
      # extract values
      stray_rate_val <- 1e-4 + (1 - 2 * 1e-4) * RTMB::plogis(stray_rate_pars[p,b])
      nLL <- nLL - RTMB::dbeta(x = stray_rate_val, shape1 = alpha, shape2 = beta, log = TRUE) # penalize
      add_jacobian <- prior_jacobian == 1 && (is.null(stray_jacobian_rows) || stray_jacobian_rows[i] == 1) # once for each estimated parameter
      if(add_jacobian) {
        stray_rate_unscaled <- RTMB::plogis(stray_rate_pars[p,b]) # the rate before it is scaled into (1e-4, 1 - 1e-4)
        nLL <- nLL - (log(1 - 2 * 1e-4) + log(stray_rate_unscaled) + log(1 - stray_rate_unscaled)) # log jacobian of the scaled logit
      }
    }
  }

  return(nLL)
}

#' Beta prior on tag reporting rate
#'
#' Called once from the "Tag Reporting Rate (Prior)" section of
#' \code{SPoRC_rtmb.R}. Supports both a symmetric-beta parameterization
#' (\code{type == 0}) and a mean/sd beta parameterization (\code{type == 1}).
#'
#' @param conv_tag_fishrep_prior Data frame with columns \code{region},
#'   \code{block}, \code{fleet}, \code{type} (0 = symmetric beta, 1 = mean/sd
#'   beta), \code{mu}, \code{sd}, one row per penalized parameter.
#' @param conv_tag_fish_reporting_pars Array \code{[region, block, fish_fleet]}
#'   of tag reporting rate parameters on the logit scale.
#' @param prior_jacobian Integer. \code{1} adds the log-Jacobian of the logit
#'   to each row of either type, see \code{\link{Setup_Mod_Dim}}. \code{0}
#'   (default) adds nothing.
#' @param jacobian_rows A \code{0} or \code{1} for each row, from
#'   \code{\link{get_prior_jacobian_rows}}, so the Jacobian is added once for
#'   each estimated parameter. \code{NULL} (default) adds it on every row.
#'
#' @return Numeric scalar negative log-likelihood contribution, summed across
#'   all rows of \code{conv_tag_fishrep_prior}.
#'
#' @keywords internal
#' @import RTMB
get_tagrep_prior <- function(conv_tag_fishrep_prior, conv_tag_fish_reporting_pars, prior_jacobian = 0, jacobian_rows = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  nLL <- 0
  for(i in seq_len(nrow(conv_tag_fishrep_prior))) {

    # Extract indices
    r <- conv_tag_fishrep_prior$region[i]
    b <- conv_tag_fishrep_prior$block[i]
    f <- conv_tag_fishrep_prior$fleet[i]

    conv_tag_fishrep_val <- RTMB::plogis(conv_tag_fish_reporting_pars[r,b,f]) # extract tag reporting rate value
    if(conv_tag_fishrep_prior$type[i] == 0) {
      nLL <- nLL - dbeta_symmetric(
        p_val = conv_tag_fishrep_val,
        p_ub = 1,
        p_lb = 0,
        p_prsd = conv_tag_fishrep_prior$sd[i],
        log = TRUE
      ) # penalize
    } # end if symmetric beta

    if(conv_tag_fishrep_prior$type[i] == 1) {
      # extract pars
      mu <- conv_tag_fishrep_prior$mu[i]
      sd <- conv_tag_fishrep_prior$sd[i]
      # derive beta pars
      concentration <- mu * (1 - mu) / sd^2 - 1
      alpha <- mu * concentration
      beta <- (1 - mu) * concentration
      nLL <- nLL - RTMB::dbeta(x = conv_tag_fishrep_val, shape1 = alpha, shape2 = beta, log = TRUE) # penalize
    } # end if for full beta

    add_jacobian <- prior_jacobian == 1 && (is.null(jacobian_rows) || jacobian_rows[i] == 1) # once for each estimated parameter
    if(add_jacobian) nLL <- nLL - (log(conv_tag_fishrep_val) + log(1 - conv_tag_fishrep_val)) # log jacobian of plogis()

  } # end i loop

  return(nLL)
}

# State-Space Numbers at Age ------------------------------------------------

#' State-space numbers at age
#'
#' Penalizes the realized innovation of the centered numbers-at-age state,
#' \eqn{\eta = \log N - \log \hat{N}}, where \eqn{\hat{N}} is the deterministic
#' mortality and ageing prediction the dynamics computed into \code{NAA_pred}
#' before the state overwrote \code{NAA}.
#'
#' The state is a level rather than a deviation, so the prediction is subtracted
#' here instead of multiplying a deviation onto a value the dynamics still
#' computes, which makes the random-effects Hessian block-tridiagonal in
#' year: every term is supported on a two-year block, because \eqn{\eta_y}
#' depends on the states in years \eqn{y} and \eqn{y-1} and on nothing earlier.
#'
#' @param ln_NAA Array \code{[pop, region, year, season, age, sex]} of log numbers
#'   at the start of each season.
#' @param NAA_pred Array of the same shape holding the deterministic prediction.
#' @param sigmaNAA Array of the same shape holding the process error standard
#'   deviation for each cell, already expanded from its blocking structure.
#' @param naa_re_ages Integer vector of age indices the state is active over.
#' @param naa_re_yrs Integer vector of year indices the state is active over.
#'   Indices past \code{dim(NAA_pred)[3]} are projection years from
#'   \code{n_proj_yrs_devs}, whose cells hold the innovation itself.
#' @param naa_re_seas Integer vector of season indices the state is active over.
#'   Season one alone is the annual state, with the numbers deterministic between
#'   seasons.
#' @param NAA_re Integer code for the structure over the age-year grid.
#'   \code{1} independent, \code{2} AR(1)
#'   over ages, \code{3} AR(1) over years with ages independent, \code{4}
#'   separable AR(1) over ages and years, \code{5} and \code{6} the
#'   three-dimensional Gaussian Markov random field on the conditional and the
#'   marginal variance respectively.
#' @param map_ln_NAA Mirror of \code{map$ln_NAA}, \code{NA} where a cell is
#'   estimated but left out of this penalty. \code{NULL} penalizes every cell.
#' @param NAA_pe_pars Array \code{[pop, region, 3, sex]} of correlation
#'   parameters on the unconstrained scale, read as age, year and cohort. Unused
#'   under \code{NAA_re = 1}.
#' @param NAA_re_region Integer code for the structure across regions. \code{0}
#'   independent, \code{1} unstructured.
#' @param NAA_region_corr_pars Array \code{[pop, n_regions(n_regions-1)/2, sex]}
#'   of unconstrained parameters for the region correlation.
#' @param NAA_re_pop,NAA_re_sex Integer codes for the structure across populations
#'   and across sexes. \code{0} independent, \code{1} unstructured.
#' @param NAA_pop_corr_pars,NAA_sex_corr_pars Numeric vectors of unconstrained
#'   parameters for those correlations, one per pair. Both are global to the
#'   model rather than varying over the other dims, so a two-level dim has
#'   exactly one parameter.
#' @param NAA_re_season Integer code for the structure across the active seasons.
#'   \code{0} independent, \code{1} unstructured.
#' @param NAA_season_corr_pars Array \code{[pop, n_k(n_k-1)/2, sex]} of
#'   unconstrained parameters for the season correlation, over the \eqn{n_k}
#'   active seasons.
#'
#' @details
#' Only the independent form admits a standard deviation that varies cell by
#' cell. Every other structure is separable or Markov in a dim, and a
#' per-cell variance is neither, so the setup function holds the year and age
#' standard deviation blocks to one apiece whenever a correlated form is chosen
#' and this function reads one standard deviation per population, region, season
#' and sex. The season dim is whitened before the age and year density is
#' reached, so it keeps its own standard deviation under every form, and gives it
#' up only under \code{NAA_re_season = 1}.
#'
#' @return Scalar negative log likelihood.
#'
#' @keywords internal
#' @import RTMB
Get_NAA_state_penalty <- function(
  ln_NAA,
  NAA_pred,
  sigmaNAA,
  naa_re_ages,
  naa_re_yrs,
  naa_re_seas,
  NAA_re = 1,
  NAA_pe_pars = NULL,
  bias_correct = 0,
  map_ln_NAA = NULL,
  NAA_re_region = 0,
  NAA_region_corr_pars = NULL,
  NAA_re_pop = 0,
  NAA_pop_corr_pars = NULL,
  NAA_re_sex = 0,
  NAA_sex_corr_pars = NULL,
  NAA_re_season = 0,
  NAA_season_corr_pars = NULL,
  naa_re_where = NULL
) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  d <- dim(ln_NAA)
  n_pop <- d[1]
  n_regions <- d[2]
  n_sexes <- d[6]
  ny <- length(naa_re_yrs)
  na <- length(naa_re_ages)
  nk <- length(naa_re_seas)

  # a population that never occupies a region has no numbers there to penalize, and the log below
  # would be taken on a zero
  if(is.null(naa_re_where)) naa_re_where <- base::matrix(1, n_pop, n_regions)
  keep <- array(rep(as.vector(naa_re_where), times = ny * nk * na * n_sexes), dim = c(n_pop, n_regions, ny, nk, na, n_sexes))

  # penalize only if map is not NA
  if(!is.null(map_ln_NAA)) {
    penalized <- !is.na(map_ln_NAA[,,naa_re_yrs,naa_re_seas,naa_re_ages,,drop = FALSE])
    if(!any(penalized)) return(0) # every cell taken over, so the whole penalty goes, whatever the form
    if(!all(penalized)) {
      if(NAA_re != 1 || NAA_re_region > 0 || NAA_re_pop > 0 || NAA_re_sex > 0 || NAA_re_season > 0)
        stop("map_ln_NAA leaves some numbers at age cells out of the penalty while the state is ",
             "correlated over ages, years or another dim. A cell left out sits inside that joint ",
             "density, so it cannot be dropped one at a time. Use NAA_re = 'iid' with no other ",
             "correlation, or leave every cell in the penalty.")
      keep[!penalized] <- 0
    }
  }

  # a projection year has no prediction, and its cell holds the innovation itself, so its log prediction is zero
  fitted <- which(naa_re_yrs <= dim(NAA_pred)[3])
  log_pred <- array(0, dim = c(n_pop, n_regions, ny, nk, na, n_sexes))
  if(length(fitted) > 0) {
    pred <- NAA_pred[,,naa_re_yrs[fitted],naa_re_seas,naa_re_ages,,drop = FALSE] # only filter to fitted years
    pred[keep[,,fitted,,,,drop = FALSE] == 0] <- 1 # not read ... so just input to keep the logarithm and value finite
    log_pred[,,fitted,,,] <- log(pred) # only input for fitted years
  }

  # compute the epsilon for fitted years
  eta <- ln_NAA[,,naa_re_yrs,naa_re_seas,naa_re_ages,,drop = FALSE] - log_pred
  eta[keep == 0] <- 0
  sig <- sigmaNAA[,,naa_re_yrs,naa_re_seas,naa_re_ages,,drop = FALSE] # get sigma NAA

  # bias correction for process error if turned on ...
  if(bias_correct == 1) {
    inflate <- array(1, dim = dim(sig)) # 1 for iid and for 3dmarg, whose sd is already the marginal
    if(!is.null(NAA_pe_pars) && NAA_re %in% c(2, 3, 4)) {
      for(p in 1:n_pop) for(r in 1:n_regions) for(s in 1:n_sexes) {
        f <- 1
        if(NAA_re %in% c(2, 4)) f <- f / (1 - rho_trans(NAA_pe_pars[p,r,1,s])^2) # over ages
        if(NAA_re %in% c(3, 4)) f <- f / (1 - rho_trans(NAA_pe_pars[p,r,2,s])^2) # over years
        inflate[p,r,,,,s] <- f
      } # end p, r, s loop
    }
    eta <- eta + 0.5 * sig^2 * inflate
    eta[keep == 0] <- 0
  }

  # Compute nLL for independent deviatiosn on every dimension
  if(NAA_re == 1 && NAA_re_region == 0 && NAA_re_pop == 0 && NAA_re_sex == 0 && NAA_re_season == 0)
    return(-sum(RTMB::dnorm(as.vector(eta), 0, as.vector(sig), TRUE) * as.vector(keep)))

  if(any(naa_re_where == 0) && (NAA_re_region > 0 || NAA_re_pop > 0))
    stop("naa_re_where drops a population and region cell while the numbers at age state correlates ",
         "across regions or populations. A dropped cell sits inside that joint density, so it cannot ",
         "be left out of it. Give the state every region, or turn the region and population ",
         "correlations off.")

  # initialize nll for other cases (beyond independent cases)
  nll <- 0

  # get correaltion by population (unstructured)
  if(NAA_re_pop > 0) {
    Lp <- build_us_chol(NAA_pop_corr_pars, n_pop)
    flat <- array(eta, dim = c(n_pop, n_regions * ny * nk * na * n_sexes))
    eta <- array(solve(Lp, flat), dim = c(n_pop, n_regions, ny, nk, na, n_sexes))
    nll <- nll + n_regions * ny * nk * na * n_sexes * sum(log(diag(Lp)))
  }

  # get correaltion by sexes (unstructured)
  if(NAA_re_sex > 0) {
    Ls <- build_us_chol(NAA_sex_corr_pars, n_sexes)
    flat <- array(eta, dim = c(n_pop * n_regions * ny * nk * na, n_sexes))
    eta <- array(t(solve(Ls, t(flat))), dim = c(n_pop, n_regions, ny, nk, na, n_sexes))
    nll <- nll + n_pop * n_regions * ny * nk * na * sum(log(diag(Ls)))
  }

  for(p in 1:n_pop) {
    for(s in 1:n_sexes) {

      # get epsilon
      eps <- array(eta[p,,,,,s], dim = c(n_regions, ny, nk, na))

      # get correlation by region (unstructured)
      if(NAA_re_region > 0) {
        Lc <- build_us_chol(NAA_region_corr_pars[p,,s], n_regions)
        flat <- array(eps, dim = c(n_regions, ny * nk * na))
        eps <- array(solve(Lc, flat), dim = c(n_regions, ny, nk, na))
        nll <- nll + ny * nk * na * sum(log(diag(Lc)))
      }

      # correlation by season, unstructured. sliced out one at a time because aperm does not work on the
      # AD types
      if(NAA_re_season > 0) {
        Lk <- build_us_chol(NAA_season_corr_pars[p,,s], nk)
        flat <- array(0, dim = c(nk, n_regions * ny * na))
        for(k in 1:nk) flat[k,] <- as.vector(array(eps[,,k,], dim = c(n_regions, ny, na)))
        flat <- solve(Lk, flat)
        for(k in 1:nk) eps[,,k,] <- array(flat[k,], dim = c(n_regions, ny, na))
        nll <- nll + n_regions * ny * na * sum(log(diag(Lk)))
      }

      for(r in 1:n_regions) {
        if(naa_re_where[p,r] == 0) next # no state in a region this population never occupies
        for(k in 1:nk) {
          sd_prsk <- sig[p,r,1,k,1,s]
          eps_ya <- array(eps[r,,k,], dim = c(ny, na)) # year by age, matching the deviation surfaces
          nll <- nll + penalize_naa_age_year(eps_ya, sd_prsk, NAA_re, if(is.null(NAA_pe_pars)) NULL else NAA_pe_pars[p,r,,s], ny, na)
        } # end k loop
      } # end r loop

    } # end s loop
  } # end p loop

  nll
}

#' Compare one region's age-by-year innovation surface
#'
#' The age and year half of \code{\link{Get_NAA_state_penalty}}, split out so the
#' region correlation can whiten its dim and then reuse this unchanged for
#' every structure, including the three-dimensional field whose cohort term makes
#' it non-separable.
#'
#' @param eps_ya Matrix \code{[year, age]} of innovations, already whitened across
#'   regions when a region correlation is active.
#' @param sd_prs Standard deviation for this population, region and sex.
#' @param NAA_re Integer structure code, as in \code{\link{Get_NAA_state_penalty}}.
#' @param pe Numeric vector of three correlation parameters on the unconstrained
#'   scale, read as age, year and cohort.
#' @param ny,na Number of active years and ages.
#'
#' @return Scalar negative log likelihood.
#'
#' @keywords internal
#' @import RTMB
penalize_naa_age_year <- function(eps_ya, sd_prs, NAA_re, pe, ny, na) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # 1 = independent over ages and years
  if(NAA_re == 1) return(-sum(RTMB::dnorm(as.vector(eps_ya), 0, sd_prs, TRUE)))

  # 3 = autoregression over ages, 7 = over years, 4 = separable over both. The dim a form
  # leaves alone takes an independent standard normal, a valid mean zero unit variance factor
  if(NAA_re %in% c(2, 3, 4)) {
    rho_a <- if(NAA_re %in% c(2, 4)) rho_trans(pe[1]) else 0 # 1dar1 over ages
    rho_y <- if(NAA_re %in% c(3, 4)) rho_trans(pe[2]) else 0 # 1dar1_y over years, 2dar1 over both
    scale <- sd_prs / sqrt(1 - rho_y^2) / sqrt(1 - rho_a^2) # get unit scale
    iid_f <- function(x) sum(RTMB::dnorm(x, 0, 1, TRUE)) # the dim left independent
    f_yr <- if(NAA_re %in% c(3, 4)) function(x) RTMB::dautoreg(x, mu = 0, phi = rho_y, log = TRUE) else iid_f
    f_ag <- if(NAA_re %in% c(2, 4)) function(x) RTMB::dautoreg(x, mu = 0, phi = rho_a, log = TRUE) else iid_f
    return(-RTMB::dseparable(f_yr, f_ag)(eps_ya, scale = scale))
  }

  # 5 and 6 = three-dimensional field on the conditional and the marginal variance
  if(NAA_re %in% c(5, 6)) {
    Q <- Get_3d_precision(na, ny, rho_trans(pe[1]), rho_trans(pe[2]), rho_trans(pe[3]),
                          2 * log(sd_prs), Var_Type = if(NAA_re == 5) 1 else 0)
    # Get_3d_precision numbers its nodes age fastest, so the vector is laid out the same way
    return(-RTMB::dgmrf(x = as.vector(t(eps_ya)), mu = 0, Q = Q, log = TRUE))
  }

  stop("NAA_re code ", NAA_re, " has no penalty branch.")
}

#' Penalty on catchability deviations
#'
#' Annual deviations from a fleet's block catchability, taken as independent,
#' a random walk or an ar1. A fleet whose deviations a dsem has taken over
#' gets no penalty here, since the mirror blanks those cells. A region and
#' fleet's first estimated year, wherever \code{map_ln_q_devs} puts it (e.g.
#' under \code{q_re_years}), gets a random walk's diffuse
#' \code{q_rw_init_sigma} start or an ar1's stationary marginal sd; a later
#' fixed year is passed through at its fixed value instead.
#'
#' @param ln_q_devs Array \code{[n_regions, n_yrs_total, n_fleets]} of log-scale
#'   catchability deviations.
#' @param ln_sigma_q Array \code{[n_regions, n_fleets]} of log-scale deviation
#'   standard deviations.
#' @param q_rho Array \code{[n_regions, n_fleets]} of unconstrained ar1
#'   correlations, read only where \code{q_model} is ar1.
#' @param q_model Integer vector \code{[n_fleets]}: 1 none, 2 iid, 3 random
#'   walk, 4 ar1, 5 dsem.
#' @param map_ln_q_devs Numeric array of map levels the same shape as
#'   \code{ln_q_devs}, \code{NA} where a cell is not penalized.
#' @param q_rw_init_sigma Standard deviation of the first estimated year of a
#'   random walk, or \code{NA} to start it at zero under its own sigma.
#'
#' @return Negative log density, summed over regions, years and fleets.
#'
#' @keywords internal
#' @export
Get_q_dev_penalty <- function(ln_q_devs,
                              ln_sigma_q,
                              q_rho,
                              q_model,
                              map_ln_q_devs = NULL,
                              q_rw_init_sigma = NA) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  d <- dim(ln_q_devs)
  n_regions <- d[1]
  n_yrs <- d[2]
  n_fleets <- d[3]

  nLL <- 0
  if(all(q_model %in% c(1, 5))) return(nLL) # none or dsem: no per-fleet deviation penalty here

  wt <- dev_share_weights(map_ln_q_devs, d) # a deviation shared across pars splits the penalty evenly between (to avoid dbl counting)
  is_est <- array(as.numeric(wt > 0), dim = d)

  for(f in 1:n_fleets) {

    if(q_model[f] %in% c(1, 5)) next
    pe_model <- q_model[f] - 1 # q_model's 2/3/4 (iid/random walk/ar1) shifted to get_dev_pe_nLL's own 1/2/3

    for(r in 1:n_regions) {

      if(sum(is_est[r,,f]) == 0) next
      rho <- if(q_model[f] == 4) 2 / (1 + exp(-2 * q_rho[r,f])) - 1 else 0 # constrain to (-1, 1)

      # figure out which years are penalized or not
      yrs_read <- which(is_est[r,,f] == 1)[1]:n_yrs
      n_yrs_read <- length(yrs_read)

      yr_nLL <- get_dev_pe_nLL(
        devs = ln_q_devs[r,yrs_read,f],
        is_est = is_est[r,yrs_read,f],
        sigma = rep(exp(ln_sigma_q[r,f]), n_yrs_read),
        dev_mu = rep(0, n_yrs_read), # fixed at 0 since mean = estimated q
        PE_model = pe_model,
        rho = rho,
        init_sd = q_rw_init_sigma
      )

      nLL <- nLL + sum(yr_nLL * wt[r,yrs_read,f])

    } # end r loop
  } # end f loop

  return(nLL)

} # end function
