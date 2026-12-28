# Stage 2 of 3: objective function
#
# Parametric growth, with mean length at age and its spread from Schnute or Richards parameters, the
# size-age transition matrix built from them, and optionally weight and maturity at age.

# Growth Curve and Size-Age Key ---------------------------------------------

#' Mean length at age and its spread
#'
#' Von Bertalanffy growth in the Schnute form, with \code{L1} the mean length at age
#' \code{A1}, \code{L2} the mean length at age \code{A2} and \code{K} the growth rate. Below
#' \code{A1}, growth is linear from \code{L0} at age zero, and a Richards coefficient
#' (\code{rho}) other than one applies the same form to lengths raised to that power. The CV
#' is \code{CV1} below \code{A1} and \code{CV2} at and above \code{A2_cv}, and is
#' interpolated in between.
#'
#' @param x Ages (can be non-integer).
#' @param L0 Length at age zero.
#' @param L1 Mean length at age \code{A1}, natural scale.
#' @param L2 Mean length at age \code{A2} (or \eqn{L_\infty} when \code{L2_asymptote = 1}),
#'   natural scale.
#' @param K Growth rate, natural scale.
#' @param CV1 CV (or standard deviation, see \code{sd_type}) of length at young ages,
#'   natural scale.
#' @param CV2 CV (or standard deviation) of length at old ages, natural scale.
#' @param A1 Reference age for \code{L1}.
#' @param A2 Reference age for \code{L2}. When \code{L2_asymptote = 1},
#'   \code{\link{Setup_Mod_Biologicals}} sets this to the plus group age, and it only bounds
#'   the CV interpolation.
#' @param cv_type How the CV is interpolated between \code{A1} and \code{A2_cv}
#'   (default = \code{0}). \code{0} interpolates on length and \code{1} on age.
#' @param sd_type How \code{CV1} and \code{CV2} are read (default = \code{0}). \code{0}
#'   reads them as CVs (the standard deviation is the CV times mean length) and \code{1} as
#'   standard deviations.
#' @param A2_cv Age at and above which \code{CV2} applies (default = \code{NULL}, which uses
#'   \code{A2}).
#' @param rho Richards coefficient, natural scale (default = \code{1}, von Bertalanffy).
#' @param cv_ref CV at each element of \code{x}, used in place of the CV from this curve
#'   (default = \code{NULL}). Used to keep the spread at age of a reference year while the
#'   mean changes under time-varying growth.
#' @param L2_asymptote Whether \code{L2} is the asymptote (default = \code{0}). \code{0}
#'   solves \eqn{L_\infty} from \code{L1} and \code{L2} at their reference ages, while
#'   \code{1} reads \code{L2} as \eqn{L_\infty}. Set by \code{growth_A2 = "Linf"} in
#'   \code{\link{Setup_Mod_Biologicals}}.
#'
#' @return A list with \code{L} (mean length), \code{sd} (standard deviation of length),
#'   \code{Linf} and \code{cv}.
#'
#' @keywords internal
#' @import RTMB
get_laa_curve = function(
  x,
  L0,
  L1,
  L2,
  K,
  CV1,
  CV2,
  A1,
  A2,
  cv_type = 0,
  sd_type = 0,
  A2_cv = NULL,
  rho = 1,
  cv_ref = NULL,
  L2_asymptote = 0
) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  if(is.null(A2_cv)) A2_cv = A2
  # the asymptote, on the power scale for the Richards form. under L2_asymptote the second
  # reference length is the asymptote itself, so there is no reference age to solve it from
  LinfR = if(L2_asymptote == 1) L2^rho else L1^rho + (L2^rho - L1^rho) / (1 - exp(-K * (A2 - A1)))
  Linf = LinfR^(1 / rho)

  # A1 of zero puts every age on the curve and L(0) = L1; the guard keeps x / A1 finite.
  A1_plus = if(A1 > 0) A1 else 1e-6
  below = as.numeric(x < A1)
  # ages below A1 are masked out, and are evaluated at A1 so the power stays on a positive base
  on_curve = (LinfR + (L1^rho - LinfR) * exp(-K * pmax(x - A1, 0)))^(1 / rho)
  L = (L0 + (x / A1_plus) * (L1 - L0)) * below + on_curve * (1 - below)

  above = as.numeric(x >= A2_cv)
  mid = 1 - below - above
  if(cv_type == 0) {
    cv_mid = CV1 + (L - L1) * (CV2 - CV1) / (L2 - L1)
  } else {
    cv_mid = CV1 + (x - A1) * (CV2 - CV1) / (A2_cv - A1)
  }
  cv = if(is.null(cv_ref)) CV1 * below + CV2 * above + cv_mid * mid else cv_ref
  sd = if(sd_type == 0) cv * L else cv

  return(list(L = L, sd = sd, Linf = Linf, cv = cv))

} # end function

#' Grow mean length forward by a fraction of a year
#'
#' Returns the mean length after an elapsed time \eqn{e} from a current mean length
#' \eqn{L}, along the Richards curve (von Bertalanffy when \code{rho = 1}):
#' \deqn{L(t + e)^\rho = L_\infty^\rho + (L^\rho - L_\infty^\rho) e^{-K e}}
#' For a length on the curve, this gives the curve's value \eqn{e} later, so splitting a year
#' into seasons does not change mean length.
#'
#' @param L Mean length at the start.
#' @param e Elapsed time, in years.
#' @param K Growth rate.
#' @param Linf Asymptotic length.
#' @param rho Richards coefficient (default = \code{1}, von Bertalanffy).
#'
#' @return Mean length after the elapsed time.
#'
#' @keywords internal
grow_increment = function(L, e, K, Linf, rho = 1) {
  return((Linf^rho + (L^rho - Linf^rho) * exp(-K * e))^(1 / rho))
} # end function

#' Mean length of the plus group
#'
#' Treats the plus group as a mix of ages from the plus group age on, with numbers declining
#' at \eqn{Z = 0.2} per year and length increasing linearly from the curve's value at the plus
#' group age (\eqn{L_n}) to \eqn{L_\infty} over a second lifetime:
#' \deqn{\bar L_+ = \frac{\sum_{a=0}^{n} e^{-0.2 a}\,[L_n + (a/n)(L_\infty - L_n)]}{\sum_{a=0}^{n} e^{-0.2 a}}}
#' where \eqn{n} is the plus group age.
#'
#' @param L_acc Mean length at the plus group age, from the curve.
#' @param Linf Asymptotic length.
#' @param n_acc Plus group age.
#'
#' @return Mean length of the plus group.
#'
#' @keywords internal
plus_group_size = function(L_acc, Linf, n_acc) {
  a = 0:n_acc
  age_wt = exp(-0.2 * a)
  return(sum(age_wt * (L_acc + (a / n_acc) * (Linf - L_acc))) / sum(age_wt))
} # end function

#' Build an age-length key
#'
#' Returns \eqn{P(l \mid a)}, the probability of each length bin given age, from a normal (or
#' lognormal) distribution of length at age. Lengths below the first bin and above the last
#' are added to the first and last bins, so every column sums to one.
#'
#' @param len_lower Lower edges of the length bins.
#' @param mu Mean length at age.
#' @param sd Standard deviation of length at age.
#' @param dist Distribution of length at age (default = \code{0}). \code{0} is normal, while
#'   \code{1} is lognormal (\code{sd} on the log scale, with the mean bias-corrected so the
#'   arithmetic mean is \code{mu}).
#'
#' @return Age-length key \code{[n_lens x n_ages]}.
#'
#' @keywords internal
#' @import RTMB
get_alk = function(len_lower, mu, sd, dist = 0) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  n_lens = length(len_lower)
  n_ages = length(mu)
  alk = matrix(0, nrow = n_lens, ncol = n_ages)

  for(a in 1:n_ages) {
    if(dist == 0) {
      std_dist = (len_lower - mu[a]) / sd[a]
    } else {
      std_dist = (log(len_lower) - (log(mu[a]) - 0.5 * sd[a]^2)) / sd[a]
    }
    cdf = RTMB::pnorm(std_dist)
    col = c(cdf[2:n_lens], 1) - cdf # upper tail accumulates into the last bin
    col[1] = col[1] + cdf[1] # lower tail accumulates into the first bin
    alk[,a] = col
  } # end a loop

  return(alk)

} # end function

# Year and Cohort State -----------------------------------------------------

#' Growth parameters in one year
#'
#' Applies the time-varying deviations to the base growth parameters of one population,
#' region and sex. Under the log link, a parameter in year \eqn{y} is \eqn{P \exp(\delta_y)},
#' while under the logit link it is kept within its bounds:
#' \deqn{P_y = lo + (hi - lo)\,\mathrm{logit}^{-1}\left(\log\frac{P - lo}{hi - P} + \delta_y\right)}
#' Random walk deviations are stored as the position of the walk, so iid and random walk
#' deviations are applied the same way here (they differ only in their penalty).
#'
#' @param ln_pars Base growth parameters, log scale, of length \code{n_growth_pars} (five for
#'   von Bertalanffy, six with the Richards coefficient last).
#' @param ln_devs Deviations \code{[n_yrs x n_growth_pars]}.
#' @param tv_model Time variation of each parameter, of length \code{n_growth_pars}. Options:
#'   \itemize{
#'     \item \code{0}: Constant
#'     \item \code{1}: iid deviations
#'     \item \code{2}: Random walk
#'   }
#' @param tv_link Link for the deviations. \code{0} is the log link, and \code{1} is the
#'   logit link within \code{bounds}.
#' @param bounds Lower and upper bounds \code{[n_growth_pars x 2]}. Only used under the
#'   logit link.
#' @param y Year index.
#'
#' @return Growth parameters for the year, natural scale, of length six (\code{rho = 1} is
#'   added when the base has five parameters).
#'
#' @keywords internal
get_growth_pars_year = function(ln_pars, ln_devs, tv_model, tv_link, bounds, y) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  growth_pars = exp(ln_pars)
  n_growth_pars = length(ln_pars)

  for(k in 1:n_growth_pars) {
    if(tv_model[k] == 0) next
    dev = ln_devs[y, k]
    if(tv_link == 0) {
      growth_pars[k] = growth_pars[k] * exp(dev)
    } else {
      lower = bounds[k, 1]
      upper = bounds[k, 2]
      # the 1e-7 keeps the logit finite at a bound
      base_logit = log((growth_pars[k] - lower + 1e-7) / (upper - growth_pars[k] + 1e-7))
      growth_pars[k] = lower + (upper - lower) / (1 + exp(-base_logit - dev))
    }
  } # end k loop

  if(n_growth_pars == 5) growth_pars = c(growth_pars, 1) # von Bertalanffy, a Richards coefficient of one

  return(growth_pars)

} # end function

#' Selectivity-weighted weight at age
#'
#' Returns the mean weight at age of the fish taken by a length-selective gear,
#' \eqn{\sum_l P(l \mid a) s(l) w(l) / \sum_l P(l \mid a) s(l)}.
#'
#' @param key Age-length key \eqn{P(l \mid a)} \code{[n_lens x n_ages]}.
#' @param sel_l Selectivity at length, of length \code{n_lens}.
#' @param w_len Weight at the bin midpoints, of length \code{n_lens}.
#'
#' @return Weight at age, of length \code{n_ages}.
#'
#' @keywords internal
get_selected_waa = function(key, sel_l, w_len) {
  num = as.vector(t(key) %*% (sel_l * w_len))
  den = as.vector(t(key) %*% sel_l)
  return(num / (den + 1e-20))
} # end function

#' Growth state at the start of a year
#'
#' Returns the mean length at the start of each age from the curve (with the plus group
#' adjusted by \code{\link{plus_group_size}} when \code{growth_plus_group = 1}) and the
#' asymptotic length.
#'
#' @param growth_pars Growth parameters for the year, natural scale, in the order
#'   \code{L1}, \code{L2}, \code{K}, \code{CV1}, \code{CV2} and \code{rho} (from
#'   \code{\link{get_growth_pars_year}}).
#' @param ages Model ages.
#' @param growth_A1,growth_A2,growth_L0,growth_cv_type,growth_sd_type,growth_plus_group
#'   As in \code{\link{Get_Growth}}.
#' @param growth_L2_asymptote Whether \code{L2} is the asymptote (default = \code{0}), see
#'   \code{\link{get_laa_curve}}.
#' @param settle_time Years from the start of the year to when these fish start growing
#'   (default = \code{0}). Lengths are read from the curve this much earlier, and fish that
#'   have not started growing are at age zero on it.
#'
#' @return A list with \code{L_beg} (mean length at the start of each age) and \code{Linf}.
#'
#' @keywords internal
growth_start_state = function(growth_pars, ages, growth_A1, growth_A2, growth_L0, growth_cv_type, growth_sd_type,
                              growth_plus_group, growth_L2_asymptote = 0, settle_time = 0) {

  # growth parameters
  n_ages = length(ages)
  n_acc = max(ages)
  L1 = growth_pars[1]
  L2 = growth_pars[2]
  K = growth_pars[3]
  CV1 = growth_pars[4]
  CV2 = growth_pars[5]
  rho = growth_pars[6]

  # length at age from the curve
  curve = get_laa_curve(
    x = pmax(ages - settle_time, 0), # time since these fish started growing
    L0 = growth_L0,
    L1 = L1,
    L2 = L2,
    K = K,
    CV1 = CV1,
    CV2 = CV2,
    A1 = growth_A1,
    A2 = growth_A2,
    cv_type = growth_cv_type,
    sd_type = growth_sd_type,
    rho = rho,
    L2_asymptote = growth_L2_asymptote
  )

  # length at the start of the year, with the plus group adjusted for its older fish
  L_beg = curve$L
  L_beg[n_ages] = if(growth_plus_group == 1) plus_group_size(curve$L[n_ages], curve$Linf, n_acc) else curve$L[n_ages]
  return(list(L_beg = L_beg, Linf = curve$Linf))

} # end function

#' Mean length and spread of every age at one point in a year
#'
#' Returns the mean length and standard deviation of each age at elapsed time \code{e} into
#' the year. Under curve growth (\code{cohort = 0}), each age is read from the year's curve,
#' with the plus group grown from its adjusted size. Under cohort growth, propagated ages
#' grow from the start-of-year lengths \code{L_beg} by the year's increment, ages still in
#' the linear phase use the length at \code{A1} their cohort was born with, and ages past
#' \code{A1} that are not yet propagated are on the current year's curve.
#'
#' @param e Elapsed time into the year, in years.
#' @param growth_pars Growth parameters for the year, natural scale, as in
#'   \code{\link{growth_start_state}}.
#' @param ages Model ages.
#' @param growth_A1,growth_A2,growth_L0,growth_cv_type,growth_sd_type As in
#'   \code{\link{Get_Growth}}.
#' @param cohort Whether lengths are advanced by cohort (\code{1}) or read from the year's
#'   curve (\code{0}).
#' @param L_beg Mean length at the start of the year for each age.
#' @param L1_birth Mean length at \code{A1} in the birth year of each age's cohort, used under
#'   cohort growth.
#' @param cv_ref CV at each age used in place of the CV from the curve, or \code{NULL}.
#' @param a_prop First age that is propagated under cohort growth (the first integer age past
#'   \code{A1}).
#' @param len_devs Deviations on mean length at age, log scale, one per age
#'   (default = \code{NULL}, parametric curve only).
#' @param growth_L2_asymptote Whether \code{L2} is the asymptote (default = \code{0}), see
#'   \code{\link{get_laa_curve}}.
#' @param settle_time As in \code{\link{growth_start_state}} (default = \code{0}).
#'
#' @return A list with \code{L}, \code{sd}, \code{cv} and \code{Linf}.
#'
#' @keywords internal
growth_laa_at = function(e, growth_pars, ages, growth_A1, growth_A2, growth_L0, growth_cv_type, growth_sd_type,
                         cohort, L_beg, L1_birth, cv_ref, a_prop, len_devs = NULL, growth_L2_asymptote = 0,
                         settle_time = 0) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # growth parameters
  n_ages = length(ages)
  L1 = growth_pars[1]
  L2 = growth_pars[2]
  K = growth_pars[3]
  CV1 = growth_pars[4]
  CV2 = growth_pars[5]
  rho = growth_pars[6]

  # time since these fish started growing, at this point in the year
  x = pmax(ages + e - settle_time, 0)

  curve = get_laa_curve(
    x = x,
    L0 = growth_L0,
    L1 = L1,
    L2 = L2,
    K = K,
    CV1 = CV1,
    CV2 = CV2,
    A1 = growth_A1,
    A2 = growth_A2,
    cv_type = growth_cv_type,
    sd_type = growth_sd_type,
    A2_cv = growth_A2,
    rho = rho,
    cv_ref = cv_ref,
    L2_asymptote = growth_L2_asymptote
  )

  Linf = curve$Linf
  L = curve$L

  if(cohort == 0) {
    # the plus group grows from its adjusted size rather than from the curve
    L[n_ages] = grow_increment(L_beg[n_ages], e, K, Linf, rho)
  } else {
    for(i in 1:n_ages) {
      a = ages[i]
      if(x[i] < growth_A1) {
        L[i] = growth_L0 + (x[i] / (if(growth_A1 > 0) growth_A1 else 1e-6)) * (L1_birth[i] - growth_L0)
      } else if(x[i] == growth_A1) {
        L[i] = L1_birth[i]
      } else if(a >= a_prop) {
        L[i] = grow_increment(L_beg[i], e, K, Linf, rho)
      }
      # otherwise past A1 but not yet propagated, the current year's curve already in L
    } # end i loop
  }

  # semi-parametric growth is the parametric mean at age times a year-by-age deviation surface,
  # applied after the curve so the deviations are relative to parametric growth
  if(!is.null(len_devs)) L = L * exp(len_devs)

  # the spread follows the CV rule at the size reached, or the first year's CV at age
  if(is.null(cv_ref)) {
    above = as.numeric(x >= growth_A2)
    below = as.numeric(x < growth_A1)
    mid = 1 - above - below
    cv_mid = if(growth_cv_type == 0) CV1 + (L - L1) * (CV2 - CV1) / (L2 - L1) else curve$cv
    cv = CV1 * below + CV2 * above + cv_mid * mid
  } else {
    cv = cv_ref
  }
  sd = if(growth_sd_type == 0) cv * L else cv

  return(list(L = L, sd = sd, cv = cv, Linf = Linf))

} # end function

# Growth Surface ------------------------------------------------------------

#' Growth module
#'
#' Builds the size-age transition (age-length key) arrays and, when \code{derive_waa = 1},
#' weight at age from the growth parameters, for every year. Each fleet has its own key and
#' weight at age, evaluated at that fleet's timing in the season, with fishery fleets at mid
#' season, surveys at \code{t_srv}, and spawning at \code{t_spawn}.
#'
#' @section Time variation:
#' With no deviations, the key is built once and used for all years. With deviations and
#' \code{growth_tv_type = 0} ("curve"), each year's lengths are read from that year's curve.
#' Under \code{growth_tv_type = 1} ("cohort"), lengths are advanced cohort by cohort from
#' \code{growth_cohort_styr}, which needs each year's numbers at age for the plus group. Those
#' years are filled one at a time within the population dynamics by
#' \code{\link{Get_Growth_Year}}, so only the years up to \code{growth_cohort_styr} are
#' evaluated here (all on the first year's curve).
#'
#' @section Timing within the year:
#' Each point in a season is the season's start (the summed durations of earlier seasons)
#' plus the elapsed fraction of the season times its duration. Mean length is read from the
#' curve at the integer age plus that elapsed time, and the plus group grows from its
#' adjusted size over the same elapsed time. Thus, under constant growth, splitting the year
#' into seasons does not change mean length. Fleets with the same timing share one
#' evaluation. Seasonal multipliers on \eqn{K} are not used.
#'
#' @param ln_growth_pars Growth parameters
#'   \code{[n_pop x n_regions x n_sexes x n_growth_pars]}, log scale, in the order \code{L1},
#'   \code{L2}, \code{K}, \code{CV1}, \code{CV2} and, for the Richards form, \code{rho}.
#' @param growth_A1 Reference age for \code{L1}, see \code{\link{get_laa_curve}}.
#' @param growth_A2 Reference age for \code{L2}, see \code{\link{get_laa_curve}}.
#' @param growth_L0 Length at age zero.
#' @param growth_len_lower Lower edges of the length bins.
#' @param growth_cv_type How the CV is interpolated, see \code{\link{get_laa_curve}}.
#' @param growth_sd_type Whether the CV parameters are CVs or standard deviations, see
#'   \code{\link{get_laa_curve}}.
#' @param growth_dist Distribution of length at age, see \code{\link{get_alk}}.
#' @param growth_plus_group Whether to adjust the plus group length with
#'   \code{\link{plus_group_size}} (\code{0} or \code{1}).
#' @param growth_L2_asymptote Whether \code{L2} is the asymptote (default = \code{0}), see
#'   \code{\link{get_laa_curve}}.
#' @param derive_waa Whether to build weight at age from the key (\code{0} or \code{1}).
#' @param wt_len_pars Weight-length parameters \eqn{a} and \eqn{b} in \eqn{W = a L^b}
#'   \code{[n_pop x n_regions x n_sexes x 2]}. Only used when \code{derive_waa = 1}.
#' @param ages Model ages.
#' @param seasdur Season durations, as fractions of a year.
#' @param spawn_seas Spawning season.
#' @param t_spawn Fraction of the spawning season elapsed at spawning.
#' @param n_pop,n_regions,n_yrs,n_seas,n_sexes,n_fish_fleets,n_srv_fleets Model dimensions.
#' @param t_srv Survey timing \code{[n_regions x n_seas x n_srv_fleets]}, the fraction of
#'   the season elapsed when each survey is taken.
#' @param ln_growth_devs Time-varying deviations
#'   \code{[n_pop x n_regions x n_yrs x n_growth_pars x n_sexes]} (default = \code{NULL},
#'   none). Years past \code{n_yrs} are not used, e.g., the projected years under cohort
#'   growth.
#' @param growth_tv_model Time variation of each parameter, see
#'   \code{\link{get_growth_pars_year}} (default = \code{NULL}, all constant).
#' @param growth_tv_link Link for the deviations (default = \code{0}). \code{0} is the log
#'   link and \code{1} is the logit link within \code{growth_par_bounds}.
#' @param growth_par_bounds Bounds \code{[n_growth_pars x 2]} for the logit link
#'   (default = \code{NULL}).
#' @param growth_tv_type How time-varying growth is applied (default = \code{0}). \code{0}
#'   ("curve") puts each year on its own curve, while \code{1} ("cohort") advances lengths
#'   by cohort.
#' @param growth_cohort_styr Year index where cohort growth starts (default = \code{1}).
#' @param years_eval Years to evaluate (default = \code{NULL}, every year, or the years up
#'   to \code{growth_cohort_styr} under cohort growth).
#' @param ln_growth_semipar_devs Deviations on mean length at age
#'   \code{[n_pop x n_regions x n_yrs x n_ages x n_sexes]}, log scale (default = \code{NULL},
#'   none). These multiply the parametric mean length at age, while the CV at age is
#'   unchanged.
#' @param growth_semipar Process error structure of those deviations (default = \code{0},
#'   none). Only whether it is nonzero is used here, since the penalty is in the objective.
#' @param growth_settle_time Years from the start of the year to when each population starts
#'   growing \code{[n_pop]} (default = \code{NULL}, all zero).
#'
#' @return A list with:
#'   \describe{
#'     \item{\code{SizeAgeTrans_fish}, \code{SizeAgeTrans_srv}}{Age-length key of each
#'       fleet \code{[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x
#'       n_fleets]}}
#'     \item{\code{SizeAgeTrans_spawn}}{Age-length key at spawning
#'       \code{[n_pop x n_regions x n_yrs x n_lens x n_ages x n_sexes]}}
#'     \item{\code{mean_LAA_fish}, \code{sd_LAA_fish}, \code{mean_LAA_srv},
#'       \code{sd_LAA_srv}}{Mean and standard deviation of length at age of each fleet
#'       \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fleets]}}
#'     \item{\code{mean_LAA_spawn}, \code{sd_LAA_spawn}}{Mean and standard deviation of
#'       length at age at spawning \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x
#'       n_sexes]}}
#'     \item{\code{L_beg}}{Mean length at the start of the year
#'       \code{[n_pop x n_regions x n_yrs x n_ages x n_sexes]}}
#'     \item{\code{Linf}}{Asymptotic length \code{[n_pop x n_regions x n_yrs x n_sexes]}}
#'     \item{\code{growth_pars_y}}{Growth parameters in each year
#'       \code{[n_pop x n_regions x n_yrs x 6 x n_sexes]}}
#'     \item{\code{WAA}, \code{WAA_fish}, \code{WAA_srv}}{Weight at age at spawning, and of
#'       each fishery and survey fleet (only when \code{derive_waa = 1})}
#'   }
#'
#' @keywords internal
#' @import RTMB
Get_Growth = function(
  ln_growth_pars,
  growth_A1,
  growth_A2,
  growth_L0,
  growth_len_lower,
  growth_cv_type,
  growth_sd_type,
  growth_dist,
  growth_plus_group,
  growth_L2_asymptote = 0,
  derive_waa,
  wt_len_pars,
  ages,
  seasdur,
  spawn_seas,
  t_spawn,
  n_pop,
  n_regions,
  n_yrs,
  n_seas,
  n_sexes,
  n_fish_fleets,
  n_srv_fleets,
  t_srv,
  ln_growth_devs = NULL,
  growth_tv_model = NULL,
  growth_tv_link = 0,
  growth_par_bounds = NULL,
  growth_tv_type = 0,
  growth_cohort_styr = 1,
  years_eval = NULL,
  ln_growth_semipar_devs = NULL,
  growth_semipar = 0,
  growth_settle_time = NULL
) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # dimensions and which growth options are on
  n_ages = length(ages)
  n_lens = length(growth_len_lower)
  n_growth_pars = dim(ln_growth_pars)[4]
  if(is.null(growth_tv_model)) growth_tv_model = rep(0, n_growth_pars)
  if(is.null(growth_settle_time)) growth_settle_time = rep(0, n_pop) # every population grows from the start of the year
  tv_any = any(growth_tv_model > 0)
  semipar = growth_semipar > 0 && !is.null(ln_growth_semipar_devs)
  # under cohort growth this function only builds the years before the propagation starts
  if(is.null(years_eval)) years_eval = if(growth_tv_type == 1) seq_len(growth_cohort_styr) else 1:n_yrs
  if(length(years_eval) == 0) years_eval = 1

  # containers
  out = growth_containers(n_pop, n_regions, n_yrs, n_seas, n_lens, n_ages, n_sexes, n_fish_fleets, n_srv_fleets, derive_waa)

  for(p in 1:n_pop) {
    for(r in 1:n_regions) {
      for(s in 1:n_sexes) {

        # growth deviations of this population, region and sex
        if(is.null(ln_growth_devs)) {
          devs_prs = matrix(0, n_yrs, n_growth_pars)
        } else {
          # cohort growth stops at the last fitted year, while the deviations also cover the projected years
          devs_prs = matrix(ln_growth_devs[p,r,1:n_yrs,,s], n_yrs, n_growth_pars)
        }
        # parameters of the first year set the state every year starts from under
        # constant or curve growth, and the first year's CV under cohort growth
        growth_pars_1 = get_growth_pars_year(ln_growth_pars[p,r,s,], devs_prs, growth_tv_model, growth_tv_link, growth_par_bounds, 1)
        start = growth_start_state(growth_pars_1, ages, growth_A1, growth_A2, growth_L0, growth_cv_type, growth_sd_type, growth_plus_group, growth_L2_asymptote, settle_time = growth_settle_time[p])
        w_mid = wt_len_pars[p,r,s,1] * growth_len_mid(growth_len_lower)^wt_len_pars[p,r,s,2] # weight at the bin midpoints

        # years that share one curve are evaluated once and propagated out; a
        # deviation surface on mean length at age makes every year its own
        constant = (!tv_any || growth_tv_type == 1) && !semipar
        for(y in years_eval) {

          if(constant) {
            growth_pars_yr = growth_pars_1
          } else {
            growth_pars_yr = get_growth_pars_year(ln_growth_pars[p,r,s,], devs_prs, growth_tv_model, growth_tv_link, growth_par_bounds, y)
          }
          if(constant) {
            start_yr = start
          } else {
            start_yr = growth_start_state(growth_pars_yr, ages, growth_A1, growth_A2, growth_L0, growth_cv_type, growth_sd_type, growth_plus_group, growth_L2_asymptote, settle_time = growth_settle_time[p])
          }
          fill_yrs = if(constant) years_eval else y

          out = growth_fill_year(
            out,
            p,
            r,
            s,
            fill_yrs,
            growth_pars_yr,
            start_yr$L_beg,
            L1_birth = NULL,
            cv_ref_fn = NULL,
            a_prop = NULL,
            cohort = 0,
            ages,
            growth_A1,
            growth_A2,
            growth_L0,
            growth_len_lower,
            growth_cv_type,
            growth_sd_type,
            growth_dist,
            derive_waa,
            w_mid,
            seasdur,
            spawn_seas,
            t_spawn,
            n_seas,
            t_srv,
            len_devs = if(semipar) ln_growth_semipar_devs[p,r,y,,s] else NULL,
            growth_L2_asymptote = growth_L2_asymptote,
            settle_time = growth_settle_time[p]
          )
          if(constant) break
        } # end y loop

      } # end s loop
    } # end r loop
  } # end p loop

  return(out)

} # end function

# Year by Year Growth -------------------------------------------------------

#' Length bin midpoints from the lower edges
#'
#' The last bin is given the width of the bin before it.
#'
#' @param len_lower Lower edges of the length bins.
#'
#' @return Bin midpoints.
#'
#' @keywords internal
growth_len_mid = function(len_lower) {
  n = length(len_lower)
  widths = diff(len_lower)
  return(len_lower + c(widths, widths[n - 1]) / 2)
} # end function

#' Empty arrays for the growth module output
#'
#' @param n_pop,n_regions,n_yrs,n_seas,n_lens,n_ages,n_sexes,n_fish_fleets,n_srv_fleets
#'   Model dimensions.
#' @param derive_waa Whether to include the weight at age arrays (\code{0} or \code{1}).
#'
#' @return A list of zero arrays, with the elements returned by \code{\link{Get_Growth}}.
#'
#' @keywords internal
growth_containers = function(n_pop, n_regions, n_yrs, n_seas, n_lens, n_ages, n_sexes, n_fish_fleets, n_srv_fleets, derive_waa) {

  out = list(
    SizeAgeTrans_fish = array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_lens, n_ages, n_sexes, n_fish_fleets)),
    SizeAgeTrans_srv = array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_lens, n_ages, n_sexes, n_srv_fleets)),
    SizeAgeTrans_spawn = array(0, dim = c(n_pop, n_regions, n_yrs, n_lens, n_ages, n_sexes)),
    mean_LAA_fish = array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes, n_fish_fleets)),
    sd_LAA_fish = array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes, n_fish_fleets)),
    mean_LAA_srv = array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes, n_srv_fleets)),
    sd_LAA_srv = array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes, n_srv_fleets)),
    mean_LAA_spawn = array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes)),
    sd_LAA_spawn = array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes)),
    L_beg = array(0, dim = c(n_pop, n_regions, n_yrs, n_ages, n_sexes)),
    Linf = array(0, dim = c(n_pop, n_regions, n_yrs, n_sexes)),
    growth_pars_y = array(0, dim = c(n_pop, n_regions, n_yrs, 6, n_sexes))
  )
  if(derive_waa == 1) {
    out$WAA = array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes))
    out$WAA_fish = array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes, n_fish_fleets))
    out$WAA_srv = array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes, n_srv_fleets))
  }
  return(out)

} # end function

#' Fill the growth output of one population, region and sex for a set of years
#'
#' Evaluates growth at every point in the season a fleet or spawning needs, builds the
#' age-length keys and weight at age, and writes them into the years in \code{fill_yrs}, which
#' all start from the same state.
#'
#' @param out Growth output list, from \code{\link{growth_containers}}.
#' @param p,r,s Population, region and sex indices.
#' @param fill_yrs Years to fill.
#' @param growth_pars Growth parameters for these years, natural scale, as in
#'   \code{\link{growth_start_state}}.
#' @param L_beg Mean length at the start of the year for each age.
#' @param L1_birth Mean length at \code{A1} in the birth year of each age's cohort, used under
#'   cohort growth (\code{NULL} otherwise).
#' @param cv_ref_fn Function of elapsed time that returns the CV at age from the first year's
#'   curve, used under cohort growth (\code{NULL} otherwise).
#' @param a_prop First age that is propagated under cohort growth (\code{NULL} otherwise).
#' @param cohort Whether lengths are advanced by cohort (\code{1}) or read from the year's
#'   curve (\code{0}).
#' @param ages Model ages.
#' @param growth_A1,growth_A2,growth_L0,growth_len_lower,growth_cv_type,growth_sd_type,growth_dist
#'   As in \code{\link{Get_Growth}}.
#' @param derive_waa Whether to build weight at age (\code{0} or \code{1}).
#' @param w_mid Weight at the length bin midpoints.
#' @param seasdur,spawn_seas,t_spawn,n_seas,t_srv As in \code{\link{Get_Growth}}.
#' @param len_devs Deviations on mean length at age, log scale, one per age
#'   (default = \code{NULL}, none).
#' @param growth_L2_asymptote Whether \code{L2} is the asymptote (default = \code{0}), see
#'   \code{\link{get_laa_curve}}.
#'
#' @return \code{out} with these years filled.
#'
#' @keywords internal
growth_fill_year = function(out, p, r, s, fill_yrs, growth_pars, L_beg, L1_birth, cv_ref_fn, a_prop, cohort,
                            ages, growth_A1, growth_A2, growth_L0, growth_len_lower, growth_cv_type, growth_sd_type, growth_dist,
                            derive_waa, w_mid, seasdur, spawn_seas, t_spawn, n_seas, t_srv, len_devs = NULL,
                            growth_L2_asymptote = 0, settle_time = 0) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  n_yr_fill = length(fill_yrs)
  cum_before = c(0, cumsum(seasdur))[1:n_seas] # fraction of the year elapsed at each season start
  rep_yrs = function(x) rep(x, each = n_yr_fill) # lays the years fastest for a [years, ...] block

  for(y in fill_yrs) {
    out$L_beg[p,r,y,,s] = L_beg
    out$growth_pars_y[p,r,y,,s] = growth_pars
  } # end y loop

  for(seas in 1:n_seas) {

    # every point in the season something is read at, which is each fishery fleet at mid season, each survey
    # at its t_srv, and the spawning weight at t_spawn. each distinct point is evaluated once
    fish_t_seas = rep(0.5, dim(out$SizeAgeTrans_fish)[8])
    t_srv_seas = as.vector(t_srv[r, seas, ])
    t_unique = unique(c(fish_t_seas, t_srv_seas, if(seas == spawn_seas) t_spawn))

    for(k in seq_along(t_unique)) {

      timing = t_unique[k]
      elapsed = cum_before[seas] + timing * seasdur[seas] # real age offset of every age class at this point
      cv_ref = if(is.null(cv_ref_fn)) NULL else cv_ref_fn(elapsed)
      laa_at = growth_laa_at(
        e = elapsed,
        growth_pars = growth_pars,
        ages = ages,
        growth_A1 = growth_A1,
        growth_A2 = growth_A2,
        growth_L0 = growth_L0,
        growth_cv_type = growth_cv_type,
        growth_sd_type = growth_sd_type,
        cohort = cohort,
        L_beg = L_beg,
        L1_birth = L1_birth,
        cv_ref = cv_ref,
        a_prop = a_prop,
        len_devs = len_devs,
        growth_L2_asymptote = growth_L2_asymptote,
        settle_time = settle_time
      )
      L = laa_at$L
      sd = laa_at$sd
      for(y in fill_yrs) {
        out$Linf[p,r,y,s] = laa_at$Linf
      } # end y loop
      alk = get_alk(growth_len_lower, L, sd, dist = growth_dist) # n_lens x n_ages (get alk for sizeage)
      waa = if(derive_waa == 1) as.vector(t(alk) %*% w_mid) else NULL

      # get fishery
      for(f in which(fish_t_seas == timing)) {
        out$SizeAgeTrans_fish[p,r,fill_yrs,seas,,,s,f] = rep_yrs(alk)
        out$mean_LAA_fish[p,r,fill_yrs,seas,,s,f] = rep_yrs(L)
        out$sd_LAA_fish[p,r,fill_yrs,seas,,s,f] = rep_yrs(sd)
        if(derive_waa == 1) out$WAA_fish[p,r,fill_yrs,seas,,s,f] = rep_yrs(waa)
      } # end f loop

      # get survey
      for(sf in which(t_srv_seas == timing)) {
        out$SizeAgeTrans_srv[p,r,fill_yrs,seas,,,s,sf] = rep_yrs(alk)
        out$mean_LAA_srv[p,r,fill_yrs,seas,,s,sf] = rep_yrs(L)
        out$sd_LAA_srv[p,r,fill_yrs,seas,,s,sf] = rep_yrs(sd)
        if(derive_waa == 1) out$WAA_srv[p,r,fill_yrs,seas,,s,sf] = rep_yrs(waa)
      } # end sf loop

      # get spawning
      if(seas == spawn_seas && timing == t_spawn) {
        out$SizeAgeTrans_spawn[p,r,fill_yrs,,,s] = rep_yrs(alk)
        out$mean_LAA_spawn[p,r,fill_yrs,seas,,s] = rep_yrs(L)
        out$sd_LAA_spawn[p,r,fill_yrs,seas,,s] = rep_yrs(sd)
        if(derive_waa == 1) out$WAA[p,r,fill_yrs,seas,,s] = rep_yrs(waa)
      }

    } # end k loop
  } # end seas loop

  return(out)

} # end function

#' Cohort growth, one year at a time
#'
#' Used with \code{\link{Get_Growth}} under cohort growth (\code{growth_tv_type = 1}). For
#' year \code{y}, builds every key, length and weight from the start-of-year lengths, then
#' advances the lengths to the next year with that year's parameters. Propagated ages grow by
#' the year's increment, the first propagated age is placed on the year's curve, ages in the
#' linear phase keep the length at \code{A1} their cohort was born with, and the plus group
#' length is the average of the cohort entering it and the fish already in it, weighted by
#' their numbers at the start of the year. The CV at age is kept at the first year's values.
#'
#' @param growth Output of \code{\link{Get_Growth}}, with the years before cohort growth
#'   starts filled.
#' @param y Year index.
#' @param NAA_y Numbers at age at the start of year \code{y}
#'   \code{[n_pop x n_regions x n_ages x n_sexes]}, used for the plus group.
#' @param ln_growth_pars,ln_growth_devs,growth_tv_model,growth_tv_link,growth_par_bounds
#'   As in \code{\link{Get_Growth}}.
#' @param growth_A1,growth_A2,growth_L0,growth_len_lower,growth_cv_type,growth_sd_type,growth_dist,growth_plus_group
#'   As in \code{\link{Get_Growth}}.
#' @param growth_L2_asymptote Whether \code{L2} is the asymptote (default = \code{0}), see
#'   \code{\link{get_laa_curve}}.
#' @param derive_waa,wt_len_pars,ages,seasdur,spawn_seas,t_spawn,n_pop,n_regions,n_seas,n_sexes
#'   As in \code{\link{Get_Growth}}.
#' @param t_srv Survey timing, as in \code{\link{Get_Growth}}.
#' @param ln_growth_semipar_devs Deviations on mean length at age, as in
#'   \code{\link{Get_Growth}} (default = \code{NULL}, none).
#' @param growth_semipar Process error structure of those deviations, as in
#'   \code{\link{Get_Growth}} (default = \code{0}, none).
#' @param growth_settle_time As in \code{\link{Get_Growth}} (default = \code{NULL}, all
#'   zero).
#'
#' @return The \code{growth} list with year \code{y} filled and, when a year follows,
#'   \code{L_beg[,, y + 1,,]} set to the start-of-year lengths of the next year.
#'
#' @keywords internal
#' @import RTMB
Get_Growth_Year = function(
  growth,
  y,
  NAA_y,
  ln_growth_pars,
  ln_growth_devs,
  growth_tv_model,
  growth_tv_link,
  growth_par_bounds,
  growth_A1,
  growth_A2,
  growth_L0,
  growth_len_lower,
  growth_cv_type,
  growth_sd_type,
  growth_dist,
  growth_plus_group,
  growth_L2_asymptote = 0,
  derive_waa,
  wt_len_pars,
  ages,
  seasdur,
  spawn_seas,
  t_spawn,
  n_pop,
  n_regions,
  n_seas,
  n_sexes,
  t_srv,
  ln_growth_semipar_devs = NULL,
  growth_semipar = 0,
  growth_settle_time = NULL
) {

  "[<-" <- RTMB::ADoverload("[<-")

  n_ages = length(ages)
  n_acc = max(ages)
  n_yrs = dim(growth$L_beg)[3]
  n_growth_pars = dim(ln_growth_pars)[4]
  if(is.null(growth_settle_time)) growth_settle_time = rep(0, n_pop) # every population grows from the start of the year

  for(p in 1:n_pop) {

    # the first integer age whose start-of-year size is advanced; the age
    # before it sits on the current year's curve
    settle_time = growth_settle_time[p]
    a_prop = ceiling(growth_A1 + settle_time) + 1

    for(r in 1:n_regions) {
      for(s in 1:n_sexes) {

        if(is.null(ln_growth_devs)) {
          devs_prs = matrix(0, n_yrs, n_growth_pars)
        } else {
          # cohort growth stops at the last fitted year, while the deviations also cover the projected years
          devs_prs = matrix(ln_growth_devs[p,r,1:n_yrs,,s], n_yrs, n_growth_pars)
        }
        pars_at = function(yy) get_growth_pars_year(ln_growth_pars[p,r,s,], devs_prs, growth_tv_model, growth_tv_link, growth_par_bounds, yy)
        growth_pars_1 = pars_at(1)
        growth_pars_yr = pars_at(y)
        w_mid = wt_len_pars[p,r,s,1] * growth_len_mid(growth_len_lower)^wt_len_pars[p,r,s,2]

        # the length at A1 each cohort was born with, which is its birth year's L1, or the
        # first year's for cohorts older than the model
        L1_birth = rep(0, n_ages)
        for(i in 1:n_ages) {
          L1_birth[i] = pars_at(max(1, y - ages[i]))[1]
        } # end i loop

        # the spread at age comes from the first year's own curve at each timing and stays there
        # while the mean moves
        start = growth_start_state(growth_pars_1, ages, growth_A1, growth_A2, growth_L0, growth_cv_type, growth_sd_type, growth_plus_group, growth_L2_asymptote, settle_time = settle_time)
        cv_ref_fn = function(elapsed) growth_laa_at(
          e = elapsed,
          growth_pars = growth_pars_1,
          ages = ages,
          growth_A1 = growth_A1,
          growth_A2 = growth_A2,
          growth_L0 = growth_L0,
          growth_cv_type = growth_cv_type,
          growth_sd_type = growth_sd_type,
          cohort = 0,
          L_beg = start$L_beg,
          L1_birth = NULL,
          cv_ref = NULL,
          a_prop = a_prop,
          growth_L2_asymptote = growth_L2_asymptote,
          settle_time = settle_time
        )$cv

        L_beg = growth$L_beg[p,r,y,,s]
        growth = growth_fill_year(
          growth,
          p,
          r,
          s,
          y,
          growth_pars_yr,
          L_beg,
          L1_birth,
          cv_ref_fn,
          a_prop,
          cohort = 1,
          ages,
          growth_A1,
          growth_A2,
          growth_L0,
          growth_len_lower,
          growth_cv_type,
          growth_sd_type,
          growth_dist,
          derive_waa,
          w_mid,
          seasdur,
          spawn_seas,
          t_spawn,
          n_seas,
          t_srv,
          len_devs = if(growth_semipar > 0 && !is.null(ln_growth_semipar_devs)) ln_growth_semipar_devs[p,r,y,,s] else NULL,
          growth_L2_asymptote = growth_L2_asymptote,
          settle_time = settle_time
        )

        # hold the state to next year with this year's increment
        if(y < n_yrs) {
          K = growth_pars_yr[3]
          rho = growth_pars_yr[6]
          Linf = growth$Linf[p,r,y,s]
          L_next = growth_laa_at(
            e = 0,
            growth_pars = growth_pars_yr,
            ages = ages,
            growth_A1 = growth_A1,
            growth_A2 = growth_A2,
            growth_L0 = growth_L0,
            growth_cv_type = growth_cv_type,
            growth_sd_type = growth_sd_type,
            cohort = 0,
            L_beg = L_beg,
            L1_birth = NULL,
            cv_ref = NULL,
            a_prop = a_prop,
            growth_L2_asymptote = growth_L2_asymptote,
            settle_time = settle_time
          )$L # the year's curve at integer ages
          grown = grow_increment(L_beg, 1, K, Linf, rho) # every age one year later
          for(i in 1:n_ages) {
            a = ages[i]
            if(a < a_prop) next # rebuilt from the linear phase and the curve next year
            if(a == a_prop) { # the first propagated age starts on this year's curve
              L_next[i] = L_next[i]
              next
            }
            if(a < n_acc) L_next[i] = grown[i - 1]
          } # end i loop
          # the plus group is the cohort entering it and the fish already there,
          # blended by their numbers at the start of this year
          N_in = NAA_y[p,r,n_ages - 1,s]
          N_old = NAA_y[p,r,n_ages,s]
          L_next[n_ages] = ((N_in + 0.01) * grown[n_ages - 1] + (N_old + 0.01) * grown[n_ages]) / (N_in + N_old + 0.02)
          growth$L_beg[p,r,y + 1,,s] = L_next
        }

      } # end s loop
    } # end r loop
  } # end p loop

  return(growth)

} # end function


# Model Interface Helpers ---------------------------------------------------

#' Copy one year of growth output into the model arrays
#'
#' Under cohort growth, a year's keys, lengths, weights and growth parameters are only known
#' once the population dynamics reach that year, so they are copied into the model arrays one
#' year at a time.
#'
#' @param dest Named list of the model's growth arrays.
#' @param growth Growth output, from \code{\link{Get_Growth_Year}}.
#' @param y Year index to copy.
#' @param derive_waa Whether the weight at age arrays are present (\code{0} or \code{1}).
#'
#' @return \code{dest} with year \code{y} filled.
#'
#' @keywords internal
#' @import RTMB
growth_take_year = function(dest, growth, y, derive_waa) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  dest$SizeAgeTrans_fish[,,y,,,,,] = growth$SizeAgeTrans_fish[,,y,,,,,]
  dest$SizeAgeTrans_srv[,,y,,,,,] = growth$SizeAgeTrans_srv[,,y,,,,,]
  dest$SizeAgeTrans_spawn[,,y,,,] = growth$SizeAgeTrans_spawn[,,y,,,]
  dest$mean_LAA_fish[,,y,,,,] = growth$mean_LAA_fish[,,y,,,,]
  dest$sd_LAA_fish[,,y,,,,] = growth$sd_LAA_fish[,,y,,,,]
  dest$mean_LAA_srv[,,y,,,,] = growth$mean_LAA_srv[,,y,,,,]
  dest$sd_LAA_srv[,,y,,,,] = growth$sd_LAA_srv[,,y,,,,]
  dest$mean_LAA_spawn[,,y,,,] = growth$mean_LAA_spawn[,,y,,,]
  dest$sd_LAA_spawn[,,y,,,] = growth$sd_LAA_spawn[,,y,,,]
  dest$Linf[,,y,] = growth$Linf[,,y,]
  dest$L_beg[,,y,,] = growth$L_beg[,,y,,]
  dest$growth_pars_y[,,y,,] = growth$growth_pars_y[,,y,,]
  if(derive_waa == 1) {
    dest$WAA[,,y,,,] = growth$WAA[,,y,,,]
    dest$WAA_fish[,,y,,,,] = growth$WAA_fish[,,y,,,,]
    dest$WAA_srv[,,y,,,,] = growth$WAA_srv[,,y,,,,]
  }
  return(dest)

} # end function

#' Selectivity-weighted weight at age for one year
#'
#' A length-selective gear does not catch fish evenly within an age, so the mean weight of
#' its catch is the weight averaged over the fleet's key weighted by selectivity, rather than
#' the population mean weight. Applied to fishery and survey fleets with
#' \code{waa_selected = 1}. A fishery fleet that also retains by length keeps the larger fish
#' it takes, so its landings are weighted by selectivity times retention, and its discards by
#' selectivity times one minus retention.
#'
#' @param WAA_fleet Weight at age of the fleet type
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fleets]}.
#' @param SizeAgeTrans_fleet Age-length key of each fleet
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x n_fleets]}.
#' @param sel_l Selectivity at length \code{[n_regions x n_yrs x n_lens x n_sexes x n_fleets]}.
#' @param wt_len_pars Weight-length parameters \code{[n_pop x n_regions x n_sexes x 2]}.
#' @param len_mid Length bin midpoints, where the weight-length relationship is evaluated.
#' @param waa_selected Whether each fleet uses selectivity-weighted weight at age (\code{0}
#'   or \code{1}), of length \code{n_fleets}.
#' @param y Year index.
#' @param n_pop,n_regions,n_seas,n_sexes Model dimensions.
#' @param ret_sel_l Retention at length, with the same dimensions as \code{sel_l}
#'   (default = \code{NULL}, retention does not depend on length, so landed and discarded
#'   fish of an age weigh the same).
#' @param discarded Whether to return the weight of the discarded fish (\code{TRUE}) or the
#'   landed fish (\code{FALSE}, default). Only used when \code{ret_sel_l} is given.
#' @param same_yr First year with the same selectivity and size at age
#'   \code{[n_regions x n_yrs x n_fleets]}, from \code{\link{get_age_sel_same_yr}}
#'   (default = \code{NULL}, every year is computed). A year with an earlier match copies it,
#'   so the years need to be filled in order.
#'
#' @return \code{WAA_fleet} with year \code{y} updated for fleets with
#'   \code{waa_selected = 1}.
#'
#' @keywords internal
#' @import RTMB
growth_selected_waa_year = function(WAA_fleet, SizeAgeTrans_fleet, sel_l, wt_len_pars, len_mid,
                                    waa_selected, y, n_pop, n_regions, n_seas, n_sexes,
                                    ret_sel_l = NULL, discarded = FALSE, same_yr = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  for(f in which(waa_selected == 1)) {
    for(p in 1:n_pop) {
      for(r in 1:n_regions) {

        # copy the first year with the same selectivity and size at age
        if(!is.null(same_yr) && same_yr[r,y,f] < y) {
          WAA_fleet[p,r,y,,,,f] = WAA_fleet[p,r,same_yr[r,y,f],,,,f]
          next
        }

        for(seas in 1:n_seas) {
          for(s in 1:n_sexes) {

            # proportion of the fish at each length that are weighed
            weighed_l = sel_l[r,y,,s,f] # every fish taken
            if(!is.null(ret_sel_l)) {
              if(discarded) weighed_l = weighed_l * (1 - ret_sel_l[r,y,,s,f]) # the ones thrown back
              else weighed_l = weighed_l * ret_sel_l[r,y,,s,f] # the ones kept
            }

            w_mid = wt_len_pars[p,r,s,1] * len_mid^wt_len_pars[p,r,s,2]
            WAA_fleet[p,r,y,seas,,s,f] = get_selected_waa(SizeAgeTrans_fleet[p,r,y,seas,,,s,f], weighed_l, w_mid)

          } # end s loop
        } # end seas loop
      } # end r loop
    } # end p loop
  } # end f loop

  return(WAA_fleet)

} # end function
