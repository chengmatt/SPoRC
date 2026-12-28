# Stage 1 of 3: model setup
#
#' Set up a projection inside the estimation model
#'
#' Projects the population forward inside the model, so that \code{sdreport} gives standard
#' errors for projected spawning biomass, catch, fishing mortality, numbers at age and stock
#' status. The projection is the same as \code{\link{Do_Population_Projection}}, but uses
#' the model's own estimates (terminal year numbers at age and F, demographics averaged over
#' the terminal years, and mean recruitment). Note that projection year 1 is the terminal
#' year run again, so year 2 is the first year after the assessment and the year catch
#' advice is read from.
#'
#' \code{\link{fit_model}} fits the model with the projection turned off, and then rebuilds
#' it at the estimates with the projection turned on.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map} from the
#'   previous setup functions.
#' @param n_proj_yrs Number of projection years, counting the terminal year, which is run
#'   again as projection year 1 (default = \code{0}, no projection).
#' @param f_opt How fishing mortality is set in the projection years
#'   (default = \code{"terminal"}). Options:
#'   \itemize{
#'     \item \code{"terminal"} (\code{1}): Terminal year F in every year
#'     \item \code{"input"} (\code{2}): F given in \code{f_input}
#'     \item \code{"hcr"} (\code{3}): Reference points given in \code{f_ref_pt} and
#'       \code{b_ref_pt}, treated as known values
#'     \item \code{"refpt"} (\code{4}): Reference points solved inside the model, so their
#'       uncertainty is included in the projection's standard errors
#'   }
#'   Under \code{"hcr"} and \code{"refpt"}, every year is fished at the F reference point
#'   unless \code{hcr_function} is given. F is split among seasons and fleets as in the
#'   terminal year, or in the last year a region was fished.
#' @param f_input F in each region and projection year \code{[n_regions x n_proj_yrs]}, used
#'   under \code{f_opt = "input"} (default = \code{NULL}). The first column is not used.
#' @param catch_input Retained catch in each region and projection year
#'   \code{[n_regions x n_proj_yrs]}, or \code{[n_regions x n_proj_yrs x n_seas]} for catch
#'   by season, in the units of \code{proj_Catch} (default = \code{NULL}, no catch given).
#'   The model solves for the F that takes this catch. Each year must be given in every
#'   region, or left \code{NA} in every region to be fished under \code{f_opt} (and
#'   \code{F_constraint} only applies in those years). The first column is not used.
#' @param f_ref_pt F reference point under \code{f_opt = "hcr"}, one value per region or
#'   \code{[n_regions x n_proj_yrs]} (default = \code{NULL}). When given by year, column
#'   \code{y} sets F in year \code{y + 1}, as in \code{\link{Do_Population_Projection}}.
#'   Treated as a known value, so its uncertainty is not included (use
#'   \code{f_opt = "refpt"} to include it).
#' @param b_ref_pt Biomass reference point under \code{f_opt = "hcr"}, used by
#'   \code{hcr_function} and for stock status, one value per population and region or
#'   \code{[n_pop x n_regions x n_proj_yrs]} (default = \code{NULL}). Treated as a known
#'   value, as is \code{f_ref_pt}.
#' @param hcr_function Harvest control rule, a function of \code{x} (spawning biomass),
#'   \code{frp} (F reference point) and \code{brp} (biomass reference point) that returns F,
#'   used under \code{f_opt = "hcr"} or \code{"refpt"} (default = \code{NULL}, every year
#'   fished at the F reference point). \code{\link{hcr_threshold}} is the threshold rule
#'   (target F above \code{brp}, no fishing below \code{0.05 * brp}, and linear in between),
#'   and \code{function(x, frp, brp) hcr_threshold(x, frp, brp, alpha = 0.1)} changes the
#'   cutoff. In a user-supplied rule, compare \code{ad_value(x)} (not \code{x}) with
#'   \code{>} or \code{<}, and use \code{x} in the arithmetic, as \code{hcr_threshold} does.
#' @param hcr_scope Which spawning biomass the harvest control rule uses in each region
#'   (default = \code{"region"}). Options:
#'   \itemize{
#'     \item \code{"region"} (\code{1}): The region's own, against its own biomass reference
#'       point
#'     \item \code{"global"} (\code{2}): The total across regions, against the reference
#'       points summed across regions, so all regions share one stock status
#'   }
#' @param F_constraint Constraint on the catch from the rule's or input F, or a list of
#'   constraints applied in order (default = \code{NULL}, none). \code{\link{catch_cap}}
#'   lowers F where the catch would exceed a cap, and \code{\link{catch_stability}} keeps
#'   the catch within a band of the previous year's. Put the cap last if it should never be
#'   exceeded.
#' @param refpt_type Reference point type under \code{f_opt = "refpt"}, as in
#'   \code{\link{Get_Reference_Points}} (default = \code{"single_region"}). Options:
#'   \itemize{
#'     \item \code{"single_region"} (\code{1}): Single-region model, used with
#'       \code{refpt_what = "SPR"} or \code{"MSY"}
#'     \item \code{"multi_region"} (\code{2}): Spatial model, used with the other
#'       \code{refpt_what} options
#'   }
#' @param refpt_what Reference point solved under \code{f_opt = "refpt"}, as in
#'   \code{\link{Get_Reference_Points}} (default = \code{"SPR"}). Options:
#'   \itemize{
#'     \item \code{"SPR"} (\code{1}): Single-region \eqn{F_{SPR_x}}
#'     \item \code{"MSY"} (\code{2}): Single-region \eqn{F_{MSY}}
#'     \item \code{"independent_SPR"} (\code{3}): \eqn{F_{SPR_x}} for each region on its own
#'     \item \code{"independent_MSY"} (\code{4}): \eqn{F_{MSY}} for each region on its own
#'     \item \code{"global_SPR"} (\code{5}): One \eqn{F_{SPR_x}} shared across regions
#'     \item \code{"global_MSY"} (\code{6}): One \eqn{F_{MSY}} shared across regions, with
#'       density dependence over all regions (single population models only)
#'     \item \code{"local_MSY"} (\code{7}): Region-specific \eqn{F_{MSY}} values that
#'       jointly maximize total yield, with density dependence within each region
#'   }
#'   The MSY options need a model fit with a stock-recruitment relationship. The independent
#'   options assume no movement, so fish that do move settle away from those reference points.
#' @param SPR_x Target spawning potential ratio for the SPR reference points, for example
#'   \code{0.4} for F40 and B40 (default = \code{NULL}). Required for the SPR options of
#'   \code{refpt_what}.
#' @param sex_ratio_f Female proportion of recruits used in the per-recruit calculations
#'   for the reference points \code{[n_pop x n_regions]} (default = \code{NULL}). When
#'   \code{NULL}, it is taken from the model, as the recruitment sex ratio averaged over the
#'   last \code{n_avg_yrs} years in a two-sex model, or 0.5 in a single-sex model.
#' @param is_discard_fleet Indicator for whether each fishery fleet's catch is discarded
#'   rather than landed, length \code{n_fish_fleets} (default = \code{NULL}, all \code{0}).
#'   Discard fleets are not counted as yield by the MSY options.
#' @param local_bh_msy_newton_steps Number of Newton steps used to solve equilibrium
#'   recruitment at each trial F under \code{refpt_what = "local_MSY"}, and under the other
#'   MSY options with several populations (default = \code{6}).
#' @param refpt_newton_steps Number of Newton steps used to refine the reference points
#'   inside the model, which gives them their standard errors (default = \code{2}). \code{0}
#'   leaves the reference points as fixed values with no standard error.
#' @param refpt_log_f_start Starting value of the numerical solve for a reference point, on
#'   the log scale (default = \code{log(0.1)}).
#' @param n_avg_yrs Number of terminal years that weight at age, maturity, natural
#'   mortality, sex ratio and stray rates are averaged over, for both the projection and
#'   the reference points (default = \code{1}). The first projection year is the terminal
#'   year, so it always uses that year's own values.
#' @param sel_opt Selectivity in the projection years (default = \code{"average"}). Options:
#'   \itemize{
#'     \item \code{"average"} (\code{1}): Average over the last \code{n_avg_yrs} years
#'     \item \code{"propagate"} (\code{2}): Projected by the model, which requires
#'       \code{n_proj_yrs_devs} in \code{\link{Setup_Mod_Dim}} and time-varying selectivity
#'   }
#'   Selectivity by length becomes selectivity at age through the size-age transition matrix
#'   the model has for the projected year, or the last fitted year's when the matrix is
#'   supplied.
#' @param move_opt Movement in the projection years, with the same options as
#'   \code{sel_opt} (default = \code{"average"}).
#' @param growth_opt Weight at age in the projection years (default = \code{"average"}).
#'   Options:
#'   \itemize{
#'     \item \code{"average"} (\code{1}): Average over the last \code{n_avg_yrs} years
#'     \item \code{"propagate"} (\code{2}): Projected by the model, which requires weight at
#'       age from a growth model (\code{waa_model = "wt_len"} in
#'       \code{\link{Setup_Mod_Biologicals}}), time-varying growth, and
#'       \code{n_proj_yrs_devs} in \code{\link{Setup_Mod_Dim}}. With
#'       \code{growth_tv_type = "cohort"}, each projected year's lengths follow from the
#'       year before
#'   }
#' @param rec_opt Recruitment in the projection years, relative to mean recruitment over
#'   \code{calc_rec_yrs} (default = \code{"propagate"}). Options:
#'   \itemize{
#'     \item \code{"propagate"} (\code{1}): Mean recruitment multiplied by the deviations
#'       estimated for the projection years, which requires \code{n_proj_yrs_devs} in
#'       \code{\link{Setup_Mod_Dim}}. Independent deviations project mean recruitment, an
#'       AR(1) goes from the terminal year's recruitment back to the mean, and a random walk
#'       stays at the terminal year's recruitment. The standard errors include the
#'       recruitment process error
#'     \item \code{"mean"} (\code{2}): Mean recruitment, whose uncertainty is only that of
#'       the mean
#'     \item \code{"terminal"} (\code{3}): The terminal year's recruitment in every
#'       projection year
#'   }
#'   Note that under \code{"propagate"}, projected recruitment averaged over posterior draws
#'   is above mean recruitment, since each draw also varies around it on the log scale.
#'   When \code{recruitment_opt} is a stock-recruitment curve, these are relative to the curve
#'   instead of mean recruitment (\code{"terminal"} then keeps the terminal year's deviation).
#' @param recruitment_opt Recruitment that \code{rec_opt} is relative to, named as in
#'   \code{\link{Do_Population_Projection}} (default = \code{NULL}, the model's
#'   stock-recruitment curve with the MSY reference points and mean recruitment otherwise,
#'   which is what each reference point assumes). Options:
#'   \itemize{
#'     \item \code{"mean_rec"} (\code{0}): Mean recruitment over \code{calc_rec_yrs}
#'     \item \code{"bh_rec"} (\code{1}): The model's Beverton-Holt curve at the projected
#'       spawning biomass
#'     \item \code{"ricker_rec"} (\code{2}): The model's Ricker curve at the projected
#'       spawning biomass
#'   }
#'   A curve can only be used if the model was fit with it (\code{rec_model} in
#'   \code{\link{Setup_Mod_Rec}}).
#' @param naa_opt Numbers at age state in the projection years, for a state-space model
#'   (default = \code{"propagate"}). Options:
#'   \itemize{
#'     \item \code{"propagate"} (\code{1}): State innovations estimated for the projection
#'       years, which requires \code{n_proj_yrs_devs} in \code{\link{Setup_Mod_Dim}}. These
#'       sit at their forecast, but include the state process error in the standard errors
#'     \item \code{"terminal"} (\code{2}): The terminal year state, projected with no
#'       further innovations
#'   }
#'   Ignored when the state is turned off.
#' @param calc_rec_st_yr First year index of the window that mean recruitment is averaged
#'   over, \code{calc_rec_st_yr:(n_years - rec_age)}, as in
#'   \code{\link{Get_Reference_Points}} (default = \code{1}).
#' @param rec_age Number of recent years left out of the mean recruitment window
#'   (default = \code{1}).
#' @param calc_rec_yrs Year indices (not calendar years) to average recruitment over, used
#'   in place of the window (default = \code{NULL}, the window).
#'
#' @return Updated \code{input_list} with the projection settings stored in \code{$data} as
#'   \code{proj_*} fields.
#' @export Setup_Mod_Projection
#' @family Reference Points and Projections
#' @examples
#' \dontrun{
#' # six years under the threshold rule on post hoc F40 and B40, capped at 25 kt
#' input_list <- Setup_Mod_Projection(input_list, n_proj_yrs = 6, f_opt = "hcr",
#'                                    f_ref_pt = refpts$f_ref_pt, b_ref_pt = refpts$b_ref_pt,
#'                                    hcr_function = hcr_threshold, F_constraint = catch_cap(25))
#' # 20 kt taken in each of the next two years, then the same rule
#' catch <- array(NA, dim = c(1, 6))
#' catch[1, 2:3] <- 20
#' input_list <- Setup_Mod_Projection(input_list, n_proj_yrs = 6, f_opt = "hcr",
#'                                    f_ref_pt = refpts$f_ref_pt, b_ref_pt = refpts$b_ref_pt,
#'                                    hcr_function = hcr_threshold, catch_input = catch)
#' fit <- fit_model(input_list$data, input_list$par, input_list$map, do_sdrep = TRUE)
#' fit$sd_rep # log_proj_SSB, log_proj_Catch, log_proj_F, log_proj_Total_Biom
#' }
Setup_Mod_Projection <- function(input_list,
                                 n_proj_yrs = 0,
                                 f_opt = "terminal",
                                 f_input = NULL,
                                 catch_input = NULL,
                                 f_ref_pt = NULL,
                                 b_ref_pt = NULL,
                                 hcr_function = NULL,
                                 hcr_scope = "region",
                                 F_constraint = NULL,
                                 refpt_type = "single_region",
                                 refpt_what = "SPR",
                                 SPR_x = NULL,
                                 sex_ratio_f = NULL,
                                 is_discard_fleet = NULL,
                                 local_bh_msy_newton_steps = 6,
                                 refpt_newton_steps = 2,
                                 refpt_log_f_start = log(0.1),
                                 n_avg_yrs = 1,
                                 sel_opt = "average",
                                 move_opt = "average",
                                 growth_opt = "average",
                                 rec_opt = "propagate",
                                 recruitment_opt = NULL,
                                 naa_opt = "propagate",
                                 calc_rec_st_yr = 1,
                                 rec_age = 1,
                                 calc_rec_yrs = NULL) {

  messages_list <<- character(0)
  data <- input_list$data
  n_regions <- data$n_regions
  n_pop <- data$n_pop
  n_yrs <- length(data$years)

  # Options -----------------------------------------------------------------

  f_code <- convert_to_numeric(f_opt, list(terminal = 1, input = 2, hcr = 3, refpt = 4))
  scope_code <- convert_to_numeric(hcr_scope, list(region = 1, global = 2))
  refpt_type_code <- convert_to_numeric(refpt_type, list(single_region = 1, multi_region = 2))
  refpt_what_code <- convert_to_numeric(refpt_what, list(SPR = 1, MSY = 2, independent_SPR = 3, independent_MSY = 4, global_SPR = 5, global_MSY = 6, local_MSY = 7))
  sel_code <- convert_to_numeric(sel_opt, list(average = 1, propagate = 2))
  move_code <- convert_to_numeric(move_opt, list(average = 1, propagate = 2))
  growth_code <- convert_to_numeric(growth_opt, list(average = 1, propagate = 2))
  rec_code <- convert_to_numeric(rec_opt, list(propagate = 1, mean = 2, terminal = 3))
  naa_code <- convert_to_numeric(naa_opt, list(propagate = 1, terminal = 2))

  # an option given as a number has to be one of its codes
  codes <- c(f_opt = f_code, hcr_scope = scope_code, refpt_type = refpt_type_code, refpt_what = refpt_what_code, sel_opt = sel_code,
             move_opt = move_code, growth_opt = growth_code, rec_opt = rec_code, naa_opt = naa_code)
  n_codes <- c(4, 2, 2, 7, 2, 2, 2, 3, 2)
  bad <- which(!codes %in% 1:7 | codes > n_codes)
  if(length(bad) > 0) stop(names(codes)[bad[1]], " = ", codes[bad[1]], " is not one of its options, which are 1 to ", n_codes[bad[1]], " in the order of the help page")

  # recruitment as the reference points assume it, the curve under MSY and mean recruitment otherwise
  rec_model <- if(is.null(data$rec_model)) 0 else data$rec_model
  is_msy <- f_code == 4 && refpt_what_code %in% c(2, 4, 6, 7)
  if(is.null(recruitment_opt)) recruitment_opt <- if(is_msy) rec_model else 0
  recruitment_code <- convert_to_numeric(recruitment_opt, list(mean_rec = 0, bh_rec = 1, ricker_rec = 2))

  # Input Validation --------------------------------------------------------

  if(!is.numeric(n_proj_yrs) || length(n_proj_yrs) != 1 || n_proj_yrs < 0 || n_proj_yrs != round(n_proj_yrs)) stop("n_proj_yrs must be a single non-negative integer")

  if(n_proj_yrs > 0) {

    # growth can only be propagated where a growth model builds it over the projection years
    if(growth_code == 2) {
      if(is.null(data$derive_waa) || data$derive_waa != 1) stop("growth_opt = 'propagate' needs weight at age derived by a growth model (waa_model = 'wt_len' in Setup_Mod_Biologicals); weight at age read from data has nothing to propagate.")
    }

    # a process propagated from the fit needs its projected deviations in the fit
    n_proj_devs <- if(is.null(data$n_proj_yrs_devs)) 0 else data$n_proj_yrs_devs
    propagated <- c(if(rec_code == 1) "rec_opt", if(sel_code == 2) "sel_opt", if(move_code == 2) "move_opt", if(growth_code == 2) "growth_opt")
    if(length(propagated) > 0 && n_proj_devs < n_proj_yrs - 1) stop("A projection of ", n_proj_yrs, " years propagates ", paste(propagated, collapse = ", "), " from the fit, which needs deviations for ", n_proj_yrs - 1, " years past the fit, but Setup_Mod_Dim was given n_proj_yrs_devs = ", n_proj_devs, ". Set n_proj_yrs_devs to at least ", n_proj_yrs - 1, ", or project those at the mean, the terminal year or an average instead.")
    has_state <- !is.null(input_list$par$ln_NAA) && !is.null(data$n_est_naa_re) && data$n_est_naa_re > 0
    if(naa_code == 1 && has_state && max(data$naa_re_yrs) >= n_yrs && n_proj_devs < n_proj_yrs - 1) stop("naa_opt = 'propagate' needs the numbers at age state over ", n_proj_yrs - 1, " years past the fit, but it has ", n_proj_devs, ". Set n_proj_yrs_devs in Setup_Mod_Dim to at least ", n_proj_yrs - 1, ", or naa_opt = 'terminal'.")
    if(n_avg_yrs < 1 || n_avg_yrs > n_yrs || n_avg_yrs != round(n_avg_yrs)) stop("n_avg_yrs must be a whole number between 1 and the number of model years")

    # weights and maturity given as data, where biomass reads them
    at_age <- list(WAA = data$WAA[,,,data$spawn_seas,,,drop = FALSE], MatAA = data$MatAA[,,,data$spawn_seas,,1,drop = FALSE])
    for(i in seq_along(at_age)) {
      name <- names(at_age)[i]
      missing_yrs <- intersect((n_yrs - n_avg_yrs + 1):n_yrs, slice.index(at_age[[i]], 3)[is.na(at_age[[i]])])
      if(length(missing_yrs) > 0 && !isTRUE(data$derive_waa == 1)) stop(name, " has missing values in ", paste(data$years[missing_yrs], collapse = ", "), ", which the projection reads. Fill them in, for example with the last year that has values.")
    } # end i loop

    # an input the option does not read
    not_read <- c(f_input = !is.null(f_input) && f_code != 2, f_ref_pt = !is.null(f_ref_pt) && f_code %in% 1:2,
                  b_ref_pt = !is.null(b_ref_pt) && f_code %in% 1:2, hcr_function = !is.null(hcr_function) && f_code %in% 1:2)
    if(any(not_read)) stop(names(not_read)[not_read][1], " is not read under f_opt = '", c("terminal", "input", "hcr", "refpt")[f_code], "'. Leave it NULL, or use the f_opt that reads it.")

    # F by year
    if(f_code == 2) {
      if(is.null(f_input)) stop("f_opt = 'input' needs f_input, an array [n_regions, n_proj_yrs]")
      if(!identical(as.integer(dim(f_input)), as.integer(c(n_regions, n_proj_yrs)))) stop("f_input should be dimensioned [", n_regions, ", ", n_proj_yrs, "], but is [", paste(dim(f_input), collapse = ", "), "]")
      if(any(!is.finite(f_input)) || any(f_input < 0)) stop("f_input holds negative or non-finite values")
    }

    # catch by year, solved for the F that takes it; a year left NA in every region is fished under f_opt
    if(!is.null(catch_input)) {
      if(is.null(dim(catch_input)) || !length(dim(catch_input)) %in% c(2, 3)) stop("catch_input should be an array [n_regions, n_proj_yrs], or [n_regions, n_proj_yrs, n_seas] for catch by season")
      want <- if(length(dim(catch_input)) == 3) c(n_regions, n_proj_yrs, data$n_seas) else c(n_regions, n_proj_yrs)
      if(!identical(as.integer(dim(catch_input)), as.integer(want))) stop("catch_input should be dimensioned [", paste(want, collapse = ", "), "], but is [", paste(dim(catch_input), collapse = ", "), "]")
      if(any(is.nan(catch_input)) || any(!is.na(catch_input) & (catch_input < 0 | is.infinite(catch_input)))) stop("catch_input holds negative or non-finite catch. Use NA to leave a year to f_opt, and 0 for no fishing.")
      n_set <- apply(!is.na(catch_input), 2, sum)[-1] # year 1 replays the terminal year and is not read
      n_cell <- length(catch_input) / n_proj_yrs
      part <- which(n_set > 0 & n_set < n_cell) + 1
      if(length(part) > 0) stop("catch_input is only partly given in projection year(s) ", paste(part, collapse = ", "), ". Give a year's catch in every region", if(length(want) == 3) " and season" else "", ", or leave the whole year NA to fish it under f_opt.")
      if(all(n_set == 0)) stop("catch_input gives no catch from projection year 2 on, the first year after the assessment.")
    }

    # the rule and what it reads
    if(f_code == 3) {
      if(is.null(f_ref_pt) || is.null(b_ref_pt)) stop("f_opt = 'hcr' needs f_ref_pt [n_regions] and b_ref_pt [n_pop, n_regions], or either by projection year as well")
      if(!length(f_ref_pt) %in% c(n_regions, n_regions * n_proj_yrs)) stop("f_ref_pt should have ", n_regions, " values, one per region, or ", n_regions * n_proj_yrs, " by region and projection year, not ", length(f_ref_pt))
      if(!length(b_ref_pt) %in% c(n_pop * n_regions, n_pop * n_regions * n_proj_yrs)) stop("b_ref_pt should have ", n_pop * n_regions, " values, by population and region, or ", n_pop * n_regions * n_proj_yrs, " by projection year as well, not ", length(b_ref_pt))
      if(any(!is.finite(f_ref_pt)) || any(f_ref_pt < 0) || any(!is.finite(b_ref_pt)) || any(b_ref_pt <= 0)) stop("f_ref_pt should be finite and non-negative, b_ref_pt finite and positive")
      if(!is.null(hcr_function)) {
        if(!is.function(hcr_function)) stop("hcr_function should be a function of x, frp and brp")
        if(!all(c("x", "frp", "brp") %in% names(formals(hcr_function)))) stop("hcr_function must take arguments x, frp and brp")
      }
    }

    # the rule on reference points solved inside the model
    if(f_code == 4) {
      if(!is.null(f_ref_pt) || !is.null(b_ref_pt)) stop("f_opt = 'refpt' solves the reference points inside the model, so f_ref_pt and b_ref_pt are not read. Leave them NULL, or give them under f_opt = 'hcr'.")
      if(refpt_type_code == 1 && n_regions > 1) stop("refpt_type = 'single_region' with ", n_regions, " regions. Use 'multi_region' with one of independent_SPR, independent_MSY, global_SPR, global_MSY or local_MSY.")
      if(refpt_type_code == 1 && !refpt_what_code %in% c(1, 2)) stop("refpt_type = 'single_region' takes refpt_what 'SPR' or 'MSY'")
      if(refpt_type_code == 2 && !refpt_what_code %in% 3:7) stop("refpt_type = 'multi_region' takes refpt_what 'independent_SPR', 'independent_MSY', 'global_SPR', 'global_MSY' or 'local_MSY'")
      if(refpt_what_code %in% c(1, 3, 5) && (is.null(SPR_x) || SPR_x <= 0 || SPR_x >= 1)) stop("The SPR reference points need SPR_x in (0, 1)")
      check_msy_rec_model(refpt_what, if(is.null(data$rec_model)) 1 else data$rec_model, if(is.null(data$sr_penalty)) 0 else data$sr_penalty)
      if(refpt_what_code == 6 && n_pop > 1 && !isTRUE(data$rec_dd == 1)) stop("global_MSY needs one population, or several on one curve (rec_dd = 'global'). Use independent_SPR, independent_MSY, global_SPR or local_MSY.")
      if(!is.null(sex_ratio_f) && length(sex_ratio_f) != n_pop * n_regions) stop("sex_ratio_f should be [n_pop, n_regions]")
      if(!is.null(sex_ratio_f) && !all(sex_ratio_f >= 0 & sex_ratio_f <= 1)) stop("sex_ratio_f is the female share of recruits, between 0 and 1")
      if(!is.null(is_discard_fleet) && length(is_discard_fleet) != data$n_fish_fleets) stop("is_discard_fleet should have one value per fishery fleet")
      if(refpt_newton_steps < 0 || local_bh_msy_newton_steps < 1) stop("refpt_newton_steps must be 0 or more and local_bh_msy_newton_steps 1 or more")
      if(!is.null(hcr_function)) {
        if(!is.function(hcr_function)) stop("hcr_function should be a function of x, frp and brp")
        if(!all(c("x", "frp", "brp") %in% names(formals(hcr_function)))) stop("hcr_function must take arguments x, frp and brp")
      }
    }

    # constraints on F
    if(!is.null(F_constraint)) {
      if(is.function(F_constraint)) F_constraint <- list(F_constraint)
      if(!is.list(F_constraint) || length(F_constraint) == 0) stop("F_constraint should be a function (F, state), or a list of them applied in order. See catch_cap() and catch_stability().")
      for(i in seq_along(F_constraint)) {
        if(!is.function(F_constraint[[i]])) stop("F_constraint[[", i, "]] is not a function. Each constraint is a function (F, state); see catch_cap() and catch_stability().")
      } # end i loop
    }

    # a projection along a curve needs the model to have been fit with it
    if(recruitment_code != 0 && recruitment_code != rec_model) {
      rec_name <- c("mean_rec", "bh_rec", "ricker_rec")
      stop("recruitment_opt = '", rec_name[recruitment_code + 1], "' needs a model fit with that curve, but it was fit with rec_model = '", rec_name[rec_model + 1], "'")
    }

    # mean recruitment years, as Get_Reference_Points reads them
    if(is.null(calc_rec_yrs)) calc_rec_yrs <- calc_rec_st_yr:(n_yrs - rec_age)
    if(length(calc_rec_yrs) == 0 || any(!calc_rec_yrs %in% 1:n_yrs)) stop("Recruitment years (calc_rec_yrs, or calc_rec_st_yr:(n_years - rec_age)) must be model years between 1 and ", n_yrs, ", not calendar years.")

  } # end checks that apply when the projection is on

  # Defaults for Unsupplied Inputs ------------------------------------------

  if(is.null(f_input)) f_input <- array(0, dim = c(n_regions, max(n_proj_yrs, 1)))
  if(is.null(f_ref_pt)) f_ref_pt <- array(0, dim = c(n_regions, max(n_proj_yrs, 1)))
  if(is.null(b_ref_pt)) b_ref_pt <- array(1, dim = c(n_pop, n_regions, max(n_proj_yrs, 1)))
  if(is.null(calc_rec_yrs)) calc_rec_yrs <- 1:n_yrs
  if(is.null(is_discard_fleet)) is_discard_fleet <- array(0, dim = data$n_fish_fleets)
  if(is.null(SPR_x)) SPR_x <- 0

  # year 1 replays the terminal year, so its catch is never read
  if(n_proj_yrs == 0) catch_input <- NULL
  if(!is.null(catch_input)) {
    catch_input <- array(as.numeric(catch_input), dim = dim(catch_input))
    if(length(dim(catch_input)) == 3) catch_input[,1,] <- NA else catch_input[,1] <- NA
  }

  # one value per region is repeated over the projection years
  f_ref_pt <- array(f_ref_pt, dim = c(n_regions, max(n_proj_yrs, 1)))
  b_ref_pt <- array(b_ref_pt, dim = c(n_pop, n_regions, max(n_proj_yrs, 1)))

  # Populate Data List ------------------------------------------------------

  input_list$data$proj_n_yrs <- n_proj_yrs
  input_list$data$proj_f_opt <- f_code
  input_list$data$proj_f_input <- f_input
  input_list$data["proj_catch_input"] <- list(catch_input) # NULL has to be stored, not dropped
  input_list$data$proj_f_ref_pt <- f_ref_pt
  input_list$data$proj_b_ref_pt <- b_ref_pt
  input_list$data["proj_hcr_function"] <- list(hcr_function) # NULL has to be stored, not dropped
  input_list$data$proj_hcr_scope <- scope_code
  input_list$data["proj_F_constraint"] <- list(F_constraint) # NULL has to be stored, not dropped
  input_list$data$proj_refpt_type <- refpt_type_code
  input_list$data$proj_refpt_what <- refpt_what_code
  input_list$data$proj_spr_x <- SPR_x
  input_list$data["proj_sex_ratio_f"] <- list(if(is.null(sex_ratio_f)) NULL else array(sex_ratio_f, dim = c(n_pop, n_regions))) # NULL reads the model's own
  input_list$data$proj_is_discard_fleet <- is_discard_fleet
  input_list$data$proj_local_bh_msy_newton_steps <- local_bh_msy_newton_steps
  input_list$data$proj_refpt_newton_steps <- refpt_newton_steps
  input_list$data$proj_refpt_log_f_start <- refpt_log_f_start
  input_list$data$proj_n_avg_yrs <- n_avg_yrs
  input_list$data$proj_sel_opt <- sel_code
  input_list$data$proj_move_opt <- move_code
  input_list$data$proj_growth_opt <- growth_code
  input_list$data$proj_rec_opt <- rec_code
  input_list$data$proj_recruitment_opt <- recruitment_code
  input_list$data$proj_naa_opt <- naa_code
  input_list$data$proj_calc_rec_yrs <- calc_rec_yrs

  # Print Messages ----------------------------------------------------------

  if(n_proj_yrs == 0) {
    collect_message("Projection inside the model is off")
  } else {
    collect_message("Projection inside the model: ", n_proj_yrs, " years, fishing mortality from ", f_opt)
    if(f_code %in% c(3, 4)) {
      if(is.null(hcr_function)) {
        collect_message("Rule: none, every year fished at the F reference point")
      } else {
        collect_message("Rule: ", if(identical(hcr_function, hcr_threshold)) "the threshold rule, hcr_threshold" else "given", ", reading ", hcr_scope, " spawning biomass")
      }
    }
    if(f_code == 4) collect_message("Reference point ", refpt_what, " (", refpt_type, ") solved inside the model, refined with ", refpt_newton_steps, " Newton steps; female share of recruits ",
                                    if(is.null(sex_ratio_f)) "from the model" else "given")
    if(!is.null(catch_input)) {
      catch_yrs <- which(apply(!is.na(catch_input), 2, any))
      collect_message("Catch given in projection year(s) ", paste(catch_yrs, collapse = ", "), ", with the F that takes it solved inside the model",
                      if(length(catch_yrs) < n_proj_yrs - 1) paste0("; the other years fished under ", f_opt) else "")
    }
    if(!is.null(F_constraint)) collect_message("Constraints on F: ", length(F_constraint), " applied in order")
    collect_message("Demographics averaged over the last ", n_avg_yrs, " year(s); selectivity ", sel_opt, ", movement ", move_opt, ", growth ", growth_opt)
    if(recruitment_code == 0 && rec_code == 3) {
      collect_message("Projected recruitment: the terminal year's")
    } else {
      collect_message("Projected recruitment: ",
                      if(recruitment_code == 0) paste("mean over model years", min(calc_rec_yrs), "to", max(calc_rec_yrs)) else "the model's stock-recruitment curve",
                      c(" times the fit's projected deviations", " alone", " times the terminal year's deviation")[rec_code])
    }
    if(has_state) collect_message("Numbers at age state: ", c("the fit's projected innovations", "the terminal state advanced with none")[naa_code])
  }

  if(input_list$verbose) {
    for(msg in messages_list) {
      message(msg)
    } # end msg loop
  }

  return(input_list)

} # end Setup_Mod_Projection
