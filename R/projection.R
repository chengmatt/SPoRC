# Stage 3 of 3: post fit
#
# Forward projection off a fitted model under a specified catch or fishing mortality, with optional
# stochastic recruitment. Short horizon advice, not the closed loop simulation in sim_closed_loop.R.

#' Do population projections
#'
#' Projects the population forward from the terminal assessment year under a recruitment and
#' a fishing mortality scenario. Each projection year goes through recruitment, movement,
#' mortality and ageing, and fishing mortality for the following year is set from a harvest
#' control rule, an input F, or a catch target.
#'
#' @param n_proj_yrs Number of projection years, where year 1 replays the terminal assessment
#'   year (default = \code{2}).
#' @param n_pop Number of populations, which can exceed \code{n_regions} under natal homing.
#' @param n_regions Number of regions.
#' @param n_ages Number of ages, including the plus group.
#' @param n_sexes Number of sexes.
#' @param sexratio Recruitment sex ratio \code{[n_pop x n_regions x n_proj_yrs x n_sexes]}.
#' @param n_fish_fleets Number of fishery fleets.
#' @param do_recruits_move Whether recruits move (default = \code{0}). Options:
#'   \itemize{
#'     \item \code{0}: Recruits do not move
#'     \item \code{1}: Recruits move
#'   }
#' @param recruitment Historical recruitment \code{[n_pop x n_regions x n_yrs]}, which future
#'   recruitment is drawn from or averaged over under \code{recruitment_opt = "inv_gauss"} or
#'   \code{"mean_rec"}.
#' @param terminal_NAA Numbers at age in the terminal assessment year
#'   \code{[n_pop x n_regions x n_seas x n_ages x n_sexes]}.
#' @param terminal_NAA0 Unfished numbers at age in the terminal assessment year, dimensioned
#'   as \code{terminal_NAA}.
#' @param terminal_F Fishing mortality in the terminal assessment year
#'   \code{[n_regions x n_seas x n_fish_fleets]}. Sets F in projection year 1, and the split of
#'   F across seasons and fleets in later years unless \code{F_split} is given.
#' @param dmr Discard mortality rate \code{[n_regions x n_seas x n_fish_fleets]}
#'   (default = \code{0}, which with \code{ret_sel = 1} means no discarding).
#' @param natmort Natural mortality as an annual rate
#'   \code{[n_pop x n_regions x n_proj_yrs x n_seas x n_ages x n_sexes]}. An array without the
#'   season dimension is also accepted and is expanded across seasons. Scaled by \code{seasdur}
#'   within each season.
#' @param natal_region Natal region of each population \code{[n_pop]}
#'   (default = \code{NULL}). Only used when \code{n_pop > 1}.
#' @param WAA Weight at age \code{[n_pop x n_regions x n_proj_yrs x n_seas x n_ages x n_sexes]},
#'   used for spawning biomass.
#' @param WAA_fish Fishery weight at age
#'   \code{[n_pop x n_regions x n_proj_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]}, used
#'   for catch biomass.
#' @param MatAA Maturity at age, dimensioned as \code{WAA}.
#' @param fish_sel Fishery selectivity at age
#'   \code{[n_pop x n_regions x n_proj_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]}.
#' @param ret_sel Retention selectivity at age, dimensioned as \code{fish_sel}
#'   (default = \code{1}, full retention).
#' @param Movement Seasonal movement matrices
#'   \code{[n_pop x n_regions x n_regions x n_proj_yrs x n_seas x n_ages x n_sexes]}.
#' @param sgl_seas_spawning_movement Spawning movement to natal regions before spawning
#'   biomass is computed \code{[n_pop x n_regions x n_regions x n_proj_yrs x n_ages x n_sexes]}
#'   (default = \code{NULL}). Only used when \code{n_pop > 1} and \code{use_spawning_movement}
#'   turns it on.
#' @param use_spawning_movement Whether \code{sgl_seas_spawning_movement} applies: \code{1} or
#'   \code{0}, as stored by \code{\link{Setup_Mod_Rec}} (default = \code{NULL}, on only when
#'   \code{n_seas = 1}).
#' @param stray_rate Stray rate \code{[n_pop x n_proj_yrs]}, used for effective spawning
#'   biomass across populations (default = \code{NULL}). Only used when \code{n_pop > 1}.
#' @param f_ref_pt Fishing mortality reference point, or the input F under
#'   \code{fmort_opt = "Input"} \code{[n_regions x n_proj_yrs]} (default = \code{NULL}). Note
#'   that \code{f_ref_pt[r, y]} sets F in year \code{y + 1}.
#' @param b_ref_pt Biological reference point used in the harvest control rule
#'   \code{[n_pop x n_regions x n_proj_yrs]} (default = \code{NULL}).
#' @param HCR_function Function describing a harvest control rule (default = \code{NULL}). The
#'   function should always have the arguments \code{x} (spawning biomass), \code{frp}
#'   (fishing mortality reference point) and \code{brp} (biological reference point), and
#'   return F. Any additional arguments should have defaults. A rule that also has a
#'   \code{state} argument (or \code{...}) is given that year's population as a list with
#'   \code{y}, \code{r}, \code{NAA}, \code{SSB}, \code{Total_Biom} and \code{Catch}. See
#'   \code{\link{hcr_threshold}} for an example.
#' @param recruitment_opt How future recruitment is generated (default = \code{"inv_gauss"}).
#'   Options:
#'   \itemize{
#'     \item \code{"inv_gauss"}: Simulates recruitment from \code{recruitment} using an
#'       inverse Gaussian distribution
#'     \item \code{"mean_rec"}: Mean of \code{recruitment} for each population and region
#'     \item \code{"zero"}: No future recruitment
#'     \item \code{"bh_rec"}: Beverton-Holt, from \code{srr_opt}
#'     \item \code{"ricker_rec"}: Ricker, from \code{srr_opt}
#'   }
#' @param fmort_opt How fishing mortality is set (default = \code{"HCR"}). Options:
#'   \itemize{
#'     \item \code{"HCR"}: Modifies \code{f_ref_pt} with \code{HCR_function}, using each
#'       region's spawning biomass and \code{b_ref_pt}
#'     \item \code{"HCR_global"}: As \code{"HCR"}, but with spawning biomass and
#'       \code{b_ref_pt} summed across regions
#'     \item \code{"Input"}: Uses \code{f_ref_pt} as given
#'     \item \code{"Catch"}: Solves each year's F so that the retained catch matches
#'       \code{catch_input}
#'   }
#' @param catch_input Catch targets in biomass under \code{fmort_opt = "Catch"}
#'   (default = \code{NULL}), either \code{[n_regions x n_proj_yrs]} for annual targets or
#'   \code{[n_regions x n_proj_yrs x n_seas]} for seasonal targets. Note that:
#'   \itemize{
#'     \item \code{catch_input[r, y]} is the catch taken in year \code{y} (indexed as
#'       \code{proj_Catch}), unlike \code{f_ref_pt}
#'     \item Targets are totals over populations and fleets (and seasons, for annual
#'       targets). F is split across fleets (and seasons, for annual targets) as in
#'       \code{terminal_F} (or \code{F_split}), so fleet-specific targets are not supported,
#'       and a target in a region (or season, for seasonal targets) with no F there is an error
#'     \item A year set to \code{NA} uses \code{catch_fallback_opt}, while a target of
#'       \code{0} sets F to 0. A year must be all targets or all \code{NA} across regions
#'       and seasons
#'     \item Year 1 is only used when \code{catch_terminal_yr = TRUE}
#'   }
#' @param catch_fallback_opt How F is set in years that \code{catch_input} leaves \code{NA}
#'   (default = \code{"HCR"} under \code{fmort_opt = "Catch"}, otherwise \code{fmort_opt},
#'   where it is not used). Options are \code{"HCR"}, \code{"HCR_global"} and \code{"Input"},
#'   as in \code{fmort_opt}.
#' @param catch_terminal_yr Whether projection year 1 (the terminal assessment year) is solved
#'   against its catch target instead of fished at \code{terminal_F} (default = \code{FALSE}).
#'   \code{TRUE} is useful when the terminal year is not yet complete, but it overrides the
#'   estimated F and so changes the numbers entering year 2. With \code{n_seas > 1}, only the
#'   last season's F affects year 2.
#' @param catch_f_max Upper bound on the F searched under \code{fmort_opt = "Catch"} and by
#'   \code{F_constraint} (default = \code{5}). A target that cannot be reached is fished at
#'   this bound, with a warning naming the regions.
#' @param catch_tol Relative catch tolerance for the F solver (default = \code{1e-6}).
#' @param catch_max_iter Maximum number of solver iterations per projection year
#'   (default = \code{100}).
#' @param t_spawn Fraction of the spawning season elapsed before spawning (required).
#' @param srr_opt Named list of inputs for stock-recruitment under
#'   \code{recruitment_opt = "bh_rec"} or \code{"ricker_rec"} (default = \code{NULL}), passed
#'   to \code{\link{Get_Det_Recruitment}}. It should hold:
#'   \itemize{
#'     \item \code{rec_dd}: Recruitment density dependence (\code{0} local, \code{1} global)
#'     \item \code{rec_seas_prop}: Seasonal proportions behind unfished spawning biomass
#'       \code{[n_pop x n_seas]} (optional, the projection's own when not given)
#'     \item \code{rec_lag}: \code{1} uses the prior year's spawning biomass, while \code{0}
#'       uses the same year's once \code{spawn_seas} is reached (so \code{rec_seas_prop}
#'       must be zero before \code{spawn_seas})
#'     \item \code{R0} \code{[n_pop]} and \code{h} \code{[n_pop x n_regions]}: Unfished
#'       recruitment and steepness
#'     \item \code{rec_region_prop} \code{[n_pop x n_regions]}: Recruitment apportionment
#'       among regions
#'     \item \code{SSB} \code{[n_pop x n_regions x n_yrs]}: Spawning biomass from the
#'       assessment, which projected spawning biomass is appended to
#'     \item \code{WAA}, \code{MatAA} and \code{natmort} \code{[n_pop x n_regions x n_seas x
#'       n_ages]}: Biology for unfished spawning biomass per recruit (\code{natmort} can also
#'       be given without the season dimension)
#'     \item \code{Movement} \code{[n_pop x n_regions x n_regions x n_seas x n_ages]}, and
#'       \code{Mrate} dimensioned the same under \code{move_timing} \code{1} or \code{2}
#'     \item \code{move_steps}, when seasons are split into steps (see \code{move_steps}
#'       below)
#'     \item \code{stray_rate} \code{[n_pop]} and \code{sex_ratio_f} \code{[n_pop x n_regions]}
#'     \item \code{stray_rate_yrs} \code{[n_pop x n_yrs]}: Stray rate in the assessment's years,
#'       for recruits spawned before the projection (the first projection year's if left out)
#'     \item \code{init_F} and \code{dmr} \code{[n_regions x n_seas x n_fish_fleets]}
#'     \item \code{fish_sel} and \code{ret_sel} \code{[n_pop x n_regions x n_seas x n_ages x
#'       n_fish_fleets]}
#'     \item \code{sgl_seas_spawning_movement} \code{[n_pop x n_regions x n_regions x n_ages]},
#'       under natal homing
#'   }
#' @param bh_rec_opt Former name of \code{srr_opt} (default = \code{NULL}). Supplying it gives
#'   a warning and it is used as \code{srr_opt}, while supplying both is an error.
#' @param n_seas Number of seasons (default = \code{1}).
#' @param seasdur Season durations as fractions of a year \code{[n_seas]}
#'   (default = equal durations).
#' @param spawn_seas Spawning season (default = \code{1}).
#' @param rec_seas_prop Proportion of annual recruitment entering in each season
#'   \code{[n_pop x n_seas]}, summing to 1 for each population (default = equal across
#'   seasons). Under a stock-recruitment curve, unfished spawning biomass uses
#'   \code{srr_opt$rec_seas_prop} instead when that is given.
#' @param Mrate Instantaneous movement rates, dimensioned as \code{Movement}
#'   (default = \code{NULL}). Only used when \code{move_timing} is \code{1} or \code{2}.
#' @param move_timing When movement happens relative to mortality within a season
#'   (default = \code{0}). Options:
#'   \itemize{
#'     \item \code{0}: Movement, then mortality
#'     \item \code{1}: Mortality, then movement
#'     \item \code{2}: Movement and mortality happen together, with catch from the spatial
#'       Baranov equation
#'   }
#'   Should match the timing the reference points were derived under.
#' @param move_steps Seasons split into steps under \code{move_timing = 2} (default =
#'   \code{NULL}, none), a list with each step's season and share of it (\code{seas},
#'   \code{len}, as in a fit's \code{data$move_step_dat}, from \code{\link{make_move_steps}}) and
#'   its rates (\code{Mrate}, as in a fit's \code{rep$Mrate_step} over the projection years, laid
#'   out like \code{Mrate} with the steps in place of the seasons). Each season then moves
#'   through its steps in order, as in the fit; \code{Mrate} is still needed.
#' @param expm_nsub How the matrix exponential is computed under \code{move_timing = 2}
#'   (default = \code{0}). \code{0} uses \code{Matrix::expm}, while \code{n >= 1} uses
#'   \code{n} implicit backward Euler substeps. See \code{\link{mat_exp}}.
#' @param rec_devs Multiplicative recruitment deviations \code{[n_pop x n_regions x n_proj_yrs]}
#'   applied to the recruitment from \code{recruitment_opt} (default = \code{NULL}, none).
#'   These allow a deterministic option to be made stochastic, and the same deviations to be
#'   shared across management procedures. Year 1 has no recruitment, so its values are not
#'   used.
#' @param naa_devs Multiplicative deviations on numbers at age
#'   \code{[n_pop x n_regions x n_proj_yrs x n_seas x n_ages x n_sexes]}
#'   (default = \code{NULL}, none), applied where a state-space model applies its process
#'   error (and to unfished numbers as well). Year 1 values are not used. For a fit with
#'   \code{n_proj_yrs_devs}, \code{exp(ln_NAA[,, n_yrs + k,,,])} fills year \code{k + 1},
#'   without the lognormal correction that \code{\link{Setup_Mod_Projection}} and
#'   \code{\link{get_key_quants}} add under \code{bias_correct_pe = "all"}.
#' @param F_constraint Constraint on the F from the rule or input (default = \code{NULL}),
#'   given as a function \code{(F, state)} that returns the annual F by region, or a list of
#'   them applied in order. \code{\link{catch_cap}} and \code{\link{catch_stability}} build
#'   the usual ones. Applied from year 2 on, and not in years solved to a catch target.
#'   \code{state} holds:
#'   \itemize{
#'     \item \code{y}: Projection year
#'     \item \code{F_rule}: F from the rule or input
#'     \item \code{last_catch} \code{[n_regions]}: Retained catch in the previous year
#'     \item \code{SSB} \code{[n_pop x n_regions]}: Spawning biomass in the previous year
#'     \item \code{NAA} \code{[n_pop x n_regions x n_ages x n_sexes]}: Numbers at age at the
#'       start of this year
#'     \item \code{catch_at_F(F)}: Retained catch by region this year at an annual F by region
#'     \item \code{F_at_catch(target, F)}: F that takes \code{target} where it is given, and
#'       keeps \code{F} where \code{target} is \code{NA}
#'   }
#'   Catch is in the units of \code{proj_Catch}, summed over populations, seasons and fleets.
#'   A user-written constraint should make its comparisons through \code{\link{ad_value}}.
#' @param F_split Share of each region's F by season and fleet
#'   \code{[n_regions x n_seas x n_fish_fleets]}, summing to 1 in each region
#'   (default = \code{NULL}, the split in \code{terminal_F}). Needed to fish a region that was
#'   not fished in the terminal year.
#' @param cohort_growth Growth followed by cohort (default = \code{NULL}, none), which
#'   replaces \code{WAA} and \code{WAA_fish} (and selectivity by length) year by year, since
#'   the plus group's length depends on the projected numbers at age. Filled in by
#'   \code{\link{Setup_Mod_Projection}} and \code{\link{get_key_quants}}.
#' @param rec_dd Recruitment density dependence, as stored by \code{\link{Setup_Mod_Rec}}
#'   (default = \code{srr_opt$rec_dd}). With \code{n_pop > 1}, \code{1} puts every
#'   population on one stock-recruitment curve, so effective spawning biomass is their total.
#' @param rec_settle_frac Fraction of each season elapsed when its recruits settle
#'   \code{[n_pop x n_seas]} (default = \code{NULL}, the start of the season), as in
#'   \code{\link{Setup_Mod_Rec}}.
#'
#' @return A named list of projected quantities, where year 1 is the terminal assessment year
#'   replayed, so catch advice for the year after the terminal year is read from year 2.
#'   Arrays with \code{n_proj_yrs + 1} years hold the year after the projection in the last
#'   position (left at 0 for \code{proj_ZAA}, \code{proj_ret_FAA} and \code{proj_disc_FAA}).
#'   \describe{
#'     \item{\code{proj_F}}{\code{[n_regions x (n_proj_yrs + 1)]}. Annual F by region, summed
#'       over seasons and fleets. The last year is the F the rule or input gives for the year
#'       after the projection (0 under \code{fmort_opt = "Catch"}).}
#'     \item{\code{proj_F_rule}}{Dimensioned as \code{proj_F}. F from the rule or input
#'       before \code{F_constraint}, and 0 in years solved to a catch target.}
#'     \item{\code{proj_ret_FAA}}{\code{[n_pop x n_regions x (n_proj_yrs + 1) x n_seas x n_ages
#'       x n_sexes x n_fish_fleets]}. Retained fishing mortality at age.}
#'     \item{\code{proj_disc_FAA}}{Dimensioned as \code{proj_ret_FAA}. Discard fishing
#'       mortality at age, from \code{ret_sel} and \code{dmr}.}
#'     \item{\code{proj_Catch}}{\code{[n_pop x n_regions x n_proj_yrs x n_seas x
#'       n_fish_fleets]}. Retained catch in biomass.}
#'     \item{\code{proj_CAA}}{\code{[n_pop x n_regions x n_proj_yrs x n_seas x n_ages x
#'       n_sexes x n_fish_fleets]}. Retained catch at age in numbers.}
#'     \item{\code{proj_DAA}}{Dimensioned as \code{proj_CAA}. Dead discards at age in
#'       numbers.}
#'     \item{\code{proj_SSB}}{\code{[n_pop x n_regions x n_proj_yrs]}. Female spawning
#'       biomass (halved when \code{n_sexes = 1}).}
#'     \item{\code{proj_eff_SSB}}{\code{[n_pop x n_proj_yrs]}. Effective spawning biomass in
#'       each population's natal region, with \code{stray_rate} applied. Equal to spawning
#'       biomass summed across regions when \code{n_pop = 1}.}
#'     \item{\code{proj_Total_Biom}}{\code{[n_pop x n_regions x n_proj_yrs]}. Total biomass,
#'       defined as in the estimation model.}
#'     \item{\code{proj_Dynamic_SSB0}}{\code{[n_pop x n_regions x n_proj_yrs]}. Spawning
#'       biomass with the same recruitment but no fishing, for dynamic depletion.}
#'     \item{\code{proj_NAA}}{\code{[n_pop x n_regions x (n_proj_yrs + 1) x n_seas x n_ages x
#'       n_sexes]}. Numbers at age at the start of each season (after movement under
#'       \code{move_timing = 0}).}
#'     \item{\code{proj_NAA0}}{Dimensioned as \code{proj_NAA}. Unfished numbers at age.}
#'     \item{\code{proj_ZAA}}{Dimensioned as \code{proj_NAA}. Total mortality at age in each
#'       season.}
#'     \item{\code{proj_F_seas}}{\code{[n_regions x (n_proj_yrs + 1) x n_seas]}.
#'       \code{proj_F} by season.}
#'     \item{\code{proj_catch_resid}}{Dimensioned as \code{catch_input}. Relative difference
#'       between the realized and target catch, \code{(realized - target) / target}, and
#'       \code{NA} in years with no target. Should be at or below \code{catch_tol} where the
#'       solver converged.}
#'   }
#'
#' @details
#' Note that year 1 replays the terminal assessment year from \code{terminal_NAA} and
#' \code{terminal_F}, with no recruitment. Additionally:
#' \itemize{
#'   \item Under \code{fmort_opt = "Catch"}, each year is rerun at trial F values until the
#'     retained catch matches the target. Regions are solved together, since movement makes
#'     each region's catch depend on every other region's F. Given that the target is retained
#'     catch, a fleet that discards takes more total F than the target implies
#'   \item Under \code{F_constraint}, the F from the rule or input is checked at the start of
#'     each year from year 2 on, and each constraint can lower or raise F by solving for the
#'     catch it allows
#'   \item Spawning biomass is multiplied by 0.5 when \code{n_sexes = 1}, and movement is
#'     skipped when \code{n_regions = 1}
#' }
#'
#' @section Running the projection inside a model:
#' The projection can be run inside \code{\link[RTMB]{MakeADFun}} (or
#' \code{\link[RTMB]{MakeTape}}), so that an F schedule can be optimized with an exact
#' gradient. Catch targets and \code{F_constraint} also work there. Note that:
#' \itemize{
#'   \item \code{recruitment_opt = "inv_gauss"} is not allowed, since random draws have no
#'     derivative. Use \code{"mean_rec"}, \code{"bh_rec"} or \code{"ricker_rec"} instead
#'   \item A harvest control rule or constraint that compares spawning biomass or catch with
#'     \code{if} must read it through \code{\link{ad_value}} (as \code{\link{hcr_threshold}}
#'     does). The outcome of the comparison is the one at the values the model was built at,
#'     so the model should be built again at the estimates before \code{sdreport} (as
#'     \code{\link{fit_model}} does)
#' }
#'
#' @export Do_Population_Projection
#' @family Reference Points and Projections
Do_Population_Projection <- function(
  n_proj_yrs = 2,
  n_pop,
  n_regions,
  n_ages,
  n_sexes,
  sexratio,
  n_fish_fleets,
  do_recruits_move = 0,
  recruitment,
  terminal_NAA,
  terminal_NAA0,
  terminal_F,
  dmr = array(0, dim = c(n_regions, n_seas, n_fish_fleets)),
  natmort,
  natal_region = NULL,
  WAA,
  WAA_fish,
  MatAA,
  fish_sel,
  ret_sel = array(1, dim = c(n_pop, n_regions, n_proj_yrs, n_seas, n_ages, n_sexes, n_fish_fleets)),
  Movement,
  sgl_seas_spawning_movement = NULL,
  use_spawning_movement = NULL,
  stray_rate = NULL,
  f_ref_pt = NULL,
  b_ref_pt = NULL,
  HCR_function = NULL,
  recruitment_opt = "inv_gauss",
  fmort_opt = 'HCR',
  catch_input = NULL,
  catch_fallback_opt = if(fmort_opt == "Catch") "HCR" else fmort_opt,
  catch_terminal_yr = FALSE,
  catch_f_max = 5,
  catch_tol = 1e-6,
  catch_max_iter = 100,
  t_spawn,
  srr_opt = NULL,
  bh_rec_opt = NULL,
  n_seas = 1,
  seasdur = rep(1 / n_seas, n_seas),
  spawn_seas = 1,
  rec_seas_prop = {
    rec_seas_prop = array(0, dim = c(n_pop, n_seas))
    rec_seas_prop[] <- 1 / n_seas
    rec_seas_prop
  }, Mrate = NULL,
  move_timing = 0,
  expm_nsub = 0,
  rec_devs = NULL,
  naa_devs = NULL,
  F_constraint = NULL,
  move_steps = NULL,
  F_split = NULL,
  cohort_growth = NULL,
  rec_dd = srr_opt$rec_dd,
  rec_settle_frac = NULL
) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # older callers pass this as bh_rec_opt, from when Beverton-Holt was the only curve
  if(!is.null(bh_rec_opt)) {
    if(!is.null(srr_opt)) stop("Supply either srr_opt or the deprecated bh_rec_opt, not both.")
    warning("'bh_rec_opt' is deprecated and will be removed; use 'srr_opt'. It now holds the Ricker as well, so the bh_ prefix no longer describes it.", call. = FALSE)
    srr_opt <- bh_rec_opt
  }

  # seasons split into steps, under move_timing = 2 only
  if(move_timing != 2) move_steps <- NULL
  if(!is.null(move_steps) && dim(move_steps$Mrate)[5] != length(move_steps$len)) {
    stop("move_steps$Mrate has ", dim(move_steps$Mrate)[5], " steps but move_steps$len has ", length(move_steps$len), ".")
  }

  # Error Checking ----------------------------------------------------------

  if(!recruitment_opt %in% c("inv_gauss", "mean_rec", "zero", "bh_rec", "ricker_rec")) stop("Recruitment options are not specified correctly! Should be inv_gauss, mean_rec, zero, bh_rec, or ricker_rec")
  if(!fmort_opt %in% c("HCR", "Input", "HCR_global", "Catch")) stop("Fishing Mortality options are not specified correctly! Should be HCR, Input, HCR_global, or Catch")
  if(!catch_fallback_opt %in% c("HCR", "Input", "HCR_global")) stop("Catch fallback options are not specified correctly! Should be HCR, Input, or HCR_global")

  if(!is.null(rec_devs)) {
    want <- c(n_pop, n_regions, n_proj_yrs)
    if(!identical(as.integer(dim(rec_devs)), as.integer(want))) stop(paste0("rec_devs should be dimensioned [", paste(want, collapse = ", "), "], but is [", paste(dim(rec_devs), collapse = ", "), "]."))
    rec_devs_values <- ad_value(rec_devs) # checked on the values, so deviations from a fit's own parameters pass
    if(any(!is.finite(rec_devs_values)) || any(rec_devs_values < 0)) stop("rec_devs holds negative or non-finite values. They multiply recruitment, so they should be positive.")
  }

  if(!is.null(naa_devs)) {
    want <- c(n_pop, n_regions, n_proj_yrs, n_seas, n_ages, n_sexes)
    if(!identical(as.integer(dim(naa_devs)), as.integer(want))) stop(paste0("naa_devs should be dimensioned [", paste(want, collapse = ", "), "], but is [", paste(dim(naa_devs), collapse = ", "), "]."))
    naa_devs_values <- ad_value(naa_devs) # checked on the values, so innovations from a fit's own state pass
    if(any(!is.finite(naa_devs_values)) || any(naa_devs_values < 0)) stop("naa_devs holds negative or non-finite values. They multiply numbers at age, so they should be positive.")
  }

  # constraints on the rule's F, one function, or a list applied in order
  if(!is.null(F_constraint)) {
    if(is.function(F_constraint)) F_constraint <- list(F_constraint)
    if(!is.list(F_constraint) || length(F_constraint) == 0) stop("F_constraint should be a function (F, state), or a list of them applied in order. See catch_cap() and catch_stability().")
    for(i in seq_along(F_constraint)) {
      if(!is.function(F_constraint[[i]])) stop(paste0("F_constraint[[", i, "]] is not a function. Each constraint is a function (F, state); see catch_cap() and catch_stability()."))
    } # end i loop
  }

  # whether the projection runs inside the model
  inside_model <- inherits(f_ref_pt, "advector") ||
    inherits(catch_input, "advector") ||
    inherits(terminal_NAA, "advector") ||
    inherits(terminal_F, "advector") ||
    inherits(fish_sel, "advector") ||
    inherits(natmort, "advector") ||
    inherits(WAA, "advector")

  # inverse gauss recruitment draws at random, so it cannot be differentiated through and would give a wrong gradient
  # rather than an error; refuse it when the projection runs inside the model
  if(recruitment_opt == "inv_gauss") {
    if(inside_model) stop("recruitment_opt = 'inv_gauss' draws recruitment at random, which has no derivative. If doing projections inside the model, use 'mean_rec', 'bh_rec' or 'ricker_rec'.")
  } # end if inverse gaussian recruitment

  # Backwards compatibility for seasonal natural mortality ...
  natmort <- expand_natmort_seasons(natmort, n_seas)
  if(!is.null(srr_opt) && !is.null(srr_opt$natmort)) {
    srr_opt$natmort <- expand_natmort_seasons(srr_opt$natmort, n_seas, seas_dim = 3, n_dim = 4)
  }


  # split of F among seasons and fleets, the terminal year's unless given
  split_name <- if(is.null(F_split)) "terminal_F" else "F_split" # for the errors below
  split_help <- "so there is no season and fleet split to apportion F with. A projection outside the model takes one in F_split"
  terminal_split <- get_F_split(array(terminal_F, dim = c(n_regions, 1, n_seas, n_fish_fleets)))$F_split
  if(is.null(F_split)) F_split <- terminal_split
  has_split <- apply(ad_value(F_split), 1, sum) > 0

  # a fleet's weights are only read where it fishes
  no_F <- ad_value(terminal_split) + ad_value(F_split) == 0 # by region, season and fleet
  for(r in 1:n_regions) {
    for(seas in 1:n_seas) {
      for(f in 1:n_fish_fleets) {
        if(no_F[r,seas,f]) WAA_fish[,r,,seas,,,f] <- 0
      } # end f loop
    } # end seas loop
  } # end r loop

  # a missing weight or maturity makes everything that reads it missing
  at_age <- list(WAA = WAA[,,,spawn_seas,,,drop = FALSE], WAA_fish = WAA_fish, MatAA = MatAA[,,,spawn_seas,,1,drop = FALSE])
  for(name in names(at_age)) {
    n_missing <- length(unique(slice.index(at_age[[name]], 3)[is.na(ad_value(at_age[[name]]))]))
    if(n_missing == 0) next
    missing_text <- paste0(name, " has missing values in ", n_missing, " of ", n_proj_yrs, " projection years, so the catch or biomass that reads it would be missing too. ",
                           "Fill in the years it comes from, for example with the last year that has values.")
    if(inside_model) stop(missing_text) else warning(missing_text)
  } # end name loop

  # Set up for catch stuff
  # which years in the projection are driven by a catch target
  catch_yr_targeted <- rep(FALSE, n_proj_yrs)
  # whether targets have a season dimension, set from catch_input's shape below
  catch_seasonal <- FALSE
  # Setup fmort rule
  fmort_rule <- if(fmort_opt == "Catch") catch_fallback_opt else fmort_opt

  if(fmort_opt == "Catch") {

    # check dimensions and input
    if(is.null(catch_input)) stop("fmort_opt = 'Catch' requires catch_input, an array [n_regions, n_proj_yrs] or [n_regions, n_proj_yrs, n_seas] of catch targets.")
    if(is.null(dim(catch_input)) || length(dim(catch_input)) == 1) { # accept a vector and reshape it
      if(length(catch_input) != n_regions * n_proj_yrs) stop(paste0("catch_input has ", length(catch_input), " values but n_regions * n_proj_yrs = ", n_regions * n_proj_yrs, "."))
      catch_input <- array(catch_input, dim = c(n_regions, n_proj_yrs))
    }

    # error checking for seasonal catches
    catch_seasonal <- length(dim(catch_input)) == 3
    want <- if(catch_seasonal) c(n_regions, n_proj_yrs, n_seas) else c(n_regions, n_proj_yrs)
    if(!identical(as.integer(dim(catch_input)), as.integer(want))) stop(paste0("catch_input should be dimensioned [", paste(want, collapse = ", "), "], but is [", paste(dim(catch_input), collapse = ", "), "]."))
    # NA means no target that year, which is different from a target of 0 (no fishing). Anything else has to be a usable catch.
    # checked on the plain numbers, since inside the model the targets may be quantities it differentiates
    catch_values <- ad_value(catch_input)
    if(any(catch_values < 0 | is.nan(catch_values) | is.infinite(catch_values), na.rm = TRUE)) stop("catch_input holds negative or non-finite catch targets. Use NA to leave a year to the fallback rule, and 0 to ask for no fishing.")
    if(catch_f_max <= 0) stop("catch_f_max should be a positive upper bound on the F searched.")

    # Check to see if any missing values mid-season
    n_set <- apply(!is.na(catch_values), 2, sum)
    n_cell <- length(catch_input) / n_proj_yrs
    part <- which(n_set > 0 & n_set < n_cell)
    if(length(part) > 0) stop(paste0("catch_input is only partly specified in projection year(s) ", paste(part, collapse = ", "), ". Give every region", if(catch_seasonal) " and season" else "", " in a year a target, or set them all NA to leave that year to catch_fallback_opt."))
    catch_yr_targeted <- n_set == n_cell
    if(!catch_terminal_yr) catch_yr_targeted[1] <- FALSE # year 1 replays the terminal assessment year
    if(!any(catch_yr_targeted)) stop("fmort_opt = 'Catch' but no projection year has a catch target. Note that year 1 is only solved when catch_terminal_yr = TRUE.")

    # Year 1 always falls back to terminal_F rather than to catch_fallback_opt,
    # so only years 2 onward can call on the fallback rule. Check its inputs are present in the fxn
    if(n_proj_yrs > 1 && any(!catch_yr_targeted[2:n_proj_yrs])) {
      if(is.null(f_ref_pt)) stop(paste0("catch_input leaves projection year(s) ", paste(which(!catch_yr_targeted[2:n_proj_yrs]) + 1, collapse = ", "), " to catch_fallback_opt = '", catch_fallback_opt, "', which needs f_ref_pt."))
      if(catch_fallback_opt %in% c("HCR", "HCR_global") && (is.null(HCR_function) || is.null(b_ref_pt))) stop(paste0("catch_fallback_opt = '", catch_fallback_opt, "' needs HCR_function and b_ref_pt for the projection years catch_input leaves NA."))
    }

    # a region or season with no split of F to use cannot have catch taken in it
    if(catch_seasonal) {
      asked <- apply(array(catch_values[,catch_yr_targeted,, drop = FALSE], dim = c(n_regions, sum(catch_yr_targeted), n_seas)), c(1,3), max)
      dead <- which(apply(ad_value(F_split), c(1,2), sum) == 0 & asked > 0, arr.ind = TRUE)
      if(nrow(dead) > 0) stop(paste0("catch_input asks for catch in region ", dead[1,1], ", season ", dead[1,2], ", but ", split_name, " is 0 there, so there is no fleet split to apportion F with."))
    } else {
      asked <- apply(catch_values[,catch_yr_targeted,drop = FALSE], 1, max)
      dead <- which(!has_split & asked > 0)
      if(length(dead) > 0) stop(paste0("catch_input asks for catch in region ", dead[1], ", but ", split_name, " is 0 there, ", split_help, "."))
    }
  }

  # error checking for bh_opt
  if(recruitment_opt %in% c("bh_rec", "ricker_rec")) {
    required_fields <- c("rec_dd", "rec_lag", "R0", "h", "rec_region_prop",
                         "WAA", "MatAA", "natmort", "SSB", "Movement",
                         "sex_ratio_f", "stray_rate", "fish_sel", "ret_sel", "dmr", "init_F")
    diff <- setdiff(required_fields, names(srr_opt)) # find difference
    if(length(diff) > 0) stop(paste("srr_opt is missing the following required fields:", paste(diff)))
  }

  # Define Containers -------------------------------------------------------

  # Get splits by season and region, then by fleet within a season
  terminal_split <- split_seas_fleet_F(terminal_split)
  later_split <- split_seas_fleet_F(F_split)

  proj_NAA <- array(0, dim = c(n_pop, n_regions, n_proj_yrs + 1, n_seas, n_ages, n_sexes))
  proj_NAA0 <- array(0, dim = c(n_pop, n_regions, n_proj_yrs + 1, n_seas, n_ages, n_sexes))
  proj_ZAA <- array(0, dim = c(n_pop, n_regions, n_proj_yrs + 1, n_seas, n_ages, n_sexes))
  proj_tot_FAA <- array(0, dim = c(n_pop, n_regions, n_proj_yrs + 1, n_seas, n_ages, n_sexes, n_fish_fleets))
  proj_ret_FAA <- array(0, dim = c(n_pop, n_regions, n_proj_yrs + 1, n_seas, n_ages, n_sexes, n_fish_fleets))
  proj_disc_FAA <- array(0, dim = c(n_pop, n_regions, n_proj_yrs + 1, n_seas, n_ages, n_sexes, n_fish_fleets))
  proj_CAA <- array(0, dim = c(n_pop, n_regions, n_proj_yrs, n_seas, n_ages, n_sexes, n_fish_fleets))
  proj_DAA <- array(0, dim = c(n_pop, n_regions, n_proj_yrs, n_seas, n_ages, n_sexes, n_fish_fleets))
  proj_Catch <- array(0, dim = c(n_pop, n_regions, n_proj_yrs, n_seas, n_fish_fleets))
  proj_SSB <- array(0, dim = c(n_pop, n_regions, n_proj_yrs))
  proj_eff_SSB <- array(0, dim = c(n_pop, n_proj_yrs))
  proj_Total_Biom <- array(0, dim = c(n_pop, n_regions, n_proj_yrs))
  proj_Dynamic_SSB0 <- array(0, dim = c(n_pop, n_regions, n_proj_yrs))
  proj_F <- array(0, dim = c(n_regions, n_proj_yrs + 1))
  proj_F_rule <- array(0, dim = c(n_regions, n_proj_yrs + 1)) # the rule's F before any constraint
  proj_F_seas <- array(0, dim = c(n_regions, n_proj_yrs + 1, n_seas))
  proj_catch_resid <- array(NA, dim = if(catch_seasonal) c(n_regions, n_proj_yrs, n_seas) else c(n_regions, n_proj_yrs)) # relative catch miss, only filled under fmort_opt = 'Catch'
  tmp_rec <- NULL # this year's recruitment, generated below and handed to the season loop

  # Start Projection --------------------------------------------------------

  # Input terminal year assessment at age
  proj_NAA[,,1,,,] <- terminal_NAA
  proj_NAA0[,,1,,,] <- terminal_NAA0

  # the two stock-recruit options share the per-recruit calculation, the lag and the apportionment,
  # and differ only in the curve Get_Det_Recruitment evaluates. absent srr_opt means Beverton-Holt
  if(!is.null(srr_opt)) srr_opt$rec_model <- if(recruitment_opt == "ricker_rec") 2 else 1

  # each spawning year's stray rate, with its years joined as spawning biomass is
  if(n_pop > 1 && recruitment_opt %in% c("bh_rec", "ricker_rec") && !is.null(srr_opt) && !is.null(stray_rate)) {
    n_hist_yrs <- dim(srr_opt$SSB)[3]
    hist_stray <- if(is.null(srr_opt$stray_rate_yrs)) stray_rate[,rep(1, n_hist_yrs)] else srr_opt$stray_rate_yrs[,1:n_hist_yrs]
    all_stray <- bind_proj_SSB(array(hist_stray, dim = c(n_pop, 1, n_hist_yrs)), array(stray_rate, dim = c(n_pop, 1, n_proj_yrs)))
    srr_opt$stray_rate_yrs <- array(all_stray, dim = c(n_pop, n_hist_yrs + n_proj_yrs))
  }

  # Flag for age-0 stock-recruit recruitment
  age0_rec <- recruitment_opt %in% c("bh_rec", "ricker_rec") && !is.null(srr_opt) && srr_opt$rec_lag == 0

  # Arguments for run_proj_yr used below
  proj_args <- list(
    n_pop = n_pop,
    n_regions = n_regions,
    n_ages = n_ages,
    n_sexes = n_sexes,
    n_seas = n_seas,
    n_fish_fleets = n_fish_fleets,
    fratio_fleet = later_split$fratio_fleet,
    fish_sel = fish_sel,
    ret_sel = ret_sel,
    dmr = dmr,
    natmort = natmort,
    seasdur = seasdur,
    Movement = Movement,
    Mrate = Mrate,
    move_timing = move_timing,
    expm_nsub = expm_nsub,
    do_recruits_move = do_recruits_move,
    WAA = WAA,
    MatAA = MatAA,
    WAA_fish = WAA_fish,
    t_spawn = t_spawn,
    spawn_seas = spawn_seas,
    sgl_seas_spawning_movement = sgl_seas_spawning_movement,
    use_spawning_movement = use_spawning_movement,
    natal_region = natal_region,
    stray_rate = stray_rate,
    sexratio = sexratio,
    rec_seas_prop = rec_seas_prop,
    age0_rec = age0_rec,
    srr_opt = srr_opt,
    rec_devs = rec_devs,
    naa_devs = naa_devs,
    move_steps = move_steps,
    pool_pops = n_pop > 1 && isTRUE(rec_dd == 1), # every population on one stock-recruit curve
    rec_settle_frac = rec_settle_frac
  )

  for(y in 1:n_proj_yrs) {

    # use terminal F in the first year (subsequent years use F derived from reference points and HCR)
    if(y == 1) proj_F[,y] <- rowSums(terminal_F)

    # the first year keeps the split in terminal_F, unless its F is solved from a catch
    F_split_y <- if(y == 1 && !(fmort_opt == 'Catch' && catch_yr_targeted[1])) terminal_split else later_split
    seas_share <- F_split_y$seas_share
    proj_args$fratio_fleet <- F_split_y$fratio_fleet

    # growth followed by cohort depends on this year's numbers at age, so its weight and selectivity at age are built here
    if(!is.null(cohort_growth)) {
      NAA_y <- array(proj_NAA[,,y,1,,], dim = c(n_pop, n_regions, n_ages, n_sexes))
      cohort_growth <- get_proj_cohort_growth_year(y = y, NAA_y = NAA_y, cohort_growth = cohort_growth)
      if(cohort_growth$propagate_waa) {
        proj_args$WAA[,,y,,,] <- cohort_growth$WAA_y
        proj_args$WAA_fish[,,y,,,,] <- cohort_growth$WAA_fish_y
      }
      if(cohort_growth$propagate_sel) {
        proj_args$fish_sel[,,y,,,,] <- cohort_growth$fish_sel_y
        proj_args$ret_sel[,,y,,,,] <- cohort_growth$ret_sel_y
      }
    } # end if growth is followed by cohort

    # Recruitment Processes (rec_lag != 0, or non-BH recruitment) -------------

    # For age0_rec, recruitment for the year is instead generated inline once
    # spawn_seas is reached within the season loop below.
    if(y > 1 && !age0_rec) {

      # Get annual recruitment
      tmp_rec <- switch(recruitment_opt,

                        "inv_gauss" = { # if inverse gaussian, one draw per population and region
                          draws <- array(0, dim = c(n_pop, n_regions))
                          for(r in 1:n_regions) {
                            for(p in 1:n_pop) {
                              draws[p,r] <- rinvgauss_rec(1, recruitment[p, r, ])
                            } # end p loop
                          } # end r loop
                          draws
                        },

                        "mean_rec" = { # if mean recruitment, averaged per population and region
                          means <- array(0, dim = c(n_pop, n_regions))
                          for(r in 1:n_regions) {
                            for(p in 1:n_pop) {
                              means[p,r] <- mean(recruitment[p, r, ])
                            } # end p loop
                          } # end r loop
                          means
                        },

                        "zero" = { # if zero recruitment
                          array(0, dim = c(n_pop, n_regions))
                        },

                        "bh_rec" = , # both stock-recruit options land here
                        "ricker_rec" = { # Beverton-Holt or Ricker, per srr_opt$rec_model
                          Get_Det_Recruitment(recruitment_model = srr_opt$rec_model,
                                              rec_dd = srr_opt$rec_dd,
                                              n_pop = n_pop,
                                              sgl_seas_spawning_movement = srr_opt$sgl_seas_spawning_movement,
                                              use_spawning_movement = use_spawning_movement,
                                              natal_region = natal_region,
                                              y = y + dim(srr_opt$SSB)[3],
                                              rec_lag = srr_opt$rec_lag,
                                              R0 = srr_opt$R0,
                                              rec_region_prop = srr_opt$rec_region_prop,
                                              rec_seas_prop = if(is.null(srr_opt$rec_seas_prop)) rec_seas_prop else srr_opt$rec_seas_prop, # proportions behind the curve
                                              rec_settle_frac = rec_settle_frac,
                                              h = srr_opt$h,
                                              n_regions = n_regions,
                                              n_ages = n_ages,
                                              WAA = srr_opt$WAA,
                                              MatAA = srr_opt$MatAA,
                                              n_seas = n_seas,
                                              seasdur = seasdur,
                                              spawn_seas = spawn_seas,
                                              natmort = srr_opt$natmort,
                                              SSB_vals = bind_proj_SSB(srr_opt$SSB, proj_SSB),
                                              Movement = srr_opt$Movement,
                                              # unfished spawning biomass must use the same movement timing as the projection, so pass both on
                                              Mrate = srr_opt$Mrate,
                                       move_steps = srr_opt$move_steps, # each step's rates and the steps, if seasons are split
                                              stray_rate = srr_opt$stray_rate,
                                              stray_rate_yrs = srr_opt$stray_rate_yrs,
                                              do_recruits_move = do_recruits_move,
                                              t_spawn = t_spawn,
                                              sexratio_f = srr_opt$sex_ratio_f,
                                              init_F = srr_opt$init_F,
                                              n_fish_fleets = n_fish_fleets,
                                              fish_sel = srr_opt$fish_sel,
                                              ret_sel = srr_opt$ret_sel,
                                              dmr = srr_opt$dmr,
                                              move_timing = move_timing,
                                              expm_nsub = expm_nsub)
                        }
      )

      # coerce into array
      tmp_rec <- array(tmp_rec, dim = c(n_pop, n_regions))
      if(!is.null(rec_devs)) tmp_rec <- tmp_rec * array(rec_devs[,,y], dim = c(n_pop, n_regions))

      # Apply recruitment to projected proj_NAA
      for(p in 1:n_pop) {
        for(r in 1:n_regions) {
          tmp <- tmp_rec[p,r] * sexratio[p,r,y,] * rec_seas_prop[p,1] *
            get_settle_scale(natmort[p,r,y,1,1,], seasdur[1], rec_settle_frac[p,1])
          proj_NAA[p,r,y,1,1,] <- proj_NAA0[p,r,y,1,1,]  <- tmp
        } # end r loop
      } # end p loop

    } # if y > 1

    # Grab state arguments
    state <- list(proj_NAA = proj_NAA,
                 proj_NAA0 = proj_NAA0,
                 proj_ZAA = proj_ZAA,
                 proj_ret_FAA = proj_ret_FAA,
                 proj_disc_FAA = proj_disc_FAA,
                 proj_tot_FAA = proj_tot_FAA,
                 proj_CAA = proj_CAA,
                 proj_DAA = proj_DAA,
                 proj_Catch = proj_Catch,
                 proj_SSB = proj_SSB,
                 proj_Dynamic_SSB0 = proj_Dynamic_SSB0,
                 proj_eff_SSB = proj_eff_SSB,
                 proj_Total_Biom = proj_Total_Biom)

    # Solve This Year's F By Region And Season -------------------------------
    # Solve for catch here since need full year abundance to know what catch is
    if(fmort_opt == 'Catch' && catch_yr_targeted[y]) { # note that thius overwrites the terminal F value provided if catch_terminal_yr is set TRUE

      # Solve for catch to F
      catch_solve <- solve_proj_year_F(y = y,
                                       target = if(catch_seasonal) array(catch_input[,y,], dim = c(n_regions, n_seas)) else catch_input[,y],
                                       seasonal = catch_seasonal,
                                       seas_share = seas_share,
                                       f_start = if(y > 1) array(proj_F_seas[,y - 1,], dim = c(n_regions, n_seas)) else apply(terminal_F, c(1,2), sum),
                                       state = state,
                                       tmp_rec = tmp_rec,
                                       proj_args = proj_args,
                                       catch_f_max = catch_f_max,
                                       catch_tol = catch_tol,
                                       catch_max_iter = catch_max_iter)

      F_y <- catch_solve$F_y
      proj_F[,y] <- rowSums(F_y) # annual total
      if(catch_seasonal) proj_catch_resid[,y,] <- catch_solve$resid else proj_catch_resid[,y] <- catch_solve$resid

    } else {

      # keep the rule's F before any constraint moves it
      proj_F_rule[,y] <- proj_F[,y]

      # constraints read the catch this F would take this year, from year 2 on since year 1 replays the terminal year
      if(!is.null(F_constraint) && y > 1) {
        proj_F[,y] <- constrain_proj_F(y = y,
                                       F_rule = proj_F[,y],
                                       F_constraint = F_constraint,
                                       seas_share = seas_share,
                                       state = state,
                                       tmp_rec = tmp_rec,
                                       proj_args = proj_args,
                                       catch_f_max = catch_f_max,
                                       catch_tol = catch_tol,
                                       catch_max_iter = catch_max_iter)
      } # end if constrained

      # Distribute annual F to seasonal rates using seasonal splits determined above
      F_y <- array(proj_F[,y] * seas_share, dim = c(n_regions, n_seas))

    } # end if catch target

    proj_F_seas[,y,] <- F_y

    # Run the projection with the new F determined
    state <- do.call(run_proj_year, c(list(y = y, F_y = F_y, tmp_rec = tmp_rec), state, proj_args))

    proj_NAA <- state$proj_NAA
    proj_NAA0 <- state$proj_NAA0
    proj_ZAA <- state$proj_ZAA
    proj_ret_FAA <- state$proj_ret_FAA
    proj_disc_FAA <- state$proj_disc_FAA
    proj_tot_FAA <- state$proj_tot_FAA
    proj_CAA <- state$proj_CAA
    proj_DAA <- state$proj_DAA
    proj_Catch <- state$proj_Catch
    proj_SSB <- state$proj_SSB
    proj_Dynamic_SSB0 <- state$proj_Dynamic_SSB0
    proj_eff_SSB <- state$proj_eff_SSB
    proj_Total_Biom <- state$proj_Total_Biom


    # compute F for next year. fmort_rule is fmort_opt itself except under Catch, where it is
    # catch_fallback_opt and only runs when next year needs it
    if(fmort_opt != 'Catch' || (y + 1 <= n_proj_yrs && !catch_yr_targeted[y + 1])) {

      # a rule that takes a state argument gets this year's numbers and biomass, so it can use more than
      # spawning biomass. rules without one are called as before
      hcr_state <- if(fmort_rule %in% c("HCR", "HCR_global") &&
                      any(c("state", "...") %in% names(formals(HCR_function)))) {
        list(y = y,
             NAA = array(proj_NAA[,,y,,,], dim = c(n_pop, n_regions, n_seas, n_ages, n_sexes)),
             SSB = array(proj_SSB[,,y], dim = c(n_pop, n_regions)),
             Total_Biom = array(proj_Total_Biom[,,y], dim = c(n_pop, n_regions)),
             Catch = array(proj_Catch[,,y,,], dim = c(n_pop, n_regions, n_seas, n_fish_fleets)))
      } else NULL

      for(r in 1:n_regions) {

        # Project F using HCR and reference points -----------------------------------------------------
        if(fmort_rule %in% c("HCR", "HCR_global")) {
          r_read <- if(fmort_rule == "HCR") r else 1:n_regions # the region's own biomass, or the whole stock's
          rule_F <- if(is.null(hcr_state)) {
            HCR_function(x = sum(proj_SSB[,r_read,y]), frp = f_ref_pt[r,y], brp = sum(b_ref_pt[,r_read,y]))
          } else {
            HCR_function(x = sum(proj_SSB[,r_read,y]), frp = f_ref_pt[r,y], brp = sum(b_ref_pt[,r_read,y]), state = c(hcr_state, list(r = r)))
          }
          if(length(rule_F) != 1 || !isTRUE(ad_value(rule_F) >= 0 && is.finite(ad_value(rule_F)))) stop("The harvest control rule should return one F, but returned ", paste(ad_value(rule_F), collapse = ", "), " for region ", r, " in projection year ", y, ".")
          proj_F[r,y + 1] <- rule_F
        }

        # Project F using User Inputs ---------------------------------------------
        if(fmort_rule == 'Input') proj_F[r,y + 1] <- f_ref_pt[r,y]

        if(!has_split[r] && ad_value(proj_F[r,y + 1]) > 0) stop("F is above 0 in region ", r, " in projection year ", y + 1, ", but ", split_name, " is 0 there, ", split_help, ". Otherwise give an F of 0.")

      } # end r loop
    } # end if the year needs an F rule

  } # end y loop

  # the year loop stops before the last year, but the HCR and Input rules leave an F there, so give
  # it the same seasonal split as the rest
  proj_F_seas[,n_proj_yrs + 1,] <- array(proj_F[,n_proj_yrs + 1] * later_split$seas_share, dim = c(n_regions, n_seas))
  proj_F_rule[,n_proj_yrs + 1] <- proj_F[,n_proj_yrs + 1] # no year follows to constrain it in

  return(list(proj_F = proj_F,
              proj_F_rule = proj_F_rule,
              proj_ret_FAA = proj_ret_FAA,
              proj_disc_FAA = proj_disc_FAA,
              proj_Catch = proj_Catch,
              proj_CAA = proj_CAA,
              proj_DAA = proj_DAA,
              proj_SSB = proj_SSB,
              proj_eff_SSB = proj_eff_SSB,
              proj_Total_Biom = proj_Total_Biom,
              proj_Dynamic_SSB0 = proj_Dynamic_SSB0,
              proj_NAA = proj_NAA,
              proj_NAA0 = proj_NAA0,
              proj_ZAA = proj_ZAA,
              proj_F_seas = proj_F_seas,
              proj_catch_resid = proj_catch_resid)
  )

} # end function




# Catch Targeted Projection Helpers -------------------------------------------
#
# fmort_opt = "Catch" inverts a catch target back to fishing mortality, which has no closed form.
# run_proj_year() replays the year at trial F values, as a pure function so no trial leaks out.
#
# Call order, outermost first, once per projection year:
#
#   Do_Population_Projection()
#    +- solve_proj_year_F()        splits the year into blocks to solve
#        +- solve_proj_F_catch()   solves one block: one F per region
#            +- proj_catch_at_F()      what catch does a trial F give?
#            |   +- build_proj_F()         assembles the trial F matrix
#            |   +- run_proj_year()        replays the season loop
#            +- proj_target_catch()    reduces that catch to what the target is on
#            +- solve_log_catch_newton() Newton steps on log F, shared with catch_to_F_om()
#
# Every trial F matrix is built the same way, in build_proj_F():
#
#   F_y[r, seas] = F_base[r, seas] + F_reg[r] * seas_profile[r, seas]
#
#   F_reg        the one number per region being solved for
#   seas_profile how that number is split across seasons
#   F_base       F already settled and kept fixed
#
# An annual target solves one F per region for the whole year. A seasonal target solves one season
# at a time with the earlier seasons' F held fixed, since later fishing cannot change what was
# already caught.

#' Join assessment and projected spawning biomass
#'
#' Copies both into one array for the stock-recruitment curve, with projection year
#' \code{y} at \code{n_hist_yrs + y}. Projection year 1 is the terminal year again, so the
#' assessment is moved a year along (its terminal year then comes from the projection, and
#' its first year is left at both of the first two years). Recruits \code{rec_lag} years
#' after spawning therefore read the right year at any lag. \code{abind()} is not used,
#' since it drops the RTMB class without an error.
#'
#' @param hist Spawning biomass from the assessment \code{[n_pop x n_regions x n_hist_yrs]}.
#' @param proj Projected spawning biomass \code{[n_pop x n_regions x n_proj_yrs]}.
#' @return Array \code{[n_pop x n_regions x (n_hist_yrs + n_proj_yrs)]}.
#' @keywords internal
#' @noRd
bind_proj_SSB <- function(hist, proj) {

  "[<-" <- RTMB::ADoverload("[<-")

  n_hist <- dim(hist)[3]
  n_proj <- dim(proj)[3]
  out <- array(0, dim = c(dim(hist)[1], dim(hist)[2], n_hist + n_proj))
  out[,,1:n_hist] <- hist[,,pmax(1:n_hist - 1, 1)] # a year along, since projection year 1 is the terminal year
  out[,,(n_hist + 1):(n_hist + n_proj)] <- proj

  return(out)

} # end function


#' Split a region's F by season, and by fleet within a season
#'
#' @param F_split Share of each region's F by season and fleet
#'   \code{[n_regions x n_seas x n_fish_fleets]}.
#'
#' @return A list with \code{seas_share} \code{[n_regions x n_seas]} and \code{fratio_fleet}
#'   \code{[n_regions x n_seas x n_fish_fleets]}, both zero in a season that is not fished.
#' @keywords internal
#' @noRd
split_seas_fleet_F <- function(F_split) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  n_regions <- dim(F_split)[1]
  n_seas <- dim(F_split)[2]
  n_fish_fleets <- dim(F_split)[3]
  seas_share <- array(0, dim = c(n_regions, n_seas))
  fratio_fleet <- array(0, dim = c(n_regions, n_seas, n_fish_fleets))

  for(r in 1:n_regions) {
    for(seas in 1:n_seas) {
      seas_share[r,seas] <- sum(F_split[r,seas,])
      # leave the split at zero rather than dividing by zero
      if(ad_value(seas_share[r,seas]) > 0) {
        for(f in 1:n_fish_fleets) {
          fratio_fleet[r,seas,f] <- F_split[r,seas,f] / seas_share[r,seas]
        } # end f loop
      }
    } # end seas loop
  } # end r loop

  return(list(seas_share = seas_share, fratio_fleet = fratio_fleet))

} # end function


#' Run one projection year at a given fishing mortality
#'
#' Runs every season of year \code{y} at the F supplied and returns the updated projection
#' arrays. The year depends only on its arguments, so a catch target can be solved by
#' rerunning it at trial F values.
#'
#' @param y Projection year.
#' @param F_y Total F by region and season \code{[n_regions x n_seas]}, before the fleet
#'   split in \code{fratio_fleet}.
#' @param tmp_rec This year's recruitment \code{[n_pop x n_regions]}, or \code{NULL}. Not
#'   used when \code{age0_rec = TRUE}.
#' @param fratio_fleet Split of F across fleets within a season
#'   \code{[n_regions x n_seas x n_fish_fleets]}, summing to 1 across fleets (all 0 for a
#'   season the terminal year did not fish).
#' @param age0_rec Whether recruitment is age-0 stock-recruitment, generated within the season
#'   loop from this year's spawning biomass.
#' @param proj_NAA,proj_NAA0,proj_ZAA,proj_ret_FAA,proj_disc_FAA,proj_tot_FAA,proj_CAA,proj_DAA,proj_Catch,proj_SSB,proj_Dynamic_SSB0,proj_eff_SSB,proj_Total_Biom
#'   Projection arrays, as built in \code{Do_Population_Projection}.
#' @param n_pop,n_regions,n_ages,n_sexes,n_seas,n_fish_fleets,fish_sel,ret_sel,dmr,natmort,seasdur,Movement,Mrate,move_timing,expm_nsub,do_recruits_move,WAA,MatAA,WAA_fish,t_spawn,spawn_seas,sgl_seas_spawning_movement,natal_region,stray_rate,sexratio,rec_seas_prop,srr_opt,rec_devs,naa_devs,use_spawning_movement,move_steps,rec_settle_frac
#'   Projection inputs, as in \code{\link{Do_Population_Projection}}.
#' @param pool_pops Whether every population is on one stock-recruitment curve
#'   (default = \code{FALSE}).
#'
#' @return A named list of the projection arrays, updated through year \code{y}.
#'
#' @keywords internal
#' @noRd
run_proj_year <- function(y,
                          F_y,
                          tmp_rec,
                          proj_NAA, proj_NAA0, proj_ZAA,
                          proj_ret_FAA, proj_disc_FAA, proj_tot_FAA,
                          proj_CAA, proj_DAA, proj_Catch,
                          proj_SSB, proj_Dynamic_SSB0, proj_eff_SSB, proj_Total_Biom,
                          n_pop, n_regions, n_ages, n_sexes, n_seas, n_fish_fleets,
                          fratio_fleet, fish_sel, ret_sel, dmr, natmort, seasdur,
                          Movement, Mrate, move_timing, do_recruits_move,
                          WAA, MatAA, WAA_fish, t_spawn, spawn_seas,
                          sgl_seas_spawning_movement, natal_region, stray_rate,
                          sexratio, rec_seas_prop, age0_rec, srr_opt,
                          expm_nsub = 0, rec_devs = NULL, naa_devs = NULL, use_spawning_movement = NULL, move_steps = NULL,
                          pool_pops = FALSE, rec_settle_frac = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  if(is.null(move_steps)) move_steps <- list(seas = seq_len(n_seas), len = rep(1, n_seas), Mrate = Mrate) # each season one step

  for(seas in 1:n_seas) {
    step_idx <- which(move_steps$seas == seas) # the season's steps (one when it is not split)

    # insert seasonal recruits already known from earlier this year.
    # under age0_rec spawn_seas generates and inserts its own share below
    if(y > 1 && (if(age0_rec) seas > spawn_seas else seas > 1)) {
      for(p in 1:n_pop) {
        for(r in 1:n_regions) {
          for(s in 1:n_sexes) {
            add_rec = tmp_rec[p,r] * rec_seas_prop[p,seas] * sexratio[p,r,y,s] *
              get_settle_scale(natmort[p,r,y,seas,1,s], seasdur[seas], rec_settle_frac[p,seas])
            proj_NAA[p,r,y,seas,1,s]  = proj_NAA[p,r,y,seas,1,s]  + add_rec
            proj_NAA0[p,r,y,seas,1,s] = proj_NAA0[p,r,y,seas,1,s] + add_rec
          } # end s loop
        } # end r loop
      } # end p loop
    } # end if

    # Construct Mortality Processes -------------------------------------------
    for(r in 1:n_regions) {
      for(a in 1:n_ages) {
        for(s in 1:n_sexes) {
          for(f in 1:n_fish_fleets) {
            # get fishing mortality at age
            for(p in 1:n_pop) {
              proj_ret_FAA[p,r,y,seas,a,s,f] <- F_y[r,seas] * fratio_fleet[r,seas,f] * fish_sel[p,r,y,seas,a,s,f] * ret_sel[p,r,y,seas,a,s,f] # retained F
              proj_disc_FAA[p,r,y,seas,a,s,f] <- F_y[r,seas] * fratio_fleet[r,seas,f] * fish_sel[p,r,y,seas,a,s,f] * (1 - ret_sel[p,r,y,seas,a,s,f]) * dmr[r,seas,f] # discarded F
              proj_tot_FAA[p,r,y,seas,a,s,f] <- proj_ret_FAA[p,r,y,seas,a,s,f] + proj_disc_FAA[p,r,y,seas,a,s,f] # total F
            } # end p loop
          } # end f loop

          # Get Total Mortality at Age
          for(p in 1:n_pop) {
            proj_ZAA[p,r,y,seas,a,s] <- (natmort[p,r,y,seas,a,s] * seasdur[seas]) + sum(proj_tot_FAA[p,r,y,seas,a,s,])
          } # end p loop

        } # end s loop
      } # end a loop
    } # end r loop

    # Movement Processes ------------------------------------------------------
    # Only apply movement if more than 1 region, or if y > 1 (because terminal proj_NAA already has movement applied).
    # Under move_timing 1 and 2 movement is deferred to the mortality/ageing step below.
    if(n_regions > 1 && y > 1 && move_timing == 0) {
      for(p in 1:n_pop) {
        # Recruits don't move
        if(do_recruits_move == 0) {
          # Apply movement after ageing processes - start movement at age 2
          for(a in 2:n_ages) {
            for(s in 1:n_sexes) {
              proj_NAA[p,,y,seas,a,s] = t(proj_NAA[p,,y,seas,a,s]) %*% Movement[p,,,y,seas,a,s] # fished
            } # end s loop
          } # end a loop
          for(a in 2:n_ages) {
            for(s in 1:n_sexes) {
              proj_NAA0[p,,y,seas,a,s] = t(proj_NAA0[p,,y,seas,a,s]) %*% Movement[p,,,y,seas,a,s] # unfished
            } # end s loop
          } # end a loop
        } # end if recruits don't move
        # Recruits move here
        if(do_recruits_move == 1) {
          for(a in 1:n_ages) {
            for(s in 1:n_sexes) {
              proj_NAA[p,,y,seas,a,s] = t(proj_NAA[p,,y,seas,a,s]) %*% Movement[p,,,y,seas,a,s] # fished
            } # end s loop
          } # end a loop
          for(a in 1:n_ages) {
            for(s in 1:n_sexes) {
              proj_NAA0[p,,y,seas,a,s] = t(proj_NAA0[p,,y,seas,a,s]) %*% Movement[p,,,y,seas,a,s] # unfished
            } # end s loop
          } # end a loop
        }
      } # end p loop
    } # only compute if spatial

    # Derive Biomass + Recruitment (age0_rec only) ------------------------------
    # the survivors fix this year's spawning biomass, so recruit from it and add the spawning season's
    # share before mortality and ageing run
    if(age0_rec && seas == spawn_seas) {

      biom <- compute_biom_y(
        y = y, # projection year
        seas = seas, # spawning season
        NAA = proj_NAA, # projected numbers at age, fished
        NAA0 = proj_NAA0, # projected numbers at age, unfished
        WAA = WAA,
        MatAA = MatAA,
        ZAA = proj_ZAA, # projected total mortality
        natmort = natmort,
        t_spawn = t_spawn,
        seasdur = seasdur,
        n_seas = n_seas,
        n_pop = n_pop,
        n_regions = n_regions,
        n_ages = n_ages,
        n_sexes = n_sexes,
        sgl_seas_spawning_movement = sgl_seas_spawning_movement,
        natal_region = natal_region,
        stray_rate = stray_rate,
        Movement = Movement,
        Mrate = Mrate,
        move_timing = move_timing,
        do_recruits_move = do_recruits_move,
        expm_nsub = expm_nsub,
        use_spawning_movement = use_spawning_movement,
        move_steps = move_steps,
        pool_pops = pool_pops
      )
      proj_SSB[,, y] <- biom$SSB_y # biomass is calculated again below, once the recruits are in

      if(y > 1) {

        tmp_rec <- Get_Det_Recruitment(recruitment_model = srr_opt$rec_model,
                                       rec_dd = srr_opt$rec_dd,
                                       n_pop = n_pop,
                                       sgl_seas_spawning_movement = srr_opt$sgl_seas_spawning_movement,
                                       use_spawning_movement = use_spawning_movement,
                                       natal_region = natal_region,
                                       y = y + dim(srr_opt$SSB)[3],
                                       rec_lag = srr_opt$rec_lag,
                                       R0 = srr_opt$R0,
                                       rec_region_prop = srr_opt$rec_region_prop,
                                       rec_seas_prop = if(is.null(srr_opt$rec_seas_prop)) rec_seas_prop else srr_opt$rec_seas_prop, # proportions behind the curve
                                       rec_settle_frac = rec_settle_frac,
                                       h = srr_opt$h,
                                       n_regions = n_regions,
                                       n_ages = n_ages,
                                       WAA = srr_opt$WAA,
                                       MatAA = srr_opt$MatAA,
                                       n_seas = n_seas,
                                       seasdur = seasdur,
                                       spawn_seas = spawn_seas,
                                       natmort = srr_opt$natmort,
                                       SSB_vals = bind_proj_SSB(srr_opt$SSB, proj_SSB),
                                       Movement = srr_opt$Movement,
                                       # unfished spawning biomass must use the same movement timing as the projection, so pass both on
                                       Mrate = srr_opt$Mrate,
                                       move_steps = srr_opt$move_steps, # each step's rates and the steps, if seasons are split
                                       stray_rate = srr_opt$stray_rate,
                                       stray_rate_yrs = srr_opt$stray_rate_yrs,
                                       do_recruits_move = do_recruits_move,
                                       t_spawn = t_spawn,
                                       sexratio_f = srr_opt$sex_ratio_f,
                                       init_F = srr_opt$init_F,
                                       n_fish_fleets = n_fish_fleets,
                                       fish_sel = srr_opt$fish_sel,
                                       ret_sel = srr_opt$ret_sel,
                                       dmr = srr_opt$dmr,
                                       move_timing = move_timing,
                                       expm_nsub = expm_nsub)

        tmp_rec <- array(tmp_rec, dim = c(n_pop, n_regions))
        if(!is.null(rec_devs)) tmp_rec <- tmp_rec * array(rec_devs[,,y], dim = c(n_pop, n_regions))

        for(p in 1:n_pop) {
          for(r in 1:n_regions) {
            add_rec <- tmp_rec[p,r] * rec_seas_prop[p,spawn_seas] * sexratio[p,r,y,] *
              get_settle_scale(natmort[p,r,y,spawn_seas,1,], seasdur[spawn_seas], rec_settle_frac[p,spawn_seas])
            proj_NAA[p,r,y,spawn_seas,1,]  <- proj_NAA[p,r,y,spawn_seas,1,]  + add_rec
            proj_NAA0[p,r,y,spawn_seas,1,] <- proj_NAA0[p,r,y,spawn_seas,1,] + add_rec
          } # end r loop
        } # end p loop

        # the recruits just added missed this season's movement, which ran before spawning biomass was
        # known, so move age 1 now when recruits move from birth (only needed under move_timing = 0 since acocunted for later on)
        if(do_recruits_move == 1 && n_regions > 1 && move_timing == 0) {
          for(p in 1:n_pop) {
            for(s in 1:n_sexes) {
              proj_NAA[p,,y,seas,1,s] = t(proj_NAA[p,,y,seas,1,s]) %*% Movement[p,,,y,seas,1,s]
            } # end s loop
            for(s in 1:n_sexes) {
              proj_NAA0[p,,y,seas,1,s] = t(proj_NAA0[p,,y,seas,1,s]) %*% Movement[p,,,y,seas,1,s]
            } # end s loop
          } # end p loop
        }

      } # end if y > 1

    } # end if age0_rec && seas == spawn_seas

    # Movement (timing 1 and 2), Mortality and Ageing --------------------------
    # Post-season state at every age, before the ageing shift. Under move_timing == 0
    # movement was applied above so this reduces to the original elementwise survival.
    if(move_timing == 0 || n_regions == 1) {
      pstep_NAA <- array(proj_NAA[,,y,seas,1:n_ages,] * exp(-proj_ZAA[,,y,seas,1:n_ages,]),
                         dim = c(n_pop, n_regions, n_ages, n_sexes))
      pstep_NAA0 <- array(proj_NAA0[,,y,seas,1:n_ages,] * exp(-natmort[,,y,seas,1:n_ages,] * seasdur[seas]),
                          dim = c(n_pop, n_regions, n_ages, n_sexes))
    } else {

      pstep_NAA <- array(0, dim = c(n_pop, n_regions, n_ages, n_sexes))
      pstep_NAA0 <- array(0, dim = c(n_pop, n_regions, n_ages, n_sexes))

      # Advance fish throughout the season
      for(p in 1:n_pop) {
        for(a in 1:n_ages) {
          for(s in 1:n_sexes) {
            moves <- (do_recruits_move == 1 || a > 1)
            tmp_move <- if(moves) Movement[p,,,y,seas,a,s] else diag(n_regions)
            if(moves) {
              tmp_rate <- move_steps$Mrate[p,,,y,step_idx,a,s]
            } else {
              tmp_rate <- array(0, c(n_regions, n_regions, length(step_idx)))
            }
            pstep_NAA[p,,a,s] <- advance_seas(proj_NAA[p,,y,seas,a,s], tmp_move, proj_ZAA[p,,y,seas,a,s],
                                              tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
            pstep_NAA0[p,,a,s] <- advance_seas(proj_NAA0[p,,y,seas,a,s], tmp_move, natmort[p,,y,seas,a,s] * seasdur[seas],
                                               tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
          } # end s loop
        } # end a loop
      } # end p loop
    }

    # Input fish into seasonal containers / fish at the end of the season / year
    if(seas < n_seas && y > 1) { # within season mortality
      proj_NAA[,,y,seas + 1,1:n_ages,] = pstep_NAA
      proj_NAA0[,,y,seas + 1,1:n_ages,] = pstep_NAA0

      # numbers at age innovation at the season boundary, after survival and movement as the fit applies it
      if(!is.null(naa_devs)) {
        proj_NAA[,,y,seas + 1,,] = proj_NAA[,,y,seas + 1,,] * naa_devs[,,y,seas + 1,,]
        proj_NAA0[,,y,seas + 1,,] = proj_NAA0[,,y,seas + 1,,] * naa_devs[,,y,seas + 1,,]
      }
    } else { # age advancement
      # age advancement and enter into first season of next year
      proj_NAA[,,y + 1,1,2:n_ages,] = pstep_NAA[,,1:(n_ages - 1),] # Exponential mortality for individuals not in plus group
      proj_NAA[,,y + 1,1,n_ages,] = proj_NAA[,,y + 1,1,n_ages,] + pstep_NAA[,,n_ages,] # Acuumulate plus group
      proj_NAA0[,,y + 1,1,2:n_ages,] = pstep_NAA0[,,1:(n_ages - 1),] # Exponential mortality for individuals not in plus group
      proj_NAA0[,,y + 1,1,n_ages,] = proj_NAA0[,,y + 1,1,n_ages,] + pstep_NAA0[,,n_ages,] # Acuumulate plus group

      # numbers at age innovation at the year boundary, after the plus group accumulates as the fit applies it
      if(!is.null(naa_devs) && (y + 1) <= dim(naa_devs)[3]) {
        proj_NAA[,,y + 1,1,,] = proj_NAA[,,y + 1,1,,] * naa_devs[,,y + 1,1,,]
        proj_NAA0[,,y + 1,1,,] = proj_NAA0[,,y + 1,1,,] * naa_devs[,,y + 1,1,,]
      }
    }

    # Derive Biomass, with this year's recruits in it
    if(seas == spawn_seas) {
      biom <- compute_biom_y(
        y = y, # projection year
        seas = seas, # spawning season
        NAA = proj_NAA, # projected numbers at age, fished
        NAA0 = proj_NAA0, # projected numbers at age, unfished
        WAA = WAA,
        MatAA = MatAA,
        ZAA = proj_ZAA, # projected total mortality
        natmort = natmort,
        t_spawn = t_spawn,
        seasdur = seasdur,
        n_seas = n_seas,
        n_pop = n_pop,
        n_regions = n_regions,
        n_ages = n_ages,
        n_sexes = n_sexes,
        sgl_seas_spawning_movement = sgl_seas_spawning_movement,
        natal_region = natal_region,
        stray_rate = stray_rate,
        Movement = Movement,
        Mrate = Mrate,
        move_timing = move_timing,
        do_recruits_move = do_recruits_move,
        expm_nsub = expm_nsub,
        use_spawning_movement = use_spawning_movement,
        move_steps = move_steps,
        pool_pops = pool_pops
      )
      proj_SSB[,, y] <- biom$SSB_y
      proj_Dynamic_SSB0[,,y] <- biom$Dynamic_SSB0_y
      proj_eff_SSB[,y] <- biom$eff_SSB_y
      proj_Total_Biom[,,y] <- biom$Total_Biom_y
    } # calculate biomass


    # Season-integrated abundance for the spatial Baranov under continuous movement
    if(move_timing == 2) {
      proj_NAA_int <- array(0, dim = c(n_pop, n_regions, n_ages, n_sexes))
      for(p in 1:n_pop) {
        for(a in 1:n_ages) {
          for(s in 1:n_sexes) {
            proj_NAA_int[p,,a,s] <- integrate_seas_abundance(proj_NAA[p,,y,seas,a,s], proj_ZAA[p,,y,seas,a,s],
                                                             move_steps$Mrate[p,,,y,step_idx,a,s],
                                                             seasdur[seas], expm_nsub = expm_nsub, len = move_steps$len[step_idx])
          } # end s loop
        } # end a loop
      } # end p loop
    }

    # Derive Catches ----------------------------------------------------------
    for(p in 1:n_pop) {
      for(r in 1:n_regions) {
        for(f in 1:n_fish_fleets) {
          for(a in 1:n_ages) {
            for(s in 1:n_sexes) {
              if(move_timing == 2) {
                # Spatial Baranov, where fish redistribute among regions while dying, so catch uses the season-integrated abundance rather than N (1 - exp(-Z)) / Z
                proj_CAA[p,r,y,seas,a,s,f] <- proj_ret_FAA[p,r,y,seas,a,s,f] * proj_NAA_int[p,r,a,s]
                proj_DAA[p,r,y,seas,a,s,f] <- proj_disc_FAA[p,r,y,seas,a,s,f] * proj_NAA_int[p,r,a,s]
              } else {
                # Get catch and discards at age with Baranov's
                proj_CAA[p,r,y,seas,a,s,f] <- (proj_ret_FAA[p,r,y,seas,a,s,f] / proj_ZAA[p,r,y,seas,a,s]) *
                  proj_NAA[p,r,y,seas,a,s] * (1 - exp(-proj_ZAA[p,r,y,seas,a,s]))
                proj_DAA[p,r,y,seas,a,s,f] <- (proj_disc_FAA[p,r,y,seas,a,s,f] / proj_ZAA[p,r,y,seas,a,s]) *
                  proj_NAA[p,r,y,seas,a,s] * (1 - exp(-proj_ZAA[p,r,y,seas,a,s]))
              }
            } # end s loop
          } # end a loop

          # Get total catch
          proj_Catch[p,r,y,seas,f] <- sum(proj_CAA[p,r,y,seas,,,f] * WAA_fish[p,r,y,seas,,,f])

        } # end f loop
      } # end r loop
    } # end p loop

  } # end seas loop

  return(list(proj_NAA = proj_NAA,
              proj_NAA0 = proj_NAA0,
              proj_ZAA = proj_ZAA,
              proj_ret_FAA = proj_ret_FAA,
              proj_disc_FAA = proj_disc_FAA,
              proj_tot_FAA = proj_tot_FAA,
              proj_CAA = proj_CAA,
              proj_DAA = proj_DAA,
              proj_Catch = proj_Catch,
              proj_SSB = proj_SSB,
              proj_Dynamic_SSB0 = proj_Dynamic_SSB0,
              proj_eff_SSB = proj_eff_SSB,
              proj_Total_Biom = proj_Total_Biom))

} # end run_proj_year


#' Build a trial F matrix from the F per region being solved for
#'
#' Computes \code{F_base + F_reg * seas_profile}.
#'
#' @param F_reg F per region being solved for \code{[n_regions]}.
#' @param F_base,seas_profile F already fixed, and the split of \code{F_reg} across seasons
#'   \code{[n_regions x n_seas]}.
#' @return Total F \code{[n_regions x n_seas]}, for \code{run_proj_year}.
#' @keywords internal
#' @noRd
build_proj_F <- function(F_reg, F_base, seas_profile) {
  return(F_base + as.vector(F_reg) * seas_profile) # note that F_reg goes down columns, so F_reg[r] scales row r
} # end function


#' Catch by region and season at a trial F
#'
#' @param F_y Trial F \code{[n_regions x n_seas]}.
#' @param y Projection year.
#' @param state Named list of the projection arrays.
#' @param tmp_rec This year's recruitment, passed to \code{run_proj_year}.
#' @param proj_args Named list of the other \code{run_proj_year} arguments.
#' @return Catch in biomass \code{[n_regions x n_seas]}, summed over populations and fleets.
#' @keywords internal
#' @noRd
proj_catch_at_F <- function(F_y, y, state, tmp_rec, proj_args) {

  "[<-" <- RTMB::ADoverload("[<-") # keeps catch on the tape when solve_proj_F_catch tapes it

  tmp_yr <- do.call(run_proj_year, c(list(y = y, F_y = F_y, tmp_rec = tmp_rec), state, proj_args))

  catch_mat <- array(0, dim = c(proj_args$n_regions, proj_args$n_seas))
  for(r in 1:proj_args$n_regions) {
    for(seas in 1:proj_args$n_seas) {
      catch_mat[r,seas] <- sum(tmp_yr$proj_Catch[,r,y,seas,])
    } # end seas loop
  } # end r loop

  return(catch_mat)

} # end function


#' Catch by region for the season (or year) a target is set on
#'
#' @param catch_mat Catch \code{[n_regions x n_seas]}.
#' @param target_seas Season the target applies to, or \code{NULL} for an annual target
#'   (summed across seasons).
#' @return Catch by region \code{[n_regions]}.
#' @keywords internal
#' @noRd
proj_target_catch <- function(catch_mat, target_seas) {
  if(is.null(target_seas)) return(rowSums(catch_mat))
  return(catch_mat[, target_seas])
} # end function


#' Newton solve of log F against log catch targets
#'
#' Used by \code{solve_proj_F_catch} and \code{catch_to_F_om}. Targets that cannot be
#' reached at the F bound are left at the bound. The rest take Newton steps from
#' \code{theta_start}, each halved until the largest miss gets smaller.
#'
#' @param log_catch_tape Tape from \code{RTMB::MakeTape} that returns log catch from log F.
#' @param theta_start Starting log F.
#' @param log_target Log catch targets.
#' @param theta_max Log of the upper bound on F.
#' @param catch_tol Largest miss in log catch accepted.
#' @param catch_max_iter Maximum number of Newton steps.
#'
#' @return A named list with \code{theta} (solved log F) and \code{capped_pos} (targets
#'   left at \code{theta_max} because they cannot be reached).
#' @keywords internal
#' @noRd
solve_log_catch_newton <- function(log_catch_tape, theta_start, log_target, theta_max, catch_tol, catch_max_iter) {

  n_cells <- length(log_target)

  # under an active outer tape the tape returns AD constants, so its values are read off
  log_catch <- function(theta) ad_value(log_catch_tape(theta))
  log_catch_jacobian <- function(theta) ad_value(log_catch_tape$jacobian(theta))

  # targets beyond what the F bound takes are capped there and the rest solve around them
  capped_pos <- which(log_catch(rep(theta_max, n_cells)) < log_target)
  solve_pos <- setdiff(seq_len(n_cells), capped_pos)

  # one step from the start that would land on the target if catch rose in proportion to F
  theta <- pmin(theta_start - (log_catch(theta_start) - log_target), theta_max)
  theta[!is.finite(theta)] <- theta_max # no catch at the start, so begin from the bound
  theta[capped_pos] <- theta_max

  # Newton steps on log F with the tape's exact Jacobian
  if(length(solve_pos) > 0) {

    miss <- (log_catch(theta) - log_target)[solve_pos] # log scale miss, a relative catch error
    for(i in seq_len(catch_max_iter)) {

      if(max(abs(miss)) <= catch_tol) break
      jac <- log_catch_jacobian(theta)[solve_pos, solve_pos, drop = FALSE]
      step <- solve(jac, miss)

      # halve the step until the largest miss shrinks
      for(h in 1:30) {
        theta_new <- theta
        theta_new[solve_pos] <- pmin(theta[solve_pos] - step, theta_max)
        miss_new <- (log_catch(theta_new) - log_target)[solve_pos]
        if(isTRUE(max(abs(miss_new)) < max(abs(miss)))) break
        step <- step / 2
      } # end h loop
      theta <- theta_new
      miss <- miss_new

    } # end i loop

  } # end if cells to solve

  return(list(theta = theta, capped_pos = capped_pos))

} # end solve_log_catch_newton


#' Solve the F per region that matches a catch target
#'
#' Finds the F per region that makes the realized catch match \code{target}. Regions are
#' solved together with \code{solve_log_catch_newton}, since movement links them.
#'
#' @param y Projection year.
#' @param target Catch targets \code{[n_regions]}, where 0 means no fishing.
#' @param seas_profile,F_base Split across seasons and F already fixed
#'   \code{[n_regions x n_seas]}, see \code{build_proj_F}.
#' @param target_seas Season of the target, or \code{NULL}, see \code{proj_target_catch}.
#' @param state,tmp_rec,proj_args Projection arrays, recruitment and inputs.
#' @param f_start Starting F \code{[n_regions]}, normally the previous year's F.
#' @param catch_f_max,catch_tol,catch_max_iter Solver settings, as in
#'   \code{\link{Do_Population_Projection}}.
#' @param label What is being solved, for warning messages.
#'
#' @return A named list with \code{F_reg} (solved F per region), \code{resid} (relative
#'   miss on each target), \code{capped} (regions left at the F bound) and
#'   \code{log_catch_tape} (the tape used in the solve, or \code{NULL} when no region was
#'   solved).
#' @keywords internal
#' @noRd
solve_proj_F_catch <- function(y, target, seas_profile, F_base, target_seas,
                               state, tmp_rec, proj_args, f_start,
                               catch_f_max, catch_tol, catch_max_iter, label) {

  n_regions <- proj_args$n_regions
  F_reg <- rep(0, n_regions)
  capped <- c()
  log_catch_tape <- NULL
  free <- which(target > 0) # a zero target is F = 0, not something to solve for

  if(length(free) > 0) {

    # log catch in the free regions as a function of their log F, other regions unfished
    log_catch_tape <- RTMB::MakeTape(function(theta) {
      "[<-" <- RTMB::ADoverload("[<-")
      F_trial <- F_reg
      F_trial[free] <- exp(theta)
      catch_mat <- proj_catch_at_F(build_proj_F(F_trial, F_base, seas_profile), y, state, tmp_rec, proj_args)
      log(proj_target_catch(catch_mat, target_seas)[free])
    }, rep(log(0.1), length(free)))

    # start from last year's F
    newton <- solve_log_catch_newton(log_catch_tape = log_catch_tape,
                                     theta_start = log(pmin(pmax(f_start[free], 1e-4), catch_f_max)),
                                     log_target = log(target[free]),
                                     theta_max = log(catch_f_max),
                                     catch_tol = catch_tol,
                                     catch_max_iter = catch_max_iter)
    F_reg[free] <- exp(newton$theta)
    capped <- free[newton$capped_pos]

    if(length(capped) > 0) {
      warning(paste0("Catch target for ", label, " is not reachable in region(s) ",
                     paste(capped, collapse = ", "), " at the F bound catch_f_max = ",
                     catch_f_max, ". F is capped there and the target is undershot."))
    }
  }

  # relative miss on the F being returned, read as a value even under an active tape
  realized_catch <- ad_value(proj_target_catch(proj_catch_at_F(build_proj_F(F_reg, F_base, seas_profile),
                                                     y, state, tmp_rec, proj_args), target_seas))
  resid <- rep(0, n_regions)
  pos <- target > 0
  resid[pos] <- (realized_catch[pos] - target[pos]) / target[pos]

  missed <- setdiff(which(pos & abs(resid) > max(catch_tol, 1e-4)), capped)
  if(length(missed) > 0) {
    warning(paste0("Catch target for ", label, " did not converge in region(s) ",
                   paste(missed, collapse = ", "), ". Largest relative catch error is ",
                   signif(max(abs(resid[missed])), 3), "."))
  }

  return(list(F_reg = F_reg, resid = resid, capped = capped, log_catch_tape = log_catch_tape))

} # end solve_proj_F_catch


#' Newton steps from a solved F, so that it moves with the estimates
#'
#' Takes two Newton steps from the F that \code{solve_proj_F_catch} found on plain numbers.
#' The steps do not change the value of F, but inside the model they give F the derivative
#' of the solve. Regions left at the F bound keep the solved F. Used by catch targets and
#' \code{F_constraint}.
#'
#' @param sol Output of \code{solve_proj_F_catch}.
#' @param y Projection year.
#' @param target Catch targets \code{[n_regions]} (0 where a region is not solved), as model
#'   quantities.
#' @param seas_profile,F_base,target_seas As in \code{solve_proj_F_catch}, as model
#'   quantities.
#' @param state,tmp_rec,proj_args Projection arrays, recruitment and inputs, as model
#'   quantities.
#'
#' @return Solved F per region \code{[n_regions]}.
#' @keywords internal
#' @noRd
refine_proj_F_catch <- function(sol, y, target, seas_profile, F_base, target_seas, state, tmp_rec, proj_args) {

  "[<-" <- RTMB::ADoverload("[<-")
  F_reg <- sol$F_reg
  free <- which(ad_value(target) > 0) # the regions the solver moved, in its own order
  keep <- which(!free %in% sol$capped) # not the ones left at the F bound
  if(length(keep) == 0) return(F_reg)

  theta <- log(sol$F_reg[free]) # log F, as the solver works in
  for(k in 1:2) {
    F_try <- F_reg
    F_try[free] <- exp(theta)
    catch_mat <- proj_catch_at_F(build_proj_F(F_try, F_base, seas_profile), y, state, tmp_rec, proj_args)
    resid <- (log(proj_target_catch(catch_mat, target_seas)) - log(target))[free][keep]
    jacobian <- ad_value(sol$log_catch_tape$jacobian(ad_value(theta)))[keep, keep, drop = FALSE] # d log catch / d log F
    theta[keep] <- theta[keep] - as.vector(solve(jacobian) %*% resid)
  } # end k loop
  F_reg[free] <- exp(theta)

  return(F_reg)

} # end refine_proj_F_catch


#' Solve a projection year's F against its catch target
#'
#' Solves the year with \code{solve_proj_F_catch}, once for an annual target, or one season
#' at a time for seasonal targets (with the F of earlier seasons kept fixed).
#'
#' @param y Projection year.
#' @param target Catch targets, \code{[n_regions]} for annual targets or
#'   \code{[n_regions x n_seas]} for seasonal targets.
#' @param seasonal Whether targets are seasonal.
#' @param seas_share Split of annual F across seasons in the terminal year
#'   \code{[n_regions x n_seas]}, used for annual targets.
#' @param f_start Previous year's F \code{[n_regions x n_seas]}, used as starting values.
#' @param state,tmp_rec,proj_args Projection arrays, recruitment and inputs.
#' @param catch_f_max,catch_tol,catch_max_iter Solver settings, as in
#'   \code{\link{Do_Population_Projection}}.
#'
#' @return A named list with \code{F_y} \code{[n_regions x n_seas]} and \code{resid}
#'   (dimensioned as \code{target}).
#' @keywords internal
#' @noRd
solve_proj_year_F <- function(y, target, seasonal, seas_share, f_start,
                              state, tmp_rec, proj_args,
                              catch_f_max, catch_tol, catch_max_iter) {

  "[<-" <- RTMB::ADoverload("[<-")
  n_regions <- proj_args$n_regions
  n_seas <- proj_args$n_seas
  F_base <- array(0, dim = c(n_regions, n_seas))

  # the solve runs on plain numbers; inside the model the newton steps after it give F its derivative. each
  # copy is read here, since an argument is read where first used, and a read inside the solve's own recording fails
  state_values <- ad_value(state)
  tmp_rec_values <- ad_value(tmp_rec)
  proj_args_values <- ad_value(proj_args)
  f_start_values <- ad_value(f_start)
  target_values <- ad_value(target)
  seas_share_values <- ad_value(seas_share)

  # one annual F per region, split across seasons at the end by the terminal year's shares
  if(!seasonal) {
    sol <- solve_proj_F_catch(
      y = y,
      target = target_values,
      seas_profile = seas_share_values,
      F_base = F_base,
      target_seas = NULL,
      state = state_values,
      tmp_rec = tmp_rec_values,
      proj_args = proj_args_values,
      f_start = rowSums(f_start_values),
      catch_f_max = catch_f_max,
      catch_tol = catch_tol,
      catch_max_iter = catch_max_iter,
      label = paste0("projection year ", y)
    )
    F_reg <- refine_proj_F_catch(sol = sol, y = y, target = target, seas_profile = seas_share, F_base = F_base,
                                 target_seas = NULL, state = state, tmp_rec = tmp_rec, proj_args = proj_args)
    return(list(F_y = build_proj_F(F_reg, F_base, seas_share), resid = sol$resid))
  }

  # Seasonal targets
  resid <- array(0, dim = c(n_regions, n_seas))
  for(seas in 1:n_seas) {
    seas_profile <- array(0, dim = c(n_regions, n_seas))
    seas_profile[,seas] <- 1 # this season's value is just this season's F
    F_base_values <- ad_value(F_base)
    sol <- solve_proj_F_catch(
      y = y,
      target = target_values[,seas],
      seas_profile = seas_profile,
      F_base = F_base_values,
      target_seas = seas,
      state = state_values,
      tmp_rec = tmp_rec_values,
      proj_args = proj_args_values,
      f_start = f_start_values[,seas],
      catch_f_max = catch_f_max,
      catch_tol = catch_tol,
      catch_max_iter = catch_max_iter,
      label = paste0("projection year ", y, ", season ", seas)
    )
    # settled, and passed into the next season's solve; the steps read the earlier seasons' F as the model has them
    F_base[,seas] <- refine_proj_F_catch(sol = sol, y = y, target = target[,seas], seas_profile = seas_profile, F_base = F_base,
                                         target_seas = seas, state = state, tmp_rec = tmp_rec, proj_args = proj_args)
    resid[,seas] <- sol$resid
  } # end seas loop

  return(list(F_y = F_base, resid = resid))

} # end solve_proj_year_F
