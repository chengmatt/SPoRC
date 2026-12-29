# Stage 1 of 3: model setup
#
# Recruitment inputs, which are the stock recruit model, steepness, recruitment and initial age deviations, and the
# spatial, seasonal and sex apportionment of recruits. Setup_Mod_Rec estimates, Setup_Sim_Rec simulates.

#' Set up recruitment dynamics for the operating model
#'
#' Sets up the stock-recruitment relationship, unfished recruitment, steepness, sex ratio,
#' recruitment and initial age deviations, seasonal apportionment of recruitment, spawn
#' timing and the initial age structure for simulation. Call after
#' \code{\link{Setup_Sim_Dim}}.
#'
#' @param sim_list Simulation list from \code{\link{Setup_Sim_Dim}}.
#' @param do_recruits_move Whether recruits move (default = \code{0}). Options:
#'   \itemize{
#'     \item \code{0}: Movement starts at age 2
#'     \item \code{1}: Movement starts at age 1 (recruits move)
#'   }
#' @param sexratio_input Proportion of recruits by sex
#'   \code{[n_pop x n_regions x n_yrs x n_sexes x n_sims]} (default = \code{1} for one sex,
#'   \code{0.5} for each of two sexes).
#' @param R0_input Unfished recruitment \code{[n_pop x n_regions x n_yrs x n_sims]}
#'   (default = \code{15}).
#' @param rinit_input Equilibrium recruitment used for the initial age structure
#'   \code{[n_pop x n_regions x n_sims]} (default = \code{15}). Only used when
#'   \code{use_rinit = 1}.
#' @param h_input Steepness \code{[n_pop x n_regions x n_yrs x n_sims]}, between 0.2 and 1
#'   (default = \code{0.8}).
#' @param stray_rate_input Proportion of fish straying from their natal region at spawning
#'   \code{[n_pop x n_yrs x n_sims]} (default = \code{0}).
#' @param sgl_seas_spawning_movement_input Spawning movement
#'   \code{[n_pop x n_regions x n_regions x n_yrs x n_ages x n_sexes x n_sims]}, where the
#'   proportions leaving a region sum to one over the regions they arrive in
#'   (default = \code{NULL}, complete natal homing). Used when \code{use_spawning_movement}
#'   turns it on.
#' @param use_spawning_movement Whether \code{sgl_seas_spawning_movement_input} is applied
#'   when spawning biomass is counted, with more than one population (default = \code{NULL},
#'   on in a single-season model and off in a seasonal one). \code{1} or \code{TRUE} applies
#'   it in \code{spawn_seas}, \code{0} or \code{FALSE} turns it off. Same options as in
#'   \code{\link{Setup_Mod_Rec}}.
#' @param ln_sigmaR Recruitment standard deviation on the log scale
#'   \code{[2 x n_pop x n_regions]} (default = \code{log(1)}). Index 1 is the early period
#'   (also used for the initial age deviations) and index 2 the late period. Note that
#'   \code{\link{Setup_Sim_DSEM}} replaces these values when recruitment is linked in the
#'   DSEM.
#' @param rec_seas_prop_input Proportion of annual recruitment entering in each season
#'   \code{[n_pop x n_seas x n_sims]}, or by year \code{[n_pop x n_yrs x n_seas x n_sims]},
#'   summing to one over seasons (default = all in season 1). Must be zero before
#'   \code{spawn_seas} when \code{rec_lag = 0}.
#' @param recruitment_opt Recruitment model (default = \code{"bh_rec"}). Options:
#'   \itemize{
#'     \item \code{"mean_rec"} (\code{0}): Mean recruitment, no stock-recruitment
#'       relationship
#'     \item \code{"bh_rec"} (\code{1}): Beverton-Holt
#'     \item \code{"ricker_rec"} (\code{2}): Ricker
#'     \item \code{"resample_from_input"} (\code{999}): Uses \code{Rec_input} for the years
#'       it covers and resamples later years from it with replacement, which keeps the
#'       covariance of recruitment among regions
#'   }
#' @param rec_dd Recruitment density dependence (default = \code{"global"}). Options:
#'   \itemize{
#'     \item \code{"local"} (\code{0}): Region-specific, or by population when
#'       \code{n_pop > 1}
#'     \item \code{"global"} (\code{1}): Shared across regions, and across populations when
#'       \code{n_pop > 1}. Each population's proportion of the recruits is its proportion of
#'       \code{R0_input}
#'   }
#'   Must be given when \code{n_pop > 1} and there is a curve.
#' @param init_dd Density dependence for the initial age structure, same options as
#'   \code{rec_dd} (default = \code{"global"}).
#' @param use_rinit Whether \code{rinit_input} is used for the initial age structure instead
#'   of \code{R0_input} (default = \code{0}). Options: \code{0} (no) or \code{1} (yes).
#' @param init_age_strc How the equilibrium initial age structure is solved
#'   (default = \code{2}). Options:
#'   \itemize{
#'     \item \code{"iterative"} (\code{0}): Iterates forward to approximate equilibrium
#'     \item \code{"scalar_no_move"} (\code{1}): Scalar geometric series, no movement
#'     \item \code{"matrix"} (\code{2}): Matrix geometric series with movement
#'     \item \code{"scalar_plus_only"} (\code{3}): Movement below the plus group, scalar
#'       geometric series for the plus group
#'   }
#'   The older \code{"free"} (\code{4}) is still read, as \code{InitDevs_type = "free"}.
#' @param InitDevs_type How the initial abundance is set (default = \code{NULL}, which is
#'   \code{"free"} under \code{init_age_strc = "free"} and \code{"devs"} otherwise). Options:
#'   \itemize{
#'     \item \code{"equil"} (\code{0}): Strict equilibrium, no initial deviations. The same
#'       as passing zeros in \code{ln_InitDevs_input}, so that argument is not used
#'     \item \code{"devs"} (\code{1}): Log deviations from the equilibrium, drawn from the
#'       early \code{ln_sigmaR} unless \code{ln_InitDevs_input} is given
#'     \item \code{"free"} (\code{2}): No equilibrium. \code{ln_InitDevs_input} are the
#'       initial log numbers at age for ages 2 and older, split by sex ratio, and must be
#'       given
#'   }
#' @param InitDevs_ages Which ages get a drawn initial deviation under
#'   \code{InitDevs_type = "devs"} (default = \code{NULL}, which is \code{"all"}). Options:
#'   \itemize{
#'     \item \code{"all"}: All ages including the plus group
#'     \item \code{"no_plus"}: All ages except the plus group, which follows the equilibrium
#'     \item Integer vector of length \code{n_ages - 1}: Ages with the same value share the
#'       draw at the first of those ages, and \code{NA} fixes an age at zero
#'   }
#'   Note that the default differs from \code{\link{Setup_Mod_Rec}}, which leaves out the
#'   plus group. Not used when \code{ln_InitDevs_input} is given.
#' @param spawn_seas Season in which spawning occurs (default = \code{1}).
#' @param t_spawn Fraction of \code{spawn_seas} elapsed before spawning
#'   (default = \code{0}). \code{0} spawns before any mortality and \code{1} after all of
#'   it.
#' @param rec_lag Lag in years between spawning and recruitment (default = \code{1}).
#'   \code{0} gives age-0 recruitment from the same year's spawning biomass, so recruits can
#'   only enter in \code{spawn_seas} or later.
#' @param SR_ref_yr Year index whose biological inputs are used for unfished spawning
#'   biomass per recruit (default = \code{1}). Should match \code{SR_ref_yr} in
#'   \code{\link{Setup_Mod_Rec}}.
#' @param Rec_input Recruitment \code{[n_pop x n_regions x n_input_yrs x n_sims]}
#'   (default = \code{NULL}). Required under \code{recruitment_opt = "resample_from_input"}.
#' @param ln_InitDevs_input Initial age deviations on the log scale, either
#'   \code{[n_pop x n_regions x (n_ages - 1) x n_sims]} for one curve shared by sex or
#'   \code{[n_pop x n_regions x (n_ages - 1) x n_sexes x n_sims]} (default = \code{NULL},
#'   drawn). Pass zeros, or use \code{InitDevs_type = "equil"}, to start in equilibrium.
#' @param ln_RecDevs_input Recruitment deviations on the log scale
#'   \code{[n_pop x n_regions x n_input_yrs x n_sims]} (default = \code{NULL}, drawn). Used
#'   as given in the years they cover, with later years drawn as usual. Years covered by
#'   \code{Rec_input} use \code{Rec_input} instead.
#' @param InitDevs_sex_spec How initial age deviations are drawn across sexes when
#'   \code{ln_InitDevs_input} is \code{NULL} (default = \code{"est_shared_s"}). Options:
#'   \itemize{
#'     \item \code{"est_shared_s"}: One curve shared by all sexes
#'     \item \code{"est_all"}: One curve per sex (requires \code{n_sexes > 1})
#'   }
#' @param RecDevs_model Process error model for the recruitment deviations
#'   (default = \code{"iid"}). Options:
#'   \itemize{
#'     \item \code{"iid"} (\code{1}): Independent
#'     \item \code{"rw"} (\code{2}): Random walk
#'     \item \code{"ar1"} (\code{3}): AR1, with the first year drawn from the stationary
#'       distribution
#'   }
#'   Should match \code{RecDevs_model} in \code{\link{Setup_Mod_Rec}}.
#' @param RecDevs_rho AR1 correlation of the recruitment deviations
#'   \code{[n_pop x n_regions]}, inside (-1, 1) (default = \code{0}). Only used under
#'   \code{RecDevs_model = "ar1"}.
#' @param sigmaR_switch Year index where the recruitment deviations switch from the early to
#'   the late value of \code{ln_sigmaR} (default = \code{1}, the late value in every year).
#' @param rec_seas_prop_model Yearly deviations drawn on the seasonal proportions, as in
#'   \code{\link{Setup_Mod_Rec}} (default = \code{"none"}). They need
#'   \code{rec_seas_prop_input} without years. Options:
#'   \itemize{
#'     \item \code{"none"} (\code{1}): No deviations
#'     \item \code{"iid"} (\code{2}): Independent across years
#'     \item \code{"rw"} (\code{3}): Random walk, starting from zero
#'     \item \code{"ar1"} (\code{4}): First-order autoregressive
#'   }
#' @param sigma_rec_seas_prop Standard deviation of those deviations
#'   \code{[n_pop x (n_seas - 1)]}, or with \code{n_sims} as a last dimension, or one value for
#'   all (default = \code{0}).
#' @param rec_seas_prop_rho AR1 correlation of those deviations, natural scale, dimensioned as
#'   \code{sigma_rec_seas_prop} (default = \code{0}).
#' @param rec_seas_prop_devs_input Deviations
#'   \code{[n_pop x n_yrs x (n_seas - 1) x n_sims]} (default = \code{NULL}, zero). Used as they are
#'   in the conditioning years, and replaced by the drawn deviations after them.
#' @param rec_pop_prop_model Yearly deviations drawn on the population proportions, as in
#'   \code{\link{Setup_Mod_Rec}} (default = \code{"none"}). They need several populations
#'   under \code{rec_dd = "global"}, and the proportions they change are those of
#'   \code{R0_input}. Options:
#'   \itemize{
#'     \item \code{"none"} (\code{1}): No deviations
#'     \item \code{"iid"} (\code{2}): Independent across years
#'     \item \code{"rw"} (\code{3}): Random walk, starting from zero
#'     \item \code{"ar1"} (\code{4}): First-order autoregressive
#'   }
#' @param sigma_rec_pop_prop Standard deviation of those deviations \code{[n_pop - 1]}, or with
#'   \code{n_sims} as a last dimension, or one value for all (default = \code{0}).
#' @param rec_pop_prop_rho AR1 correlation of those deviations, natural scale, dimensioned as
#'   \code{sigma_rec_pop_prop} (default = \code{0}).
#' @param rec_pop_prop_devs_input Deviations \code{[(n_pop - 1) x n_yrs x n_sims]}
#'   (default = \code{NULL}, zero). Used as they are in the conditioning years, and replaced by
#'   the drawn deviations after them. Used in every year under
#'   \code{rec_pop_prop_model = "none"}.
#' @param rec_settle_frac Fraction of each season elapsed when its recruits settle
#'   \code{[n_pop x n_seas]} (default = \code{NULL}, the start of every season). See
#'   \code{\link{Setup_Mod_Rec}}.
#'
#' @return Updated \code{sim_list} with recruitment inputs. Character options are stored as
#'   integer codes.
#'
#' @export Setup_Sim_Rec
#' @family Simulation Setup
Setup_Sim_Rec <- function(
  sim_list,
  do_recruits_move = 0,
  sexratio_input = array(if(sim_list$n_sexes == 1) 1 else 0.5, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_sexes, sim_list$n_sims)),
  R0_input = array(15, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_sims)),
  rinit_input = array(15, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_sims)),
  h_input = array(0.8, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_sims)),
  stray_rate_input = array(0, dim = c(sim_list$n_pop, sim_list$n_yrs, sim_list$n_sims)),
  sgl_seas_spawning_movement_input = NULL,
  use_spawning_movement = NULL,
  ln_sigmaR = array(log(1), dim = c(2, sim_list$n_pop, sim_list$n_regions)),
  rec_seas_prop_input = {
    rec_seas_prop = array(0, dim = c(sim_list$n_pop, sim_list$n_seas, sim_list$n_sims))
    rec_seas_prop[, 1, ] <- 1
    rec_seas_prop
  },
  recruitment_opt = 'bh_rec',
  rec_dd = 'global',
  init_dd = 'global',
  use_rinit = 0,
  init_age_strc = 2,
  InitDevs_type = NULL,
  InitDevs_ages = NULL,
  spawn_seas = 1,
  t_spawn = 0,
  rec_lag = 1,
  SR_ref_yr = 1,
  Rec_input = NULL,
  ln_InitDevs_input = NULL,
  ln_RecDevs_input = NULL,
  InitDevs_sex_spec = "est_shared_s",
  RecDevs_model = "iid",
  RecDevs_rho = array(0, dim = c(sim_list$n_pop, sim_list$n_regions)),
  sigmaR_switch = 1,
  rec_seas_prop_model = "none",
  sigma_rec_seas_prop = 0,
  rec_seas_prop_rho = 0,
  rec_seas_prop_devs_input = NULL,
  rec_pop_prop_model = "none",
  sigma_rec_pop_prop = 0,
  rec_pop_prop_rho = 0,
  rec_pop_prop_devs_input = NULL,
  rec_settle_frac = NULL
) {

  # one curve over several populations has to be asked for, since most models have a curve for each
  if(sim_list$n_pop > 1) {
    has_curve <- recruitment_opt %in% c("bh_rec", "ricker_rec", 1, 2)
    if(missing(rec_dd) && has_curve) stop("With n_pop > 1, set rec_dd to 'local' (a curve for each population) or 'global' (one curve over all of them).")
    if(missing(rec_dd)) rec_dd <- "local"
  }
  if(rec_lag < 0) stop("rec_lag cannot be negative!")

  # one curve has one steepness, and strays between its populations change nothing
  if(sim_list$n_pop > 1 && rec_dd %in% c("global", 1) && recruitment_opt %in% c("bh_rec", "ricker_rec", 1, 2)) {
    if(any(sweep(h_input, 3:4, h_input[1,1,,]) != 0)) stop("rec_dd = 'global' has one stock-recruitment curve, so h_input must be the same for every population and region.")
    if(any(stray_rate_input != 0)) stop("rec_dd = 'global' already adds up the spawning biomass of every population, so stray_rate_input must be 0.")
  }

  # Convert character inputs to numeric codes
  recruitment_opt <- convert_to_numeric(recruitment_opt, list(mean_rec = 0, bh_rec = 1, ricker_rec = 2, resample_from_input = 999))
  rec_dd <- convert_to_numeric(rec_dd, list(local = 0, global = 1))
  init_dd <- convert_to_numeric(init_dd, list(local = 0, global = 1))
  init_age_strc <- convert_to_numeric(init_age_strc, list(iterative = 0, scalar_no_move = 1, matrix = 2, scalar_plus_only = 3, free = 4))

  check_sim_dimensions(
    sexratio_input,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_sexes = sim_list$n_sexes,
    n_sims = sim_list$n_sims,
    n_pop = sim_list$n_pop,
    what = "sexratio_input"
  )
  check_sim_dimensions(
    R0_input,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_sims = sim_list$n_sims,
    n_pop = sim_list$n_pop,
    what = "R0_input"
  )
  check_sim_dimensions(
    rinit_input,
    n_regions = sim_list$n_regions,
    n_sims = sim_list$n_sims,
    n_pop = sim_list$n_pop,
    what = "rinit_input"
  )
  check_sim_dimensions(
    h_input,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_sims  = sim_list$n_sims,
    n_pop = sim_list$n_pop,
    what = "h_input"
  )
  check_sim_dimensions(
    stray_rate_input,
    n_years = sim_list$n_yrs,
    n_sims  = sim_list$n_sims,
    n_pop = sim_list$n_pop,
    what = "stray_rate_input"
  )
  # seasonal proportions, the same in every year or given by year
  if(length(dim(rec_seas_prop_input)) == 4) {
    if(any(dim(rec_seas_prop_input) != c(sim_list$n_pop, sim_list$n_yrs, sim_list$n_seas, sim_list$n_sims))) {
      stop("Dimensions of rec_seas_prop_input by year are not correct. Should be n_pop, n_yrs, n_seas, n_sims")
    }
  } else {
    check_sim_dimensions(
      rec_seas_prop_input,
      n_seas = sim_list$n_seas,
      n_sims  = sim_list$n_sims,
      n_pop = sim_list$n_pop,
      what = "rec_seas_prop_input"
    )
  }
  if(!is.null(ln_InitDevs_input)) {
    check_sim_dimensions(
      ln_InitDevs_input,
      n_regions = sim_list$n_regions,
      n_ages = sim_list$n_ages,
      n_sexes = sim_list$n_sexes,
      n_sims = sim_list$n_sims,
      n_pop = sim_list$n_pop,
      what = "ln_InitDevs_input"
    )
    # one shared curve (no sex dimension) broadcasts across sexes
    if(length(dim(ln_InitDevs_input)) == 4) {
      tmp_init_input <- array(0, dim = c(dim(ln_InitDevs_input)[1:3], sim_list$n_sexes, sim_list$n_sims))
      for(s in 1:sim_list$n_sexes) {
        tmp_init_input[,,,s,] <- ln_InitDevs_input
      } # end s loop
      ln_InitDevs_input <- tmp_init_input
    }
  }

  # initial abundance, either equilibrium, deviations from it, or free numbers at age
  init_devs_options <- read_sim_init_devs_options(
    init_age_strc = init_age_strc,
    InitDevs_type = InitDevs_type,
    InitDevs_ages = InitDevs_ages,
    has_input = !is.null(ln_InitDevs_input),
    n_ages = sim_list$n_ages
  )
  init_age_strc <- init_devs_options$init_age_strc
  if(init_devs_options$InitDevs_type == "equil") { # starts in equilibrium, as zero deviations do
    ln_InitDevs_input <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_ages - 1, sim_list$n_sexes, sim_list$n_sims))
  }

  # age-0 recruits produced by this year's spawning cannot appear before spawn_seas in the same
  # year, since SSB and recruitment are not known yet at that point
  if(rec_lag == 0 && spawn_seas > 1 && any(rec_seas_prop_input[, seq_len(spawn_seas - 1), , drop = FALSE] != 0)) {
    stop("rec_lag = 0 requires rec_seas_prop_input to be zero in every season before spawn_seas (age-0 recruits can't predate the spawning event that produced them).")
  }

  # Recruitment options
  sim_list$do_recruits_move <- do_recruits_move
  if(sim_list$do_recruits_move == 0) sim_list$move_age <- 2 else sim_list$move_age <- 1 # what age to start movement of individuals

  if(recruitment_opt == 999) {
    if(is.null(Rec_input)) stop("Recruitment input is NULL, but future recruitment is specified to be resampled!")
    rec_input_yrs <- dim(Rec_input)[3] # get years from Rec_input
    tmp_Rec_input <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_sims))
    # loop through simulations to resample years
    for(i in 1:sim_list$n_sims) {
      tmp_Rec_input[,,1:rec_input_yrs,i] <- Rec_input[,,,i]
      resampled_years <- sample(1:rec_input_yrs, length(tmp_Rec_input[1,1,-c(1:rec_input_yrs),i]), TRUE)
      tmp_Rec_input[,,-c(1:rec_input_yrs),i] <- Rec_input[,,resampled_years,i]
    } # end i loop
    Rec_input <- tmp_Rec_input # overwrite
  } # resampling

  # Output recruitment stuff into environment
  sim_list$recruitment_opt <- recruitment_opt
  sim_list$rec_dd <- rec_dd
  sim_list$init_dd <- init_dd
  sim_list$h <- h_input
  sim_list$R0 <- R0_input
  sim_list$use_rinit <- use_rinit
  sim_list$rinit <- rinit_input
  sim_list$sexratio <- sexratio_input
  sim_list$rec_lag <- rec_lag
  # every input to unfished spawning biomass per recruit is taken at this year, matching
  # the estimation model's SR_ref_yr so a self test compares like with like
  if(length(SR_ref_yr) != 1 || SR_ref_yr < 1 || SR_ref_yr > sim_list$n_yrs) {
    stop("SR_ref_yr must be a single year index between 1 and ", sim_list$n_yrs, ".")
  }
  sim_list$SR_ref_yr <- as.integer(SR_ref_yr)
  sim_list$ln_sigmaR <- ln_sigmaR
  if(!is.numeric(sigmaR_switch) || length(sigmaR_switch) != 1 || sigmaR_switch < 1) stop("sigmaR_switch must be a single year index of 1 or more")
  sim_list$sigmaR_switch <- as.integer(sigmaR_switch)
  if(sigmaR_switch > 1) collect_message("Recruitment deviations switch from the early to the late ln_sigmaR at year: ", sigmaR_switch)
  RecDevs_model <- convert_to_name(RecDevs_model, list(iid = 1, rw = 2, ar1 = 3), "RecDevs_model") # name or code
  if(!RecDevs_model %in% c("iid", "rw", "ar1")) stop("RecDevs_model incorrectly specified. Must be one of 'iid', 'rw', or 'ar1'")
  sim_list$RecDevs_model <- match(RecDevs_model, c("iid", "rw", "ar1")) # 1 = iid, 2 = rw, 3 = ar1
  if(RecDevs_model == "ar1" && any(abs(RecDevs_rho) >= 1)) {
    stop("RecDevs_rho must be inside (-1, 1). An ar1 at 1 or beyond has no stationary variance, so year one of the series has nothing to be drawn from.")
  }
  sim_list$RecDevs_rho <- array(RecDevs_rho, dim = c(sim_list$n_pop, sim_list$n_regions))
  sim_list$t_spawn <- t_spawn
  sim_list$rec_seas_prop <- rec_seas_prop_input
  sim_list <- setup_sim_rec_seas_prop_devs(
    sim_list = sim_list,
    rec_seas_prop_model = rec_seas_prop_model,
    sigma_rec_seas_prop = sigma_rec_seas_prop,
    rec_seas_prop_rho = rec_seas_prop_rho,
    rec_seas_prop_devs_input = rec_seas_prop_devs_input
  )
  sim_list <- setup_sim_rec_pop_prop_devs(
    sim_list = sim_list,
    rec_pop_prop_model = rec_pop_prop_model,
    sigma_rec_pop_prop = sigma_rec_pop_prop,
    rec_pop_prop_rho = rec_pop_prop_rho,
    rec_pop_prop_devs_input = rec_pop_prop_devs_input
  )

  # when in the season recruits settle
  if(!is.null(rec_settle_frac)) {
    if(length(rec_settle_frac) != sim_list$n_pop * sim_list$n_seas || any(rec_settle_frac < 0) || any(rec_settle_frac >= 1)) {
      stop("rec_settle_frac must be [n_pop, n_seas], the fraction of each season elapsed when its recruits settle, at least 0 and below 1.")
    }
    rec_settle_frac <- array(rec_settle_frac, dim = c(sim_list$n_pop, sim_list$n_seas))
  }
  sim_list$rec_settle_frac <- rec_settle_frac
  sim_list$init_age_strc <- init_age_strc
  sim_list$init_devs_age_idx <- init_devs_options$age_idx # NULL draws every age
  if(!InitDevs_sex_spec %in% c("est_shared_s", "est_all")) stop("InitDevs_sex_spec must be est_shared_s or est_all")
  if(InitDevs_sex_spec == "est_all" && sim_list$n_sexes == 1) {
    stop("InitDevs_sex_spec = 'est_all' draws a curve per sex, so it needs n_sexes > 1 (with one sex, est_shared_s is the same thing)")
  }
  sim_list$InitDevs_sex_spec <- InitDevs_sex_spec
  sim_list$spawn_seas <- spawn_seas
  sim_list$stray_rate <- stray_rate_input

  # spawning movement, by default only with one season as in Setup_Mod_Rec
  if(is.null(use_spawning_movement)) use_spawning_movement <- as.numeric(sim_list$n_seas == 1 && sim_list$n_pop > 1)
  use_spawning_movement <- as.numeric(use_spawning_movement)
  if(length(use_spawning_movement) != 1 || !use_spawning_movement %in% c(0, 1)) stop("use_spawning_movement must be 0 or 1 (or TRUE / FALSE).")
  if(use_spawning_movement == 1 && sim_list$n_pop == 1) {
    stop("use_spawning_movement = 1 needs more than one population. With one population, rec_dd = 'global' sums spawning biomass over regions.")
  }
  sim_list$use_spawning_movement <- use_spawning_movement
  if(!is.null(sgl_seas_spawning_movement_input)) { # left NULL, Setup_sim_env fills in complete natal homing
    spawn_move_dim <- c(sim_list$n_pop, sim_list$n_regions, sim_list$n_regions, sim_list$n_yrs, sim_list$n_ages, sim_list$n_sexes, sim_list$n_sims)
    if(length(dim(sgl_seas_spawning_movement_input)) != 7 || any(dim(sgl_seas_spawning_movement_input) != spawn_move_dim)) {
      stop("sgl_seas_spawning_movement_input must be [n_pop, n_regions, n_regions, n_yrs, n_ages, n_sexes, n_sims] = [", paste(spawn_move_dim, collapse = ", "),
           "]; it is [", paste(dim(sgl_seas_spawning_movement_input), collapse = ", "), "].")
    }
    check_movement_rows(sgl_seas_spawning_movement_input, "sgl_seas_spawning_movement_input") # every region's fish spawn somewhere
    sim_list$sgl_seas_spawning_movement <- sgl_seas_spawning_movement_input
  }
  if(!is.null(Rec_input)) sim_list$Rec_input <- Rec_input
  if(!is.null(ln_InitDevs_input)) sim_list$ln_InitDevs_input <- ln_InitDevs_input
  if(!is.null(ln_RecDevs_input)) {
    rec_devs_dim <- c(sim_list$n_pop, sim_list$n_regions, sim_list$n_sims)
    if(length(dim(ln_RecDevs_input)) != 4 || any(dim(ln_RecDevs_input)[c(1, 2, 4)] != rec_devs_dim) || dim(ln_RecDevs_input)[3] > sim_list$n_yrs) {
      stop("ln_RecDevs_input must be [n_pop, n_regions, years, n_sims] = [", paste(rec_devs_dim[1:2], collapse = ", "),
           ", up to ", sim_list$n_yrs, ", ", rec_devs_dim[3], "]; it is [", paste(dim(ln_RecDevs_input), collapse = ", "), "].")
    }
    sim_list$ln_RecDevs_input <- ln_RecDevs_input
  }


  # the recruitment and initial age deviations follow bias_correct_pe, set in Setup_Sim_Dim, as the fit's do.
  # Setup_sim_env says what they are drawn at, since a dsem linking recruitment replaces ln_sigmaR after this

  return(sim_list)

} # end function

#' Map recruitment variability (sigmaR) parameters
#'
#' Builds the map for \code{ln_sigmaR} \code{[2 x n_pop x n_regions]}, where index 1 is the
#' initial period and index 2 the annual period. Non-natal regions of a population are
#' turned off when \code{rec_region_prop_spec = "no_dispersal"} and \code{n_pop > 1}.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param sigmaR_spec How \code{ln_sigmaR} is estimated. Options:
#'   \itemize{
#'     \item \code{"est_all"}: Estimated by period, population and region
#'     \item \code{"est_shared_r"}: Estimated by period and population, shared across
#'       regions
#'     \item \code{"est_shared_all"}: One value for everything
#'     \item \code{"fix_early_est_late"}: Initial period fixed, annual period estimated by
#'       population and region
#'     \item \code{"fix"}: All values fixed
#'   }
#'
#' @return Updated \code{input_list} with \code{$map$ln_sigmaR}.
#'
#' @keywords internal
do_sigmaR_mapping <- function(input_list, sigmaR_spec) {

  # get dimensions
  n_regions <- input_list$data$n_regions # number of regions
  n_pop <- input_list$data$n_pop # number of populations

  # Define valid sigmaR options
  valid_options <- c("est_all", "est_shared_r", "est_shared_all", "fix_early_est_late", "fix")

  # Checking to see if valid options
  if(!sigmaR_spec %in% valid_options) stop("Invalid sigmaR_spec. Must be one of: ", paste(valid_options, collapse = ", "))

  dims <- c(period = 2, pop = n_pop, region = n_regions)

  if(sigmaR_spec == 'fix') {
    input_list$map$ln_sigmaR <- factor(rep(NA, prod(dims)))
  } else if(sigmaR_spec == 'est_shared_all') {
    input_list$map$ln_sigmaR <- factor(rep(1, prod(dims)))
  } else {
    # "est_all" and "fix_early_est_late" resolve every period, population and
    # region; "est_shared_r" shares across regions within a period and population
    share_over <- if(sigmaR_spec == 'est_shared_r') "region" else character(0)
    map_sigmaR <- build_pe_map(dims, share_over = share_over)

    # a population confined to its natal region has no deviations elsewhere, so
    # those slots have no information and stay off
    if(isTRUE(input_list$data$rec_region_prop_spec == 1) && n_pop > 1) {
      for(p in 1:n_pop) {
        map_sigmaR[, p, -input_list$data$natal_region[p]] <- NA
      } # end p loop
    } # end if

    if(sigmaR_spec == 'fix_early_est_late') map_sigmaR[1,,] <- NA # fix early period, keep late period estimated
    input_list$map$ln_sigmaR <- factor(as.vector(map_sigmaR))
  }

  collect_message("Recruitment Variability is specified as: ", sigmaR_spec)

  return(input_list)

} # end function

#' Recruitment bias ramp by year
#'
#' Returns the bias correction factor \eqn{b_t} for each estimated recruitment deviation,
#' where the penalty is centered on \eqn{-b_t \sigma_R^2 / 2}. With no ramp, \eqn{b_t = 1}
#' in every year.
#'
#' @param do_rec_bias_ramp Whether the ramp is used, \code{0} (no) or \code{1} (yes).
#' @param bias_year The four breakpoints of the ramp, as indices of the recruitment
#'   deviations.
#' @param n_est_rec_devs Number of estimated recruitment deviations.
#' @param max_bias_ramp_fct Maximum bias correction, reached between the second and third
#'   breakpoints (default = \code{1}).
#'
#' @return Numeric vector of length \code{n_est_rec_devs}.
#'
#' @keywords internal
get_rec_bias_ramp <- function(do_rec_bias_ramp, bias_year, n_est_rec_devs, max_bias_ramp_fct = 1) {

  if(do_rec_bias_ramp == 0) return(rep(1, n_est_rec_devs)) # the full correction every year

  ramp_yrs <- 1:n_est_rec_devs
  bias_ramp <- rep(0, n_est_rec_devs)
  range1 <- which(ramp_yrs >= bias_year[1] & ramp_yrs < bias_year[2]) # ascending limb
  range2 <- which(ramp_yrs >= bias_year[2] & ramp_yrs < bias_year[3]) # full correction
  range3 <- which(ramp_yrs >= bias_year[3] & ramp_yrs < bias_year[4]) # descending limb
  if(length(range1) > 0) bias_ramp[range1] <- (ramp_yrs[range1] - bias_year[1]) / (bias_year[2] - bias_year[1])
  if(length(range2) > 0) bias_ramp[range2] <- 1
  if(length(range3) > 0) bias_ramp[range3] <- 1 - ((ramp_yrs[range3] - bias_year[3]) / (bias_year[4] - bias_year[3]))

  return(bias_ramp * max_bias_ramp_fct)

} # end function

#' Read the initial abundance options into the codes the model reads
#'
#' Reads \code{InitDevs_type}, \code{InitDevs_ages} and \code{Use_InitDevs_pen}, or the
#' older \code{equil_init_age_strc} and \code{init_age_devs_shared} when none of those three
#' are given. Both forms give the same codes: \code{init_age_strc} (\code{4} under
#' \code{"free"}), \code{equil_init_age_strc} (\code{0} no deviations, \code{1} all ages but
#' the plus group, \code{2} all ages, \code{3} shared ages, \code{4} all ages and no
#' penalty), \code{init_age_devs_shared} and \code{Use_InitDevs_pen}.
#'
#' @param init_age_strc,equil_init_age_strc Integer codes from \code{\link{Setup_Mod_Rec}}.
#' @param init_age_devs_shared,InitDevs_type,InitDevs_ages,Use_InitDevs_pen As given to
#'   \code{\link{Setup_Mod_Rec}}.
#' @param n_ages Number of ages, including the plus group.
#'
#' @return A list with \code{init_age_strc}, \code{equil_init_age_strc},
#'   \code{init_age_devs_shared} and \code{Use_InitDevs_pen}.
#'
#' @keywords internal
read_init_devs_options <- function(
  init_age_strc,
  equil_init_age_strc,
  init_age_devs_shared,
  InitDevs_type,
  InitDevs_ages,
  Use_InitDevs_pen,
  n_ages
) {

  # older scripts give none of the three, and are read as before
  if(is.null(InitDevs_type) && is.null(InitDevs_ages) && is.null(Use_InitDevs_pen)) {
    if(init_age_strc == 4 && equil_init_age_strc %in% c(0, 1)) {
      fixed_ages <- if(equil_init_age_strc == 0) "every initial age" else "the plus group"
      collect_message("init_age_strc = 'free' with equil_init_age_strc = ", equil_init_age_strc, " fixes ", fixed_ages,
                      " at one fish. InitDevs_type = 'free' estimates every age.")
    }
    return(list(
      init_age_strc = init_age_strc,
      equil_init_age_strc = equil_init_age_strc,
      init_age_devs_shared = init_age_devs_shared,
      Use_InitDevs_pen = as.numeric(equil_init_age_strc %in% c(1, 2, 3))
    ))
  }

  # the older arguments stay at their defaults alongside the new ones
  if(equil_init_age_strc != 1 || !is.null(init_age_devs_shared)) {
    stop("InitDevs_type, InitDevs_ages and Use_InitDevs_pen replace equil_init_age_strc and init_age_devs_shared. ",
         "Give one form or the other.")
  }

  # how the initial abundance is estimated. the older init_age_strc = 'free' is InitDevs_type = 'free'
  if(is.null(InitDevs_type)) InitDevs_type <- if(init_age_strc == 4) "free" else "devs"
  InitDevs_type <- convert_to_name(InitDevs_type, list(equil = 0, devs = 1, free = 2), "InitDevs_type")
  if(!(length(InitDevs_type) == 1 && InitDevs_type %in% c("equil", "devs", "free"))) {
    stop("InitDevs_type must be 'equil', 'devs' or 'free', but was: ", paste(InitDevs_type, collapse = ", "))
  }
  if(init_age_strc == 4 && InitDevs_type != "free") {
    stop("init_age_strc = 'free' is the older form of InitDevs_type = 'free', but InitDevs_type is '", InitDevs_type,
         "'. Set init_age_strc to an equilibrium method.")
  }

  # equilibrium, where nothing is estimated, so the ages and the penalty have nothing to act on
  if(InitDevs_type == "equil") {
    if(!is.null(InitDevs_ages) || isTRUE(Use_InitDevs_pen == 1)) {
      stop("InitDevs_type = 'equil' estimates no initial deviations, so InitDevs_ages and Use_InitDevs_pen are not used. Leave them at NULL.")
    }
    return(list(init_age_strc = init_age_strc, equil_init_age_strc = 0, init_age_devs_shared = NULL, Use_InitDevs_pen = 0))
  }

  # which ages, either every age, every age but the plus group, or shared ages
  if(is.null(InitDevs_ages)) InitDevs_ages <- if(InitDevs_type == "free") "all" else "no_plus"
  shared_ages <- !is.character(InitDevs_ages)
  if(!shared_ages && !(length(InitDevs_ages) == 1 && InitDevs_ages %in% c("all", "no_plus"))) {
    stop("InitDevs_ages must be 'all', 'no_plus', or an integer vector of length n_ages - 1 = ", n_ages - 1)
  }
  if(shared_ages) {
    if(length(InitDevs_ages) != n_ages - 1) {
      stop("InitDevs_ages must have length n_ages - 1 = ", n_ages - 1, " but has length ", length(InitDevs_ages))
    }
    shared_values <- InitDevs_ages[!is.na(InitDevs_ages)]
    if(length(shared_values) == 0 || any(shared_values < 1) || any(shared_values %% 1 != 0)) {
      stop("InitDevs_ages as shared ages must be positive integers, with NA for an age fixed at zero")
    }
  }

  # under 'free' the deviations are the numbers, so an age without one would be one fish
  if(InitDevs_type == "free" && identical(InitDevs_ages, "no_plus")) {
    stop("InitDevs_type = 'free' has no equilibrium for the plus group to follow, so InitDevs_ages = 'no_plus' would fix it at one fish. Use 'all' or shared ages.")
  }
  if(InitDevs_type == "free" && shared_ages && anyNA(InitDevs_ages)) {
    stop("InitDevs_type = 'free' has no equilibrium, so an NA in InitDevs_ages would fix that age at one fish. Give every age a parameter.")
  }

  # penalized as deviations under 'devs', and not under 'free' unless asked
  if(is.null(Use_InitDevs_pen)) Use_InitDevs_pen <- if(InitDevs_type == "devs") 1 else 0
  if(!(length(Use_InitDevs_pen) == 1 && Use_InitDevs_pen %in% c(0, 1))) stop("Use_InitDevs_pen must be 0 or 1")
  Use_InitDevs_pen <- as.numeric(Use_InitDevs_pen)

  # the code the model reads for these ages, with 4 for every age left unpenalized
  if(shared_ages) {
    equil_init_age_strc <- 3
  } else if(InitDevs_ages == "no_plus") {
    equil_init_age_strc <- 1
  } else if(Use_InitDevs_pen == 1) {
    equil_init_age_strc <- 2
  } else {
    equil_init_age_strc <- 4
  }

  return(list(
    init_age_strc = if(InitDevs_type == "free") 4 else init_age_strc,
    equil_init_age_strc = equil_init_age_strc,
    init_age_devs_shared = if(shared_ages) InitDevs_ages else NULL,
    Use_InitDevs_pen = Use_InitDevs_pen
  ))

} # end function

#' Read the operating model's initial abundance options
#'
#' Reads \code{InitDevs_type} and \code{InitDevs_ages} for \code{\link{Setup_Sim_Rec}}, or
#' the older \code{init_age_strc = "free"} when neither is given, which then draws every age
#' as before. Under \code{"devs"}, the ages are returned as an index into the drawn
#' deviations. Each age takes the draw at the position given, and \code{NA} is zero.
#'
#' @param init_age_strc Integer code from \code{\link{Setup_Sim_Rec}}.
#' @param InitDevs_type,InitDevs_ages As given to \code{\link{Setup_Sim_Rec}}.
#' @param has_input Whether \code{ln_InitDevs_input} was given.
#' @param n_ages Number of ages, including the plus group.
#'
#' @return A list with \code{init_age_strc} (\code{4} under \code{"free"}),
#'   \code{InitDevs_type}, and \code{age_idx} (\code{NULL} when every age is drawn).
#'
#' @keywords internal
read_sim_init_devs_options <- function(
  init_age_strc,
  InitDevs_type,
  InitDevs_ages,
  has_input,
  n_ages
) {

  # older scripts give neither, and every age is drawn as before
  if(is.null(InitDevs_type) && is.null(InitDevs_ages)) {
    if(init_age_strc == 4 && !has_input) {
      collect_message("init_age_strc = 'free' with no ln_InitDevs_input draws the initial log numbers at age around zero, ",
                      "about one fish at age. InitDevs_type = 'free' requires ln_InitDevs_input.")
    }
    return(list(init_age_strc = init_age_strc, InitDevs_type = if(init_age_strc == 4) "free" else "devs", age_idx = NULL))
  }

  # how the initial abundance is set. the older init_age_strc = 'free' is InitDevs_type = 'free'
  if(is.null(InitDevs_type)) InitDevs_type <- if(init_age_strc == 4) "free" else "devs"
  InitDevs_type <- convert_to_name(InitDevs_type, list(equil = 0, devs = 1, free = 2), "InitDevs_type")
  if(!(length(InitDevs_type) == 1 && InitDevs_type %in% c("equil", "devs", "free"))) {
    stop("InitDevs_type must be 'equil', 'devs' or 'free', but was: ", paste(InitDevs_type, collapse = ", "))
  }
  if(init_age_strc == 4 && InitDevs_type != "free") {
    stop("init_age_strc = 'free' is the older form of InitDevs_type = 'free', but InitDevs_type is '", InitDevs_type,
         "'. Set init_age_strc to an equilibrium method.")
  }

  # equilibrium and free numbers at age draw nothing, so the ages have nothing to act on
  if(InitDevs_type != "devs" && !is.null(InitDevs_ages)) {
    stop("InitDevs_ages sets which ages are drawn under InitDevs_type = 'devs', so it is not used under '", InitDevs_type, "'. Leave it at NULL.")
  }
  if(InitDevs_type == "equil") {
    if(has_input) stop("InitDevs_type = 'equil' starts at zero deviations, so ln_InitDevs_input is not used. Give one or the other.")
    return(list(init_age_strc = init_age_strc, InitDevs_type = "equil", age_idx = NULL))
  }
  if(InitDevs_type == "free") {
    if(!has_input) stop("InitDevs_type = 'free' takes the initial log numbers at age from ln_InitDevs_input, so it must be given.")
    return(list(init_age_strc = 4, InitDevs_type = "free", age_idx = NULL))
  }

  # which ages are drawn, either every age, every age but the plus group, or shared ages
  if(is.null(InitDevs_ages)) InitDevs_ages <- "all"
  if(has_input && !identical(InitDevs_ages, "all")) {
    stop("InitDevs_ages sets which ages are drawn, and ln_InitDevs_input is used as given. Give one or the other.")
  }
  shared_ages <- !is.character(InitDevs_ages)
  if(!shared_ages && !(length(InitDevs_ages) == 1 && InitDevs_ages %in% c("all", "no_plus"))) {
    stop("InitDevs_ages must be 'all', 'no_plus', or an integer vector of length n_ages - 1 = ", n_ages - 1)
  }
  if(identical(InitDevs_ages, "all")) return(list(init_age_strc = init_age_strc, InitDevs_type = "devs", age_idx = NULL))
  if(identical(InitDevs_ages, "no_plus")) {
    return(list(init_age_strc = init_age_strc, InitDevs_type = "devs", age_idx = c(seq_len(n_ages - 2), NA)))
  }
  if(length(InitDevs_ages) != n_ages - 1) {
    stop("InitDevs_ages must have length n_ages - 1 = ", n_ages - 1, " but has length ", length(InitDevs_ages))
  }
  shared_values <- InitDevs_ages[!is.na(InitDevs_ages)]
  if(length(shared_values) == 0 || any(shared_values < 1) || any(shared_values %% 1 != 0)) {
    stop("InitDevs_ages as shared ages must be positive integers, with NA for an age fixed at zero")
  }

  # each shared age takes the draw at the first age with its value, as the estimation model penalizes it there
  age_idx <- rep(NA, n_ages - 1)
  for(a in seq_len(n_ages - 1)) {
    if(!is.na(InitDevs_ages[a])) age_idx[a] <- match(InitDevs_ages[a], InitDevs_ages)
  } # end a loop

  return(list(init_age_strc = init_age_strc, InitDevs_type = "devs", age_idx = age_idx))

} # end function

#' Map initial age deviation parameters
#'
#' Builds the map for \code{ln_InitDevs}
#' \code{[n_pop x n_regions x (n_ages - 1) x n_sexes]}, the log-scale deviations from the
#' equilibrium initial age structure.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param InitDevs_spec How \code{ln_InitDevs} is estimated. Options:
#'   \itemize{
#'     \item \code{NULL}: Estimated by population and region. Not allowed when
#'       \code{rec_region_prop_spec = "no_dispersal"} and \code{n_pop > 1}
#'     \item \code{"est_shared_r"}: One set per population, shared across its regions
#'     \item \code{"est_shared_pop_r"}: One set shared across populations and regions
#'     \item \code{"fix"}: All deviations fixed at their starting values
#'   }
#'   When \code{rec_dd = "global"} and \code{n_regions > 1}, a value other than \code{NULL}
#'   must be \code{"est_shared_r"} or \code{"est_shared_pop_r"}. Under
#'   \code{equil_init_age_strc = 0} every deviation is fixed at zero, whatever the option.
#' @param rec_dd Recruitment density dependence from \code{\link{Setup_Mod_Rec}}.
#' @param init_age_devs_shared Integer vector of length \code{n_ages - 1}; ages with the
#'   same value share one parameter, and \code{NA} fixes an age. Read under
#'   \code{equil_init_age_strc = 3}.
#' @param InitDevs_sex_spec How initial age deviations are shared across sexes
#'   (default = \code{"est_shared_s"}). Options: \code{"est_shared_s"} (one curve for all
#'   sexes) or \code{"est_all"} (one curve per sex).
#'
#' @return Updated \code{input_list} with \code{$map$ln_InitDevs}. Starting values are set to
#'   zero for a plus group at equilibrium, for non-natal regions under \code{"no_dispersal"},
#'   and for every age under \code{equil_init_age_strc = 0}.
#'
#' @keywords internal
do_InitDevs_mapping <- function(input_list, InitDevs_spec, rec_dd, init_age_devs_shared, InitDevs_sex_spec = "est_shared_s") {

  # get dimensions
  n_regions <- input_list$data$n_regions # number of regions
  n_pop <- input_list$data$n_pop # number of populations
  n_sexes <- input_list$data$n_sexes # number of sexes

  # validate if stoch_shared_ages
  if(input_list$data$equil_init_age_strc == 3) {
    if(is.null(init_age_devs_shared)) stop("init_age_devs_shared is NULL, but equil_init_age_strc is stoch_shared_ages!")
    if(length(init_age_devs_shared) != (length(input_list$data$ages) - 1)) {
      stop("init_age_devs_shared must have length n_ages - 1 = ", length(input_list$data$ages) - 1, " but has length ", length(init_age_devs_shared))
    }
  }

  # sexes share one age curve or have their own. the code below works on one sex, so the sex dim is
  # taken off here and put back at the end
  if(!InitDevs_sex_spec %in% c("est_shared_s", "est_all")) stop("InitDevs_sex_spec must be est_shared_s or est_all")
  if(InitDevs_sex_spec == "est_all" && n_sexes == 1) {
    stop("InitDevs_sex_spec = 'est_all' estimates a curve per sex, so it requires n_sexes > 1 (with one sex, est_shared_s is the same thing)")
  }
  par_full <- input_list$par$ln_InitDevs
  input_list$par$ln_InitDevs <- array(par_full[,,,1], dim = dim(par_full)[1:3])

  # code 4 estimates the same cells as code 2 but penalizes none of them, so only the penalty tells
  # them apart
  est_all_ages <- input_list$data$equil_init_age_strc %in% c(2, 4)
  if(est_all_ages && isTRUE(input_list$data$use_rinit == 1)) {
    collect_message("use_rinit = 1 with a deviation estimated on every initial age: ln_rinit and the level of ln_InitDevs are separated only by the initial deviation penalty (ln_sigmaR[1]). Where the initial structure is known to be in equilibrium, map ln_InitDevs off at zero.")
  }
  if(input_list$data$equil_init_age_strc == 4) {
    all_ages_msg <- "Initial age deviations are estimated for all ages including the plus group, and none of them are penalized."
  } else {
    all_ages_msg <- "Initial age deviations are stochastic and estimated for all ages, including the plus group"
  }

  # Initial age deviations (stochastic for all ages, including plus group)
  if(!is.null(InitDevs_spec)) {

    # Validate options
    if(!is.null(rec_dd) && rec_dd == 'global' && !InitDevs_spec %in% c("est_shared_r", "est_shared_pop_r") && n_regions > 1) {
      stop("Please specify a valid initial age deviations option for global recruitment density dependence (should be est_shared_r or est_shared_pop_r)!")
    }

    if(!InitDevs_spec %in% c("est_shared_pop_r", "est_shared_r", "fix")) {
      stop("Please specify a valid initial deviations option. These include: fix, est_shared_r, est_shared_pop_r. Conversely, leave at NULL to estimate all initial deviations.")
    } else if(input_list$data$equil_init_age_strc != 0) {
      collect_message("Initial Deviations is stochastic and specified as: ", InitDevs_spec)
    }

    # set up mapping for initial age deviations
    map_InitDevs <- input_list$par$ln_InitDevs

    # Fix all initial deviations
    if(InitDevs_spec == "fix") input_list$map$ln_InitDevs <- factor(rep(NA, prod(dim(map_InitDevs))))

    # Share across regions and populations
    if(InitDevs_spec == 'est_shared_pop_r') {

      # share parameters, but no stochastic deviations on plus group
      if(input_list$data$equil_init_age_strc == 1) {

        # get indices
        n_ages <- dim(input_list$par$ln_InitDevs)[3] - 1
        # each populaiton and reigon has the same indices
        map_InitDevs[,,-dim(input_list$par$ln_InitDevs)[3]] <- rep(1:n_ages, each = n_regions * n_pop)
        map_InitDevs[,,dim(input_list$par$ln_InitDevs)[3]] <- NA  # NA for plus group
        input_list$par$ln_InitDevs[,,dim(input_list$par$ln_InitDevs)[3]] <- 0
        collect_message("Initial Age Deviations is stochastic for all ages, but the plus group follows equilibrium calculations.")
      }

      # share parameters across regions, with deviations on the plus group as well
      if(est_all_ages) {

        # get indices
        n_ages_all <- dim(input_list$par$ln_InitDevs)[3]
        map_InitDevs[] <- rep(1:n_ages_all, each = n_regions * n_pop)

        collect_message(all_ages_msg)
      }

      # share parameters across regions, with stochastic deviations on user defined ages
      if(input_list$data$equil_init_age_strc == 3) {
        # get indices
        for(p in 1:n_pop) {
          for(r in 1:n_regions) {
            map_InitDevs[p, r, ] <- init_age_devs_shared
          } # end r loop
        } # end p loop
        collect_message("Initial age deviations are stochastic for user-defined age sharing structure.")
      }

      input_list$map$ln_InitDevs <- factor(map_InitDevs) # input into map
    }

    # Share across regions and estimate for each population
    if(InitDevs_spec == "est_shared_r") {

      # share parameters, but no stochastic deviations on plus group
      if(input_list$data$equil_init_age_strc == 1) {

        # get indices
        n_ages <- dim(input_list$par$ln_InitDevs)[3] - 1
        n_region <- dim(input_list$par$ln_InitDevs)[2]

        for(p in 1:n_pop) {
          age_indices <- (1:n_ages) + (p - 1) * n_ages # get age indices
          # each region gets the same index for a given age (repeat each index across regions)
          map_InitDevs[p,,-dim(input_list$par$ln_InitDevs)[3]] <- matrix(rep(age_indices, each = n_region), nrow = n_region)
          map_InitDevs[p,,dim(input_list$par$ln_InitDevs)[3]] <- NA  # NA for plus group
          input_list$par$ln_InitDevs[p,,dim(input_list$par$ln_InitDevs)[3]] <- 0
        } # end p loop

        collect_message("Initial Age Deviations is stochastic for all ages, but the plus group follows equilibrium calculations.")
      }

      # share parameters across regions, with deviations on the plus group as well
      if(est_all_ages) {

        # get indices
        n_ages_all <- dim(input_list$par$ln_InitDevs)[3]
        n_region <- dim(input_list$par$ln_InitDevs)[2]

        for(p in 1:n_pop) {
          age_indices <- (1:n_ages_all) + (p - 1) * n_ages_all
          # each region gets the same index for a given age (repeat each index across regions)
          map_InitDevs[p,,] <- matrix(rep(age_indices, each = n_region), nrow = n_region)
        } # end p loop

        collect_message(all_ages_msg)
      }

      # Share parameters across used-defined ages
      if(input_list$data$equil_init_age_strc == 3) {
        for(p in 1:n_pop) {
          pop_offset <- (p - 1) * max(init_age_devs_shared, na.rm = TRUE)
          for(r in 1:n_regions) {
            map_InitDevs[p, r, ] <- ifelse(is.na(init_age_devs_shared), NA, init_age_devs_shared + pop_offset)
          } # end r loop
        } # end p loop
        collect_message("Initial age deviations are stochastic for user-defined age sharing structure.")
      }

      input_list$map$ln_InitDevs <- factor(map_InitDevs) # input into map
    } # end if

  } else { # If NULL, then estimating age deviations across all dimensions

    if(n_pop > 1 && input_list$data$rec_region_prop_spec == 1) {
      stop("Can't estimate initial age deviations for all populations and regions if no recruitment dispersal is occuring within a given region! Please specify est_shared_r or est_shared_pop_r instead!")
    }

    map_InitDevs <- input_list$par$ln_InitDevs # set up mapping for initial age deviations

    if(input_list$data$equil_init_age_strc == 1) { # estimating all deviations across all dimensions, except for plus group
      # don't estimate plus group
      map_InitDevs[,,-dim(input_list$par$ln_InitDevs)[3]] <- seq_along(map_InitDevs[,,-dim(input_list$par$ln_InitDevs)[3]])
      map_InitDevs[,,dim(input_list$par$ln_InitDevs)[3]] <- NA # NA for plus group
      input_list$par$ln_InitDevs[,,dim(input_list$par$ln_InitDevs)[3]] <- 0 # reset plus group starting value to 0
      input_list$map$ln_InitDevs <- factor(map_InitDevs) # input into map
      collect_message("Initial Age Deviations is stochastic for all ages, but the plus group follows equilibrium calculations.")
    }

    # Plus group and estimating deviations for all dimensions
    if(est_all_ages) {
      input_list$map$ln_InitDevs <- factor(seq_along(map_InitDevs)) # input into map
      collect_message(all_ages_msg)
    }

    # User-defined age sharing, estimated independently across all pops and regions
    if(input_list$data$equil_init_age_strc == 3) {
      max_age_idx <- max(init_age_devs_shared, na.rm = TRUE)
      for(p in 1:n_pop) {
        for(r in 1:n_regions) {
          pr_offset <- ((p - 1) * n_regions + (r - 1)) * max_age_idx
          map_InitDevs[p, r, ] <- ifelse(is.na(init_age_devs_shared), NA, init_age_devs_shared + pr_offset)
        } # end r loop
      } # end p loop
      input_list$map$ln_InitDevs <- factor(map_InitDevs)
      collect_message("Initial Age Deviations estimated independently per pop/region with user-defined age sharing structure.")
    }


  }

  # Initial age deviations (equilibrium). this comes after the sharing options, which would otherwise
  # map the zero starting values to one shared parameter
  if(input_list$data$equil_init_age_strc == 0) {
    # override starting values if previously specified
    input_list$par$ln_InitDevs <- array(0, dim = c(n_pop, n_regions, length(input_list$data$ages) - 1))
    input_list$map$ln_InitDevs <- factor(rep(NA, length(input_list$par$ln_InitDevs))) # set mapping
    collect_message("Initial Age Structure is specified to be in equilibrium. No initial age deviations are estimated.")
  }

  # When no_dispersal, non-natal regions have no recruitment so their
  # deviations are structurally zero. Fix them regardless of InitDevs_spec.
  if(input_list$data$rec_region_prop_spec == 1 && n_pop > 1) {

    # extract mapping
    map_tmp <- as.integer(input_list$map$ln_InitDevs)
    dim(map_tmp) <- dim(input_list$par$ln_InitDevs)

    for(p in seq_len(n_pop)) {
      for(r in seq_len(n_regions)) {
        if(r != input_list$data$natal_region[p]) {
          input_list$par$ln_InitDevs[p, r, ] <- 0  # fix starting value
          map_tmp[p, r, ] <- NA                     # turn off estimation
        }
      } # end r loop
    } # end p loop

    # Re-index non-NA values sequentially (1, 2, 3, ...)
    non_na <- !is.na(map_tmp)
    map_tmp[non_na] <- as.integer(factor(map_tmp[non_na]))
    input_list$map$ln_InitDevs <- factor(map_tmp)
    collect_message("No dispersal: initial age deviations for non-natal regions fixed to 0 and not estimated.")
  }

  # reattach the sex dim. est_shared_s repeats the single-sex factor levels so every sex reads one
  # parameter set, est_all offsets them. init_devs_pen_use flags one penalized copy per parameter
  map3 <- as.integer(input_list$map$ln_InitDevs)
  dim(map3) <- dim(input_list$par$ln_InitDevs)
  par3 <- input_list$par$ln_InitDevs
  n_sexes_id <- n_sexes
  dims4 <- c(dim(par3), n_sexes_id)

  map4 <- array(NA, dim = dims4)
  par4 <- array(0, dim = dims4)
  pen_use <- array(0, dim = dims4)
  n_free <- if(all(is.na(map3))) 0 else max(map3, na.rm = TRUE)
  for(s in 1:n_sexes_id) {
    if(InitDevs_sex_spec == "est_shared_s" || s == 1) {
      map4[,,,s] <- map3
    } else {
      map4[,,,s] <- map3 + (s - 1) * n_free
    }
    # under sharing every sex reads sex 1's slice, so starting values mirror it too
    par4[,,,s] <- if(InitDevs_sex_spec == "est_shared_s") par3 else array(par_full[,,,s], dim = dim(par3))
    par4[,,,s][is.na(map3)] <- par3[is.na(map3)] # fixed cells hold the (reset) single-sex value
    if(InitDevs_sex_spec == "est_all" || s == 1) pen_use[,,,s][!is.na(map3)] <- 1
  } # end s loop

  input_list$par$ln_InitDevs <- par4
  input_list$map$ln_InitDevs <- factor(map4)
  input_list$data$init_devs_pen_use <- pen_use
  if(InitDevs_sex_spec == "est_all") collect_message("Initial age deviations are sex-specific (one age curve per sex).")

  return(input_list)

} # end function

#' Map annual recruitment deviation parameters
#'
#' Builds the map for \code{ln_RecDevs} \code{[n_pop x n_regions x n_years]}, the log-scale
#' annual recruitment deviations. Non-natal regions are turned off when
#' \code{rec_region_prop_spec = "no_dispersal"} and \code{n_pop > 1}.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param RecDevs_spec How \code{ln_RecDevs} is estimated. Options:
#'   \itemize{
#'     \item \code{NULL}: Estimated by population and region. Not allowed when
#'       \code{rec_region_prop_spec = "no_dispersal"} and \code{n_pop > 1}
#'     \item \code{"est_shared_r"}: One series per population, shared across its regions
#'     \item \code{"est_shared_pop_r"}: One series shared across populations and regions
#'     \item \code{"fix"}: All deviations fixed at their starting values
#'   }
#'   When \code{rec_dd = "global"} and \code{n_regions > 1}, a value other than \code{NULL}
#'   must be \code{"est_shared_r"} or \code{"est_shared_pop_r"}.
#' @param rec_dd Recruitment density dependence from \code{\link{Setup_Mod_Rec}}.
#' @param dont_pen_recdev_first Number of leading years where recruitment deviations are
#'   estimated but not penalized (default = \code{0}).
#'
#' @return Updated \code{input_list} with \code{$map$ln_RecDevs}. Starting values are set to
#'   zero for non-natal regions under \code{"no_dispersal"}.
#'
#' @seealso \code{\link{do_InitDevs_mapping}}, which uses the same options.
#'
#' @keywords internal
do_RecDevs_mapping <- function(input_list, RecDevs_spec, rec_dd, dont_pen_recdev_first = 0) {

  # get dimensions
  n_regions <- input_list$data$n_regions # number of regions
  n_pop <- input_list$data$n_pop # number of populations

  map_RecDevs <- input_list$par$ln_RecDevs # set up mapping for recruitment deviations

  # Recruitment deviations
  if(!is.null(RecDevs_spec)) {

    # Validate options
    if(!is.null(rec_dd) && rec_dd == 'global' && !RecDevs_spec %in% c("est_shared_r", "est_shared_pop_r") && n_regions > 1) {
      stop("Please specify a valid recruitment deviations option for global recruitment density dependence (should be est_shared_r or est_shared_pop_r)!")
    }
    if(!RecDevs_spec %in% c("est_shared_pop_r", "est_shared_r", "fix")) {
      stop("Please specify a valid recruitment deviations option. These include: fix, est_shared_r, est_shared_pop_r. Conversely, leave at NULL to estimate all recruitment deviations.")
    }

    # Share across regions and estimate by population
    if(RecDevs_spec == "est_shared_r") {

      # get indices
      n_yrs <- dim(input_list$par$ln_RecDevs)[3]
      n_region <- dim(input_list$par$ln_RecDevs)[2]

      for(p in 1:n_pop) {
        yr_indices <- (1:n_yrs) + (p - 1) * n_yrs # get age indices
        # each region gets the same index for a given age (repeat each index across regions)
        map_RecDevs[p,,] <- matrix(rep(yr_indices, each = n_region), nrow = n_region)
      } # end p loop

      input_list$map$ln_RecDevs <- factor(map_RecDevs)
    } # end if

    # Share across regions and populations
    if(RecDevs_spec == 'est_shared_pop_r') {
      # get indices
      n_yrs <- dim(input_list$par$ln_RecDevs)[3]
      map_RecDevs[] <- rep(1:n_yrs, each = n_regions * n_pop)
      input_list$map$ln_RecDevs <- factor(map_RecDevs)
    }

    # Fix all recruitment deviations
    if(RecDevs_spec == "fix") input_list$map$ln_RecDevs <- factor(rep(NA, prod(dim(map_RecDevs))))

    # print message
    collect_message("Recruitment Deviations is specified as: ", RecDevs_spec)

  } else { # if NULL, estimating all dimensions

    if(n_pop > 1 && input_list$data$rec_region_prop_spec == 1) {
      stop("Can't estimate recruitment eviations for all populations and regions if no recruitment dispersal is occuring within a given region! Please specify est_shared_r or est_shared_pop_r instead!")
    }

    input_list$map$ln_RecDevs <- factor(seq_along(map_RecDevs)) # input into mapping
    collect_message("Recruitment Deviations is estimated for all dimensions")
  }

  # When no_dispersal, non-natal regions have no recruitment so their
  # deviations are structurally zero. Fix them regardless of RecDevs_spec.
  if(input_list$data$rec_region_prop_spec == 1 && n_pop > 1) {

    # extract mapping
    map_tmp <- as.integer(input_list$map$ln_RecDevs)
    dim(map_tmp) <- dim(input_list$par$ln_RecDevs)

    for(p in seq_len(n_pop)) {
      for(r in seq_len(n_regions)) {
        if(r != input_list$data$natal_region[p]) {
          input_list$par$ln_RecDevs[p, r, ] <- 0  # fix starting value
          map_tmp[p, r, ] <- NA                     # turn off estimation
        }
      } # end r loop
    } # end p loop

    # Re-index non-NA values sequentially (1, 2, 3, ...)
    non_na <- !is.na(map_tmp)
    map_tmp[non_na] <- as.integer(factor(map_tmp[non_na]))
    input_list$map$ln_RecDevs <- factor(map_tmp)
    collect_message("No dispersal: Recruitment deviations for non-natal regions fixed to 0 and not estimated.")
  }

  # mirror the deviation map into the data list so the recruitment penalty keys on the cells that
  # are estimated. a deviation mapped off by hand after setup is neither estimated nor penalized
  input_list$data$map_ln_RecDevs <- array(as.numeric(input_list$map$ln_RecDevs),
                                          dim = dim(input_list$par$ln_RecDevs))
  input_list$data$rec_dev_id <- input_list$data$map_ln_RecDevs # which deviations are shared, for the stock-recruitment penalty

  # the first years can belong to the initial condition rather than to the recruitment process.
  # dropping them from the mirror alone leaves them estimated but takes their penalty away
  n_dev_yrs <- dim(input_list$par$ln_RecDevs)[3]
  if(length(dont_pen_recdev_first) != 1 || is.na(dont_pen_recdev_first) || dont_pen_recdev_first %% 1 != 0 || dont_pen_recdev_first < 0) {
    stop("dont_pen_recdev_first is '", paste(dont_pen_recdev_first, collapse = ", "), "'. Give a whole number of ",
         "leading years to leave out of the recruitment penalty, or 0 to penalize every year.")
  }

  if(dont_pen_recdev_first >= n_dev_yrs) {
    stop("dont_pen_recdev_first is ", dont_pen_recdev_first, " but there are only ", n_dev_yrs,
         " years of recruitment deviations. Leaving every year out would leave the deviations with ",
         "no process error at all, so at least one year has to stay in the penalty.")
  }

  input_list$data$dont_pen_recdev_first <- as.integer(dont_pen_recdev_first)

  if(dont_pen_recdev_first > 0) {
    input_list$data$map_ln_RecDevs[,,seq_len(dont_pen_recdev_first)] <- NA
    collect_message("Recruitment deviations for the first ", dont_pen_recdev_first,
                    " year(s) are estimated but left out of the penalty, so they belong to the initial condition")
  }
  # do the initial age deviations too, so that deviations shared across regions
  # or sexes through the map split one penalty rather than being counted per cell
  if(!is.null(input_list$map$ln_InitDevs)) {
    input_list$data$map_ln_InitDevs <- array(as.numeric(input_list$map$ln_InitDevs),
                                             dim = dim(input_list$par$ln_InitDevs))
  }

  return(input_list)

} # end function

#' Map the AR1 correlation of recruitment deviations
#'
#' Builds the map for \code{RecDevs_rho} \code{[n_pop x n_regions]}. All values are turned
#' off unless \code{RecDevs_model = "ar1"}.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param RecDevs_rho_spec How \code{RecDevs_rho} is estimated. Options: \code{"est_all"},
#'   \code{"est_shared_pop"}, \code{"est_shared_r"}, \code{"est_shared_pop_r"} or
#'   \code{"fix"}.
#'
#' @return Updated \code{input_list} with \code{$map$RecDevs_rho}.
#'
#' @keywords internal
do_RecDevs_rho_mapping <- function(input_list, RecDevs_rho_spec) {

  dims <- c(pop = input_list$data$n_pop,
            region = input_list$data$n_regions)

  if(input_list$data$RecDevs_model != 3) { # only ar1 reads RecDevs_rho
    input_list$map$RecDevs_rho <- factor(rep(NA, prod(dims)))
  } else {
    input_list$map$RecDevs_rho <- build_shared_spec_map(
      dims = dims,
      spec = RecDevs_rho_spec,
      dim_abbrev = c(pop = "pop", r = "region")
    )
  }

  collect_message("RecDevs_rho is specified as: ", RecDevs_rho_spec)

  return(input_list)

} # end function

#' Map steepness parameters
#'
#' Builds the map for \code{steepness_h} \code{[n_pop x n_regions]} under a Beverton-Holt or
#' Ricker stock-recruitment relationship. All values are turned off under
#' \code{rec_model = "mean_rec"} unless \code{sr_penalty} is used.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param h_spec How \code{steepness_h} is estimated. Options:
#'   \itemize{
#'     \item \code{NULL}: Estimated by population when \code{n_pop > 1}, or by region when
#'       \code{n_pop = 1}
#'     \item \code{"est_shared_r"}: One value per population, shared across regions
#'     \item \code{"est_shared_pop_r"}: One value shared across populations and regions
#'     \item \code{"fix"}: All values fixed
#'   }
#'   \code{NULL} is not allowed under \code{rec_dd = "global"}.
#' @param rec_dd Recruitment density dependence from \code{\link{Setup_Mod_Rec}}.
#'
#' @return Updated \code{input_list} with \code{$map$steepness_h}.
#'
#' @keywords internal
do_h_mapping <- function(input_list, h_spec, rec_dd) {

  # get dimensions
  n_regions <- input_list$data$n_regions # number of regions
  n_pop <- input_list$data$n_pop # number of populations

  # Validate h_spec given rec_dd context
  if(input_list$data$rec_model != 0 && !is.null(rec_dd) && rec_dd == "global") {
    if(is.null(h_spec)) {
      stop("When rec_dd == `global` (global density dependence), h_spec cannot be NULL. ",
           "Steepness must be shared across the global SR relationship: use 'est_shared_pop_r' or 'est_shared_r', or 'fix'.")
    }
    if(!h_spec %in% c("est_shared_pop_r", "est_shared_r", "fix")) {
      stop("When rec_dd == `global` (global density dependence), h_spec must be ",
           "'est_shared_pop_r', 'est_shared_r', or 'fix'.")
    }
    if(n_pop > 1) { # one curve over populations
      if(h_spec == "est_shared_r") stop("rec_dd = 'global' with n_pop > 1 has one stock-recruitment curve, so h_spec must be 'est_shared_pop_r' or 'fix'.")
      if(any(input_list$par$steepness_h != input_list$par$steepness_h[1])) stop("rec_dd = 'global' with n_pop > 1 has one stock-recruitment curve, so steepness_h must be the same for every population and region.")
    }
  }

  # mean recruitment with no stock-recruit penalty has no curve, so steepness stays off. with a
  # penalty there is a curve, so steepness has to be estimable
  if(input_list$data$rec_model == 0 && input_list$data$sr_penalty == 0) {
    input_list$map$steepness_h <- factor(rep(NA, length(input_list$par$steepness_h)))
  } else if(!is.null(h_spec)) {

    # Validate options
    if(!h_spec %in% c("est_shared_pop_r", "est_shared_r", "fix")) {
      stop("Please specify a valid steepness option. These include: est_shared_pop_r, fix, est_shared_r. Conversely, leave at NULL to estimate all steepness values.")
    }

    # Share across populations and regions and estimate
    if(h_spec == "est_shared_pop_r") input_list$map$steepness_h <- factor(rep(1, length(input_list$par$steepness_h)))

    # Share across regions but estimate for each population
    if(h_spec == "est_shared_r") input_list$map$steepness_h <- factor(rep(1:n_pop, times = n_regions))

    # Fix all steepness values
    if(h_spec == "fix") input_list$map$steepness_h <- factor(rep(NA, length(input_list$par$steepness_h)))

    collect_message("Steepness is specified as: ", h_spec) # output message

  } else {
    # if a stock-recruit curve is used and estimating all steepness parameters
    if(input_list$data$rec_model %in% c(1, 2)) {
      # estimate steepness for all populations
      if(n_pop > 1) input_list$map$steepness_h <- factor(rep(1:n_pop, times = n_regions)) # estimating all steepness parameters by  population
      if(n_pop == 1) input_list$map$steepness_h <- factor(1:n_regions) # estimating all steepness parameters by region
    }
    collect_message("Steepness is estimated for all relavant dimensions")
  }
  return(input_list)

} # end function

#' Map sex ratio parameters
#'
#' Builds the map for \code{sexratio_pars} \code{[n_pop x n_regions x n_sexratio_blocks]},
#' the proportion of recruits that are female, on the logit scale.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param sexratio_spec How \code{sexratio_pars} is estimated. Options:
#'   \itemize{
#'     \item \code{"est_all"}: By population, region and block. Not allowed when
#'       \code{rec_region_prop_spec = "no_dispersal"} and \code{n_pop > 1}
#'     \item \code{"est_shared_r"}: By population and block, shared across regions
#'     \item \code{"est_shared_pop_r"}: By block, shared across populations and regions
#'       (requires the same blocks for every population and region)
#'     \item \code{"fix"}: All values fixed (required when \code{n_sexes = 1})
#'   }
#'
#' @return Updated \code{input_list} with \code{$map$sexratio_pars}.
#'
#' @keywords internal
do_sexratio_pars_mapping <- function(input_list, sexratio_spec) {

  # get dimensions
  n_regions <- input_list$data$n_regions # number of regions
  n_pop <- input_list$data$n_pop # number of populations
  n_sexes <- input_list$data$n_sexes # number of sexes

  # Initialize arrays and counters
  map_sexratio <- input_list$par$sexratio_pars
  map_sexratio[] <- NA
  sexratio_counter <- 1

  # Validate inputs here
  if(!sexratio_spec %in% c("est_all", "est_shared_pop_r", "est_shared_r", "fix")) {
    stop("Sex Ratio Specificaiton is not correctly specified. Needs to be fix, est_all, est_shared_pop_r, or est_shared_r")
  }
  if(n_sexes == 1 && sexratio_spec != 'fix') stop('Sex Ratio is being estiamted, but there is only 1 sex!')

  # Validate whether blocking structure is appropriate
  if(sexratio_spec == 'est_shared_pop_r') {
    ref_blocks <- input_list$data$sexratio_blocks[1,1,]
    for(pp in 1:n_pop) {
      for(rr in 1:n_regions) {
        if(!identical(as.vector(input_list$data$sexratio_blocks[pp,rr,]), as.vector(ref_blocks))) {
          stop("est_shared_pop_r requires consistent sex ratio block structure across all populations and regions.")
        }
      } # end rr loop
    } # end pp loop
  } # end if

  # if we want to fix
  if(sexratio_spec == 'fix') map_sexratio[] <- NA

  for(p in 1:n_pop) {
    for(r in 1:n_regions) {

      # Get number of sex ratio rate blocks
      sexratio_blocks_tmp <- unique(as.vector(input_list$data$sexratio_blocks[p,r,]))

      for(b in seq_along(sexratio_blocks_tmp)) {

        # Estimate for all regions
        if(sexratio_spec == 'est_all') {
          if(n_pop > 1 && input_list$data$rec_region_prop_spec == 1) {
            stop("Can't estimate recruitment sex ratio for all populations and regions if no recruitment dispersal is occuring within a given region! Please specify est_shared_r or est_shared_pop_r instead!")
          }
          map_sexratio[p,r,b] <- sexratio_counter
          sexratio_counter <- sexratio_counter + 1
        }

        # Estimate but share sex ratio across regions
        if(sexratio_spec == 'est_shared_r' && r == 1) {
          for(rr in 1:n_regions) {
            # only assign if this value exists for this region
            if(sexratio_blocks_tmp[b] %in% input_list$data$sexratio_blocks[p,rr,]) {
              map_sexratio[p,rr, b] <- sexratio_counter
            } # end if
          } # end rr loop
          sexratio_counter <- sexratio_counter + 1
        }

        if(sexratio_spec == 'est_shared_pop_r' && p == 1 && r == 1) {
          for(pp in 1:n_pop) {
            for(rr in 1:n_regions) {
              # only assign if this block exists for this pop/region combo
              if(sexratio_blocks_tmp[b] %in% input_list$data$sexratio_blocks[pp,rr,]) {
                map_sexratio[pp,rr,b] <- sexratio_counter
              }
            } # end rr loop
          } # end pp loop
          sexratio_counter <- sexratio_counter + 1
        }

      } # end b loop
    } # end r loop
  } # end p loop

  collect_message("Sex ratio is specified as: ", sexratio_spec)

  # input sex ratio rates into mapping list
  input_list$map$sexratio_pars <- factor(map_sexratio) # sex ratio rates

  return(input_list)

} # end function

#' Map regional apportionment of recruitment
#'
#' Builds the map for \code{rec_region_prop_pars} \code{[n_pop x (n_regions - 1)]}, the
#' proportion of recruits in each region on the multinomial logit scale. Both the parameter
#' and its map are \code{NULL} when \code{n_regions = 1}.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param rec_region_prop_spec How recruitment is apportioned to regions. Options:
#'   \itemize{
#'     \item \code{NULL}: All proportions estimated
#'     \item \code{"no_dispersal"}: All recruits enter their natal region (fixed, requires
#'       \code{n_regions > 1})
#'   }
#'
#' @return Updated \code{input_list} with \code{$map$rec_region_prop_pars}. Starting values
#'   are overwritten under \code{"no_dispersal"}.
#'
#' @keywords internal
do_rec_region_prop_mapping <- function(input_list, rec_region_prop_spec) {

  # get dimensions
  n_regions <- input_list$data$n_regions # number of regions
  n_pop <- input_list$data$n_pop # number of populations

  # Validate spec options
  valid_specs <- c("no_dispersal")
  if(!is.null(rec_region_prop_spec) && !rec_region_prop_spec %in% valid_specs) {
    stop("Invalid rec_region_prop_spec: '", rec_region_prop_spec, "'. Valid options are: ", paste(valid_specs, collapse = ", "), ", or NULL to estimate all.")
  }

  # with one region there is no apportionment to fix
  if(!is.null(rec_region_prop_spec) && rec_region_prop_spec == "no_dispersal" && n_regions == 1) {
    stop("'no_dispersal' is only valid when n_regions > 1. With a single region there is no recruitment apportionment to fix.")
  }

  # par is [n_pop, n_regions-1]
  if(!is.null(rec_region_prop_spec) && rec_region_prop_spec == 'no_dispersal') {
    par_mat <- matrix(-20, nrow = n_pop, ncol = n_regions - 1)
    natal_region <- input_list$data$natal_region
    for(p in seq_len(n_pop)) {
      if(natal_region[p] > 1) par_mat[p, natal_region[p] - 1] <- 20
    } # end p loop
    input_list$par$rec_region_prop_pars <- par_mat # fix values
    input_list$map$rec_region_prop_pars <- factor(rep(NA, length(par_mat)))  # fix all
  }

  # estimate all recruitment propostions if n_regions > 1
  if(is.null(rec_region_prop_spec) && n_regions > 1) input_list$map$rec_region_prop_pars <- factor(seq_along(input_list$par$rec_region_prop_pars))

  # single region - not even a parameter
  if(n_regions == 1) {
    input_list$par$rec_region_prop_pars <- NULL
    input_list$map$rec_region_prop_pars <- NULL
  }

  return(input_list)

} # end function

#' Map stray rate parameters
#'
#' Builds the map for \code{stray_rate_pars} \code{[n_pop x max_stray_blocks]}, the stray
#' rates on the logit scale. All values are fixed when \code{n_pop = 1} or
#' \code{use_fixed_stray_rate = 1}.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param stray_rate_spec How \code{stray_rate_pars} is estimated. Options:
#'   \itemize{
#'     \item \code{"fix"}: All values fixed
#'     \item \code{"est_all"}: By population and block
#'     \item \code{"est_shared_pop"}: By block, shared across populations (requires the same
#'       blocks for every population)
#'   }
#'
#' @return Updated \code{input_list} with \code{$map$stray_rate_pars}.
#'
#' @keywords internal
do_stray_rate_mapping <- function(input_list, stray_rate_spec) {

  # get dimensions
  n_pop <- input_list$data$n_pop # number of populations

  map_stray      <- input_list$par$stray_rate_pars
  map_stray[]    <- NA
  stray_counter  <- 1

  valid_specs <- c("fix", "est_all", "est_shared_pop")
  if(!stray_rate_spec %in% valid_specs) {
    stop("Invalid stray_rate_spec. Must be one of: ", paste(valid_specs, collapse = ", "))
  }

  # Not applicable for single population
  if(n_pop == 1) {
    input_list$map$stray_rate_pars <- factor(map_stray)
    collect_message("Stray rates fixed (n_pop == 1, straying not applicable).")
    return(input_list)
  }

  # Externally fixed, pars not used by objective function
  if(input_list$data$use_fixed_stray_rate == 1) {
    input_list$map$stray_rate_pars <- factor(map_stray)
    collect_message("Stray rates are externally fixed (use_fixed_stray_rate == 1).")
    return(input_list)
  }

  if(stray_rate_spec == "fix") {
    input_list$map$stray_rate_pars <- factor(map_stray)
    collect_message("Stray rates fixed at starting values.")
    return(input_list)
  }

  # Validate block consistency for shared estimation
  if(stray_rate_spec == "est_shared_pop") {
    ref_blks <- sort(unique(as.vector(input_list$data$stray_rate_blocks[1, ])))
    for(p in seq_len(n_pop)) {
      if(!identical(sort(unique(as.vector(input_list$data$stray_rate_blocks[p, ]))), ref_blks)) {
        stop("est_shared_pop requires identical stray rate block structure across all populations.")
      }
    } # end p loop
  }

  for(p in seq_len(n_pop)) {

    blks <- unique(as.vector(input_list$data$stray_rate_blocks[p, ]))

    for(b in blks) {

      if(stray_rate_spec == "est_all") {
        map_stray[p, b] <- stray_counter
        stray_counter    <- stray_counter + 1
      }

      if(stray_rate_spec == "est_shared_pop" && p == 1) {
        for(pp in seq_len(n_pop)) {
          map_stray[pp, b] <- stray_counter
        } # end pp loop
        stray_counter <- stray_counter + 1
      }
    } # end b loop
  } # end p loop

  input_list$map$stray_rate_pars <- factor(map_stray)
  collect_message("Stray rates specified as: ", stray_rate_spec)
  return(input_list)

} # end function

#' Set up deviations of the seasonal recruitment proportions in the operating model
#'
#' @param sim_list Simulation list, with \code{rec_seas_prop} already set.
#' @param rec_seas_prop_model,sigma_rec_seas_prop,rec_seas_prop_rho,rec_seas_prop_devs_input
#'   As in \code{\link{Setup_Sim_Rec}}.
#'
#' @return Updated \code{sim_list}.
#'
#' @keywords internal
setup_sim_rec_seas_prop_devs <- function(sim_list,
                                         rec_seas_prop_model,
                                         sigma_rec_seas_prop,
                                         rec_seas_prop_rho,
                                         rec_seas_prop_devs_input) {

  rec_seas_prop_model <- convert_to_name(rec_seas_prop_model, list(none = 1, iid = 2, rw = 3, ar1 = 4), "rec_seas_prop_model") # name or code
  if(!rec_seas_prop_model %in% c("none", "iid", "rw", "ar1")) stop("rec_seas_prop_model must be 'none', 'iid', 'rw' or 'ar1'.")
  sim_list$rec_seas_prop_model <- match(rec_seas_prop_model, c("none", "iid", "rw", "ar1")) # 1 = none, 2 = iid, 3 = rw, 4 = ar1
  if(rec_seas_prop_model == "none") return(sim_list)

  if(sim_list$n_seas == 1) stop("rec_seas_prop_model needs more than one season.")
  if(length(dim(sim_list$rec_seas_prop)) == 4) stop("rec_seas_prop_input is already given by year, so rec_seas_prop_model must be 'none'.")
  if(any(abs(rec_seas_prop_rho) >= 1)) stop("rec_seas_prop_rho must be inside (-1, 1).")

  # one value for all, by population and season, or by replicate as well
  dims <- c(sim_list$n_pop, sim_list$n_seas - 1, sim_list$n_sims)
  for(x in list(sigma_rec_seas_prop, rec_seas_prop_rho)) {
    if(!length(x) %in% c(1, prod(dims[1:2]), prod(dims))) stop("sigma_rec_seas_prop and rec_seas_prop_rho must be one value, [n_pop, n_seas - 1] or [n_pop, n_seas - 1, n_sims].")
  } # end x loop
  sim_list$sigma_rec_seas_prop <- array(sigma_rec_seas_prop, dim = dims)
  sim_list$rec_seas_prop_rho <- array(rec_seas_prop_rho, dim = dims)

  devs_dim <- c(sim_list$n_pop, sim_list$n_yrs, sim_list$n_seas - 1, sim_list$n_sims)
  if(is.null(rec_seas_prop_devs_input)) rec_seas_prop_devs_input <- array(0, dim = devs_dim)
  if(length(dim(rec_seas_prop_devs_input)) != 4 || any(dim(rec_seas_prop_devs_input) != devs_dim)) {
    stop("rec_seas_prop_devs_input must be [n_pop, n_yrs, n_seas - 1, n_sims] = [", paste(devs_dim, collapse = ", "), "].")
  }
  sim_list$rec_seas_prop_devs <- rec_seas_prop_devs_input

  return(sim_list)

} # end function

#' Set up deviations of the population recruitment proportions in the operating model
#'
#' @param sim_list Simulation list, with \code{rec_dd} already set.
#' @param rec_pop_prop_model,sigma_rec_pop_prop,rec_pop_prop_rho,rec_pop_prop_devs_input
#'   As in \code{\link{Setup_Sim_Rec}}.
#'
#' @return Updated \code{sim_list}.
#'
#' @keywords internal
setup_sim_rec_pop_prop_devs <- function(sim_list,
                                        rec_pop_prop_model,
                                        sigma_rec_pop_prop,
                                        rec_pop_prop_rho,
                                        rec_pop_prop_devs_input) {

  rec_pop_prop_model <- convert_to_name(rec_pop_prop_model, list(none = 1, iid = 2, rw = 3, ar1 = 4), "rec_pop_prop_model") # name or code
  if(!rec_pop_prop_model %in% c("none", "iid", "rw", "ar1")) stop("rec_pop_prop_model must be 'none', 'iid', 'rw' or 'ar1'.")
  sim_list$rec_pop_prop_model <- match(rec_pop_prop_model, c("none", "iid", "rw", "ar1")) # 1 = none, 2 = iid, 3 = rw, 4 = ar1
  if(rec_pop_prop_model == "none" && is.null(rec_pop_prop_devs_input)) return(sim_list)

  if(sim_list$n_pop == 1 || sim_list$rec_dd != 1) stop("rec_pop_prop_model needs several populations on one stock-recruitment curve (n_pop > 1 and rec_dd = 'global').")
  if(any(abs(rec_pop_prop_rho) >= 1)) stop("rec_pop_prop_rho must be inside (-1, 1).")

  # one value for all, by population, or by replicate as well
  dims <- c(sim_list$n_pop - 1, sim_list$n_sims)
  for(x in list(sigma_rec_pop_prop, rec_pop_prop_rho)) {
    if(!length(x) %in% c(1, dims[1], prod(dims))) stop("sigma_rec_pop_prop and rec_pop_prop_rho must be one value, [n_pop - 1] or [n_pop - 1, n_sims].")
  } # end x loop
  sim_list$sigma_rec_pop_prop <- array(sigma_rec_pop_prop, dim = dims)
  sim_list$rec_pop_prop_rho <- array(rec_pop_prop_rho, dim = dims)

  devs_dim <- c(sim_list$n_pop - 1, sim_list$n_yrs, sim_list$n_sims)
  if(is.null(rec_pop_prop_devs_input)) rec_pop_prop_devs_input <- array(0, dim = devs_dim)
  if(length(dim(rec_pop_prop_devs_input)) != 3 || any(dim(rec_pop_prop_devs_input) != devs_dim)) {
    stop("rec_pop_prop_devs_input must be [n_pop - 1, n_yrs, n_sims] = [", paste(devs_dim, collapse = ", "), "].")
  }
  sim_list$rec_pop_prop_devs <- rec_pop_prop_devs_input

  return(sim_list)

} # end function

#' Map seasonal apportionment of recruitment
#'
#' Builds the map for \code{rec_seas_prop_pars} \code{[n_pop x (n_seas - 1)]}, the
#' proportion of annual recruitment in each season on the multinomial logit scale. Both the
#' parameter and its map are \code{NULL} when \code{n_seas = 1}. When \code{rec_lag = 0},
#' seasons before \code{spawn_seas} are fixed at zero.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param rec_seas_prop_spec How \code{rec_seas_prop_pars} is estimated. Options:
#'   \itemize{
#'     \item \code{NULL}: Estimated by population and season
#'     \item \code{"est_shared_pop"}: By season, shared across populations (requires
#'       \code{n_seas > 1})
#'     \item \code{"fix"}: All values fixed
#'   }
#'   \code{NULL} and \code{"est_shared_pop"} set \code{use_fixed_rec_seas_prop} to \code{0}.
#'
#' @return Updated \code{input_list} with \code{$map$rec_seas_prop_pars}.
#'
#' @keywords internal
do_rec_seas_prop_mapping <- function(input_list, rec_seas_prop_spec) {

  # get dimensions
  n_pop <- input_list$data$n_pop # number of populations
  n_seas <- input_list$data$n_seas # number of seasons

  # Validate spec options
  valid_specs <- c("fix", "est_shared_pop")
  if(!is.null(rec_seas_prop_spec) && !rec_seas_prop_spec %in% valid_specs) {
    stop("Invalid rec_seas_prop_spec: '", rec_seas_prop_spec, "'. Valid options are: ", paste(valid_specs, collapse = ", "), ", or NULL to estimate all.")
  }

  if((is.null(rec_seas_prop_spec) || rec_seas_prop_spec == 'est_shared_pop') && input_list$data$use_fixed_rec_seas_prop == 1) {
    input_list$data$use_fixed_rec_seas_prop <- 0
    warning("Recruitment seasonal apportionment is specified as estimated, but use_fixed_rec_seas_prop == 1 (fixed). Changing to use_fixed_rec_seas_prop == 0.")
  }

  # estimating recruitment seasonal apporitonment is only valid for seasonal models
  if(!is.null(rec_seas_prop_spec) && rec_seas_prop_spec == 'est_shared_pop' && n_seas == 1) {
    stop("Estimating recruitment seasonal apportionment is only applicable for seasonal models. ")
  }

  # estimate all recruitment seasonal proportions if n_seas > 1
  if(is.null(rec_seas_prop_spec)) {
    input_list$map$rec_seas_prop_pars <- factor(seq_along(input_list$par$rec_seas_prop_pars))
  } else if(rec_seas_prop_spec == 'est_shared_pop') { # estimate recruitment seasonal proportions but share across populations
    counter <- 1
    tmp_map = input_list$par$rec_seas_prop_pars
    for(seas in 1:(n_seas - 1)) {
      tmp_map[,seas] <- counter
      counter <- counter + 1
    } # end seas loop
    input_list$map$rec_seas_prop_pars <- factor(tmp_map)
  } else if(rec_seas_prop_spec == 'fix') input_list$map$rec_seas_prop_pars <- factor(rep(NA, length(input_list$par$rec_seas_prop_pars)))

  # single seas - not even a parameter
  if(n_seas == 1) {
    input_list$par$rec_seas_prop_pars <- NULL
    input_list$map$rec_seas_prop_pars <- NULL
  }

  # with age-0 recruitment and spawning after season one, no recruits arrive before the spawning
  # season, so those seasons' shares are fixed at zero
  if(!is.null(input_list$map$rec_seas_prop_pars) &&
     input_list$data$rec_lag == 0 && input_list$data$spawn_seas > 1) {
    n_allowed <- n_seas - input_list$data$spawn_seas + 1
    n_unused <- (n_seas - 1) - (n_allowed - 1) # trailing unused columns per population
    if(n_unused > 0) {
      tmp_map <- matrix(as.numeric(as.character(input_list$map$rec_seas_prop_pars)),
                         nrow = n_pop)
      tmp_map[, (n_allowed):(n_seas - 1)] <- NA
      input_list$map$rec_seas_prop_pars <- factor(tmp_map)
    }
  }

  return(input_list)

} # end function

#' Set up deviations of the seasonal recruitment proportions
#'
#' Sets up the yearly deviations on the seasonal proportions of recruitment, their sigma and
#' their correlation, for seasons after the first with recruits. Seasons without recruits
#' have no deviations.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param rec_seas_prop_model,rec_seas_prop_devs_spec,rec_seas_prop_dev_yrs,sigma_rec_seas_prop_spec,rec_seas_prop_rho_spec
#'   As in \code{\link{Setup_Mod_Rec}}.
#' @param starting_values Named list of starting values.
#'
#' @return Updated \code{input_list}.
#'
#' @keywords internal
setup_rec_seas_prop_devs <- function(input_list,
                                     rec_seas_prop_model,
                                     rec_seas_prop_devs_spec,
                                     rec_seas_prop_dev_yrs,
                                     sigma_rec_seas_prop_spec,
                                     rec_seas_prop_rho_spec,
                                     starting_values) {

  # get dimensions
  n_pop <- input_list$data$n_pop
  n_seas <- input_list$data$n_seas
  n_yrs <- length(input_list$data$years)

  input_list$data$rec_seas_prop_model <- match(rec_seas_prop_model, c("none", "iid", "rw", "ar1")) # 1 = none, 2 = iid, 3 = rw, 4 = ar1
  collect_message("Deviations of the recruitment seasonal proportions are: ", rec_seas_prop_model)
  if(rec_seas_prop_model == "none") return(input_list)

  # Validate options
  if(n_seas == 1) stop("rec_seas_prop_model needs more than one season.")
  if(!rec_seas_prop_devs_spec %in% c("est_all", "est_shared_pop")) stop("rec_seas_prop_devs_spec must be 'est_all' or 'est_shared_pop'.")
  if(is.null(rec_seas_prop_dev_yrs)) rec_seas_prop_dev_yrs <- seq_len(n_yrs)
  if(length(rec_seas_prop_dev_yrs) == 0 || !all(rec_seas_prop_dev_yrs %in% seq_len(n_yrs))) stop("rec_seas_prop_dev_yrs must index the model years (1 to ", n_yrs, ").")

  # Parameters
  input_list$par$rec_seas_prop_devs <- array(0, dim = c(n_pop, n_yrs, n_seas - 1))
  input_list$par$rec_seas_prop_devs <- use_starting_value(input_list$par$rec_seas_prop_devs, starting_values, "rec_seas_prop_devs")
  input_list$par$ln_sigma_rec_seas_prop <- array(log(0.1), dim = c(n_pop, n_seas - 1))
  input_list$par$ln_sigma_rec_seas_prop <- use_starting_value(input_list$par$ln_sigma_rec_seas_prop, starting_values, "ln_sigma_rec_seas_prop")
  input_list$par$rec_seas_prop_rho <- array(0, dim = c(n_pop, n_seas - 1))
  input_list$par$rec_seas_prop_rho <- use_starting_value(input_list$par$rec_seas_prop_rho, starting_values, "rec_seas_prop_rho")

  # seasons with recruits, where every one after the first has deviations
  has_devs <- array(FALSE, dim = c(n_pop, n_seas - 1))
  for(p in 1:n_pop) {
    if(input_list$data$use_fixed_rec_seas_prop == 1) {
      rec_seas <- which(input_list$data$fixed_rec_seas_prop[p,] > 0)
    } else {
      rec_seas <- (if(input_list$data$rec_lag == 0) input_list$data$spawn_seas else 1):n_seas
    }
    if(length(rec_seas) > 1) has_devs[p, rec_seas[-1] - 1] <- TRUE
  } # end p loop
  if(!any(has_devs)) stop("rec_seas_prop_model needs recruits in more than one season.")
  if(rec_seas_prop_devs_spec == "est_shared_pop" && any(sweep(has_devs, 2, has_devs[1,]) != 0)) {
    stop("rec_seas_prop_devs_spec = 'est_shared_pop' needs every population to recruit in the same seasons.")
  }

  # Mapping
  dims <- c(pop = n_pop, year = n_yrs, season = n_seas - 1)
  map_devs <- array(as.numeric(build_pe_map(dims, share_over = if(rec_seas_prop_devs_spec == "est_shared_pop") "pop" else character(0))), dim = dims)
  map_devs[,!seq_len(n_yrs) %in% rec_seas_prop_dev_yrs,] <- NA
  for(p in 1:n_pop) {
    map_devs[p,,!has_devs[p,]] <- NA
  } # end p loop
  input_list$map$rec_seas_prop_devs <- factor(map_devs)
  input_list$data$map_rec_seas_prop_devs <- array(as.numeric(input_list$map$rec_seas_prop_devs), dim = dim(map_devs)) # the copy the penalty reads

  abbrev <- c(pop = "pop", seas = "season")
  sigma_map <- array(as.integer(build_shared_spec_map(dims = dims[c("pop", "season")], spec = sigma_rec_seas_prop_spec, dim_abbrev = abbrev)), dim = dims[c("pop", "season")])
  rho_map <- array(as.integer(build_shared_spec_map(dims = dims[c("pop", "season")], spec = rec_seas_prop_rho_spec, dim_abbrev = abbrev)), dim = dims[c("pop", "season")])
  sigma_map[!has_devs] <- NA
  rho_map[!has_devs] <- NA
  if(rec_seas_prop_model != "ar1") rho_map[] <- NA # only an ar1 reads a correlation
  input_list$map$ln_sigma_rec_seas_prop <- factor(renumber_map_levels(sigma_map))
  input_list$map$rec_seas_prop_rho <- factor(renumber_map_levels(rho_map))

  return(input_list)

} # end function

#' Set up deviations of the population recruitment proportions
#'
#' Sets up the yearly deviations on the proportions of the recruits in each population, their
#' sigma and their correlation, for populations after the first.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param pool_pops Whether every population is on one stock-recruitment curve.
#' @param RecDevs_spec,rec_pop_prop_model,rec_pop_prop_dev_pops,rec_pop_prop_dev_yrs,sigma_rec_pop_prop_spec,rec_pop_prop_rho_spec
#'   As in \code{\link{Setup_Mod_Rec}}.
#' @param starting_values Named list of starting values.
#'
#' @return Updated \code{input_list}.
#'
#' @keywords internal
setup_rec_pop_prop_devs <- function(input_list,
                                    pool_pops,
                                    RecDevs_spec,
                                    rec_pop_prop_model,
                                    rec_pop_prop_dev_pops,
                                    rec_pop_prop_dev_yrs,
                                    sigma_rec_pop_prop_spec,
                                    rec_pop_prop_rho_spec,
                                    starting_values) {

  # get dimensions
  n_pop <- input_list$data$n_pop
  n_yrs <- length(input_list$data$years)

  rec_pop_prop_model <- convert_to_name(rec_pop_prop_model, list(none = 1, iid = 2, rw = 3, ar1 = 4), "rec_pop_prop_model") # name or code
  if(!rec_pop_prop_model %in% c("none", "iid", "rw", "ar1")) stop("rec_pop_prop_model must be 'none', 'iid', 'rw' or 'ar1'.")
  input_list$data$rec_pop_prop_model <- match(rec_pop_prop_model, c("none", "iid", "rw", "ar1")) # 1 = none, 2 = iid, 3 = rw, 4 = ar1
  if(rec_pop_prop_model == "none") return(input_list)
  collect_message("Deviations of the recruitment population proportions are: ", rec_pop_prop_model)

  # Validate options
  if(!pool_pops) stop("rec_pop_prop_model is for several populations on one stock-recruitment curve, which needs n_pop > 1 and rec_dd = 'global'.")
  if(is.null(RecDevs_spec) || !RecDevs_spec %in% c("est_shared_pop_r", "fix")) {
    stop("rec_pop_prop_model needs RecDevs_spec = 'est_shared_pop_r' or 'fix'. Recruitment deviations by population already change the split between them, so both could not be told apart.")
  }
  if(is.null(rec_pop_prop_dev_pops)) rec_pop_prop_dev_pops <- 2:n_pop
  if(length(rec_pop_prop_dev_pops) == 0 || !all(rec_pop_prop_dev_pops %in% 2:n_pop)) stop("rec_pop_prop_dev_pops must be populations after the first (2 to ", n_pop, "), which the others are relative to.")
  if(is.null(rec_pop_prop_dev_yrs)) rec_pop_prop_dev_yrs <- seq_len(n_yrs)
  if(length(rec_pop_prop_dev_yrs) == 0 || !all(rec_pop_prop_dev_yrs %in% seq_len(n_yrs))) stop("rec_pop_prop_dev_yrs must index the model years (1 to ", n_yrs, ").")

  # Parameters
  input_list$par$rec_pop_prop_devs <- array(0, dim = c(n_pop - 1, n_yrs))
  input_list$par$rec_pop_prop_devs <- use_starting_value(input_list$par$rec_pop_prop_devs, starting_values, "rec_pop_prop_devs")
  input_list$par$ln_sigma_rec_pop_prop <- array(log(0.1), dim = n_pop - 1)
  input_list$par$ln_sigma_rec_pop_prop <- use_starting_value(input_list$par$ln_sigma_rec_pop_prop, starting_values, "ln_sigma_rec_pop_prop")
  input_list$par$rec_pop_prop_rho <- array(0, dim = n_pop - 1)
  input_list$par$rec_pop_prop_rho <- use_starting_value(input_list$par$rec_pop_prop_rho, starting_values, "rec_pop_prop_rho")

  # Mapping
  has_devs <- 2:n_pop %in% rec_pop_prop_dev_pops
  map_devs <- array(NA, dim = c(n_pop - 1, n_yrs))
  map_devs[has_devs,rec_pop_prop_dev_yrs] <- 1:(sum(has_devs) * length(unique(rec_pop_prop_dev_yrs)))
  input_list$map$rec_pop_prop_devs <- factor(map_devs)
  input_list$data$map_rec_pop_prop_devs <- array(as.numeric(input_list$map$rec_pop_prop_devs), dim = dim(map_devs)) # the copy the penalty reads

  dims <- c(pop = n_pop - 1)
  abbrev <- c(pop = "pop")
  sigma_map <- as.integer(build_shared_spec_map(dims = dims, spec = sigma_rec_pop_prop_spec, dim_abbrev = abbrev))
  rho_map <- as.integer(build_shared_spec_map(dims = dims, spec = rec_pop_prop_rho_spec, dim_abbrev = abbrev))
  sigma_map[!has_devs] <- NA
  rho_map[!has_devs] <- NA
  if(rec_pop_prop_model != "ar1") rho_map[] <- NA # only an ar1 reads a correlation
  input_list$map$ln_sigma_rec_pop_prop <- factor(renumber_map_levels(sigma_map))
  input_list$map$rec_pop_prop_rho <- factor(renumber_map_levels(rho_map))

  return(input_list)

} # end function

#' Set up recruitment dynamics for the estimation model
#' Set up recruitment dynamics for the estimation model
#'
#' Sets up the stock-recruitment relationship, recruitment deviations, sigmaR, the initial
#' age structure, and the regional and seasonal apportionment of recruitment. Call after
#' \code{\link{Setup_Mod_Dim}} and \code{\link{Setup_Mod_Biologicals}}.
#'
#' @param input_list Input list from \code{\link{Setup_Mod_Biologicals}}, with \code{$data},
#'   \code{$par} and \code{$map}.
#' @param rec_model Stock-recruitment relationship (required). Options:
#'   \itemize{
#'     \item \code{"mean_rec"} (\code{0}): Mean recruitment, no stock-recruitment
#'       relationship (steepness is not estimated)
#'     \item \code{"bh_rec"} (\code{1}): Beverton-Holt
#'     \item \code{"ricker_rec"} (\code{2}): Ricker
#'   }
#'   Steepness is not interchangeable between Beverton-Holt and Ricker, see
#'   \code{\link{Get_Det_Recruitment}}.
#' @param rec_dd Recruitment density dependence (default = \code{"global"}). Options:
#'   \itemize{
#'     \item \code{"local"} (\code{0}): One stock-recruitment relationship per population
#'     \item \code{"global"} (\code{1}): One stock-recruitment relationship pooled across
#'       regions, and across populations when \code{n_pop > 1}, which needs
#'       \code{rec_pop_prop}, one steepness and no straying. \code{h_spec} must then be
#'       shared or fixed, and when \code{n_regions > 1}, \code{RecDevs_spec} and
#'       \code{InitDevs_spec} must be \code{NULL} or shared
#'   }
#' @param rec_lag Lag in years between spawning and recruitment (default = \code{1}).
#'   \code{0} gives age-0 recruitment from the same year's spawning biomass, so recruits can
#'   only enter in \code{spawn_seas} or later.
#' @param SR_ref_yr Year index whose weight, maturity, natural mortality, movement, stray
#'   rate, sex ratio and initial F are used for unfished spawning biomass per recruit and
#'   \code{S0} (default = \code{1}). \code{R0} always uses its own year. Projections and MSY
#'   reference points follow the same curve. Ignored under \code{rec_model = "mean_rec"}.
#' @param Use_h_prior Whether priors are used on steepness (default = \code{0}). Options:
#'   \code{0} (no) or \code{1} (yes).
#' @param h_prior Data frame of steepness priors with columns \code{pop}, \code{region},
#'   \code{mu} and \code{sd} (default = \code{NULL}). The prior is a beta distribution
#'   scaled between optional columns \code{lb} and \code{ub} (default 0.2 and 1).
#' @param rec_region_prop_spec How recruitment is apportioned to regions
#'   (default = \code{NULL}). Options:
#'   \itemize{
#'     \item \code{NULL}: All proportions estimated
#'     \item \code{"no_dispersal"}: All recruits enter their natal region (requires
#'       \code{n_regions > 1})
#'   }
#' @param use_rec_region_prop_prior Whether Dirichlet priors are used on the regional
#'   proportions of recruitment (default = \code{0}). Not valid when \code{n_regions = 1}.
#' @param rec_region_prop_prior Data frame of Dirichlet priors with columns \code{pop} and
#'   \code{alpha}, where \code{alpha} is a list column of vectors of length \code{n_regions}
#'   (default = \code{NULL}).
#' @param rec_seas_prop_spec How the seasonal proportions of recruitment are estimated
#'   (default = \code{"fix"}). Options:
#'   \itemize{
#'     \item \code{NULL}: Estimated by population and season
#'     \item \code{"est_shared_pop"}: By season, shared across populations
#'     \item \code{"fix"}: Fixed at \code{fixed_rec_seas_prop}
#'   }
#' @param use_rec_seas_prop_prior Whether Dirichlet priors are used on the seasonal
#'   proportions of recruitment (default = \code{0}). Not valid when \code{n_seas = 1}.
#' @param rec_seas_prop_prior Data frame of Dirichlet priors with columns \code{pop} and
#'   \code{alpha} (default = \code{NULL}).
#' @param use_fixed_rec_seas_prop Whether \code{fixed_rec_seas_prop} is used
#'   (default = \code{1}). Set to \code{0} with a warning when \code{rec_seas_prop_spec}
#'   estimates the proportions.
#' @param fixed_rec_seas_prop Fixed proportion of annual recruitment in each season
#'   \code{[n_pop x n_seas]}, or in each year and season \code{[n_pop x n_years x n_seas]}
#'   (default = all in season 1). Must be zero before \code{spawn_seas} when
#'   \code{rec_lag = 0}.
#' @param rec_seas_prop_model Yearly deviations on the seasonal proportions
#'   (default = \code{"none"}). A season's proportion is multiplied by
#'   \eqn{\exp(\epsilon)}, then the proportions are divided by their sum, with no deviation
#'   for the first season with recruits. The initial age structure uses the first year, unfished
#'   spawning biomass uses \code{SR_ref_yr}, and projections and reference points average
#'   the years they average the biologicals over. Options:
#'   \itemize{
#'     \item \code{"none"} (\code{1}): No deviations
#'     \item \code{"iid"} (\code{2}): Independent across years
#'     \item \code{"rw"} (\code{3}): Random walk, starting from zero
#'     \item \code{"ar1"} (\code{4}): First-order autoregressive
#'   }
#'   The deviations are \code{rec_seas_prop_devs} \code{[n_pop x n_years x (n_seas - 1)]},
#'   which can be integrated out as random effects.
#' @param rec_seas_prop_devs_spec How those deviations are shared
#'   (default = \code{"est_all"}). Options: \code{"est_all"} (by population and season) or
#'   \code{"est_shared_pop"} (by season, shared across populations).
#' @param rec_seas_prop_dev_yrs Year indices with a deviation (default = \code{NULL}, every
#'   year). Other years are fixed at zero.
#' @param sigma_rec_seas_prop_spec How the standard deviation of those deviations
#'   (\code{ln_sigma_rec_seas_prop}, \code{[n_pop x (n_seas - 1)]}) is estimated
#'   (default = \code{"est_shared_pop_seas"}). Options: \code{"est_all"},
#'   \code{"est_shared_pop"}, \code{"est_shared_seas"}, \code{"est_shared_pop_seas"} or
#'   \code{"fix"} (at its starting value, \code{log(0.1)} by default).
#' @param rec_seas_prop_rho_spec How the AR1 correlation of those deviations
#'   (\code{rec_seas_prop_rho}) is estimated, with the options of
#'   \code{sigma_rec_seas_prop_spec} (default = \code{"est_shared_pop_seas"}).
#' @param rec_settle_frac Fraction of each season elapsed when its recruits settle
#'   \code{[n_pop x n_seas]}, at least 0 and below 1 (default = \code{NULL}, the start of
#'   every season). Recruits still enter at the start of the season, scaled up by the natural
#'   mortality before they settle, so they can be caught, and counted by a survey, before then.
#'   Growth from settlement is set by \code{growth_settle_time} in
#'   \code{\link{Setup_Mod_Biologicals}}.
#' @param do_rec_bias_ramp Whether a bias ramp is used for the recruitment deviations
#'   (default = \code{0}). Options:
#'   \itemize{
#'     \item \code{0}: Full bias correction in every year
#'     \item \code{1}: Bias ramp following Methot and Taylor (2011), set by \code{bias_year}
#'   }
#' @param bias_year The four breakpoints of the bias ramp (default = \code{NULL}). Required
#'   when \code{do_rec_bias_ramp = 1}:
#'   \itemize{
#'     \item Element 1: Start of the ascending ramp (no correction before it)
#'     \item Element 2: Start of full bias correction
#'     \item Element 3: Start of the descending ramp
#'     \item Element 4: End of the descending ramp (no correction from here on)
#'   }
#'   Note that these are indices of the recruitment deviations, not calendar years.
#' @param max_bias_ramp_fct Maximum bias correction of the ramp, between 0 and 1
#'   (default = \code{1}).
#' @param sigmaR_switch Year index where sigmaR switches from the early to the late value
#'   (default = \code{1}, one value for all years).
#' @param dont_est_recdev_last Number of terminal years where recruitment deviations are not
#'   estimated (default = \code{0}). Set to \code{0} with a warning when
#'   \code{n_proj_yrs_devs > 0}, which changes the fit, and not allowed under
#'   \code{RecDevs_model = "dsem"}.
#' @param dont_pen_recdev_first Number of leading years where recruitment deviations are
#'   estimated but not penalized (default = \code{0}).
#' @param init_age_strc How the equilibrium initial age structure is solved
#'   (default = \code{2}). Options:
#'   \itemize{
#'     \item \code{"iterative"} (\code{0}): Iterates forward to approximate equilibrium
#'     \item \code{"scalar_no_move"} (\code{1}): Scalar geometric series, no movement
#'     \item \code{"matrix"} (\code{2}): Matrix geometric series with movement
#'     \item \code{"scalar_plus_only"} (\code{3}): Movement below the plus group, scalar
#'       geometric series for the plus group
#'   }
#'   Not used under \code{InitDevs_type = "free"}. The older \code{"free"} (\code{4}) is
#'   still accepted. With the new arguments it is \code{InitDevs_type = "free"}, and on its
#'   own it is read with \code{equil_init_age_strc} as before.
#' @param InitDevs_type How the initial abundance is estimated (default = \code{NULL},
#'   \code{"devs"}). Options:
#'   \itemize{
#'     \item \code{"equil"} (\code{0}): Not estimated, the initial age structure is at
#'       equilibrium
#'     \item \code{"devs"} (\code{1}): Estimated as log deviations (\code{ln_InitDevs}) from
#'       the equilibrium
#'     \item \code{"free"} (\code{2}): Estimated as free parameters, with no equilibrium.
#'       \code{ln_InitDevs} are the initial log numbers at age for ages 2 and older, split by
#'       sex ratio
#'   }
#' @param InitDevs_ages Which ages have an initial deviation (default = \code{NULL},
#'   \code{"no_plus"} under \code{"devs"} and \code{"all"} under \code{"free"}). Options:
#'   \itemize{
#'     \item \code{"all"}: Every age from 2 up, including the plus group
#'     \item \code{"no_plus"}: Every age from 2 up except the plus group, which follows the
#'       equilibrium. Not allowed under \code{"free"}
#'     \item An integer vector of length \code{n_ages - 1} (shared ages): ages with the same
#'       value share one parameter, and \code{NA} fixes an age at zero, e.g.
#'       \code{c(1:42, rep(42, 9))}. \code{NA} is not allowed under \code{"free"}
#'   }
#'   Not used under \code{"equil"}.
#' @param Use_InitDevs_pen Whether the initial deviations are penalized, as normal
#'   deviations with the early \code{sigmaR} (default = \code{NULL}, \code{1} under
#'   \code{"devs"} and \code{0} under \code{"free"}). Options: \code{0} (no) or \code{1}
#'   (yes). A shared age is penalized once, at its first age. Under \code{"free"} the
#'   penalty acts as a prior on initial abundance, so we would pair it with
#'   \code{InitDevs_pen_center = "own_mean"}.
#' @param equil_init_age_strc Older form of \code{InitDevs_type}, \code{InitDevs_ages} and
#'   \code{Use_InitDevs_pen}, read only when none of those three are given
#'   (default = \code{1}). Options:
#'   \itemize{
#'     \item \code{"equil"} (\code{0}): \code{InitDevs_type = "equil"}
#'     \item \code{"stoch_no_plus"} (\code{1}): \code{"devs"} with
#'       \code{InitDevs_ages = "no_plus"}
#'     \item \code{"stoch_all"} (\code{2}): \code{"devs"} with \code{InitDevs_ages = "all"}
#'     \item \code{"stoch_shared_ages"} (\code{3}): \code{"devs"} with the shared ages in
#'       \code{init_age_devs_shared}
#'     \item \code{"stoch_all_no_pen"} (\code{4}): \code{"devs"} with \code{"all"} and
#'       \code{Use_InitDevs_pen = 0}
#'   }
#'   With \code{init_age_strc = "free"}, \code{"stoch_all_no_pen"} is
#'   \code{InitDevs_type = "free"}, and \code{"equil"} or \code{"stoch_no_plus"} fix every
#'   initial age or the plus group at one fish.
#' @param init_F_prop Initial fishing mortality as a proportion of mean F
#'   \code{[n_regions x n_seas x n_fish_fleets]} (default = \code{0}). Non-zero values must
#'   be below one, require \code{init_F_form = "prop"}, and are converted to
#'   \code{init_F_par = qlogis(init_F_prop)}. Ignored when \code{init_F_par} is supplied.
#' @param init_F_form How \code{init_F_par} is defined (default = \code{"prop"}). Options:
#'   \itemize{
#'     \item \code{"prop"}: Proportion of mean F, \code{plogis(init_F_par) * exp(ln_F_mean)}
#'     \item \code{"abs"}: Absolute, \code{exp(init_F_par)}, independent of \code{ln_F_mean}
#'   }
#' @param init_F_spec Whether \code{init_F_par} is estimated (default = \code{"fix"}).
#'   Options: \code{"fix"} or \code{"est"}. \code{"est"} requires a starting value for
#'   \code{init_F_par} \code{[n_regions x n_seas x n_fish_fleets]}, passed through
#'   \code{...}, and is not allowed under \code{InitDevs_type = "free"}.
#' @param sigmaR_spec How \code{ln_sigmaR} \code{[2 x n_pop x n_regions]} is estimated
#'   (default = \code{"est_all"}). Index 1 is the initial period and index 2 the annual
#'   period. Options:
#'   \itemize{
#'     \item \code{"est_all"}: Estimated by period, population and region
#'     \item \code{"est_shared_r"}: Estimated by period and population, shared across
#'       regions
#'     \item \code{"est_shared_all"}: One value shared across periods, populations and
#'       regions
#'     \item \code{"fix_early_est_late"}: Initial period fixed at its starting value,
#'       annual period estimated by population and region
#'     \item \code{"fix"}: Fixed at the starting values
#'   }
#' @param InitDevs_spec How \code{ln_InitDevs}
#'   \code{[n_pop x n_regions x (n_ages - 1) x n_sexes]} is shared across populations and
#'   regions (default = \code{NULL}). Options:
#'   \itemize{
#'     \item \code{NULL}: Estimated by population and region. Not allowed when
#'       \code{rec_region_prop_spec = "no_dispersal"} and \code{n_pop > 1}
#'     \item \code{"est_shared_r"}: One set per population, shared across its regions
#'     \item \code{"est_shared_pop_r"}: One set shared across populations and regions
#'     \item \code{"fix"}: Fixed at the starting values (zero unless \code{ln_InitDevs} is
#'       supplied through \code{...}). Not allowed when \code{rec_dd = "global"} and
#'       \code{n_regions > 1}
#'   }
#'   Not used under \code{InitDevs_type = "equil"}.
#' @param InitDevs_sex_spec How initial age deviations are shared across sexes
#'   (default = \code{"est_shared_s"}). Options:
#'   \itemize{
#'     \item \code{"est_shared_s"}: One curve shared by all sexes
#'     \item \code{"est_all"}: One curve per sex (requires \code{n_sexes > 1})
#'   }
#' @param RecDevs_spec How \code{ln_RecDevs} \code{[n_pop x n_regions x n_years]} is
#'   estimated (default = \code{NULL}). Options:
#'   \itemize{
#'     \item \code{NULL}: Estimated by population, region and year. Not allowed when
#'       \code{rec_region_prop_spec = "no_dispersal"} and \code{n_pop > 1}
#'     \item \code{"est_shared_r"}: One series per population, shared across its regions
#'     \item \code{"est_shared_pop_r"}: One series shared across populations and regions
#'     \item \code{"fix"}: Fixed at the starting values (zero unless \code{ln_RecDevs} is
#'       supplied through \code{...}). Not allowed when \code{rec_dd = "global"} and
#'       \code{n_regions > 1}
#'   }
#' @param RecDevs_model Process error model for the recruitment deviations
#'   (default = \code{"iid"}). Options:
#'   \itemize{
#'     \item \code{"iid"} (\code{1}): Independent
#'     \item \code{"rw"} (\code{2}): Random walk, with the first year set by
#'       \code{RecDevs_rw_init_sigma}
#'     \item \code{"ar1"} (\code{3}): AR1 with correlation \code{RecDevs_rho}
#'     \item \code{"dsem"}: From the DSEM in \code{\link{Setup_Mod_DSEM}}. Requires
#'       \code{sigmaR_spec = "fix"} and no bias ramp
#'   }
#'   \code{"rw"} and \code{"ar1"} cannot be used with \code{do_rec_bias_ramp = 1} or
#'   \code{RecDevs_pen_center = "own_mean"}.
#' @param RecDevs_rho_spec How \code{RecDevs_rho} \code{[n_pop x n_regions]} is estimated
#'   (default = \code{"fix"}). Only used under \code{RecDevs_model = "ar1"}. Options:
#'   \itemize{
#'     \item \code{"est_all"}: Estimated by population and region
#'     \item \code{"est_shared_pop"}, \code{"est_shared_r"}, \code{"est_shared_pop_r"}:
#'       Shared across populations, regions, or both
#'     \item \code{"fix"}: Fixed at the starting values
#'   }
#' @param RecDevs_rw_init_sigma Standard deviation for the first year of a random walk
#'   (default = \code{5}). \code{NA} starts the walk at zero. Only used under
#'   \code{RecDevs_model = "rw"}.
#' @param RecDevs_pen_center Center of the recruitment deviation penalty
#'   (default = \code{"fixed"}). Options:
#'   \itemize{
#'     \item \code{"fixed"}: Zero, or the bias correction \eqn{-\sigma_R^2/2}
#'     \item \code{"own_mean"}: The mean of the estimated deviations. Cannot be used with
#'       \code{do_rec_bias_ramp = 1}
#'   }
#' @param Use_rec_level_pen Whether the log recruitment series is penalized, on top of the
#'   deviation penalty (default = \code{0}). Options: \code{0} (no) or \code{1} (yes).
#' @param rec_level_pen_sigma Standard deviation of the recruitment level penalty
#'   (default = \code{1}).
#' @param rec_level_pen_center Center of the recruitment level penalty
#'   (default = \code{"own_mean"}). Options: \code{"own_mean"} (the mean of the log
#'   recruitment series) or \code{"fixed"} (zero).
#' @param rec_level_pen_yrs Calendar years the recruitment level penalty applies to
#'   (default = \code{NULL}, all years).
#' @param Use_init_sex_pen Whether the initial age deviations of each later sex are
#'   penalized toward those of the first sex (default = \code{0}). Requires
#'   \code{n_sexes > 1} and \code{InitDevs_sex_spec = "est_all"}.
#' @param init_sex_pen_sigma Standard deviation of the initial sex penalty
#'   (default = \code{1}).
#' @param sr_penalty Stock-recruitment curve fit as a penalty on recruitment, without
#'   generating recruitment (default = \code{"none"}). Options: \code{"none"}, \code{"bh"}
#'   or \code{"ricker"}. Only valid under \code{rec_model = "mean_rec"}.
#' @param sr_pen_sigma Standard deviation of the stock-recruitment penalty
#'   (default = \code{1}).
#' @param sr_pen_yrs Calendar years the stock-recruitment penalty applies to
#'   (default = \code{NULL}, all years after the first \code{rec_lag} years).
#' @param sr_R0_spec Where the scale of the stock-recruitment penalty curve comes from
#'   (default = \code{"shared"}). Options:
#'   \itemize{
#'     \item \code{"shared"}: \code{ln_global_R0}
#'     \item \code{"est"}: Its own parameter, \code{ln_sr_R0}
#'     \item \code{"rinit"}: \code{ln_rinit} (requires \code{use_rinit = 1})
#'   }
#' @param InitDevs_pen_center Center of the initial age deviation penalty
#'   (default = \code{"fixed"}). Options: \code{"fixed"} (zero, or the bias correction) or
#'   \code{"own_mean"} (the mean of the estimated deviations).
#' @param h_spec How \code{steepness_h} \code{[n_pop x n_regions]} is estimated
#'   (default = \code{NULL}). Steepness is on the logit scale, bounded between 0.2 and 1.
#'   Ignored under \code{rec_model = "mean_rec"}, unless \code{sr_penalty} is used.
#'   Options:
#'   \itemize{
#'     \item \code{NULL}: Estimated by population when \code{n_pop > 1}, or by region when
#'       \code{n_pop = 1}. Not allowed under \code{rec_dd = "global"}
#'     \item \code{"est_shared_r"}: One value per population, shared across regions. Not
#'       allowed when \code{rec_dd = "global"} and \code{n_pop > 1}
#'     \item \code{"est_shared_pop_r"}: One value shared across populations and regions
#'     \item \code{"fix"}: Fixed at the starting values
#'   }
#' @param sgl_seas_spawning_movement Spawning movement
#'   \code{[n_pop x n_regions x n_regions x n_years x n_ages x n_sexes]}, where the
#'   proportions leaving a region sum to one over the regions they arrive in
#'   (default = \code{NULL}, complete natal homing). Used when \code{use_spawning_movement}
#'   turns it on.
#' @param use_spawning_movement Whether \code{sgl_seas_spawning_movement} is applied when
#'   spawning biomass is counted, with more than one population (default =
#'   \code{NULL}).
#'   \describe{
#'     \item{\code{NULL}}{On in a single-season model and off in a seasonal one, where fish
#'       reach their natal region through the movement matrices.}
#'     \item{\code{1} or \code{TRUE}}{On. In a seasonal model it applies in \code{spawn_seas},
#'       so a population counts its fish in several regions toward the spawning biomass at
#'       its natal region while they stay where they are, exposed to that region's fleets.}
#'     \item{\code{0} or \code{FALSE}}{Off. Fish spawn where they are.}
#'   }
#'   Under \code{move_timing = 0} fish are counted in the spawning region before the
#'   mortality up to \code{t_spawn}, which then takes that region's rates; under \code{1} and
#'   \code{2} after it. Must be \code{0} or \code{NULL} when \code{n_pop = 1}, where
#'   \code{rec_dd = "global"} sums spawning biomass over regions instead.
#' @param t_spawn Fraction of \code{spawn_seas} elapsed before spawning
#'   (default = \code{0}). \code{0} spawns before any mortality and \code{1} after all of
#'   it.
#' @param stray_rate_spec How \code{stray_rate_pars} \code{[n_pop x max_stray_blocks]} is
#'   estimated, on the logit scale (default = \code{"fix"}). Ignored when
#'   \code{use_fixed_stray_rate = 1} or \code{n_pop = 1}. Options:
#'   \itemize{
#'     \item \code{"est_all"}: Estimated by population and block
#'     \item \code{"est_shared_pop"}: Estimated by block, shared across populations
#'       (requires the same blocks for every population)
#'     \item \code{"fix"}: Fixed at the starting values
#'   }
#' @param stray_rate_blocks Time blocks for stray rates, one per population (default = one
#'   block each). Specified as \code{"none_Pop_x"} or \code{"Block_k_Year_a-b_Pop_x"}, where
#'   \code{"terminal"} can be used as the end year.
#' @param use_fixed_stray_rate Whether stray rates come from \code{fixed_stray_rate}
#'   (default = \code{1} when \code{stray_rate_spec = "fix"}, else \code{0}).
#' @param fixed_stray_rate Fixed stray rates \code{[n_pop x n_years]}, between 0 and 1
#'   (default = \code{0}).
#' @param use_stray_rate_prior Whether beta priors are used on stray rates
#'   (default = \code{0}). Requires \code{n_pop > 1} and \code{use_fixed_stray_rate = 0}.
#'   Note that stray rates are generally not identifiable from fisheries data alone, so a
#'   prior should be used when they are estimated.
#' @param stray_rate_prior Data frame of stray rate priors with columns \code{pop},
#'   \code{block}, \code{mu} (between 0 and 1) and \code{sd} (default = \code{NULL}).
#' @param spawn_seas Season in which spawning occurs (default = \code{1}).
#' @param sexratio_spec How \code{sexratio_pars} \code{[n_pop x n_regions x n_blocks]} is
#'   estimated, on the logit scale (default = \code{"fix"}). Must be \code{"fix"} when
#'   \code{n_sexes = 1}. Options:
#'   \itemize{
#'     \item \code{"est_all"}: Estimated by population, region and block. Not allowed when
#'       \code{rec_region_prop_spec = "no_dispersal"} and \code{n_pop > 1}
#'     \item \code{"est_shared_r"}: Estimated by population and block, shared across
#'       regions
#'     \item \code{"est_shared_pop_r"}: Estimated by block, shared across populations and
#'       regions (requires the same blocks for every population and region)
#'     \item \code{"fix"}: Fixed at the starting values (a sex ratio of 0.5 by default)
#'   }
#' @param sexratio_blocks Time blocks for the sex ratio, one per population and region
#'   (default = one block each). Specified as \code{"none_Pop_x_Region_x"} or
#'   \code{"Block_k_Year_a-b_Pop_x_Region_x"}, where \code{"terminal"} can be used as the
#'   end year.
#' @param use_rinit Whether a separate initial recruitment \code{ln_rinit} is estimated for
#'   the initial age structure (default = \code{0}, \code{ln_global_R0} is used).
#' @param init_age_devs_shared Older form of shared ages in \code{InitDevs_ages}, an
#'   integer vector of length \code{n_ages - 1} (default = \code{NULL}). Required under
#'   \code{equil_init_age_strc = "stoch_shared_ages"}.
#' @param R0_blocks Time blocks for \code{R0}, one per population (default = \code{NULL},
#'   one block). Specified as \code{"none_Pop_p"} or \code{"Block_b_Year_a-e_Pop_p"} with
#'   year indices, where \code{"terminal"} can be used as the end year. Under a
#'   stock-recruitment relationship, \code{S0} changes at each block.
#' @param R0_ref_block Block whose \code{R0} is used where a single value is needed, such as
#'   the initial age structure, the \code{R0} prior, the \code{ln_rinit} penalty, and the
#'   stock-recruitment curve of the MSY reference points and projections
#'   (default = \code{1}).
#' @param use_r0_prior Whether a lognormal prior is used on \code{R0} (default = \code{0}).
#' @param r0_prior Data frame of \code{R0} priors with columns \code{pop}, \code{mu}
#'   (natural scale) and \code{sd} (log scale) (default = \code{NULL}). Required when
#'   \code{use_r0_prior = 1}.
#' @param Use_rinit_pen Whether \eqn{\log(R_{init} / R_0)} is penalized
#'   (default = \code{0}). Requires \code{use_rinit = 1}.
#' @param rinit_pen_sd Standard deviation of the \code{ln_rinit} penalty on the log scale
#'   (default = \code{1}).
#' @param ... Optional starting values: \code{ln_global_R0} \code{[n_pop x n_R0_blocks]},
#'   \code{ln_sr_R0} \code{[n_pop]}, \code{ln_rinit} \code{[n_pop]},
#'   \code{rec_region_prop_pars} \code{[n_pop x (n_regions - 1)]}, \code{rec_seas_prop_pars}
#'   \code{[n_pop x (n_seas - 1)]}, \code{steepness_h} \code{[n_pop x n_regions]},
#'   \code{ln_InitDevs} \code{[n_pop x n_regions x (n_ages - 1) x n_sexes]},
#'   \code{ln_RecDevs} \code{[n_pop x n_regions x n_years]}, \code{ln_sigmaR}
#'   \code{[2 x n_pop x n_regions]}, \code{sexratio_pars}
#'   \code{[n_pop x n_regions x n_blocks]}, \code{RecDevs_rho} \code{[n_pop x n_regions]},
#'   \code{stray_rate_pars} \code{[n_pop x max_stray_blocks]} and \code{init_F_par}
#'   \code{[n_regions x n_seas x n_fish_fleets]}.
#' @param rec_pop_prop Proportion of the recruits in each population \code{[n_pop]}, above 0 and
#'   summing to 1 (default = \code{NULL}). Required with several populations under
#'   \code{rec_dd = "global"}, where they are one stock with one stock-recruitment curve
#'   (e.g., fish that settle at different times of year and grow from then on).
#'   \code{ln_global_R0} is then the total over populations.
#' @param rec_pop_prop_spec Whether those proportions are estimated (default = \code{"fix"}).
#'   Options: \code{"fix"} or \code{"est"}, which starts them at \code{rec_pop_prop}.
#'   Estimated on the multinomial logit scale as \code{rec_pop_prop_pars}
#'   \code{[n_pop - 1]}, relative to the first population.
#' @param rec_pop_prop_model Yearly deviations on the population proportions
#'   (default = \code{"none"}). A population's proportion is multiplied by
#'   \eqn{\exp(\epsilon)}, then the proportions are divided by their sum, with no deviation
#'   for the first population. They change which population the recruits go to and not the
#'   total, so \code{RecDevs_spec} must be \code{"est_shared_pop_r"} (one total deviation) or
#'   \code{"fix"}. The initial age structure, unfished spawning biomass and the
#'   stock-recruitment curve use \code{rec_pop_prop}. Projections and MSY reference points
#'   split recruits by the mean over the years they average the biologicals over. Options:
#'   \itemize{
#'     \item \code{"none"} (\code{1}): No deviations
#'     \item \code{"iid"} (\code{2}): Independent across years
#'     \item \code{"rw"} (\code{3}): Random walk, starting from zero
#'     \item \code{"ar1"} (\code{4}): First-order autoregressive
#'   }
#'   The deviations are \code{rec_pop_prop_devs} \code{[(n_pop - 1) x n_years]}, which can be
#'   integrated out as random effects.
#' @param rec_pop_prop_dev_pops Populations with those deviations, which cannot include the
#'   first (default = \code{NULL}, every one after it).
#' @param rec_pop_prop_dev_yrs Year indices with a deviation (default = \code{NULL}, every
#'   year). Other years are fixed at zero.
#' @param sigma_rec_pop_prop_spec How the standard deviation of those deviations
#'   (\code{ln_sigma_rec_pop_prop}, \code{[n_pop - 1]}) is estimated
#'   (default = \code{"est_shared_pop"}). Options: \code{"est_all"} (by population),
#'   \code{"est_shared_pop"} or \code{"fix"} (at its starting value, \code{log(0.1)} by
#'   default).
#' @param rec_pop_prop_rho_spec How the AR1 correlation of those deviations
#'   (\code{rec_pop_prop_rho}) is estimated, with the options of
#'   \code{sigma_rec_pop_prop_spec} (default = \code{"est_shared_pop"}).
#' @param use_rec_pop_prop_prior Whether a Dirichlet prior is used on the proportions
#'   (default = \code{0}). Options: \code{0} (no) or \code{1} (yes).
#' @param rec_pop_prop_prior Concentration of that prior for each population \code{[n_pop]}
#'   (default = \code{NULL}).
#' @param ln_global_R0_spec Whether \code{ln_global_R0} is estimated
#'   (default = \code{"est"}). Options: \code{"est"} or \code{"fix"}. Under
#'   \code{rec_model = "mean_rec"}, a random walk with \code{dont_pen_recdev_first >= 1} is
#'   only allowed when \code{ln_global_R0} is fixed.
#'
#' @return Updated \code{input_list} with recruitment data, parameters and mapping.
#'
#' @family Model Setup
#' @export Setup_Mod_Rec
Setup_Mod_Rec <- function(input_list,
                          rec_model,
                          rec_dd = "global",
                          rec_lag = 1,
                          SR_ref_yr = 1,
                          Use_h_prior = 0,
                          h_prior = NULL,
                          rec_region_prop_spec = NULL,
                          use_rec_region_prop_prior = 0,
                          rec_region_prop_prior = NULL,
                          rec_seas_prop_spec = "fix",
                          use_rec_seas_prop_prior = 0,
                          rec_seas_prop_prior = NULL,
                          use_fixed_rec_seas_prop = 1,
                          fixed_rec_seas_prop = {
                            rec_seas_prop = array(0, dim = c(input_list$data$n_pop, input_list$data$n_seas))
                            rec_seas_prop[, 1] <- 1
                            rec_seas_prop
                          },
                          rec_seas_prop_model = "none",
                          rec_seas_prop_devs_spec = "est_all",
                          rec_seas_prop_dev_yrs = NULL,
                          sigma_rec_seas_prop_spec = "est_shared_pop_seas",
                          rec_seas_prop_rho_spec = "est_shared_pop_seas",
                          rec_settle_frac = NULL,
                          rec_pop_prop = NULL,
                          rec_pop_prop_spec = "fix",
                          use_rec_pop_prop_prior = 0,
                          rec_pop_prop_prior = NULL,
                          rec_pop_prop_model = "none",
                          rec_pop_prop_dev_pops = NULL,
                          rec_pop_prop_dev_yrs = NULL,
                          sigma_rec_pop_prop_spec = "est_shared_pop",
                          rec_pop_prop_rho_spec = "est_shared_pop",
                          do_rec_bias_ramp = 0,
                          bias_year = NULL,
                          max_bias_ramp_fct = 1,
                          sigmaR_switch = 1,
                          dont_est_recdev_last = 0,
                          dont_pen_recdev_first = 0,
                          init_age_strc = 2,
                          InitDevs_type = NULL,
                          InitDevs_ages = NULL,
                          Use_InitDevs_pen = NULL,
                          equil_init_age_strc = 1,
                          init_F_prop =array(0, dim = c(input_list$data$n_regions, input_list$data$n_seas, input_list$data$n_fish_fleets)),
                          init_F_form = "prop",
                          init_F_spec = "fix",
                          sigmaR_spec = "est_all",
                          InitDevs_spec = NULL,
                          InitDevs_sex_spec = "est_shared_s",
                          RecDevs_spec = NULL,
                          RecDevs_model = "iid",
                          RecDevs_rho_spec = "fix",
                          RecDevs_rw_init_sigma = 5,
                          RecDevs_pen_center = "fixed",
                          Use_rec_level_pen = 0,
                          rec_level_pen_sigma = 1,
                          rec_level_pen_center = "own_mean",
                          rec_level_pen_yrs = NULL,
                          Use_init_sex_pen = 0,
                          init_sex_pen_sigma = 1,
                          sr_penalty = "none",
                          sr_pen_sigma = 1,
                          sr_pen_yrs = NULL,
                          sr_R0_spec = "shared",
                          InitDevs_pen_center = "fixed",
                          h_spec = NULL,
                          sgl_seas_spawning_movement = NULL,
                          use_spawning_movement = NULL,
                          t_spawn = 0,
                          stray_rate_spec = "fix",
                          stray_rate_blocks = paste0("none_Pop_", seq_len(input_list$data$n_pop)),
                          use_fixed_stray_rate = if(stray_rate_spec != 'fix') 0 else 1,
                          fixed_stray_rate = array(0, dim = c(input_list$data$n_pop, length(input_list$data$years))),
                          use_stray_rate_prior = 0,
                          stray_rate_prior = NULL,
                          spawn_seas = 1,
                          sexratio_spec = 'fix',
                          sexratio_blocks = {
                            grid <- expand.grid(region = 1:input_list$data$n_regions, pop = 1:input_list$data$n_pop)
                            blks <- paste0("none_Pop_", grid$pop, "_Region_", grid$region)
                            blks
                          },
                          use_rinit = 0,
                          init_age_devs_shared = NULL,
                          R0_blocks = NULL,
                          R0_ref_block = 1,
                          use_r0_prior = 0,
                          r0_prior = NULL,
                          Use_rinit_pen = 0,
                          rinit_pen_sd = 1,
                          ...,
                          ln_global_R0_spec = "est"
                          ) {

  # define stuff so not overidden
  sigmaR_given <- !missing(sigmaR_spec)
  dont_est_recdev_last_given <- dont_est_recdev_last

  messages_list <<- character(0)
  starting_values <- list(...)
  if(input_list$store_config) input_list$config$Setup_Mod_Rec <- mget(names(formals()))[-1]

  # left NULL, these are stored as NA, which is how the model reads an input that is not given
  if(is.null(bias_year)) bias_year <- NA
  if(is.null(sgl_seas_spawning_movement)) sgl_seas_spawning_movement <- NA # filled in as complete natal homing below

  # get dimensions
  n_yrs <- length(input_list$data$years) # number of years
  n_regions <- input_list$data$n_regions # number of regions
  n_fish_fleets <- input_list$data$n_fish_fleets # number of fishery fleets
  n_pop <- input_list$data$n_pop # number of populations
  n_seas <- input_list$data$n_seas # number of seasons
  n_sexes <- input_list$data$n_sexes # number of sexes
  n_ages <- length(input_list$data$ages) # number of ages

  # Convert character inputs to numeric codes for init_age_strc and equil_init_age_strc
  init_age_strc <- convert_to_numeric(init_age_strc, list(iterative = 0, scalar_no_move = 1, matrix = 2, scalar_plus_only = 3, free = 4))
  equil_init_age_strc <- convert_to_numeric(equil_init_age_strc, list(equil = 0, stoch_no_plus = 1, stoch_all = 2,
                                                                      stoch_shared_ages = 3, stoch_all_no_pen = 4))

  # the initial abundance options, in the new form or the older one, read into the codes the model reads
  init_devs_codes <- read_init_devs_options(
    init_age_strc = init_age_strc,
    equil_init_age_strc = equil_init_age_strc,
    init_age_devs_shared = init_age_devs_shared,
    InitDevs_type = InitDevs_type,
    InitDevs_ages = InitDevs_ages,
    Use_InitDevs_pen = Use_InitDevs_pen,
    n_ages = n_ages
  )
  init_age_strc <- init_devs_codes$init_age_strc
  equil_init_age_strc <- init_devs_codes$equil_init_age_strc
  init_age_devs_shared <- init_devs_codes$init_age_devs_shared
  Use_InitDevs_pen <- init_devs_codes$Use_InitDevs_pen

  # options can be names or integer codes, so codes become names here
  rec_model_codes <- list(mean_rec = 0, bh_rec = 1, ricker_rec = 2)
  rec_dd_codes <- list(local = 0, global = 1)
  RecDevs_model_codes <- list(iid = 1, rw = 2, ar1 = 3, dsem = 1) # dsem uses iid's code
  rec_model <- convert_to_name(rec_model, rec_model_codes, "rec_model")
  rec_dd <- convert_to_name(rec_dd, rec_dd_codes, "rec_dd")
  RecDevs_model <- convert_to_name(RecDevs_model, RecDevs_model_codes, "RecDevs_model")

  # Setting up the initial fishing mortality ----------------------------------------
  if(!(length(init_F_form) == 1 && init_F_form %in% c("prop", "abs"))) {
    stop("init_F_form must be 'prop' (a proportion of the mean F) or 'abs' (an absolute F), but was: ", paste(init_F_form, collapse = ", "))
  }
  if(!(length(init_F_spec) == 1 && init_F_spec %in% c("fix", "est"))) {
    stop("init_F_spec must be 'fix' or 'est', but was: ", paste(init_F_spec, collapse = ", "))
  }

  init_F_form_num <- convert_to_numeric(init_F_form, list(prop = 0, abs = 1))
  init_F_est      <- convert_to_numeric(init_F_spec, list(fix = 0, est = 1))

  # a free initial age structure has no equilibrium to project under an initial F, so init_F_par
  # would never be used
  if(init_F_est == 1 && init_age_strc == 4) {
    stop("init_F_spec = 'est' with init_age_strc = 'free' (InitDevs_type = 'free') leaves init_F_par unidentified: the free ",
         "initialization takes the numbers at age 2 and older as exp(ln_InitDevs), so no ",
         "equilibrium is projected under an initial F and init_F_par never reaches the objective. ",
         "Use init_F_spec = 'fix' here, or an equilibrium init_age_strc if the initial F is meant to ",
         "set the age structure.")
  }

  init_F_dim <- c(n_regions, n_seas, n_fish_fleets)
  init_F_off <- if(init_F_form_num == 0) stats::qlogis(1e-10) else log(1e-100)

  if("init_F_par" %in% names(starting_values)) {
    input_list$par$init_F_par <- array(starting_values$init_F_par, dim = init_F_dim)
  } else if(!all(init_F_prop == 0)) {
    # For backwards compatibility, because init_F_prop was a data array of proportions of mean F.
    if(!all(dim(init_F_prop) == init_F_dim)) {
      stop("init_F_prop must have dimensions [n_regions, n_seas, n_fish_fleets] = [", paste(init_F_dim, collapse = ", "), "]")
    }
    if(any(init_F_prop < 0)) stop("init_F_prop cannot be negative")
    if(init_F_form_num != 0) {
      stop("init_F_prop is a proportion of the mean F, so it requires init_F_form = 'prop'. Supply init_F_par instead to specify an absolute initialization F.")
    }
    if(any(init_F_prop >= 1)) {
      stop("init_F_prop must be < 1: it is now transformed with plogis, which bounds the proportion to (0, 1). Use init_F_form = 'abs' if the initialization F should exceed the mean F.")
    }
    input_list$par$init_F_par <- array(stats::qlogis(pmax(init_F_prop, 1e-10)), dim = init_F_dim)
  } else {
    input_list$par$init_F_par <- array(init_F_off, dim = init_F_dim)
    if(init_F_est == 1) {
      stop("init_F_spec = 'est' but no starting value was given; supply init_F_par (estimating from an effectively-zero start is degenerate)")
    }
  }
  input_list$map$init_F_par <- factor(if(init_F_est == 1) seq_len(prod(init_F_dim)) else rep(NA, prod(init_F_dim)))

  collect_message("Initialization F is ", ifelse(init_F_est == 1, "estimated", "fixed"), " as ",
                  ifelse(init_F_form_num == 0, "a proportion of the mean F (moves with ln_F_mean)", "an absolute F (independent of ln_F_mean)"), ".")

  # Recruitment Model Type and Options --------------------------------------

  # Recruitment model
  if(!rec_model %in% names(rec_model_codes)) stop("Invalid recruitment model. Use 'mean_rec', 'bh_rec', or 'ricker_rec'")
  rec_model_val <- rec_model_codes[[rec_model]]
  collect_message("Recruitment is specified as: ", rec_model)

  # Recruitment density dependence
  if(!is.null(rec_dd)) {
    if(!rec_dd %in% names(rec_dd_codes)) stop("Invalid rec_dd. Use 'local' or 'global'")
    rec_dd_val <- rec_dd_codes[[rec_dd]]
    collect_message("Recruitment Density Dependence is specified as: ", rec_dd)
  } else {
    rec_dd_val <- ifelse(rec_model == "mean_rec", 999, 1)
  }

  # Recruitment lag
  if(rec_model != "mean_rec") collect_message("Recruitment and SSB lag is specified as: ", rec_lag)
  if(rec_lag < 0) stop("rec_lag cannot be negative!")

  # Reference year for unfished spawning biomass per recruit
  if(length(SR_ref_yr) != 1 || SR_ref_yr < 1 || SR_ref_yr > n_yrs) {
    stop("SR_ref_yr must be a single year index between 1 and ", n_yrs, ".")
  }
  if(rec_model != "mean_rec") {
    collect_message("Unfished spawning biomass per recruit uses biologicals from year ",
                    input_list$data$years[SR_ref_yr], ".")
  }

  # Seasonal proportions by year, and when in the season recruits settle
  rec_seas_prop_model <- convert_to_name(rec_seas_prop_model, list(none = 1, iid = 2, rw = 3, ar1 = 4), "rec_seas_prop_model") # name or code
  if(!rec_seas_prop_model %in% c("none", "iid", "rw", "ar1")) stop("rec_seas_prop_model must be 'none', 'iid', 'rw' or 'ar1'.")
  if(length(dim(fixed_rec_seas_prop)) == 3) {
    if(any(dim(fixed_rec_seas_prop) != c(n_pop, n_yrs, n_seas))) stop("fixed_rec_seas_prop by year must be [n_pop, n_years, n_seas] = [", n_pop, ", ", n_yrs, ", ", n_seas, "].")
    if(any(abs(apply(fixed_rec_seas_prop, 1:2, sum) - 1) > 1e-6)) stop("fixed_rec_seas_prop must sum to 1 over seasons in every year.")
    if(use_fixed_rec_seas_prop == 1 && rec_seas_prop_model != "none") stop("fixed_rec_seas_prop is already given by year, so rec_seas_prop_model must be 'none'.")
    if(n_seas == 1) fixed_rec_seas_prop <- array(1, dim = c(n_pop, 1)) # one season has nothing to vary
  }
  if(!is.null(rec_settle_frac)) {
    if(length(rec_settle_frac) != n_pop * n_seas || any(rec_settle_frac < 0) || any(rec_settle_frac >= 1)) {
      stop("rec_settle_frac must be [n_pop, n_seas] = [", n_pop, ", ", n_seas, "], the fraction of each season elapsed when its recruits settle, at least 0 and below 1.")
    }
    rec_settle_frac <- array(rec_settle_frac, dim = c(n_pop, n_seas))
    if(all(rec_settle_frac == 0)) rec_settle_frac <- NULL # the start of every season
  }
  if(!is.null(rec_settle_frac)) collect_message("Recruits settle partway through a season, and enter at its start scaled up by natural mortality.")

  # age-0 recruits cannot appear before spawn_seas in the same year. fixed seasonal proportions
  # enforce that here; estimated ones get it from the restricted softmax instead
  if(rec_lag == 0 && spawn_seas > 1 && use_fixed_rec_seas_prop == 1 &&
     any(apply(fixed_rec_seas_prop, c(1, length(dim(fixed_rec_seas_prop))), sum)[, seq_len(spawn_seas - 1)] != 0)) {
    stop("rec_lag = 0 requires fixed_rec_seas_prop to be zero in every season before spawn_seas (age-0 recruits can't predate the spawning event that produced them).")
  }

  # Recruitment regional proportion prior
  if(!use_rec_region_prop_prior %in% c(0,1)) stop("use_rec_region_prop_prior must be 0 or 1")
  if(use_rec_region_prop_prior == 1 && n_regions == 1) stop("Priors should not be applied to recruitment regional proportions when n_regions = 1.")
  if(use_rec_region_prop_prior == 1) {
    required_cols <- c("pop", "alpha")
    missing_cols <- setdiff(required_cols, names(rec_region_prop_prior))
    if(length(missing_cols) > 0) stop("rec_region_prop_prior is missing columns: ", paste(missing_cols, collapse = ", "))
  }
  collect_message("Recruitment regional proportion priors are: ", ifelse(use_rec_region_prop_prior == 1, "Used", "Not Used"))

  # recruitment seasonal priors
  if(!use_rec_seas_prop_prior %in% c(0,1)) stop("use_rec_seas_prop_prior must be 0 or 1")
  if(use_rec_seas_prop_prior == 1 && n_seas == 1) stop("Priors should not be applied to recruitment seasonal proportions when n_seass = 1.")
  if(use_rec_seas_prop_prior == 1) {
    required_cols <- c("pop", "alpha")
    missing_cols <- setdiff(required_cols, names(rec_seas_prop_prior))
    if(length(missing_cols) > 0) stop("rec_seas_prop_prior is missing columns: ", paste(missing_cols, collapse = ", "))
  }
  collect_message("Recruitment seasonal proportion priors are: ", ifelse(use_rec_seas_prop_prior == 1, "Used", "Not Used"))
  collect_message("Recruitment seasonal proportions is: ", ifelse(is.null(rec_seas_prop_spec), "estimated for all dimensions", rec_seas_prop_spec))

  # One curve over several populations
  if(n_pop > 1 && is.null(rec_dd)) stop("When n_pop > 1, rec_dd must be 'local' (a curve for each population) or 'global' (one curve over all of them).")
  pool_pops <- n_pop > 1 && rec_dd == "global"
  if(!use_rec_pop_prop_prior %in% c(0,1)) stop("use_rec_pop_prop_prior must be 0 or 1")
  if(!rec_pop_prop_spec %in% c("fix", "est")) stop("rec_pop_prop_spec must be 'fix' or 'est'")
  if(pool_pops) {
    if(length(rec_pop_prop) != n_pop || any(rec_pop_prop <= 0) || abs(sum(rec_pop_prop) - 1) > 1e-8) {
      stop("When n_pop > 1, rec_dd = 'global' puts every population on one stock-recruitment curve and needs rec_pop_prop, each population's proportion of the recruits (", n_pop, " values above 0 that sum to 1). Use rec_dd = 'local' for a curve by population.")
    }
    if(use_fixed_stray_rate == 0 || any(fixed_stray_rate != 0)) {
      stop("rec_dd = 'global' already adds up the spawning biomass of every population, so stray rates must be fixed at 0.")
    }
    if(use_rec_pop_prop_prior == 1 && (rec_pop_prop_spec == "fix" || length(rec_pop_prop_prior) != n_pop || any(rec_pop_prop_prior <= 0))) {
      stop("use_rec_pop_prop_prior = 1 needs rec_pop_prop_spec = 'est' and rec_pop_prop_prior, a concentration above 0 for each of the ", n_pop, " populations.")
    }
    collect_message("Every population is on one stock-recruitment curve. Their proportions of the recruits are: ", ifelse(rec_pop_prop_spec == "est", "estimated", "fixed"))
  } else if(!is.null(rec_pop_prop) || rec_pop_prop_spec == "est" || use_rec_pop_prop_prior == 1) {
    stop("rec_pop_prop, rec_pop_prop_spec and rec_pop_prop_prior are for several populations on one stock-recruitment curve, which needs n_pop > 1 and rec_dd = 'global'.")
  }


  # Spawning Movement -------------------------------------------------------

  # by default only with one season, where it is the only way fish reach their natal region
  if(is.null(use_spawning_movement)) use_spawning_movement <- as.numeric(n_seas == 1 && n_pop > 1)
  use_spawning_movement <- as.numeric(use_spawning_movement)
  if(length(use_spawning_movement) != 1 || !use_spawning_movement %in% c(0, 1)) stop("use_spawning_movement must be 0 or 1 (or TRUE / FALSE).")
  if(use_spawning_movement == 1 && n_pop == 1) {
    stop("use_spawning_movement = 1 needs more than one population. With one population, rec_dd = 'global' sums spawning biomass over regions.")
  }

  # a matrix only partly given is refused, since filling in complete natal homing would hide the gap
  spawn_move_missing <- is.na(sgl_seas_spawning_movement)
  if(any(spawn_move_missing) && !all(spawn_move_missing)) {
    stop("sgl_seas_spawning_movement has ", sum(spawn_move_missing), " missing values among its ", length(sgl_seas_spawning_movement),
         " fractions. Give every fraction, or sgl_seas_spawning_movement = NULL for complete natal homing.")
  }

  if(all(spawn_move_missing)) {
    natal_region <- input_list$data$natal_region
    arr <- array(0, dim = c(n_pop, n_regions, n_regions, n_yrs, n_ages, n_sexes))
    for(p in seq_len(n_pop)) {
      arr[p, , natal_region[p], , , ] <- 1
    } # end p loop
    tmp_sgl_seas_spawning_movement <- arr
    if(use_spawning_movement == 1 && rec_model_val %in% c(1, 2)) collect_message("Using 100% natal homing rate.")
  } else {
    check_data_dimensions(
      sgl_seas_spawning_movement,
      n_pop = n_pop,
      n_regions = n_regions,
      n_years = n_yrs,
      n_ages = n_ages,
      n_sexes = n_sexes,
      what = 'sgl_seas_spawning_movement'
    )
    check_movement_rows(sgl_seas_spawning_movement, "sgl_seas_spawning_movement") # every region's fish spawn somewhere
    tmp_sgl_seas_spawning_movement <- sgl_seas_spawning_movement
    if(use_spawning_movement == 1 && rec_model_val %in% c(1, 2)) collect_message("Using user input natal homing rate.")
  }


  # Straying Rates ----------------------------------------------------------
  stray_rate_blocks_mat <- array(NA, dim = c(n_pop,
                                             n_yrs))

  for(i in seq_along(stray_rate_blocks)) {

    # parse
    tmp     <- stray_rate_blocks[i]
    tmp_vec <- unlist(strsplit(tmp, "_"))

    if(!tmp_vec[1] %in% c("none", "Block")) {
      stop("stray_rate_blocks not correctly specified. ",
           "Use 'none_Pop_x' or 'Block_k_Year_a-b_Pop_x'.")
    }

    # if none
    if(tmp_vec[1] == "none") {
      pop <- as.numeric(tmp_vec[3])
      stray_rate_blocks_mat[pop, ] <- 1
    }

    # if blocks
    if(tmp_vec[1] == "Block") {
      block_val <- as.numeric(tmp_vec[2])
      pop        <- as.numeric(tmp_vec[6])
      if(!str_detect(tmp, "terminal")) {
        year_range <- as.numeric(unlist(strsplit(tmp_vec[4], "-")))
        yrs        <- year_range[1]:year_range[2]
      } else {
        yrs <- as.numeric(unlist(strsplit(tmp_vec[4], "-"))[1]):n_yrs
      }
      stray_rate_blocks_mat[pop, yrs] <- block_val
    }
  } # end i loop

  for(p in seq_len(n_pop)) {
    collect_message("Stray rates for population ", p, " specified with ", length(unique(stray_rate_blocks_mat[p, ])), " block(s).")
  } # end p loop

  # validate priors
  if(!use_stray_rate_prior %in% c(0, 1)) stop("use_stray_rate_prior must be 0 or 1")
  if(use_stray_rate_prior == 1 && n_pop == 1) {
    stop("Stray rate priors are not applicable when n_pop == 1.")
  }
  if(use_stray_rate_prior == 1 && use_fixed_stray_rate == 1) {
    stop("use_stray_rate_prior == 1 but use_fixed_stray_rate == 1 - stray_rate_pars are not estimated so a prior has no effect.")
  }
  if(use_stray_rate_prior == 1) {
    required_cols <- c("pop", "block", "mu", "sd")
    missing_cols  <- setdiff(required_cols, names(stray_rate_prior))
    if(length(missing_cols) > 0) {
      stop("stray_rate_prior is missing columns: ", paste(missing_cols, collapse = ", "))
    }
    if(any(stray_rate_prior$mu <= 0 | stray_rate_prior$mu >= 1)) {
      stop("stray_rate_prior$mu must be in (0, 1).")
    }
  }
  collect_message("Stray rate prior is: ", ifelse(use_stray_rate_prior == 1, "Used", "Not Used"))

  # Steepness Settings ------------------------------------------------------
  if(rec_model %in% c("bh_rec", "ricker_rec")) {
    if(!Use_h_prior %in% c(0, 1)) stop("Use_h_prior must be 0 or 1")
    if(Use_h_prior == 1) {
      required_cols <- c("pop", "region", "mu", "sd")
      missing_cols <- setdiff(required_cols, names(h_prior))
      if(length(missing_cols) > 0) stop("h_prior is missing columns: ", paste(missing_cols, collapse = ", "))
    }
    collect_message("Steepness priors are: ", ifelse(Use_h_prior == 1, "Used", "Not Used"))
  }


  # Sex Ratio Options ---------------------------------------------
  sexratio_blocks_mat <- array(NA, dim = c(n_pop, n_regions, n_yrs))

  for(i in seq_along(sexratio_blocks)) {

    # Extract out components from list
    tmp <- sexratio_blocks[i]
    tmp_vec <- unlist(strsplit(tmp, "_"))

    if(!tmp_vec[1] %in% c("none", "Block")) {
      stop("Sex Ratio Blocks not correctly specified. This should be either none_Pop_x_Region_x or Block_x_Year_x-y_Pop_x_Region_x")
    }

    # extract out fleets if constant
    if(tmp_vec[1] == "none") {
      pop <- as.numeric(tmp_vec[3]) # get pop index
      region <- as.numeric(tmp_vec[5]) # get region index
      sexratio_blocks_mat[pop, region,] <- 1 # input sex ratio time block
    }

    if(tmp_vec[1] == "Block") {

      block_val <- as.numeric(tmp_vec[2]) # get block value
      pop <- as.numeric(tmp_vec[6]) # get pop value
      region <- as.numeric(tmp_vec[8]) # get region value

      # get year ranges
      if(!str_detect(tmp, "terminal")) { # if not terminal year
        year_range <- as.numeric(unlist(strsplit(tmp_vec[4], "-")))
        years <- year_range[1]:year_range[2] # get sequence of years
      } else { # if terminal year
        year_range <- unlist(strsplit(tmp_vec[4], '-'))[1] # get year range
        years <- as.numeric(year_range):n_yrs # get sequence of years
      }

      sexratio_blocks_mat[pop,region,years] <- block_val # input sex ratio time block
    }

  } # end i loop

  for(p in 1:n_pop) {
    for(r in 1:n_regions) {
      collect_message("Sex Ratios specified with ", length(unique(sexratio_blocks_mat[p,r,])), " block for population ", p, " and region ", r)
    } # end r loop
  } # end p loop

  # Input Validation --------------------------------------------------------

  # Helper function
  check_in <- function(x, valid, name) {
    if(!x %in% valid) stop(name, " must be one of: ", paste(valid, collapse = ", "))
  }

  # Validation
  check_in(do_rec_bias_ramp, 0:1, "do_rec_bias_ramp")
  check_in(init_age_strc, 0:4, "init_age_strc")
  if(!is.numeric(sigmaR_switch)) stop("sigmaR_switch must be numeric")
  if(max_bias_ramp_fct > 1 || max_bias_ramp_fct < 0) stop("max_bias_ramp_fct must be between 0 and 1")

  # print messages
  collect_message("Recruitment Bias Ramp is: ", ifelse(do_rec_bias_ramp == 0, "Off", 'On'))
  init_age_methods <- c("Iterated",
                        "No Movement and Scalar Geometric Series",
                        "Movement and Matrix Geometric Series",
                        "Movement but Scalar Geometric Series for plus group",
                        "Free (deviations are the numbers at age, no equilibrium)")
  collect_message("Initial Age Structure is: ", init_age_methods[init_age_strc + 1])
  if(sigmaR_switch > 1) collect_message("Sigma R switches from an early period value to a late period value at year: ", sigmaR_switch)
  collect_message("Recruitment deviations for ", ifelse(dont_est_recdev_last == 0, "every year are estimated", paste("terminal year not estimated -", dont_est_recdev_last)))
  if(dont_est_recdev_last != 0 && input_list$data$n_proj_yrs_devs != 0) {
    warning(
      "Recruitment deviations were specified to not be estimated for the last ",
      dont_est_recdev_last,
      " years, but n_proj_yrs_devs != 0. Because projected deviations are still computed (penalized toward the mean), those `unestimated` years are still effectively estimated. Setting dont_est_recdev_last to 0, which changes the fit."
    )
    dont_est_recdev_last <- 0 # overwrite at 0
  }

  # Populate Data List ------------------------------------------------------

  # # input variables into data list
  collect_message("Spawning season occurs in season ", spawn_seas)
  input_list$data$spawn_seas <- spawn_seas
  input_list$data$sgl_seas_spawning_movement <- tmp_sgl_seas_spawning_movement
  input_list$data$use_spawning_movement <- use_spawning_movement
  input_list$data$rec_model <- rec_model_val
  input_list$data$rec_dd <- rec_dd_val
  input_list$data$rec_lag <- rec_lag
  input_list$data$SR_ref_yr <- SR_ref_yr
  input_list$data$Use_h_prior <- Use_h_prior
  input_list$data$h_prior <- h_prior
  input_list$data$do_rec_bias_ramp <- do_rec_bias_ramp
  input_list$data$bias_year <- bias_year
  input_list$data$sigmaR_switch <- sigmaR_switch
  input_list$data$init_age_strc <- init_age_strc
  if(!RecDevs_pen_center %in% c("fixed", "own_mean")) stop("RecDevs_pen_center must be fixed or own_mean")
  if(!InitDevs_pen_center %in% c("fixed", "own_mean")) stop("InitDevs_pen_center must be fixed or own_mean")
  if(RecDevs_pen_center == "own_mean" && do_rec_bias_ramp == 1) {
    stop("RecDevs_pen_center = own_mean estimates the deviations' mean from the deviations themselves, which leaves the bias ramp's -sigma^2/2 offset meaningless. Use one or the other.")
  }
  input_list$data$RecDevs_pen_center <- convert_to_numeric(RecDevs_pen_center, list(fixed = 0, own_mean = 1))

  # RecDevs_model checking
  if(!RecDevs_model %in% c("iid", "rw", "ar1", "dsem")) {
    stop("RecDevs_model incorrectly specified. Must be one of 'iid', 'rw', 'ar1', or 'dsem'")
  } else {
    collect_message("RecDevs_model is specified as: ", RecDevs_model)
  }

  # dsem takes over the deviations and their sd, so the ones set here are not used
  if(RecDevs_model == "dsem") {
    if(sigmaR_given && sigmaR_spec != "fix") {
      stop("RecDevs_model = 'dsem' reads sigmaR off the arrows' recruitment sd line, so ln_sigmaR is not read and cannot be estimated. Leave sigmaR_spec out (it is set to 'fix') or set it to 'fix'.")
    }
    if(dont_est_recdev_last_given > 0) {
      stop("RecDevs_model = 'dsem' describes a recruitment deviation in every year, so dont_est_recdev_last must be 0. The arrows then describe the terminal years too; use RecDevs_model = 'iid' to leave them out.")
    }
    if(do_rec_bias_ramp == 1) {
      stop("RecDevs_model = 'dsem' makes the recruitment deviations random effects under the arrows, and a random effect takes the full lognormal correction or none: the bias ramp is a device for penalized deviations and has nothing to act on. Leave do_rec_bias_ramp at 0, and say no correction with bias_correct_pe = 'none' in Setup_Mod_Dim.")
    }
    sigmaR_spec <- "fix"
    input_list$data$dsem_declared <- union(input_list$data$dsem_declared, "rec")
    collect_message("RecDevs_model = 'dsem': the recruitment deviations' density and sd come from Setup_Mod_DSEM. sigmaR is read off the arrows' recruitment sd line (the initial age deviations read it too) and ln_sigmaR is not read. The linked deviations take the whole lognormal correction or none, on bias_correct_pe alone.")
  }

  # guard against bias correction w/ random walk
  if(RecDevs_model == "rw" && do_rec_bias_ramp == 1) {
    stop("RecDevs_model = 'rw' has no stationary variance, so there is no lognormal correction for the bias ramp to act on. Set do_rec_bias_ramp = 0, or use RecDevs_model = 'iid'.")
  }

  # guard against bias ramp w/ ar1, unless bias_year leaves the ramp at zero everywhere (an off switch)
  if(RecDevs_model == "ar1" && do_rec_bias_ramp == 1) {
    ar1_ramp <- get_rec_bias_ramp(do_rec_bias_ramp, bias_year, n_yrs, max_bias_ramp_fct)
  } else {
    ar1_ramp <- 0
  }
  if(RecDevs_model == "ar1" && do_rec_bias_ramp == 1 && any(ar1_ramp != 0)) {
    stop("RecDevs_model = 'ar1' centers its deviations on minus one half the stationary variance, and takes that in full or not at all, so the bias ramp has nothing to act on. Set do_rec_bias_ramp = 0 for the full correction, or move bias_year past the last year for none.")
  }

  # a missing breakpoint would leave the ramp at zero there, i.e., no bias correction and no sign of it
  if(do_rec_bias_ramp == 1 && (length(bias_year) != 4 || anyNA(bias_year))) {
    stop("do_rec_bias_ramp = 1 needs bias_year, the four breakpoints of the ramp (start of the ascending ramp, start of full correction, ",
         "start of the descending ramp, end of the descending ramp). Give all four, or set do_rec_bias_ramp = 0 for full correction in every year.")
  }

  if(RecDevs_model %in% c("rw", "ar1") && RecDevs_pen_center == "own_mean") {
    stop("RecDevs_model = '", RecDevs_model, "' centers each deviation on the previous one, so there is no single mean for RecDevs_pen_center = 'own_mean' to estimate. Use RecDevs_pen_center = 'fixed'.")
  }


  if(RecDevs_model %in% c("rw", "ar1") && sigmaR_spec == "fix") {
    warning("RecDevs_model = '", RecDevs_model, "' but sigmaR_spec = 'fix'; the process error standard deviation (ln_sigmaR) driving the ", RecDevs_model, " process is not being estimated. This may be intentional (e.g. fixing sigma at a known value), but if not, consider estimating ln_sigmaR via sigmaR_spec.")
  }

  if(RecDevs_model == "ar1" && RecDevs_rho_spec == "fix") {
    warning("RecDevs_model = 'ar1' but RecDevs_rho_spec = 'fix'; the AR1 correlation parameter (RecDevs_rho) is not being estimated. This may be intentional (e.g. fixing rho at a known value), but if not, consider estimating RecDevs_rho via RecDevs_rho_spec.")
  }

  if(!(length(RecDevs_rw_init_sigma) == 1 && (is.na(RecDevs_rw_init_sigma) || RecDevs_rw_init_sigma > 0))) {
    stop("RecDevs_rw_init_sigma must be a single positive number, or NA to start the walk at zero under its own sigma")
  }

  if(!ln_global_R0_spec %in% c("est", "fix")) stop("ln_global_R0_spec must be est or fix")
  collect_message("ln_global_R0 is specified as: ", ln_global_R0_spec)

  # under mean recruitment a walk penalizes only the change between deviations, so adding a constant
  # to R0 and taking it off every deviation is flat and the hessian comes back singular
  if(rec_model == "mean_rec" && RecDevs_model == "rw" && ln_global_R0_spec == "est" &&
     dont_pen_recdev_first >= 1) {
    stop("rec_model = 'mean_rec' with RecDevs_model = 'rw' and dont_pen_recdev_first = ", dont_pen_recdev_first,
         " leaves ln_global_R0 and the recruitment deviations mutually unidentified: the walk reads only ",
         "the change between deviations and the first year no longer reads their level, so the two trade ",
         "along an exactly flat direction. It needs ln_global_R0_spec = 'fix', which is how SAM writes it, ",
         "with the deviations holding recruitment outright. Set dont_pen_recdev_first = 0 to keep the ",
         "level readable instead.")
  }

  # with the first year still in the penalty the level is readable, but only through that one term,
  # so it is a weak statement rather than an unidentified one
  if(rec_model == "mean_rec" && RecDevs_model == "rw" && ln_global_R0_spec == "est" &&
     dont_pen_recdev_first == 0) {
    warning("rec_model = 'mean_rec' with RecDevs_model = 'rw' leaves the level of log recruitment ",
            "readable only through the first year's deviation, whose standard deviation is ",
            "RecDevs_rw_init_sigma (", RecDevs_rw_init_sigma, "). ln_global_R0 is then weakly identified ",
            "and its standard error will come back near that value. Consider ln_global_R0_spec = 'fix'.")
  }

  # dsem takes a nonzero code so the deviations still reach recruitment, and the dsem gives them
  # their density in place of the penalty
  input_list$data$RecDevs_model <- match(if(RecDevs_model == "dsem") "iid" else RecDevs_model, c("iid", "rw", "ar1")) # 1 = iid, 2 = rw, 3 = ar1
  input_list$data$RecDevs_rw_init_sigma <- RecDevs_rw_init_sigma
  if(!Use_rec_level_pen %in% c(0,1)) stop("Use_rec_level_pen must be 0 or 1")
  if(!rec_level_pen_center %in% c("fixed", "own_mean")) stop("rec_level_pen_center must be fixed or own_mean")
  input_list$data$Use_rec_level_pen <- Use_rec_level_pen
  input_list$data$ln_sigma_rec_level <- log(rec_level_pen_sigma)
  input_list$data$rec_level_pen_center <- convert_to_numeric(rec_level_pen_center, list(fixed = 0, own_mean = 1))
  if(is.null(rec_level_pen_yrs)) {
    input_list$data$rec_level_pen_yrs <- rep(1, n_yrs)
  } else {
    input_list$data$rec_level_pen_yrs <- as.numeric(input_list$data$years %in% rec_level_pen_yrs)
  }
  if(Use_rec_level_pen == 1) collect_message("A recruitment level penalty is applied, centered on: ", rec_level_pen_center)
  if(!Use_init_sex_pen %in% c(0,1)) stop("Use_init_sex_pen must be 0 or 1")
  if(Use_init_sex_pen == 1 && (n_sexes == 1 || InitDevs_sex_spec != "est_all")) {
    stop("Use_init_sex_pen ties each sex's initial age deviations to the first sex's, so it needs n_sexes > 1 and InitDevs_sex_spec = 'est_all'. Under est_shared_s the sexes already read one curve and the tie is identically zero.")
  }
  input_list$data$Use_init_sex_pen <- Use_init_sex_pen
  input_list$data$ln_sigma_init_sex <- log(init_sex_pen_sigma)
  if(Use_init_sex_pen == 1) collect_message("Each sex's initial age deviations are tied to the first sex's at sigma ", init_sex_pen_sigma)
  if(!sr_penalty %in% c("none", "bh", "ricker")) stop("sr_penalty must be none, bh, or ricker")
  if(!sr_R0_spec %in% c("shared", "est", "rinit")) stop("sr_R0_spec must be shared, est, or rinit")
  if(sr_R0_spec == "rinit" && use_rinit != 1) {
    stop("sr_R0_spec = 'rinit' takes the curve's scale from ln_rinit, so it needs use_rinit = 1. With use_rinit = 0 the initial age structure is built from ln_global_R0 and 'shared' is the same thing.")
  }
  if(sr_penalty != "none" && input_list$data$rec_model != 0) {
    stop("sr_penalty is only valid with rec_model = 'mean_rec'. Under bh_rec or ricker_rec the stock-recruit curve already generates recruitment, and penalizing the residual as well would penalize it twice.")
  }
  input_list$data$sr_penalty <- convert_to_numeric(sr_penalty, list(none = 0, bh = 1, ricker = 2))
  input_list$data$sr_R0_spec <- convert_to_numeric(sr_R0_spec, list(shared = 0, est = 1, rinit = 2))
  input_list$data$ln_sigma_sr_pen <- log(sr_pen_sigma)
  # a penalty year needs a spawning biomass behind it, and the first rec_lag years have none, so
  # they are dropped by default
  sr_yr_ok <- seq_along(input_list$data$years) > rec_lag
  if(is.null(sr_pen_yrs)) {
    input_list$data$sr_pen_yrs <- as.numeric(sr_yr_ok)
  } else {
    input_list$data$sr_pen_yrs <- as.numeric(input_list$data$years %in% sr_pen_yrs)
  }
  if(sr_penalty != "none" && any(input_list$data$sr_pen_yrs == 1 & !sr_yr_ok)) {
    stop("sr_pen_yrs includes the first ", rec_lag, " year(s) of the model, which have no lagged spawning biomass. The stock-recruit prediction there falls back to the fished equilibrium, so the residual would not be a stock-recruit residual. Drop those years.")
  }
  if(sr_penalty != "none") {
    collect_message("Recruitment is a mean with deviations; a ", sr_penalty, " curve is fitted as a penalty on the residual, with its scale ", sr_R0_spec)
  }
  input_list$data$InitDevs_pen_center <- convert_to_numeric(InitDevs_pen_center, list(fixed = 0, own_mean = 1))
  collect_message("Recruitment deviation penalty is centered on: ", RecDevs_pen_center)
  input_list$data$init_F_prop <- init_F_prop
  input_list$data$init_F_form <- init_F_form_num
  input_list$data$t_spawn <- t_spawn
  input_list$data$equil_init_age_strc <- equil_init_age_strc
  input_list$data$Use_InitDevs_pen <- Use_InitDevs_pen
  input_list$data$max_bias_ramp_fct <- max_bias_ramp_fct
  input_list$data$use_rec_region_prop_prior <- use_rec_region_prop_prior
  input_list$data$rec_region_prop_spec <- if(is.null(rec_region_prop_spec)) 0 else 1 # 0 = Full dispersal, 1 = no dispersal
  input_list$data$rec_region_prop_prior <- rec_region_prop_prior
  input_list$data$use_fixed_stray_rate <- use_fixed_stray_rate
  input_list$data$fixed_stray_rate     <- fixed_stray_rate
  input_list$data$stray_rate_blocks    <- stray_rate_blocks_mat
  input_list$data$sexratio_blocks <- sexratio_blocks_mat
  input_list$data$use_fixed_rec_seas_prop <- use_fixed_rec_seas_prop
  input_list$data$fixed_rec_seas_prop <- fixed_rec_seas_prop
  input_list$data$rec_settle_frac <- rec_settle_frac
  input_list$data$use_rec_seas_prop_prior <- use_rec_seas_prop_prior
  input_list$data$rec_seas_prop_prior <- rec_seas_prop_prior
  input_list$data$use_rec_pop_prop_prior <- use_rec_pop_prop_prior
  input_list$data$rec_pop_prop_prior <- rec_pop_prop_prior
  input_list$data$use_stray_rate_prior <- use_stray_rate_prior
  input_list$data$stray_rate_prior     <- stray_rate_prior
  input_list$data$use_rinit <- use_rinit
  if(!Use_rinit_pen %in% c(0, 1)) stop("Use_rinit_pen must be 0 or 1")
  if(Use_rinit_pen == 1 && use_rinit != 1) stop("Use_rinit_pen = 1 penalizes ln_rinit against ln_global_R0, so it needs use_rinit = 1")
  if(Use_rinit_pen == 1 && (length(rinit_pen_sd) != 1 || rinit_pen_sd <= 0)) stop("rinit_pen_sd must be a single positive number")
  input_list$data$Use_rinit_pen <- Use_rinit_pen
  input_list$data$rinit_pen_sd <- rinit_pen_sd
  if(Use_rinit_pen == 1) collect_message("Initial recruitment offset from R0 is penalized with sd ", rinit_pen_sd)
  input_list$data$init_age_devs_shared <- init_age_devs_shared
  input_list$data$use_r0_prior <- use_r0_prior
  input_list$data$r0_prior     <- r0_prior

  # Populate Parameter List -------------------------------------------------

  # global R0, one per population; use_starting_value catches a wrong-length starting value here.
  # time blocks add a column, so a model with no blocks keeps ln_global_R0 a length-n_pop vector
  n_yrs_r0 <- n_yrs
  n_pop_r0 <- n_pop
  if(is.null(R0_blocks)) R0_blocks <- paste0("none_Pop_", seq_len(n_pop_r0))
  R0_blocks_arr <- array(NA, dim = c(1, n_yrs_r0, n_pop_r0))
  for(str in R0_blocks) {
    spec_parts <- unlist(strsplit(str, "_"))
    if(!spec_parts[1] %in% c("none", "Block")) stop("R0_blocks must be none_Pop_p or Block_b_Year_a-e_Pop_p")
    if(spec_parts[1] == "none") R0_blocks_arr[, , as.numeric(spec_parts[3])] <- 1
    if(spec_parts[1] == "Block") {
      pp <- as.numeric(spec_parts[6])
      block_idx <- as.numeric(spec_parts[2])
      rng <- unlist(strsplit(spec_parts[4], "-"))
      block_yrs <- as.numeric(rng[1]):(if(rng[2] == "terminal") n_yrs_r0 else as.numeric(rng[2]))
      R0_blocks_arr[, block_yrs, pp] <- block_idx
    }
  } # end str loop
  if(any(is.na(R0_blocks_arr))) stop("R0_blocks leaves some years unassigned for at least one population")
  n_R0_blks <- max(1, max(R0_blocks_arr))
  if(R0_ref_block < 1 || R0_ref_block > n_R0_blks) stop("R0_ref_block must lie within 1..", n_R0_blks)
  input_list$data$R0_blocks <- R0_blocks_arr
  input_list$data$R0_ref_block <- as.integer(R0_ref_block)

  input_list$par$ln_global_R0 <- array(log(15), dim = c(n_pop, n_R0_blks))
  # a starting value written for the old shape is a plain length-n_pop vector; give every
  # block that value rather than refusing it
  if(!is.null(starting_values$ln_global_R0) && is.null(dim(starting_values$ln_global_R0)) &&
     length(starting_values$ln_global_R0) == n_pop_r0 && n_R0_blks > 1) {
    starting_values$ln_global_R0 <- matrix(rep(starting_values$ln_global_R0, n_R0_blks), n_pop_r0, n_R0_blks)
  }
  # only reshape a value whose LENGTH already matches; anything else must still reach
  # use_starting_value so its own guard names the argument and the expected size
  if(!is.null(starting_values$ln_global_R0) && n_R0_blks == 1 &&
     length(starting_values$ln_global_R0) == n_pop_r0) {
    starting_values$ln_global_R0 <- array(as.vector(starting_values$ln_global_R0), dim = c(n_pop_r0, 1))
  }
  input_list$par$ln_global_R0 <- use_starting_value(input_list$par$ln_global_R0, starting_values, "ln_global_R0")
  # a starting value supplied as a plain vector loses the block dimension, and every
  # downstream reader indexes ln_global_R0[pop, block]
  input_list$par$ln_global_R0 <- array(as.vector(input_list$par$ln_global_R0), dim = c(n_pop_r0, n_R0_blks))

  # every population on one curve reads one R0, so the blocks and starting values must agree
  if(pool_pops) {
    if(any(R0_blocks_arr != R0_blocks_arr[,,rep(1, n_pop), drop = FALSE])) stop("rec_dd = 'global' has one R0 over populations, so R0_blocks must be the same for each.")
    if(any(input_list$par$ln_global_R0 != input_list$par$ln_global_R0[rep(1, n_pop),, drop = FALSE])) {
      stop("rec_dd = 'global' has one R0 over populations, so ln_global_R0 must start at the same value for each. It is the total, which rec_pop_prop splits.")
    }
  }

  # The stock-recruit curve's own scale, used only when sr_R0_spec = "est".
  # Mapped off otherwise so it never enters the parameter vector by accident.
  input_list$par$ln_sr_R0 <- array(input_list$par$ln_global_R0[, R0_ref_block], dim = c(n_pop))
  input_list$par$ln_sr_R0 <- use_starting_value(input_list$par$ln_sr_R0, starting_values, "ln_sr_R0")
  input_list$map$ln_sr_R0 <- if(input_list$data$sr_R0_spec == 1 && input_list$data$sr_penalty > 0) {
    factor(if(pool_pops) rep(1, n_pop) else seq_along(input_list$par$ln_sr_R0))
  } else factor(rep(NA, length(input_list$par$ln_sr_R0)))

  # Global Initial R0
  input_list$par$ln_rinit <- array(log(15), dim = c(n_pop))
  input_list$par$ln_rinit <- use_starting_value(input_list$par$ln_rinit, starting_values, "ln_rinit")
  if(use_rinit == 0) input_list$map$ln_rinit <- factor(rep(NA, n_pop))
  if(use_rinit == 1 && pool_pops) input_list$map$ln_rinit <- factor(rep(1, n_pop)) # one total over populations

  # R0 regional proportion (not availiable when n_regions == 1; altered in do_rec_region_prop_mapping)
  input_list$par$rec_region_prop_pars <- array(0, dim = c(n_pop, n_regions - 1))
  input_list$par$rec_region_prop_pars <- use_starting_value(input_list$par$rec_region_prop_pars, starting_values, "rec_region_prop_pars")

  # R0 seasonal proportion (not availiable when n_seas == 1; altered in do_rec_seas_prop_mapping)
  input_list$par$rec_seas_prop_pars <- array(0, dim = c(n_pop, n_seas - 1))
  input_list$par$rec_seas_prop_pars <- use_starting_value(input_list$par$rec_seas_prop_pars, starting_values, "rec_seas_prop_pars")

  # each population's proportion of the recruits, only with several of them on one curve
  if(pool_pops) {
    input_list$par$rec_pop_prop_pars <- array(log(rec_pop_prop[-1] / rec_pop_prop[1]), dim = n_pop - 1)
    input_list$par$rec_pop_prop_pars <- use_starting_value(input_list$par$rec_pop_prop_pars, starting_values, "rec_pop_prop_pars")
    input_list$map$rec_pop_prop_pars <- factor(if(rec_pop_prop_spec == "est") seq_len(n_pop - 1) else rep(NA, n_pop - 1))
  }

  # Steepness in bounded logit space (0.2 and 1)
  input_list$par$steepness_h <- array(0, dim = c(n_pop, n_regions))
  input_list$par$steepness_h <- use_starting_value(input_list$par$steepness_h, starting_values, "steepness_h")

  # Initial age deviations, one age curve per sex; a 3-D starting value array
  # without the sex dimension is broadcast across sexes
  if("ln_InitDevs" %in% names(starting_values)) {
    input_list$par$ln_InitDevs <- starting_values$ln_InitDevs
    if(length(dim(input_list$par$ln_InitDevs)) == 3) {
      input_list$par$ln_InitDevs <- array(rep(input_list$par$ln_InitDevs, n_sexes), dim = c(dim(input_list$par$ln_InitDevs), n_sexes))
    }
  } else {
    input_list$par$ln_InitDevs <- array(0, dim = c(n_pop, n_regions, n_ages - 1, n_sexes))
  }

  # Recruitment deviations
  input_list$par$ln_RecDevs <- array(0, dim = c(n_pop, n_regions, n_yrs - dont_est_recdev_last + input_list$data$n_proj_yrs_devs))
  input_list$par$ln_RecDevs <- use_starting_value(input_list$par$ln_RecDevs, starting_values, "ln_RecDevs")

  # Recruitment variability
  input_list$par$ln_sigmaR <- array(log(1), dim = c(2, n_pop, n_regions)) # (early period 1st element, late period 2nd element)
  input_list$par$ln_sigmaR <- use_starting_value(input_list$par$ln_sigmaR, starting_values, "ln_sigmaR")

  # sexratio parameters
  # figure out maximum number ofsex ratio blocks for each region
  max_sexratio_blks <- max(apply(input_list$data$sexratio_blocks, c(1,2), FUN = function(x) length(unique(x))))
  input_list$par$sexratio_pars <- array(0, dim = c(n_pop, n_regions, max_sexratio_blks)) # specified at 0.5 in inverse logit space
  input_list$par$sexratio_pars <- use_starting_value(input_list$par$sexratio_pars, starting_values, "sexratio_pars")

  # Stray rate parameters (logit scale)
  if(n_pop > 1) {
    max_stray_blks <- max(apply(stray_rate_blocks_mat, 1, function(x) length(unique(x))))
  } else {
    max_stray_blks <- 1
  }

  # ar1 correlation for recruitment deviations (only read when RecDevs_model = 'ar1')
  input_list$par$RecDevs_rho <- array(0, dim = c(n_pop, n_regions))
  input_list$par$RecDevs_rho <- use_starting_value(input_list$par$RecDevs_rho, starting_values, "RecDevs_rho")

  max_stray_blks <- if(n_pop > 1)  max(apply(stray_rate_blocks_mat, 1, function(x) length(unique(x)))) else 1
  input_list$par$stray_rate_pars <- array(0,  dim = c(n_pop, max_stray_blks))
  input_list$par$stray_rate_pars <- use_starting_value(input_list$par$stray_rate_pars, starting_values, "stray_rate_pars")

  # Mapping Options -----------------------------------------------------------

  input_list <- do_rec_region_prop_mapping(input_list, rec_region_prop_spec) # Recruitment regional proportion mapping
  input_list <- do_rec_seas_prop_mapping(input_list, rec_seas_prop_spec) # Recruitment seasonal proportion mapping
  input_list <- setup_rec_seas_prop_devs( # and their yearly deviations
    input_list = input_list,
    rec_seas_prop_model = rec_seas_prop_model,
    rec_seas_prop_devs_spec = rec_seas_prop_devs_spec,
    rec_seas_prop_dev_yrs = rec_seas_prop_dev_yrs,
    sigma_rec_seas_prop_spec = sigma_rec_seas_prop_spec,
    rec_seas_prop_rho_spec = rec_seas_prop_rho_spec,
    starting_values = starting_values
  )
  input_list <- setup_rec_pop_prop_devs( # yearly deviations of the population proportions
    input_list = input_list,
    pool_pops = pool_pops,
    RecDevs_spec = RecDevs_spec,
    rec_pop_prop_model = rec_pop_prop_model,
    rec_pop_prop_dev_pops = rec_pop_prop_dev_pops,
    rec_pop_prop_dev_yrs = rec_pop_prop_dev_yrs,
    sigma_rec_pop_prop_spec = sigma_rec_pop_prop_spec,
    rec_pop_prop_rho_spec = rec_pop_prop_rho_spec,
    starting_values = starting_values
  )
  input_list <- do_sigmaR_mapping(input_list, sigmaR_spec) # sigmaR mapping
  input_list <- do_InitDevs_mapping(input_list, InitDevs_spec, rec_dd, init_age_devs_shared, InitDevs_sex_spec) # InitDevs mapping
  # the shared-subset penalty (equil_init_age_strc == 3) reads this in the model,
  # so it goes into data as well as the map
  if(!is.null(init_age_devs_shared)) input_list$data$init_age_devs_shared <- init_age_devs_shared
  input_list <- do_RecDevs_mapping(input_list, RecDevs_spec, rec_dd, dont_pen_recdev_first) # RevDevs mapping
  input_list <- do_RecDevs_rho_mapping(input_list, RecDevs_rho_spec) # recruitment deviation ar1 correlation mapping

  # unfished recruitment, estimated per population and R0 block or fixed at its starting value
  n_R0_par <- length(input_list$par$ln_global_R0)
  input_list$map$ln_global_R0 <- factor(if(ln_global_R0_spec == "est") seq_len(n_R0_par) else rep(NA, n_R0_par))
  if(pool_pops && ln_global_R0_spec == "est") input_list$map$ln_global_R0 <- factor(rep(1:n_R0_blks, each = n_pop)) # one per block over populations
  input_list <- do_h_mapping(input_list, h_spec, rec_dd) # steepness mapping
  input_list <- do_sexratio_pars_mapping(input_list, sexratio_spec) # sex ratio parameters
  input_list <- do_stray_rate_mapping(input_list, stray_rate_spec) # stray rates

  # Print Messages ----------------------------------------------------------
  if(input_list$verbose) {
    for(msg in messages_list) {
      message(msg)
    } # end msg loop
  }

  return(input_list)

} # end function
