# Stage 1 of 3: model setup
#
# Entry point for both pipelines. Setup_Mod_Dim starts the input_list accumulator every other Setup_Mod_*
# threads through; regions, populations, ages, lengths, years, seasons and sexes are fixed here.

# Simulation Dimensions -----------------------------------------------------

#' Initialize simulation dimension settings
#'
#' Creates the foundational \code{sim_list} object used throughout a closed-loop
#' simulation or static simulation. All downstream setup
#' functions (\code{\link{Setup_Sim_Biologicals}}, \code{\link{Setup_Sim_Containers}},
#' etc.) expect a \code{sim_list} produced by this function. Dimension scalars are
#' validated on input and stored alongside derived quantities such as
#' \code{init_iter} and the \code{natal_region} mapping.
#'
#' @param n_sims Positive integer. Number of simulation replicates.
#' @param n_yrs Positive integer. Number of projection years.
#' @param n_pop Positive integer. Number of distinct populations (default \code{1}).
#'   Populations share movement and selectivity schedules but can have independent
#'   stock-recruit relationships and natal regions.
#' @param n_regions Positive integer. Number of spatial regions.
#' @param natal_region Integer vector of length \code{n_pop} mapping each population
#'   to its natal region (1-indexed). Defaults are applied when \code{NULL}:
#'   \itemize{
#'     \item \code{n_regions == 1}: all populations assigned to region 1.
#'     \item \code{n_pop == n_regions}: one-to-one mapping (\code{1:n_pop}).
#'     \item \code{n_pop == 1}: assigned to region 1.
#'   }
#'   Must be supplied explicitly when \code{n_pop > 1}, \code{n_pop != n_regions},
#'   and \code{n_regions > 1}, as multiple populations would share a natal region
#'   and no sensible default exists.
#' @param n_seas Positive integer. Number of seasons within each year (default \code{1}).
#' @param seasdur Numeric vector of length \code{n_seas} giving the duration of
#'   each season as a fraction of a year. Values must sum to 1. Defaults to
#'   \code{1} when \code{n_seas == 1}, or \code{rep(1 / n_seas, n_seas)} for
#'   equal-length seasons otherwise.
#' @param n_ages Positive integer. Number of modeled age classes.
#' @param n_obs_ages Positive integer. Number of observed age bins in composition
#'   and at-age data, the columns of \code{AgeingError_input}. Can differ from
#'   \code{n_ages} when the plus group or youngest ages are pooled differently in
#'   observations. Defaults to \code{n_ages}.
#' @param n_lens Positive integer. Number of length bins. Set to \code{NULL}
#'   (default) when length compositions are not simulated.
#' @param n_obs_lens Positive integer. Number of length bins the length
#'   compositions are recorded on, the columns of \code{LenBinMap_input} in
#'   \code{\link{Setup_Sim_Biologicals}}. Defaults to \code{n_lens}.
#' @param n_caal_lens Positive integer. Number of length rows of the conditional
#'   age-at-length data, the columns of \code{CAAL_LenBinMap_input} in
#'   \code{\link{Setup_Sim_Biologicals}}. Defaults to \code{n_lens}.
#' @param n_sexes Integer. Number of sexes; must be either \code{1}
#'   (sex-aggregated) or \code{2} (sex-structured).
#' @param n_fish_fleets Positive integer. Number of fishery fleets.
#' @param n_srv_fleets Positive integer. Number of survey fleets.
#' @param run_feedback Logical. Whether to run a closed-loop feedback MSE in
#'   which an estimation model and harvest control rule update fishing mortality
#'   each year. Default \code{FALSE} (open-loop simulation).
#' @param feedback_start_yr Integer. First year in which feedback is applied.
#'   Required when \code{run_feedback = TRUE}; ignored otherwise.
#' @param bias_correct_pe Which log scale process deviations the operating model centers on minus
#'   half their marginal variance: \code{"none"}, \code{"rec"} (default, recruitment and the initial
#'   ages) or \code{"all"} (those plus the numbers at age state).
#' @param bias_correct_oe Whether a lognormally simulated observation is drawn at its mean rather
#'   than its median, \code{0} (default, the median) or \code{1}. Both switches are the same ones
#'   \code{\link{Setup_Mod_Dim}} takes, and a self test needs the same value on each side.
#'
#' @return A named list (\code{sim_list}) containing:
#'   \describe{
#'     \item{\code{n_sims}, \code{n_yrs}, \code{n_pop}, \code{n_regions},
#'       \code{n_seas}, \code{n_ages}, \code{n_obs_ages}, \code{n_lens},
#'       \code{n_obs_lens}, \code{n_caal_lens}, \code{n_sexes}, \code{n_fish_fleets},
#'       \code{n_srv_fleets}}{
#'       Dimension scalars supplied as inputs.}
#'     \item{\code{natal_region}}{Integer vector of length \code{n_pop}
#'       defining natal regions.}
#'     \item{\code{seasdur}}{Season durations summing to 1.}
#'     \item{\code{init_iter}}{Derived value \code{n_ages * 10} used to initialize
#'       equilibrium conditions.}
#'     \item{\code{run_feedback}, \code{feedback_start_yr}}{
#'       Feedback control settings.}
#'   }
#'
#'
#' @export Setup_Sim_Dim
#' @family Simulation Setup
Setup_Sim_Dim <- function(n_sims,
                          n_yrs,
                          n_pop = 1,
                          n_seas = 1,
                          n_regions,
                          natal_region = NULL,
                          n_ages,
                          n_lens = NULL,
                          n_obs_ages = n_ages,
                          n_obs_lens = n_lens,
                          n_caal_lens = n_lens,
                          n_sexes,
                          n_fish_fleets,
                          n_srv_fleets,
                          seasdur = if(n_seas == 1) 1 else rep(1 / n_seas, n_seas),
                          run_feedback = FALSE,
                          feedback_start_yr = NULL,
                          bias_correct_pe = "rec",
                          bias_correct_oe = 0
                          ) {

  sim_list <- list() # setup empty list1

  # setup bias correction stuff
  sim_list$bias_correct_pe <- convert_to_numeric(bias_correct_pe, list(none = 0, rec = 1, all = 2))
  if(!bias_correct_oe %in% c(0, 1)) stop("bias_correct_oe must be 0 or 1")
  sim_list$bias_correct_oe <- bias_correct_oe

  if(n_sexes > 2) stop("The number of sexes modeled cannot be larger than 2!")

  if(is.null(natal_region)) {
    if(n_regions == 1) {
      natal_region <- rep(1, n_pop) # all home to region 1
    } else if(n_pop == n_regions) {
      natal_region <- seq_len(n_pop)       # 1:1 mapping
    } else if(n_pop == 1) {
      natal_region <- rep(1, n_pop)
    } else {
      stop("natal_region must be specified when n_pop != n_regions and n_regions > 1")
    }
  } else {
    if(anyNA(natal_region)) stop("natal_region contains NA. Give one region per population, or leave it NULL to have it inferred.")
    if(length(natal_region) != n_pop) stop("natal_region has ", length(natal_region), " entries for ", n_pop, " populations. Give one region per population.")
    if(any(natal_region %% 1 != 0)) stop("natal_region must be whole numbers naming regions, but was: ", paste(natal_region, collapse = ", "))
    if(any(natal_region < 1 | natal_region > n_regions)) stop("natal_region names region(s) outside 1:", n_regions, ": ", paste(natal_region, collapse = ", "))
  }

  # output dimensions into list
  sim_list$n_sims <- n_sims
  sim_list$n_yrs <- n_yrs
  sim_list$n_pop <- n_pop
  sim_list$natal_region <- natal_region
  sim_list$n_seas <- n_seas
  sim_list$n_regions <- n_regions
  sim_list$n_ages <- n_ages
  sim_list$n_lens <- n_lens
  sim_list$n_obs_ages <- n_obs_ages
  sim_list$n_obs_lens <- n_obs_lens
  sim_list$n_caal_lens <- n_caal_lens
  sim_list$n_sexes <- n_sexes
  sim_list$n_fish_fleets <- n_fish_fleets
  sim_list$n_srv_fleets <- n_srv_fleets
  sim_list$init_iter <- n_ages * 10
  sim_list$seasdur <- seasdur
  sim_list$feedback_start_yr <- feedback_start_yr
  sim_list$run_feedback <- run_feedback
  sim_list$version <- 'v1.2.0.9000'

  return(sim_list)

}

# Model Dimensions ----------------------------------------------------------

#' Initialize model dimension settings
#'
#' Creates the foundational \code{input_list} object used throughout the estimation
#' model setup. All downstream configuration functions
#' (\code{\link{Setup_Mod_Biologicals}}, etc.) expect an \code{input_list} produced by
#' this function. Dimension vectors and scalars are stored in \code{$data}, with
#' empty \code{$par} and \code{$map} sublists ready to be populated by subsequent
#' setup calls. Optionally, a \code{$config} sublist can be stored to retain
#' model configuration options.
#'
#' @param years Numeric vector of calendar years included in the model (e.g.,
#'   \code{1990:2024}). The length of this vector determines \code{n_years}
#'   throughout the model.
#' @param ages Numeric vector of modeled age classes (e.g., \code{2:31} for a
#'   model spanning ages 2-31). The final element is treated as a plus-group.
#' @param lens Numeric vector of length bin midpoints. Set to \code{NULL} when
#'   length data are not modeled; a scalar placeholder of \code{1} is stored
#'   internally in that case.
#' @param n_pop Positive integer. Number of distinct populations (default \code{1}).
#'   Populations can have independent stock-recruit relationships and natal regions
#'   but share the spatial domain defined by \code{n_regions}.
#' @param n_regions Positive integer. Number of spatial regions.
#' @param natal_region Integer vector of length \code{n_pop} mapping each population
#'   to its natal region (1-indexed). Defaults are applied when \code{NULL}:
#'   \itemize{
#'     \item \code{n_regions == 1}: all populations assigned to region 1.
#'     \item \code{n_pop == n_regions}: one-to-one mapping (\code{1:n_pop}).
#'     \item \code{n_pop == 1}: assigned to region 1.
#'   }
#'   Must be supplied explicitly when \code{n_pop > 1}, \code{n_pop != n_regions},
#'   and \code{n_regions > 1}, as no sensible default exists when populations
#'   must share a natal region.
#' @param n_seas Positive integer. Number of seasons within each year (default
#'   \code{1}).
#' @param seasdur Numeric vector of length \code{n_seas} giving the duration of
#'   each season as a fraction of a year (values should sum to 1). Defaults to
#'   \code{1} for a single season or \code{rep(1 / n_seas, n_seas)} for
#'   equal-length seasons when \code{n_seas > 1}.
#' @param n_sexes Integer. Number of sexes; must be \code{1} (sex-aggregated) or
#'   \code{2} (sex-structured).
#' @param n_fish_fleets Positive integer. Number of fishery fleets.
#' @param n_srv_fleets Positive integer. Number of survey fleets.
#' @param n_proj_yrs_devs Non-negative integer. Number of projection years for
#'   which deviation parameters (\code{ln_RecDevs}, \code{move_devs},
#'   \code{ln_fishsel_devs}, \code{ln_srvsel_devs}) are allocated. Set to
#'   \code{0} (default) when projections beyond the assessment period are not
#'   required.
#' @param verbose Logical. If \code{TRUE}, prints a summary of all dimension
#'   settings to the console via \code{message()} after setup. Default
#'   \code{FALSE}.
#' @param store_config Logical. If \code{TRUE}, stores configuration of the model. Default is \code{FALSE}
#' @param do_internal_comp_osa Logical. If \code{TRUE}, allows OSA residuals for composition datasets.
#' Default \code{FALSE}.
#' @param do_internal_conv_tag_osa Logical. If \code{TRUE}, allows OSA residuals for tagging datasets.
#' Default \code{FALSE}.
#' @param bias_correct_pe Which log scale process deviations are centered on minus half their
#' marginal variance, so the process they act on keeps its mean. \code{"rec"} (default) the
#' recruitment and initial age deviations, which is every model's behavior before this existed;
#' \code{"all"} those plus the numbers at age state; \code{"none"} nothing. The bias ramp
#' (\code{do_rec_bias_ramp}, \code{bias_year}) still scales the recruitment part.
#' @param bias_correct_oe Whether a lognormally fit observation is predicted at its mean
#' rather than its median, by subtracting sigma^2/2 from the log prediction. \code{0} (default)
#' predicts the median, every model's behavior before this existed.
#' @param prior_jacobian Whether a prior stated on the natural scale of a parameter estimated on a
#' log or logit scale adds the log-Jacobian of that transformation. \code{0} (default) adds
#' nothing, every model's behavior before this existed, and is what a penalized likelihood fit
#' should use. \code{1} adds it, which sampling the posterior (MCMC) needs for the prior to be the
#' one stated: the \code{"par_normal"} selectivity prior, the beta priors on steepness, stray rate
#' and tag reporting rate, and the Dirichlet priors on recruitment apportionment and unstructured
#' movement. The lognormal priors (catchability, natural mortality, R0, \code{"par"} selectivity
#' rows) need none. A \code{"value"} selectivity row and the Dirichlet prior on continuous-time
#' movement have no closed form and get none. The term is added once for each parameter the map
#' leaves estimated: a row on a fixed parameter, or on one an earlier row reads, adds none, and a
#' Dirichlet row leaves out the proportions whose logits the map fixes.
#'
#' @return A named list (\code{input_list}) with three sublists:
#'   \describe{
#'     \item{\code{$data}}{Dimension scalars and vectors stored for use by the
#'       TMB/RTMB objective function: \code{years}, \code{ages}, \code{lens},
#'       \code{n_pop}, \code{n_regions}, \code{natal_region}, \code{n_seas},
#'       \code{seasdur}, \code{n_sexes}, \code{n_fish_fleets},
#'       \code{n_srv_fleets}, \code{n_proj_yrs_devs}.}
#'     \item{\code{$par}}{Empty list to be populated with parameter starting
#'       values by downstream setup functions.}
#'     \item{\code{$map}}{Empty list to be populated with TMB/RTMB factor maps
#'       by downstream setup functions.}
#'   }
#'   The top-level \code{$verbose} flag is also set and respected by all
#'   subsequent setup functions.
#'
#'
#' @export Setup_Mod_Dim
#' @family Model Setup
Setup_Mod_Dim <- function(years,
                          ages,
                          lens,
                          n_pop = 1,
                          natal_region = NULL,
                          n_seas = 1,
                          seasdur = if(n_seas == 1) 1 else rep(1 / n_seas, n_seas),
                          n_regions,
                          n_sexes,
                          n_fish_fleets,
                          n_srv_fleets,
                          n_proj_yrs_devs = 0,
                          do_internal_comp_osa = FALSE,
                          do_internal_conv_tag_osa = FALSE,
                          bias_correct_pe = "rec",
                          bias_correct_oe = 0,
                          prior_jacobian = 0,
                          verbose = FALSE,
                          store_config = FALSE
                          ) {

  messages_list <<- character(0) # string to attach to for printing messages

  # Create empty list
  input_list <- list(data = list(), par = list(), map = list())

  # setup bias correction stuff
  bias_correct_pe <- convert_to_numeric(bias_correct_pe, list(none = 0, rec = 1, all = 2))
  input_list$data$bias_correct_pe <- bias_correct_pe
  if(!bias_correct_oe %in% c(0, 1)) stop("bias_correct_oe must be 0 or 1")
  input_list$data$bias_correct_oe <- bias_correct_oe
  if(bias_correct_oe == 1) collect_message("bias_correct_oe = 1: sigma^2/2 is subtracted from every lognormal log prediction, so the prediction is the observation's mean rather than its median.")
  collect_message("bias_correct_pe = '", c("none", "rec", "all")[bias_correct_pe + 1], "': ",
                  c("no process deviation is centered on minus half its marginal variance.",
                    "the recruitment and initial age deviations are centered on minus half their marginal variance; the numbers at age state is not.",
                    "the recruitment, initial age and numbers at age deviations are all centered on minus half their marginal variance.")[bias_correct_pe + 1],
                  " The bias ramp still scales the recruitment part.")

  # setup prior jacobians
  if(!prior_jacobian %in% c(0, 1)) stop("prior_jacobian must be 0 or 1")
  input_list$data$prior_jacobian <- prior_jacobian
  if(prior_jacobian == 1) collect_message("prior_jacobian = 1: priors stated on the natural scale of a log or logit parameter add the log-Jacobian of that transformation, for sampling the posterior. A penalized likelihood fit should leave this at 0.")

  if(store_config) {
    input_list$config <- list()
    input_list$config$Setup_Mod_Dim <- mget(names(formals()))
  }

  if(is.null(natal_region)) {
    if(n_regions == 1) {
      natal_region <- rep(1, n_pop) # all home to region 1
    } else if(n_pop == n_regions) {
      natal_region <- seq_len(n_pop)       # 1:1 mapping
    } else if(n_pop == 1) {
      natal_region <- rep(1, n_pop)
    } else {
      stop("natal_region must be specified when n_pop != n_regions and n_regions > 1")
    }
  } else {
    if(anyNA(natal_region)) stop("natal_region contains NA. Give one region per population, or leave it NULL to have it inferred.")
    if(length(natal_region) != n_pop) stop("natal_region has ", length(natal_region), " entries for ", n_pop, " populations. Give one region per population.")
    if(any(natal_region %% 1 != 0)) stop("natal_region must be whole numbers naming regions, but was: ", paste(natal_region, collapse = ", "))
    if(any(natal_region < 1 | natal_region > n_regions)) stop("natal_region names region(s) outside 1:", n_regions, ": ", paste(natal_region, collapse = ", "))
  }

  # ouput variables into list
  input_list$data$years <- years
  input_list$data$n_pop <- n_pop
  input_list$data$n_regions <- n_regions
  input_list$data$natal_region <- natal_region
  input_list$data$ages <- ages
  input_list$data$lens <- if(is.null(lens)) 1 else lens
  input_list$data$n_sexes <- n_sexes
  input_list$data$n_fish_fleets <- n_fish_fleets
  input_list$data$n_srv_fleets <- n_srv_fleets
  input_list$data$n_proj_yrs_devs <- n_proj_yrs_devs
  input_list$data$n_seas <- n_seas
  input_list$data$seasdur <- seasdur
  input_list$verbose <- verbose
  input_list$store_config <- store_config
  input_list$data$do_internal_comp_osa <- do_internal_comp_osa
  input_list$data$do_internal_conv_tag_osa <- do_internal_conv_tag_osa
  input_list$version <- 'v1.2.0.9000'

  collect_message("Number of Years: ", length(years))
  collect_message("Number of Seasons: ", n_seas)
  for(i in 1:n_seas) collect_message("Duration of season ", i, ": ", seasdur[i])
  collect_message("Number of Projection Years for Dev Pars: ", n_proj_yrs_devs)
  collect_message("Number of Regions: ", n_regions)
  collect_message("Number of Populations: ", n_pop)
  collect_message("Number of Age Bins: ", length(ages))
  collect_message("Number of Length Bins: ", length(lens))
  collect_message("Number of Sexes: ", n_sexes)
  collect_message("Number of Fishery Fleets: ", n_fish_fleets)
  collect_message("Number of Survey Fleets: ", n_srv_fleets)

  # Print all messages if verbose is TRUE
  if(input_list$verbose) for(msg in messages_list) message(msg)

  return(input_list)

}
