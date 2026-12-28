# Stage 1 of 3: model setup
#
# Entry point for both pipelines. Setup_Mod_Dim starts the input_list accumulator every other Setup_Mod_*
# threads through; regions, populations, ages, lengths, years, seasons and sexes are fixed here.

# Simulation Dimensions -----------------------------------------------------

#' Set up dimensions for the operating model
#'
#' Creates the \code{sim_list} used by the other simulation setup functions (e.g.,
#' \code{\link{Setup_Sim_Biologicals}}, \code{\link{Setup_Sim_Containers}}). This is the
#' first function called when setting up a simulation.
#'
#' @param n_sims Number of simulations (required).
#' @param n_yrs Number of years simulated (required).
#' @param n_pop Number of populations (default = \code{1}). Populations can have their own
#'   stock-recruitment relationship and natal region.
#' @param n_seas Number of seasons in a year (default = \code{1}).
#' @param n_regions Number of regions (required).
#' @param natal_region Natal region of each population, a vector of length \code{n_pop}
#'   (default = \code{NULL}). When \code{NULL}:
#'   \itemize{
#'     \item \code{n_regions = 1}: All populations are in region 1
#'     \item \code{n_pop = n_regions}: One population per region (\code{1:n_pop})
#'     \item \code{n_pop = 1}: The population is in region 1
#'   }
#'   Must be supplied when \code{n_pop > 1}, \code{n_regions > 1} and
#'   \code{n_pop != n_regions}.
#' @param n_ages Number of modeled ages (required).
#' @param n_lens Number of modeled length bins (default = \code{NULL}, lengths not
#'   simulated).
#' @param n_obs_ages Number of observed age bins, the columns of \code{AgeingError_input}
#'   (default = \code{n_ages}).
#' @param n_obs_lens Number of observed length bins, the columns of \code{LenBinMap_input}
#'   in \code{\link{Setup_Sim_Biologicals}} (default = \code{n_lens}).
#' @param n_caal_lens Number of length bins for conditional age at length, the columns of
#'   \code{CAAL_LenBinMap_input} in \code{\link{Setup_Sim_Biologicals}}
#'   (default = \code{n_lens}).
#' @param n_sexes Number of sexes, \code{1} or \code{2} (required).
#' @param n_fish_fleets Number of fishery fleets (required).
#' @param n_srv_fleets Number of survey fleets (required).
#' @param seasdur Duration of each season as a fraction of a year, a vector of length
#'   \code{n_seas} summing to one (default = \code{1} for one season, otherwise equal
#'   seasons).
#' @param run_feedback Whether a closed-loop simulation is run, where an estimation model
#'   and harvest control rule set fishing mortality each year (default = \code{FALSE}).
#' @param feedback_start_yr First year of the closed-loop feedback (default = \code{NULL}).
#'   Required when \code{run_feedback = TRUE}.
#' @param bias_correct_pe Which log-scale process deviations are bias corrected
#'   (default = \code{"rec"}). Options:
#'   \itemize{
#'     \item \code{"none"} (\code{0}): None
#'     \item \code{"rec"} (\code{1}): Recruitment and initial age deviations
#'     \item \code{"all"} (\code{2}): Recruitment, initial age and numbers at age deviations
#'   }
#'   Should match \code{bias_correct_pe} in \code{\link{Setup_Mod_Dim}}.
#' @param bias_correct_oe Whether lognormal observations are simulated about their mean
#'   (\code{1}) or median (\code{0}) (default = \code{0}). Should match
#'   \code{bias_correct_oe} in \code{\link{Setup_Mod_Dim}}.
#'
#' @return A \code{sim_list} containing:
#'   \describe{
#'     \item{\code{n_sims}, \code{n_yrs}, \code{n_pop}, \code{n_regions}, \code{n_seas},
#'       \code{n_ages}, \code{n_obs_ages}, \code{n_lens}, \code{n_obs_lens},
#'       \code{n_caal_lens}, \code{n_sexes}, \code{n_fish_fleets},
#'       \code{n_srv_fleets}}{Dimensions supplied as inputs.}
#'     \item{\code{natal_region}}{Natal region of each population.}
#'     \item{\code{seasdur}}{Season durations.}
#'     \item{\code{init_iter}}{Number of iterations for the initial age structure,
#'       \code{n_ages * 10}.}
#'     \item{\code{run_feedback}, \code{feedback_start_yr}}{Closed-loop settings.}
#'     \item{\code{bias_correct_pe}, \code{bias_correct_oe}}{Bias correction settings.}
#'   }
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

} # end function

# Model Dimensions ----------------------------------------------------------

#' Set up dimensions for the estimation model
#'
#' Creates the \code{input_list} used by the other model setup functions, with model
#' dimensions in \code{$data} and empty \code{$par} and \code{$map} lists. This is the first
#' function called when setting up a model, followed by \code{\link{Setup_Mod_Biologicals}}.
#'
#' @param years Model years (required), e.g., \code{1960:2024}.
#' @param ages Modeled ages (required), e.g., \code{2:31}. The last age is a plus group.
#' @param lens Length bins (required). \code{NULL} when lengths are not modeled.
#' @param n_pop Number of populations (default = \code{1}). Populations can have their own
#'   stock-recruitment relationship and natal region.
#' @param natal_region Natal region of each population, a vector of length \code{n_pop}
#'   (default = \code{NULL}). When \code{NULL}:
#'   \itemize{
#'     \item \code{n_regions = 1}: All populations are in region 1
#'     \item \code{n_pop = n_regions}: One population per region (\code{1:n_pop})
#'     \item \code{n_pop = 1}: The population is in region 1
#'   }
#'   Must be supplied when \code{n_pop > 1}, \code{n_regions > 1} and
#'   \code{n_pop != n_regions}.
#' @param n_seas Number of seasons in a year (default = \code{1}).
#' @param seasdur Duration of each season as a fraction of a year, a vector of length
#'   \code{n_seas} summing to one (default = \code{1} for one season, otherwise equal
#'   seasons).
#' @param n_regions Number of regions (required).
#' @param n_sexes Number of sexes, \code{1} or \code{2} (required).
#' @param n_fish_fleets Number of fishery fleets (required).
#' @param n_srv_fleets Number of survey fleets (required).
#' @param n_proj_yrs_devs Number of projection years for which deviations (e.g.,
#'   \code{ln_RecDevs}, \code{move_devs}, \code{ln_fishsel_devs}, \code{ln_srvsel_devs}) are
#'   estimated (default = \code{0}). They do not change the fitted years, unless the standard
#'   deviation of a penalized deviation is also estimated, which they would pull down (treat
#'   the deviations as random effects in that case), or \code{dont_est_recdev_last} is above
#'   \code{0} in \code{\link{Setup_Mod_Rec}}, which is then set to \code{0} with a warning.
#' @param do_internal_comp_osa Whether OSA residuals can be computed for composition data
#'   (default = \code{FALSE}).
#' @param do_internal_conv_tag_osa Whether OSA residuals can be computed for conventional
#'   tagging data (default = \code{FALSE}).
#' @param bias_correct_pe Which log-scale process deviations are bias corrected, by
#'   centering them on minus half their variance (default = \code{"rec"}). Options:
#'   \itemize{
#'     \item \code{"none"} (\code{0}): None
#'     \item \code{"rec"} (\code{1}): Recruitment and initial age deviations
#'     \item \code{"all"} (\code{2}): Recruitment, initial age and numbers at age deviations
#'   }
#'   The recruitment bias ramp (\code{do_rec_bias_ramp} in \code{\link{Setup_Mod_Rec}})
#'   still applies to recruitment.
#' @param bias_correct_oe Whether lognormal observations are predicted at their mean
#'   (\code{1}) or median (\code{0}), by subtracting \eqn{\sigma^2/2} from the log
#'   prediction (default = \code{0}).
#' @param prior_jacobian Whether a prior on the natural scale of a parameter estimated on
#'   the log or logit scale adds the log-Jacobian of that transformation
#'   (default = \code{0}). Options:
#'   \itemize{
#'     \item \code{0}: No, for penalized likelihood fits
#'     \item \code{1}: Yes, for MCMC
#'   }
#'   This applies to the \code{"par_normal"} selectivity prior, the beta priors on
#'   steepness, stray rate and tag reporting rate, and the Dirichlet priors on recruitment
#'   apportionment and unstructured movement.
#' @param verbose Whether setup messages are printed (default = \code{FALSE}).
#' @param store_config Whether the setup options are stored in \code{input_list$config}
#'   (default = \code{FALSE}).
#'
#' @return An \code{input_list} containing:
#'   \describe{
#'     \item{\code{$data}}{Model dimensions (\code{years}, \code{ages}, \code{lens},
#'       \code{n_pop}, \code{n_regions}, \code{natal_region}, \code{n_seas}, \code{seasdur},
#'       \code{n_sexes}, \code{n_fish_fleets}, \code{n_srv_fleets}, \code{n_proj_yrs_devs})
#'       and the bias correction and prior Jacobian settings.}
#'     \item{\code{$par}}{Empty list for parameter starting values.}
#'     \item{\code{$map}}{Empty list for parameter mapping.}
#'   }
#'   \code{$verbose} and \code{$store_config} are also stored.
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
  for(i in 1:n_seas) {
    collect_message("Duration of season ", i, ": ", seasdur[i])
  } # end i loop
  collect_message("Number of Projection Years for Dev Pars: ", n_proj_yrs_devs)
  collect_message("Number of Regions: ", n_regions)
  collect_message("Number of Populations: ", n_pop)
  collect_message("Number of Age Bins: ", length(ages))
  collect_message("Number of Length Bins: ", length(lens))
  collect_message("Number of Sexes: ", n_sexes)
  collect_message("Number of Fishery Fleets: ", n_fish_fleets)
  collect_message("Number of Survey Fleets: ", n_srv_fleets)

  # Print all messages if verbose is TRUE
  if(input_list$verbose) {
    for(msg in messages_list) {
      message(msg)
    } # end msg loop
  }

  return(input_list)

} # end function
