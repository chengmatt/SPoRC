# Stage 1 of 3: model setup
#
# Conventional tagging inputs, which are release design, reporting rates, tag shedding and tag induced
# mortality, plus the overdispersion parameters for the recapture likelihood.

#' Get the default release platform for tag cohorts
#'
#' Helper function that releases every tag cohort from the survey, fleet 1. The estimation
#' and operating models only read the platform when \code{conv_fish_tag_attr} leaves a
#' dimension of the released fish to be spread by selectivity.
#'
#' @param conv_tag_release_indicator Release cohorts, one row each.
#'
#' @return Character matrix \code{[n_cohorts x 2]} of platform and fleet, or \code{NULL}
#'   when there are no cohorts.
#'
#' @keywords internal
default_tag_release_platform <- function(conv_tag_release_indicator) {
  n_cohorts <- nrow(conv_tag_release_indicator)
  if(is.null(n_cohorts) || n_cohorts == 0) return(NULL)
  return(matrix(c("survey", "1"), nrow = n_cohorts, ncol = 2, byrow = TRUE, dimnames = list(NULL, c("platform", "fleet"))))
} # end function

#' Set up conventional tagging for the operating model
#'
#' Sets up the release cohorts, release platform, timing of tagging, tag-induced mortality,
#' chronic shedding, the recapture likelihood and reporting rates, and builds the recapture
#' containers. Call after \code{\link{Setup_Sim_Dim}}.
#'
#' @param sim_list Simulation list from \code{\link{Setup_Sim_Dim}}.
#' @param n_tags Number of tags released in each release event (default = \code{NULL}).
#'   Cannot be given together with \code{n_tags_rel_input}.
#' @param n_tags_rel_input Number of tags released in each cohort, in place of \code{n_tags}
#'   (default = \code{NULL}).
#' @param use_conv_fish_tagging Whether fishery tag recaptures are simulated, \code{0} or
#'   \code{1} (default = \code{0}).
#' @param conv_tag_max_liberty Maximum years at liberty tracked for each cohort
#'   (default = \code{n_ages / 2}).
#' @param conv_tag_release_indicator Data frame of release cohorts with columns
#'   \code{regions}, \code{tag_years} and \code{tag_seas} (default = every combination of
#'   region, year and season).
#' @param conv_tag_release_platform Release platform and fleet index of each cohort, as a
#'   character matrix \code{[n_conv_tag_cohorts x 2]} in the same row order as
#'   \code{conv_tag_release_indicator} (default = \code{"survey"}, fleet \code{1}). Options
#'   for the platform:
#'   \itemize{
#'     \item \code{"population"}: Tags released into the population, independent of any
#'       sampling, with \code{fleet = NA}
#'     \item \code{"fishery"}: Tags released through the fishery fleet named in \code{fleet}
#'     \item \code{"survey"}: Tags released through the survey fleet named in \code{fleet}
#'   }
#' @param conv_tag_t_tagging Fraction of the season remaining at release, between 0 and 1,
#'   as a scalar or one value per release event (default = \code{1}). \code{1} is the start
#'   of the season, \code{0.5} mid season and \code{0} the end.
#' @param ln_init_conv_tag_mort Tag-induced mortality at release, log scale, as a scalar or
#'   one value per release event (default = \code{-1000}, effectively none).
#' @param ln_conv_tag_shed Annual chronic tag shedding rate, log scale, as a scalar or one
#'   value per release event (default = \code{-1000}, effectively none).
#' @param conv_fish_tag_attr Dimensions known at release and kept at recapture, as a scalar
#'   or one value per release event (default = \code{"p_a_s"}). Built from \code{"p"}
#'   (population), \code{"a"} (age) and \code{"s"} (sex) joined by underscores:
#'   \code{"p_a_s"}, \code{"a_s"}, \code{"p_a"}, \code{"p_s"}, \code{"a"}, \code{"s"},
#'   \code{"p"} or \code{"none"}. Region and fleet are always kept.
#' @param conv_tag_fish_reporting_input Fishery tag reporting rates, the probability a
#'   recaptured tag is reported \code{[n_regions x n_yrs x n_fish_fleets x n_sims]}
#'   (default = \code{0.5}).
#' @param conv_fish_tag_like Tag recapture likelihood (default = \code{0}). Options:
#'   \itemize{
#'     \item \code{"Poisson"} (\code{0}): Poisson
#'     \item \code{"NegBin"} (\code{1}): Negative binomial
#'     \item \code{"Multinomial_Release"} (\code{2}): Multinomial, conditioned on releases
#'     \item \code{"Multinomial_Recapture"} (\code{3}): Multinomial, conditioned on
#'       recaptures
#'     \item \code{"Dirichlet-Multinomial_Release"} (\code{4}): Dirichlet-multinomial,
#'       conditioned on releases
#'     \item \code{"Dirichlet-Multinomial_Recapture"} (\code{5}): Dirichlet-multinomial,
#'       conditioned on recaptures
#'   }
#' @param ln_conv_fish_tag_theta Overdispersion for the negative binomial and
#'   Dirichlet-multinomial likelihoods, log scale (default = \code{log(1)}).
#' @param conv_tag_pop_pool Population groups whose recaptures the estimation model fits as
#'   one count, as a list of population indices (default = \code{NULL}, one group per
#'   population). A negative binomial is drawn once per group, as in
#'   \code{\link{Setup_Mod_Tagging}}.
#' @param conv_tag_age_pool Age groups whose recaptures the estimation model fits as one
#'   count (default = \code{NULL}, one group per age).
#' @param conv_tag_sex_pool Sex groups whose recaptures the estimation model fits as one
#'   count (default = \code{NULL}, one group per sex).
#' @param conv_tagged_fish_input Released tags by event, population, age and sex
#'   \code{[n_tag_rel_events x n_pop x n_ages x n_sexes]}, as \code{conv_tagged_fish} in the
#'   estimation model (default = \code{NULL}). An event given here is released as given,
#'   while an event left \code{NA} is spread over populations, ages and sexes by the release
#'   platform's selected abundance. \code{\link{simulation_self_test}} and
#'   \code{\link{condition_closed_loop_simulations}} pass the releases of the fitted model.
#'
#' @return Updated \code{sim_list} with tagging inputs and empty containers for tagged fish,
#'   tags available for recapture and recaptures.
#'
#' @export Setup_Sim_Tagging
#' @family Simulation Setup
Setup_Sim_Tagging <- function(
  sim_list,
  n_tags = NULL,
  n_tags_rel_input = NULL,
  use_conv_fish_tagging = 0,
  conv_tag_max_liberty = sim_list$n_ages / 2,
  conv_tag_release_indicator = expand.grid(
    regions = 1:sim_list$n_regions,
    tag_years = 1:sim_list$n_yrs,
    tag_seas = 1:sim_list$n_seas
  ),
  conv_tag_release_platform = default_tag_release_platform(conv_tag_release_indicator),
  conv_tag_t_tagging = 1,
  ln_init_conv_tag_mort = -1000,
  ln_conv_tag_shed = -1000,
  conv_fish_tag_attr = 'p_a_s',
  conv_tag_fish_reporting_input = array(0.5, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_fish_fleets, sim_list$n_sims)),
  conv_fish_tag_like = 0,
  ln_conv_fish_tag_theta = log(1),
  conv_tag_pop_pool = NULL,
  conv_tag_age_pool = NULL,
  conv_tag_sex_pool = NULL,
  conv_tagged_fish_input = NULL
) {

  if(any(use_conv_fish_tagging == 1)) {
    check_sim_dimensions(
      conv_tag_fish_reporting_input,
      n_regions = sim_list$n_regions,
      n_years = sim_list$n_yrs,
      n_fish_fleets = sim_list$n_fish_fleets,
      n_sims = sim_list$n_sims,
      what = "conv_tag_fish_reporting_input"
    )
  }

  # Convert codes to numeric
  conv_fish_tag_like <- convert_to_numeric(conv_fish_tag_like, list(
    Poisson = 0,
    NegBin = 1,
    Multinomial_Release = 2,
    Multinomial_Recapture = 3,
    `Dirichlet-Multinomial_Release` = 4,
    `Dirichlet-Multinomial_Recapture` = 5
  ))

  # Output variables into list
  if(!is.null(n_tags) && !is.null(n_tags_rel_input)) stop("n_tags and n_tags_rel_input cannot be specified simultaneously. n_tags is a scalar, while n_tags_rel_input specifies cohort-specific tags!")
  if(!is.null(n_tags)) sim_list$n_tags <- n_tags
  if(!is.null(n_tags_rel_input)) sim_list$n_tags_rel_input <- n_tags_rel_input
  sim_list$conv_tag_max_liberty <- conv_tag_max_liberty
  sim_list$conv_tag_release_indicator <- conv_tag_release_indicator # tag release indicator (by tag years and regions = a tag cohort)
  sim_list$conv_tag_release_platform <- conv_tag_release_platform # how tags are released
  # how many tag release events there are, tag years by tag region. with tagging off there may be
  # none, so put in a single dummy event
  if(is.null(nrow(conv_tag_release_indicator))) {
    sim_list$n_tag_rel_events <- 1
  } else {
    sim_list$n_tag_rel_events <- nrow(conv_tag_release_indicator)
  }

  # Per-release-event timing / mortality / shedding (scalars are recycled to all events)
  sim_list$conv_tag_t_tagging <- recycle_tag_event_par(conv_tag_t_tagging, sim_list$n_tag_rel_events, "conv_tag_t_tagging") # time of tagging
  sim_list$ln_init_conv_tag_mort <- recycle_tag_event_par(ln_init_conv_tag_mort, sim_list$n_tag_rel_events, "ln_init_conv_tag_mort") # tag induced mortality
  sim_list$ln_conv_tag_shed <- recycle_tag_event_par(ln_conv_tag_shed, sim_list$n_tag_rel_events, "ln_conv_tag_shed") # tag shedding

  # Containers
  sim_list$conv_tagged_fish <- sim_list$conv_tagged_fish_attr <-
    array(0, dim = c(sim_list$n_tag_rel_events, sim_list$n_pop,
                     sim_list$n_ages, sim_list$n_sexes, sim_list$n_sims)) # number of tagged fish

  sim_list$conv_tag_fish_avail <-
    array(0, dim = c(sim_list$conv_tag_max_liberty + 1, sim_list$n_seas, sim_list$n_tag_rel_events,
                     sim_list$n_pop, sim_list$n_regions,
                     sim_list$n_ages, sim_list$n_sexes, sim_list$n_sims)) # tags availiable for recapture every year

  sim_list$obs_conv_tag_fish_recap <- sim_list$pred_conv_tag_fish_recap <-
    array(0, dim = c(sim_list$conv_tag_max_liberty, sim_list$n_seas, sim_list$n_tag_rel_events,
                     sim_list$n_pop, sim_list$n_regions, sim_list$n_ages, sim_list$n_sexes,
                     sim_list$n_fish_fleets, sim_list$n_sims)) # predicted tag recaptures

  sim_list$conv_tag_fish_reporting <- conv_tag_fish_reporting_input # output this into list
  sim_list$use_conv_fish_tagging <- use_conv_fish_tagging # output into list
  sim_list$conv_fish_tag_like <- conv_fish_tag_like # tag likelihood
  sim_list$conv_fish_tag_attr <- recycle_tag_event_par(conv_fish_tag_attr, sim_list$n_tag_rel_events, "conv_fish_tag_attr") # tag release/recapture attributes for fishery conventional tags (one per release event; scalar recycled)
  sim_list$ln_conv_fish_tag_theta <- ln_conv_fish_tag_theta # tag likelihood overdispersion parameter
  # recaptures fit as one count
  if(is.null(conv_tag_pop_pool)) {
    sim_list$conv_tag_pop_pool <- as.list(seq_len(sim_list$n_pop))
  } else {
    sim_list$conv_tag_pop_pool <- conv_tag_pop_pool
  }
  if(is.null(conv_tag_age_pool)) {
    sim_list$conv_tag_age_pool <- as.list(seq_len(sim_list$n_ages))
  } else {
    sim_list$conv_tag_age_pool <- conv_tag_age_pool
  }
  if(is.null(conv_tag_sex_pool)) {
    sim_list$conv_tag_sex_pool <- as.list(seq_len(sim_list$n_sexes))
  } else {
    sim_list$conv_tag_sex_pool <- conv_tag_sex_pool
  }

  # releases given by age are taken as they are, an event of NA is spread at release
  if(!is.null(conv_tagged_fish_input)) {
    release_dim <- c(sim_list$n_tag_rel_events, sim_list$n_pop, sim_list$n_ages, sim_list$n_sexes)
    if(length(dim(conv_tagged_fish_input)) != 4 || any(dim(conv_tagged_fish_input)[2:4] != release_dim[2:4]) ||
       dim(conv_tagged_fish_input)[1] > release_dim[1]) {
      stop("conv_tagged_fish_input must be [n_tag_rel_events, n_pop, n_ages, n_sexes] (", paste(release_dim, collapse = ", "),
           "), the tags each release event put out by population, age and sex.")
    }
    releases <- array(NA, dim = release_dim)
    releases[seq_len(dim(conv_tagged_fish_input)[1]),,,] <- conv_tagged_fish_input # events past the given ones are spread at release
    sim_list$conv_tagged_fish_input <- releases
  }

  return(sim_list)

} # end function

#' Recycle a tag release event value to every event
#'
#' Helper function used by \code{\link{Setup_Sim_Tagging}} and
#' \code{\link{Setup_Mod_Tagging}}. A scalar is recycled to every release event, a vector of
#' length \code{n_events} is kept, and any other length stops setup.
#'
#' @param x Scalar or vector.
#' @param n_events Number of tag release events.
#' @param what Argument name used in the error message.
#'
#' @return Vector of length \code{n_events}.
#'
#' @keywords internal
recycle_tag_event_par <- function(x, n_events, what) {
  if(length(x) == 1) return(rep(x, n_events))
  if(length(x) != n_events) stop(what, " must be length 1 (recycled to all release events) or length n_tag_rel_events (", n_events, "). Got length ", length(x), ".")
  return(x)
} # end function

#' Map a tag parameter with one value per release event
#'
#' Helper function used by \code{\link{Setup_Mod_Tagging}} to build the map for initial
#' tag-induced mortality (\code{ln_init_conv_tag_mort}) or chronic tag shedding
#' (\code{ln_conv_tag_shed}). The parameter is mapped off when no fleet uses conventional
#' tagging.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param par_name Parameter to map, \code{"ln_init_conv_tag_mort"} or
#'   \code{"ln_conv_tag_shed"}.
#' @param spec How the parameter is estimated. Options:
#'   \itemize{
#'     \item \code{"fix"}: Fixed at its starting values
#'     \item \code{"est_shared"}: One value shared across release events
#'     \item \code{"est_all"}: One value per release event, which warns since it is often
#'       not identifiable
#'   }
#' @param label Name of the parameter in messages.
#'
#' @return Updated \code{input_list} with the map for \code{par_name}.
#'
#' @keywords internal
do_conv_tag_event_mapping <- function(input_list,
                                      par_name,
                                      spec,
                                      label
                                      ) {

  n_tag_events <- length(input_list$par[[par_name]]) # one parameter per release event
  spec_name <- paste0(sub("^ln_", "", par_name), "_spec") # setup argument the option came from

  # no conventional tagging, so nothing to estimate
  if(all(input_list$data$use_conv_fish_tagging == 0)) input_list$map[[par_name]] <- factor(rep(NA, n_tag_events))

  if(any(input_list$data$use_conv_fish_tagging == 1)) {

    # Validate input
    if(!spec %in% c("fix", "est_shared", "est_all")) stop(spec_name, " is incorrectly specified. Should be one of these: fix, est_shared, est_all")

    # Fixed at starting values
    if(spec == "fix") input_list$map[[par_name]] <- factor(rep(NA, n_tag_events))

    # Shared across release events
    if(spec == "est_shared") input_list$map[[par_name]] <- factor(rep(1, n_tag_events))

    # Unique for each release event
    if(spec == "est_all") {
      input_list$map[[par_name]] <- factor(1:n_tag_events)
      warning(spec_name, " = 'est_all' estimates an independent ", tolower(label), " value for each of the ", n_tag_events, " tag release events. This is frequently non-identifiable (", tolower(label), " is confounded with natural and fishing mortality, and per-event recaptures are often sparse). Consider 'est_shared' or fixing the parameter unless you have strong prior/data support for event-specific values.")
    } # end if est_all

    # Print Message
    collect_message("Conventional ", label, " is specified as: ", spec)

  } # end if any conventional tagging

  return(input_list)

} # end function

#' Map the tag recapture overdispersion
#'
#' Helper function used by \code{\link{Setup_Mod_Tagging}} to build the map for
#' \code{ln_conv_fish_tag_theta}. It is estimated under the negative binomial and
#' Dirichlet-multinomial likelihoods (\code{1}, \code{4}, \code{5}), and mapped off under
#' the Poisson and multinomial likelihoods or when no fleet uses conventional tagging.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#'
#' @return Updated \code{input_list} with \code{$map$ln_conv_fish_tag_theta}.
#'
#' @keywords internal
do_conv_tag_theta_mapping <- function(input_list) {
  if(all(input_list$data$use_conv_fish_tagging == 0)) input_list$map$ln_conv_fish_tag_theta <- factor(NA) # tag overdispersion
  if(any(input_list$data$use_conv_fish_tagging == 1)) {
    # Tag Overdispersion
    if(input_list$data$conv_fish_tag_like %in% c(0,2,3)) input_list$map$ln_conv_fish_tag_theta <- factor(NA)
    if(input_list$data$conv_fish_tag_like %in% c(1,4,5)) input_list$map$ln_conv_fish_tag_theta <- factor(1)
  }
  return(input_list)
} # end function

#' Map the fishery tag reporting rates
#'
#' Helper function used by \code{\link{Setup_Mod_Tagging}} to build the map for
#' \code{conv_tag_fish_reporting_pars}
#' \code{[n_regions x max_tagrep_blocks x n_fish_fleets]}, logit scale. Reporting rates are
#' estimated only for fleets with \code{use_conv_fish_tagging = 1}, and only under the
#' likelihoods conditioned on releases (\code{0}, \code{1}, \code{2}, \code{4}).
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param conv_tagrep_spec How the reporting rates are shared. Options:
#'   \itemize{
#'     \item \code{"est_all"}: One per region, fleet and block
#'     \item \code{"est_shared_r"}: Shared across regions within each fleet and block
#'     \item \code{"est_shared_f"}: Shared across tagging fleets within each region and
#'       block
#'     \item \code{"est_shared_r_f"}: Shared across regions and tagging fleets within each
#'       block
#'     \item \code{"fix"}: Fixed at their starting values
#'   }
#'   The shared options need the same blocks in every region or fleet that is shared.
#'
#' @return Updated \code{input_list} with \code{$map$conv_tag_fish_reporting_pars}.
#'
#' @keywords internal
do_conv_tag_fish_reporting_pars_mapping <- function(input_list, conv_tagrep_spec) {

  # nothing estimated without tagging data
  if(all(input_list$data$use_conv_fish_tagging == 0)) {
    input_list$map$conv_tag_fish_reporting_pars <- factor(rep(NA, length(input_list$par$conv_tag_fish_reporting_pars)))
  }

  if(any(input_list$data$use_conv_fish_tagging == 1)) {

    # sharing starts from the first fleet with tagging data
    first_active_fleet <- min(which(input_list$data$use_conv_fish_tagging == 1))
    map_TagRep <- input_list$par$conv_tag_fish_reporting_pars
    map_TagRep[] <- NA
    tagrep_counter <- 1

    if(input_list$data$conv_fish_tag_like %in% c(0,1,2,4)) {

      # Validate inputs
      if(!conv_tagrep_spec %in% c("est_all", "est_shared_r", "est_shared_f", "est_shared_r_f", "fix")) {
        stop("Tag Reporting Specification is not correctly specified. Needs to be fix, est_all, est_shared_r, est_shared_f, or est_shared_r_f")
      }

      # Block consistency checks for sharing specs
      if(conv_tagrep_spec == "est_shared_r") {
        # blocks must match across regions within each fleet
        for(f in 1:input_list$data$n_fish_fleets) {
          ref_blocks <- input_list$data$conv_tag_fish_reporting_blocks[1,,f]
          for(rr in 1:input_list$data$n_regions) {
            if(!identical(as.vector(input_list$data$conv_tag_fish_reporting_blocks[rr,,f]), as.vector(ref_blocks))) {
              stop("est_shared_r requires consistent tag reporting block structure across all regions within each fleet.")
            }
          } # end rr loop
        } # end f loop
      }

      if(conv_tagrep_spec == "est_shared_f") {
        # blocks must match across fleets within each region
        for(r in 1:input_list$data$n_regions) {
          ref_blocks <- input_list$data$conv_tag_fish_reporting_blocks[r,,1]
          for(ff in 1:input_list$data$n_fish_fleets) {
            if(!identical(as.vector(input_list$data$conv_tag_fish_reporting_blocks[r,,ff]), as.vector(ref_blocks))) {
              stop("est_shared_f requires consistent tag reporting block structure across all fleets within each region.")
            }
          } # end ff loop
        } # end r loop
      }

      if(conv_tagrep_spec == "est_shared_r_f") {
        # blocks must match across all regions and fleets
        ref_blocks <- input_list$data$conv_tag_fish_reporting_blocks[1,,1]
        for(r in 1:input_list$data$n_regions) {
          for(f in 1:input_list$data$n_fish_fleets) {
            if(!identical(as.vector(input_list$data$conv_tag_fish_reporting_blocks[r,,f]), as.vector(ref_blocks))) {
              stop("est_shared_r_f requires consistent tag reporting block structure across all regions and fleets.")
            }
          } # end f loop
        } # end r loop
      }

      if(conv_tagrep_spec == 'fix') map_TagRep[] <- NA

      for(r in 1:input_list$data$n_regions) {
        for(f in 1:input_list$data$n_fish_fleets) {
          tagrep_blocks_tmp <- unique(as.vector(input_list$data$conv_tag_fish_reporting_blocks[r,,f]))

          if(input_list$data$use_conv_fish_tagging[f] == 1) {
            for(b in seq_along(tagrep_blocks_tmp)) {

              if(conv_tagrep_spec == 'est_all') {
                map_TagRep[r,b,f] <- tagrep_counter
                tagrep_counter <- tagrep_counter + 1
              }

              if(conv_tagrep_spec == 'est_shared_r' && r == 1) {
                for(rr in 1:input_list$data$n_regions) {
                  if(tagrep_blocks_tmp[b] %in% input_list$data$conv_tag_fish_reporting_blocks[rr,,f]) {
                    map_TagRep[rr,b,f] <- tagrep_counter
                  }
                } # end rr loop
                tagrep_counter <- tagrep_counter + 1
              }

              if(conv_tagrep_spec == 'est_shared_f' && f == first_active_fleet) {
                for(ff in 1:input_list$data$n_fish_fleets) {
                  if(input_list$data$use_conv_fish_tagging[ff] == 1 &&
                     tagrep_blocks_tmp[b] %in% input_list$data$conv_tag_fish_reporting_blocks[r,,ff]) {
                    map_TagRep[r,b,ff] <- tagrep_counter
                  }
                } # end ff loop
                tagrep_counter <- tagrep_counter + 1
              }

              if(conv_tagrep_spec == 'est_shared_r_f' && r == 1 && f == first_active_fleet) {
                for(rr in 1:input_list$data$n_regions) {
                  for(ff in 1:input_list$data$n_fish_fleets) {
                    if(input_list$data$use_conv_fish_tagging[ff] == 1 &&
                       tagrep_blocks_tmp[b] %in% input_list$data$conv_tag_fish_reporting_blocks[rr,,ff]) {
                      map_TagRep[rr,b,ff] <- tagrep_counter
                    }
                  } # end ff loop
                } # end rr loop
                tagrep_counter <- tagrep_counter + 1
              }

            } # end b loop

          } # end if
        } # end f loop
      } # end r loop

      collect_message("Conventional Tag Reporting is specified as: ", conv_tagrep_spec)
    }

    input_list$map$conv_tag_fish_reporting_pars <- factor(map_TagRep)
  }

  return(input_list)

} # end function


#' Set up conventional tagging for the estimation model
#'
#' Sets up the release cohorts and recapture data, the tag likelihood, the mixing period,
#' the release platform, which dimensions are known at release and how recaptures are
#' pooled, and the reporting rate blocks, sharing and priors. Call after
#' \code{\link{Setup_Mod_Dim}}.
#'
#' @param input_list Input list with \code{$data}, \code{$par}, \code{$map} and
#'   \code{$verbose}.
#' @param use_conv_fish_tagging Whether each fleet's tag recaptures are fit, \code{0} or
#'   \code{1} for each fleet (default = \code{0} for every fleet).
#' @param conv_tag_release_indicator Release region, year and season of each cohort, as a
#'   matrix \code{[n_conv_tag_cohorts x 3]} (default = \code{NULL}). Required when any
#'   \code{use_conv_fish_tagging = 1}.
#' @param conv_tag_max_liberty Maximum years at liberty fit, where later recaptures are
#'   ignored (default = \code{0}). Must be greater than \code{0} when tagging is used.
#' @param conv_tagged_fish Fish released in each cohort \code{[n_conv_tag_cohorts x n_pop x
#'   n_ages x n_sexes]} (default = \code{NULL}). Dimensions not known at release
#'   (\code{conv_fish_tag_attr}) put all their fish in index 1 and zero elsewhere.
#' @param obs_conv_tag_fish_recap Observed recaptures \code{[conv_tag_max_liberty x n_seas x
#'   n_conv_tag_cohorts x n_pop x n_regions x n_ages x n_sexes x n_fish_fleets]}
#'   (default = \code{NULL}).
#' @param conv_fish_tag_like Tag recapture likelihood (default = \code{NULL}). Options:
#'   \itemize{
#'     \item \code{"Poisson"}: Poisson
#'     \item \code{"NegBin"}: Negative binomial
#'     \item \code{"Multinomial_Release"}: Multinomial, conditioned on releases
#'     \item \code{"Multinomial_Recapture"}: Multinomial, conditioned on recaptures
#'     \item \code{"Dirichlet-Multinomial_Release"}: Dirichlet-multinomial, conditioned on
#'       releases
#'     \item \code{"Dirichlet-Multinomial_Recapture"}: Dirichlet-multinomial, conditioned on
#'       recaptures
#'   }
#'   Reporting rates are only estimated under the likelihoods conditioned on releases, and
#'   the overdispersion only under the negative binomial and Dirichlet-multinomial.
#' @param conv_tag_mixing_period Years (or seasons, in a seasonal model) after release
#'   before recaptures are fit, so tags can mix before they inform movement
#'   (default = \code{1}).
#' @param conv_tag_t_tagging Fraction of the season remaining at release, between 0 and 1,
#'   as a scalar or one value per cohort (default = \code{1}). \code{1} is the start of the
#'   season, \code{0.5} mid season and \code{0} the end.
#' @param use_conv_tag_fishrep_prior Whether priors are placed on the reporting rates,
#'   \code{0} or \code{1} (default = \code{0}).
#' @param conv_tag_fishrep_prior Data frame of reporting rate priors with columns
#'   \code{region}, \code{block}, \code{fleet}, \code{mu}, \code{sd} and \code{type}, one
#'   row per parameter (default = \code{NULL}). \code{type = 0} is a symmetric beta with
#'   \code{sd} as its concentration, and \code{type = 1} a beta with mean \code{mu} and
#'   standard deviation \code{sd}.
#' @param conv_tag_pop_pool Population groups whose recaptures are fit as one count, as a
#'   list of population indices, such as \code{list(1:2, 3)} (default = one group per
#'   population). Use \code{list(1:n_pop)} when population is not known at release.
#' @param conv_tag_age_pool Age groups whose recaptures are fit as one count, such as
#'   \code{list(1:5, 6:10)} (default = one group per age). Use \code{list(1:n_ages)} when
#'   age is not known at release.
#' @param conv_tag_sex_pool Sex groups whose recaptures are fit as one count
#'   (default = one group per sex). Use \code{list(1:n_sexes)} when sex is not known at
#'   release.
#' @param init_conv_tag_mort_spec How the initial tag-induced mortality
#'   \code{ln_init_conv_tag_mort} is estimated (default = \code{NULL}). Required when any
#'   fleet uses conventional tagging. Options:
#'   \itemize{
#'     \item \code{"est_all"}: One value per release event, which warns since it is often
#'       not identifiable
#'     \item \code{"est_shared"}: One value shared across release events
#'     \item \code{"fix"}: Fixed at the starting values
#'   }
#' @param conv_tag_shed_spec How the chronic tag shedding rate \code{ln_conv_tag_shed} is
#'   estimated, same options as \code{init_conv_tag_mort_spec} (default = \code{NULL}).
#'   Required when any fleet uses conventional tagging.
#' @param conv_tagrep_spec How the reporting rates are estimated (default = \code{"fix"},
#'   which warns). Options:
#'   \itemize{
#'     \item \code{"est_all"}: One per region, fleet and block
#'     \item \code{"est_shared_r"}: Shared across regions within each fleet and block
#'     \item \code{"est_shared_f"}: Shared across tagging fleets within each region and
#'       block
#'     \item \code{"est_shared_r_f"}: Shared across regions and tagging fleets within each
#'       block
#'     \item \code{"fix"}: Fixed at the starting values
#'   }
#'   The shared options need the same blocks in every region or fleet that is shared. Not
#'   estimated under the likelihoods conditioned on recaptures.
#' @param conv_tag_fish_reporting_blocks Time blocks for the fishery reporting rates, as
#'   \code{"none_Region_r_Fleet_f"} or \code{"Block_b_Year_y1-y2_Region_r_Fleet_f"}, where
#'   \code{y2} may be \code{"terminal"} (default = \code{NULL}, one block per region and
#'   fleet).
#' @param conv_fish_tag_attr Dimensions known at release, as a scalar or one value per
#'   release event (default = \code{"p_a_s"}). Built from \code{"p"} (population),
#'   \code{"a"} (age) and \code{"s"} (sex) joined by underscores: \code{"p_a_s"},
#'   \code{"a_s"}, \code{"p_a"}, \code{"p_s"}, \code{"a"}, \code{"s"}, \code{"p"} or
#'   \code{"none"}. Region and fleet are always kept, and a dimension not known at release
#'   is spread by the release platform. A dimension can only be split into several pooling
#'   groups if every release event knows it, otherwise its pooling argument is set to one
#'   group with a warning.
#' @param conv_tag_release_platform Release platform and fleet index of each cohort, as a
#'   character matrix \code{[n_conv_tag_cohorts x 2]} in the form used by
#'   \code{\link{Setup_Sim_Tagging}} (default = \code{NULL}, the survey, fleet 1).
#' @param ... Starting values by name:
#'   \itemize{
#'     \item \code{ln_init_conv_tag_mort}, \code{ln_conv_tag_shed}: A scalar or one value
#'       per cohort, log scale (default = \code{-1000})
#'     \item \code{ln_conv_fish_tag_theta}: Log scale (default = \code{0})
#'     \item \code{conv_tag_fish_reporting_pars}: \code{[n_regions x max_tagrep_blocks x
#'       n_fish_fleets]}, logit scale (default = \code{0}, a reporting rate of 0.5). Fleets
#'       without tagging are set to \code{-1000}
#'   }
#'
#' @return Updated \code{input_list} with tagging data, parameters and mapping.
#'
#' @export Setup_Mod_Tagging
#' @family Model Setup
Setup_Mod_Tagging <- function(input_list,
                              use_conv_fish_tagging = rep(0, input_list$data$n_fish_fleets),
                              conv_tag_release_indicator = NULL,
                              conv_tag_max_liberty = 0,
                              conv_tagged_fish = NULL,
                              obs_conv_tag_fish_recap = NULL,
                              conv_fish_tag_like = NULL,
                              conv_tag_mixing_period = 1,
                              conv_tag_t_tagging = 1,
                              use_conv_tag_fishrep_prior = 0,
                              conv_tag_fishrep_prior = NULL,
                              conv_tag_pop_pool = as.list(1:input_list$data$n_pop),
                              conv_tag_age_pool = as.list(seq_along(input_list$data$ages)),
                              conv_tag_sex_pool = as.list(1:input_list$data$n_sexes),
                              init_conv_tag_mort_spec = NULL,
                              conv_tag_shed_spec = NULL,
                              conv_tagrep_spec = 'fix',
                              conv_tag_fish_reporting_blocks = NULL,
                              conv_fish_tag_attr = 'p_a_s',
                              conv_tag_release_platform = NULL,
                              ...
                              ) {

  messages_list <<- character(0) # string to attach to for printing messages
  starting_values <- list(...)
  if(input_list$store_config) input_list$config$Setup_Mod_Tagging <- mget(names(formals()))[-1]

  # left NULL, these are stored as NA, which is how the model reads an input that is not given
  if(is.null(conv_tagged_fish)) conv_tagged_fish <- NA
  if(is.null(obs_conv_tag_fish_recap)) obs_conv_tag_fish_recap <- NA
  if(is.null(conv_fish_tag_like)) conv_fish_tag_like <- NA

  # Input Validation --------------------------------------------------------

  # Checking data and other specifications
  if(any(use_conv_fish_tagging == 1)) {

    # check specifications
    if(is.na(sum(conv_tagged_fish))) stop("No data is provided for conv_tagged_fish")
    if(is.na(sum(obs_conv_tag_fish_recap))) stop("No data is provided for obs_conv_tag_fish_recap")
    if(is.na(conv_fish_tag_like)) stop("No likelihood is provided for conv_fish_tag_like")
    if(conv_tag_max_liberty == 0) stop("conv_tag_max_liberty must be greater than 0")
    if(conv_tagrep_spec == 'fix') warning("Note that tag reporting rates is fixed. Specify est_all or est_shared_r if this was not the intention.")

    # Check data
    check_data_dimensions(
      conv_tagged_fish,
      n_conv_tag_cohorts = nrow(conv_tag_release_indicator),
      n_ages = length(input_list$data$ages),
      n_sexes = input_list$data$n_sexes,
      n_pop = input_list$data$n_pop,
      what = 'conv_tagged_fish'
    )

    check_data_dimensions(
      obs_conv_tag_fish_recap,
      conv_tag_max_liberty = conv_tag_max_liberty,
      n_pop = input_list$data$n_pop,
      n_seas = input_list$data$n_seas,
      n_regions = input_list$data$n_regions,
      n_fish_fleets = input_list$data$n_fish_fleets,
      n_conv_tag_cohorts = nrow(conv_tag_release_indicator),
      n_ages = length(input_list$data$ages),
      n_sexes = input_list$data$n_sexes,
      what = 'obs_conv_tag_fish_recap'
    )
  }

  # Checking tagging priors
  if(use_conv_tag_fishrep_prior == 1) {
    required_cols <- c("region", "block", "fleet", "mu", "sd", 'type')
    missing_cols <- setdiff(required_cols, names(conv_tag_fishrep_prior))
    if(length(missing_cols) > 0) {
      stop("conv_tag_fishrep_prior is missing required columns: ", paste(missing_cols, collapse = ", "))
    }
    collect_message("Tagging priors are used")
  }

  # Checking tag likelihoods
  tag_like_map <- data.frame(type = c("Poisson", "NegBin", "Multinomial_Release", "Multinomial_Recapture",
                                      "Dirichlet-Multinomial_Release", "Dirichlet-Multinomial_Recapture"), num = c(0,1,2,3,4,5))

  if(is.na(conv_fish_tag_like)) {
    conv_fish_tag_like_vals <- 999
  } else {
    if(!conv_fish_tag_like %in% c(tag_like_map$type)) stop("Tag Likelihood not correctly specified. Should be one of these: Poisson, NegBin, Multinomial_Release, Multinomial_Recapture, Dirichlet-Multinomial_Release, Dirichlet-Multinomial_Recapture")
    conv_fish_tag_like_vals <- tag_like_map$num[tag_like_map$type == conv_fish_tag_like]
    collect_message("Conventional Tag Likelihood specified as: ", conv_fish_tag_like)
  }


  # Tag Pooling Options -----------------------------------------------------
  # If movement is pooled either across pops, sexes or ages
  if(is.character(conv_tag_pop_pool)) {
    if(conv_tag_pop_pool == "all") move_pop_tag_pool_vals = list(1:input_list$data$n_pop)
  } else {
    move_pop_tag_pool_vals = conv_tag_pop_pool
  }

  if(is.character(conv_tag_age_pool)) {
    if(conv_tag_age_pool == "all") move_age_tag_pool_vals = list(seq_along(input_list$data$ages))
  } else {
    move_age_tag_pool_vals = conv_tag_age_pool
  }

  if(is.character(conv_tag_sex_pool)) {
    if(conv_tag_sex_pool == "all") move_sex_tag_pool_vals = list(1:input_list$data$n_sexes)
  } else {
    move_sex_tag_pool_vals = conv_tag_sex_pool
  }

  # one setting per release event saying what is known about a fish when it is tagged. the events
  # are counted here because the number of cohorts is not worked out until further down
  n_events_attr <- if(all(use_conv_fish_tagging == 0)) 1 else nrow(conv_tag_release_indicator)
  conv_fish_tag_attr <- recycle_tag_event_par(conv_fish_tag_attr, max(n_events_attr, 1), "conv_fish_tag_attr")

  # recaptures can only be separated by population, age or sex if every release event knows it, so
  # pool them together and warn when one does not
  attr_parts_list <- strsplit(conv_fish_tag_attr, "_")
  all_pop_attended <- TRUE
  all_age_attended <- TRUE
  all_sex_attended <- TRUE
  for(i in seq_along(attr_parts_list)) {
    if(!"p" %in% attr_parts_list[[i]]) all_pop_attended <- FALSE
    if(!"a" %in% attr_parts_list[[i]]) all_age_attended <- FALSE
    if(!"s" %in% attr_parts_list[[i]]) all_sex_attended <- FALSE
  } # end i loop

  if(!all_pop_attended && length(move_pop_tag_pool_vals) > 1) {
    warning("conv_tag_pop_pool has more than one group but 'p' is not attended in every release event's conv_fish_tag_attr. ",
            "Overriding to list(1:n_pop) to pool all populations.")
    move_pop_tag_pool_vals <- list(1:input_list$data$n_pop)
  }

  if(!all_age_attended && length(move_age_tag_pool_vals) > 1) {
    warning("conv_tag_age_pool has more than one group but 'a' is not attended in every release event's conv_fish_tag_attr. ",
            "Overriding to list(1:n_ages) to pool all ages.")
    move_age_tag_pool_vals <- list(seq_along(input_list$data$ages))
  }

  if(!all_sex_attended && length(move_sex_tag_pool_vals) > 1) {
    warning("conv_tag_sex_pool has more than one group but 's' is not attended in every release event's conv_fish_tag_attr. ",
            "Overriding to list(1:n_sexes) to pool all sexes.")
    move_sex_tag_pool_vals <- list(1:input_list$data$n_sexes)
  }

  collect_message("Conventional Tagging data are fit to ", length(move_pop_tag_pool_vals), " population groups")
  collect_message("Conventional Tagging data are fit to ", length(move_age_tag_pool_vals), " age groups")
  collect_message("Conventional Tagging data are fit to ", length(move_sex_tag_pool_vals), " sex groups")

  # Tag Reporting Rates Options ---------------------------------------------
  conv_tag_fish_reporting_blocks_mat <- array(NA, dim = c(input_list$data$n_regions, length(input_list$data$years), input_list$data$n_fish_fleets))

  if(!is.null(conv_tag_fish_reporting_blocks)) {
    for(i in seq_along(conv_tag_fish_reporting_blocks)) {

      # Extract out components from list
      tmp <- conv_tag_fish_reporting_blocks[i]
      tmp_vec <- unlist(strsplit(tmp, "_"))

      if(!tmp_vec[1] %in% c("none", "Block")) stop("Tag Reporting Blocks not correctly specified. This should be either none_Region_x_Fleet_x or Block_x_Year_x-y_Region_x_Fleet_x")

      # extract out fleets if constant
      if(tmp_vec[1] == "none") {
        region <- as.numeric(tmp_vec[3]) # get region index
        fleet <- as.numeric(tmp_vec[5]) # get fleet index
        conv_tag_fish_reporting_blocks_mat[region,,fleet] <- 1 # input tag reporting time block
      }

      if(tmp_vec[1] == "Block") {
        block_val <- as.numeric(tmp_vec[2]) # get block value
        region <- as.numeric(tmp_vec[6]) # get region value
        fleet <- as.numeric(tmp_vec[8]) # get fleet value

        # get year ranges
        if(!str_detect(tmp, "terminal")) { # if not terminal year
          year_range <- as.numeric(unlist(strsplit(tmp_vec[4], "-")))
          years <- year_range[1]:year_range[2] # get sequence of years
        } else { # if terminal year
          year_range <- unlist(strsplit(tmp_vec[4], '-'))[1] # get year range
          years <- as.numeric(year_range):length(input_list$data$years) # get sequence of years
        }

        conv_tag_fish_reporting_blocks_mat[region,years,fleet] <- block_val # input tag reporting time block
      }

    } # end i loop
  } else {
    conv_tag_fish_reporting_blocks_mat[] <- 1
  }

  for(f in 1:input_list$data$n_fish_fleets) {
    for(r in 1:input_list$data$n_regions) {
      collect_message("Conventional Tag Reporting estimated with ", length(unique(conv_tag_fish_reporting_blocks_mat[r,,f])), " blocks for region ", r, " and fleet ", f)
    } # end r loop
  } # end f loop


  # Populate Data List ------------------------------------------------------

  input_list$data$use_conv_fish_tagging <- use_conv_fish_tagging
  input_list$data$conv_tag_release_indicator <- conv_tag_release_indicator
  if(all(use_conv_fish_tagging == 0)) input_list$data$n_conv_tag_cohorts <- 0
  if(any(use_conv_fish_tagging == 1)) input_list$data$n_conv_tag_cohorts <- nrow(conv_tag_release_indicator)
  input_list$data$conv_tag_max_liberty <- conv_tag_max_liberty
  input_list$data$conv_tagged_fish <- conv_tagged_fish
  input_list$data$obs_conv_tag_fish_recap <- obs_conv_tag_fish_recap
  input_list$data$conv_fish_tag_like <- conv_fish_tag_like_vals
  input_list$data$conv_tag_mixing_period <- conv_tag_mixing_period
  input_list$data$conv_tag_t_tagging <- recycle_tag_event_par(conv_tag_t_tagging, max(input_list$data$n_conv_tag_cohorts, 1), "conv_tag_t_tagging")
  input_list$data$use_conv_tag_fishrep_prior <- use_conv_tag_fishrep_prior
  input_list$data$conv_tag_fishrep_prior <- conv_tag_fishrep_prior
  input_list$data$conv_tag_pop_pool <- move_pop_tag_pool_vals
  input_list$data$conv_tag_age_pool <- move_age_tag_pool_vals
  input_list$data$conv_tag_sex_pool <- move_sex_tag_pool_vals
  input_list$data$conv_tag_fish_reporting_blocks <- conv_tag_fish_reporting_blocks_mat
  input_list$data$conv_fish_tag_attr <- conv_fish_tag_attr
  if(is.null(conv_tag_release_platform)) conv_tag_release_platform <- default_tag_release_platform(conv_tag_release_indicator)
  input_list$data$conv_tag_release_platform <- conv_tag_release_platform

  # Populate Parameter List ------------------------------------------------------

  n_tag_par_events <- max(input_list$data$n_conv_tag_cohorts, 1) # one value per release event; length-1 placeholder when tagging is inactive

  # Initial tag induced mortality
  if("ln_init_conv_tag_mort" %in% names(starting_values)) {
    input_list$par$ln_init_conv_tag_mort <- recycle_tag_event_par(starting_values$ln_init_conv_tag_mort, n_tag_par_events, "ln_init_conv_tag_mort")
  } else {
    input_list$par$ln_init_conv_tag_mort <- rep(-1000, n_tag_par_events)
  }

  # Chronic tag shedding
  if("ln_conv_tag_shed" %in% names(starting_values)) {
    input_list$par$ln_conv_tag_shed <- recycle_tag_event_par(starting_values$ln_conv_tag_shed, n_tag_par_events, "ln_conv_tag_shed")
  } else {
    input_list$par$ln_conv_tag_shed <- rep(-1000, n_tag_par_events)
  }

  # tag overdispersion parameter
  input_list$par$ln_conv_fish_tag_theta <- 0
  input_list$par$ln_conv_fish_tag_theta <- use_starting_value(input_list$par$ln_conv_fish_tag_theta, starting_values, "ln_conv_fish_tag_theta")

  # tag reporting rate parameters
  max_tagrep_blks <- max(apply(input_list$data$conv_tag_fish_reporting_blocks, c(1,3), FUN = function(x) length(unique(x)))) # figure out maximum number of tag reporting rate blocks for each region and fleet
  input_list$par$conv_tag_fish_reporting_pars <- array(0, dim = c(input_list$data$n_regions, max_tagrep_blks, input_list$data$n_fish_fleets)) # specified at 0.5 in inverse logit space
  input_list$par$conv_tag_fish_reporting_pars <- use_starting_value(input_list$par$conv_tag_fish_reporting_pars, starting_values, "conv_tag_fish_reporting_pars")

  # For fleets with no tagging data, set reporting pars to -1000 on the logit scale
  # (effectively zero reporting probability; these will be fixed via map)
  if(any(input_list$data$use_conv_fish_tagging == 0)) input_list$par$conv_tag_fish_reporting_pars[,, which(input_list$data$use_conv_fish_tagging == 0)] <- -1000

  # Mapping Options ---------------------------------------------------------
  input_list <- do_conv_tag_event_mapping(
    input_list = input_list,
    par_name = "ln_init_conv_tag_mort",
    spec = init_conv_tag_mort_spec,
    label = "Initial Tag Mortality"
  ) # initial tag mortality

  input_list <- do_conv_tag_event_mapping(
    input_list = input_list,
    par_name = "ln_conv_tag_shed",
    spec = conv_tag_shed_spec,
    label = "Chronic Tag Shedding"
  ) # chronic tag shedding

  # mirror the shedding map into the data so the tag observation model knows which release events share a rate
  input_list$data$map_ln_conv_tag_shed <- array(as.numeric(input_list$map$ln_conv_tag_shed), dim = length(input_list$par$ln_conv_tag_shed))
  input_list <- do_conv_tag_theta_mapping(input_list)
  input_list <- do_conv_tag_fish_reporting_pars_mapping(input_list, conv_tagrep_spec)

  # Print Messages ----------------------------------------------------------
  if(input_list$verbose && any(use_conv_fish_tagging == 1)) {
    for(msg in messages_list) {
      message(msg)
    } # end msg loop
  }

  return(input_list)

} # end function
