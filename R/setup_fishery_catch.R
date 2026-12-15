# Stage 1 of 3: model setup
#
# Catch and fishing mortality inputs, plus discard mortality rate. Setup_Mod_Catch_and_F builds the
# maps for F, its deviations, the catch and discard observation error, and the discard mortality rate.

#' Map fishing mortality process error (sigmaF) parameters
#'
#' Builds the map for \code{ln_sigmaF} \code{[n_regions x n_seas x n_fish_fleets]}, the
#' log-scale standard deviation of the fishing mortality deviations.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param sigmaF_spec How \code{ln_sigmaF} is estimated. Options: \code{"est_all"} (by
#'   region, season and fleet), \code{"fix"}, or \code{"est_shared_"} followed by the
#'   dimensions shared across, from \code{r} (region), \code{seas} (season) and \code{f}
#'   (fleet) in that order and joined by underscores (e.g., \code{"est_shared_r_seas"}).
#'
#' @return Updated \code{input_list} with \code{$map$ln_sigmaF}.
#'
#' @keywords internal
do_sigmaF_mapping <- function(input_list, sigmaF_spec) {

  # Sigma F -----------------------------------------------------------------
  dims <- c(region = input_list$data$n_regions,
            season = input_list$data$n_seas,
            fleet  = input_list$data$n_fish_fleets)

  input_list$map$ln_sigmaF <- build_shared_spec_map(
    dims = dims,
    spec = sigmaF_spec,
    dim_abbrev = c(r = "region", seas = "season", f = "fleet")
  )

  # Print Message
  collect_message("sigmaF is specified as: ", sigmaF_spec)

  return(input_list)
}

#' Map the AR1 correlation of fishing mortality deviations
#'
#' Builds the map for \code{Fdev_rho} \code{[n_regions x n_seas x n_fish_fleets]}. All
#' values are turned off unless \code{Fdev_model = "ar1"}.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param Fdev_rho_spec How \code{Fdev_rho} is estimated, with the same options as
#'   \code{sigmaF_spec} in \code{\link{do_sigmaF_mapping}}.
#'
#' @return Updated \code{input_list} with \code{$map$Fdev_rho}.
#'
#' @keywords internal
do_Fdev_rho_mapping <- function(input_list, Fdev_rho_spec) {

  dims <- c(region = input_list$data$n_regions,
            season = input_list$data$n_seas,
            fleet  = input_list$data$n_fish_fleets)

  if(input_list$data$Fdev_model != 3) { # only AR1 uses Fdev_rho
    input_list$map$Fdev_rho <- factor(rep(NA, prod(dims)))
  } else {
    input_list$map$Fdev_rho <- build_shared_spec_map(
      dims = dims,
      spec = Fdev_rho_spec,
      dim_abbrev = c(r = "region", seas = "season", f = "fleet")
    )
  }

  collect_message("Fdev_rho is specified as: ", Fdev_rho_spec)

  return(input_list)
}

#' Map catch observation error (sigmaC) parameters
#'
#' Builds the map for \code{ln_sigmaC}
#' \code{[n_regions x n_years x n_seas x n_fish_fleets]}, the log-scale standard deviation
#' of the aggregated catch observations. An error is given when a parameter is informed by
#' fewer than two catch observations, and a warning when fewer than five.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param sigmaC_spec How \code{ln_sigmaC} is estimated. Options: \code{"est_all"} (by
#'   region, year, season and fleet), \code{"fix"}, or \code{"est_shared_"} followed by the
#'   dimensions shared across, from \code{r} (region), \code{y} (year), \code{seas} (season)
#'   and \code{f} (fleet) in that order and joined by underscores (e.g.,
#'   \code{"est_shared_r_y"}).
#'
#' @return Updated \code{input_list} with \code{$map$ln_sigmaC}.
#'
#' @keywords internal
do_sigmaC_mapping <- function(input_list, sigmaC_spec) {

  # Sigma C -----------------------------------------------------------------
  dims <- c(region = input_list$data$n_regions,
            year   = length(input_list$data$years),
            season = input_list$data$n_seas,
            fleet  = input_list$data$n_fish_fleets)

  input_list$map$ln_sigmaC <- build_shared_spec_map(
    dims = dims,
    spec = sigmaC_spec,
    dim_abbrev = c(r = "region", y = "year", seas = "season", f = "fleet"),
    use = input_list$data$UseCatch,
    what = "sigmaC"
  )

  # Print Message
  collect_message("sigmaC is specified as: ", sigmaC_spec)

  return(input_list)
}

#' Map fishing mortality parameters
#'
#' Builds the maps for \code{ln_F_devs}
#' \code{[n_regions x n_years x n_seas x n_fish_fleets]} and \code{ln_F_mean}
#' \code{[n_regions x n_seas x n_fish_fleets]}. Fishing mortality is estimated where catch
#' or catch at age is used, or where the catch observation is missing (\code{NA}) rather
#' than zero. \code{ln_F_mean} is estimated when a region, season and fleet is fished in at
#' least one year.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#'
#' @return Updated \code{input_list} with \code{$map$ln_F_devs} and \code{$map$ln_F_mean}.
#'
#' @keywords internal
do_Fmort_mapping <- function(input_list) {

  dims <- c(region = input_list$data$n_regions,
            year   = length(input_list$data$years),
            season = input_list$data$n_seas,
            fleet  = input_list$data$n_fish_fleets)

  # estimate F devs if any catch is used, or if the aggregate catch is missing rather than a
  # recorded zero: fishing is assumed to continue through a missing observation
  has_catch <- input_list$data$UseCatch == 1 |
    apply(input_list$data$UseCatch_pop == 1, c(2,3,4,5), any) |
    is.na(input_list$data$ObsCatch)

  # a fleet fitting catch at age keeps its observations in a different array and is fished wherever
  # any age or sex is fit. without this the fishing mortality level is mapped off silently
  if(!is.null(input_list$data$UseCatchAA) && any(input_list$data$UseCatchAA == 1)) {
    has_catch <- has_catch | apply(input_list$data$UseCatchAA == 1, c(1,2,3,6), any)
  }
  if(!is.null(input_list$data$UseCatchAA_pop) && any(input_list$data$UseCatchAA_pop == 1)) {
    has_catch <- has_catch | apply(input_list$data$UseCatchAA_pop == 1, c(2,3,4,7), any)
  }

  # a fleet reporting one annual total still fishes every season, so spread that year's observation
  # across them. an older input list has no seasonal reporting fields
  or_seasonal <- function(x) if(is.null(x)) rep(0, dims[["fleet"]]) else x
  seas_agg <- rbind(or_seasonal(input_list$data$Catch_seas_Type),
                    or_seasonal(input_list$data$Catch_pop_seas_Type),
                    or_seasonal(input_list$data$CatchAA_seas_Type),
                    or_seasonal(input_list$data$CatchAA_pop_seas_Type))

  for(f in which(apply(seas_agg == 1, 2, any))) {
    fished_year <- apply(has_catch[,,,f, drop = FALSE], c(1,2), any) # region by year
    for(seas in seq_len(dims[["season"]])) has_catch[,,seas,f] <- fished_year
  } # end f loop

  F_dev_map <- build_pe_map(dims, share_over = character(0))
  F_dev_map[!has_catch] <- NA

  input_list$map$ln_F_devs <- factor(as.vector(F_dev_map))

  # ln_F_mean only enters through cells fished in at least one year. a region-season-fleet cell
  # closed in every year contributes nothing, so estimating it leaves a flat gradient
  F_mean_dims <- dims[c("region", "season", "fleet")]
  F_mean_active <- apply(has_catch, c(1,3,4), any)

  F_mean_map <- build_pe_map(F_mean_dims, share_over = character(0))
  F_mean_map[!F_mean_active] <- NA

  input_list$map$ln_F_mean <- factor(as.vector(F_mean_map))

  # mirror the deviation map into the data list so the process error penalty keys on the cells that
  # are estimated. a deviation mapped off by hand after setup is then neither estimated nor penalized
  input_list$data$map_ln_F_devs <- array(as.numeric(input_list$map$ln_F_devs), dim = dims)

  return(input_list)
}

#' Map population-specific catch observation error parameters
#'
#' Builds the map for \code{ln_sigmaC_pop}
#' \code{[n_pop x n_regions x n_years x n_seas x n_fish_fleets]}, the log-scale standard
#' deviation of the population-specific catch observations.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param sigmaC_pop_spec How \code{ln_sigmaC_pop} is estimated. Options: \code{"est_all"},
#'   \code{"fix"}, or \code{"est_shared_"} followed by the dimensions shared across, from
#'   \code{pop} (population), \code{r} (region), \code{y} (year), \code{seas} (season) and
#'   \code{f} (fleet) in that order and joined by underscores (e.g.,
#'   \code{"est_shared_pop_r"}).
#'
#' @return Updated \code{input_list} with \code{$map$ln_sigmaC_pop}.
#'
#' @keywords internal
do_sigmaC_pop_mapping <- function(input_list, sigmaC_pop_spec) {

  dims <- c(pop    = input_list$data$n_pop,
            region = input_list$data$n_regions,
            year   = length(input_list$data$years),
            season = input_list$data$n_seas,
            fleet  = input_list$data$n_fish_fleets)

  input_list$map$ln_sigmaC_pop <- build_shared_spec_map(
    dims = dims,
    spec = sigmaC_pop_spec,
    dim_abbrev = c(pop = "pop", r = "region", y = "year", seas = "season", f = "fleet")
  )

  collect_message("sigmaC_pop is specified as: ", sigmaC_pop_spec)
  return(input_list)
}

#' Map discard mortality process error (sigma_dmr) parameters
#'
#' Builds the map for \code{ln_sigma_dmr} \code{[n_regions x n_seas x n_fish_fleets]}, the
#' log-scale standard deviation of the discard mortality deviations (which are on the logit
#' scale).
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param sigma_dmr_spec How \code{ln_sigma_dmr} is estimated, with the same options as
#'   \code{sigmaF_spec} in \code{\link{do_sigmaF_mapping}}.
#'
#' @return Updated \code{input_list} with \code{$map$ln_sigma_dmr}.
#'
#' @keywords internal
do_sigma_dmr_mapping <- function(input_list, sigma_dmr_spec) {

  dims <- c(region = input_list$data$n_regions,
            season = input_list$data$n_seas,
            fleet  = input_list$data$n_fish_fleets)

  input_list$map$ln_sigma_dmr <- build_shared_spec_map(
    dims = dims,
    spec = sigma_dmr_spec,
    dim_abbrev = c(r = "region", seas = "season", f = "fleet")
  )

  # Print Message
  collect_message("sigma_dmr is specified as: ", sigma_dmr_spec)

  return(input_list)
}

#' Map discard observation error (sigmaD) parameters
#'
#' Builds the map for \code{ln_sigmaD}
#' \code{[n_regions x n_years x n_seas x n_fish_fleets]}, the log-scale standard deviation
#' of the aggregated discard observations.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param sigmaD_spec How \code{ln_sigmaD} is estimated, with the same options as
#'   \code{sigmaC_spec} in \code{\link{do_sigmaC_mapping}}.
#'
#' @return Updated \code{input_list} with \code{$map$ln_sigmaD}.
#'
#' @keywords internal
do_sigmaD_mapping <- function(input_list, sigmaD_spec) {

  dims <- c(region = input_list$data$n_regions,
            year   = length(input_list$data$years),
            season = input_list$data$n_seas,
            fleet  = input_list$data$n_fish_fleets)

  input_list$map$ln_sigmaD <- build_shared_spec_map(
    dims = dims,
    spec = sigmaD_spec,
    dim_abbrev = c(r = "region", y = "year", seas = "season", f = "fleet")
  )

  # Print Message
  collect_message("sigmaD is specified as: ", sigmaD_spec)

  return(input_list)
}

#' Map discard mortality deviation parameters
#'
#' Builds the map for \code{logit_dmr_devs}
#' \code{[n_regions x n_years x n_seas x n_fish_fleets]}. Deviations are estimated where a
#' fleet is fished (catch is used, or the catch observation is missing rather than zero),
#' with or without discard observations.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param dmr_dev_spec Whether discard mortality deviations are estimated. Options:
#'   \code{"est_all"} or \code{"fix"}.
#'
#' @return Updated \code{input_list} with \code{$map$logit_dmr_devs}.
#'
#' @keywords internal
do_dmr_dev_mapping <- function(input_list, dmr_dev_spec) {

  valid_specs <- c("fix", "est_all")
  if(!dmr_dev_spec %in% valid_specs)
    stop("dmr_dev_spec '", dmr_dev_spec, "' not recognized. Valid options: ",
         paste(valid_specs, collapse = ", "))

  dims <- c(region = input_list$data$n_regions,
            year   = length(input_list$data$years),
            season = input_list$data$n_seas,
            fleet  = input_list$data$n_fish_fleets)

  if(dmr_dev_spec == "fix") {
    input_list$map$logit_dmr_devs <- factor(rep(NA, length(input_list$par$logit_dmr_devs)))
    input_list$data$map_logit_dmr_devs <- array(NA, dim = dims)
    collect_message("dmr_devs is specified as: fix")
    return(input_list)
  }

  # estimate a deviation wherever dmr enters the dynamics: any catch used, or the aggregate catch
  # missing rather than a recorded zero. get_dmr_penalty() keys on the resulting map
  has_catch <- input_list$data$UseCatch == 1 |
    apply(input_list$data$UseCatch_pop == 1, c(2,3,4,5), any) |
    is.na(input_list$data$ObsCatch)

  dmr_dev_map <- build_pe_map(dims, share_over = character(0))
  dmr_dev_map[!has_catch] <- NA

  input_list$map$logit_dmr_devs <- factor(as.vector(dmr_dev_map))

  # mirror the map into the data list so a deviation mapped off by hand after
  # setup is neither estimated nor penalized
  input_list$data$map_logit_dmr_devs <- array(as.numeric(input_list$map$logit_dmr_devs), dim = dims)

  collect_message("dmr_devs is specified as: est_all")
  return(input_list)
}

#' Map population-specific discard observation error parameters
#'
#' Builds the map for \code{ln_sigmaD_pop}
#' \code{[n_pop x n_regions x n_years x n_seas x n_fish_fleets]}, the log-scale standard
#' deviation of the population-specific discard observations.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param sigmaD_pop_spec How \code{ln_sigmaD_pop} is estimated, with the same options as
#'   \code{sigmaC_pop_spec} in \code{\link{do_sigmaC_pop_mapping}}.
#'
#' @return Updated \code{input_list} with \code{$map$ln_sigmaD_pop}.
#'
#' @keywords internal
do_sigmaD_pop_mapping <- function(input_list, sigmaD_pop_spec) {

  dims <- c(pop    = input_list$data$n_pop,
            region = input_list$data$n_regions,
            year   = length(input_list$data$years),
            season = input_list$data$n_seas,
            fleet  = input_list$data$n_fish_fleets)

  input_list$map$ln_sigmaD_pop <- build_shared_spec_map(
    dims = dims,
    spec = sigmaD_pop_spec,
    dim_abbrev = c(pop = "pop", r = "region", y = "year", seas = "season", f = "fleet")
  )

  collect_message("sigmaD_pop is specified as: ", sigmaD_pop_spec)
  return(input_list)
}

#' Map mean discard mortality parameters
#'
#' Builds the map for \code{logit_dmr_mean} \code{[n_regions x n_seas x n_fish_fleets]}, the
#' mean discard mortality rate on the logit scale.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param dmr_mean_spec How \code{logit_dmr_mean} is estimated, with the same options as
#'   \code{sigmaF_spec} in \code{\link{do_sigmaF_mapping}}.
#'
#' @return Updated \code{input_list} with \code{$map$logit_dmr_mean}.
#'
#' @keywords internal
do_dmr_mean_mapping <- function(input_list, dmr_mean_spec) {

  dims <- c(region = input_list$data$n_regions,
            season = input_list$data$n_seas,
            fleet  = input_list$data$n_fish_fleets)

  input_list$map$logit_dmr_mean <- build_shared_spec_map(
    dims = dims,
    spec = dmr_mean_spec,
    dim_abbrev = c(r = "region", seas = "season", f = "fleet")
  )

  collect_message("dmr_mean is specified as: ", dmr_mean_spec)
  return(input_list)
}

#' Set up catch, discards and fishing mortality for the estimation model
#'
#' Sets up the observed catch and discards (aggregated or at age), fishing mortality and its
#' deviations, catch and discard observation error, and discard mortality. Call after
#' \code{\link{Setup_Mod_Biologicals}}.
#'
#' @param input_list Input list from \code{\link{Setup_Mod_Biologicals}}, with \code{$data},
#'   \code{$par} and \code{$map}.
#' @param ObsCatch Observed aggregated catch
#'   \code{[n_regions x n_years x n_seas x n_fish_fleets]}, in \code{catch_units}
#'   (required). Where catch is not used, \code{NA} is a missing observation and fishing
#'   mortality is still estimated, while a recorded value (typically \code{0}) is a closure
#'   and fishing mortality is set to zero.
#' @param ObsCatchAA Observed catch at age
#'   \code{[n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_fish_fleets]}
#'   (default = \code{NULL}). Fits catch at age directly, with each age a lognormal
#'   observation, instead of aggregated catch and compositions. A fleet cannot use both.
#'   Ages are the columns of the fishery ageing error matrix, and catch summed over sexes
#'   goes in sex 1.
#' @param UseCatchAA Whether each catch at age observation is fit, same dimensions as
#'   \code{ObsCatchAA} (default = \code{NULL}). Cells that are not fit are treated as
#'   closures, as in \code{UseCatch}.
#' @param ObsCatchAA_SE Standard errors of \code{ObsCatchAA}, same dimensions
#'   (default = \code{NULL}). Only used when \code{CatchAA_sigma_form} is not \code{"none"}.
#' @param sigmaCAA_key Which ages, sexes and fleets share a catch at age observation error
#'   parameter \code{[n_obs_ages x n_sexes x n_fish_fleets]} (default = \code{NULL}, one per
#'   fleet). Equal values share a parameter and \code{NA} excludes a cell. For example,
#'   across five ages \code{1 2 3 4 5} gives one per age, \code{1 1 2 2 2} gives two age
#'   groups, and \code{1 1 1 1 1} gives one for the fleet. Each parameter needs at least two
#'   observations.
#' @param sigmaCAA_spec Whether \code{ln_sigmaCAA} is estimated (default = \code{"est"}).
#'   Options: \code{"est"} or \code{"fix"}.
#' @param ObsDiscardAA Observed discards at age, same dimensions as \code{ObsCatchAA}
#'   (default = \code{NULL}).
#' @param UseDiscardAA Whether each discard at age observation is fit, same dimensions as
#'   \code{ObsDiscardAA} (default = \code{NULL}).
#' @param ObsDiscardAA_SE Standard errors of \code{ObsDiscardAA} (default = \code{NULL}).
#'   Only used when \code{DiscardAA_sigma_form} is not \code{"none"}.
#' @param ObsDiscardAA_pop Observed population-specific discards at age
#'   \code{[n_pop x n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_fish_fleets]}
#'   (default = \code{NULL}).
#' @param UseDiscardAA_pop Whether each population-specific discard at age observation is
#'   fit, same dimensions as \code{ObsDiscardAA_pop} (default = \code{NULL}).
#' @param ObsDiscardAA_pop_SE Standard errors of \code{ObsDiscardAA_pop}
#'   (default = \code{NULL}). Only used when \code{DiscardAA_pop_sigma_form} is not
#'   \code{"none"}.
#' @param ObsCatchAA_pop Observed population-specific catch at age
#'   \code{[n_pop x n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_fish_fleets]}
#'   (default = \code{NULL}).
#' @param UseCatchAA_pop Whether each population-specific catch at age observation is fit,
#'   same dimensions as \code{ObsCatchAA_pop} (default = \code{NULL}).
#' @param ObsCatchAA_pop_SE Standard errors of \code{ObsCatchAA_pop}
#'   (default = \code{NULL}). Only used when \code{CatchAA_pop_sigma_form} is not
#'   \code{"none"}.
#' @param sigmaCAA_pop_key Sharing of the population-specific catch at age observation error
#'   \code{[n_pop x n_obs_ages x n_sexes x n_fish_fleets]}, as in \code{sigmaCAA_key}
#'   (default = \code{NULL}).
#' @param sigmaCAA_pop_spec Whether \code{ln_sigmaCAA_pop} is estimated
#'   (default = \code{"est"}). Options: \code{"est"} or \code{"fix"}.
#' @param sigmaDAA_key Sharing of the discard at age observation error
#'   \code{[n_obs_ages x n_sexes x n_fish_fleets]}, as in \code{sigmaCAA_key}
#'   (default = \code{NULL}).
#' @param sigmaDAA_spec Whether \code{ln_sigmaDAA} is estimated (default = \code{"est"}).
#'   Options: \code{"est"} or \code{"fix"}.
#' @param sigmaDAA_pop_key Sharing of the population-specific discard at age observation
#'   error \code{[n_pop x n_obs_ages x n_sexes x n_fish_fleets]}, as in \code{sigmaCAA_key}
#'   (default = \code{NULL}).
#' @param sigmaDAA_pop_spec Whether \code{ln_sigmaDAA_pop} is estimated
#'   (default = \code{"est"}). Options: \code{"est"} or \code{"fix"}.
#' @param CatchAA_Type How catch at age is reported across regions and sexes
#'   (default = \code{"spltRaggS"}). Options:
#'   \itemize{
#'     \item \code{"agg"} (\code{0}): Aggregated across regions and sexes
#'     \item \code{"spltRaggS"} (\code{1}): Split by region, aggregated across sexes
#'     \item \code{"aggRspltS"} (\code{2}): Aggregated across regions, split by sex
#'     \item \code{"spltRspltS"} (\code{3}): Split by region and sex
#'   }
#'   Specified as one value for all fleets, one per fleet, or by year and fleet (e.g.,
#'   \code{"spltRaggS_Year_1-20_Fleet_1"}). Aggregated observations go in region 1 or sex 1.
#' @param CatchAA_pop_Type How population-specific catch at age is reported, same options as
#'   \code{CatchAA_Type} (default = \code{"spltRaggS"}).
#' @param DiscardAA_Type How discards at age are reported, same options as
#'   \code{CatchAA_Type} (default = \code{"spltRaggS"}).
#' @param DiscardAA_pop_Type How population-specific discards at age are reported, same
#'   options as \code{CatchAA_Type} (default = \code{"spltRaggS"}).
#' @param Catch_seas_Type Whether aggregated catch is reported by season or as an annual
#'   total, one value for all fleets or one per fleet (default = \code{NULL}, by season).
#'   Options:
#'   \itemize{
#'     \item \code{"spltSeas"} (\code{0}): Fit to the prediction in the season it is in
#'     \item \code{"aggSeas"} (\code{1}): Fit to the prediction summed over seasons
#'   }
#'   Under \code{"aggSeas"}, only one season per region and year can be used. Note that
#'   fishing mortality is still estimated by season, so the seasonal deviations should be
#'   shared or fixed.
#' @param Catch_pop_seas_Type Whether population-specific catch is reported by season or as
#'   an annual total, same options as \code{Catch_seas_Type} (default = \code{NULL}).
#' @param Discard_seas_Type Whether aggregated discards are reported by season or as an
#'   annual total, same options as \code{Catch_seas_Type} (default = \code{NULL}).
#' @param Discard_pop_seas_Type Whether population-specific discards are reported by season
#'   or as an annual total, same options as \code{Catch_seas_Type} (default = \code{NULL}).
#' @param CatchAA_seas_Type Whether catch at age is reported by season or as an annual
#'   total, same options as \code{Catch_seas_Type} (default = \code{NULL}).
#' @param CatchAA_pop_seas_Type Whether population-specific catch at age is reported by
#'   season or as an annual total, same options as \code{Catch_seas_Type}
#'   (default = \code{NULL}).
#' @param DiscardAA_seas_Type Whether discards at age are reported by season or as an annual
#'   total, same options as \code{Catch_seas_Type} (default = \code{NULL}).
#' @param DiscardAA_pop_seas_Type Whether population-specific discards at age are reported
#'   by season or as an annual total, same options as \code{Catch_seas_Type}
#'   (default = \code{NULL}).
#' @param CatchAA_LikeType Likelihood for catch at age, one value for all fleets or one per
#'   fleet (default = \code{"lognormal"}). Options: \code{"lognormal"} or \code{"normal"}.
#' @param CatchAA_pop_LikeType Likelihood for population-specific catch at age, same options
#'   as \code{CatchAA_LikeType} (default = \code{"lognormal"}).
#' @param DiscardAA_LikeType Likelihood for discards at age, same options as
#'   \code{CatchAA_LikeType} (default = \code{"lognormal"}).
#' @param DiscardAA_pop_LikeType Likelihood for population-specific discards at age, same
#'   options as \code{CatchAA_LikeType} (default = \code{"lognormal"}).
#' @param CatchAA_sigma_form Observation error for catch at age, one value for all fleets or
#'   one per fleet (default = \code{"none"}). Options:
#'   \itemize{
#'     \item \code{"none"}: Estimated parameter only
#'     \item \code{"data"}: Supplied standard errors only (the parameter is fixed)
#'     \item \code{"est_additive"}: Standard error plus the estimated parameter
#'     \item \code{"est_quadrature"}: Standard error and estimated parameter added in
#'       quadrature
#'   }
#' @param CatchAA_pop_sigma_form Observation error for population-specific catch at age,
#'   same options as \code{CatchAA_sigma_form} (default = \code{"none"}).
#' @param DiscardAA_sigma_form Observation error for discards at age, same options as
#'   \code{CatchAA_sigma_form} (default = \code{"none"}).
#' @param DiscardAA_pop_sigma_form Observation error for population-specific discards at
#'   age, same options as \code{CatchAA_sigma_form} (default = \code{"none"}).
#' @param AgeObsCorr_catch Correlation of catch at age observations across ages, one value
#'   for all fleets or one per fleet (default = \code{"iid"}). Options:
#'   \itemize{
#'     \item \code{"iid"}: Independent
#'     \item \code{"1dar1"}: AR1 across ages
#'     \item \code{"us"}: Unstructured correlation across ages
#'     \item \code{"2dar1"}: AR1 across ages and years (requires the observed ages and years
#'       of the fleet to form a complete grid)
#'   }
#' @param AgeObsCorr_catch_pop Correlation of population-specific catch at age observations,
#'   same options as \code{AgeObsCorr_catch} (default = \code{"iid"}).
#' @param AgeObsCorr_discard Correlation of discard at age observations, same options as
#'   \code{AgeObsCorr_catch} (default = \code{"iid"}).
#' @param AgeObsCorr_discard_pop Correlation of population-specific discard at age
#'   observations, same options as \code{AgeObsCorr_catch} (default = \code{"iid"}).
#' @param rho_catch_spec How the catch at age correlation parameters
#'   \code{[n_regions x n_sexes x n_fish_fleets]} are estimated (default = \code{NULL},
#'   which is \code{"est_shared_r_s"}, one per fleet). Options: \code{"est_all"},
#'   \code{"fix"}, or \code{"est_shared_"} followed by the dimensions shared across, from
#'   \code{r} (region), \code{s} (sex) and \code{f} (fleet) in that order and joined by
#'   underscores.
#' @param rho_catch_pop_spec How the population-specific catch at age correlation parameters
#'   are estimated, as in \code{rho_catch_spec} with a leading population dimension (token
#'   \code{p}) (default = \code{NULL}, which is \code{"est_shared_p_r_s"}).
#' @param rho_discard_spec How the discard at age correlation parameters are estimated, same
#'   options as \code{rho_catch_spec} (default = \code{NULL}, which is
#'   \code{"est_shared_r_s"}).
#' @param rho_discard_pop_spec How the population-specific discard at age correlation
#'   parameters are estimated, same options as \code{rho_catch_pop_spec}
#'   (default = \code{NULL}, which is \code{"est_shared_p_r_s"}).
#' @param UseCatch Whether each aggregated catch observation is fit, same dimensions as
#'   \code{ObsCatch} (required). Fishing mortality is estimated where catch is used, or
#'   where \code{ObsCatch} is \code{NA}.
#' @param catch_units Units of catch for each fleet \code{[n_fish_fleets]}
#'   (default = \code{"biom"}). Options: \code{"abd"} (\code{0}, numbers) or \code{"biom"}
#'   (\code{1}, biomass).
#' @param UseCatch_pop Whether each population-specific catch observation is fit, same
#'   dimensions as \code{ObsCatch_pop} (default = \code{0}).
#' @param ObsCatch_pop Observed population-specific catch
#'   \code{[n_pop x n_regions x n_years x n_seas x n_fish_fleets]}, in \code{catch_units}
#'   (default = \code{NULL}).
#' @param Use_F_pen Whether the penalty on the fishing mortality deviations is used
#'   (default = \code{1}). Options: \code{0} (no) or \code{1} (yes).
#' @param sigmaC_spec How \code{ln_sigmaC}, the aggregated catch observation error, is
#'   estimated (default = \code{"fix"}). See \code{\link{do_sigmaC_mapping}}. When fixed,
#'   the value is \code{log(0.01)} unless supplied through \code{...}.
#' @param sigmaC_pop_spec How \code{ln_sigmaC_pop}, the population-specific catch
#'   observation error, is estimated (default = \code{"fix"}). See
#'   \code{\link{do_sigmaC_pop_mapping}}.
#' @param sigmaF_spec How \code{ln_sigmaF}, the fishing mortality process error, is
#'   estimated (default = \code{"fix"}). See \code{\link{do_sigmaF_mapping}}. When fixed,
#'   the value is \code{log(1)} unless supplied through \code{...}.
#' @param Fdev_model Process error model for the fishing mortality deviations
#'   (default = \code{"iid"}). Options:
#'   \itemize{
#'     \item \code{"iid"} (\code{1}): Independent
#'     \item \code{"rw"} (\code{2}): Random walk, with a diffuse first year
#'     \item \code{"ar1"} (\code{3}): AR1 with correlation \code{Fdev_rho}
#'   }
#'   Under \code{"rw"} and \code{"ar1"}, years without catch can be skipped. See
#'   \code{\link{Get_Fdev_PE_loglik}}.
#' @param Fdev_pen_center Center of the fishing mortality deviation penalty
#'   (default = \code{"fixed"}). Options: \code{"fixed"} (zero) or \code{"own_mean"} (the
#'   mean of the deviations). With \code{"own_mean"}, \code{ln_F_mean} should generally be
#'   fixed (\code{ln_F_mean_spec = "fix"}).
#' @param Fdev_rho_spec How \code{Fdev_rho} is estimated (default = \code{"fix"}). Only used
#'   under \code{Fdev_model = "ar1"}. See \code{\link{do_Fdev_rho_mapping}}.
#' @param ObsDiscard Observed aggregated discards
#'   \code{[n_regions x n_years x n_seas x n_fish_fleets]}, in \code{discard_units}
#'   (default = \code{NULL}).
#' @param UseDiscard Whether each aggregated discard observation is fit, same dimensions as
#'   \code{ObsDiscard} (default = \code{0}).
#' @param discard_units Units of discards for each fleet \code{[n_fish_fleets]}
#'   (default = \code{"biom_frac"}). Options:
#'   \itemize{
#'     \item \code{"abd"} (\code{0}): Numbers
#'     \item \code{"biom"} (\code{1}): Biomass
#'     \item \code{"abd_frac"} (\code{2}): Fraction of catch in numbers
#'     \item \code{"biom_frac"} (\code{3}): Fraction of catch in biomass
#'   }
#'   Discards at age require \code{"abd"} or \code{"biom"}.
#' @param UseDiscard_pop Whether each population-specific discard observation is fit
#'   \code{[n_pop x n_regions x n_years x n_seas x n_fish_fleets]} (default = \code{0}).
#' @param ObsDiscard_pop Observed population-specific discards, same dimensions as
#'   \code{UseDiscard_pop}, in \code{discard_units} (default = \code{NULL}).
#' @param Use_dmr_pen Whether the penalty on the discard mortality deviations is used
#'   (default = \code{0}). Options: \code{0} (no) or \code{1} (yes). Should be \code{1}
#'   under \code{dmr_dev_spec = "est_all"} (a warning is given otherwise), and must be
#'   \code{0} under \code{dmr_dev_spec = "fix"}.
#' @param sigmaD_spec How \code{ln_sigmaD}, the aggregated discard observation error, is
#'   estimated (default = \code{"fix"}). See \code{\link{do_sigmaD_mapping}}. When fixed,
#'   the value is \code{log(0.01)} unless supplied through \code{...}.
#' @param sigmaD_pop_spec How \code{ln_sigmaD_pop}, the population-specific discard
#'   observation error, is estimated (default = \code{"fix"}). See
#'   \code{\link{do_sigmaD_pop_mapping}}.
#' @param sigma_dmr_spec How \code{ln_sigma_dmr}, the discard mortality process error, is
#'   estimated (default = \code{"fix"}). See \code{\link{do_sigma_dmr_mapping}}. When fixed,
#'   the value is \code{log(1)} unless supplied through \code{...}.
#' @param dmr_mean_spec How \code{logit_dmr_mean}, the mean discard mortality rate, is
#'   estimated (default = \code{"fix"}). See \code{\link{do_dmr_mean_mapping}}. When fixed,
#'   the value is \code{0} (a rate of 0.5) unless supplied through \code{...}.
#' @param dmr_dev_spec Whether \code{logit_dmr_devs}, the discard mortality deviations, are
#'   estimated (default = \code{"fix"}). Options: \code{"fix"} or \code{"est_all"}. See
#'   \code{\link{do_dmr_dev_mapping}}.
#' @param ... Optional starting values: \code{ln_sigmaC}, \code{ln_sigmaC_pop},
#'   \code{ln_sigmaF}, \code{Fdev_rho}, \code{ln_F_mean}, \code{ln_F_devs},
#'   \code{ln_sigmaD}, \code{ln_sigmaD_pop}, \code{ln_sigma_dmr}, \code{logit_dmr_mean},
#'   \code{logit_dmr_devs}, and the at-age parameters \code{ln_sigmaCAA},
#'   \code{ln_sigmaCAA_pop}, \code{ln_sigmaDAA} and \code{ln_sigmaDAA_pop}.
#' @param ln_F_mean_spec Whether \code{ln_F_mean} is estimated (default = \code{"est"}).
#'   Options: \code{"est"} or \code{"fix"}. Must be named in full, since it comes after
#'   \code{...}. When fixed, \code{ln_F_mean} is \code{0} unless supplied, so
#'   \code{F = exp(ln_F_devs)}, and it must be used with
#'   \code{Fdev_pen_center = "own_mean"}, \code{Fdev_model = "rw"} or \code{Use_F_pen = 0}.
#'
#' @return Updated \code{input_list} with catch, discard and fishing mortality data,
#'   parameters and mapping.
#'
#' @export Setup_Mod_Catch_and_F
#' @family Model Setup
Setup_Mod_Catch_and_F <- function(input_list,

                                  # Retained Catch Stuff
                                  ObsCatch,
                                  ObsCatchAA = NULL,
                                  UseCatchAA = NULL,
                                  ObsCatchAA_SE = NULL,
                                  sigmaCAA_key = NULL,
                                  sigmaCAA_spec = "est",
                                  ObsDiscardAA = NULL,
                                  UseDiscardAA = NULL,
                                  ObsDiscardAA_SE = NULL,
                                  ObsDiscardAA_pop = NULL,
                                  UseDiscardAA_pop = NULL,
                                  ObsDiscardAA_pop_SE = NULL,
                                  ObsCatchAA_pop = NULL,
                                  UseCatchAA_pop = NULL,
                                  ObsCatchAA_pop_SE = NULL,
                                  sigmaCAA_pop_key = NULL,
                                  sigmaCAA_pop_spec = "est",
                                  sigmaDAA_key = NULL,
                                  sigmaDAA_spec = "est",
                                  sigmaDAA_pop_key = NULL,
                                  sigmaDAA_pop_spec = "est",
                                  CatchAA_Type = "spltRaggS",
                                  CatchAA_pop_Type = "spltRaggS",
                                  DiscardAA_Type = "spltRaggS",
                                  DiscardAA_pop_Type = "spltRaggS",
                                  Catch_seas_Type = NULL,
                                  Catch_pop_seas_Type = NULL,
                                  Discard_seas_Type = NULL,
                                  Discard_pop_seas_Type = NULL,
                                  CatchAA_seas_Type = NULL,
                                  CatchAA_pop_seas_Type = NULL,
                                  DiscardAA_seas_Type = NULL,
                                  DiscardAA_pop_seas_Type = NULL,
                                  CatchAA_LikeType = "lognormal",
                                  CatchAA_pop_LikeType = "lognormal",
                                  DiscardAA_LikeType = "lognormal",
                                  DiscardAA_pop_LikeType = "lognormal",
                                  CatchAA_sigma_form = "none",
                                  CatchAA_pop_sigma_form = "none",
                                  DiscardAA_sigma_form = "none",
                                  DiscardAA_pop_sigma_form = "none",
                                  AgeObsCorr_catch = "iid",
                                  AgeObsCorr_catch_pop = "iid",
                                  AgeObsCorr_discard = "iid",
                                  AgeObsCorr_discard_pop = "iid",
                                  rho_catch_spec = NULL,
                                  rho_catch_pop_spec = NULL,
                                  rho_discard_spec = NULL,
                                  rho_discard_pop_spec = NULL,
                                  UseCatch,
                                  catch_units = array("biom", dim = c(input_list$data$n_fish_fleets)),
                                  UseCatch_pop = array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions,
                                                                  length(input_list$data$years), input_list$data$n_seas, input_list$data$n_fish_fleets)),
                                  ObsCatch_pop = NULL,
                                  Use_F_pen = 1,
                                  sigmaC_spec = "fix",
                                  sigmaC_pop_spec = 'fix',
                                  sigmaF_spec = "fix",
                                  Fdev_model = "iid",
                                  Fdev_pen_center = "fixed",
                                  Fdev_rho_spec = "fix",

                                  # Discarded Catch Stuff
                                  ObsDiscard = NULL,
                                  UseDiscard = array(0, dim = c(input_list$data$n_regions,
                                                                length(input_list$data$years), input_list$data$n_seas, input_list$data$n_fish_fleets)),
                                  discard_units = array("biom_frac", dim = c(input_list$data$n_fish_fleets)),
                                  UseDiscard_pop = array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions,
                                                                    length(input_list$data$years), input_list$data$n_seas, input_list$data$n_fish_fleets)),
                                  ObsDiscard_pop = NULL,
                                  Use_dmr_pen = 0,
                                  sigmaD_spec = "fix",
                                  sigmaD_pop_spec = 'fix',
                                  sigma_dmr_spec = "fix",
                                  dmr_mean_spec = 'fix',
                                  dmr_dev_spec = 'fix',
                                  ...,
                                  ln_F_mean_spec = "est") {

  messages_list <<- character(0) # string to attach to for printing messages
  starting_values <- list(...)
  if(input_list$store_config) input_list$config$Setup_Mod_Catch_and_F <- mget(names(formals()))[-1]

  # Fdev_model can be a name or an integer code
  Fdev_model <- convert_to_name(Fdev_model, c(iid = 1, rw = 2, ar1 = 3), "Fdev_model")

  # Input Validation --------------------------------------------------------

  # Catch objects
  check_data_dimensions(
    ObsCatch,
    n_regions = input_list$data$n_regions,
    n_years = length(input_list$data$years),
    n_seas = input_list$data$n_seas,
    n_fish_fleets = input_list$data$n_fish_fleets,
    what = 'ObsCatch'
  )
  check_data_dimensions(
    UseCatch,
    n_regions = input_list$data$n_regions,
    n_years = length(input_list$data$years),
    n_seas = input_list$data$n_seas,
    n_fish_fleets = input_list$data$n_fish_fleets,
    what = 'UseCatch'
  )

  if(any(UseCatch_pop == 1)) {
    check_data_dimensions(
      ObsCatch_pop,
      n_pop = input_list$data$n_pop,
      n_regions = input_list$data$n_regions,
      n_years = length(input_list$data$years),
      n_seas = input_list$data$n_seas,
      n_fish_fleets = input_list$data$n_fish_fleets,
      what = 'ObsCatch_pop'
    )
    check_data_dimensions(
      UseCatch_pop,
      n_pop = input_list$data$n_pop,
      n_regions = input_list$data$n_regions,
      n_years = length(input_list$data$years),
      n_seas = input_list$data$n_seas,
      n_fish_fleets = input_list$data$n_fish_fleets,
      what = 'UseCatch_pop'
    )
  }

  if(any(UseDiscard == 1)) {
    check_data_dimensions(
      ObsDiscard,
      n_regions = input_list$data$n_regions,
      n_years = length(input_list$data$years),
      n_seas = input_list$data$n_seas,
      n_fish_fleets = input_list$data$n_fish_fleets,
      what = 'ObsDiscard'
    )
    check_data_dimensions(
      UseDiscard,
      n_regions = input_list$data$n_regions,
      n_years = length(input_list$data$years),
      n_seas = input_list$data$n_seas,
      n_fish_fleets = input_list$data$n_fish_fleets,
      what = 'UseDiscard'
    )
  }

  if(any(UseDiscard_pop == 1)) {
    check_data_dimensions(
      ObsDiscard_pop,
      n_pop = input_list$data$n_pop,
      n_regions = input_list$data$n_regions,
      n_years = length(input_list$data$years),
      n_seas = input_list$data$n_seas,
      n_fish_fleets = input_list$data$n_fish_fleets,
      what = 'ObsDiscard_pop'
    )
    check_data_dimensions(
      UseDiscard_pop,
      n_pop = input_list$data$n_pop,
      n_regions = input_list$data$n_regions,
      n_years = length(input_list$data$years),
      n_seas = input_list$data$n_seas,
      n_fish_fleets = input_list$data$n_fish_fleets,
      what = 'UseDiscard_pop'
    )
  }

  # Fishing Mortality checking
  if(!Use_F_pen %in% c(0,1)) stop("Use_F_pen incorrectly specified. Either set at 0 (don't use F penalty) or 1 (use F penalty)")
  else collect_message("Fishing mortality penalty is: ", ifelse(Use_F_pen == 0, 'Not Used', "Used"))
  if(sigmaC_spec == "fix" && !("ln_sigmaC" %in% names(starting_values))) warning("sigmaC is specified as fix, but no starting values / fixed values are provided. Either do this post-hoc, or use the ... argument if you do not want to use default values")
  if(sigmaC_pop_spec == "fix" && !("ln_sigmaC_pop" %in% names(starting_values))) warning("sigmaC_pop is specified as fix, but no starting values / fixed values are provided. Either do this post-hoc, or use the ... argument if you do not want to use default values")
  if(sigmaF_spec == "fix" && !("ln_sigmaF" %in% names(starting_values))) warning("sigmaF_spec is specified as fix, but no starting values / fixed values are provided. Either do this post-hoc, or use the ... argument if you do not want to use default values")

  # Fdev_model checking
  if(!Fdev_model %in% c("iid", "rw", "ar1")) stop("Fdev_model incorrectly specified. Must be one of 'iid', 'rw', or 'ar1'")
  else collect_message("Fdev_model is specified as: ", Fdev_model)

  if(Fdev_model %in% c("rw", "ar1") && Use_F_pen == 0)
    warning("Fdev_model = '", Fdev_model, "' but Use_F_pen = 0; the fishing mortality deviation penalty is never evaluated, so the ", Fdev_model, " process error structure has no effect on the model. Set Use_F_pen = 1 to actually apply it.")

  if(Fdev_model %in% c("rw", "ar1") && sigmaF_spec == "fix")
    warning("Fdev_model = '", Fdev_model, "' but sigmaF_spec = 'fix'; the process error standard deviation (ln_sigmaF) driving the ", Fdev_model, " process is not being estimated. This may be intentional (e.g. fixing sigma at a known value), but if not, consider estimating ln_sigmaF via sigmaF_spec.")

  if(Fdev_model == "ar1" && Fdev_rho_spec == "fix")
    warning("Fdev_model = 'ar1' but Fdev_rho_spec = 'fix'; the AR1 correlation parameter (Fdev_rho) is not being estimated. This may be intentional (e.g. fixing rho at a known value), but if not, consider estimating Fdev_rho via Fdev_rho_spec.")

  # Discard Mortality checking
  if(!Use_dmr_pen %in% c(0,1)) stop("Use_dmr_pen incorrectly specified. Either set at 0 (don't use D penalty) or 1 (use D penalty)")
  else collect_message("Discard mortality penalty is: ", ifelse(Use_dmr_pen == 0, 'Not Used', "Used"))
  if(sigmaD_spec == "fix" && !("ln_sigmaD" %in% names(starting_values))) warning("sigmaD is specified as fix, but no starting values / fixed values are provided. Either do this post-hoc, or use the ... argument if you do not want to use default values")
  if(sigmaD_pop_spec == "fix" && !("ln_sigmaD_pop" %in% names(starting_values))) warning("sigmaD_pop is specified as fix, but no starting values / fixed values are provided. Either do this post-hoc, or use the ... argument if you do not want to use default values")
  if(sigma_dmr_spec == "fix" && !("ln_sigma_dmr" %in% names(starting_values))) warning("sigma_dmr_spec is specified as fix, but no starting values / fixed values are provided. Either do this post-hoc, or use the ... argument if you do not want to use default values")

  # Validation checks for dmr_dev_spec and Use_dmr_pen consistency
  if(dmr_dev_spec == "est_all" && Use_dmr_pen == 0)
    warning("dmr_dev_spec is 'est_all' but Use_dmr_pen is 0. Estimating dmr deviations without a penalty will likely cause convergence issues.")

  if(dmr_dev_spec == "fix" && Use_dmr_pen == 1)
    stop("dmr_dev_spec is 'fix' but Use_dmr_pen is 1. Cannot apply a penalty on deviations that are not estimated.")

  # Catch units
  catch_units[catch_units == 'abd'] <- 0
  catch_units[catch_units == 'biom'] <- 1
  catch_units <- array(as.numeric(catch_units), dim = c(input_list$data$n_fish_fleets)) # convert to numeric array

  # Discard units
  discard_units[discard_units == 'abd'] <- 0
  discard_units[discard_units == 'biom'] <- 1
  discard_units[discard_units == 'abd_frac'] <- 2
  discard_units[discard_units == 'biom_frac'] <- 3
  discard_units <- array(as.numeric(discard_units), dim = c(input_list$data$n_fish_fleets)) # convert to numeric array

  # Populate Data List ------------------------------------------------------

  # catch at age. a fleet fits either the aggregated catch with compositions or the catch at age,
  # never both: they are the same information stated twice
  input_list <- do_at_age_data_setup(input_list, ObsCatchAA, UseCatchAA, ObsCatchAA_SE,
                                     "CatchAA", "n_fish_fleets")
  input_list <- do_at_age_data_setup(input_list, ObsCatchAA_pop, UseCatchAA_pop, ObsCatchAA_pop_SE,
                                     "CatchAA", "n_fish_fleets", pop = TRUE)
  input_list <- do_at_age_data_setup(input_list, ObsDiscardAA, UseDiscardAA, ObsDiscardAA_SE,
                                     "DiscardAA", "n_fish_fleets")
  input_list <- do_at_age_data_setup(input_list, ObsDiscardAA_pop, UseDiscardAA_pop, ObsDiscardAA_pop_SE,
                                     "DiscardAA", "n_fish_fleets", pop = TRUE)

  use_catch_aa <- rep(0, input_list$data$n_fish_fleets)
  use_discard_aa <- rep(0, input_list$data$n_fish_fleets)
  for(f in 1:input_list$data$n_fish_fleets) {

    if(any(input_list$data$UseCatchAA[,,,,,f] == 1) ||
       any(input_list$data$UseCatchAA_pop[,,,,,,f] == 1)) {
      use_catch_aa[f] <- 1
      if(any(UseCatch[,,,f] == 1)) {
        stop("Fishery fleet ", f, " has both aggregated catch and catch at age in use. ",
             "A fleet fits one or the other: the two are the same information stated twice, ",
             "and the factorization of an at-age observation into a total and a composition ",
             "is exact for multinomial counts but not for the lognormal used here.")
      }
    }

    if(any(input_list$data$UseDiscardAA[,,,,,f] == 1) ||
       any(input_list$data$UseDiscardAA_pop[,,,,,,f] == 1)) {
      use_discard_aa[f] <- 1
      # a fraction is a property of the whole catch, not of one age, so the
      # at-age data source has discards in numbers or weight
      if(!discard_units[f] %in% c(0, 1)) {
        stop("Fishery fleet ", f, " fits discards at age with discard_units '",
             c("abd_frac", "biom_frac")[discard_units[f] - 1], "'. A discard fraction is a ",
             "property of the catch as a whole rather than of a single age. Use 'abd' or ",
             "'biom' for a fleet reporting discards at age.")
      }
    }
  } # end f loop

  input_list$data$use_catch_aa <- use_catch_aa
  input_list$data$use_discard_aa <- use_discard_aa

  # whether each data source is fit once a season or once a year as a season total
  n_fish <- input_list$data$n_fish_fleets
  input_list$data$Catch_seas_Type <- parse_seas_agg_spec(Catch_seas_Type, "Catch_seas_Type", n_fish)
  input_list$data$Catch_pop_seas_Type <- parse_seas_agg_spec(Catch_pop_seas_Type, "Catch_pop_seas_Type", n_fish)
  input_list$data$Discard_seas_Type <- parse_seas_agg_spec(Discard_seas_Type, "Discard_seas_Type", n_fish)
  input_list$data$Discard_pop_seas_Type <- parse_seas_agg_spec(Discard_pop_seas_Type, "Discard_pop_seas_Type", n_fish)
  input_list$data$CatchAA_seas_Type <- parse_seas_agg_spec(CatchAA_seas_Type, "CatchAA_seas_Type", n_fish)
  input_list$data$CatchAA_pop_seas_Type <- parse_seas_agg_spec(CatchAA_pop_seas_Type, "CatchAA_pop_seas_Type", n_fish)
  input_list$data$DiscardAA_seas_Type <- parse_seas_agg_spec(DiscardAA_seas_Type, "DiscardAA_seas_Type", n_fish)
  input_list$data$DiscardAA_pop_seas_Type <- parse_seas_agg_spec(DiscardAA_pop_seas_Type, "DiscardAA_pop_seas_Type", n_fish)

  # an aggregated observation is compared against the whole year, so only one season may be fit
  check_seas_agg_use(UseCatch, input_list$data$Catch_seas_Type, "UseCatch")
  check_seas_agg_use(UseCatch_pop, input_list$data$Catch_pop_seas_Type, "UseCatch_pop")
  check_seas_agg_use(UseDiscard, input_list$data$Discard_seas_Type, "UseDiscard")
  check_seas_agg_use(UseDiscard_pop, input_list$data$Discard_pop_seas_Type, "UseDiscard_pop")
  check_seas_agg_use(input_list$data$UseCatchAA, input_list$data$CatchAA_seas_Type, "UseCatchAA")
  check_seas_agg_use(input_list$data$UseCatchAA_pop, input_list$data$CatchAA_pop_seas_Type, "UseCatchAA_pop")
  check_seas_agg_use(input_list$data$UseDiscardAA, input_list$data$DiscardAA_seas_Type, "UseDiscardAA")
  check_seas_agg_use(input_list$data$UseDiscardAA_pop, input_list$data$DiscardAA_pop_seas_Type, "UseDiscardAA_pop")

  for(f in 1:n_fish) {
    if(input_list$data$Catch_seas_Type[f] == 1) collect_message("Aggregate catch for fishery fleet ", f, " is fit as a season total")
    if(input_list$data$CatchAA_seas_Type[f] == 1) collect_message("Catch at age for fishery fleet ", f, " is fit as a season total")
    if(input_list$data$Discard_seas_Type[f] == 1) collect_message("Discards for fishery fleet ", f, " is fit as a season total")
    if(input_list$data$DiscardAA_seas_Type[f] == 1) collect_message("Discards at age for fishery fleet ", f, " is fit as a season total")
  } # end f loop

  # how each data source is reported, what density it uses, and where its error comes from
  input_list <- do_at_age_type_setup(input_list, CatchAA_Type, "CatchAA", "n_fish_fleets", "UseCatchAA")
  input_list <- do_at_age_type_setup(input_list, CatchAA_pop_Type, "CatchAA", "n_fish_fleets", "UseCatchAA_pop", pop = TRUE)
  input_list <- do_at_age_type_setup(input_list, DiscardAA_Type, "DiscardAA", "n_fish_fleets", "UseDiscardAA")
  input_list <- do_at_age_type_setup(input_list, DiscardAA_pop_Type, "DiscardAA", "n_fish_fleets", "UseDiscardAA_pop", pop = TRUE)

  input_list <- do_at_age_like_setup(input_list, CatchAA_LikeType, CatchAA_sigma_form, "CatchAA", "n_fish_fleets")
  input_list <- do_at_age_like_setup(input_list, CatchAA_pop_LikeType, CatchAA_pop_sigma_form, "CatchAA", "n_fish_fleets", pop = TRUE)
  input_list <- do_at_age_like_setup(input_list, DiscardAA_LikeType, DiscardAA_sigma_form, "DiscardAA", "n_fish_fleets")
  input_list <- do_at_age_like_setup(input_list, DiscardAA_pop_LikeType, DiscardAA_pop_sigma_form, "DiscardAA", "n_fish_fleets", pop = TRUE)

  input_list <- do_age_corr_setup(input_list, AgeObsCorr_catch, "catch", "n_fish_fleets",
                                  "UseCatchAA", starting_values, rho_catch_spec)
  input_list <- do_age_corr_setup(input_list, AgeObsCorr_catch_pop, "catch", "n_fish_fleets",
                                  "UseCatchAA_pop", starting_values, rho_catch_pop_spec, pop = TRUE)
  input_list <- do_age_corr_setup(input_list, AgeObsCorr_discard, "discard", "n_fish_fleets",
                                  "UseDiscardAA", starting_values, rho_discard_spec)
  input_list <- do_age_corr_setup(input_list, AgeObsCorr_discard_pop, "discard", "n_fish_fleets",
                                  "UseDiscardAA_pop", starting_values, rho_discard_pop_spec, pop = TRUE)

  input_list <- do_key_mapping(input_list, sigmaCAA_key,
                               at_age_sigma_spec(sigmaCAA_spec, CatchAA_sigma_form, any(use_catch_aa == 1)),
                               "ln_sigmaCAA", "n_fish_fleets", "UseCatchAA", starting_values)
  input_list <- do_key_mapping(input_list, sigmaCAA_pop_key,
                               at_age_sigma_spec(sigmaCAA_pop_spec, CatchAA_pop_sigma_form, any(input_list$data$UseCatchAA_pop == 1)),
                               "ln_sigmaCAA_pop", "n_fish_fleets", "UseCatchAA_pop", starting_values, pop = TRUE)
  input_list <- do_key_mapping(input_list, sigmaDAA_key,
                               at_age_sigma_spec(sigmaDAA_spec, DiscardAA_sigma_form, any(use_discard_aa == 1)),
                               "ln_sigmaDAA", "n_fish_fleets", "UseDiscardAA", starting_values)
  input_list <- do_key_mapping(input_list, sigmaDAA_pop_key,
                               at_age_sigma_spec(sigmaDAA_pop_spec, DiscardAA_pop_sigma_form, any(input_list$data$UseDiscardAA_pop == 1)),
                               "ln_sigmaDAA_pop", "n_fish_fleets", "UseDiscardAA_pop", starting_values, pop = TRUE)

  input_list$data$ObsCatch <- ObsCatch
  input_list$data$UseCatch <- UseCatch
  input_list$data$ObsCatch_pop <- ObsCatch_pop
  input_list$data$UseCatch_pop <- UseCatch_pop
  input_list$data$Use_F_pen <- Use_F_pen
  input_list$data$catch_units <- catch_units
  input_list$data$Fdev_model <- match(Fdev_model, c("iid", "rw", "ar1")) # 1 = iid, 2 = rw, 3 = ar1
  if(!Fdev_pen_center %in% c("fixed", "own_mean")) stop("Fdev_pen_center must be fixed or own_mean")
  input_list$data$Fdev_pen_center <- convert_to_numeric(Fdev_pen_center, list(fixed = 0, own_mean = 1))
  if(!ln_F_mean_spec %in% c("est", "fix")) stop("ln_F_mean_spec must be est or fix")
  collect_message("ln_F_mean is specified as: ", ln_F_mean_spec)

  # a fixed zero mean with a penalty centered on that mean shrinks the deviations toward F = 1,
  # a prior nobody intends, so the combination is rejected rather than warned about
  if(ln_F_mean_spec == "fix" && Use_F_pen == 1 && Fdev_pen_center == "fixed" && Fdev_model %in% c("iid", "ar1"))
    stop("ln_F_mean_spec = 'fix' with a zero-centered '", Fdev_model, "' penalty shrinks the deviations toward F = 1. Pair it with Fdev_pen_center = 'own_mean', Fdev_model = 'rw', or Use_F_pen = 0.")

  # under own-mean centering the penalty no longer sets the level of log F, so ln_F_mean and the
  # deviations' mean trade along a flat ridge unless "prop" initialization F reads the mean
  if(Fdev_pen_center == "own_mean" && ln_F_mean_spec == "est" &&
     (isTRUE(input_list$data$init_F_form == 1) || isTRUE(input_list$data$init_age_strc == 4)))
    warning("Fdev_pen_center = 'own_mean' with an estimated ln_F_mean leaves the mean and the deviations' level mutually unidentified in this configuration, since nothing else reads ln_F_mean. Consider ln_F_mean_spec = 'fix'.")

  # Discarded Catch Stuff
  input_list$data$ObsDiscard <- ObsDiscard
  input_list$data$UseDiscard <- UseDiscard
  input_list$data$ObsDiscard_pop <- ObsDiscard_pop
  input_list$data$UseDiscard_pop <- UseDiscard_pop
  input_list$data$Use_dmr_pen <- Use_dmr_pen
  input_list$data$discard_units <- discard_units

  # Populate Parameter List -------------------------------------------------

  # Catch observation error
  input_list$par$ln_sigmaC <- array(log(0.01), dim = c(input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_fish_fleets))
  input_list$par$ln_sigmaC <- use_starting_value(input_list$par$ln_sigmaC, starting_values, "ln_sigmaC")

  input_list$par$ln_sigmaC_pop <- array(log(0.01), dim = c(input_list$data$n_pop, input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_fish_fleets))
  input_list$par$ln_sigmaC_pop <- use_starting_value(input_list$par$ln_sigmaC_pop, starting_values, "ln_sigmaC_pop")

  # Process error fishing deviations
  input_list$par$ln_sigmaF <- array(log(1), dim = c(input_list$data$n_regions, input_list$data$n_seas, input_list$data$n_fish_fleets))
  input_list$par$ln_sigmaF <- use_starting_value(input_list$par$ln_sigmaF, starting_values, "ln_sigmaF")

  # AR1 correlation for fishing mortality deviations (only used when Fdev_model = "ar1")
  input_list$par$Fdev_rho <- array(0, dim = c(input_list$data$n_regions, input_list$data$n_seas, input_list$data$n_fish_fleets))
  input_list$par$Fdev_rho <- use_starting_value(input_list$par$Fdev_rho, starting_values, "Fdev_rho")

  # Log mean fishing mortality. A fixed mean defaults to zero so the deviations
  # are log F outright.
  input_list$par$ln_F_mean <- array(if(ln_F_mean_spec == "fix") 0 else log(0.1), dim = c(input_list$data$n_regions, input_list$data$n_seas, input_list$data$n_fish_fleets))
  input_list$par$ln_F_mean <- use_starting_value(input_list$par$ln_F_mean, starting_values, "ln_F_mean")

  # Log fishing deviations
  input_list$par$ln_F_devs <- array(0, dim = c(input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_fish_fleets))
  input_list$par$ln_F_devs <- use_starting_value(input_list$par$ln_F_devs, starting_values, "ln_F_devs")

  # Discard observation error
  input_list$par$ln_sigmaD <- array(log(0.01), dim = c(input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_fish_fleets))
  input_list$par$ln_sigmaD <- use_starting_value(input_list$par$ln_sigmaD, starting_values, "ln_sigmaD")

  input_list$par$ln_sigmaD_pop <- array(log(0.01), dim = c(input_list$data$n_pop, input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_fish_fleets))
  input_list$par$ln_sigmaD_pop <- use_starting_value(input_list$par$ln_sigmaD_pop, starting_values, "ln_sigmaD_pop")

  # Process error discard deviations
  input_list$par$ln_sigma_dmr <- array(log(1), dim = c(input_list$data$n_regions, input_list$data$n_seas, input_list$data$n_fish_fleets))
  input_list$par$ln_sigma_dmr <- use_starting_value(input_list$par$ln_sigma_dmr, starting_values, "ln_sigma_dmr")

  # Logit mean discard mortality
  input_list$par$logit_dmr_mean <- array(0, dim = c(input_list$data$n_regions, input_list$data$n_seas, input_list$data$n_fish_fleets))
  input_list$par$logit_dmr_mean <- use_starting_value(input_list$par$logit_dmr_mean, starting_values, "logit_dmr_mean")

  # Logit discard mortality deviations
  input_list$par$logit_dmr_devs <- array(0, dim = c(input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_fish_fleets))
  input_list$par$logit_dmr_devs <- use_starting_value(input_list$par$logit_dmr_devs, starting_values, "logit_dmr_devs")

  # Mapping Options ---------------------------------------------------------

  # Retained Catch Stuff
  input_list <- do_sigmaC_mapping(input_list, sigmaC_spec)
  input_list <- do_sigmaC_pop_mapping(input_list, sigmaC_pop_spec)
  input_list <- do_sigmaF_mapping(input_list, sigmaF_spec)
  input_list <- do_Fdev_rho_mapping(input_list, Fdev_rho_spec)
  input_list <- do_Fmort_mapping(input_list)
  # Free log-F parameterization: the mean is fixed at its starting value and the
  # deviations have all of log F.
  if(ln_F_mean_spec == "fix") input_list$map$ln_F_mean <- factor(rep(NA, length(input_list$par$ln_F_mean)))

  # Discard Catch Stuff
  input_list <- do_sigmaD_mapping(input_list, sigmaD_spec)
  input_list <- do_sigmaD_pop_mapping(input_list, sigmaD_pop_spec)
  input_list <- do_sigma_dmr_mapping(input_list, sigma_dmr_spec)
  input_list <- do_dmr_mean_mapping(input_list, dmr_mean_spec)
  input_list <- do_dmr_dev_mapping(input_list, dmr_dev_spec)

  # Print Messages ----------------------------------------------------------
  if(input_list$verbose) for(msg in messages_list) message(msg)

  return(input_list)
}
