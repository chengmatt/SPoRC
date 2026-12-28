# Stage 1 of 3: model setup
#
# Parameter map builders shared by more than one Setup_* file. A mapping helper belongs here only if
# more than one Setup_* file calls it; single caller helpers stay with their caller.

# Shared Spec and Map Builders ----------------------------------------------

#' Check that a fleet setting has one entry per fleet
#'
#' Gives an error when a setting read fleet by fleet has the wrong length, rather than
#' letting it be read as \code{NA} later.
#'
#' @param spec The setting.
#' @param n_fleets Number of fleets.
#' @param what Argument name, used in the message.
#' @param allow_null Whether \code{NULL} is allowed (default = \code{FALSE}).
#'
#' @return \code{invisible(NULL)}. Called for its error.
#'
#' @keywords internal
check_fleet_spec_length <- function(spec, n_fleets, what, allow_null = FALSE) {

  if(is.null(spec)) {
    if(allow_null) return(invisible(NULL))
    stop(what, " is NULL. Give one setting per fleet, for ", n_fleets,
         if(n_fleets == 1) " fleet." else " fleets.")
  }
  if(length(spec) == n_fleets) return(invisible(NULL))
  # a single value is the common mistake, so the message gives the fix
  example <- if(length(spec) == 1) {
    shown <- if(is.character(spec)) paste0("\"", spec[1], "\"") else format(spec[1])
    paste0(", for example rep(", shown, ", ", n_fleets, ")")
  } else ""
  stop(what, " has ", length(spec), if(length(spec) == 1) " entry" else " entries",
       " for ", n_fleets, if(n_fleets == 1) " fleet." else " fleets.",
       " Give one setting per fleet", example, ".")

} # end function

#' Build a parameter map that shares over some dimensions
#'
#' Gives one parameter to each combination of the dimensions not in \code{share_over}, so
#' cells that differ only along \code{share_over} share a parameter. This is used by the
#' \code{"est_shared_<dims>"} options across the setup functions.
#'
#' @param dims Named integer vector of array dimensions, e.g.,
#'   \code{c(region = 3, season = 4, fleet = 2)}.
#' @param share_over Names of the dimensions shared across (default = \code{character(0)},
#'   one parameter per cell).
#'
#' @return Integer array with dimensions \code{dims}, numbering the parameters from 1.
#'
#' @keywords internal
build_pe_map <- function(dims, share_over = character(0)) {

  if(is.null(names(dims)) || any(names(dims) == "")) stop("build_pe_map: 'dims' must be a fully named vector.")
  if(!all(share_over %in% names(dims))) stop("build_pe_map: 'share_over' must be a subset of names(dims).")

  key_dims <- setdiff(names(dims), share_over)

  # one row for every cell of the array
  dim_levels <- vector("list", length(dims))
  names(dim_levels) <- names(dims)
  for(i in seq_along(dims)) {
    dim_levels[[i]] <- seq_len(dims[i])
  } # end i loop
  grid <- expand.grid(dim_levels, KEEP.OUT.ATTRS = FALSE)

  key <- if(length(key_dims) == 0) rep(1, nrow(grid)) else do.call(paste, c(grid[key_dims], sep = "_"))
  id <- match(key, unique(key))

  arr <- array(id, dim = dims)
  names(dim(arr)) <- names(dims)
  return(arr)

} # end function

#' Build a parameter map from an "est_all", "fix" or "est_shared_..." option
#'
#' Checks \code{spec} against every allowed option and builds the map with
#' \code{\link{build_pe_map}}. When \code{use} is supplied, also checks that each parameter
#' is informed by enough observations.
#'
#' @param dims Named integer vector of array dimensions.
#' @param spec \code{"est_all"}, \code{"fix"}, or \code{"est_shared_"} followed by
#'   abbreviations of the dimensions shared across, in the order of \code{dim_abbrev} and
#'   joined by underscores.
#' @param dim_abbrev Named character vector of dimension abbreviations and names, in order,
#'   e.g., \code{c(r = "region", y = "year", seas = "season", f = "fleet")}.
#' @param use Array with the dimensions of \code{dims}, non-zero where an observation is
#'   used (default = \code{NULL}, no check). See \code{\link{check_spec_map_identifiable}}.
#' @param what Parameter name, used in messages (default = \code{"parameter"}).
#' @param min_obs Parameters informed by fewer observations give an error
#'   (default = \code{2}).
#' @param warn_obs Parameters informed by fewer observations give a warning
#'   (default = \code{5}).
#'
#' @return Factor map of length \code{prod(dims)}.
#'
#' @keywords internal
build_shared_spec_map <- function(
  dims,
  spec,
  dim_abbrev,
  use = NULL,
  what = "parameter",
  min_obs = 2,
  warn_obs = 5
) {

  # every combination of dimensions that can be shared across
  shared_specs <- c()
  for(k in seq_along(dim_abbrev)) {
    combs <- utils::combn(names(dim_abbrev), k) # one combination per column
    for(j in seq_len(ncol(combs))) {
      shared_specs <- c(shared_specs, paste0("est_shared_", paste(combs[,j], collapse = "_")))
    } # end j loop
  } # end k loop
  valid_specs <- c("fix", "est_all", shared_specs)

  if(!spec %in% valid_specs) stop("spec '", spec, "' not recognized. Valid options: ", paste(valid_specs, collapse = ", "))

  if(spec == "fix") return(factor(rep(NA, prod(dims))))

  share_over <- if(spec == "est_all") character(0) else {
    parts <- strsplit(sub("^est_shared_", "", spec), "_")[[1]]
    unname(dim_abbrev[parts])
  }

  map <- factor(as.vector(build_pe_map(dims, share_over = share_over)))

  if(!is.null(use)) check_spec_map_identifiable(map, use, spec, dims, dim_abbrev, what, min_obs, warn_obs)

  return(map)

} # end function

#' Check that each observation error parameter is informed by data
#'
#' An observation error standard deviation informed by one observation cannot be estimated
#' (the likelihood goes to negative infinity as it shrinks to zero), even though the
#' optimizer may report convergence. This counts the observations behind each parameter.
#'
#' @param map Factor map from \code{\link{build_shared_spec_map}}.
#' @param use Array with the dimensions of the parameter, non-zero where an observation is
#'   used.
#' @param spec The option given, used in messages.
#' @param dims Named integer vector of array dimensions.
#' @param dim_abbrev Named character vector of dimension abbreviations.
#' @param what Parameter name, used in messages (default = \code{"parameter"}).
#' @param min_obs Parameters informed by fewer observations give an error
#'   (default = \code{2}).
#' @param warn_obs Parameters informed by fewer observations give a warning
#'   (default = \code{5}).
#'
#' @return \code{invisible(NULL)}. Called for its errors and warnings.
#'
#' @keywords internal
check_spec_map_identifiable <- function(
  map,
  use,
  spec,
  dims,
  dim_abbrev,
  what = "parameter",
  min_obs = 2,
  warn_obs = 5
) {

  if(length(use) != length(map)) {
    warning("Could not check identifiability of ", what, ": the 'use' array has ",
            length(use), " cells but the parameter has ", length(map),
            ". Skipping the check.")
    return(invisible(NULL))
  }

  # number of observations behind each parameter
  n_obs <- tapply(as.numeric(use) != 0, map, sum)
  n_obs <- n_obs[!is.na(n_obs)]
  if(length(n_obs) == 0) return(invisible(NULL))

  # A spec that shares over every dimension always collapses to one parameter,
  # so it is the safe fallback to point people at.
  all_shared <- paste0("est_shared_", paste(names(dim_abbrev), collapse = "_"))

  if(any(n_obs < min_obs)) {
    stop(what, " is specified as '", spec, "', which creates ", length(n_obs),
         " parameters for ", sum(as.numeric(use) != 0), " observations. ",
         sum(n_obs < min_obs), " of them are informed by fewer than ", min_obs,
         " observations, so they cannot be estimated: an observation error ",
         "standard deviation with a single observation drives the likelihood to ",
         "negative infinity rather than failing outright. Share this parameter ",
         "over more dimensions (for example '", all_shared, "'), or fix it with 'fix'.")
  }

  if(any(n_obs < warn_obs)) {
    warning(what, " is specified as '", spec, "', which leaves ",
            sum(n_obs < warn_obs), " of ", length(n_obs), " parameters informed by ",
            "fewer than ", warn_obs, " observations. These are estimable but poorly ",
            "determined, and the smallest is informed by ", min(n_obs), ". Consider ",
            "sharing over more dimensions or fixing it.")
  }

  invisible(NULL)

} # end function

# At-Age Observation Setup --------------------------------------------------

#' Number of sexes in an input list
#'
#' Returns one when the input list has no number of sexes set.
#'
#' @param input_list Input list with \code{$data}.
#'
#' @return An integer.
#'
#' @keywords internal
at_age_n_sexes <- function(input_list) {
  n_sexes <- input_list$data$n_sexes
  return(if(is.null(n_sexes)) 1 else n_sexes)
} # end function

#' Number of observed ages for at-age data
#'
#' The observed ages are the columns of the ageing error matrix, or the modeled ages when no
#' ageing error is set yet.
#'
#' @param input_list Input list with \code{$data}.
#'
#' @return An integer.
#'
#' @keywords internal
at_age_n_obs_ages <- function(input_list) {
  ae <- input_list$data$AgeingError
  if(is.null(dim(ae))) return(length(input_list$data$ages))
  return(dim(ae)[length(dim(ae))]) # observed ages are the last dim, 2D or 3D alike
} # end function

#' Check that at-age observations can be predicted
#'
#' Gives an error when an observation is used at an observed age whose column of the ageing
#' error matrix is all zero, since the prediction there is always zero.
#'
#' @param input_list Input list with \code{$data}, after
#'   \code{\link{Setup_Mod_Biologicals}}.
#' @param use The use array of the data.
#' @param fleet_field \code{"n_fish_fleets"} or \code{"n_srv_fleets"}.
#' @param what Name used in the message.
#' @param pop Whether the data are population-specific (default = \code{FALSE}).
#'
#' @return \code{invisible(NULL)}. Called for its error.
#'
#' @keywords internal
check_at_age_read <- function(input_list, use, fleet_field, what, pop = FALSE) {

  ae_name <- if(fleet_field == "n_srv_fleets") "AgeingError_srv" else "AgeingError_fish"
  ae <- input_list$data[[ae_name]]
  if(length(dim(ae)) != 4 || !any(use == 1)) return(invisible(NULL)) # no fleet ageing error yet

  read_as <- apply(ae != 0, c(1, 3, 4), any) # year, observed age, fleet
  fit_cells <- arrayInd(which(use == 1), dim(use))
  i_y <- if(pop) 3 else 2 # year, observed age and fleet positions in the use array
  i_a <- i_y + 2
  i_f <- ncol(fit_cells)
  unread <- !read_as[fit_cells[, c(i_y, i_a, i_f), drop = FALSE]]

  if(any(unread)) {
    first <- fit_cells[which(unread)[1], ]
    stop(what, " fits fleet ", first[i_f], " at observed age ", first[i_a], " in year ", first[i_y],
         ", but no model age is read as that age in ", ae_name, ", so its prediction is zero. ",
         "Leave that age out of ", what, ", or give it a nonzero column.")
  }

  return(invisible(NULL))

} # end function

#' Check the dimensions of an at-age array
#'
#' Gives an error when an at-age array (for example, one missing the sex dimension) does not
#' have the expected dimensions.
#'
#' @param x The array, or \code{NULL} to skip the check.
#' @param expected_dims Expected dimensions.
#' @param what Name used in the message.
#'
#' @return \code{invisible(NULL)}. Called for its error.
#'
#' @keywords internal
check_at_age_shape <- function(x, expected_dims, what) {

  if(is.null(x)) return(invisible(NULL))
  actual_dims <- dim(as.array(x))

  if(is.null(actual_dims) || !identical(as.integer(actual_dims), as.integer(expected_dims))) {
    stop(what, " is ", if(is.null(actual_dims)) paste0("a length ", length(x), " vector")
                       else paste(actual_dims, collapse = " by "),
         " where ", paste(expected_dims, collapse = " by "), " is expected. The at-age data sources have ",
         "a sex dim and sit on the observed ages the ageing error reads onto, so supply the full array ",
         "on those ages rather than one summed over sexes.")
  }

  return(invisible(NULL))

} # end function

#' Store at-age observations, use flags and standard errors
#'
#' Used for catch, discards and indices at age and their population-specific forms. Data
#' that are not supplied are stored as arrays of zeros.
#'
#' @param input_list Input list with \code{$data}.
#' @param obs Observations, or \code{NULL}.
#' @param use The use flags, or \code{NULL}.
#' @param se Standard errors, or \code{NULL}.
#' @param data_source Name of the data, e.g., \code{"CatchAA"}.
#' @param fleet_field \code{"n_fish_fleets"} or \code{"n_srv_fleets"}.
#' @param pop Whether the data are population-specific (default = \code{FALSE}).
#'
#' @return Updated \code{input_list} with the observations, use flags and standard errors.
#'
#' @keywords internal
do_at_age_data_setup <- function(input_list, obs, use, se, data_source, fleet_field, pop = FALSE) {

  n_sexes <- at_age_n_sexes(input_list)
  tag <- if(pop) paste0(data_source, "_pop") else data_source
  n_pop <- if(is.null(input_list$data$n_pop)) 1 else input_list$data$n_pop

  # dimensions of the observations [region, year, season, age, sex, fleet]
  dims <- c(
    input_list$data$n_regions,
    length(input_list$data$years),
    input_list$data$n_seas,
    at_age_n_obs_ages(input_list), # at-age data sit on the observed ages
    n_sexes,
    input_list$data[[fleet_field]]
  )
  if(pop) dims <- c(n_pop, dims) # population goes first

  supplied <- list(obs = !is.null(obs), use = !is.null(use), se = !is.null(se))

  if(is.null(obs)) {
    obs <- array(0, dim = dims)
    use <- array(0, dim = dims)
  } else if(is.null(use)) {
    stop("Obs", tag, " was supplied without Use", tag, ".")
  }
  if(is.null(se)) se <- array(0, dim = dims)

  # only what the caller supplied is checked, since the zeroed placeholders above are correct by
  # construction, and a model with no at-age data needs no age or sex dim to check against
  fleet_args <- list(input_list$data[[fleet_field]])
  names(fleet_args) <- fleet_field
  check_one <- function(x, what) {
    return(do.call(check_data_dimensions, c(list(
      x,
      n_regions = input_list$data$n_regions,
      n_years = length(input_list$data$years),
      n_seas = input_list$data$n_seas,
      n_ages = at_age_n_obs_ages(input_list), # at-age data sit on the observed ages
      n_sexes = n_sexes,
      n_pop = input_list$data$n_pop,
      what = what
    ), fleet_args)))
  }
  if(supplied$obs) {
    check_one(obs, paste0("Obs", tag))
    check_one(use, paste0("Use", tag))
    check_at_age_read(input_list, use, fleet_field, paste0("Use", tag), pop)
  }
  if(supplied$se) check_one(se, paste0("Obs", tag, "_SE"))

  input_list$data[[paste0("Obs", tag)]] <- obs
  input_list$data[[paste0("Use", tag)]] <- use
  input_list$data[[paste0("Obs", tag, "_SE")]] <- se

  return(input_list)

} # end function

#' Whether an at-age observation error parameter is estimated
#'
#' The parameter is fixed when no fleet fits the data, or when the observation error comes
#' from the supplied standard errors only.
#'
#' @param spec \code{"est"} or \code{"fix"}, as supplied.
#' @param form The \code{sigma_form} of the data.
#' @param any_used Whether any fleet fits the data.
#'
#' @return \code{"est"} or \code{"fix"}.
#'
#' @keywords internal
at_age_sigma_spec <- function(spec, form, any_used) {
  forms <- convert_to_numeric(form, list(none = 0, data = 1, est_additive = 2, est_quadrature = 3))
  if(all(forms == 1)) return("fix")
  if(!any_used) return("fix")
  return(spec)
} # end function

#' Set how at-age data are reported across regions and sexes
#'
#' Stores the \code{_Type} code of at-age data by year and fleet. Aggregated observations go
#' in region 1 or sex 1, and use flags elsewhere on an aggregated dimension give an error.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param type One of \code{"agg"}, \code{"spltRaggS"}, \code{"aggRspltS"} or
#'   \code{"spltRspltS"}, given once or once per fleet, or year and fleet specifications
#'   such as \code{"spltRaggS_Year_1-20_Fleet_1"} covering every year of every fleet.
#' @param data_source Name of the data, e.g., \code{"CatchAA"}.
#' @param fleet_field \code{"n_fish_fleets"} or \code{"n_srv_fleets"}.
#' @param use_field Name of the use array of the data.
#' @param pop Whether the data are population-specific (default = \code{FALSE}).
#'
#' @return Updated \code{input_list} with \code{$data$<data_source>_Type}
#'   \code{[n_years x n_fleets]}.
#'
#' @keywords internal
do_at_age_type_setup <- function(input_list, type, data_source, fleet_field, use_field, pop = FALSE) {

  # options and names of the data fields
  valid <- c("agg", "spltRaggS", "aggRspltS", "spltRspltS")
  n_fleets <- input_list$data[[fleet_field]]
  n_yrs <- length(input_list$data$years)
  tag <- if(pop) paste0(data_source, "_pop") else data_source
  arg <- paste0(tag, "_Type")

  # one code per year and fleet
  codes <- at_age_type_matrix(type, n_fleets, n_yrs, arg)
  input_list$data[[arg]] <- codes

  # a data source summed over regions or sexes is stored in the first slot, so no other slot may be
  # flagged. checked per year too, since the setting can change between years
  use_arr <- input_list$data[[use_field]]
  n_dims <- length(dim(use_arr))
  i_r <- if(pop) 2 else 1
  i_y <- i_r + 1
  i_s <- n_dims - 1
  by_region <- apply(use_arr, c(i_r, i_y, n_dims), function(x) sum(x != 0))
  by_sex <- apply(use_arr, c(i_s, i_y, n_dims), function(x) sum(x != 0))

  for(f in seq_len(n_fleets)) {
    for(y in seq_len(n_yrs)) {
      split <- at_age_split(codes[y, f])
      when <- if(nrow(unique(codes[, f, drop = FALSE])) > 1) paste(" in year", y) else ""
      if(!split$region && dim(use_arr)[i_r] > 1 && any(by_region[-1, y, f] != 0)) {
        stop(tag, " fleet ", f, " is '", valid[codes[y, f] + 1], "'", when,
             ", which sums over regions, but it flags observations in more than one ",
             "region. An observation summed over regions is one number, so it belongs ",
             "in region 1. Use a type splitting regions if the fleet reports them ",
             "separately.")
      }
      if(!split$sex && dim(use_arr)[i_s] > 1 && any(by_sex[-1, y, f] != 0)) {
        stop(tag, " fleet ", f, " is '", valid[codes[y, f] + 1], "'", when,
             ", which sums over sexes, but it flags observations in more than one sex. ",
             "An observation summed over sexes is one number, so it belongs in sex 1. ",
             "Use a type splitting sexes if the fleet reports them separately.")
      }
    } # end y loop
  } # end f loop

  return(input_list)

} # end function

#' Set the likelihood and observation error of at-age data
#'
#' Stores the likelihood and the source of the observation error for each fleet.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param like_type \code{"lognormal"} or \code{"normal"}, given once or once per fleet.
#' @param sigma_form \code{"none"} (estimated parameter only), \code{"data"} (standard
#'   errors only), \code{"est_additive"} or \code{"est_quadrature"} (both), given once or
#'   once per fleet.
#' @param data_source Name of the data, e.g., \code{"CatchAA"}.
#' @param fleet_field \code{"n_fish_fleets"} or \code{"n_srv_fleets"}.
#' @param pop Whether the data are population-specific (default = \code{FALSE}).
#'
#' @return Updated \code{input_list} with \code{$data$<data_source>_LikeType} and
#'   \code{$data$<data_source>_sigma_form}.
#'
#' @keywords internal
do_at_age_like_setup <- function(input_list, like_type, sigma_form, data_source, fleet_field, pop = FALSE) {

  n_fleets <- input_list$data[[fleet_field]]
  tag <- if(pop) paste0(data_source, "_pop") else data_source

  expand <- function(x, par_name, valid) {
    if(length(x) == 1) x <- rep(x, n_fleets)
    if(length(x) != n_fleets) {
      stop(tag, par_name, " has ", length(x), " entries for ", n_fleets, " fleets. Supply one ",
           "setting per fleet, or one setting for all of them.")
    }
    if(!all(x %in% valid)) {
      stop(tag, par_name, " is '", paste(unique(x[!x %in% valid]), collapse = "', '"),
           "'. Valid options: ", paste(valid, collapse = ", "))
    }
    return(x)
  }

  like_type <- expand(like_type, "_LikeType", c("lognormal", "normal"))
  sigma_form <- expand(sigma_form, "_sigma_form", c("none", "data", "est_additive", "est_quadrature"))

  input_list$data[[paste0(tag, "_LikeType")]] <- convert_to_numeric(like_type, list(lognormal = 0, normal = 1))
  input_list$data[[paste0(tag, "_sigma_form")]] <- convert_to_numeric(
    sigma_form, list(none = 0, data = 1, est_additive = 2, est_quadrature = 3))

  return(input_list)

} # end function

#' Set the correlation across ages for at-age data
#'
#' Sets up the correlation of at-age observations and maps its parameters.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param corr Correlation across ages, given once or once per fleet. Options: \code{"iid"},
#'   \code{"1dar1"} (AR1 by age distance), \code{"us"} (unstructured) or \code{"2dar1"} (AR1
#'   over ages and years, which requires the observed ages and years of the fleet to form a
#'   complete grid).
#' @param data_source Name of the data: \code{"catch"}, \code{"discard"}, \code{"fish_idx"}
#'   or \code{"srv_idx"}.
#' @param fleet_field \code{"n_fish_fleets"} or \code{"n_srv_fleets"}.
#' @param use_field Name of the use array of the data.
#' @param starting_values Named list of starting values (default = \code{list()}).
#' @param rho_spec How the correlation parameters are shared (default = \code{NULL}, which
#'   is \code{"est_shared_r_s"}, or \code{"est_shared_p_r_s"} when \code{pop = TRUE}).
#'   Options: \code{"est_all"}, \code{"fix"}, or \code{"est_shared_"} followed by \code{p}
#'   (population, when \code{pop = TRUE}), \code{r} (region), \code{s} (sex) and \code{f}
#'   (fleet), in that order and joined by underscores.
#' @param pop Whether the data are population-specific (default = \code{FALSE}).
#'
#' @return Updated \code{input_list} with the correlation option, parameters and mapping.
#'
#' @keywords internal
do_age_corr_setup <- function(
  input_list,
  corr,
  data_source,
  fleet_field,
  use_field,
  starting_values = list(),
  rho_spec = NULL,
  pop = FALSE
) {

  valid <- c("iid", "1dar1", "us", "2dar1")
  n_fleets <- input_list$data[[fleet_field]]
  n_obs_ages <- at_age_n_obs_ages(input_list) # the correlations run over the observed ages
  n_sexes <- at_age_n_sexes(input_list)

  tag <- if(pop) paste0(data_source, "_pop") else data_source
  rho_name <- paste0("trans_rho_", tag)
  yr_name <- paste0("trans_rho_", tag, "_year")
  us_name <- paste0("trans_rho_", tag, "_us")

  if(length(corr) == 1) corr <- rep(corr, n_fleets)
  if(length(corr) != n_fleets) {
    stop("AgeObsCorr_", tag, " has ", length(corr), " entries for ", n_fleets, " fleets. ",
         "Supply one setting per fleet, or one setting for all of them.")
  }
  if(!all(corr %in% valid)) {
    stop("AgeObsCorr_", tag, " is '", paste(unique(corr[!corr %in% valid]), collapse = "', '"),
         "'. Valid options: ", paste(valid, collapse = ", "))
  }

  codes <- convert_to_numeric(corr, list(iid = 0, `1dar1` = 1, us = 2, `2dar1` = 3))
  input_list$data[[paste0("AgeObsCorr_", tag)]] <- codes

  use_arr <- input_list$data[[use_field]]
  n_dims <- length(dim(use_arr))
  i_a <- n_dims - 2
  i_y <- n_dims - 4
  # the correlations sit over the dims the data are split by, so a region or sex a fleet never
  # observes has no parameter
  n_regions <- input_list$data$n_regions
  n_pop <- input_list$data$n_pop
  obs_dims <- if(pop) c(1, 2, n_dims - 1, n_dims) else c(1, n_dims - 1, n_dims)
  obs_by <- apply(use_arr, obs_dims, function(x) sum(x != 0)) # (pop,) region, sex, fleet

  if(pop) {
    spec_dims <- c(pop = n_pop, region = n_regions, sex = n_sexes, fleet = n_fleets)
  } else {
    spec_dims <- c(region = n_regions, sex = n_sexes, fleet = n_fleets)
  }
  if(pop) {
    spec_abbrev <- c(p = "pop", r = "region", s = "sex", f = "fleet")
  } else {
    spec_abbrev <- c(r = "region", s = "sex", f = "fleet")
  }
  if(is.null(rho_spec)) rho_spec <- if(pop) "est_shared_p_r_s" else "est_shared_r_s"

  n_pairs <- max(1, n_obs_ages * (n_obs_ages - 1) / 2)
  rho_dims <- as.integer(spec_dims)
  us_dims <- as.integer(c(n_pairs, spec_dims))

  for(par_name in c(rho_name, yr_name)) {
    if(par_name %in% names(starting_values)) {
      input_list$par[[par_name]] <- array(starting_values[[par_name]], dim = rho_dims)
    } else {
      input_list$par[[par_name]] <- array(0, dim = rho_dims)
    }
  } # end par_name loop
  if(us_name %in% names(starting_values)) {
    input_list$par[[us_name]] <- array(starting_values[[us_name]], dim = us_dims)
  } else {
    input_list$par[[us_name]] <- array(0, dim = us_dims)
  }

  # sharing uses the same spec strings as everywhere else in the package
  base_map <- array(as.integer(build_shared_spec_map(
    dims = spec_dims, spec = rho_spec, dim_abbrev = spec_abbrev)), dim = rho_dims)
  base_map[obs_by == 0] <- NA   # a slot this fleet never observes

  renumber <- function(m) {
    if(any(!is.na(m))) m[!is.na(m)] <- as.integer(factor(m[!is.na(m)]))
    return(m)
  }
  hold_unless <- function(m, keep) {
    for(f in seq_len(n_fleets)) {
      if(!codes[f] %in% keep) {
        if(pop) m[,,,f] <- NA else m[,,f] <- NA
      }
    } # end f loop
    return(renumber(m))
  }

  input_list$map[[rho_name]] <- factor(hold_unless(base_map, c(1, 3)))  # across ages
  input_list$map[[yr_name]] <- factor(hold_unless(base_map, 3))        # across years

  # an unstructured correlation shares whole matrices, so cells the spec groups
  # together get one matrix between them, each pair its own parameter within it
  us_map <- array(NA, dim = us_dims)
  grp <- hold_unless(base_map, 2)
  if(any(!is.na(grp))) {
    n_grp <- max(grp, na.rm = TRUE)
    # the pair dim runs fastest, so a group's matrix is n_pairs ids spaced one group apart
    us_map[] <- rep((seq_len(n_pairs) - 1) * n_grp, times = length(grp)) +
                rep(as.vector(grp), each = n_pairs)
  }
  input_list$map[[us_name]] <- factor(us_map)

  # check the limits, since an unstructured correlation grows with the square of the ages,
  # and a separable one needs a complete grid
  if(any(codes %in% c(2, 3))) {
    cell_dims <- setdiff(seq_len(n_dims), i_a)
    cells <- apply(use_arr == 1, cell_dims, any)
    n_cells <- apply(cells, length(dim(cells)), sum)

    for(f in which(codes == 2)) {
      if(n_obs_ages < 2) stop("AgeObsCorr_", tag, " is 'us' for fleet ", f, ", which needs at ",
                          "least two ages to describe a correlation.")
      if(n_cells[f] <= n_pairs) {
        stop("AgeObsCorr_", tag, " is 'us' for fleet ", f, ", which estimates ", n_pairs,
             " correlations from ", n_cells[f], " observed cells. An unstructured ",
             "correlation across ", n_obs_ages, " ages needs more cells than it has parameters. ",
             "Use '1dar1', which spends one.")
      }
      if(n_cells[f] < 3 * n_pairs) {
        warning("AgeObsCorr_", tag, " is 'us' for fleet ", f, ", estimating ", n_pairs,
                " correlations from ", n_cells[f], " observed cells.")
      }
    } # end f loop

    for(f in which(codes == 3)) {
      if(!at_age_block_complete(use_arr, f, n_dims, i_y, i_a)) {
        stop("AgeObsCorr_", tag, " is '2dar1' for fleet ", f, ", which correlates over ages ",
             "and years jointly and is defined on a complete grid. That fleet's observed ",
             "ages and years do not form one. Use '1dar1' or 'us', which are defined over ",
             "whatever ages a cell observes.")
      }
    } # end f loop
  }

  return(input_list)

} # end function

# Composition Block Helpers -------------------------------------------------

#' Whether at-age observations form a complete age by year grid
#'
#' Checks that every combination of the observed years and ages of a fleet is used, within
#' each population, region, season and sex.
#'
#' @param use_arr Use array of the data.
#' @param f Fleet index.
#' @param n_dims Number of dimensions of \code{use_arr}.
#' @param i_y Position of the year dimension.
#' @param i_a Position of the age dimension.
#'
#' @return \code{TRUE} when the grid is complete.
#'
#' @keywords internal
at_age_block_complete <- function(use_arr, f, n_dims, i_y, i_a) {

  arr_dim <- dim(use_arr)
  other <- setdiff(seq_len(n_dims), c(i_y, i_a, n_dims))

  # every combination of the other dimensions
  grid <- data.frame(x = 1)
  if(length(other) > 0) {
    other_levels <- vector("list", length(other))
    for(k in seq_along(other)) {
      other_levels[[k]] <- seq_len(arr_dim[other[k]])
    } # end k loop
    grid <- expand.grid(other_levels)
  } # end if there are other dimensions

  for(grid_row in seq_len(nrow(grid))) {
    idx <- vector("list", n_dims)
    for(k in seq_along(other)) {
      idx[[other[k]]] <- grid[grid_row,k]
    } # end k loop
    idx[[i_y]] <- seq_len(arr_dim[i_y])
    idx[[i_a]] <- seq_len(arr_dim[i_a])
    idx[[n_dims]] <- f
    blk <- base::matrix(do.call("[", c(list(use_arr), idx)), nrow = arr_dim[i_y])
    obs_yrs <- which(rowSums(blk == 1) > 0)
    obs_ages <- which(colSums(blk == 1) > 0)
    if(length(obs_yrs) == 0) next
    if(!all(blk[obs_yrs, obs_ages] == 1)) return(FALSE)
  } # end g loop

  return(TRUE)

} # end function

#' Whether a fleet's selectivity is informed by data
#'
#' Checks both the aggregated use array and the at-age use array, since a fleet fit to catch
#' or an index at age has no aggregated observations.
#'
#' @param data Model data list.
#' @param use_field \code{"Catch"}, \code{"Discard"}, \code{"FishIdx"} or \code{"SrvIdx"}.
#' @param r Region index.
#' @param f Fleet index.
#'
#' @return \code{TRUE} when any data for that region and fleet are fit.
#'
#' @keywords internal
sel_has_data <- function(data, use_field, r, f) {

  agg <- paste0("Use", use_field)              # aggregated data source
  agg_pop <- paste0(agg, "_pop")
  at_age <- paste0("Use", use_field, "AA")     # at-age data source
  at_age_pop <- paste0(at_age, "_pop")

  any_of <- function(par_name, pop) {
    arr <- data[[par_name]]
    if(is.null(arr)) return(FALSE)
    if(pop) sum(arr[, r, , , , , f]) > 0 else sum(arr[r, , , , , f]) > 0
  }

  if(!is.null(data[[agg]]) && sum(data[[agg]][r,,,f]) > 0) return(TRUE)
  if(!is.null(data[[agg_pop]]) && sum(data[[agg_pop]][,r,,,f]) > 0) return(TRUE)
  if(any_of(at_age, FALSE)) return(TRUE)
  if(any_of(at_age_pop, TRUE)) return(TRUE)

  return(FALSE)

} # end function

#' Map an at-age observation error from a key
#'
#' Maps the observation error of at-age data (catch, discards and survey indices, and their
#' population-specific forms) from a key, where equal values share a parameter and \code{NA}
#' excludes a cell. Each parameter must be informed by at least two observations.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param key Integer array \code{[n_obs_ages x n_sexes x n_fleets]}, with \code{n_pop}
#'   first when \code{pop = TRUE}, or \code{NULL} for the default set by
#'   \code{default_shared}.
#' @param spec \code{"est"} or \code{"fix"}.
#' @param par_name Parameter name, e.g., \code{"ln_sigmaCAA"}.
#' @param fleet_field \code{"n_fish_fleets"} or \code{"n_srv_fleets"}.
#' @param use_field Name of the use array, e.g., \code{"UseCatchAA"}. Ages a fleet never
#'   observes are excluded.
#' @param starting_values Named list of starting values (default = \code{list()}).
#' @param pop Whether the data are population-specific (default = \code{FALSE}).
#' @param default_shared When \code{key} is \code{NULL}, whether there is one parameter per
#'   fleet (\code{TRUE}) or one per age and fleet (\code{FALSE}) (default = \code{TRUE}).
#'
#' @return Updated \code{input_list} with the parameter and its mapping.
#'
#' @keywords internal

# Index and Composition Parameter Maps --------------------------------------

do_key_mapping <- function(
  input_list,
  key,
  spec,
  par_name,
  fleet_field,
  use_field,
  starting_values = list(),
  pop = FALSE,
  default_shared = TRUE
) {

  # dimensions
  n_fleets <- input_list$data[[fleet_field]]
  n_obs_ages <- at_age_n_obs_ages(input_list) # the key runs over the observed ages
  n_sexes <- at_age_n_sexes(input_list)
  n_pop <- input_list$data$n_pop
  if(pop) {
    dims <- as.integer(c(n_pop, n_obs_ages, n_sexes, n_fleets))
  } else {
    dims <- as.integer(c(n_obs_ages, n_sexes, n_fleets))
  }
  shape_msg <- paste0(if(pop) "n_pop, " else "", "n_obs_ages, n_sexes, ", fleet_field)

  if(!spec %in% c("est", "fix")) stop(par_name, " spec is '", spec, "', which is not recognized. Valid options: est, fix")

  # starting values
  if(par_name %in% names(starting_values)) {
    input_list$par[[par_name]] <- starting_values[[par_name]]
  } else {
    input_list$par[[par_name]] <- array(log(0.5), dim = dims)
  }

  if(!identical(dim(input_list$par[[par_name]]), dims)) {
    stop(par_name, " is not the correct dimension. Should be ", shape_msg)
  }

  # nothing estimated
  if(spec == "fix") {
    input_list$map[[par_name]] <- factor(array(NA, dim = dims))
    collect_message(par_name, " is specified as: fix")
    return(input_list)
  }

  # default key, one parameter per fleet or one per cell
  if(is.null(key)) {
    if(default_shared) {
      key <- array(rep(seq_len(dims[length(dims)]), each = prod(dims[-length(dims)])), dim = dims)
    } else {
      key <- array(seq_len(prod(dims)), dim = dims)
    }
  }
  if(!identical(dim(as.array(key)), dims)) {
    stop(par_name, " key is not the correct dimension. Should be ", shape_msg)
  }
  key <- array(as.integer(key), dim = dims)

  # an age and sex a fleet never observes has no parameter, whatever the key says. this is what
  # keeps the unused sexes of a sex-aggregated data source out
  use_arr <- input_list$data[[use_field]]
  n_dims <- length(dim(use_arr))
  dims <- if(pop) c(1, n_dims - 2, n_dims - 1, n_dims) else c(n_dims - 2, n_dims - 1, n_dims)
  obs_by <- apply(use_arr, dims, function(x) sum(x != 0))
  key[obs_by == 0] <- NA

  # enough observations behind each parameter, then number them in order
  keep <- !is.na(key)
  if(any(keep)) {
    n_obs <- tapply(obs_by[keep], key[keep], sum)
    if(any(n_obs < 2)) {
      stop(par_name, " couples ", length(n_obs), " parameters, and ", sum(n_obs < 2),
           " of them are informed by fewer than 2 observations, so they cannot be ",
           "estimated. Couple more ages or fleets to the same entry, or set that entry ",
           "to NA to hold it fixed.")
    }
    if(any(n_obs < 5)) {
      warning(par_name, " leaves ", sum(n_obs < 5), " of ", length(n_obs),
              " parameters informed by fewer than 5 observations. The smallest has ",
              min(n_obs), ".")
    }
    key[keep] <- as.integer(factor(key[keep]))
  }

  input_list$map[[par_name]] <- factor(key)
  collect_message(par_name, " is specified as: est, with ",
                  length(unique(stats::na.omit(as.vector(key)))), " parameters")
  return(input_list)

} # end function

#' Map the estimated index observation error
#'
#' Maps the estimated index standard deviation (one value per fleet) for
#' \code{\link{Setup_Mod_FishIdx_and_Comps}} and \code{\link{Setup_Mod_SrvIdx_and_Comps}}.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param spec How the estimated standard deviation is used. Options: \code{"fix"},
#'   \code{"est_additive"} (added to the standard errors), \code{"est_quadrature"} (added in
#'   quadrature) or \code{"est_replace"} (replaces the standard errors).
#' @param fleet_field \code{"n_fish_fleets"} or \code{"n_srv_fleets"}.
#' @param par_name Parameter name, e.g., \code{"ln_sigmaSrvIdx"}.
#' @param fleet_map Integer vector with one value per fleet, where equal values share a
#'   parameter and \code{NA} fixes a fleet (default = \code{NULL}, one per fleet).
#'
#' @return Updated \code{input_list} with the parameter mapping.
#'
#' @keywords internal
do_sigmaIdx_mapping <- function(input_list, spec, fleet_field, par_name, fleet_map = NULL) {

  valid_specs <- c("fix", "est_additive", "est_quadrature", "est_replace")
  if(!spec %in% valid_specs) {
    stop(par_name, " spec '", spec, "' not recognized. Valid options: ",
         paste(valid_specs, collapse = ", "))
  }

  n_fleets <- input_list$data[[fleet_field]]

  if(spec == "fix") {
    input_list$map[[par_name]] <- factor(rep(NA, n_fleets))
    collect_message(par_name, " is specified as: ", spec)
    return(input_list)
  }

  if(is.null(fleet_map)) fleet_map <- seq_len(n_fleets)
  if(length(fleet_map) != n_fleets) {
    stop("The fleet map supplied for ", par_name, " has length ", length(fleet_map),
         " but there are ", n_fleets, " fleets.")
  }

  input_list$map[[par_name]] <- factor(fleet_map)
  collect_message(par_name, " is specified as: ", spec, ", estimating ",
                  length(unique(stats::na.omit(fleet_map))), " of ", n_fleets, " fleets")

  return(input_list)

} # end function

#' Map composition overdispersion (theta) parameters
#'
#' Maps a composition overdispersion parameter (e.g., \code{ln_FishAge_theta}) and its
#' aggregated form (e.g., \code{ln_FishAge_theta_agg}). Parameters are turned off for the
#' multinomial likelihood and where no compositions are used.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param comp_prefix Composition type: \code{"FishAge"}, \code{"FishLen"}, \code{"SrvAge"}
#'   or \code{"SrvLen"}.
#' @param discard Whether the discard compositions are mapped (default = \code{FALSE}).
#' @param has_pop Whether the population-specific compositions are mapped
#'   (default = \code{FALSE}).
#' @param fleet_field \code{"n_fish_fleets"} or \code{"n_srv_fleets"}
#'   (default = \code{"n_fish_fleets"}).
#'
#' @return Updated \code{input_list} with the theta mapping.
#'
#' @keywords internal
do_comp_theta_mapping <- function(input_list, comp_prefix, discard = FALSE, has_pop = FALSE, fleet_field = "n_fish_fleets") {

  suffix <- paste0(if(discard) "_discard" else "", if(has_pop) "_pop" else "")
  data_stub <- paste0(comp_prefix, "Comps", suffix) # e.g. "FishAgeComps_discard_pop"
  par_stub <- paste0(comp_prefix, suffix) # e.g. "FishAge_discard_pop"

  comp_type_field <- paste0(data_stub, "_Type")
  like_type_field <- paste0(data_stub, "_LikeType")
  use_data_field <- paste0("Use", data_stub)
  theta_par_name <- paste0("ln_", par_stub, "_theta")
  theta_agg_par_name <- paste0("ln_", par_stub, "_theta_agg")
  n_fleets <- input_list$data[[fleet_field]]

  # setup counters
  counter_agg <- 1
  counter <- 1

  # initialize array to set up mapping
  map_theta <- input_list$par[[theta_par_name]]
  map_theta_agg <- input_list$par[[theta_agg_par_name]]
  map_theta[] <- NA
  map_theta_agg[] <- NA

  pop_range <- if(has_pop) 1:input_list$data$n_pop else 1

  for(p in pop_range) {
    for(f in 1:n_fleets) {

      # get unique fishery comp types (not itself pop-specific, even for the has_pop variants)
      comp_type <- unique(input_list$data[[comp_type_field]][,f])
      like_type <- input_list$data[[like_type_field]][f]

      # If aggregated
      if(any(comp_type == 0) && like_type != 0) {
        if(has_pop) map_theta_agg[p,f] <- counter_agg else map_theta_agg[f] <- counter_agg
        counter_agg <- counter_agg + 1 # aggregated
      }

      # Loop through to make sure mapping stuff off correctly
      for(r in 1:input_list$data$n_regions) {

        # a (pop,) region with no active comps for this fleet never contributes to the likelihood,
        # so its theta cell stays NA; otherwise it is a free, unidentifiable parameter
        region_has_data <- if(has_pop) {
          sum(input_list$data[[use_data_field]][p,r,,,f]) > 0
        } else {
          sum(input_list$data[[use_data_field]][r,,,f]) > 0
        }

        for(s in 1:input_list$data$n_sexes) {

          # if split by sex and region
          if(any(comp_type == 1) && like_type != 0 && region_has_data) {
            if(has_pop) map_theta[p,r,s,f] <- counter else map_theta[r,s,f] <- counter
            counter <- counter + 1 # split by sex and region
          }

          # joint by sex, split by region
          if(any(comp_type == 2) && like_type != 0 && s == 1 && region_has_data) {
            if(has_pop) map_theta[p,r,1,f] <- counter else map_theta[r,1,f] <- counter
            counter <- counter + 1 # joint by sex, split by region
          }

        } # end s loop
      } # end r loop

      # If we are using a multinomial or there aren't any comps for a given fleet
      if(has_pop) {
        use_sum <- sum(input_list$data[[use_data_field]][p,,,,f])
      } else {
        use_sum <- sum(input_list$data[[use_data_field]][,,,f])
      }
      if(like_type == 0 || use_sum == 0) {
        if(has_pop) {
          map_theta[p,,,f] <- NA
          map_theta_agg[p,f] <- NA
        } else {
          map_theta[,,f] <- NA
          map_theta_agg[f] <- NA
        }
      }

    } # end f loop
  } # end p loop

  # Input into mapping list
  input_list$map[[theta_par_name]] <- factor(map_theta)
  input_list$map[[theta_agg_par_name]] <- factor(map_theta_agg)

  return(input_list)

} # end function

#' Map composition correlation parameters
#'
#' Maps the correlation parameters of a logistic normal composition likelihood (e.g.,
#' \code{FishAge_corr_pars}) and its aggregated form. Parameters are used under the 1D
#' (\code{LikeType} 3 or 6) and 2D (\code{LikeType} 4 or 7) logistic normal, where the 2D
#' form adds a sex correlation when \code{n_sexes > 1}. Otherwise they are turned off.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param comp_prefix Composition type: \code{"FishAge"}, \code{"FishLen"}, \code{"SrvAge"}
#'   or \code{"SrvLen"}.
#' @param discard Whether the discard compositions are mapped (default = \code{FALSE}).
#' @param has_pop Whether the population-specific compositions are mapped
#'   (default = \code{FALSE}).
#' @param fleet_field \code{"n_fish_fleets"} or \code{"n_srv_fleets"}
#'   (default = \code{"n_fish_fleets"}).
#'
#' @return Updated \code{input_list} with the correlation parameter mapping.
#'
#' @keywords internal
do_comp_corr_pars_mapping <- function(input_list, comp_prefix, discard = FALSE, has_pop = FALSE, fleet_field = "n_fish_fleets") {

  suffix <- paste0(if(discard) "_discard" else "", if(has_pop) "_pop" else "")
  data_stub <- paste0(comp_prefix, "Comps", suffix) # e.g. "FishAgeComps_discard_pop"
  par_stub <- paste0(comp_prefix, suffix) # e.g. "FishAge_discard_pop"

  comp_type_field <- paste0(data_stub, "_Type")
  like_type_field <- paste0(data_stub, "_LikeType")
  use_data_field <- paste0("Use", data_stub)
  corr_par_name <- paste0(par_stub, "_corr_pars")
  corr_agg_par_name <- paste0(par_stub, "_corr_pars_agg")
  n_fleets <- input_list$data[[fleet_field]]

  # setup counters
  counter_corr <- 1
  counter_corr_agg <- 1

  # initialize array to set up mapping
  map_corr <- input_list$par[[corr_par_name]]
  map_corr_agg <- input_list$par[[corr_agg_par_name]]
  map_corr[] <- NA
  map_corr_agg[] <- NA

  pop_range <- if(has_pop) 1:input_list$data$n_pop else 1

  for(p in pop_range) {
    for(f in 1:n_fleets) {

      like_type <- input_list$data[[like_type_field]][f]
      if(has_pop) {
        use_sum <- sum(input_list$data[[use_data_field]][p,,,,f])
      } else {
        use_sum <- sum(input_list$data[[use_data_field]][,,,f])
      }

      # No overdispersion parameters estimated
      if(like_type == 0 || use_sum == 0) {
        if(has_pop) {
          map_corr[p,,,f,] <- NA
          map_corr_agg[p,f] <- NA
        } else {
          map_corr[,,f,] <- NA
          map_corr_agg[f] <- NA
        }
        next # skip if none
      }

      # get unique fishery comp types
      comp_type <- unique(input_list$data[[comp_type_field]][,f])

      # Aggregated Correlation Parameters
      if(any(comp_type == 0) && like_type != 0) {
        if(like_type %in% c(3, 6)) {
          if(has_pop) map_corr_agg[p,f] <- counter_corr_agg else map_corr_agg[f] <- counter_corr_agg
          counter_corr_agg <- counter_corr_agg + 1 # aggregated
        }
      }

      # Loop through to make sure mapping stuff off correctly
      for(r in 1:input_list$data$n_regions) {
        for(s in 1:input_list$data$n_sexes) {

          # Split by region and sex
          if(any(comp_type == 1) && like_type != 0) {
            if(like_type %in% c(3, 6)) {
              if(has_pop) map_corr[p,r,s,f,1] <- counter_corr else map_corr[r,s,f,1] <- counter_corr
              counter_corr <- counter_corr + 1
            }
          }

          # Joint by sex, split by region
          if(any(comp_type == 2) && like_type != 0 && s == 1) {

            # 1dar1 correlation
            if(like_type %in% c(3, 6)) {
              if(has_pop) map_corr[p,r,1,f,1] <- counter_corr else map_corr[r,1,f,1] <- counter_corr
              counter_corr <- counter_corr + 1
            }

            # 2dar1 correlation
            if(like_type %in% c(4, 7)) {
              for(i in 1:2) {
                if(i == 2 && input_list$data$n_sexes == 1) next # skip if we only have 1 sex
                if(has_pop) map_corr[p,r,1,f,i] <- counter_corr else map_corr[r,1,f,i] <- counter_corr
                counter_corr <- counter_corr + 1
              } # end i
            } # end if

          }
        } # end s loop
      } # end r loop

    } # end f loop
  } # end p loop

  # Input into mapping list
  input_list$map[[corr_agg_par_name]] <- factor(map_corr_agg)
  input_list$map[[corr_par_name]] <- factor(map_corr)

  return(input_list)

} # end function

# Catchability Maps ---------------------------------------------------------

#' Map fishery or survey catchability parameters
#'
#' Maps \code{ln_fish_q} or \code{ln_srv_q} by region, block and fleet. Catchability is
#' turned off where no aggregated index is used, since at-age index data do not use a
#' catchability.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param q_spec How catchability is estimated for each fleet. Options:
#'   \itemize{
#'     \item \code{"est_all"}: By region, block and fleet
#'     \item \code{"est_shared_r"}: By block and fleet, shared across regions
#'     \item \code{"fix"}: All fixed
#'   }
#' @param prefix \code{"fish"} or \code{"srv"}.
#' @param fleet_field \code{"n_fish_fleets"} or \code{"n_srv_fleets"}.
#' @param fleet_label Fleet name used in messages, e.g., \code{"fishery fleet"}.
#'
#' @return Updated \code{input_list} with \code{$map$ln_<prefix>_q}.
#'
#' @keywords internal
do_q_mapping <- function(input_list, q_spec, prefix, fleet_field, fleet_label) {

  cap_prefix <- paste0(toupper(substring(prefix, 1, 1)), substring(prefix, 2))
  q_par_name <- paste0("ln_", prefix, "_q")
  q_blocks_field <- paste0(prefix, "_q_blocks")
  use_data_field <- paste0("Use", cap_prefix, "Idx")
  use_pop_data_field <- paste0(use_data_field, "_pop")
  n_fleets <- input_list$data[[fleet_field]]
  check_fleet_spec_length(q_spec, n_fleets, paste0(prefix, "_q_spec"), allow_null = TRUE)

  # Initialize counter and mapping array for catchability
  q_counter <- 1
  map_q <- input_list$par[[q_par_name]]
  map_q[] <- NA

  for(f in 1:n_fleets) {

    # Validate options
    if(!is.null(q_spec)) {
      if(!q_spec[f] %in% c("est_all", "est_shared_r", "fix")) {
        stop(prefix, "_q_spec not correctly specified. Should be one of these: est_all, est_shared_r, fix")
      }
    }

    for(r in 1:input_list$data$n_regions) {

      if(sum(input_list$data[[use_data_field]][r,,,f]) == 0 && sum(input_list$data[[use_pop_data_field]][,r,,,f]) == 0) {
        map_q[r,,f] <- NA # fix parameters if we are not using indices for these fleets and regions
      } else {

        # Extract number of catchability blocks
        q_blocks_tmp <- unique(as.vector(input_list$data[[q_blocks_field]][r,,f]))

        for(b in seq_along(q_blocks_tmp)) {

          # Estimate for all regions
          if(q_spec[f] == 'est_all') {
            map_q[r,b,f] <- q_counter
            q_counter <- q_counter + 1
          } # end if

          # Estimate but share q across regions
          if(q_spec[f] == 'est_shared_r' && r == 1) {
            for(rr in 1:input_list$data$n_regions) {
              if(q_blocks_tmp[b] %in% input_list$data[[q_blocks_field]][rr,,f]) {
                map_q[rr, b, f] <- q_counter
              } # end if
            } # end rr loop
            q_counter <- q_counter + 1
          } # end if

        } # end b loop
      } # end else loop
    } # end r loop

    # fix all parameters
    if(q_spec[f] == 'fix') map_q[,,f] <- NA
    collect_message(prefix, "_q_spec is specified as: ", q_spec[f], " for ", fleet_label, " ", f)
  } # end f loop

  # input into mapping list
  input_list$map[[q_par_name]] <- factor(map_q)

  return(input_list)

} # end function

# Selectivity Maps ----------------------------------------------------------

#' Map selectivity parameters (fishery, retention or survey)
#'
#' Maps \code{fish_fixed_sel_pars}, \code{ret_fixed_sel_pars} or \code{srv_fixed_sel_pars}
#' by region, bin, block, sex and fleet, for the parametric and non-parametric forms.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param sel_pars_spec How the selectivity parameters are estimated for each fleet.
#'   Options:
#'   \itemize{
#'     \item \code{"est_all"}: By region, block, sex and fleet
#'     \item \code{"est_shared_r"}: Shared across regions
#'     \item \code{"est_shared_s"}: Shared across sexes
#'     \item \code{"est_shared_r_s"}: Shared across regions and sexes
#'     \item \code{"est_shared_f_<x>"}: Same parameters as fleet \code{x}
#'     \item \code{"fix"}: All fixed
#'     \item \code{"fix_<prefix>_sel_input"}: Selectivity fixed at the input array (required
#'       when \code{use_fixed_<prefix>_sel = 1})
#'   }
#' @param bins Number of selectivity bins.
#' @param sel_nonpar_est_bins Bins that share a parameter in non-parametric selectivity, as
#'   a list by fleet and block (\code{[[fleet]][[block]]}).
#' @param prefix \code{"fish"}, \code{"ret"} or \code{"srv"}.
#' @param fleet_field \code{"n_fish_fleets"} (fishery and retention) or
#'   \code{"n_srv_fleets"}.
#' @param use_field Name of the use data read by \code{\link{sel_has_data}}: \code{"Catch"}
#'   (fishery and retention) or \code{"SrvIdx"}.
#' @param fleet_label Fleet name used in messages, e.g., \code{"fishery fleet"}.
#'
#' @return Updated \code{input_list} with \code{$map$<prefix>_fixed_sel_pars}.
#'
#' @keywords internal
#' @importFrom stringr str_detect str_extract_all
do_fixed_sel_pars_mapping <- function(input_list, sel_pars_spec, bins, sel_nonpar_est_bins,
                                       prefix, fleet_field, use_field, fleet_label) {

  par_name <- paste0(prefix, "_fixed_sel_pars")
  use_fixed_sel_field <- paste0("use_fixed_", prefix, "_sel")
  sel_blocks_field <- paste0(prefix, "_sel_blocks")
  sel_model_field <- paste0(prefix, "_sel_model")
  bicubic_binnodes_field <- paste0(prefix, "_sel_bicubic_binnodes")
  bicubic_yrnodes_field <- paste0(prefix, "_sel_bicubic_yrnodes")
  fix_input_valid <- paste0("fix_", prefix, "_sel_input")
  fix_input_check <- paste0("fixed_", prefix, "_sel_input")
  n_fleets <- input_list$data[[fleet_field]]
  check_fleet_spec_length(sel_pars_spec, n_fleets, paste0(prefix, "_fixed_sel_pars_spec"), allow_null = TRUE)

  # Initialize counter and mapping array for fixed effects selectivity
  sel_pars_counter <- 1
  map_sel_pars <- input_list$par[[par_name]]
  map_sel_pars[] <- NA

  for(f in 1:n_fleets) {

    # Validate Options
    if(!sel_pars_spec[f] %in% c("est_all", "est_shared_r", "est_shared_r_s", "fix", "est_shared_s", fix_input_valid) &&
       !stringr::str_detect(sel_pars_spec[f], "est_shared_f_\\d+")) {
      stop(prefix, "_fixed_sel_pars_spec not correctly specified. Should be one of these: est_all, est_shared_r, est_shared_r_s, est_shared_s, fix, or est_shared_f_# (where # is fleet number)")
    }
    # checking fixed selex options
    if(input_list$data[[use_fixed_sel_field]][f] == 1 && stringr::str_detect(sel_pars_spec[f], 'est')) {
      stop(use_fixed_sel_field, " has 1s for a given fleet, but ", prefix, "_fixed_sel_pars_spec is specified at an est variant.")
    }
    if(input_list$data[[use_fixed_sel_field]][f] == 0 && sel_pars_spec[f] == fix_input_valid) {
      stop(use_fixed_sel_field, " has 0s for a given fleet, but ", prefix, "_fixed_sel_pars_spec is specified at ", fix_input_valid)
    }

    # Skip fleet sharing specs in first pass
    if(stringr::str_detect(sel_pars_spec[f], "est_shared_f")) next

    # sharing starts from the fleet's first region with data, since a fleet may never be seen in region one
    data_r <- c() # regions this fleet has data in
    for(r in 1:input_list$data$n_regions) {
      if(sel_has_data(input_list$data, use_field, r, f)) data_r <- c(data_r, r)
    } # end r loop
    anchor_r <- if(length(data_r) > 0) data_r[1] else 1

    for(r in 1:input_list$data$n_regions) {

      # Only add a counter if catches/index data are avaliable in some years for a given region and fleet combination
      if(sel_has_data(input_list$data, use_field, r, f)) {

        # Extract number of selectivity blocks
        sel_blocks_tmp <- unique(as.vector(input_list$data[[sel_blocks_field]][r,,f]))

        for(s in 1:input_list$data$n_sexes) {
          for(b in seq_along(sel_blocks_tmp)) {

            block_years <- which(input_list$data[[sel_blocks_field]][r,,f] == sel_blocks_tmp[b]) # figure out block years
            sel_model_this_block <- unique(input_list$data[[sel_model_field]][r, block_years, f]) # get selectivity form for a given block
            if(length(sel_model_this_block) > 1) stop("Block ", sel_blocks_tmp[b], " for fleet ", f, " region ", r, " has multiple selectivity models assigned to it")

            # determine maximum selectivity parameters
            if(sel_model_this_block == 2) max_sel_pars <- 1 # exponential
            if(sel_model_this_block %in% c(0,1,3,11)) max_sel_pars <- 2 # logistic (ascending or descending) or gamma
            if(sel_model_this_block == 12) max_sel_pars <- 4 # double logistic
            if(sel_model_this_block == 4) max_sel_pars <- 6 # double normal
            if(sel_model_this_block %in% c(6,7)) max_sel_pars <- 3 # logistic w/ asymptotic selectivity
            if(sel_model_this_block == 8) { # bicubic spline, flattened bin-node x year-node grid (group_bins below reduces to a plain 1:max_sel_pars mapping, same as other parametric forms)
              n_bin_nodes_this <- unique(input_list$data[[bicubic_binnodes_field]][r, block_years, f])
              n_yr_nodes_this <- unique(input_list$data[[bicubic_yrnodes_field]][r, block_years, f])
              max_sel_pars <- n_bin_nodes_this * n_yr_nodes_this
            }

            # non-parametric selectivity
            if(sel_model_this_block %in% c(5,9,10)) {

              if(is.null(sel_nonpar_est_bins)) stop("Non-parametric selectivtiy specified, but ", prefix, "_sel_nonpar_est_bins is NULL. Please specify bins!")
              bin_groups <- sel_nonpar_est_bins[[f]][[b]]
              max_sel_pars <- length(bin_groups)  # number of groups = number of estimated pars

              # validate
              all_bins <- unlist(bin_groups)
              if(any(all_bins < 1) || any(all_bins > bins)) {
                stop(prefix, "_sel_nonpar_est_bins[[", f, "]][[", b, "]] contains indices outside 1:", bins)
              }
              if(anyDuplicated(all_bins) > 0) {
                stop(prefix, "_sel_nonpar_est_bins[[", f, "]][[", b, "]] has duplicate bin indices")
              }
            }

            for(i in 1:max_sel_pars) {

              # get non-parametric selectivity bins
              group_bins <- if(sel_model_this_block %in% c(5,9,10)) bin_groups[[i]] else i

              # Estimate all selectivity fixed effects parameters within the constraints of the defined blocks
              if(sel_pars_spec[f] == "est_all") {
                for(tmp_bin in group_bins) {
                  map_sel_pars[r,tmp_bin,b,s,f] <- sel_pars_counter
                } # end tmp_bin loop
                sel_pars_counter <- sel_pars_counter + 1
              } # end if

              # Estimating parameters shared across regions (but unique for each sex, fleet, parameter)
              if(sel_pars_spec[f] == 'est_shared_r' && r == anchor_r) {
                for(rr in 1:input_list$data$n_regions) {
                  if(sel_blocks_tmp[b] %in% input_list$data[[sel_blocks_field]][rr,,f]) {
                    for(tmp_bin in group_bins) {
                      map_sel_pars[rr, tmp_bin, b, s, f] <- sel_pars_counter
                    } # end tmp_bin loop
                  } # end if
                } # end rr loop
                sel_pars_counter <- sel_pars_counter + 1
              } # end if

              # Estimating parameters shared across sexes (but unique for each region, fleet, parameter)
              if(sel_pars_spec[f] == 'est_shared_s' && s == 1) {
                for(ss in 1:input_list$data$n_sexes) {
                  for(tmp_bin in group_bins) {
                    map_sel_pars[r, tmp_bin, b, ss, f] <- sel_pars_counter
                  } # end tmp_bin loop
                } # end ss loop
                sel_pars_counter <- sel_pars_counter + 1
              } # end if

              # Estimating parameters shared across regions and sexes (but unique for each fleet, parameter)
              if(sel_pars_spec[f] == 'est_shared_r_s' && r == anchor_r && s == 1) {
                for(rr in 1:input_list$data$n_regions) {
                  for(ss in 1:input_list$data$n_sexes) {
                    if(sel_blocks_tmp[b] %in% input_list$data[[sel_blocks_field]][rr,,f]) {
                      for(tmp_bin in group_bins) {
                        map_sel_pars[rr, tmp_bin, b, ss, f] <- sel_pars_counter
                      } # end tmp_bin loop
                    } # end if
                  } # end ss loop
                } #end rr loop
                sel_pars_counter <- sel_pars_counter + 1
              } # end if

            } # end i loop
          } # end b loop
        } # end s loop
      } # end if statement
    } # end r loop

    # fix all parameters
    if(sel_pars_spec[f] %in% c("fix", fix_input_check)) map_sel_pars[,,,,f] <- NA
    collect_message(prefix, "_fixed_sel_pars_spec is specified as: ", sel_pars_spec[f], " for ", fleet_label, " ", f)

  } # end f loop

  # Handle fleet sharing after all base mappings are established
  for(f in 1:n_fleets) {
    if(stringr::str_detect(sel_pars_spec[f], "est_shared_f")) {
      # extract fleet sharing index
      flt_shared <- as.numeric(unlist(stringr::str_extract_all(sel_pars_spec[f], "\\d+")))

      # Validate options here
      if(flt_shared > n_fleets || flt_shared < 1) stop("Fleet sharing specification 'est_shared_f", flt_shared, "' for fleet ", f, " references invalid fleet number.")
      if(stringr::str_detect(sel_pars_spec[flt_shared], "est_shared_f")) stop("Fleet ", f, " cannot share with fleet ", flt_shared, " because fleet ", flt_shared, " is self-sharing parameters, which does not make sense.")

      # copy the reference fleet's mapping
      map_sel_pars[,,,,f] <- map_sel_pars[,,,,flt_shared]
      d_sel <- dim(map_sel_pars)
      for(r in 1:input_list$data$n_regions) {
        if(!sel_has_data(input_list$data, use_field, r, f)) next
        for(tmp_bin in 1:d_sel[2]) {
          for(b in 1:d_sel[3]) {
            for(s in 1:d_sel[4]) {
              if(!is.na(map_sel_pars[r, tmp_bin, b, s, f])) next
              ref_r <- which(!is.na(map_sel_pars[, tmp_bin, b, s, flt_shared]))
              if(length(ref_r) > 0) map_sel_pars[r, tmp_bin, b, s, f] <- map_sel_pars[ref_r[1], tmp_bin, b, s, flt_shared]
            } # end s loop
          } # end b loop
        } # end tmp_bin loop
      } # end r loop
      collect_message(prefix, "_fixed_sel_pars_spec is specified as: ", sel_pars_spec[f], " for ", fleet_label, " ", f, " (sharing with fleet ", flt_shared, ")")
    } # end if statement
  } # end f loop

  # input into mapping list
  input_list$map[[par_name]] <- factor(map_sel_pars)
  return(input_list)

} # end function

#' Map selectivity process error parameters (fishery, retention or survey)
#'
#' Maps \code{fishsel_pe_pars}, \code{retsel_pe_pars} or \code{srvsel_pe_pars} under
#' continuous time-varying selectivity, with up to two log standard deviations under \code{"iid"}
#' and \code{"rw"}, three parameters under \code{"2dar1"}, and four under \code{"3dmarg"}
#' and \code{"3dcond"}. Deviations shared across regions, sexes or fleets share these
#' parameters the same way.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param pe_pars_spec How the process error parameters are estimated for each fleet.
#'   Options: \code{"est_all"}, \code{"est_shared_r"}, \code{"est_shared_s"},
#'   \code{"est_shared_r_s"}, the same four with \code{_b} (one standard deviation across
#'   bins, e.g., \code{"est_shared_r_b_s"}), \code{"est_shared_f_<x>"}, \code{"fix"} or
#'   \code{"none"}.
#' @param corr_opt_semipar Which correlations are turned off for each fleet. Options:
#'   \code{NA}, \code{"corr_zero_y"}, \code{"corr_zero_b"}, \code{"corr_zero_y_b"},
#'   \code{"corr_zero_c"}, \code{"corr_zero_y_c"}, \code{"corr_zero_b_c"} or
#'   \code{"corr_zero_y_b_c"}, where \code{y} is year, \code{b} is bin and \code{c} is
#'   cohort (cohort options only for \code{"3dmarg"} and \code{"3dcond"}).
#' @param bins Number of selectivity bins.
#' @param sel_devs_spec Selectivity deviation option for each fleet, as in
#'   \code{\link{do_sel_devs_mapping}}.
#' @param sel_devs_shared_bins List of bins that share one deviation series.
#' @param sel_devs_pars List with one element per fleet of the parameters with deviations
#'   (default = \code{NULL}, all parameters).
#' @param prefix \code{"fish"}, \code{"ret"} or \code{"srv"}.
#' @param fleet_field \code{"n_fish_fleets"} (fishery and retention) or
#'   \code{"n_srv_fleets"}.
#' @param use_field Name of the use data read by \code{\link{sel_has_data}}: \code{"Catch"}
#'   (fishery and retention) or \code{"SrvIdx"}.
#' @param fleet_label Fleet name used in messages, e.g., \code{"fishery fleet"}.
#'
#' @return Updated \code{input_list} with \code{$map$<prefix>sel_pe_pars}.
#'
#' @keywords internal
#' @importFrom stringr str_detect str_extract_all
do_sel_pe_pars_mapping <- function(input_list, pe_pars_spec, corr_opt_semipar, bins,
                                    sel_devs_spec, sel_devs_shared_bins, sel_devs_pars = NULL,
                                    prefix, fleet_field, use_field, fleet_label) {

  par_name <- paste0(prefix, "sel_pe_pars")
  cont_tv_field <- paste0("cont_tv_", prefix, "_sel")
  sel_model_field <- paste0(prefix, "_sel_model")
  selex_type_field <- paste0(prefix, "_selex_type")
  n_fleets <- input_list$data[[fleet_field]]
  check_fleet_spec_length(pe_pars_spec, n_fleets, paste0(prefix, "sel_pe_pars_spec"), allow_null = TRUE)

  # deviation specs that leave one deviation series per bin group, and the lowest bin of each group
  shared_bin_specs <- c("est_shared_b", "est_shared_r_b", "est_shared_b_s", "est_shared_r_b_s")

  # the same four names on the sigmas themselves, where they mean one standard deviation across
  # every bin rather than one deviation series per group
  shared_bin_pe_specs <- shared_bin_specs
  min_shared_bins <- c()
  for(b in seq_along(sel_devs_shared_bins)) {
    min_shared_bins <- c(min_shared_bins, min(sel_devs_shared_bins[[b]]))
  } # end b loop

  # the specs that leave one deviation series across sexes, which the likelihood reads at the first sex
  shared_sex_specs <- c("est_shared_s", "est_shared_r_s", "est_shared_b_s", "est_shared_r_b_s")

  # a fleet using another fleet's deviations takes that fleet's bins too, so its sigmas follow the
  # other fleet's spec, and the parameters that fleet names
  devs_spec_resolved <- sel_devs_spec
  devs_pars_resolved <- sel_devs_pars
  if(!is.null(sel_devs_spec)) {
    for(f in 1:n_fleets) {
      if(!stringr::str_detect(sel_devs_spec[f], "est_shared_f")) next
      flt_shared <- as.numeric(unlist(stringr::str_extract_all(sel_devs_spec[f], "\\d+")))
      if(flt_shared >= 1 && flt_shared <= n_fleets) {
        devs_spec_resolved[f] <- sel_devs_spec[flt_shared]
        if(!is.null(sel_devs_pars)) devs_pars_resolved[f] <- sel_devs_pars[flt_shared] # single bracket keeps a NULL element
      }
    } # end f loop
  } # end if a deviation spec was given

  # Initialize counter and mapping array for process errors
  pe_pars_counter <- 1 # initalize counter
  map_pe_pars <- input_list$par[[par_name]] # initalize array
  map_pe_pars[] <- NA

  for(f in 1:n_fleets) {

    # Validate options
    if(!is.null(pe_pars_spec)) {
      if(!pe_pars_spec[f] %in% c("fix", "none", "est_all", "est_shared_r", "est_shared_s", "est_shared_r_s",
                                 "est_shared_b", "est_shared_r_b", "est_shared_b_s", "est_shared_r_b_s") &&
         !stringr::str_detect(pe_pars_spec[f], "est_shared_f_\\d+")) {
        stop(prefix, "sel_pe_pars_spec not correctly specified. Should be one of these: est_all, est_shared_r, est_shared_r_s, est_shared_s, est_shared_b, est_shared_r_b, est_shared_b_s, est_shared_r_b_s, fix, or est_shared_f_# (where # is fleet number)")
      }
    }

    # Skip fleet sharing specs in first pass
    if(!is.null(pe_pars_spec)) if(stringr::str_detect(pe_pars_spec[f], "est_shared_f")) next

    if(!is.null(pe_pars_spec) && pe_pars_spec[f] %in% shared_bin_pe_specs &&
       any(input_list$data[[cont_tv_field]][,f] %in% c(3,4,5))) {
      stop(prefix, "sel_pe_pars_spec is '", pe_pars_spec[f], "' for ", fleet_label, " ", f,
           ", but that fleet's process error parameters are correlations and one standard deviation ",
           "rather than one standard deviation per bin. Sharing across bins is only supported when the ",
           "deviations are iid or a random walk.")
    }

    # sharing anchors on the fleet's first region with data, as for the fixed effects
    data_r <- c() # regions this fleet has data in
    for(r in 1:input_list$data$n_regions) {
      if(sel_has_data(input_list$data, use_field, r, f)) data_r <- c(data_r, r)
    } # end r loop
    anchor_r <- if(length(data_r) > 0) data_r[1] else 1

    for(r in 1:input_list$data$n_regions) {

      # if no time-variation, then fix all parameters for this fleet
      if(input_list$data[[cont_tv_field]][r,f] == 0 || !sel_has_data(input_list$data, use_field, r, f)) {
        map_pe_pars[r,,,f] <- NA
      } else { # if we have time-variation

        # Figure out max number of selectivity parameters for a given region and fleet
        if(unique(input_list$data[[sel_model_field]][r,,f]) %in% 2) max_sel_pars <- 1 # exponential
        if(unique(input_list$data[[sel_model_field]][r,,f]) %in% c(0,1,3,11)) max_sel_pars <- 2 # logistic (ascending or descending) or gamma
        if(unique(input_list$data[[sel_model_field]][r,,f]) == 12) max_sel_pars <- 4 # double logistic
        if(unique(input_list$data[[sel_model_field]][r,,f]) == 4) max_sel_pars <- 6 # double normal
        if(unique(input_list$data[[sel_model_field]][r,,f]) %in% c(5,9,10)) max_sel_pars <- bins # non-parametric selectivity
        if(unique(input_list$data[[sel_model_field]][r,,f]) %in% c(6,7)) max_sel_pars <- 3 # logistic selectivity w/ asmyptote
        if(any(input_list$data[[sel_model_field]][r,,f] == 8)) {
          stop("Selectivity for ", fleet_label, " ", f, " is a spline, which does not take deviations. Use 'none_Fleet_", f, "' in ", cont_tv_field, ", and more year nodes if its selectivity should change over years.")
        }

        # for a non-parametric fleet the sigmas sit on bins, so sharing bins leaves one deviation series
        # and one sigma per group, and the rest are never used
        nonpar_fleet <- all(input_list$data[[sel_model_field]][r,,f] %in% c(5,9,10))
        shares_bins <- !is.null(sel_devs_spec) && devs_spec_resolved[f] %in% shared_bin_specs && nonpar_fleet
        pe_slots <- if(shares_bins) min_shared_bins else 1:max_sel_pars # sigma slots this fleet reads

        # deviations on named curve parameters only, so only those parameters keep a sigma
        names_pars <- !is.null(devs_pars_resolved) && !is.null(devs_pars_resolved[[f]])
        if(names_pars && !shares_bins) {
          pe_slots <- devs_pars_resolved[[f]]
          if(!all(pe_slots %in% 1:max_sel_pars) || anyDuplicated(pe_slots) > 0) {
            stop(prefix, "_sel_devs_pars for ", fleet_label, " ", f, " must name distinct parameters between 1 and ", max_sel_pars, ", the number that fleet's selectivity form has.")
          }
        }

        # sharing deviations across sexes leaves one series, read at the first sex, so the other sexes'
        # parameters would never be used
        shares_sexes <- !is.null(sel_devs_spec) && devs_spec_resolved[f] %in% shared_sex_specs
        pe_sexes <- if(shares_sexes) 1 else 1:input_list$data$n_sexes # sexes this fleet reads

        for(s in pe_sexes) {

          # If iid time-variation or random walk for this fleet
          if(input_list$data[[cont_tv_field]][r,f] %in% c(1,2)) {

            # one sigma across every bin the fleet reads. only meaningful for a non-parametric form, where the
            # slots are bins and not curve parameters on unrelated scales
            if(pe_pars_spec[f] %in% shared_bin_pe_specs) {

              if(!nonpar_fleet) {
                stop(prefix, "sel_pe_pars_spec is '", pe_pars_spec[f], "' for ", fleet_label, " ", f,
                     ", but that fleet's selectivity is parametric, so its process error slots are curve ",
                     "parameters rather than bins. Sharing one standard deviation across them would tie ",
                     "quantities on unrelated scales. Sharing across bins is only supported when the ",
                     "selectivity form is non-parametric.")
              }

              if(pe_pars_spec[f] == "est_shared_b") {
                map_pe_pars[r,pe_slots,s,f] <- pe_pars_counter
                pe_pars_counter <- pe_pars_counter + 1
              }

              if(pe_pars_spec[f] == "est_shared_r_b" && r == anchor_r) {
                map_pe_pars[,pe_slots,s,f] <- pe_pars_counter
                pe_pars_counter <- pe_pars_counter + 1
              }

              if(pe_pars_spec[f] == "est_shared_b_s" && s == 1) {
                map_pe_pars[r,pe_slots,,f] <- pe_pars_counter
                pe_pars_counter <- pe_pars_counter + 1
              }

              if(pe_pars_spec[f] == "est_shared_r_b_s" && r == anchor_r && s == 1) {
                map_pe_pars[,pe_slots,,f] <- pe_pars_counter
                pe_pars_counter <- pe_pars_counter + 1
              }

            } # end sharing one sigma across bins

            else for(i in pe_slots) {

              # either fixing parameters or not used for a given fleet
              if(pe_pars_spec[f] %in% c("none", "fix")) map_pe_pars[r,i,s,f] <- NA

              # Estimating all parameters separately (unique for each region, sex, fleet, parameter)
              if(pe_pars_spec[f] == "est_all") {
                map_pe_pars[r,i,s,f] <- pe_pars_counter
                pe_pars_counter <- pe_pars_counter + 1
              } # end est_all

              # Estimating process error parameters shared across regions (but unique for each sex, fleet, parameter)
              if(pe_pars_spec[f] == 'est_shared_r' && r == anchor_r) {
                map_pe_pars[,i,s,f] <- pe_pars_counter
                pe_pars_counter <- pe_pars_counter + 1
              }

              # Estimating process error parameters shared across sexes (but unique for each region, fleet, parameter)
              if(pe_pars_spec[f] == 'est_shared_s' && s == 1) {
                map_pe_pars[r,i,,f] <- pe_pars_counter
                pe_pars_counter <- pe_pars_counter + 1
              }

              # Estimating process error parameters shared across regions and sexes (but unique for each fleet, parameter)
              if(pe_pars_spec[f] == 'est_shared_r_s' && r == anchor_r && s == 1) {
                map_pe_pars[,i,,f] <- pe_pars_counter
                pe_pars_counter <- pe_pars_counter + 1
              }

            } # end i loop
          } # end iid or random walk variation

          # If 3d gmrf or 2dar1
          if(input_list$data[[cont_tv_field]][r,f] %in% c(3,4,5)) {

            # Set up indexing to loop through
            if(input_list$data[[cont_tv_field]][r,f] %in% c(3,4)) idx = 1:4 # 3dgmrf (1 = pcorr_age, 2 = pcorr_year, 3= pcorr_cohort, 4 = log_sigma)
            if(input_list$data[[cont_tv_field]][r,f] %in% c(5)) idx = c(1,2,4) # 2dar1 (1 = pcorr_bin, 2 = pcorr_year, 4 = log_sigma)
            if(input_list$data[[cont_tv_field]][r,f] %in% c(3,4) && input_list$data[[selex_type_field]] == 1) stop("Cohort-based selectivity deviations are specified, but selectivity is specified as length-based. Please choose another deviation form!")

            for(i in idx) {

              # either fixing parameters or not used for a given fleet
              if(pe_pars_spec[f] %in% c("none", "fix")) map_pe_pars[r,i,s,f] <- NA

              # Estimating all process error parameters
              if(pe_pars_spec[f] == "est_all") {
                map_pe_pars[r,i,s,f] <- pe_pars_counter
                pe_pars_counter <- pe_pars_counter + 1
              } # end est_all

              # Estimating process error parameters shared across regions (but unique for each sex, fleet, parameter)
              if(pe_pars_spec[f] == 'est_shared_r' && r == anchor_r) {
                map_pe_pars[,i,s,f] <- pe_pars_counter
                pe_pars_counter <- pe_pars_counter + 1
              }

              # Estimating process error parameters shared across sexes (but unique for each region, fleet, parameter)
              if(pe_pars_spec[f] == 'est_shared_s' && s == 1) {
                map_pe_pars[r,i,,f] <- pe_pars_counter
                pe_pars_counter <- pe_pars_counter + 1
              }

              # Estimating process error parameters shared across regions and sexes (but unique for each fleet, parameter)
              if(pe_pars_spec[f] == 'est_shared_r_s' && r == anchor_r && s == 1) {
                map_pe_pars[,i,,f] <- pe_pars_counter
                pe_pars_counter <- pe_pars_counter + 1
              }

            } # end i loop

            # Options to set correaltions to 0 for 3dgmrf
            if(!is.null(corr_opt_semipar)) {

              opt <- input_list$data[[cont_tv_field]][r,f] # get random effects options

              # Validate options
              if(!corr_opt_semipar[f] %in% c(NA, "corr_zero_y", "corr_zero_b", "corr_zero_y_b", "corr_zero_c", "corr_zero_y_c", "corr_zero_b_c", "corr_zero_y_b_c")) {
                stop("corr_opt_semipar not correctly specified. Should be one of these: corr_zero_y, corr_zero_b, corr_zero_y_b, corr_zero_c, corr_zero_y_c, corr_zero_b_c, corr_zero_y_b_c, NA")
              }
              if(opt == 5 && corr_opt_semipar[f] %in% c("corr_zero_c","corr_zero_y_c","corr_zero_b_c","corr_zero_y_b_c")) {
                stop("Invalid corr_opt_semipar for 2dar1 (opt=5): cohort correlations are not allowed.")
              }

              if(opt %in% c(3,4,5)) {
                # 2d and 3d options
                if(corr_opt_semipar[f] == "corr_zero_y")    map_pe_pars[,2,,f]     <- NA
                if(corr_opt_semipar[f] == "corr_zero_b")    map_pe_pars[,1,,f]     <- NA
                if(corr_opt_semipar[f] == "corr_zero_y_b")  map_pe_pars[,1:2,,f]   <- NA
              }

              if(opt %in% c(3,4)) {
                # 3d gmrf options only (adds the cohort dimension)
                if(corr_opt_semipar[f] == "corr_zero_c")      map_pe_pars[,3,,f]   <- NA
                if(corr_opt_semipar[f] == "corr_zero_y_c")    map_pe_pars[,2:3,,f] <- NA
                if(corr_opt_semipar[f] == "corr_zero_b_c")    map_pe_pars[,c(1,3),,f] <- NA
                if(corr_opt_semipar[f] == "corr_zero_y_b_c")  map_pe_pars[,1:3,,f] <- NA
              }

              # Reset numbering for mapping off correlation parameters for clarity
              non_na_positions <- which(!is.na(map_pe_pars))
              map_pe_pars[non_na_positions] <- seq_along(non_na_positions)
              collect_message("corr_opt_semipar is specified as: ", corr_opt_semipar[f], "for ", fleet_label, f)

            }
          } # end if 3d gmrf marginal or conditional variance

          # fix all parameters
          if(pe_pars_spec[f] == "fix") map_pe_pars[r,,s,f] <- NA

        } # end s loop
      } # end else
    } # end r loop

    if(!is.null(pe_pars_spec)) collect_message(prefix, "sel_pe_pars_spec is specified as: ", pe_pars_spec[f], "for ", fleet_label, f)

  } # end f loop

  # Handle fleet sharing after all base mappings are established
  for(f in 1:n_fleets) {
    if(stringr::str_detect(pe_pars_spec[f], "est_shared_f") && !is.null(pe_pars_spec)) {
      # extract fleet sharing index
      flt_shared <- as.numeric(unlist(stringr::str_extract_all(pe_pars_spec[f], "\\d+")))

      # Validate options here
      if(flt_shared > n_fleets || flt_shared < 1) stop("Fleet sharing specification 'est_shared_f", flt_shared, "' for fleet ", f, " references invalid fleet number.")
      if(stringr::str_detect(pe_pars_spec[flt_shared], "est_shared_f")) stop("Fleet ", f, " cannot share with fleet ", flt_shared, " because fleet ", flt_shared, " is self-sharing parameters, which does not make sense.")

      # copy the reference fleet's mapping, region aware as for the fixed effects
      map_pe_pars[,,,f] <- map_pe_pars[,,,flt_shared]
      d_pe <- dim(map_pe_pars)
      for(r in 1:input_list$data$n_regions) {
        if(input_list$data[[cont_tv_field]][r,f] == 0 || !sel_has_data(input_list$data, use_field, r, f)) next
        for(i in 1:d_pe[2]) {
          for(s in 1:d_pe[3]) {
            if(!is.na(map_pe_pars[r, i, s, f])) next
            ref_r <- which(!is.na(map_pe_pars[, i, s, flt_shared]))
            if(length(ref_r) > 0) map_pe_pars[r, i, s, f] <- map_pe_pars[ref_r[1], i, s, flt_shared]
          } # end s loop
        } # end i loop
      } # end r loop
      collect_message(prefix, "sel_pe_pars_spec is specified as: ", pe_pars_spec[f], " for ", fleet_label, " ", f, " (sharing with fleet ", flt_shared, ")")
    } # end if statement
  } # end f loop

  # a deviation series shared over regions or fleets is one series with one variance, so its sigmas are shared the same way.
  # regions take the anchor region's, and a fleet using another fleet's deviations takes that fleet's
  shared_region_specs <- c("est_shared_r", "est_shared_r_s", "est_shared_r_b", "est_shared_r_b_s")
  if(!is.null(sel_devs_spec)) {
    for(f in 1:n_fleets) {
      if(!devs_spec_resolved[f] %in% shared_region_specs) next
      data_r <- c() # regions this fleet has data in
      for(r in 1:input_list$data$n_regions) {
        if(sel_has_data(input_list$data, use_field, r, f)) data_r <- c(data_r, r)
      } # end r loop
      anchor_r <- if(length(data_r) > 0) data_r[1] else 1
      for(r in setdiff(1:input_list$data$n_regions, anchor_r)) {
        if(input_list$data[[cont_tv_field]][r,f] == 0 || !sel_has_data(input_list$data, use_field, r, f)) next
        map_pe_pars[r,,,f] <- map_pe_pars[anchor_r,,,f]
      } # end r loop
    } # end f loop
    for(f in 1:n_fleets) {
      if(!stringr::str_detect(sel_devs_spec[f], "est_shared_f")) next
      flt_shared <- as.numeric(unlist(stringr::str_extract_all(sel_devs_spec[f], "\\d+")))
      map_pe_pars[,,,f] <- map_pe_pars[,,,flt_shared]
      collect_message(prefix, "sel_pe_pars for ", fleet_label, " ", f, " are fleet ", flt_shared, "'s, since it uses that fleet's deviations")
    } # end f loop
    map_pe_pars <- renumber_map_levels(map_pe_pars) # close the gaps the copies left
  } # end if a deviation spec was given

  # input into mapping list
  input_list$map[[par_name]] <- factor(map_pe_pars)

  return(input_list)

} # end function

#' Map selectivity deviations (fishery, retention or survey)
#'
#' Maps \code{ln_fishsel_devs}, \code{ln_retsel_devs} or \code{ln_srvsel_devs} by region,
#' year, bin, sex and fleet. Under \code{"iid"} and \code{"rw"} the active bins follow the
#' number of selectivity parameters, and under \code{"3dmarg"}, \code{"3dcond"} and
#' \code{"2dar1"} every bin is active.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param sel_devs_spec How the deviations are estimated for each fleet. Options:
#'   \code{"est_all"}, \code{"est_shared_r"}, \code{"est_shared_s"},
#'   \code{"est_shared_r_s"}, \code{"est_shared_b"}, \code{"est_shared_r_b"},
#'   \code{"est_shared_b_s"}, \code{"est_shared_r_b_s"}, \code{"est_shared_f_<x>"},
#'   \code{"fix"} or \code{"none"}.
#' @param sel_devs_shared_bins List of bins that share one deviation, e.g.,
#'   \code{list(1:5, 6:10)}. Required for the \code{"est_shared_b"} options.
#' @param bins Number of selectivity bins.
#' @param dont_est_dev_first Whether the deviations start in year 2 for each fleet, \code{0}
#'   or \code{1} (default = \code{NULL}, no). Not allowed with \code{"3dmarg"},
#'   \code{"3dcond"} or \code{"2dar1"}.
#' @param sel_devs_pars List with one element per fleet of the parameters with \code{"iid"}
#'   or \code{"rw"} deviations (default = \code{NULL}, all parameters). For example,
#'   \code{list(1:2)} on a double logistic lets only the ascending limb vary.
#' @param prefix \code{"fish"}, \code{"ret"} or \code{"srv"}.
#' @param fleet_field \code{"n_fish_fleets"} (fishery and retention) or
#'   \code{"n_srv_fleets"}.
#' @param use_field Name of the use data read by \code{\link{sel_has_data}}: \code{"Catch"}
#'   (fishery and retention) or \code{"SrvIdx"}.
#' @param fleet_label Fleet name used in messages, e.g., \code{"fishery fleet"}.
#'
#' @return Updated \code{input_list} with \code{$map$ln_<prefix>sel_devs} and a copy in
#'   \code{$data}.
#'
#' @keywords internal
#' @importFrom stringr str_detect str_extract_all
do_sel_devs_mapping <- function(input_list, sel_devs_spec, sel_devs_shared_bins, bins, dont_est_dev_first = NULL,
                                 sel_devs_pars = NULL,
                                 prefix, fleet_field, use_field, fleet_label) {

  par_name <- paste0("ln_", prefix, "sel_devs")
  cont_tv_field <- paste0("cont_tv_", prefix, "_sel")
  sel_model_field <- paste0(prefix, "_sel_model")
  n_fleets <- input_list$data[[fleet_field]]
  check_fleet_spec_length(sel_devs_spec, n_fleets, paste0(prefix, "_sel_devs_spec"), allow_null = TRUE)

  # Initialize counter and mapping array for selectivity deviations
  sel_devs_counter <- 1
  map_sel_devs <- input_list$par[[par_name]]
  map_sel_devs[] <- NA

  # how many deviation slots a form uses under iid or a random walk, which is its parameter count.
  # the slots beyond it stay unmapped
  sel_dev_slot_count <- function(code) {
    if(code == 2) return(1)                 # exponential
    if(code %in% c(0, 1, 3, 11)) return(2)  # logistic (ascending or descending) or gamma
    if(code == 12) return(4)                # double logistic
    if(code == 4) return(6)                 # double normal
    if(code %in% c(5, 9, 10)) return(bins)      # non-parametric
    if(code %in% c(6, 7)) return(3)         # logistic w/ asymptote
    stop("Continuous time-varying (iid/rw) deviations are not supported for selectivity model code ", code, ".")
  }

  for(r in 1:input_list$data$n_regions) {
    for(f in 1:n_fleets) {

      # Validate options
      if(!is.null(sel_devs_spec)) {
        if(!sel_devs_spec[f] %in% c("fix", "none", "est_all", "est_shared_r", "est_shared_s", "est_shared_r_s", "est_shared_b", "est_shared_r_b", "est_shared_r_b_s", "est_shared_b_s") &&
           !stringr::str_detect(sel_devs_spec[f], "est_shared_f_\\d+")) {
          stop(prefix, "_sel_devs_spec not correctly specified. Should be one of these: est_all, est_shared_r, est_shared_r_s, est_shared_s, est_shared_b, est_shared_r_b, est_shared_r_b_s, est_shared_r_s, fix, or est_shared_f_# (where # is fleet number)")
        }
        # sharing across bins needs the deviations indexed by bin, which is true for the GMRF and AR1 forms and
        # for non-parametric forms under iid or a walk, not for a parametric form under those
        nonpar_fleet <- all(input_list$data[[sel_model_field]][r,,f] %in% c(5,9,10))
        if(sel_devs_spec[f] %in% c("est_shared_b", "est_shared_r_b", "est_shared_r_b_s", "est_shared_b_s") &&
           !input_list$data[[cont_tv_field]][r,f] %in% c(3,4,5) && !nonpar_fleet) {
          stop("Sharing bin deviations is only supported when the deviations are indexed by bin: either a GMRF or AR1 time-varying form, or a non-parametric selectivity form. A parametric form under iid or a random walk indexes its deviations by parameter instead.")
        }
       }

      # named parameters need deviations on curve parameters, so iid or a random walk on a parametric form
      names_pars <- !is.null(sel_devs_pars) && !is.null(sel_devs_pars[[f]])
      if(names_pars && (!input_list$data[[cont_tv_field]][r,f] %in% c(1,2) || any(input_list$data[[sel_model_field]][r,,f] %in% c(5,9,10)))) {
        stop(prefix, "_sel_devs_pars names parameters for ", fleet_label, " ", f, ", but that fleet's deviations are not iid or a random walk on the parameters of a parametric form. Under a GMRF, a 2D AR1 or a non-parametric form the deviations are indexed by bin. Set that fleet's element to NULL.")
      }

      # Skip fleet sharing specs in first pass
      if(!is.null(sel_devs_spec)) if(stringr::str_detect(sel_devs_spec[f], "est_shared_f")) next

      for(s in 1:input_list$data$n_sexes) {
        for(y in 1:(length(input_list$data$years) + input_list$data$n_proj_yrs_devs)) {

          # Which regions actually have data for this fleet
          reg_has_dat <- rep(FALSE, input_list$data$n_regions)
          for(rr in 1:input_list$data$n_regions) {
            reg_has_dat[rr] <- sel_has_data(input_list$data, use_field, rr, f)
          } # end rr loop
          r_anchor <- if(any(reg_has_dat)) min(which(reg_has_dat)) else 1
          shares_r <- !is.null(sel_devs_spec) &&
            sel_devs_spec[f] %in% c('est_shared_r', 'est_shared_r_s', 'est_shared_r_b', 'est_shared_r_b_s')
          dat_ok <- if(shares_r) any(reg_has_dat) else reg_has_dat[r]

          # if no time-variation, then fix all parameters for this fleet
          if(input_list$data[[cont_tv_field]][r,f] == 0 || !dat_ok) {
            map_sel_devs[r,y,,s,f] <- NA
          } else {

            # most selectivity parameters for a region and fleet. a fleet changing forms across blocks
            # takes the most any form reads, since the deviation slots are shared across years
            max_sel_pars <- 0
            for(sel_form in unique(input_list$data[[sel_model_field]][r,,f])) {
              max_sel_pars <- max(max_sel_pars, sel_dev_slot_count(sel_form))
            } # end sel_form loop
            if(input_list$data[[cont_tv_field]][r,f] %in% c(1,2) && max_sel_pars > bins) {
              stop("Deviations on ", max_sel_pars, " selectivity parameters need at least that many bins, but there are ", bins, ".")
            }

            # If iid or random walk time-variation for this fleet
            if(input_list$data[[cont_tv_field]][r,f] %in% c(1,2)) {

              # parameters the deviations apply to, every one unless the fleet names some
              dev_pars <- if(names_pars) sel_devs_pars[[f]] else 1:max_sel_pars

              for(i in dev_pars) {
                # Estimating all selectivity deviations across regions, sexes, fleets, and parameter
                if(sel_devs_spec[f] == 'est_all') {
                  map_sel_devs[r,y,i,s,f] <- sel_devs_counter
                  sel_devs_counter <- sel_devs_counter + 1
                }

                # Estimating selectivity deviations across sexes, fleets, and parameters, but shared across regions
                if(sel_devs_spec[f] == 'est_shared_r' && r == r_anchor) {
                  map_sel_devs[,y,i,s,f] <- sel_devs_counter
                  sel_devs_counter <- sel_devs_counter + 1
                }

                # Estimating selectivity deviations across regions, fleets, and parameters, but shared across sexes
                if(sel_devs_spec[f] == 'est_shared_s' && s == 1) {
                  map_sel_devs[r,y,i,,f] <- sel_devs_counter
                  sel_devs_counter <- sel_devs_counter + 1
                }

                # Estimating selectivity deviations across fleets, and parameters, but shared across sexes and regions
                if(sel_devs_spec[f] == 'est_shared_r_s' && r == r_anchor && s == 1) {
                  map_sel_devs[,y,i,,f] <- sel_devs_counter
                  sel_devs_counter <- sel_devs_counter + 1
                }

              } # end i loop

              # bin groups sit directly on the deviation slots, which only holds for the non-parametric forms.
              # one deviation per group per year, as in the gmrf branch
              for(k in seq_along(sel_devs_shared_bins)) {

                # Estimating one deviation per bin group, across regions and sexes
                if(sel_devs_spec[f] == 'est_shared_b') {
                  map_sel_devs[r,y,sel_devs_shared_bins[[k]],s,f] <- sel_devs_counter
                  sel_devs_counter <- sel_devs_counter + 1
                }

                # Estimating one deviation per bin group across sexes, but shared across regions
                if(sel_devs_spec[f] == 'est_shared_r_b' && r == r_anchor) {
                  map_sel_devs[,y,sel_devs_shared_bins[[k]],s,f] <- sel_devs_counter
                  sel_devs_counter <- sel_devs_counter + 1
                }

                # Estimating one deviation per bin group across regions, but shared across sexes
                if(sel_devs_spec[f] == 'est_shared_b_s' && s == 1) {
                  map_sel_devs[r,y,sel_devs_shared_bins[[k]],,f] <- sel_devs_counter
                  sel_devs_counter <- sel_devs_counter + 1
                }

                # Estimating one deviation per bin group, shared across regions and sexes
                if(sel_devs_spec[f] == 'est_shared_r_b_s' && r == r_anchor && s == 1) {
                  map_sel_devs[,y,sel_devs_shared_bins[[k]],,f] <- sel_devs_counter
                  sel_devs_counter <- sel_devs_counter + 1
                }

              } # end k loop
            } # end iid or random walk variation

            # If 3d gmrf for this fleet
            if(input_list$data[[cont_tv_field]][r,f] %in% c(3,4,5)) {

              for(i in seq_along(input_list$data$ages)) {
                # Estimating all selectivity deviations across regions, years and bins
                if(sel_devs_spec[f] == 'est_all') {
                  map_sel_devs[r,y,i,s,f] <- sel_devs_counter
                  sel_devs_counter <- sel_devs_counter + 1
                }

                # Estimating all selectivity deviations across years and bins, but shared across regions
                if(sel_devs_spec[f] == 'est_shared_r' && r == r_anchor) {
                  map_sel_devs[,y,i,s,f] <- sel_devs_counter
                  sel_devs_counter <- sel_devs_counter + 1
                }

                # Estimating all selectivity deviations across years and bins, but shared across sexes
                if(sel_devs_spec[f] == 'est_shared_s' && s == 1) {
                  map_sel_devs[r,y,i,,f] <- sel_devs_counter
                  sel_devs_counter <- sel_devs_counter + 1
                }

                # Estimating all selectivity deviations across years and bins, but shared across sexes and regions
                if(sel_devs_spec[f] == 'est_shared_r_s' && s == 1 && r == r_anchor) {
                  map_sel_devs[,y,i,,f] <- sel_devs_counter
                  sel_devs_counter <- sel_devs_counter + 1
                }

                if(sel_devs_spec[f] == 'est_shared_b') {
                  for(k in seq_along(sel_devs_shared_bins)) {
                    map_sel_devs[r,y,sel_devs_shared_bins[[k]],s,f] <- sel_devs_counter
                    sel_devs_counter <- sel_devs_counter + 1
                  } # end k loop
                }

                if(sel_devs_spec[f] == 'est_shared_r_b' && r == r_anchor) {
                  for(k in seq_along(sel_devs_shared_bins)) {
                    map_sel_devs[,y,sel_devs_shared_bins[[k]],s,f] <- sel_devs_counter
                    sel_devs_counter <- sel_devs_counter + 1
                  } # end k loop
                }

                if(sel_devs_spec[f] == 'est_shared_b_s' && s == 1) {
                  for(k in seq_along(sel_devs_shared_bins)) {
                    map_sel_devs[r,y,sel_devs_shared_bins[[k]],,f] <- sel_devs_counter
                    sel_devs_counter <- sel_devs_counter + 1
                  } # end k loop
                }

                if(sel_devs_spec[f] == 'est_shared_r_b_s' && s == 1 && r == r_anchor) {
                  for(k in seq_along(sel_devs_shared_bins)) {
                    map_sel_devs[,y,sel_devs_shared_bins[[k]],,f] <- sel_devs_counter
                    sel_devs_counter <- sel_devs_counter + 1
                  } # end k loop
                }

              } # end i loop
            } # end 3d gmrf

          } # end else
        } # end y loop
      } # end s loop

      if(!is.null(sel_devs_spec)) collect_message(prefix, "_sel_devs_spec is specified as: ", sel_devs_spec[f], "for ", fleet_label, f, "and region ", r)
      if(names_pars) collect_message(prefix, "_sel_devs_pars: deviations for ", fleet_label, " ", f, " apply to parameters ", paste(sel_devs_pars[[f]], collapse = ", "))

    } # end f loop
  } # end r loop

  # Handle fleet sharing after all base mappings are established
  for(f in 1:n_fleets) {
    if(stringr::str_detect(sel_devs_spec[f], "est_shared_f") && !is.null(sel_devs_spec)) {
      # extract fleet sharing index
      flt_shared <- as.numeric(unlist(stringr::str_extract_all(sel_devs_spec[f], "\\d+")))

      # Validate options here
      if(flt_shared > n_fleets || flt_shared < 1) stop("Fleet sharing specification 'est_shared_f", flt_shared, "' for fleet ", f, " references invalid fleet number.")
      if(stringr::str_detect(sel_devs_spec[flt_shared], "est_shared_f")) stop("Fleet ", f, " cannot share with fleet ", flt_shared, " because fleet ", flt_shared, " is self-sharing parameters, which does not make sense.")

      # Copy mapping from reference fleet
      map_sel_devs[,,,,f] <- map_sel_devs[,,,,flt_shared]
      collect_message(prefix, "_sel_devs_spec is specified as: ", sel_devs_spec[f], " for ", fleet_label, " ", f, " (sharing with fleet ", flt_shared, ")")
    } # end if statement
  } # end f loop

  # a non-parametric form has one base parameter per bin, so year one's deviation repeats it and
  # only the walk's first-year term separates them. dropping it leaves year one with no prior
  if(!is.null(dont_est_dev_first)) {
    for(f in 1:n_fleets) {
      if(dont_est_dev_first[f] != 1) next
      if(input_list$data[[cont_tv_field]][1,f] %in% c(3,4,5)) {
        stop(prefix, "sel_dont_est_dev_first is 1 for ", fleet_label, " ", f, ", but that fleet's deviations are a ",
             "field over years and bins (3dmarg, 3dcond or 2dar1) rather than a walk anchored at year one. ",
             "Dropping one year from the map would leave those cells inside a joint density they are no longer ",
             "estimated in. Starting the walk in year two is only supported when the deviations are iid or a ",
             "random walk.")
      }
      map_sel_devs[,1,,,f] <- NA
      collect_message(prefix, "sel deviations for ", fleet_label, " ", f, " start in year two, so the fixed selectivity parameters hold year one")
    } # end f loop
  }

  # nothing informs a projected deviation that no fleet's penalty reaches, so it stays at zero
  proj_yrs <- length(input_list$data$years) + seq_len(input_list$data$n_proj_yrs_devs)
  is_penalized <- input_list$data[[paste0(prefix, "sel_pe_wt")]] != 0
  no_information <- slice.index(map_sel_devs, 2) %in% proj_yrs & !map_sel_devs %in% map_sel_devs[,,,,is_penalized]
  map_sel_devs[no_information] <- NA

  # input into mapping list
  input_list$map[[par_name]] <- factor(map_sel_devs)
  input_list$data[[paste0("map_", par_name)]] <- array(as.numeric(input_list$map[[par_name]]), dim = dim(input_list$par[[par_name]]))

  return(input_list)

} # end function

# Deviation Map Sync --------------------------------------------------------

#' Update the copies of parameter maps kept in the data list
#'
#' Several deviation penalties read a copy of their parameter map stored in the data list as
#' \code{map_<par>}. This rebuilds those copies from the current maps, so maps edited by
#' hand after setup are used by the penalties. Copies without a matching map are left as
#' they are.
#'
#' @param data Model data list.
#' @param mapping Named list of parameter maps.
#'
#' @return Updated \code{data}.
#'
#' @keywords internal
sync_dev_map_data <- function(data, mapping) {

  # input lists built before the tag shedding mapping existed get it here, so tag cohorts can share seasonal operators
  if(is.null(data$map_ln_conv_tag_shed) && !is.null(mapping$ln_conv_tag_shed)) {
    data$map_ln_conv_tag_shed <- array(as.numeric(mapping$ln_conv_tag_shed), dim = length(mapping$ln_conv_tag_shed))
  }

  for(mirror_name in grep("^map_", names(data), value = TRUE)) {
    par_name <- sub("^map_", "", mirror_name)
    if(is.null(mapping[[par_name]])) next
    if(length(mapping[[par_name]]) != length(data[[mirror_name]])) next
    data[[mirror_name]] <- array(as.numeric(mapping[[par_name]]), dim = dim(data[[mirror_name]]))
  } # end mirror_name loop

  # which recruitment deviations are shared, kept before any lose their own penalty below
  if(length(mapping$ln_RecDevs) > 0 && length(mapping$ln_RecDevs) == length(data$map_ln_RecDevs)) data$rec_dev_id <- data$map_ln_RecDevs

  # deviations a dsem takes over lose their own penalty (i.e., wt_rec etc)
  data <- apply_dsem_link_switch(data)

  # update the penalization for rec devs in early years
  if(!is.null(data$dont_pen_recdev_first) && data$dont_pen_recdev_first > 0 && !is.null(data$map_ln_RecDevs)) {
    data$map_ln_RecDevs[,,seq_len(data$dont_pen_recdev_first)] <- NA
  }

  return(data)

} # end function

# Prior Jacobian Rows -------------------------------------------------------

#' Prior rows that add a Jacobian
#'
#' Under \code{prior_jacobian = 1}, only the first prior row on each estimated parameter
#' adds the log-Jacobian, and Dirichlet priors leave out proportions that are fixed.
#'
#' @param data Model data list.
#' @param parameters Named list of parameters.
#' @param mapping Named list of parameter maps.
#'
#' @return \code{NULL} unless \code{prior_jacobian = 1}. Otherwise a list with \code{0} or
#'   \code{1} for each row of the \code{fish_selex}, \code{ret_selex}, \code{srv_selex},
#'   \code{h}, \code{stray_rate} and \code{tagrep} priors, and for each proportion of each
#'   row of the \code{movement}, \code{rec_region_prop} and \code{rec_seas_prop} priors.
#'
#' @keywords internal
get_prior_jacobian_rows <- function(data, parameters, mapping) {

  if(!isTRUE(data$prior_jacobian == 1)) return(NULL)

  jacobian_rows <- list()

  # selectivity, only "par_normal" rows have a jacobian
  for(prefix in c("fish", "ret", "srv")) {

    selex_prior <- data[[paste0(prefix, "_selex_prior")]]
    if(!isTRUE(data[[paste0("Use_", prefix, "_selex_prior")]] == 1) || is.null(selex_prior)) next
    sel_par_num <- get_par_map_numbers(parameters[[paste0(prefix, "_fixed_sel_pars")]], mapping[[paste0(prefix, "_fixed_sel_pars")]]) # region, par, block, sex, fleet
    row_type <- if(is.null(selex_prior$type)) rep("par", nrow(selex_prior)) else selex_prior$type
    row_par_num <- rep(NA, nrow(selex_prior)) # parameter each par_normal row reads

    for(i in seq_len(nrow(selex_prior))) {
      if(row_type[i] != "par_normal") next # a normal on the log parameter or on a selectivity value, no jacobian
      row_par_num[i] <- sel_par_num[selex_prior$region[i], selex_prior$par[i], selex_prior$block[i], selex_prior$sex[i], selex_prior$fleet[i]]
    } # end i loop

    jacobian_rows[[paste0(prefix, "_selex")]] <- get_first_row_on_par(row_par_num)

  } # end prefix loop

  # steepness, by population and region
  if(isTRUE(data$Use_h_prior == 1) && !is.null(data$h_prior)) {
    h_par_num <- get_par_map_numbers(parameters$steepness_h, mapping$steepness_h)
    row_par_num <- rep(NA, nrow(data$h_prior))
    for(i in seq_len(nrow(data$h_prior))) {
      row_par_num[i] <- h_par_num[data$h_prior$pop[i], data$h_prior$region[i]]
    } # end i loop
    jacobian_rows$h <- get_first_row_on_par(row_par_num)
  }

  # stray rate, by population and block
  if(isTRUE(data$use_stray_rate_prior == 1) && !is.null(data$stray_rate_prior)) {
    stray_par_num <- get_par_map_numbers(parameters$stray_rate_pars, mapping$stray_rate_pars)
    row_par_num <- rep(NA, nrow(data$stray_rate_prior))
    for(i in seq_len(nrow(data$stray_rate_prior))) {
      row_par_num[i] <- stray_par_num[data$stray_rate_prior$pop[i], data$stray_rate_prior$block[i]]
    } # end i loop
    jacobian_rows$stray_rate <- get_first_row_on_par(row_par_num)
  }

  # tag reporting rate, by region, block and fleet
  if(isTRUE(data$use_conv_tag_fishrep_prior == 1) && !is.null(data$conv_tag_fishrep_prior)) {
    tag_prior <- data$conv_tag_fishrep_prior
    tagrep_par_num <- get_par_map_numbers(parameters$conv_tag_fish_reporting_pars, mapping$conv_tag_fish_reporting_pars)
    row_par_num <- rep(NA, nrow(tag_prior))
    for(i in seq_len(nrow(tag_prior))) {
      row_par_num[i] <- tagrep_par_num[tag_prior$region[i], tag_prior$block[i], tag_prior$fleet[i]]
    } # end i loop
    jacobian_rows$tagrep <- get_first_row_on_par(row_par_num)
  }

  # movement out of one region, the first region's logit at zero. continuous-time movement has no jacobian
  if(isTRUE(data$Use_Movement_Prior == 1) && !is.null(data$Movement_prior)) {

    move_prior <- data$Movement_prior
    n_yrs <- length(data$years)
    move_par_num <- get_par_map_numbers(parameters$move_pars, mapping$move_pars) # pop, from, to (less the first), year, season, age, sex
    prop_par_num <- vector("list", nrow(move_prior)) # parameter each proportion's logit reads

    for(i in seq_len(nrow(move_prior))) {
      prop_par_num[[i]] <- rep(NA, data$n_regions) # the first region has no parameter
      if(!isTRUE(data$move_type == 0) || is.null(move_par_num)) next
      y <- min(move_prior$year[i], n_yrs) # projection years read the terminal year's parameters
      prop_par_num[[i]][-1] <- move_par_num[move_prior$pop[i], move_prior$region_from[i], , y, move_prior$seas[i], move_prior$age[i], move_prior$sex[i]]
    } # end i loop

    first_row <- get_first_row_on_par(prop_par_num) # a row on the same logits as an earlier row adds none
    jacobian_rows$movement <- vector("list", nrow(move_prior))
    for(i in seq_len(nrow(move_prior))) {
      jacobian_rows$movement[[i]] <- first_row[i] * as.numeric(!is.na(prop_par_num[[i]]))
    } # end i loop

  }

  # recruitment apportionment over regions, the first region's logit at zero
  if(isTRUE(data$use_rec_region_prop_prior == 1) && !is.null(data$rec_region_prop_prior)) {

    rec_region_par_num <- get_par_map_numbers(parameters$rec_region_prop_pars, mapping$rec_region_prop_pars) # pop, region (less the first)
    no_dispersal <- data$n_pop > 1 && isTRUE(data$rec_region_prop_spec == 1) # recruits stay in their natal region, no parameters
    prop_par_num <- vector("list", nrow(data$rec_region_prop_prior))

    for(i in seq_len(nrow(data$rec_region_prop_prior))) {
      prop_par_num[[i]] <- rep(NA, data$n_regions) # the first region has no parameter
      if(is.null(rec_region_par_num) || no_dispersal) next
      prop_par_num[[i]][-1] <- rec_region_par_num[data$rec_region_prop_prior$pop[i], ]
    } # end i loop

    first_row <- get_first_row_on_par(prop_par_num) # a row on the same logits as an earlier row adds none
    jacobian_rows$rec_region_prop <- vector("list", nrow(data$rec_region_prop_prior))
    for(i in seq_len(nrow(data$rec_region_prop_prior))) {
      jacobian_rows$rec_region_prop[[i]] <- first_row[i] * as.numeric(!is.na(prop_par_num[[i]]))
    } # end i loop

  }

  # recruitment apportionment over seasons, the first season the prior reads at zero
  if(isTRUE(data$use_rec_seas_prop_prior == 1) && isTRUE(data$use_fixed_rec_seas_prop == 0) && !is.null(data$rec_seas_prop_prior)) {

    rec_seas_par_num <- get_par_map_numbers(parameters$rec_seas_prop_pars, mapping$rec_seas_prop_pars) # pop, season (less the first)
    age0_after_spawning <- isTRUE(data$rec_lag == 0) && isTRUE(data$spawn_seas > 1) # seasons before spawning hold no age-0 recruits and are not read
    n_props <- if(age0_after_spawning) data$n_seas - data$spawn_seas + 1 else data$n_seas
    prop_par_num <- vector("list", nrow(data$rec_seas_prop_prior))

    for(i in seq_len(nrow(data$rec_seas_prop_prior))) {
      prop_par_num[[i]] <- rep(NA, n_props) # the first season read has no parameter
      if(is.null(rec_seas_par_num) || n_props < 2) next
      prop_par_num[[i]][-1] <- rec_seas_par_num[data$rec_seas_prop_prior$pop[i], seq_len(n_props - 1)]
    } # end i loop

    first_row <- get_first_row_on_par(prop_par_num) # a row on the same logits as an earlier row adds none
    jacobian_rows$rec_seas_prop <- vector("list", nrow(data$rec_seas_prop_prior))
    for(i in seq_len(nrow(data$rec_seas_prop_prior))) {
      jacobian_rows$rec_seas_prop[[i]] <- first_row[i] * as.numeric(!is.na(prop_par_num[[i]]))
    } # end i loop

  }

  # recruitment apportionment over populations, the first population's logit at zero
  if(isTRUE(data$use_rec_pop_prop_prior == 1)) {
    rec_pop_par_num <- get_par_map_numbers(parameters$rec_pop_prop_pars, mapping$rec_pop_prop_pars) # population (less the first)
    jacobian_rows$rec_pop_prop <- c(0, as.numeric(!is.na(rec_pop_par_num)))
  }

  return(jacobian_rows)

} # end function

#' Parameter number of each value of a parameter array
#'
#' @param par_array Parameter array.
#' @param par_map Its map, or \code{NULL} when every value is estimated separately.
#'
#' @return Array with the dimensions of \code{par_array}, \code{NA} where a value is fixed.
#'   \code{NULL} when \code{par_array} is \code{NULL}.
#'
#' @keywords internal
get_par_map_numbers <- function(par_array, par_map) {
  if(is.null(par_array)) return(NULL)
  par_dims <- dim(par_array)
  if(is.null(par_dims)) par_dims <- length(par_array)
  if(is.null(par_map)) return(array(as.numeric(seq_along(par_array)), dim = par_dims)) # every value its own parameter
  return(array(as.numeric(par_map), dim = par_dims))
} # end function

#' First prior row on each estimated parameter
#'
#' @param row_par_num Parameter number of each prior row, \code{NA} where it is fixed. For
#'   Dirichlet priors, a list of the parameter numbers in each row.
#'
#' @return \code{1} for the first row on each estimated parameter (or set of parameters) and
#'   \code{0} for the other rows.
#'
#' @keywords internal
get_first_row_on_par <- function(row_par_num) {

  first_row <- rep(0, length(row_par_num))
  for(i in seq_along(row_par_num)) {
    if(all(is.na(row_par_num[[i]]))) next # fixed by the map
    on_earlier_row <- FALSE
    for(j in seq_len(i - 1)) {
      if(identical(row_par_num[[j]], row_par_num[[i]])) on_earlier_row <- TRUE # an earlier row already adds this jacobian
    } # end j loop
    if(!on_earlier_row) first_row[i] <- 1
  } # end i loop
  return(first_row)

} # end function
