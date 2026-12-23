# Stage 1 of 3: model setup
#
# The year-by-fleet specification grammar, read the same way for every composition data source.

#' Parse a year by fleet specification into a matrix
#'
#' Reads strings of the form \code{Value_Year_x-y_Fleet_f}, where \code{x} and \code{y} are
#' year indices (not calendar years) and \code{y} may be \code{"terminal"}. Every year of
#' every fleet must be covered, and later entries overwrite earlier ones where they overlap.
#'
#' @param spec Character vector of specifications.
#' @param arg_name Name of the argument being parsed, used in error messages.
#' @param n_fleets Number of fleets.
#' @param n_yrs Number of years.
#' @param codes Named numeric vector of the accepted values and the code each one gives.
#' @param check Optional function called as \code{check(value, fleet)} for each entry, which
#'   returns an error message or \code{NULL} (default = \code{NULL}).
#'
#' @return Numeric matrix \code{[n_yrs x n_fleets]} of codes.
#'
#' @keywords internal
parse_year_fleet_spec <- function(spec, arg_name, n_fleets, n_yrs, codes, check = NULL) {

  valid <- names(codes)
  grammar <- paste0("Give it as Value_Year_x-y_Fleet_f, where Value is one of ",
                    paste(valid, collapse = ", "), ", the years are positions in ",
                    "the year vector and the last year may be 'terminal', for ",
                    "example ", valid[1], "_Year_1-terminal_Fleet_1.")

  out <- array(NA, dim = c(n_yrs, n_fleets))

  for(i in seq_along(spec)) {

    # split into value, years and fleet
    entry <- spec[i]
    parts <- unlist(strsplit(entry, "_"))

    if(length(parts) < 5) {
      stop(arg_name, " is '", entry, "', which is not a year and fleet ",
           "specification. ", grammar)
    }

    value <- parts[1]
    if(!value %in% valid) {
      stop(arg_name, " is '", entry, "'. ", grammar)
    }

    fleet <- suppressWarnings(as.numeric(parts[5]))
    if(is.na(fleet) || !fleet %in% seq_len(n_fleets)) {
      stop(arg_name, " is '", entry, "', naming fleet ", parts[5], " of ",
           n_fleets, " fleets. ", grammar)
    }

    # the year block, given as positions rather than calendar years
    if(grepl("terminal", entry, fixed = TRUE)) {
      first <- suppressWarnings(as.numeric(unlist(strsplit(parts[3], "-"))[1]))
      last <- n_yrs
    } else {
      bounds <- suppressWarnings(as.numeric(unlist(strsplit(parts[3], "-"))))
      first <- bounds[1]
      last <- if(length(bounds) > 1) bounds[2] else NA
    }

    if(is.na(first) || is.na(last)) {
      stop(arg_name, " is '", entry, "', whose year range '", parts[3],
           "' could not be read. ", grammar)
    }
    if(first < 1 || last > n_yrs || first > last) {
      stop(arg_name, " is '", entry, "', naming years ", first, " to ", last,
           " of a ", n_yrs, " year model. The years are positions in the year ",
           "vector, so they run from 1 to ", n_yrs, ".")
    }

    if(!is.null(check)) {
      msg <- check(value, fleet)
      if(!is.null(msg)) stop(arg_name, " is '", entry, "'. ", msg)
    }

    out[first:last, fleet] <- codes[[value]]

  } # end i loop

  # every year and fleet needs a value
  if(anyNA(out)) {
    gaps <- which(is.na(out), arr.ind = TRUE)
    stop(arg_name, " leaves ", nrow(gaps), " year and fleet combinations unset, ",
         "starting at year ", gaps[1, 1], " fleet ", gaps[1, 2],
         ". Every year of every fleet needs an entry covering it.")
  }

  return(out)

} # end function

#' Expand an at-age aggregation setting to a year by fleet matrix
#'
#' Takes either a bare value or \code{Value_Year_x-y_Fleet_f} specifications, and returns a
#' year by fleet matrix of codes in both cases.
#'
#' @param type Aggregation, as one value for all fleets, one value per fleet,
#'   \code{Value_Year_x-y_Fleet_f} specifications, or the numeric codes. Options:
#'   \itemize{
#'     \item \code{"agg"} (\code{0}): Aggregated by region and sex
#'     \item \code{"spltRaggS"} (\code{1}): Split by region, aggregated by sex
#'     \item \code{"aggRspltS"} (\code{2}): Aggregated by region, split by sex
#'     \item \code{"spltRspltS"} (\code{3}): Split by region and sex
#'   }
#' @param n_fleets Number of fleets.
#' @param n_yrs Number of years.
#' @param arg_name Name of the argument being set, used in error messages
#'   (default = \code{"at-age Type"}).
#'
#' @return Numeric matrix \code{[n_yrs x n_fleets]} of codes.
#'
#' @keywords internal
at_age_type_matrix <- function(type, n_fleets, n_yrs, arg_name = "at-age Type") {

  codes_map <- c(agg = 0, spltRaggS = 1, aggRspltS = 2, spltRspltS = 3)
  valid <- names(codes_map)

  # a model already set up gives its settings back as codes rather than labels, as a conditioned
  # closed loop does, so let those through
  if(is.numeric(type)) {
    if(!all(type %in% unname(codes_map))) {
      stop(arg_name, " has codes outside ", paste(unname(codes_map), collapse = ", "),
           ". A setting given as numbers is one this package produced, so a value ",
           "outside that set means it has been altered since.")
    }
    if(!is.null(dim(type)) && ncol(type) == n_fleets) {
      return(base::matrix(as.numeric(type), nrow = nrow(type), ncol = n_fleets))
    }
    return(base::matrix(rep(rep_len(as.numeric(type), n_fleets), each = n_yrs), nrow = n_yrs))
  }

  # a bare value with no _Year_ in it means this setting for the whole series
  if(any(grepl("_Year_", type, fixed = TRUE))) {
    return(parse_year_fleet_spec(type, arg_name, n_fleets, n_yrs, codes_map))
  }

  if(length(type) == 1) type <- rep(type, n_fleets)
  if(length(type) != n_fleets) {
    stop(arg_name, " has ", length(type), " entries for ", n_fleets, " fleets. Supply ",
         "one setting per fleet, one setting for all of them, or year and fleet ",
         "specifications such as '", valid[2], "_Year_1-terminal_Fleet_1'.")
  }
  if(!all(type %in% valid)) {
    stop(arg_name, " is '", paste(unique(type[!type %in% valid]), collapse = "', '"),
         "'. Valid options: ", paste(valid, collapse = ", "))
  }

  return(base::matrix(rep(unname(codes_map[type]), each = n_yrs), nrow = n_yrs))

} # end function

# Seasonal Aggregation of Observations ---------------------------------------

#' Parse a per-fleet seasonal aggregation specification
#'
#' Under \code{"spltSeas"} an observation is fit in its own season. Under \code{"aggSeas"}
#' the prediction is summed over the seasons of the year and fit to one observation, which
#' sits in the one season turned on in the matching \code{Use} array.
#'
#' @param spec Seasonal aggregation, one value per fleet or one value for all fleets
#'   (\code{NULL} gives \code{"spltSeas"} for every fleet). Options:
#'   \itemize{
#'     \item \code{"spltSeas"} (\code{0}): Fit in the season of the observation
#'     \item \code{"aggSeas"} (\code{1}): Prediction summed over seasons and fit to one
#'       observation per year
#'   }
#' @param arg_name Name of the argument being parsed, used in error messages.
#' @param n_fleets Number of fleets.
#'
#' @return Integer vector of codes, length \code{n_fleets}.
#'
#' @keywords internal
parse_seas_agg_spec <- function(spec, arg_name, n_fleets) {

  codes <- c(spltSeas = 0, aggSeas = 1)

  if(is.null(spec)) return(rep(0, n_fleets)) # nothing supplied leaves every fleet seasonal

  # a conditioned closed loop gives back codes rather than labels, so accept those too
  if(is.numeric(spec)) spec <- names(codes)[match(spec, codes)]

  if(length(spec) == 1) spec <- rep(spec, n_fleets) # one value covers every fleet

  if(length(spec) != n_fleets) {
    stop(arg_name, " has ", length(spec), " entries for ", n_fleets, " fleets. Give one value per fleet, ",
         "or a single value for every fleet. Valid values: ", paste(names(codes), collapse = ", "), ".")
  }

  bad <- setdiff(as.character(spec), names(codes))
  if(length(bad)) {
    stop(arg_name, " has invalid value(s): ", paste(bad, collapse = ", "), ". Valid values are 'spltSeas', ",
         "which fits the observation in the season it sits in, and 'aggSeas', which sums the prediction ",
         "over every season and fits it against one observation for the year.")
  }

  return(as.integer(codes[as.character(spec)]))

} # end parse_seas_agg_spec

#' Warn when an aggregated composition is flagged outside region one
#'
#' An aggregated composition (\code{"agg"}) is summed over every region and sex and kept in
#' region one. Since the likelihood reads the first region flagged, a flag in any other
#' region gives a warning.
#'
#' @param use_arr Use array \code{[n_regions x n_years x n_seas x n_fleets]}, with a leading
#'   \code{n_pop} dimension for a population-specific data source.
#' @param comp_type Composition type matrix \code{[n_years x n_fleets]}, where \code{0} is
#'   aggregated.
#' @param arg_name Name of the \code{Use} argument, used in the warning.
#'
#' @return \code{NULL}, invisibly. Called for its warning.
#'
#' @keywords internal
check_agg_comp_regions <- function(use_arr, comp_type, arg_name) {

  if(is.null(use_arr) || is.null(comp_type)) return(invisible(NULL))
  pop_source <- length(dim(use_arr)) == 5 # population leads the use array
  n_regions <- dim(use_arr)[if(pop_source) 2 else 1]
  if(n_regions == 1) return(invisible(NULL))

  for(f in seq_len(ncol(comp_type))) {
    for(y in which(comp_type[,f] == 0)) {

      outside_region_one <- if(pop_source) any(use_arr[,-1,y,,f] == 1) else any(use_arr[-1,y,,f] == 1)
      if(outside_region_one) {
        warning(arg_name, " flags fleet ", f, "'s aggregated composition in a region other than region one (year ", y,
                " is the first). An aggregated composition is the whole model's, every region and sex summed, and the ",
                "likelihood reads the first region flagged, so flag region one only. For compositions resolved by region ",
                "use 'spltRspltS' or 'spltRjntS'.", call. = FALSE)
        return(invisible(NULL))
      }

    } # end y loop
  } # end f loop

  invisible(NULL)

} # end check_agg_comp_regions

#' Check that a seasonally aggregated data source has one observation per year
#'
#' Under \code{"aggSeas"} the prediction is a year total, so only one season can be turned
#' on in each region and year.
#'
#' @param use_arr Use array \code{[n_regions x n_years x n_seas x n_fleets]}, or
#'   \code{[n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_fleets]} for an at-age
#'   data source, with a leading \code{n_pop} dimension for a population-specific data
#'   source.
#' @param seas_agg Integer vector from \code{\link{parse_seas_agg_spec}}.
#' @param arg_name Name of the \code{Use} argument, used in error messages.
#'
#' @return \code{NULL}, invisibly. Called for its error.
#'
#' @keywords internal
check_seas_agg_use <- function(use_arr, seas_agg, arg_name) {

  if(is.null(use_arr) || !any(seas_agg == 1)) return(invisible(NULL))

  n_dims <- length(dim(use_arr))
  seas_dim <- if(n_dims %in% c(4, 6)) 3 else 4 # third after region and year, fourth behind a population dim

  for(f in which(seas_agg == 1)) {

    # count the seasons fit in each cell for this fleet
    slice <- switch(as.character(n_dims),
                    "4" = use_arr[, , , f, drop = FALSE],
                    "5" = use_arr[, , , , f, drop = FALSE],
                    "6" = use_arr[, , , , , f, drop = FALSE],
                    "7" = use_arr[, , , , , , f, drop = FALSE])
    per_year <- apply(slice, seq_len(n_dims)[-seas_dim], sum)

    if(any(per_year > 1)) {
      stop(arg_name, " turns on more than one season in a region and year for fleet ", f,
           ", which is set to 'aggSeas'. An aggregated observation is compared against the whole ",
           "year's prediction, so put it in one season and leave the rest at zero.")
    }

  } # end f loop

  invisible(NULL)

} # end check_seas_agg_use
