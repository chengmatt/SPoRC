# Shared helpers
#
# Helpers for building and inspecting the input_list during setup: message collection, type
# coercion, safe extraction, year extension, and switching a data source off.

# Selectivity Penalty Weights -----------------------------------------------

#' Resolve a modular selectivity penalty weight vector
#'
#' Converts a user-supplied selectivity penalty weight specification into the
#' complete named weight vector consumed by
#' \code{\link{Get_Selex_Smoothness_Penalty}}.
#'
#' @param pen_wts \code{NULL}, or a named numeric vector/list giving independent
#'   weights for any subset of \code{"smooth_bin_curve"}, \code{"smooth_bin_diff"},
#'   \code{"smooth_yr_diff"}, \code{"smooth_yr_curve"}, \code{"smooth_dome"},
#'   \code{"smooth_mean_center"}. Any name not supplied defaults to \code{0}.
#'   Each weight is either a scalar applied to every year, or a vector with one
#'   value per model year, which lets a penalty act only in some years or act
#'   with a different strength in each. The list may also have
#'   \code{"bin_range"}, a length-two vector giving the first and last age or
#'   length bin the penalties apply over; the default of every bin is what a
#'   missing \code{bin_range} reproduces.
#'
#' @param n_fleets Integer. Number of fleets the specification covers. A single
#'   named specification is applied to every fleet; an unnamed list of length
#'   \code{n_fleets} gives each fleet its own.
#'
#' @return List of length \code{n_fleets}. Each element is a named list of
#'   length 7: the six penalty terms, each a scalar or a per-year vector, plus
#'   \code{bin_range} (\code{NULL} for all bins).
#'
#' @keywords internal
resolve_sel_pen_wts <- function(pen_wts, n_fleets = 1) {

  term_names <- c("smooth_bin_curve", "smooth_bin_diff", "smooth_yr_diff", "smooth_yr_curve", "smooth_dome", "smooth_mean_center")
  allowed <- c(term_names, "bin_range", "normalize", "yr_diff_ref")

  resolve_one <- function(spec) {

    out <- stats::setNames(vector("list", length(allowed)), allowed)
    for(term_name in term_names) out[[term_name]] <- 0
    out$bin_range <- NULL
    out$normalize <- TRUE
    out$yr_diff_ref <- NULL

    # NULL or an empty list both mean this fleet has no penalties
    if(is.null(spec) || length(spec) == 0) return(out)

    if(is.null(names(spec)) || !all(names(spec) %in% allowed))
      stop("pen_wts must be a named numeric vector/list with names in: ", paste(allowed, collapse = ", "))

    spec <- as.list(spec)
    for(spec_name in names(spec)) {
      if(is.null(spec[[spec_name]])) next
      if(spec_name == "bin_range" && !is.list(spec[[spec_name]])) {
        if(length(spec[[spec_name]]) != 2) stop("bin_range must be a length-two vector giving the first and last bin the selectivity penalties apply over.")
        if(spec[[spec_name]][1] > spec[[spec_name]][2]) stop("bin_range must be increasing.")
      }
      out[[spec_name]] <- spec[[spec_name]]
    } # end spec_name loop

    return(out)
  }

  # a single named specification covers every fleet, an unnamed list gives each fleet its own
  per_fleet <- is.list(pen_wts) && is.null(names(pen_wts))

  if(per_fleet) {
    if(length(pen_wts) != n_fleets) stop("pen_wts is an unnamed list of length ", length(pen_wts), " but there are ", n_fleets, " fleets. Supply one specification per fleet, or a single named specification for all of them.")
    return(lapply(pen_wts, resolve_one))
  }

  return(rep(list(resolve_one(pen_wts)), n_fleets))
}

# Messages and Safe Access --------------------------------------------------

#' Append a message to the global messages list
#'
#' Concatenates its arguments into a single string and appends the result to
#' \code{messages_list} in the calling environment via \code{<<-}. Used
#' internally to accumulate validation and setup messages for deferred display.
#'
#' @param ... Character strings passed to \code{paste(..., sep = "")}.
#'
#' @return \code{NULL} invisibly. Side effect: \code{messages_list} is
#'   updated in the parent environment.
#'
#' @keywords internal
collect_message <- function(...) {
  # the setup functions open a fresh messages_list, but their helpers can be called directly, so
  # start one here rather than failing when there is none
  if(!exists("messages_list", inherits = TRUE)) messages_list <<- character(0)
  messages_list <<- c(messages_list, paste(..., sep = ""))
}

#' Safely extract a named element from a list object
#'
#' Returns the named element if it exists and is non-\code{NULL}; returns
#' \code{0} otherwise. Used to guard against missing or \code{NULL} report
#' fields when accumulating likelihood components.
#'
#' @param obj Named list, typically \code{obj$rep} from a fitted RTMB model.
#' @param name Character string. Name of the element to extract.
#'
#' @return The value of \code{obj[[name]]} if present and non-\code{NULL};
#'   \code{0} otherwise.
#'
#' @keywords internal
safe_extract <- function(obj, name) {
  if(name %in% names(obj) && !is.null(obj[[name]])) {
    return(obj[[name]])
  } else {
    return(0)
  }
}

# Parameter and Map Checks --------------------------------------------------

#' Check every parameter block against the map that indexes it
#'
#' RTMB pairs a parameter with its map by position, so the two must be the same
#' length. They come apart when a starting value is supplied at the wrong shape,
#' or when a map is built from dimensions the parameter does not have. Neither is
#' caught where it happens: the objective reads the shorter of the two past its
#' end, and RTMB reports an invalid advector from somewhere unrelated.
#'
#' @param parameters Parameter list.
#' @param mapping Map list. Entries naming a parameter that is absent are
#'   reported too, since a map with no parameter is silently ignored.
#'
#' @return \code{invisible(NULL)}. Called for its error.
#'
#' @keywords internal
check_par_map_lengths <- function(parameters, mapping) {
  if(is.null(mapping) || length(mapping) == 0) return(invisible(NULL))

  problems <- character()
  for(par_name in names(mapping)) {
    m <- mapping[[par_name]]
    if(is.null(m) || length(m) == 0) next
    if(!par_name %in% names(parameters)) {
      problems <- c(problems, sprintf("map '%s' has no parameter of that name", par_name))
      next
    }
    n_par <- length(parameters[[par_name]])
    if(length(m) != n_par)
      problems <- c(problems, sprintf("'%s' is length %d against a map of length %d",
                                      par_name, n_par, length(m)))
  }

  if(length(problems) > 0)
    stop("parameters and their maps disagree on length. This is usually a starting ",
         "value supplied at the wrong shape.\n  ", paste(problems, collapse = "\n  "))

  invisible(NULL)
}

#' Substitute a user-supplied starting value, checking its shape first
#'
#' Every \code{Setup_Mod_*} stage builds a default for each parameter and then
#' lets \code{starting_values} replace it. The replacement used to be taken as
#' given. A value of the wrong shape is not rejected by that: it is passed into
#' the objective, read position by position, and indexes past its own end
#' somewhere far from the argument that caused it. What comes back is RTMB's
#' \code{'*this' is not a valid 'advector'}, which names nothing useful.
#'
#' The default already holds the shape the model expects, so it is the
#' reference the supplied value is measured against.
#'
#' @param default The parameter as the stage built it.
#' @param starting_values The user's list of starting values.
#' @param par_name Name of the parameter.
#'
#' @return \code{starting_values[[par_name]]} when it is supplied and correctly
#'   shaped, otherwise \code{default}.
#'
#' @keywords internal
use_starting_value <- function(default, starting_values, par_name) {
  if(!par_name %in% names(starting_values)) return(default)
  supplied <- starting_values[[par_name]]

  # a default the stage has not built yet has no shape to check against
  if(is.null(default) || length(default) == 0) return(supplied)

  shape <- function(x) if(is.null(dim(x))) paste0("length ", length(x)) else
    paste(dim(x), collapse = " by ")

  # a single value where many are needed is the common slip, so the message gives the fix
  hint <- if(length(supplied) == 1 && length(default) > 1)
    paste0(" Recycle it with rep(", par_name, ", ", length(default), ") if every element takes the same value.")
  else ""

  wrong <- if(!is.null(dim(default)) && !is.null(dim(supplied)))
    !identical(as.integer(dim(supplied)), as.integer(dim(default)))
  else length(supplied) != length(default)

  if(wrong)
    stop("starting value for ", par_name, " is ", shape(supplied), " where the model expects ",
         shape(default), ".", hint)

  supplied
}

# Year and Data Extension ---------------------------------------------------

#' Extend an array along its year dimension
#'
#' Appends additional year slices to an array along a specified dimension,
#' using one of several fill strategies. Used in SPoRC to extend biological,
#' selectivity, and sample-size arrays from the conditioning period into
#' projection years before running closed-loop MSE simulations.
#'
#' @param arr Array of any dimensionality to extend.
#' @param n_years Integer. Total number of years in the extended array
#'   (i.e., the new size of dimension \code{yr_dim}). Must be greater than
#'   \code{dim(arr)[yr_dim]}.
#' @param yr_dim Integer. Index of the dimension in \code{arr} corresponding
#'   to years.
#' @param fill Character string or numeric. Fill strategy for the appended
#'   year slices:
#'   \describe{
#'     \item{\code{"zeros"}}{Fill with zeros.}
#'     \item{\code{"last"}}{Repeat the last year slice that contains at least
#'       one non-\code{NA}, non-\code{NaN} value. If no valid slice exists,
#'       fills with \code{NA}.}
#'     \item{\code{"mean"}}{Fill with the per-element mean across years,
#'       excluding zeros, \code{NA}, and \code{NaN} values. Elements with no
#'       valid values are set to zero.}
#'     \item{\code{"F_pattern"}}{Fill with zeros; signals to downstream
#'       functions (e.g., \code{\link{predict_sim_fish_iss_fmort}}) that
#'       sample sizes should be dynamically updated based on projected fishing
#'       mortality during the closed-loop simulation.}
#'     \item{Numeric scalar or array}{Fill all appended slices with the
#'       supplied constant value, recycled via \code{array()}.}
#'   }
#'
#' @return Array with the same dimensions as \code{arr} except that
#'   \code{dim(result)[yr_dim] == dim(arr)[yr_dim] + n_years}, with the fill
#'   years after the years of \code{arr}. Dim labels on \code{arr} are kept,
#'   and the added years get blank labels.
#'
#' @keywords internal
extend_years <- function(arr, n_years, yr_dim, fill = "zeros") {

  # return "array" if just NULL and don't do anything with it
  if(is.null(arr) || length(arr) == 0) return(arr)

  # fill array based on specified option
  new_dims <- dim(arr)
  new_dims[yr_dim] <- n_years
  if(fill %in% c("zeros", "F_pattern")) {
    fill_array <- array(0, dim = new_dims)
  } else if(fill == "last") {
    # Get last non-NaN year slice along yr_dim
    # First, find the last year index that contains at least some non-NaN values
    last_valid_idx <- NULL
    for(i in rev(seq_len(dim(arr)[yr_dim]))) {
      indices <- rep(list(quote(expr = )), length(dim(arr)))
      indices[[yr_dim]] <- i
      year_slice <- do.call(`[`, c(list(arr), indices, drop = FALSE))
      # check if this slice has any non-NaN values
      if(any(!is.na(year_slice) & !is.nan(year_slice))) {
        last_valid_idx <- i
        break
      }
    }
    # use NA if no valid year found
    if(is.null(last_valid_idx)) {
      fill_array <- array(NA, dim = new_dims)
    } else {
      # Get the last valid year slice
      indices <- rep(list(quote(expr = )), length(dim(arr)))
      indices[[yr_dim]] <- last_valid_idx
      last_year_slice <- do.call(`[`, c(list(arr), indices, drop = FALSE))

      # repeat slice n_years times
      fill_array <- array(0, dim = new_dims)
      for(i in 1:n_years) {
        fill_indices <- rep(list(quote(expr = )), length(dim(arr)))
        fill_indices[[yr_dim]] <- i
        fill_array <- do.call(`[<-`, c(list(fill_array), fill_indices, list(last_year_slice)))
      }
    }
  } else if(fill == "mean") {
    # get mean along the year dimension, excluding zeros and NaNs
    dims <- setdiff(seq_along(dim(arr)), yr_dim)
    # get mean excluding zeros and NaNs
    mean_slice <- apply(arr, dims, function(x) {
      valid_values <- x[!is.na(x) & !is.nan(x) & x != 0]
      if(length(valid_values) == 0) return(0) else mean(valid_values)
    })
    # extend mean_slice along year dimension, built with year last so every year gets the whole slice
    fill_array <- array(mean_slice, dim = c(dim(arr)[dims], n_years))
    fill_array <- aperm(fill_array, order(c(dims, yr_dim))) # move year back to position yr_dim
  } else if(is.numeric(fill)) {
    fill_array <- array(fill, dim = new_dims)
  }

  # join along the year dim: put years last, stack the two arrays, then put years back
  dim_order <- c(setdiff(seq_along(dim(arr)), yr_dim), yr_dim)
  arr_yr_last <- aperm(arr, dim_order)
  fill_yr_last <- aperm(fill_array, dim_order)
  extended_dims <- dim(arr)
  extended_dims[yr_dim] <- dim(arr)[yr_dim] + n_years # fitted years plus added years
  extended_arr <- array(data = c(arr_yr_last, fill_yr_last), dim = extended_dims[dim_order])
  extended_arr <- aperm(extended_arr, order(dim_order))

  # keep any dim labels, with blank labels on the added years
  if(!is.null(dimnames(arr))) {
    extended_dimnames <- dimnames(arr)
    if(!is.null(extended_dimnames[[yr_dim]])) extended_dimnames[[yr_dim]] <- c(extended_dimnames[[yr_dim]], rep("", n_years))
    dimnames(extended_arr) <- extended_dimnames
  }

  return(extended_arr)
}

#' Set data indicators to unused for specified years
#'
#' Sets \code{Use*} binary indicator arrays to \code{0} for the specified
#' years across one or more data types, and optionally removes conventional
#' tag cohorts released in those years. Used in MSE closed-loop simulations
#' and retrospective analyses to exclude future or withheld data from the
#' estimation model without modifying the underlying observation arrays.
#' Only years present in \code{data$years} are affected; out-of-range values
#' in \code{unused_years} are silently ignored.
#'
#' @param data Named list of model data as constructed by the
#'   \code{Setup_Mod_*} family of functions.
#' @param unused_years Integer vector. Year indices (relative to
#'   \code{data$years}) to mark as unused. Values not present in
#'   \code{1:length(data$years)} are dropped.
#' @param what Character vector. Data types to modify. Any combination of:
#'   \describe{
#'     \item{\code{"Catch"}}{Sets \code{UseCatch[, unused_years, , ] <- 0}.}
#'     \item{\code{"Catch_pop"}}{Sets \code{UseCatch_pop[, , unused_years, , ] <- 0}.}
#'     \item{\code{"Discard"}}{Sets \code{UseDiscard[, unused_years, , ] <- 0}.}
#'     \item{\code{"Discard_pop"}}{Sets \code{UseDiscard_pop[, , unused_years, , ] <- 0}.}
#'     \item{\code{"FishIdx"}}{Sets \code{UseFishIdx[, unused_years, , ] <- 0}.}
#'     \item{\code{"FishIdx_pop"}}{Sets \code{UseFishIdx_pop[, , unused_years, , ] <- 0}.}
#'     \item{\code{"FishAgeComps"}}{Sets \code{UseFishAgeComps[, unused_years, , ] <- 0}.}
#'     \item{\code{"FishAgeComps_pop"}}{Sets \code{UseFishAgeComps_pop[, , unused_years, , ] <- 0}.}
#'     \item{\code{"FishLenComps"}}{Sets \code{UseFishLenComps[, unused_years, , ] <- 0}.}
#'     \item{\code{"FishLenComps_pop"}}{Sets \code{UseFishLenComps_pop[, , unused_years, , ] <- 0}.}
#'     \item{\code{"FishAgeComps_discard"}}{Sets \code{UseFishAgeComps_discard[, unused_years, , ] <- 0}.}
#'     \item{\code{"FishAgeComps_discard_pop"}}{Sets \code{UseFishAgeComps_discard_pop[, , unused_years, , ] <- 0}.}
#'     \item{\code{"FishLenComps_discard"}}{Sets \code{UseFishLenComps_discard[, unused_years, , ] <- 0}.}
#'     \item{\code{"FishLenComps_discard_pop"}}{Sets \code{UseFishLenComps_discard_pop[, , unused_years, , ] <- 0}.}
#'     \item{\code{"SrvIdx"}}{Sets \code{UseSrvIdx[, unused_years, , ] <- 0}.}
#'     \item{\code{"SrvIdx_pop"}}{Sets \code{UseSrvIdx_pop[, , unused_years, , ] <- 0}.}
#'     \item{\code{"SrvAgeComps"}}{Sets \code{UseSrvAgeComps[, unused_years, , ] <- 0}.}
#'     \item{\code{"SrvAgeComps_pop"}}{Sets \code{UseSrvAgeComps_pop[, , unused_years, , ] <- 0}.}
#'     \item{\code{"SrvLenComps"}}{Sets \code{UseSrvLenComps[, unused_years, , ] <- 0}.}
#'     \item{\code{"SrvLenComps_pop"}}{Sets \code{UseSrvLenComps_pop[, , unused_years, , ] <- 0}.}
#'     \item{\code{"conv_tagging"}}{Removes tag cohorts whose release year
#'       falls in \code{unused_years} from \code{conv_tagged_fish},
#'       \code{obs_conv_tag_fish_recap}, \code{conv_tag_release_indicator},
#'       and updates \code{n_conv_tag_cohorts}. Only applied when
#'       \code{any(data$use_conv_fish_tagging == 1)}.}
#'   }
#'
#' @return The modified \code{data} list with \code{Use*} indicators set to
#'   \code{0} for \code{unused_years} and, if applicable, tagging cohorts
#'   from those years removed.
#'
#' @export set_data_indicator_unused
#' @family Utility
set_data_indicator_unused <- function(data,
                                      unused_years,
                                      what = c("Catch", "Catch_pop",
                                               "Discard", "Discard_pop",
                                               "FishIdx", "FishIdx_pop",
                                               "FishAgeComps", "FishAgeComps_pop",
                                               "FishLenComps", "FishLenComps_pop",
                                               "FishAgeComps_discard", "FishAgeComps_discard_pop",
                                               "FishLenComps_discard", "FishLenComps_discard_pop",
                                               "SrvIdx", "SrvIdx_pop",
                                               "SrvAgeComps", "SrvAgeComps_pop",
                                               "SrvLenComps", "SrvLenComps_pop",
                                               "conv_tagging")) {

  # figure out year dimensions
  data_years <- seq_along(data$years)
  unused_years <- unused_years[which(unused_years %in% data_years)]

  if(length(unused_years) > 0) {
    # set to not use
    if("Catch" %in% what) data$UseCatch[,unused_years,,] <- 0
    if("Catch_pop" %in% what) data$UseCatch_pop[,,unused_years,,] <- 0
    if("Discard" %in% what) data$UseDiscard[,unused_years,,] <- 0
    if("Discard_pop" %in% what) data$UseDiscard_pop[,,unused_years,,] <- 0
    if("FishIdx" %in% what) data$UseFishIdx[,unused_years,,] <- 0
    if("FishIdx_pop" %in% what) data$UseFishIdx_pop[,,unused_years,,] <- 0
    if("FishAgeComps" %in% what) data$UseFishAgeComps[,unused_years,,] <- 0
    if("FishAgeComps_pop" %in% what) data$UseFishAgeComps_pop[,,unused_years,,] <- 0
    if("FishLenComps" %in% what) data$UseFishLenComps[,unused_years,,] <- 0
    if("FishLenComps_pop" %in% what) data$UseFishLenComps_pop[,,unused_years,,] <- 0
    if("FishAgeComps_discard" %in% what) data$UseFishAgeComps_discard[,unused_years,,] <- 0
    if("FishAgeComps_discard_pop" %in% what) data$UseFishAgeComps_discard_pop[,,unused_years,,] <- 0
    if("FishLenComps_discard" %in% what) data$UseFishLenComps_discard[,unused_years,,] <- 0
    if("FishLenComps_discard_pop" %in% what) data$UseFishLenComps_discard_pop[,,unused_years,,] <- 0
    if("SrvIdx" %in% what) data$UseSrvIdx[,unused_years,,] <- 0
    if("SrvIdx_pop" %in% what) data$UseSrvIdx_pop[,,unused_years,,] <- 0
    if("SrvAgeComps" %in% what) data$UseSrvAgeComps[,unused_years,,] <- 0
    if("SrvAgeComps_pop" %in% what) data$UseSrvAgeComps_pop[,,unused_years,,] <- 0
    if("SrvLenComps" %in% what) data$UseSrvLenComps[,unused_years,,] <- 0
    if("SrvLenComps_pop" %in% what) data$UseSrvLenComps_pop[,,unused_years,,] <- 0

  }

  # modify tagging stuff
  if(any(data$use_conv_fish_tagging == 1) && "conv_tagging" %in% what) {
    tags_to_remove <- which(data$conv_tag_release_indicator[,2] %in% unused_years)
    if(length(tags_to_remove) > 0) {
      data$conv_tagged_fish <- data$conv_tagged_fish[-tags_to_remove,,,,drop = FALSE]
      data$obs_conv_tag_fish_recap <- data$obs_conv_tag_fish_recap[,,-tags_to_remove,,,,,,drop = FALSE]
      data$conv_tag_release_indicator <- data$conv_tag_release_indicator[-tags_to_remove,,drop = FALSE]
      data$n_conv_tag_cohorts <- nrow(data$conv_tag_release_indicator)
    }
  }

  return(data)
}

# Option Parsing ------------------------------------------------------------

#' Convert character or numeric input to numeric codes
#'
#' Maps a character vector to integer codes via a named lookup, or passes
#' numeric input through unchanged. Character arrays and matrices are converted
#' element-wise and keep their original dimensions. Unrecognized character
#' values raise an informative error listing both the invalid inputs and the
#' valid options.
#'
#' @param x Character vector, numeric vector, or array to convert.
#' @param lookup Named list (or named atomic vector) mapping valid character
#'   strings to numeric codes (e.g., \code{list("none" = 999, "multinomial" = 0)}).
#'
#' @return Numeric vector or array of the same shape as \code{x}, without names.
#'
#' @keywords internal
convert_to_numeric <- function(x, lookup) {

  # Return numeric if already numeric
  if(is.numeric(x)) {
    return(x)
  }

  # if character, validate against the lookup names and convert. matching on names is required
  # because subsetting a list by a missing name gives a one-element list of NULL, not NA
  if(is.character(x)) {
    idx <- match(x, names(lookup))
    if(any(is.na(idx))) {
      invalid <- unique(x[is.na(idx)])
      stop("Invalid character input: ", paste(invalid, collapse = ", "),
           "\nValid options: ", paste(names(lookup), collapse = ", "))
    }
    result <- unlist(lookup[idx], use.names = FALSE)
    # arrays/matrices keep their shape
    if(is.array(x)) result <- array(result, dim = dim(x), dimnames = dimnames(x))
    return(result)
  }

  stop("Input must be numeric or character")
}

#' Convert integer codes to option names
#'
#' Lets an option that is checked by name also take its integer code. Anything
#' that is not a number is returned as given. A code shared by two names, such as
#' \code{1} for \code{"iid"} and \code{"dsem"}, returns the first name.
#'
#' @param x Option value: names, integer codes, or \code{NULL}.
#' @param lookup Named vector or list of codes, e.g.
#'   \code{c(none = 0, vb_schnute = 1, richards = 2)}.
#' @param option_name Character. Option name used in the error message.
#'
#' @return \code{x} as option names, keeping its names and dims.
#'
#' @keywords internal
convert_to_name <- function(x, lookup, option_name) {

  # names are left for the option's own checks
  if(!is.numeric(x)) return(x)

  option_names <- names(lookup) # get names
  option_codes <- unlist(lookup, use.names = FALSE) # get integeters

  # stop on a code that is not an option
  name_position <- match(x, option_codes) # first name with each code
  bad_codes <- unique(x[is.na(name_position) & !is.na(x)]) # NA stays NA
  if(length(bad_codes) > 0) stop(option_name, " was given code ", paste(bad_codes, collapse = ", "), ". Options are: ", paste0(option_names, " = ", option_codes, collapse = ", "))

  # swap each code for its name, keeping parameter names and array dims
  x_names <- option_names[name_position]
  names(x_names) <- names(x)
  if(is.array(x)) x_names <- array(x_names, dim = dim(x), dimnames = dimnames(x))

  return(x_names)
} # end function

#' Build a per-fleet bin-selection array
#'
#' Turns a per-fleet specification of which bins are used into the
#' \code{[bin, fleet]} array of 0/1 weights the objective function reads. Shared
#' by the ages that contribute to an index (\code{fish_idx_ages},
#' \code{srv_idx_ages}) and by the observed bins a composition is fitted over
#' (the \code{*_bins} arguments), so both spellings behave identically. Accepts a
#' list with one element per fleet, where each element is a vector of bin indices
#' or \code{NULL} for all bins, or an array already in \code{[bin, fleet]} form.
#'
#' @param idx_bins List, array, or \code{NULL}. Per-fleet bin selection.
#' @param n_bins Integer. Number of bins the selection indexes into: model ages
#'   for the index arguments, observed composition bins for the \code{*_bins}
#'   arguments.
#' @param n_fleets Integer. Number of fleets.
#' @param what Character. Name used in error messages.
#'
#' @return Array \code{[n_bins x n_fleets]} of 0/1 weights.
#'
#' @keywords internal
parse_bin_subset <- function(idx_bins, n_bins, n_fleets, what) {

  if(length(n_bins) != 1 || is.na(n_bins) || n_bins < 1) {
    stop(what, ": could not work out how many bins to index into. This is an internal error, not something the argument caused.")
  }
  if(is.null(idx_bins)) return(array(1, dim = c(n_bins, n_fleets)))

  if(is.list(idx_bins)) {
    if(length(idx_bins) != n_fleets) stop(what, " is a list of length ", length(idx_bins), " but there are ", n_fleets, " fleets.")
    out <- array(1, dim = c(n_bins, n_fleets))
    for(f in seq_len(n_fleets)) {
      if(is.null(idx_bins[[f]])) next
      bins_f <- idx_bins[[f]]
      if(!all(bins_f %in% seq_len(n_bins))) stop(what, " for fleet ", f, " refers to bins outside 1:", n_bins, ".")
      out[,f] <- 0
      out[bins_f,f] <- 1
    } # end f loop
    if(any(colSums(out) == 0)) stop(what, " leaves at least one fleet with no bins at all.")
    return(out)
  }

  if(!is.null(dim(idx_bins)) && length(dim(idx_bins)) == 2 && !all(dim(idx_bins) == c(n_bins, n_fleets))) {
    stop(what, " is ", paste(dim(idx_bins), collapse = " x "), " but must be ", n_bins, " x ", n_fleets,
         " (bins down the rows, fleets across the columns).")
  }
  if(length(idx_bins) != n_bins * n_fleets) stop(what, " must have ", n_bins, " x ", n_fleets, " elements when supplied as an array.")
  out <- array(as.numeric(idx_bins), dim = c(n_bins, n_fleets))
  if(any(!out %in% c(0, 1))) stop(what, " must contain only 0 and 1.")
  if(any(colSums(out) == 0)) stop(what, " leaves at least one fleet with no bins at all.")
  return(out)
}

#' Validate fixed index covariance matrices for a multivariate normal likelihood
#'
#' Checks each supplied covariance once at setup and returns it ready for
#' \code{\link[RTMB]{dmvnorm}}. Each matrix must be square with one row per
#' observation the fleet actually fits, ordered the way the observations appear
#' when scanning the fleet's use flags in array order (region varies fastest,
#' then year, then season).
#'
#' The checks are not decorative. \code{RTMB::dmvnorm} reads only the lower
#' triangle without verifying symmetry, and returns \code{NaN} silently when the
#' covariance is not positive definite, so either mistake would otherwise
#' surface as an unexplained \code{NaN} objective rather than a setup error.
#'
#' @param cov_list List with one element per fleet, each either a covariance
#'   matrix or \code{NULL}, or \code{NULL} for no matrices at all.
#' @param like_type_vals Integer vector of index likelihood codes; only fleets
#'   coded \code{2} require a matrix.
#' @param use_arr Array \code{[region, year, season, fleet]} of use flags.
#' @param n_fleets Integer. Number of fleets.
#' @param what Character. Name used in error messages.
#'
#' @return List with one element per fleet, holding the validated covariance
#'   matrix for fleets using the multivariate normal and \code{NULL} otherwise.
#'
#' @keywords internal
parse_idx_cov <- function(cov_list, like_type_vals, use_arr, n_fleets, what) {

  out <- vector("list", n_fleets)

  for(f in seq_len(n_fleets)) {
    if(like_type_vals[f] != 2) next

    if(is.null(cov_list) || is.null(cov_list[[f]])) stop(what, " must supply a covariance matrix for fleet ", f, ", which uses a multivariate normal index likelihood.")

    cov_f <- as.matrix(cov_list[[f]])
    n_obs <- sum(array(use_arr[,,,f], dim = dim(use_arr)[1:3]) == 1)

    if(nrow(cov_f) != ncol(cov_f)) stop(what, " for fleet ", f, " is not square.")
    if(nrow(cov_f) != n_obs) stop(what, " for fleet ", f, " is ", nrow(cov_f), " x ", ncol(cov_f), " but that fleet fits ", n_obs, " observations.")
    if(!isTRUE(all.equal(cov_f, t(cov_f), check.attributes = FALSE))) stop(what, " for fleet ", f, " is not symmetric. Only its lower triangle would be used.")

    tryCatch(chol(cov_f), error = function(e) stop(what, " for fleet ", f, " is not positive definite."))
    dimnames(cov_f) <- NULL
    out[[f]] <- cov_f

  } # end f loop

  return(out)
}

# Selectivity Validation and Setup ------------------------------------------

#' Validate a selectivity fixed-effect centering penalty table
#'
#' Checks the table consumed by \code{\link{get_selex_fixed_penalty}} and
#' normalizes its \code{par} column to a list of integer vectors, so a row may
#' name either one parameter or a whole set.
#'
#' @param selex_penalty Data frame with columns \code{region}, \code{fleet},
#'   \code{block}, \code{sex}, \code{par}, and \code{wt}, or \code{NULL}.
#' @param use_flag Integer (0/1). When \code{0} the table is returned unchanged
#'   and never validated, matching how the prior tables are guarded.
#' @param what Character. Name used in error messages.
#'
#' @return The validated table with \code{par} as a list column, or the input
#'   unchanged when \code{use_flag} is \code{0}.
#'
#' @keywords internal
validate_selex_penalty <- function(selex_penalty, use_flag, what) {

  if(is.null(use_flag) || use_flag != 1) return(selex_penalty)
  if(is.null(selex_penalty)) stop(what, " is NULL but its Use_ flag is 1. Please provide a penalty table.")

  required_cols <- c("region", "fleet", "block", "sex", "par", "wt")
  missing_cols <- setdiff(required_cols, names(selex_penalty))
  if(length(missing_cols) > 0) stop(what, " is missing required columns: ", paste(missing_cols, collapse = ", "))

  if(!is.list(selex_penalty$par)) selex_penalty$par <- as.list(selex_penalty$par)
  if(any(!is.finite(selex_penalty$wt)) || any(selex_penalty$wt < 0)) stop(what, "$wt must be finite and non-negative.")
  if(any(lengths(selex_penalty$par) == 0)) stop(what, "$par names an empty set of parameters in at least one row.")

  return(selex_penalty)
}

#' Validate the type column of a selectivity prior table
#'
#' Checks the optional \code{type} column consumed by
#' \code{\link{get_selex_prior}}. A table without the column is all
#' \code{"par"} rows (the original behavior) and passes untouched.
#' \code{"value"} rows are range-checked here because their \code{par} column
#' indexes the selectivity grid rather than the parameter vector, and their
#' \code{block} must exist in the fleet's block map to resolve to a year.
#'
#' @param selex_prior Data frame with columns \code{region}, \code{fleet},
#'   \code{block}, \code{sex}, \code{par}, \code{mu}, \code{sd}, and optionally
#'   \code{type}, or \code{NULL}.
#' @param use_flag Integer (0/1). When \code{0} the table is returned unchanged
#'   and never validated, matching how the prior tables are guarded.
#' @param what Character. Name used in error messages.
#' @param sel_blocks Integer array \code{[region, year, fleet]} mapping model
#'   years to selectivity blocks.
#' @param n_bins Integer. Size of the grid the data source's selectivity is
#'   parameterized on (ages or lengths per its selectivity type).
#'
#' @return The validated table, or the input unchanged when \code{use_flag} is
#'   \code{0}.
#'
#' @keywords internal
validate_selex_prior_types <- function(selex_prior, use_flag, what, sel_blocks, n_bins) {

  if(is.null(use_flag) || use_flag != 1) return(selex_prior)
  if(is.null(selex_prior$type)) return(selex_prior)

  if(any(!selex_prior$type %in% c("par", "par_normal", "value"))) stop(what, "$type must be 'par', 'par_normal' or 'value'.")

  # a normal prior on the natural scale needs a positive sd, and its mean may be zero or negative
  nat <- selex_prior$type == "par_normal"
  if(any(!is.finite(selex_prior$sd[nat])) || any(selex_prior$sd[nat] <= 0)) stop(what, "$sd must be finite and positive on rows with type = 'par_normal'.")

  val <- selex_prior$type == "value"
  if(any(!selex_prior$par[val] %in% 1:n_bins)) stop(what, "$par must index the selectivity grid (1:", n_bins, " for this data source's selectivity type) on rows with type = 'value'.")
  if(any(!is.finite(selex_prior$sd[val])) || any(selex_prior$sd[val] <= 0)) stop(what, "$sd must be finite and positive on rows with type = 'value'.")
  for(i in which(val)) {
    if(!selex_prior$block[i] %in% sel_blocks[selex_prior$region[i], , selex_prior$fleet[i]])
      stop(what, "$block does not exist in the block map for region ", selex_prior$region[i], ", fleet ", selex_prior$fleet[i], " on a row with type = 'value'.")
  } # end i loop

  return(selex_prior)
}

#' Build the selectivity standardization window
#'
#' Records which bins the mean-one standardization averages over for each fleet.
#' Every bin is the default; a fleet whose catchability is defined against only
#' part of the bin range standardizes over that part instead.
#'
#' @param input_list Input list to append to
#' @param sel_norm_bins List with one element per fleet, or NULL for every bin
#' @param prefix One of "fish", "ret" or "srv"
#' @param n_fleets Number of fleets
#' @param bins Number of bins
#' @keywords internal
setup_sel_norm_bins <- function(input_list, sel_norm_bins, prefix, n_fleets, bins) {

  bins_arg <- paste0(prefix, "_sel_norm_bins")

  # 0/1 array of which bins each fleet standardizes over; all ones is every bin
  arr <- array(1, dim = c(bins, n_fleets))
  if(!is.null(sel_norm_bins)) {
    if(!is.list(sel_norm_bins) || length(sel_norm_bins) != n_fleets) stop(bins_arg, " must be a list with one element per fleet (use NULL for a fleet standardizing over every bin).")
    for(f in seq_len(n_fleets)) {
      if(is.null(sel_norm_bins[[f]])) next
      if(!all(sel_norm_bins[[f]] %in% seq_len(bins))) stop(bins_arg, " for fleet ", f, " refers to bins outside 1:", bins)
      if(length(sel_norm_bins[[f]]) == 0) stop(bins_arg, " for fleet ", f, " is empty; a standardization needs at least one bin.")
      arr[, f] <- 0
      arr[sel_norm_bins[[f]], f] <- 1
    } # end f loop
  }

  input_list$data[[bins_arg]] <- arr
  return(input_list)
}

#' Set up bin-override selectivity deviations for one selectivity data source
#'
#' Creates the bin-override deviation parameter array, its factor map, and its
#' process-error hyperparameters, and records which bins each fleet overrides.
#' Bins named here take a free annual selectivity value in place of the one the
#' fleet's functional form gives, so an otherwise parametric curve can have a
#' few freely estimated bins.
#'
#' @param input_list Named list with \code{$data}, \code{$par}, and \code{$map}.
#' @param bin_dev_bins List with one element per fleet, each a vector of bins to
#'   override or \code{NULL} for none, or \code{NULL} for no overrides anywhere.
#' @param pe_model Character vector \code{[n_fleets]} giving the process-error
#'   structure of the override deviations: \code{"none"}, \code{"iid"}, or
#'   \code{"rw"}.
#' @param prefix One of \code{"fish"}, \code{"ret"}, \code{"srv"}.
#' @param n_fleets Integer. Number of fleets in this data source.
#' @param bins Integer. Number of age or length bins.
#' @param starting_values Named list of user-supplied starting values.
#'
#' @return \code{input_list} with the parameter, map, and data entries added.
#'
#' @keywords internal
setup_sel_bin_devs <- function(input_list, bin_dev_bins, pe_model, prefix, n_fleets, bins, starting_values = list()) {

  dev_par_name <- paste0("ln_", prefix, "sel_bin_devs")
  pe_par_name <- paste0(prefix, "sel_bin_devs_pe_pars")
  dev_bins_field <- paste0(prefix, "_sel_bin_dev_bins")
  cont_tv_field <- paste0("cont_tv_", prefix, "sel_bin_devs")

  n_yrs_dev <- length(input_list$data$years) + input_list$data$n_proj_yrs_devs

  if(!all(pe_model %in% c("none", "iid", "rw"))) stop(cont_tv_field, " must be one of none, iid, or rw")
  if(length(pe_model) != n_fleets) stop(cont_tv_field, " is not length ", n_fleets)
  pe_vals <- convert_to_numeric(pe_model, list(none = 0, iid = 1, rw = 2))

  # 0/1 array of which bins each fleet overrides; no overrides is all zeros
  bins_arr <- array(0, dim = c(bins, n_fleets))
  if(!is.null(bin_dev_bins)) {
    if(!is.list(bin_dev_bins) || length(bin_dev_bins) != n_fleets) stop(dev_bins_field, " must be a list with one element per fleet (use NULL for a fleet with no overrides).")
    for(f in seq_len(n_fleets)) {
      if(is.null(bin_dev_bins[[f]])) next
      if(!all(bin_dev_bins[[f]] %in% seq_len(bins))) stop(dev_bins_field, " for fleet ", f, " refers to bins outside 1:", bins)
      bins_arr[bin_dev_bins[[f]], f] <- 1
    } # end f loop
  }

  if(dev_par_name %in% names(starting_values)) input_list$par[[dev_par_name]] <- starting_values[[dev_par_name]]
  else input_list$par[[dev_par_name]] <- array(0, dim = c(input_list$data$n_regions, n_yrs_dev, bins, input_list$data$n_sexes, n_fleets))

  if(pe_par_name %in% names(starting_values)) input_list$par[[pe_par_name]] <- starting_values[[pe_par_name]]
  else input_list$par[[pe_par_name]] <- array(0, dim = c(input_list$data$n_regions, bins, input_list$data$n_sexes, n_fleets))

  # only the named bins are estimated. the rest stay at zero and never reach the selectivity curve
  map_dev <- array(NA, dim = dim(input_list$par[[dev_par_name]]))
  counter <- 1
  for(f in seq_len(n_fleets)) {
    for(r in seq_len(input_list$data$n_regions)) {
      for(s in seq_len(input_list$data$n_sexes)) {
        for(b in which(bins_arr[,f] == 1)) {
          map_dev[r, 1:n_yrs_dev, b, s, f] <- counter:(counter + n_yrs_dev - 1)
          counter <- counter + n_yrs_dev
        } # end b loop
      } # end s loop
    } # end r loop
  } # end f loop
  input_list$map[[dev_par_name]] <- factor(map_dev)

  # A process-error hyperparameter only exists where the deviations are both
  # estimated and given a structure to be penalized against.
  map_pe <- array(NA, dim = dim(input_list$par[[pe_par_name]]))
  counter <- 1
  for(f in seq_len(n_fleets)) {
    if(pe_vals[f] == 0) next
    for(r in seq_len(input_list$data$n_regions)) {
      for(s in seq_len(input_list$data$n_sexes)) {
        for(b in which(bins_arr[,f] == 1)) {
          map_pe[r, b, s, f] <- counter
          counter <- counter + 1
        } # end b loop
      } # end s loop
    } # end r loop
  } # end f loop
  input_list$map[[pe_par_name]] <- factor(map_pe)

  input_list$data[[dev_bins_field]] <- bins_arr
  input_list$data[[cont_tv_field]] <- pe_vals
  input_list$data[[paste0("map_", dev_par_name)]] <- map_dev

  return(input_list)
}

#' Sensible starting values for the double normal's peak
#'
#' The double normal holds the bin at which its plateau begins on the bin
#' scale, so a parameter left at zero puts the peak at bin zero. Where the first
#' bin is itself zero the ascending limb has no extent, its rescaling divides by
#' zero, and the curve comes back as \code{NaN}. A starting value in the middle
#' of the bin range gives a curve.
#'
#' Only a sex whose slot holds a peak is seeded. Under a par sex offset the
#' slots of every sex beyond the first hold offsets on the first sex's
#' parameters, where zero is the right starting value and the middle of the bin
#' range would shift that sex's curve by half the bin range.
#'
#' @param pars Array \code{[region, par, block, sex, fleet]} of fixed-effect
#'   selectivity parameters.
#' @param sel_model_arr Integer array \code{[region, year, fleet]} of functional
#'   forms.
#' @param bin_vec Numeric vector of the bins selectivity is evaluated over.
#' @param sex_offset Character vector \code{[n_fleets]} of sex-offset
#'   specifications, used to tell a peak from an offset.
#'
#' @return \code{pars} with the peak slot of every double normal fleet set to
#'   the middle of the bin range, for the sexes that have a peak there.
#'
#' @keywords internal
seed_dbnrml_peak <- function(pars, sel_model_arr, bin_vec, sex_offset = NULL) {
  if(!any(sel_model_arr == 4, na.rm = TRUE)) return(pars)
  mid <- min(bin_vec) + 0.5 * (max(bin_vec) - min(bin_vec))
  n_fleets <- dim(pars)[5]
  if(is.null(sex_offset)) sex_offset <- rep("none", n_fleets)
  for(f in seq_len(n_fleets)) {
    if(!any(sel_model_arr[,,f] == 4, na.rm = TRUE)) next
    # under a par offset only the first sex's slot is a peak; the rest are
    # offsets on it and belong at zero
    sexes <- if(sex_offset[f] %in% c("par", "par_scale", "par_apical")) 1 else seq_len(dim(pars)[4])
    pars[,1,,sexes,f] <- mid
  } # end f loop
  pars
} # end seed_dbnrml_peak

#' Validate the raw double normal limb flags
#'
#' @param x \code{NULL} or a 0/1 matrix \code{[n_fleets x 2]}.
#' @param n_fleets Number of fleets.
#' @param what Argument name for messages.
#'
#' @return An integer matrix \code{[n_fleets x 2]}, all zero for \code{NULL}.
#'
#' @keywords internal
setup_dbnrml_raw <- function(x, n_fleets, what) {
  if(is.null(x)) return(array(0, dim = c(n_fleets, 2)))
  x <- array(as.numeric(x), dim = c(n_fleets, 2))
  if(!all(x %in% c(0, 1))) stop(what, " must hold 0/1 values")
  x
}

#' Set up sex offsets on selectivity for one selectivity data source
#'
#' Parses the per-fleet sex-offset specification, stores the model flags, and
#' creates the curve scale-offset parameters with their factor map. Under a
#' \code{"par"} offset the sexes beyond the first store additive offsets on the
#' first sex's transformed-scale fixed-effect parameters, which needs no new
#' parameters, only the flag. Under a \code{"scale"} offset each sex beyond the
#' first has a constant log-scale offset on its whole realized curve,
#' estimated per region and block.
#'
#' @param input_list Named list with \code{$data}, \code{$par}, and \code{$map}.
#' @param sex_offset Character vector \code{[n_fleets]}: \code{"none"},
#'   \code{"par"}, \code{"scale"}, \code{"par_scale"}, \code{"apical"}, or
#'   \code{"par_apical"}.
#' @param prefix One of \code{"fish"}, \code{"ret"}, or \code{"srv"}.
#' @param n_fleets Integer. Number of fleets in this data source.
#' @param fleet_label Character used in messages.
#' @param sel_model_arr Integer array \code{[region, year, fleet]} of functional
#'   forms, used to refuse a scale offset on forms whose standardization would
#'   cancel it (non-parametric forms 5 and 9).
#' @param cont_tv_mat Integer matrix \code{[region, fleet]} of continuous
#'   time-varying structures, used to refuse a scale offset under the
#'   semi-parametric structures (3-5) for the same reason.
#' @param max_blks Integer. Maximum number of selectivity blocks, sizing the
#'   scale parameter array.
#' @param sel_blocks Integer array \code{[region, year, fleet]} of selectivity
#'   block indices, so a scale offset is only estimated for the blocks a fleet
#'   actually has (the array is padded to \code{max_blks}).
#' @param fixed_spec Character vector \code{[n_fleets]} of fixed-parameter
#'   sharing specifications, or \code{NULL}. A \code{"par"} offset reads the
#'   later sexes' slots as offsets on the first sex's, so a specification that
#'   shares those slots across sexes (\code{"est_shared_s"},
#'   \code{"est_shared_r_s"}) would silently double the first sex's
#'   parameters and is refused.
#' @param starting_values Named list of user-supplied starting values.
#'
#' @return \code{input_list} with the flags, scale parameters, and map added.
#'
#' @keywords internal
setup_sel_sex_offset <- function(
  input_list,
  sex_offset,
  prefix,
  n_fleets,
  fleet_label,
  sel_model_arr,
  cont_tv_mat,
  max_blks,
  sel_blocks = NULL,
  fixed_spec = NULL,
  starting_values = list()
) {

  sex_scale_par_name <- paste0("ln_", prefix, "sel_sex_scale")
  sex_par_offset_field <- paste0(prefix, "sel_sex_par_offset")
  sex_scale_offset_field <- paste0(prefix, "sel_sex_scale_offset")
  sex_apical_offset_field <- paste0(prefix, "sel_sex_apical_offset")

  if(length(sex_offset) != n_fleets) stop(prefix, "_sel_sex_offset is not length ", n_fleets)
  valid <- c("none", "par", "scale", "par_scale", "apical", "par_apical")
  if(!all(sex_offset %in% valid)) stop(prefix, "_sel_sex_offset must be one of ", paste(valid, collapse = ", "))
  if(input_list$data$n_sexes == 1 && any(sex_offset != "none")) stop(prefix, "_sel_sex_offset links sexes, so it requires n_sexes > 1")

  par_flag <- as.numeric(sex_offset %in% c("par", "par_scale", "par_apical"))
  scale_flag <- as.numeric(sex_offset %in% c("scale", "par_scale"))
  apical_flag <- as.numeric(sex_offset %in% c("apical", "par_apical"))

  # the apical offset is the height the double normal builds its limbs up to,
  # so it has no meaning for any other functional form
  for(f in seq_len(n_fleets)) {
    if(apical_flag[f] == 0) next
    if(any(sel_model_arr[,,f] != 4)) stop(prefix, "_sel_sex_offset for ", fleet_label, " ", f, " requests an apical offset, which is the height the double normal builds its limbs up to. That fleet is not on the double normal. Use the scale offset, which multiplies whatever curve the form returns.")
  } # end f loop

  # under a par offset the later sexes hold offsets, so sharing those slots across sexes would turn
  # them into the first sex's parameters
  if(!is.null(fixed_spec)) for(f in seq_len(n_fleets)) {
    if(par_flag[f] == 1 && fixed_spec[f] %in% c("est_shared_s", "est_shared_r_s"))
      stop(prefix, "_sel_sex_offset for ", fleet_label, " ", f, " requests a par offset, but its fixed-parameter specification shares the sex slots, which would read the first sex's parameters as their own offsets. Use est_all or est_shared_r with a par offset.")
  } # end f loop

  # a constant multiplier on the curve cancels out when the non-parametric and semi-parametric
  # forms standardize the curve to a mean of one
  for(f in seq_len(n_fleets)) {
    if(scale_flag[f] == 0) next
    if(any(sel_model_arr[,,f] %in% c(5, 9))) stop(prefix, "_sel_sex_offset for ", fleet_label, " ", f, " requests a scale offset, but its non-parametric form is mean-standardized, which cancels a constant multiplier. Use the par offset instead.")
    if(any(cont_tv_mat[,f] %in% 3:5)) stop(prefix, "_sel_sex_offset for ", fleet_label, " ", f, " requests a scale offset, but its semi-parametric time variation is mean-standardized, which cancels a constant multiplier. Use the par offset instead.")
  } # end f loop

  if(sex_scale_par_name %in% names(starting_values)) input_list$par[[sex_scale_par_name]] <- starting_values[[sex_scale_par_name]]
  else input_list$par[[sex_scale_par_name]] <- array(0, dim = c(input_list$data$n_regions, max_blks, input_list$data$n_sexes, n_fleets))

  # The first sex is the reference and never has a scale or apical offset, and a
  # fleet only has one for the blocks it actually has
  map_scale <- array(NA, dim = dim(input_list$par[[sex_scale_par_name]]))
  counter <- 1
  for(f in seq_len(n_fleets)) {
    if(scale_flag[f] == 0 && apical_flag[f] == 0) next
    for(r in seq_len(input_list$data$n_regions)) {
      n_blks_rf <- if(is.null(sel_blocks)) max_blks else length(unique(sel_blocks[r,,f]))
      for(b in seq_len(n_blks_rf)) {
        for(s in seq_len(input_list$data$n_sexes)[-1]) {
          map_scale[r, b, s, f] <- counter
          counter <- counter + 1
        } # end s loop
      } # end b loop
    } # end r loop
  } # end f loop
  input_list$map[[sex_scale_par_name]] <- factor(map_scale)

  input_list$data[[sex_par_offset_field]] <- par_flag
  input_list$data[[sex_scale_offset_field]] <- scale_flag
  input_list$data[[sex_apical_offset_field]] <- apical_flag
  for(f in seq_len(n_fleets)) if(sex_offset[f] != "none") collect_message("Selectivity sex offset for ", fleet_label, " ", f, " is: ", sex_offset[f])

  return(input_list)
}

#' Assign a value to every region x year cell of one fleet belonging to a selectivity block
#'
#' Selectivity block arrays are \code{[region, year, fleet]}, so one fleet's
#' slice is a region by year matrix. \code{which(slice == block)} on it counts
#' down the columns, giving positions in \code{1:(n_regions * n_years)} rather
#' than years. Used as a year subscript those are wrong whenever there is more
#' than one region: either the subscript is out of bounds, or, when the block
#' is early enough that the positions stay below \code{n_years}, the wrong
#' years are written with no error at all. With three regions and 35 years, a
#' block covering years 1-5 writes years 1-15. With one region the position
#' equals the year, which is why this only shows up in spatial models.
#'
#' Indexing with the logical matrix directly is correct in both cases, and stays correct if
#' blocks are ever allowed to differ between regions.
#'
#' @param arr Array \code{[region, year, fleet]} to write into.
#' @param blocks_arr Block array \code{[region, year, fleet]}, same first three dims as \code{arr}.
#' @param fleet Fleet index.
#' @param block Block value to match.
#' @param value Scalar to assign to the matching cells.
#' @return \code{arr} with the matching cells of \code{fleet} set to \code{value}.
#' @keywords internal
assign_sel_block <- function(arr, blocks_arr, fleet, block, value) {
  slice <- arr[, , fleet]
  slice[blocks_arr[, , fleet] == block] <- value
  arr[, , fleet] <- slice
  arr
}


#' Expand a fleet-specific ageing error specification to its full array
#'
#' Ageing error is a property of the sampling program, so a fishery that ages
#' its catch from otoliths and a survey that reads scales do not misclassify the
#' same way. \code{AgeingError_fish} and \code{AgeingError_srv} let each fleet
#' have its own matrix, defaulting to the shared \code{AgeingError} so a model
#' written before they existed behaves exactly as it did.
#'
#' Every fleet must land on the same observed age bins, because the observed
#' composition arrays have a single age dimension shared across fleets.
#'
#' @param x \code{NULL}, a 3D array \code{[n_ages x n_obs_ages x n_fleets]} for a
#'   time-invariant fleet-specific matrix, or a 4D array
#'   \code{[n_years x n_ages x n_obs_ages x n_fleets]} for a time-varying one.
#' @param shared The shared \code{[n_years x n_ages x n_obs_ages]} array to fall
#'   back on, already expanded over years.
#' @param n_fleets Integer. Number of fleets.
#' @param what Character. Argument name, used in messages and errors.
#'
#' @return Array \code{[n_years x n_ages x n_obs_ages x n_fleets]}.
#' @keywords internal
expand_fleet_ageing_error <- function(x, shared, n_fleets, what) {
  n_years <- dim(shared)[1]
  n_ages <- dim(shared)[2]
  n_obs_ages <- dim(shared)[3]
  out <- array(0, dim = c(n_years, n_ages, n_obs_ages, n_fleets))

  if(is.null(x)) {   # no fleet-specific matrices, so every fleet reads the shared one
    for(f in seq_len(n_fleets)) out[,,,f] <- shared
    return(out)
  }

  d <- dim(x)
  if(length(d) == 3) {          # time-invariant, fleet-specific
    if(d[3] != n_fleets) stop(what, " has ", d[3], " fleets but the model has ", n_fleets, ".")
    if(d[1] != n_ages || d[2] != n_obs_ages) {
      stop(what, " slices must be ", n_ages, " model ages by ", n_obs_ages, " observed ages, matching AgeingError, but are ", d[1], " by ", d[2], ".")
    }
    for(f in seq_len(n_fleets)) {
      check_bin_map(x[,,f], n_ages, paste0(what, " fleet ", f), strict = FALSE, tol = 0.05)
      for(i in seq_len(n_years)) out[i,,,f] <- x[,,f]
    } # end f loop
    collect_message(what, " is fleet specific and time invariant")
    return(out)
  }

  if(length(d) == 4) {          # time-varying, fleet-specific
    if(d[4] != n_fleets) stop(what, " has ", d[4], " fleets but the model has ", n_fleets, ".")
    if(d[1] != n_years) stop(what, " has ", d[1], " years but the model has ", n_years, ".")
    if(d[2] != n_ages || d[3] != n_obs_ages) {
      stop(what, " slices must be ", n_ages, " model ages by ", n_obs_ages, " observed ages, matching AgeingError, but are ", d[2], " by ", d[3], ".")
    }
    for(f in seq_len(n_fleets)) for(i in seq_len(n_years)) check_bin_map(x[i,,,f], n_ages, paste0(what, " fleet ", f, " year ", i), strict = FALSE, tol = 0.05)
    collect_message(what, " is fleet specific and time varying")
    return(array(as.numeric(x), dim = c(n_years, n_ages, n_obs_ages, n_fleets)))
  }

  stop(what, " must be NULL, a 3D array [n_ages x n_obs_ages x n_fleets], or a 4D array [n_years x n_ages x n_obs_ages x n_fleets].")
}

#' Read a fitted model's fleet-specific ageing error, falling back on the shared one
#'
#' The post-fit diagnostics have to reproduce the expected compositions the
#' likelihood built, which means reading the same ageing error the objective
#' read. Models fitted before \code{AgeingError_fish} and \code{AgeingError_srv}
#' existed have only the shared matrix, so it is replicated across the fleets
#' and the diagnostics come out exactly as they did.
#'
#' @param data Data list from the fitted model.
#' @param shared The shared \code{[n_years x n_ages x n_obs_ages]} array.
#' @param which Either \code{"fish"} or \code{"srv"}.
#'
#' @return Array \code{[n_years x n_ages x n_obs_ages x n_fleets]}.
#' @keywords internal
fleet_ageing_error <- function(data, shared, which) {
  ae_name <- paste0("AgeingError_", which)
  n_fleets <- if(which == "srv") data$n_srv_fleets else data$n_fish_fleets
  if(!is.null(data[[ae_name]])) return(data[[ae_name]])
  out <- array(0, dim = c(dim(shared), n_fleets))
  for(f in seq_len(n_fleets)) out[,,,f] <- shared
  return(out)
}

#' An unused at-age input moved onto the observed ages
#'
#' Fits made before the at-age data sources sat on the observed ages hold their
#' unused ones on the model ages. Nothing is observed there, so a placeholder
#' on the observed ages replaces it. A data source the fit does observe is
#' returned unchanged, for the shape checks.
#'
#' @param x The array, or \code{NULL}.
#' @param used Logical. \code{TRUE} when the fitted model observes this data source.
#' @param age_dim Integer. Position of the age dim in \code{x}.
#' @param n_obs_ages Integer. Number of observed ages the operating model draws on.
#' @param fill Value the placeholder holds.
#'
#' @return \code{x}, or an array of \code{fill} shaped like \code{x} but on \code{n_obs_ages} ages.
#' @keywords internal
unused_at_age_on_obs_ages <- function(x, used, age_dim, n_obs_ages, fill = 0) {
  d <- dim(x)
  if(is.null(d) || used || d[age_dim] == n_obs_ages) return(x)
  d[age_dim] <- n_obs_ages
  return(array(fill, dim = d))
}

#' The correlation an operating model draws one at-age data source's residuals under
#'
#' Stores the form and the unconstrained correlations under the names the
#' estimation model holds them, so a fit's values pass straight through and both
#' sides read them through \code{rho_trans} and \code{build_us_corr}.
#'
#' @param sim_list Simulation list with \code{n_regions}, \code{n_sexes} and
#'   \code{n_obs_ages}.
#' @param tag \code{"catch"}, \code{"discard"} or \code{"srv_idx"}.
#' @param corr Form per fleet, \code{"iid"}, \code{"1dar1"}, \code{"us"} or
#'   \code{"2dar1"}, or their codes 0 to 3. \code{NULL} is \code{"iid"}.
#' @param rho,rho_year Unconstrained correlations across ages and across years,
#'   \code{[n_regions, n_sexes, n_fleets]}, or \code{NULL} for zero.
#' @param us_pars Unconstrained unstructured correlation parameters, pair by
#'   region by sex by fleet, or \code{NULL} for zero.
#' @param n_fleets Number of fleets of this data source.
#' @param pop Logical. \code{TRUE} for a population-specific data source, whose
#'   parameters have a leading population dim.
#'
#' @return \code{sim_list} with \code{AgeObsCorr_<tag>}, \code{trans_rho_<tag>},
#'   \code{trans_rho_<tag>_year} and \code{trans_rho_<tag>_us}.
#'
#' @keywords internal
sim_at_age_corr_setup <- function(sim_list, tag, corr, rho, rho_year, us_pars, n_fleets, pop = FALSE) {
  par_dim <- c(if(pop) sim_list$n_pop, sim_list$n_regions, sim_list$n_sexes, n_fleets)
  n_pairs <- max(1, sim_list$n_obs_ages * (sim_list$n_obs_ages - 1) / 2) # one per pair of observed ages
  sim_list[[paste0("AgeObsCorr_", tag)]] <- rep_len(convert_to_numeric(if(is.null(corr)) "iid" else corr,
                                                                       list(iid = 0, `1dar1` = 1, us = 2, `2dar1` = 3)), n_fleets)
  sim_list[[paste0("trans_rho_", tag)]] <- array(if(is.null(rho)) 0 else rho, dim = par_dim)
  sim_list[[paste0("trans_rho_", tag, "_year")]] <- array(if(is.null(rho_year)) 0 else rho_year, dim = par_dim)
  sim_list[[paste0("trans_rho_", tag, "_us")]] <- array(if(is.null(us_pars)) 0 else us_pars, dim = c(n_pairs, par_dim))
  return(sim_list)
}

#' Refuse a 2d logistic normal composition that is not joint by sex
#'
#' The 2d logistic normal correlates bins within and across sexes, so it reads one
#' composition stacked over sexes. Aggregated or split by sex, the operating model
#' would cut the bins in half as if they were two sexes, or fail inside the draw.
#' The estimation model refuses the same pairing.
#'
#' @param comp_like Likelihood code per fleet, 4 and 7 the 2d forms.
#' @param comp_type Composition type per year and fleet, or per fleet.
#' @param like_name,type_name Argument names, for the message.
#'
#' @return \code{NULL}, invisibly. Called for the error it raises.
#'
#' @keywords internal
check_sim_2d_comp <- function(comp_like, comp_type, like_name, type_name) {

  for(f in which(comp_like %in% c(4, 7))) {
    type_f <- if(is.null(dim(comp_type))) comp_type[f] else comp_type[,f] # every year of this fleet
    if(any(type_f %in% c(0, 1)))
      stop(like_name, " is a 2d logistic normal for fleet ", f, ", which correlates the bins across sexes and so ",
           "reads one composition stacked over sexes. Set ", type_name, " to 'spltRjntS' (joint by sex) in every ",
           "year the fleet is drawn, as the estimation model requires.")
  } # end f loop

  invisible(NULL)

} # end check_sim_2d_comp

#' Store the estimated part of an index sd
#'
#' The operating model keeps the reported errors in \code{Obs*_SE} and draws at
#' their combination with the estimated part, the way the estimation model's
#' \code{build_idx_sd} forms its sd, so the reported errors it hands a refit are
#' the ones the fit read.
#'
#' @param sim_list Simulation list.
#' @param data_name \code{"FishIdx"}, \code{"FishIdx_pop"}, \code{"SrvIdx"} or
#'   \code{"SrvIdx_pop"}.
#' @param form Code 0 to 3, see \code{\link{combine_idx_sd}}.
#' @param ln_sigma Log of the estimated part, one per fleet, or \code{NULL} under
#'   form 0.
#' @param n_fleets Number of fleets.
#'
#' @return \code{sim_list} with \code{sigma<data_name>_form} and
#'   \code{ln_sigma<data_name>}.
#'
#' @keywords internal
store_idx_sigma <- function(sim_list, data_name, form, ln_sigma, n_fleets) {

  if(length(form) != 1 || !form %in% 0:3) stop("sigma", data_name, "_form must be one of 'fix', 'est_additive', 'est_quadrature' or 'est_replace'.")
  if(form != 0 && length(ln_sigma) != n_fleets)
    stop("sigma", data_name, "_form estimates part of the index sd, so ln_sigma", data_name,
         " must give its log, one value per fleet (", n_fleets, ").")

  sim_list[[paste0("sigma", data_name, "_form")]] <- form
  sim_list[[paste0("ln_sigma", data_name)]] <- if(form == 0) rep(0, n_fleets) else ln_sigma # unread under form 0

  return(sim_list)

} # end store_idx_sigma

#' Store the season each fleet's year total is drawn into
#'
#' Checks and stores the \code{seas_agg_slot} entries a
#' \code{\link{Setup_Sim_Fishing}} or \code{\link{Setup_Sim_Survey}} call was
#' given, leaving any from the other call in place.
#'
#' @param sim_list Simulation list with \code{n_yrs} and \code{n_seas}.
#' @param seas_agg_slot Named list of integer matrices \code{[n_yrs, n_fleets]},
#'   or \code{NULL}.
#' @param n_fleets Number of fleets of these data sources.
#'
#' @return \code{sim_list} with \code{seas_agg_slot} updated.
#'
#' @keywords internal
store_seas_agg_slot <- function(sim_list, seas_agg_slot, n_fleets) {

  for(data_name in names(seas_agg_slot)) {

    slot <- seas_agg_slot[[data_name]]
    if(!identical(as.numeric(dim(slot)), as.numeric(c(sim_list$n_yrs, n_fleets))) || any(!slot %in% seq_len(sim_list$n_seas)))
      stop("seas_agg_slot$", data_name, " must be an n_yrs x n_fleets matrix (", sim_list$n_yrs, " x ", n_fleets,
           ") of seasons between 1 and ", sim_list$n_seas, ", the season each fleet's year total is written into.")
    sim_list$seas_agg_slot[[data_name]] <- slot

  } # end data_name loop

  return(sim_list)

} # end store_seas_agg_slot

#' A bin selection array, or NULL when it restricts nothing
#'
#' The composition routines treats \code{NULL} as "fit every bin", which lets
#' the likelihood and the OSA packers skip the restriction entirely and lets a
#' backwards-compatible all-ones array of the wrong length never be indexed
#' into. Both the objective and \code{\link{get_osa}} decide that here, so they
#' cannot disagree about which bins were fitted.
#'
#' @param x A \code{[n_obs_bins x n_fleets]} 0/1 array, or \code{NULL}.
#'
#' @return \code{x}, or \code{NULL} if it is absent or selects every bin.
#' @keywords internal
bins_or_null <- function(x) {
  if(is.null(x) || all(x == 1)) return(NULL)
  return(x)
}

#' One fleet's fitted bins, or NULL when that fleet is fit over all of them
#'
#' The same decision \code{\link{bins_or_null}} makes, taken one fleet at a
#' time and answered with the bin numbers themselves. The fitting likelihoods
#' subset a single fleet's observations and need those numbers; the OSA packers
#' walk every fleet, so they take the whole array.
#'
#' @param bins_arr A \code{[n_obs_bins x n_fleets]} 0/1 array.
#' @param f Fleet index.
#'
#' @return Integer vector of the bins fleet \code{f} is fit over, or
#'   \code{NULL} if it is fit over all of them.
#' @keywords internal
fleet_bins_or_null <- function(bins_arr, f) {
  if(all(bins_arr[,f] == 1)) return(NULL) # nothing restricted, so fit the whole range
  return(which(bins_arr[,f] == 1)) # the bins this fleet is fit over
}

#' Validate a model-bin to observed-bin map
#'
#' \code{AgeingError} and \code{LenBinMap} are the same operation on different
#' axes: an \code{[n_model_bins x n_obs_bins]} matrix the expected composition is
#' multiplied through so it lands on the bins the observations were recorded on.
#' The likelihood does not distinguish them, and neither does this check.
#'
#' A row is one model bin's share across the observed bins, so it sums to one. A
#' row of zeros is allowed and drops that model bin from the observations, which
#' is how observed bins starting above the first model bin are expressed, as a
#' shifted identity such as \code{diag(1, 10)[, 2:10]}. A column of zeros is an
#' observed bin nothing maps into, whose expected proportion is a structural zero
#' the composition likelihood cannot fit, and a negative entry is fatal either
#' way since nothing downstream can read one.
#'
#' The row-sum tolerance is the caller's choice. Published ageing error matrices
#' are rounded at source and come in with rows summing to 0.997 or 1.002, and the
#' likelihood renormalizes after the multiply, so \code{AgeingError} passes
#' \code{tol = 0.05}. A length bin map is written by hand, so \code{LenBinMap}
#' keeps its \code{1e-8}. \code{strict} decides whether a row outside the
#' tolerance is fatal: \code{LenBinMap} rejects such a matrix outright, while
#' \code{AgeingError} reports it through the setup messages.
#'
#' @param x The matrix to check.
#' @param n_model_bins Integer. Number of model bins, the required row count.
#' @param what Character. Argument name, used in messages.
#' @param strict Logical. \code{TRUE} (default) makes a bad row sum an error,
#'   \code{FALSE} reports it through \code{\link{collect_message}}.
#' @param tol Numeric. How far a row sum may sit from one before it is reported.
#'
#' @return \code{x} invisibly, as a matrix.
#' @keywords internal
check_bin_map <- function(x, n_model_bins, what, strict = TRUE, tol = 1e-8) {
  x <- as.matrix(x)
  if(nrow(x) != n_model_bins) stop(what, " must have one row per model bin (", n_model_bins, "), but has ", nrow(x), ".")
  if(any(x < 0)) stop(what, " must not contain negative values.")

  rs <- rowSums(x)
  bad <- which(abs(rs - 1) > tol & abs(rs) > 1e-8)
  if(length(bad) > 0) {
    msg <- paste0(what, " rows must each sum to one, spreading a model bin over the observed bins, or to zero to drop that model bin from the observations. Rows ",
                  paste(utils::head(bad, 10), collapse = ", "), " sum to neither (worst is ",
                  signif(rs[bad][which.max(abs(rs[bad] - 1))], 6), ").")
    if(strict) stop(msg)
    collect_message(msg, " Left as supplied: the compositions renormalize the expectation after the multiply, but the at-age data sources read the matrix as it is.")
  }

  empty <- which(colSums(x) <= 1e-8)
  if(length(empty) > 0) {
    msg <- paste0(what, " leaves observed bins ", paste(utils::head(empty, 10), collapse = ", "),
                  " with nothing mapped into them. Their expected proportion is a structural zero the composition likelihood cannot fit. Drop those bins from the observations instead, using the matching *_bins argument.")
    if(strict) stop(msg)
    collect_message(msg)
  }
  invisible(x)
}

#' Validate the length rows of the conditional age-at-length data
#'
#' Each column is one length row of the age-at-length data and holds a 1 for
#' every model length bin that row covers, so a row can span several bins.
#'
#' @param x The matrix to check.
#' @param n_model_bins Integer. Number of model length bins, the required row count.
#' @param what Character. Argument name, used in messages.
#'
#' @return \code{x}, as a matrix.
#' @keywords internal
check_caal_len_bin_map <- function(x, n_model_bins, what) {
  x <- as.matrix(x)
  if(nrow(x) != n_model_bins) stop(what, " must have one row per model length bin (", n_model_bins, "), but has ", nrow(x), ".")
  if(!all(x %in% c(0, 1))) stop(what, " must hold only 0 and 1, a 1 where an age-at-length row covers a model length bin.")
  empty <- which(colSums(x) == 0)
  if(length(empty) > 0) stop(what, " leaves age-at-length rows ", paste(utils::head(empty, 10), collapse = ", "), " covering no model length bin.")
  x
}

#' Length labels of the conditional age-at-length rows
#'
#' Each row is labeled by the first model length bin it covers, so without
#' \code{CAAL_LenBinMap} the labels are the model's own lengths.
#'
#' @param data Data list.
#'
#' @return Numeric vector, one label per age-at-length row.
#' @keywords internal
caal_row_lens <- function(data) {
  if(is.null(data$CAAL_LenBinMap)) return(data$lens)
  row_lens <- numeric(ncol(data$CAAL_LenBinMap))
  for(k in seq_along(row_lens)) row_lens[k] <- data$lens[which(data$CAAL_LenBinMap[,k] != 0)[1]]
  row_lens
}

#' Length labels of the recorded length bins of the compositions
#'
#' Each recorded bin is labeled by the first model length bin mapped into it,
#' so without \code{LenBinMap} the labels are the model's own lengths.
#'
#' @param data Data list.
#'
#' @return Numeric vector, one label per recorded length bin.
#' @keywords internal
obs_len_labels <- function(data) {
  if(is.null(data$LenBinMap)) return(data$lens)
  labels <- numeric(ncol(data$LenBinMap))
  for(k in seq_along(labels)) labels[k] <- data$lens[which(data$LenBinMap[,k] != 0)[1]]
  labels
}

# composition likelihood codes read by the objective
comp_like_type_codes <- c(none = 999, Multinomial = 0, `Dirichlet-Multinomial` = 1,
                          `iid-Logistic-Normal` = 2, `1d-Logistic-Normal` = 3, `2d-Logistic-Normal` = 4,
                          `iid-Logistic-Normal-miss0` = 5, `1d-Logistic-Normal-miss0` = 6, `2d-Logistic-Normal-miss0` = 7)

#' Check a composition likelihood setting
#'
#' Names the fleets that were given something unrecognized, and suggests the accepted
#' value when the entry differs only in case, spacing or punctuation.
#'
#' @param x Character vector given for the setting, one entry per fleet.
#' @param what Character. The argument name, used in the message.
#' @param allowed Character vector of accepted values, in the order the message
#'   lists them.
#' @param note Character. Sentence appended after the accepted values, explaining
#'   what the less obvious ones do.
#'
#' @return \code{x}, invisibly.
#' @keywords internal
check_comp_like_type <- function(x, what,
                                 allowed = c("none", "Multinomial", "Dirichlet-Multinomial",
                                             "iid-Logistic-Normal", "1d-Logistic-Normal", "2d-Logistic-Normal",
                                             "iid-Logistic-Normal-miss0", "1d-Logistic-Normal-miss0", "2d-Logistic-Normal-miss0"),
                                 note = paste0("The -miss0 forms drop the empty bins and scale the standard deviation by the ",
                                               "input sample size.")) {

  bad <- which(!x %in% allowed)
  if(length(bad) == 0) return(invisible(x))

  # a value differing only in case, spacing or punctuation is a near miss worth naming. otherwise
  # suggest the closest accepted value, and only when it is close next to the name's length
  simplify <- function(v) gsub("[^a-z0-9]", "", tolower(v))
  nearest <- function(v) {
    if(is.na(v)) return("")
    hit <- allowed[simplify(allowed) == simplify(v)]
    if(length(hit) == 0) {
      d <- as.vector(utils::adist(tolower(v), tolower(allowed)))
      rel <- d / pmax(nchar(v), nchar(allowed))
      if(min(rel) <= 0.34) hit <- allowed[which.min(rel)]
    }
    if(length(hit) == 0) "" else paste0(', did you mean "', hit[1], '"?')
  }

  lines <- vapply(bad, function(f) sprintf("  fleet %d was given %s%s", f,
                                           if(is.na(x[f])) "NA" else paste0('"', x[f], '"'),
                                           nearest(x[f])), character(1))

  stop(what, " has ", length(bad), " entr", if(length(bad) == 1) "y" else "ies",
       " SPoRC does not recognize:\n", paste(lines, collapse = "\n"),
       "\nAccepted values are: ", paste(allowed, collapse = ", "), ".",
       "\n", note, " \"none\" turns the composition off for that fleet, and the data source is",
       " still supplied. One entry per fleet, in fleet order.",
       call. = FALSE)
}


#' Reject a bin restriction that leaves a data source nothing to fit
#'
#' A composition fitted over a single bin has no information: the normalized
#' proportion in that bin is identically one whatever the model says. Every
#' family degenerates, and the routines around them degenerates further. The
#' logistic-normal families spend one bin as the additive log-ratio reference and
#' so have no free element left, which gives a zero-length packed block, a
#' zero-row label frame, and a zero-length slice request in
#' \code{\link{eval_comp_osa}}. The discrete families mark their one bin as the
#' determined cell of the multinomial, which leaves \code{get_osa} with nothing
#' to keep and it fails inside \code{RTMB::oneStepPredict}.
#'
#' Two bins is therefore the minimum, and it is checked at setup where the
#' message can name the argument and the fleet. Fleets whose likelihood is
#' \code{"none"} are skipped, since their bins are never read.
#'
#' @param bins_arr \code{[n_obs_bins x n_fleets]} 0/1 array from
#'   \code{\link{parse_comp_bins}}.
#' @param like_vals Integer vector of likelihood codes, one per fleet.
#'   \code{999} marks a fleet that is not fitted. \code{NULL} checks every fleet.
#' @param what Character. Name of the bins argument, used in the error.
#'
#' @return \code{bins_arr} invisibly.
#' @keywords internal
check_comp_bins_min <- function(bins_arr, like_vals, what) {
  n_fleets <- ncol(bins_arr)
  for(f in seq_len(n_fleets)) {
    if(!is.null(like_vals) && f <= length(like_vals) && like_vals[f] == 999) next
    n_fit <- sum(bins_arr[,f])
    if(n_fit >= 2) next
    stop(what, " leaves fleet ", f, " with ", n_fit, " fitted bin",
         if(n_fit == 1) "" else "s",
         ". A composition needs at least two bins to say anything, since the proportion in a lone bin is one whatever the model predicts. Name two or more bins for that fleet.")
  } # end f loop
  invisible(bins_arr)
}

#' Drop blocks a bin restriction has emptied
#'
#' A restriction can leave a region, year and season with no observations at all
#' in the bins being fitted, even though the full composition had plenty. The
#' fitting likelihood already skips such a block, since normalizing it would
#' divide by zero, but the one-step-ahead packer has no way to know: it sees the
#' use flag say "there is data here", normalizes \code{(0 + addtocomp)} into a
#' flat composition and fits that. The packer and the evaluator cannot agree on
#' an emptiness test between themselves, because the evaluator never sees the
#' observations, so the two are reconciled here instead by clearing the use flag.
#'
#' Clearing it changes nothing about the fit: the likelihood was already
#' contributing zero for those blocks. It only stops the residual routines
#' inventing an observation that was never there. Anything cleared is reported,
#' so a restriction that guts a data source is visible rather than silent.
#'
#' A block counts as empty when it holds no finite values at all, exactly as when
#' it sums to zero, since that is the test the likelihood's own guard applies.
#'
#' @param obs Observation array for the data source.
#' @param use Use-flag array for the data source, whose dims are \code{obs} without
#'   its bin and sex dimensions.
#' @param bins_arr \code{[n_obs_bins x n_fleets]} 0/1 array.
#' @param bin_dim Integer. Which dimension of \code{obs} holds the bins. The sex
#'   dimension is taken to be the next one, and fleets the last.
#' @param what Character. Data source name, used in the message.
#'
#' @return \code{use}, with emptied blocks cleared.
#' @keywords internal
drop_empty_fitted_blocks <- function(obs, use, bins_arr, bin_dim, what) {
  if(is.null(obs) || is.null(use) || is.null(bins_arr)) return(use)
  if(all(bins_arr == 1)) return(use)                 # nothing restricted, nothing to check
  d <- dim(obs)
  if(is.null(d) || length(d) < bin_dim + 1) return(use)
  if(d[bin_dim] != nrow(bins_arr)) return(use)       # sized for a different data source, left to the packers to reject

  n_dims <- length(d)
  dims <- setdiff(seq_len(n_dims), c(bin_dim, bin_dim + 1))   # everything but bins and sexes
  cleared <- 0

  for(f in seq_len(ncol(bins_arr))) {
    fit <- which(bins_arr[,f] == 1)
    if(length(fit) == dim(obs)[bin_dim]) next                     # this fleet fits everything
    idx <- lapply(seq_len(n_dims), function(i) seq_len(d[i]))
    idx[[bin_dim]] <- fit
    idx[[n_dims]] <- f
    sub <- do.call(`[`, c(list(obs), idx, list(drop = FALSE)))
    # the same test the likelihood uses, where a block with no finite values counts as empty just as
    # an all-zero one does
    tot <- apply(sub, dims, function(v) if(!any(is.finite(v))) 0 else sum(v, na.rm = TRUE))
    dim(tot) <- dim(tot)                                          # keep it an array for the assignment below
    uidx <- lapply(seq_along(dim(use)), function(i) seq_len(dim(use)[i]))
    uidx[[length(dim(use))]] <- f
    cur <- do.call(`[`, c(list(use), uidx, list(drop = FALSE)))
    hit <- which(as.vector(cur) == 1 & as.vector(tot) == 0)
    if(length(hit) == 0) next
    cur[hit] <- 0
    cleared <- cleared + length(hit)
    use <- do.call(`[<-`, c(list(use), uidx, list(value = cur)))
  } # end f loop

  if(cleared > 0) {
    collect_message(what, ": ", cleared, " region/year/season block",
                    if(cleared == 1) "" else "s",
                    " hold no observations inside the fitted bins, so their use flag was cleared. The likelihood already skipped them; this keeps the one-step-ahead residuals from inventing a flat composition in their place.")
  }
  return(use)
}

#' Re-reconcile use flags against freshly simulated observations
#'
#' \code{\link{drop_empty_fitted_blocks}} runs once at setup, against the
#' observations the model was built with. A self test or closed loop replaces
#' those observations replicate by replicate while with the setup's use flags
#' forward, so under a bin restriction a simulated replicate can hold nothing in
#' the fitted bins of a block the flags still call used. This walks the marginal
#' composition data sources of a data list and reconciles them again.
#'
#' A no-op when no data source is restricted, which is the usual case.
#'
#' @param data A data list whose \code{Obs*} arrays have just been replaced.
#'
#' @return \code{data}, with its use flags reconciled.
#' @keywords internal
resync_fitted_blocks <- function(data) {
  data_sources <- list(
    list(obs = "ObsFishAgeComps", use = "UseFishAgeComps", bins = "FishAgeComps_bins", d = 4),
    list(obs = "ObsFishLenComps", use = "UseFishLenComps", bins = "FishLenComps_bins", d = 4),
    list(obs = "ObsSrvAgeComps", use = "UseSrvAgeComps", bins = "SrvAgeComps_bins", d = 4),
    list(obs = "ObsSrvLenComps", use = "UseSrvLenComps", bins = "SrvLenComps_bins", d = 4),
    list(
      obs = "ObsFishAgeComps_pop",
      use = "UseFishAgeComps_pop",
      bins = "FishAgeComps_pop_bins",
      d = 5
    ),
    list(
      obs = "ObsFishLenComps_pop",
      use = "UseFishLenComps_pop",
      bins = "FishLenComps_pop_bins",
      d = 5
    ),
    list(
      obs = "ObsSrvAgeComps_pop",
      use = "UseSrvAgeComps_pop",
      bins = "SrvAgeComps_pop_bins",
      d = 5
    ),
    list(
      obs = "ObsSrvLenComps_pop",
      use = "UseSrvLenComps_pop",
      bins = "SrvLenComps_pop_bins",
      d = 5
    ),
    list(obs = "ObsFish_caal", use = "UseFish_caal", bins = "Fish_caal_bins", d = 5),
    list(obs = "ObsSrv_caal", use = "UseSrv_caal", bins = "Srv_caal_bins", d = 5)
  )
  for(state in data_sources) {
    if(is.null(data[[state$bins]]) || all(data[[state$bins]] == 1)) next
    data[[state$use]] <- drop_empty_fitted_blocks(data[[state$obs]], data[[state$use]], data[[state$bins]], state$d, state$obs)
  } # end state loop
  return(data)
}

#' Number of observed bins a composition data source is recorded on
#'
#' The \code{*_bins} arguments index into observed bins, so they need the bin
#' count of the array they will be applied to. That is normally read straight
#' off the supplied observation array, but a model with no data for a data
#' source can supply an array with no dims at all, so the model's own observed
#' bin count is used instead: the ageing error's observed-age dimension for
#' ages, and
#' \code{\link{obs_len_bins}} for lengths.
#'
#' @param input_list Input list, used for the fallback.
#' @param obs The observation array for the data source, possibly dimensionless.
#' @param dim_i Integer. Which dimension of \code{obs} holds the bins.
#' @param axis Either \code{"age"} or \code{"len"}.
#'
#' @return A single positive integer.
#' @keywords internal
obs_bin_count <- function(input_list, obs, dim_i, axis) {
  d <- dim(obs)
  if(!is.null(d) && length(d) >= dim_i && !is.na(d[dim_i]) && d[dim_i] >= 1) return(d[dim_i])
  if(axis == "len") return(obs_len_bins(input_list))
  ae <- input_list$data$AgeingError
  if(is.null(ae) || is.null(dim(ae))) return(length(input_list$data$ages))
  return(dim(ae)[length(dim(ae))])   # last dimension is the observed ages, 2D or 3D alike
}

#' Parse and report the observed bins a composition data source is fitted over
#'
#' Wraps \code{\link{parse_bin_subset}} and records which fleets ended up
#' restricted, so the setup messages name the bins a data source is fitted over rather
#' than leaving it implicit. Used for every \code{*_bins} argument, age and
#' length, retained and discarded, marginal and conditional, so a restriction
#' reads the same way whichever data source it was set on.
#'
#' @param bins List, array, or \code{NULL}. Per-fleet bin selection.
#' @param n_bins Integer. Number of observed bins the data source is recorded on,
#'   that is after any ageing error or length bin map.
#' @param n_fleets Integer. Number of fleets.
#' @param what Character. Argument name, used in messages and errors.
#'
#' @return Array \code{[n_bins x n_fleets]} of 0/1 weights.
#' @keywords internal
parse_comp_bins <- function(bins, n_bins, n_fleets, what) {
  out <- parse_bin_subset(bins, n_bins, n_fleets, what)
  for(f in seq_len(n_fleets)) {
    if(sum(out[,f]) != n_bins) collect_message(what, " for fleet ", f, " is fitted over observed bins: ", paste(which(out[,f] == 1), collapse = ", "))
  } # end f loop
  return(out)
}

#' Number of length bins the observed compositions are recorded on
#'
#' The model's own bins unless a length bin map was given, in which case the
#' observed compositions sit on the map's columns.
#'
#' @param input_list Input list after \code{\link{Setup_Mod_Biologicals}}.
#' @keywords internal
obs_len_bins <- function(input_list) {
  if(is.null(input_list$data$LenBinMap)) length(input_list$data$lens) else ncol(input_list$data$LenBinMap)
}


#' Validate the double normal start bin per fleet
#'
#' @param x \code{NULL} or an integer vector of start bins, one per fleet.
#' @param n_fleets Number of fleets.
#' @param n_bins Number of selectivity bins.
#' @param what Argument name for messages.
#' @return Integer vector \code{[n_fleets]}, ones when \code{x} is \code{NULL}.
#' @keywords internal
setup_dbnrml_startbin <- function(x, n_fleets, n_bins, what) {
  if(is.null(x)) return(rep(1, n_fleets))
  if(length(x) != n_fleets) stop(what, " must have one entry per fleet (", n_fleets, ")")
  if(any(x < 1 | x > n_bins | x != round(x))) stop(what, " entries must be bin indices between 1 and ", n_bins)
  as.integer(x)
}


#' Flag the bins a fleet does not select
#'
#' @param x \code{NULL} or a list with one element per fleet, each the bins whose
#'   selectivity is zero, or \code{NULL} for none.
#' @param n_fleets Number of fleets.
#' @param n_bins Number of selectivity bins.
#' @param what Argument name for messages.
#' @return 0/1 matrix \code{[n_bins, n_fleets]}, or \code{NULL} when \code{x} is \code{NULL}.
#' @keywords internal
setup_sel_zero_bins <- function(x, n_fleets, n_bins, what) {

  if(is.null(x)) return(NULL)
  if(!is.list(x) || length(x) != n_fleets)
    stop(what, " must be a list with one element per fleet (", n_fleets, "), each the bins that fleet does not select, or NULL for none. For example, list(1:2, NULL).")

  zero <- array(0, dim = c(n_bins, n_fleets))
  for(f in seq_len(n_fleets)) {

    if(is.null(x[[f]])) next
    if(!all(x[[f]] %in% seq_len(n_bins))) stop(what, " for fleet ", f, " refers to bins outside 1:", n_bins)
    if(length(unique(x[[f]])) == n_bins) stop(what, " for fleet ", f, " names every bin, which leaves that fleet selecting nothing.")
    zero[x[[f]], f] <- 1

  } # end f loop

  zero
}

#' Flag the selectivity parameters whose deviations are added
#'
#' @param x Character vector or list with one element per fleet. Each element is
#'   \code{"multiplicative"} or \code{"additive"} for every parameter of that
#'   fleet, or one such string per selectivity parameter.
#' @param cont_tv Integer array \code{[n_regions, n_fleets]} of time variation codes.
#' @param sel_model Integer array \code{[n_regions, n_yrs, n_fleets]} of selectivity forms.
#' @param n_fleets Number of fleets.
#' @param n_bins Number of selectivity bins, the length of the deviation dim.
#' @param what Argument name for messages.
#' @return 0/1 matrix \code{[n_bins, n_fleets]}, 1 where a parameter's deviation is added.
#' @keywords internal
setup_sel_devs_form <- function(x, cont_tv, sel_model, n_fleets, n_bins, what) {

  if(length(x) != n_fleets)
    stop(what, " must have one element per fleet (", n_fleets, "), each 'multiplicative' or 'additive', or one of those per selectivity parameter. For example, c('multiplicative', 'additive') or list(c('additive', 'multiplicative'), 'multiplicative').")

  additive <- array(0, dim = c(n_bins, n_fleets))
  for(f in seq_len(n_fleets)) {

    fleet_form <- x[[f]]
    if(!is.character(fleet_form) || !all(fleet_form %in% c("multiplicative", "additive")))
      stop(what, " for fleet ", f, " must be 'multiplicative' or 'additive'.")
    if(length(fleet_form) > n_bins) stop(what, " for fleet ", f, " has more entries than the selectivity form has parameters.")
    if(!any(fleet_form == "additive")) next

    if(!all(cont_tv[,f] %in% c(1, 2)) || any(sel_model[,,f] %in% c(5, 8, 9, 10)))
      stop(what, " is 'additive' for fleet ", f, ", but that fleet's deviations are not iid or a random walk on the parameters of a parametric form.")

    # one string covers every parameter, several are read parameter by parameter
    if(length(fleet_form) == 1) additive[,f] <- 1
    else additive[which(fleet_form == "additive"), f] <- 1

  } # end f loop

  additive
}

#' Expand a natural mortality array over seasons
#'
#' M is an instantaneous rate per year on a
#' \code{[n_pop x n_regions x n_years x n_seas x n_ages x n_sexes]} grid. An
#' array without the season dim holds one rate for the year, repeated into every
#' season here. An array that already has it passes through.
#'
#' @param x Natural mortality array, with or without seasons. \code{NULL} passes
#'   through.
#' @param n_seas Number of seasons.
#' @param seas_dim Where the season dim sits. 4 is the model's layout; the
#'   recruitment routines use a smaller grid with seasons third.
#' @param n_dim Number of dims once seasons are there.
#'
#' @return An \code{n_dim} array with seasons in \code{seas_dim}.
#'
#' @keywords internal
expand_natmort_seasons <- function(x, n_seas, seas_dim = 4, n_dim = 6) {

  if(is.null(x)) return(NULL)
  d <- dim(x)
  if(length(d) == n_dim) return(x)
  if(length(d) != n_dim - 1) stop("A natural mortality array must have ", n_dim, " dimensions with the season dim in position ", seas_dim, ", or ", n_dim - 1, " without it, but had ", length(d))

  # insert the season dim, same rate in each
  out_d <- append(d, n_seas, after = seas_dim - 1)
  out <- array(0, dim = out_d)
  args <- lapply(out_d, seq_len)
  for(seas in seq_len(n_seas)) {
    args[[seas_dim]] <- seas
    out <- do.call(`[<-`, c(list(out), args, list(array(x, dim = d))))
  } # end seas loop

  out
}

#' Collapse a seasonal natural mortality array to an annual rate
#'
#' Mortality in a season is the rate times its duration, so the annual total is
#' the duration weighted sum over seasons. Read by anything stepping a whole year
#' at once: equilibrium seeds and the plus group geometric series.
#'
#' @param natmort Array of rates with a season dim, either the full model grid or
#'   the smaller one the reference points use.
#' @param seasdur Season durations, summing to one.
#' @param seas_dim Position of the season dim.
#'
#' @return \code{natmort} with seasons summed out. A constant rate comes back
#'   unchanged.
#'
#' @keywords internal
collapse_natmort_annual <- function(natmort, seasdur, seas_dim = 4) {

  d <- dim(natmort)
  if(is.null(d) || length(d) < seas_dim) stop("natmort has no season dim in position ", seas_dim)
  if(d[seas_dim] != length(seasdur)) stop("The season dimension of natmort is ", d[seas_dim], " but seasdur has ", length(seasdur), " entries")

  # slice at a time so this stays differentiable on an AD array
  args <- lapply(d, seq_len)
  out <- NULL
  for(seas in seq_along(seasdur)) {
    args[[seas_dim]] <- seas
    slice <- do.call(`[`, c(list(natmort), args, list(drop = TRUE)))
    out <- if(is.null(out)) slice * seasdur[seas] else out + (slice * seasdur[seas])
  } # end seas loop

  array(out, dim = d[-seas_dim])
}

#' Truncate an array's year dimension
#'
#' Keeps the first \code{n_years} of one dim without caring how many dims the
#' array has, so arrays that have gained a dim still work.
#'
#' @param arr Array to truncate. \code{NULL} passes through.
#' @param n_years Number of years to keep.
#' @param yr_dim Position of the year dim.
#'
#' @return \code{arr} with years truncated.
#'
#' @keywords internal
truncate_years <- function(arr, n_years, yr_dim = 3) {

  if(is.null(arr)) return(NULL)
  d <- dim(arr)
  if(is.null(d) || length(d) < yr_dim) stop("The array has no dimension in position ", yr_dim, " to truncate")

  args <- lapply(d, seq_len)
  args[[yr_dim]] <- seq_len(n_years)
  do.call(`[`, c(list(arr), args, list(drop = FALSE)))
}

#' Fill in defaults for input lists built by older versions of SPoRC
#'
#' Assigns any data or parameter objects that a current \code{SPoRC_rtmb} call
#' expects but that older input lists predate, so previously built objects keep
#' evaluating unchanged. Values are written into \code{env} only when absent and
#' are never overwritten.
#'
#' @param env Environment holding the unpacked data and parameters, i.e. the
#'   \code{SPoRC_rtmb} frame after \code{RTMB::getAll}. Defaults to the caller.
#'
#' @return \code{NULL}, invisibly. Called for its side effects on \code{env}.
#'
#' @keywords internal
maintain_backwards_compatibility <- function(env = parent.frame()) {

  has <- function(x) exists(x, envir = env, inherits = FALSE)
  set <- function(x, value) assign(x, value, envir = env)

  # Seasonal aggregation of observations. Zero for every fleet is the season by season fit
  # every data source did before the setting existed
  for(seas_name in c("Catch_seas_Type", "Catch_pop_seas_Type", "Discard_seas_Type", "Discard_pop_seas_Type",
                     "CatchAA_seas_Type", "CatchAA_pop_seas_Type", "DiscardAA_seas_Type", "DiscardAA_pop_seas_Type",
                     "FishIdx_seas_Type", "FishIdx_pop_seas_Type",
                     "FishAgeComps_seas_Type", "FishAgeComps_pop_seas_Type",
                     "FishLenComps_seas_Type", "FishLenComps_pop_seas_Type",
                     "FishAgeComps_discard_seas_Type", "FishAgeComps_discard_pop_seas_Type",
                     "FishLenComps_discard_seas_Type", "FishLenComps_discard_pop_seas_Type")) {
    if(!has(seas_name)) set(seas_name, rep(0, get("n_fish_fleets", envir = env)))
  } # end seas_name loop

  for(seas_name in c("SrvIdx_seas_Type", "SrvIdx_pop_seas_Type", "SrvIdxAA_seas_Type", "SrvIdxAA_pop_seas_Type",
                     "SrvAgeComps_seas_Type", "SrvAgeComps_pop_seas_Type",
                     "SrvLenComps_seas_Type", "SrvLenComps_pop_seas_Type")) {
    if(!has(seas_name)) set(seas_name, rep(0, get("n_srv_fleets", envir = env)))
  } # end seas_name loop

  # Lognormal bias corrections. Zero for both is what every model did before the switches existed
  if(!has("bias_correct_pe")) set("bias_correct_pe", 1) # 'rec', which is what every model did before this existed
  if(!has("bias_correct_oe")) set("bias_correct_oe", 0)

  # prior jacobians. zero adds none, which is what every model did before the switch existed
  if(!has("prior_jacobian")) set("prior_jacobian", 0)
  if(!has("prior_jacobian_rows")) set("prior_jacobian_rows", NULL) # built by fit_model from the map, NULL adds the jacobian on every row

  # Tag shedding map mirror; without it every tag cohort keeps its own seasonal operator under move_timing 2
  if(!has("map_ln_conv_tag_shed")) set("map_ln_conv_tag_shed", NULL)

  # Movement timing options.
  if(!has("move_timing")) set("move_timing", 0)
  if(!has("move_expm_nsub")) set("move_expm_nsub", 0)
  if(!has("comp_const_obs")) set("comp_const_obs", 1)

  # CAAL
  if(!has("do_caal")) set("do_caal", 0)

  # projection inside the objective, off for input lists that predate it
  if(!has("proj_n_yrs")) set("proj_n_yrs", 0)
  if(!has("proj_catch_input")) set("proj_catch_input", NULL)

  # dynamic structural equation model. NULL means no dsem
  if(!has("dsem_model")) set("dsem_model", NULL)
  if(!has("dsem_declared")) set("dsem_declared", character(0))
  if(!has("dsem_x_known")) set("dsem_x_known", NULL) # a dsem list from before the recruitment correction
  if(!has("dsem_link_sd_arrow")) set("dsem_link_sd_arrow", NULL) # or from before sigmaR was read off the arrows
  if(!has("dsem_link_settles")) set("dsem_link_settles", NULL) # saved lists predate it, and every series settled then
  if(!has("dsem_cov_link")) set("dsem_cov_link", NULL) # or from before links and the fixed-sd normal: each family's default link
  if(!has("dsem_cov_fixed_sd")) set("dsem_cov_fixed_sd", NULL)

  # Numbers at age penalty mirror. NULL penalizes every cell, which is what it did before it existed
  if(!has("map_ln_NAA")) set("map_ln_NAA", NULL)

  # R0 time blocks
  if(!has("R0_blocks")) set("R0_blocks", NULL) # NULL means one block, read where R0 is built
  if(!has("R0_ref_block")) set("R0_ref_block", 1)

  # Growth stuff
  if(!has("growth_model")) set("growth_model", 0)
  if(!has("derive_waa")) set("derive_waa", 0)
  if(!has("wt_len_pars")) set("wt_len_pars", NULL)
  if(!has("growth_len_mid_vals")) set("growth_len_mid_vals", NULL)
  if(!has("growth_tv_model")) set("growth_tv_model", NULL)
  if(!has("growth_tv_link")) set("growth_tv_link", 0)
  if(!has("growth_par_bounds")) set("growth_par_bounds", NULL)
  if(!has("growth_tv_type")) set("growth_tv_type", 0)
  if(!has("growth_cohort_styr")) set("growth_cohort_styr", 1)
  if(!has("growth_rw_init_sigma")) set("growth_rw_init_sigma", 5)
  if(!has("growth_semipar")) set("growth_semipar", 0)
  if(!has("growth_L2_asymptote")) set("growth_L2_asymptote", 0)
  if(!has("ln_growth_semipar_devs")) set("ln_growth_semipar_devs", NULL)
  if(!has("growth_pe_pars")) set("growth_pe_pars", NULL)
  if(!has("map_ln_growth_semipar_devs")) set("map_ln_growth_semipar_devs", NULL)
  if(!has("growth_semipar_bins")) set("growth_semipar_bins", NULL)
  if(!has("ln_growth_devs")) set("ln_growth_devs", NULL)
  if(!has("map_ln_growth_devs")) set("map_ln_growth_devs", NULL)
  if(!has("fish_len_comp_sel")) set("fish_len_comp_sel", rep(0, get("n_fish_fleets", envir = env)))
  if(!has("srv_len_comp_sel")) set("srv_len_comp_sel", rep(0, get("n_srv_fleets", envir = env)))
  if(!has("fish_waa_selected")) set("fish_waa_selected", rep(0, get("n_fish_fleets", envir = env)))
  if(!has("srv_waa_selected")) set("srv_waa_selected", rep(0, get("n_srv_fleets", envir = env)))
  if(!has("SizeAgeTrans_fish")) set("SizeAgeTrans_fish", NULL)
  if(!has("SizeAgeTrans_srv")) set("SizeAgeTrans_srv", NULL)
  if(!has("LenBinMap")) set("LenBinMap", NULL)
  if(!has("CAAL_LenBinMap")) set("CAAL_LenBinMap", NULL) # one age-at-length row per model length bin
  if(!has("Use_rinit_pen")) set("Use_rinit_pen", 0)
  if(!has("rinit_pen_sd")) set("rinit_pen_sd", 1)
  if(!has("UseFish_caal")) set("UseFish_caal", NULL)
  if(!has("UseSrv_caal")) set("UseSrv_caal", NULL)

  # The conditional age-at-length weights live in Setup_Mod_Weighting; a list
  # without them weights every row at one.
  caal_wt_dim <- function(n_fleets) c(get("n_regions", envir = env), length(get("years", envir = env)), get("n_seas", envir = env),
                                      length(get("lens", envir = env)), get("n_sexes", envir = env), n_fleets)
  if(!has("Wt_Fish_caal")) set("Wt_Fish_caal", array(1, dim = caal_wt_dim(get("n_fish_fleets", envir = env))))
  if(!has("Wt_Srv_caal")) set("Wt_Srv_caal", array(1, dim = caal_wt_dim(get("n_srv_fleets", envir = env))))

  # added seasons to M so need to maintain backwards compatibility
  n_seas_bc <- get("n_seas", envir = env)
  if(has("M_blocks")) {
    M_blocks_bc <- get("M_blocks", envir = env)
    if(length(dim(M_blocks_bc)) == 5) set("M_blocks", expand_natmort_seasons(M_blocks_bc, n_seas_bc))
  }
  if(has("Fixed_natmort")) {
    Fixed_natmort_bc <- get("Fixed_natmort", envir = env)
    if(!is.null(Fixed_natmort_bc) && length(dim(Fixed_natmort_bc)) == 5)
      set("Fixed_natmort", expand_natmort_seasons(Fixed_natmort_bc, n_seas_bc))
  }

  # Reference year for the biological inputs to unfished spawning biomass per
  # recruit. The first year is what the model always used, so that stays the default.
  if(!has("SR_ref_yr")) set("SR_ref_yr", 1)
  if(!has("ctmc_scale_by_seasdur")) set("ctmc_scale_by_seasdur", 0)
  if(!has("ctmc_diffusion_eps")) set("ctmc_diffusion_eps", 0.1)

  # initialization of F. older input lists have init_F_prop as data; it is now init_F_par plus
  # init_F_form, so a stored proportion maps onto the logit scale of the "prop" form
  if(!has("init_F_form")) set("init_F_form", 0)
  if(!has("init_F_par")) {
    init_F_dim <- c(get("n_regions", envir = env), get("n_seas", envir = env), get("n_fish_fleets", envir = env))
    init_F_prop <- if(has("init_F_prop")) get("init_F_prop", envir = env) else array(0, dim = init_F_dim)
    set("init_F_par", array(stats::qlogis(pmin(pmax(init_F_prop, 1e-10), 1 - 1e-10)), dim = init_F_dim))
  }

  # deviation maps mirrored into the data lists. without the initial age map the penalty falls on
  # every cell, as older lists did
  if(!has("map_ln_InitDevs")) set("map_ln_InitDevs", NULL)
  if(!has("map_ln_F_devs") || !has("map_logit_dmr_devs")) {
    UseCatch <- get("UseCatch", envir = env)
    has_catch <- UseCatch == 1 |
      apply(get("UseCatch_pop", envir = env) == 1, c(2,3,4,5), any) |
      is.na(get("ObsCatch", envir = env))
    legacy_map <- array(NA, dim = dim(UseCatch))
    legacy_map[has_catch] <- seq_len(sum(has_catch))
    if(!has("map_ln_F_devs")) set("map_ln_F_devs", legacy_map)
    if(!has("map_logit_dmr_devs")) set("map_logit_dmr_devs", legacy_map)
  }

  # Data lists built before the recruitment map mirror existed penalize every
  # deviation, so default to that rather than silently changing their objective
  if(!has("map_ln_RecDevs")) {
    set("map_ln_RecDevs", array(1, dim = dim(get("ln_RecDevs", envir = env))))
  }

  # recruitment deviation process error. older lists have independent deviations and no
  # correlation parameter, so default to that rather than changing their objective
  if(!has("RecDevs_model")) set("RecDevs_model", 1)
  if(!has("RecDevs_rw_init_sigma")) set("RecDevs_rw_init_sigma", 5)
  if(!has("RecDevs_rho")) {
    set("RecDevs_rho", array(0, dim = c(get("n_pop", envir = env), get("n_regions", envir = env))))
  }

  # index age selection, catchability solving and index error. older input lists sum over all ages,
  # estimate every catchability and use a lognormal likelihood, so default to that
  n_ages_bc <- length(get("ages", envir = env))
  n_srv_bc <- get("n_srv_fleets", envir = env)
  n_fish_bc <- get("n_fish_fleets", envir = env)
  if(!has("srv_idx_ages")) set("srv_idx_ages", array(1, dim = c(n_ages_bc, n_srv_bc)))
  if(!has("fish_idx_ages")) set("fish_idx_ages", array(1, dim = c(n_ages_bc, n_fish_bc)))
  if(!has("srv_q_type")) set("srv_q_type", rep(0, n_srv_bc))

  # fishery catchability gained the analytic and covariate routines the survey already had.
  # absent on older input lists, where every fishery q was estimated with no covariates
  n_fish_bc <- get("n_fish_fleets", envir = env)
  if(!has("fish_q_type")) set("fish_q_type", rep(0, n_fish_bc))
  if(!has("SrvIdx_LikeType")) set("SrvIdx_LikeType", rep(0, n_srv_bc))
  if(!has("FishIdx_LikeType")) set("FishIdx_LikeType", rep(0, n_fish_bc))
  if(!has("SrvIdx_Cov")) set("SrvIdx_Cov", vector("list", n_srv_bc))
  if(!has("FishIdx_Cov")) set("FishIdx_Cov", vector("list", n_fish_bc))

  # estimated index observation error. zero uses the reported standard errors alone, as older input
  # lists do. the population data sources have their own form
  if(!has("sigmaSrvIdx_form")) set("sigmaSrvIdx_form", 0)
  if(!has("sigmaFishIdx_form")) set("sigmaFishIdx_form", 0)
  if(!has("sigmaSrvIdx_pop_form")) set("sigmaSrvIdx_pop_form", 0)
  if(!has("sigmaFishIdx_pop_form")) set("sigmaFishIdx_pop_form", 0)
  if(!has("ln_sigmaSrvIdx")) set("ln_sigmaSrvIdx", rep(log(0.01), n_srv_bc))
  if(!has("ln_sigmaFishIdx")) set("ln_sigmaFishIdx", rep(log(0.01), n_fish_bc))
  if(!has("ln_sigmaSrvIdx_pop")) set("ln_sigmaSrvIdx_pop", rep(log(0.01), n_srv_bc))
  if(!has("ln_sigmaFishIdx_pop")) set("ln_sigmaFishIdx_pop", rep(log(0.01), n_fish_bc))

  # a population data source never supplied is missing from the data list rather than empty, so
  # give it a shape here
  pop_se_dim <- function(n_fleets) c(get("n_pop", envir = env), get("n_regions", envir = env),
                                     length(get("years", envir = env)), get("n_seas", envir = env), n_fleets)
  if(!has("ObsFishIdx_pop_SE")) set("ObsFishIdx_pop_SE", array(0, dim = pop_se_dim(n_fish_bc)))

  # age-disaggregated data sources, absent from older input lists. an all-zero use array leaves a
  # fleet on the aggregated data source. ordered fishery then survey, as elsewhere
  n_ages_bc <- length(get("ages", envir = env))
  ae_bc <- if(has("AgeingError")) get("AgeingError", envir = env) else NULL
  n_obs_ages_bc <- if(is.null(dim(ae_bc))) n_ages_bc else dim(ae_bc)[length(dim(ae_bc))] # at-age data sit on the observed ages
  n_pop_bc <- get("n_pop", envir = env)
  n_sexes_bc <- get("n_sexes", envir = env)
  n_regions_bc <- get("n_regions", envir = env)
  at_age_dim <- function(n_fleets) c(get("n_regions", envir = env),
                                     length(get("years", envir = env)),
                                     get("n_seas", envir = env), n_obs_ages_bc, n_sexes_bc, n_fleets)
  n_pairs_bc <- max(1, n_obs_ages_bc * (n_obs_ages_bc - 1) / 2)

  aa_sources <- list(
    list(
      tag = "CatchAA",
      corr = "catch",
      sigma = "ln_sigmaCAA",
      n = n_fish_bc,
      flag = "use_catch_aa"
    ),
    list(
      tag = "DiscardAA",
      corr = "discard",
      sigma = "ln_sigmaDAA",
      n = n_fish_bc,
      flag = "use_discard_aa"
    ),
    list(
      tag = "SrvIdxAA",
      corr = "srv_idx",
      sigma = "ln_sigmaSrvIdxAA",
      n = n_srv_bc,
      flag = "use_srv_idx_aa"
    )
  )

  for(state in aa_sources) {

    if(!has(state$flag)) set(state$flag, rep(0, state$n))

    for(is_pop in c(FALSE, TRUE)) {

      tag <- if(is_pop) paste0(state$tag, "_pop") else state$tag
      ctag <- if(is_pop) paste0(state$corr, "_pop") else state$corr
      sig <- if(is_pop) paste0(state$sigma, "_pop") else state$sigma
      d <- if(is_pop) c(n_pop_bc, at_age_dim(state$n)) else at_age_dim(state$n)
      sd <- if(is_pop) c(n_pop_bc, n_obs_ages_bc, n_sexes_bc, state$n) else c(n_obs_ages_bc, n_sexes_bc, state$n)

      for(data_name in c(paste0("Obs", tag), paste0("Use", tag), paste0("Obs", tag, "_SE"))) {
        if(!has(data_name)) set(data_name, array(0, dim = d))
      } # end data_name loop

      if(!has(paste0(tag, "_Type"))) set(paste0(tag, "_Type"), rep(1, state$n))
      if(!has(paste0(tag, "_LikeType"))) set(paste0(tag, "_LikeType"), rep(0, state$n))
      if(!has(paste0(tag, "_sigma_form"))) set(paste0(tag, "_sigma_form"), rep(0, state$n))
      if(!has(paste0("AgeObsCorr_", ctag))) set(paste0("AgeObsCorr_", ctag), rep(0, state$n))
      else set(paste0("AgeObsCorr_", ctag), rep_len(get(paste0("AgeObsCorr_", ctag), envir = env), state$n))

      if(!has(sig)) set(sig, array(log(0.5), dim = sd))
      rho_d <- if(is_pop) c(n_pop_bc, n_regions_bc, n_sexes_bc, state$n) else c(n_regions_bc, n_sexes_bc, state$n)
      if(!has(paste0("trans_rho_", ctag))) set(paste0("trans_rho_", ctag), array(0, dim = rho_d))
      if(!has(paste0("trans_rho_", ctag, "_year"))) set(paste0("trans_rho_", ctag, "_year"), array(0, dim = rho_d))
      if(!has(paste0("trans_rho_", ctag, "_us"))) set(paste0("trans_rho_", ctag, "_us"), array(0, dim = c(n_pairs_bc, rho_d)))

      # an array kept at an older shape would read the wrong age or sex, so refuse it rather than
      # guessing what it holds
      want_dims <- c(length(d), length(d), length(d), length(sd), length(rho_d))
      names(want_dims) <- c(paste0("Obs", tag), paste0("Use", tag), paste0("Obs", tag, "_SE"),
                            sig, paste0("trans_rho_", ctag))
      for(data_name in names(want_dims)) {
        n_dims <- length(dim(get(data_name, envir = env)))
        if(n_dims != want_dims[[data_name]]) {
          stop(data_name, " has ", n_dims, " dimensions where ", want_dims[[data_name]], " are expected. The ",
               "at-age data sources have a sex dim: supply the full array, or rebuild the input ",
               "list through its Setup_Mod_ functions rather than reusing a saved one.")
        }
      } # end data_name loop
    } # end is_pop loop
  } # end state loop
  if(!has("ObsSrvIdx_pop_SE")) set("ObsSrvIdx_pop_SE", array(0, dim = pop_se_dim(n_srv_bc)))

  # Deviation penalties centered on a fixed prior mean unless asked otherwise.
  if(!has("Fdev_pen_center")) set("Fdev_pen_center", 0)
  if(!has("RecDevs_pen_center")) set("RecDevs_pen_center", 0)
  if(!has("InitDevs_pen_center")) set("InitDevs_pen_center", 0)

  # only the initial age penalty's shared-subset case uses this, and setup always stores it, so an
  # older list cannot be using that case
  if(!has("init_age_devs_shared")) set("init_age_devs_shared", NULL)

  # the initial age penalty used to share Wt_Rec, which worked only while both were scalars
  if(!has("Wt_Init_Rec")) set("Wt_Init_Rec", get("Wt_Rec", envir = env))
  # an array weight from before the sex dim is one weight per age, so repeat it across sexes
  wt_init_bc <- get("Wt_Init_Rec", envir = env)
  if(length(wt_init_bc) > 1 && length(dim(wt_init_bc)) == 3) set("Wt_Init_Rec", array(rep(wt_init_bc, get("n_sexes", envir = env)), dim = c(dim(wt_init_bc), get("n_sexes", envir = env))))

  # The recruitment level penalty is off unless asked for.
  if(!has("Use_rec_level_pen")) set("Use_rec_level_pen", 0)
  if(!has("ln_sigma_rec_level")) set("ln_sigma_rec_level", 0)

  # The between-sex likelihood on initial age deviations is off unless specified
  if(!has("Use_init_sex_pen")) set("Use_init_sex_pen", 0)
  if(!has("ln_sigma_init_sex")) set("ln_sigma_init_sex", 0)
  if(!has("rec_level_pen_center")) set("rec_level_pen_center", 1)
  if(!has("rec_level_pen_yrs")) set("rec_level_pen_yrs", rep(1, length(get("years", envir = env))))

  # The stock-recruit penalty under mean recruitment is off unless asked for.
  if(!has("sr_penalty")) set("sr_penalty", 0)
  if(!has("sr_R0_spec")) set("sr_R0_spec", 0)
  if(!has("ln_sigma_sr_pen")) set("ln_sigma_sr_pen", 0)
  if(!has("sr_pen_yrs")) set("sr_pen_yrs", rep(1, length(get("years", envir = env))))

  # Selectivity process error weights. Older input lists always applied it.
  if(!has("fishsel_pe_wt")) set("fishsel_pe_wt", rep(1, n_fish_bc))
  if(!has("retsel_pe_wt")) set("retsel_pe_wt", rep(1, n_fish_bc))
  if(!has("srvsel_pe_wt")) set("srvsel_pe_wt", rep(1, n_srv_bc))
  if(!has("fishsel_rw_init_sigma")) set("fishsel_rw_init_sigma", rep(5, n_fish_bc))
  if(!has("retsel_rw_init_sigma")) set("retsel_rw_init_sigma", rep(5, n_fish_bc))
  if(!has("srvsel_rw_init_sigma")) set("srvsel_rw_init_sigma", rep(5, n_srv_bc))
  if(!has("fishsel_bin_devs_rw_init_sigma")) set("fishsel_bin_devs_rw_init_sigma", rep(5, n_fish_bc))
  if(!has("retsel_bin_devs_rw_init_sigma")) set("retsel_bin_devs_rw_init_sigma", rep(5, n_fish_bc))
  if(!has("srvsel_bin_devs_rw_init_sigma")) set("srvsel_bin_devs_rw_init_sigma", rep(5, n_srv_bc))

  # fleet-specific ageing error. older input lists have only the shared matrix, so every fleet reads it
  if(!has("AgeingError_fish") || !has("AgeingError_srv")) {
    shared_ae_bc <- get("AgeingError", envir = env)
    for(data_name in c("AgeingError_fish", "AgeingError_srv")) {
      if(has(data_name)) next
      n_fl_bc <- if(data_name == "AgeingError_srv") n_srv_bc else n_fish_bc
      ae_bc <- array(0, dim = c(dim(shared_ae_bc), n_fl_bc))
      for(f in seq_len(n_fl_bc)) ae_bc[,,,f] <- shared_ae_bc
      set(data_name, ae_bc)
    } # end data_name loop
  }

  # composition bin ranges. older input lists fit every bin, so fill in an all-ones array
  n_lens_bc <- length(get("lens", envir = env))
  for(data_name in c("FishAgeComps_bins", "FishAgeComps_pop_bins", "FishAgeComps_discard_bins",
                     "FishAgeComps_discard_pop_bins", "Fish_caal_bins")) {
    if(!has(data_name)) set(data_name, array(1, dim = c(n_ages_bc, n_fish_bc)))
  } # end data_name loop
  for(data_name in c("FishLenComps_bins", "FishLenComps_pop_bins", "FishLenComps_discard_bins",
                     "FishLenComps_discard_pop_bins")) {
    if(!has(data_name)) set(data_name, array(1, dim = c(n_lens_bc, n_fish_bc)))
  } # end data_name loop
  for(data_name in c("SrvAgeComps_bins", "SrvAgeComps_pop_bins", "Srv_caal_bins")) {
    if(!has(data_name)) set(data_name, array(1, dim = c(n_ages_bc, n_srv_bc)))
  } # end data_name loop
  for(data_name in c("SrvLenComps_bins", "SrvLenComps_pop_bins")) {
    if(!has(data_name)) set(data_name, array(1, dim = c(n_lens_bc, n_srv_bc)))
  } # end data_name loop

  # Bin-override selectivity deviations. Older input lists have none
  for(pre in c("fish", "ret", "srv")) {
    n_fl_bc <- if(pre == "srv") n_srv_bc else n_fish_bc
    if(!has(paste0(pre, "_sel_bin_dev_bins"))) set(paste0(pre, "_sel_bin_dev_bins"), array(0, dim = c(n_ages_bc, n_fl_bc)))
    if(!has(paste0(pre, "_sel_norm_bins"))) set(paste0(pre, "_sel_norm_bins"), array(1, dim = c(n_ages_bc, n_fl_bc)))
    if(!has(paste0("cont_tv_", pre, "sel_bin_devs"))) set(paste0("cont_tv_", pre, "sel_bin_devs"), rep(0, n_fl_bc))
    if(!has(paste0("ln_", pre, "sel_bin_devs"))) set(paste0("ln_", pre, "sel_bin_devs"), array(0, dim = c(get("n_regions", envir = env), length(get("years", envir = env)) + get("n_proj_yrs_devs", envir = env), n_ages_bc, get("n_sexes", envir = env), n_fl_bc)))
    if(!has(paste0(pre, "sel_bin_devs_pe_pars"))) set(paste0(pre, "sel_bin_devs_pe_pars"), array(0, dim = c(get("n_regions", envir = env), n_ages_bc, get("n_sexes", envir = env), n_fl_bc)))
    if(!has(paste0("map_ln_", pre, "sel_bin_devs"))) set(paste0("map_ln_", pre, "sel_bin_devs"), array(NA, dim = dim(get(paste0("ln_", pre, "sel_bin_devs"), envir = env))))
  } # end pre loop

  # state-space numbers at age. n_est_naa_re alone says whether the state is on, never dim(ln_NAA),
  # which is non-zero as soon as the setup function has run
  if(!has("NAA_re")) set("NAA_re", 0)
  if(!has("n_est_naa_re")) set("n_est_naa_re", 0)
  if(!has("naa_re_ages")) set("naa_re_ages", integer(0))
  if(!has("naa_re_yrs")) set("naa_re_yrs", integer(0))
  if(!has("naa_re_where")) set("naa_re_where", NULL) # every population and region cell
  # before the season dim the state was season one alone, so a list without the field is that model
  if(!has("naa_re_seas")) set("naa_re_seas", 1)
  if(!has("naa_sigma_blocks")) set("naa_sigma_blocks", array(1, dim = c(get("n_pop", envir = env), get("n_regions", envir = env), length(get("years", envir = env)), n_seas_bc, n_ages_bc, get("n_sexes", envir = env))))
  if(!has("ln_NAA")) set("ln_NAA", array(0, dim = c(get("n_pop", envir = env), get("n_regions", envir = env), length(get("years", envir = env)), n_seas_bc, n_ages_bc, get("n_sexes", envir = env))))
  if(!has("ln_sigmaNAA")) set("ln_sigmaNAA", array(log(0.3), dim = c(1, 1, 1, 1, 1, 1)))
  # arrays saved before the season dim gain one, with the state in season one. a retro peel leaves
  # ln_sigmaNAA a plain vector, which is fine as it is
  for(data_name in c("ln_NAA", "naa_sigma_blocks", "map_ln_NAA", "ln_sigmaNAA")) {
    if(!has(data_name)) next
    if(length(dim(get(data_name, envir = env))) != 5) next
    set(data_name, expand_natmort_seasons(get(data_name, envir = env), if(data_name == "ln_sigmaNAA") 1 else n_seas_bc, 4, 6))
  } # end data_name loop
  if(!has("NAA_pe_pars")) set("NAA_pe_pars", array(0, dim = c(get("n_pop", envir = env), get("n_regions", envir = env), 3, get("n_sexes", envir = env))))
  if(!has("NAA_re_region")) set("NAA_re_region", 0)
  if(!has("NAA_re_pop")) set("NAA_re_pop", 0)
  if(!has("NAA_re_sex")) set("NAA_re_sex", 0)
  if(!has("NAA_re_season")) set("NAA_re_season", 0)
  if(!has("NAA_season_corr_pars")) set("NAA_season_corr_pars", array(0, dim = c(get("n_pop", envir = env), max(1, length(get("naa_re_seas", envir = env)) * (length(get("naa_re_seas", envir = env)) - 1) / 2), get("n_sexes", envir = env))))
  if(!has("NAA_pop_corr_pars")) set("NAA_pop_corr_pars", rep(0, max(1, get("n_pop", envir = env) * (get("n_pop", envir = env) - 1) / 2)))
  if(!has("NAA_sex_corr_pars")) set("NAA_sex_corr_pars", rep(0, max(1, get("n_sexes", envir = env) * (get("n_sexes", envir = env) - 1) / 2)))
  if(!has("NAA_region_corr_pars")) set("NAA_region_corr_pars", array(0, dim = c(get("n_pop", envir = env), max(1, get("n_regions", envir = env) * (get("n_regions", envir = env) - 1) / 2), get("n_sexes", envir = env))))

  # Selectivity parameter centering penalties. The flag guards every reference to
  # the table, so older input lists need only the flag.
  if(!has("Use_fish_selex_penalty")) set("Use_fish_selex_penalty", 0)
  if(!has("Use_ret_selex_penalty")) set("Use_ret_selex_penalty", 0)
  if(!has("Use_srv_selex_penalty")) set("Use_srv_selex_penalty", 0)

  # bicubic node arrays, which the parametric plateau also reads. all zeros means neither is used,
  # as in older input lists
  for(pre_arr in c("fish", "ret")) for(suf in c("binnodes", "yrnodes", "selstyr", "nselbins")) {
    nm_arr <- paste0(pre_arr, "_sel_bicubic_", suf)
    if(!has(nm_arr)) set(nm_arr, array(0, dim = c(get("n_regions", envir = env), length(get("years", envir = env)), n_fish_bc)))
  }
  for(suf in c("binnodes", "yrnodes", "selstyr", "nselbins")) {
    nm_arr <- paste0("srv_sel_bicubic_", suf)
    if(!has(nm_arr)) set(nm_arr, array(0, dim = c(get("n_regions", envir = env), length(get("years", envir = env)), n_srv_bc)))
  }

  # sex offsets on selectivity. older input lists have neither the flags nor the scale parameters,
  # and both defaults reproduce sex-independent selectivity with limbs anchored at the end bins
  if(!has("fish_dbnrml_raw")) set("fish_dbnrml_raw", array(0, dim = c(n_fish_bc, 2)))
  if(!has("ret_dbnrml_raw")) set("ret_dbnrml_raw", array(0, dim = c(n_fish_bc, 2)))
  if(!has("srv_dbnrml_raw")) set("srv_dbnrml_raw", array(0, dim = c(n_srv_bc, 2)))
  if(!has("fish_dbnrml_startbin")) set("fish_dbnrml_startbin", rep(1, n_fish_bc))
  if(!has("ret_dbnrml_startbin")) set("ret_dbnrml_startbin", rep(1, n_fish_bc))
  if(!has("srv_dbnrml_startbin")) set("srv_dbnrml_startbin", rep(1, n_srv_bc))
  if(!has("fish_sel_devs_additive")) set("fish_sel_devs_additive", NULL) # older input lists multiply every deviation
  if(!has("ret_sel_devs_additive")) set("ret_sel_devs_additive", NULL)
  if(!has("srv_sel_devs_additive")) set("srv_sel_devs_additive", NULL)
  if(!has("fish_sel_zero_bins")) set("fish_sel_zero_bins", NULL) # older input lists zero no bins
  if(!has("ret_sel_zero_bins")) set("ret_sel_zero_bins", NULL)
  if(!has("srv_sel_zero_bins")) set("srv_sel_zero_bins", NULL)
  if(!has("fishsel_sex_par_offset")) set("fishsel_sex_par_offset", rep(0, n_fish_bc))
  if(!has("srvsel_sex_par_offset")) set("srvsel_sex_par_offset", rep(0, n_srv_bc))
  if(!has("fishsel_sex_scale_offset")) set("fishsel_sex_scale_offset", rep(0, n_fish_bc))
  if(!has("srvsel_sex_scale_offset")) set("srvsel_sex_scale_offset", rep(0, n_srv_bc))
  if(!has("fishsel_sex_apical_offset")) set("fishsel_sex_apical_offset", rep(0, n_fish_bc))
  if(!has("srvsel_sex_apical_offset")) set("srvsel_sex_apical_offset", rep(0, n_srv_bc))
  if(!has("ln_fishsel_sex_scale")) set("ln_fishsel_sex_scale", array(0, dim = c(get("n_regions", envir = env), dim(get("fish_fixed_sel_pars", envir = env))[3], get("n_sexes", envir = env), n_fish_bc)))
  if(!has("ln_srvsel_sex_scale")) set("ln_srvsel_sex_scale", array(0, dim = c(get("n_regions", envir = env), dim(get("srv_fixed_sel_pars", envir = env))[3], get("n_sexes", envir = env), n_srv_bc)))
  if(!has("retsel_sex_par_offset")) set("retsel_sex_par_offset", rep(0, n_fish_bc))
  if(!has("retsel_sex_scale_offset")) set("retsel_sex_scale_offset", rep(0, n_fish_bc))
  if(!has("retsel_sex_apical_offset")) set("retsel_sex_apical_offset", rep(0, n_fish_bc))
  if(!has("ln_retsel_sex_scale")) set("ln_retsel_sex_scale", array(0, dim = c(get("n_regions", envir = env), dim(get("ret_fixed_sel_pars", envir = env))[3], get("n_sexes", envir = env), n_fish_bc)))

  # initial age deviations gained a sex dim. an older array is one curve shared by the sexes, and
  # only the first sex's copy is penalized
  if(length(dim(get("ln_InitDevs", envir = env))) == 3) {
    init3 <- get("ln_InitDevs", envir = env)
    set("ln_InitDevs", array(rep(init3, get("n_sexes", envir = env)), dim = c(dim(init3), get("n_sexes", envir = env))))
  }
  if(!has("init_devs_pen_use")) {
    pen_use <- array(0, dim = dim(get("ln_InitDevs", envir = env)))
    pen_use[,,,1] <- 1
    set("init_devs_pen_use", pen_use)
  }

  # Selectivity penalty weights are now one specification per fleet. Older input
  # lists hold a single named vector shared by every fleet, so replicate it.
  for(data_name in c("fish_sel_pen_wts", "ret_sel_pen_wts", "srv_sel_pen_wts")) {
    if(!has(data_name)) next
    spec <- get(data_name, envir = env)
    if(is.null(names(spec))) {
      # Already per fleet, but predates the per-term normalize switch
      spec <- lapply(spec, function(s) {
        if(is.null(s$normalize)) s$normalize <- TRUE
        s
      })
      set(data_name, spec)
      next
    }
    n_fleets_bc <- if(data_name == "srv_sel_pen_wts") n_srv_bc else n_fish_bc
    spec <- as.list(spec)
    spec$normalize <- TRUE
    set(data_name, rep(list(spec), n_fleets_bc))
  } # end data_name loop

  # Catchability dev stuff
  n_reg_bc <- get("n_regions", envir = env)
  for(prefix in c("fish", "srv")) {
    n_fleet_bc <- get(paste0("n_", prefix, "_fleets"), envir = env)
    if(!has(paste0(prefix, "_q_model"))) set(paste0(prefix, "_q_model"), rep(1, n_fleet_bc))
    if(!has(paste0("ln_", prefix, "_q_devs"))) set(paste0("ln_", prefix, "_q_devs"), NULL)
    if(!has(paste0("map_ln_", prefix, "_q_devs"))) set(paste0("map_ln_", prefix, "_q_devs"), NULL)
    if(!has(paste0("ln_sigma_", prefix, "_q"))) set(paste0("ln_sigma_", prefix, "_q"), array(log(0.1), dim = c(n_reg_bc, n_fleet_bc)))
    if(!has(paste0(prefix, "_q_rho"))) set(paste0(prefix, "_q_rho"), array(0, dim = c(n_reg_bc, n_fleet_bc)))
    if(!has(paste0(prefix, "_q_rw_init_sigma"))) set(paste0(prefix, "_q_rw_init_sigma"), NA)
  } # end prefix loop

  invisible(NULL)
}

#' Handle the optional modules when they were not set up
#'
#' Movement, tagging and the dsem are all optional. A model with one region has no
#' movement to estimate and a model with no tagging data needs none of the tagging
#' settings, so \code{\link{fit_model}} calls those two setups with their off
#' settings rather than requiring the user to. Movement is only defaulted for one
#' region, since more than one has no population dynamics without it. The dsem needs
#' no settings when it was not set up, since the objective skips its density
#' entirely, so the only case to catch is a module that declared \code{"dsem"}
#' without one being given.
#'
#' @param data,parameters,mapping The three lists \code{\link{fit_model}} was given.
#'
#' @return List with \code{data}, \code{par} and \code{map}, unchanged where the
#'   module was already set up.
#'
#' @keywords internal
fill_optional_modules <- function(data,
                                  parameters,
                                  mapping) {

  # a process asked for the dsem but no arrows were given, so its deviations would have no density
  if(length(data$dsem_declared) > 0 && is.null(data$dsem_model)) {
    stop("The ", paste(data$dsem_declared, collapse = ", "), " module declared 'dsem' but no dsem was set up, so those ",
         "deviations have no density. Call Setup_Mod_DSEM with the arrows, or take the declaration back.")
  }

  # lists built before the movement random effects existed have none
  if(!is.null(data$use_fixed_movement) && is.null(data$move_year_re)) {
    for(switch_name in c("move_year_re", "move_age_re", "move_pop_re", "move_seas_re", "move_sex_re", "move_dsem")) data[[switch_name]] <- 0
    data$move_pairs <- matrix(0, nrow = 0, ncol = 2)
    data$move_pe_block <- numeric(0)
    data$move_pop_block <- rep(NA, data$n_pop)
    data$move_year_block <- rep(NA, dim(parameters$move_devs)[4])
    data$move_seas_block <- rep(NA, data$n_seas)
    data$move_age_block <- rep(NA, length(data$ages))
    data$move_sex_block <- rep(NA, data$n_sexes)
    data$move_re_pops <- seq_len(data$n_pop)
    data$move_re_sexes <- seq_len(data$n_sexes)
    data$move_re_years <- seq_along(data$years)
    data$move_re_seas <- seq_len(data$n_seas)
    data$move_re_ages <- seq_along(data$ages)
  }
  # parameter lists built before the correlations existed have none, mapped off
  for(corr_name in c("move_pop_corr_pars", "move_seas_corr_pars", "move_sex_corr_pars")) {
    if(!is.null(data$use_fixed_movement) && is.null(parameters[[corr_name]])) {
      parameters[[corr_name]] <- 0
      mapping[[corr_name]] <- factor(NA)
    }
  } # end corr_name loop

  need_move <- is.null(data$use_fixed_movement) # the field Setup_Mod_Movement always writes
  need_tag <- is.null(data$use_conv_fish_tagging) # likewise for Setup_Mod_Tagging

  if(!need_move && !need_tag) return(list(data = data, par = parameters, map = mapping))

  if(need_move && data$n_regions > 1) {
    stop("Setup_Mod_Movement was not called and n_regions is ", data$n_regions, ", so nothing moves fish ",
         "between regions and the population dynamics are not defined. Call it, or use one region.")
  }

  il <- list(data = data, par = parameters, map = mapping, verbose = FALSE, store_config = FALSE)

  # one region, so movement is the identity and every movement parameter is mapped off
  if(need_move) il <- Setup_Mod_Movement(il, use_fixed_movement = 1)
  if(need_tag) il <- Setup_Mod_Tagging(il) # every fleet off, so the tagging likelihood drops out

  return(list(data = il$data, par = il$par, map = il$map))

} # end function
