# Shared helpers
#
# Helpers for building and inspecting the input_list during setup, including message collection, type
# coercion, safe extraction, year extension, and switching a data source off.

# Selectivity Penalty Weights -----------------------------------------------

#' Fill in a selectivity penalty weight specification
#'
#' Helper function that turns a user's selectivity penalty weights into the full named list
#' read by \code{\link{Get_Selex_Smoothness_Penalty}}, one per fleet.
#'
#' @param pen_wts Named numeric vector or list of weights, or \code{NULL} for no penalties.
#'   Names can be \code{"smooth_bin_curve"}, \code{"smooth_bin_diff"},
#'   \code{"smooth_yr_diff"}, \code{"smooth_yr_curve"}, \code{"smooth_dome"} and
#'   \code{"smooth_mean_center"}, each a scalar or one value per model year (default
#'   \code{0}), plus \code{"bin_range"} (the first and last bin the penalties act over) and
#'   \code{"normalize"} (default \code{TRUE}). An unnamed list with
#'   one specification per fleet gives each fleet its own.
#' @param n_fleets Number of fleets (default = \code{1}).
#'
#' @return List of length \code{n_fleets}, each a named list with the six penalty weights,
#'   \code{normalize}, plus \code{bin_range} when given.
#'
#' @keywords internal
resolve_sel_pen_wts <- function(pen_wts, n_fleets = 1) {

  # penalty terms and options
  term_names <- c("smooth_bin_curve", "smooth_bin_diff", "smooth_yr_diff", "smooth_yr_curve", "smooth_dome", "smooth_mean_center")
  allowed <- c(term_names, "bin_range", "normalize")

  # fill in one fleet's penalties, zero where not given
  resolve_one <- function(spec) {

    out <- stats::setNames(vector("list", length(allowed)), allowed)
    for(term_name in term_names) {
      out[[term_name]] <- 0
    } # end term_name loop
    out$bin_range <- NULL
    out$normalize <- TRUE

    # NULL or an empty list both mean this fleet has no penalties
    if(is.null(spec) || length(spec) == 0) return(out)

    if(is.null(names(spec)) || !all(names(spec) %in% allowed)) {
      stop("pen_wts must be a named numeric vector/list with names in: ", paste(allowed, collapse = ", "))
    }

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
    out <- vector("list", n_fleets)
    for(f in 1:n_fleets) {
      out[[f]] <- resolve_one(pen_wts[[f]])
    } # end f loop
    return(out)
  }

  return(rep(list(resolve_one(pen_wts)), n_fleets))

} # end function

# Messages and Safe Access --------------------------------------------------

#' Add a message to the setup messages
#'
#' Helper function that pastes its arguments into one string and adds it to
#' \code{messages_list}, which the setup functions print at the end when \code{verbose} is
#' on.
#'
#' @param ... Character strings, pasted with \code{sep = ""}.
#'
#' @return The updated \code{messages_list}, invisibly.
#'
#' @keywords internal
collect_message <- function(...) {
  # the setup functions open a fresh messages_list, but their helpers can be called directly, so
  # start one here rather than failing when there is none
  if(!exists("messages_list", inherits = TRUE)) messages_list <<- character(0)
  messages_list <<- c(messages_list, paste(..., sep = ""))
} # end function

#' Extract a named element from a list, or zero
#'
#' Helper function that returns a named element when it exists and is not \code{NULL}, and
#' \code{0} otherwise, so a missing report field adds nothing to a likelihood sum.
#'
#' @param obj Named list, such as the report of a fitted model.
#' @param name Element name.
#'
#' @return \code{obj[[name]]}, or \code{0}.
#'
#' @keywords internal
safe_extract <- function(obj, name) {
  if(name %in% names(obj) && !is.null(obj[[name]])) {
    return(obj[[name]])
  } else {
    return(0)
  }
} # end function

# Parameter and Map Checks --------------------------------------------------

#' Check every parameter against the length of its map
#'
#' Helper function that stops setup when a parameter and its map differ in length, which is
#' usually a starting value given at the wrong shape. A map with no parameter of that name
#' is also reported.
#'
#' @param parameters Parameter list.
#' @param mapping Map list.
#'
#' @return \code{invisible(NULL)}.
#'
#' @keywords internal
check_par_map_lengths <- function(parameters, mapping) {

  if(is.null(mapping) || length(mapping) == 0) return(invisible(NULL))

  problems <- character()
  for(par_name in names(mapping)) {
    tmp_map <- mapping[[par_name]]
    if(is.null(tmp_map) || length(tmp_map) == 0) next
    if(!par_name %in% names(parameters)) {
      problems <- c(problems, sprintf("map '%s' has no parameter of that name", par_name))
      next
    }
    n_par <- length(parameters[[par_name]])
    if(length(tmp_map) != n_par) {
      problems <- c(problems, sprintf("'%s' is length %d against a map of length %d",
                                      par_name, n_par, length(tmp_map)))
    }
  } # end par_name loop

  if(length(problems) > 0) {
    stop("parameters and their maps disagree on length. This is usually a starting ",
         "value supplied at the wrong shape.\n  ", paste(problems, collapse = "\n  "))
  }

  invisible(NULL)

} # end function

#' Use a starting value after checking its shape
#'
#' Helper function used by every \code{Setup_Mod_*} function to replace a parameter's
#' default with a user's starting value. The default has the shape the model expects, so a
#' starting value of another shape stops setup with a message naming the parameter.
#'
#' @param default Parameter as built by the setup function.
#' @param starting_values List of user starting values.
#' @param par_name Name of the parameter.
#'
#' @return \code{starting_values[[par_name]]} when it is given and has the right shape,
#'   otherwise \code{default}.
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
  if(length(supplied) == 1 && length(default) > 1) {
    hint <- paste0(" Recycle it with rep(", par_name, ", ", length(default), ") if every element takes the same value.")
  } else {
    hint <- ""
  }

  if(!is.null(dim(default)) && !is.null(dim(supplied))) {
    wrong <- !identical(as.integer(dim(supplied)), as.integer(dim(default)))
  } else {
    wrong <- length(supplied) != length(default)
  }

  if(wrong) {
    stop("starting value for ", par_name, " is ", shape(supplied), " where the model expects ",
         shape(default), ".", hint)
  }

  return(supplied)

} # end function

# Year and Data Extension ---------------------------------------------------

#' Extend an array along its year dimension
#'
#' Helper function that adds years to the end of an array, such as the biological,
#' selectivity and sample size arrays in closed loop simulations.
#'
#' @param arr Array to extend.
#' @param n_years Number of years to add.
#' @param yr_dim Index of the year dimension.
#' @param fill How the added years are filled (default = \code{"zeros"}). Options:
#'   \itemize{
#'     \item \code{"zeros"}: Zeros
#'     \item \code{"last"}: The last year with any value that is not \code{NA}, or \code{NA}
#'       when there is none
#'     \item \code{"mean"}: The mean across years of each element, leaving out zeros and
#'       \code{NA} (zero when nothing is left)
#'     \item \code{"F_pattern"}: Zeros, which tells
#'       \code{\link{predict_sim_fish_iss_fmort}} to update the sample sizes from projected
#'       fishing mortality
#'     \item A number or array: That value, recycled
#'   }
#'
#' @return Array with \code{n_years} more years in \code{yr_dim}. Dimension labels are kept,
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
    } # end i loop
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
      } # end i loop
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

  # join along the year dim, so put years last, stack the two arrays, then put years back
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

} # end function

#' Turn off data in some years
#'
#' Sets the \code{Use} indicators of the chosen data sources to \code{0} in the given years,
#' and removes conventional tag cohorts released in those years. This is used in a
#' retrospective analysis and in closed loop simulations to leave data out of the estimation
#' model without changing the observations.
#'
#' @param data List of data from the \code{Setup_Mod_*} functions.
#' @param unused_years Year indices to turn off (required). Indices outside
#'   \code{1:length(data$years)} are ignored.
#' @param what Data sources to turn off (default = all of them). Options:
#'   \itemize{
#'     \item \code{"Catch"}, \code{"Catch_pop"}: \code{UseCatch}, \code{UseCatch_pop}
#'     \item \code{"Discard"}, \code{"Discard_pop"}: \code{UseDiscard},
#'       \code{UseDiscard_pop}
#'     \item \code{"FishIdx"}, \code{"FishIdx_pop"}: \code{UseFishIdx},
#'       \code{UseFishIdx_pop}
#'     \item \code{"FishAgeComps"}, \code{"FishAgeComps_pop"}, \code{"FishLenComps"},
#'       \code{"FishLenComps_pop"}: The matching fishery composition indicators
#'     \item \code{"FishAgeComps_discard"}, \code{"FishAgeComps_discard_pop"},
#'       \code{"FishLenComps_discard"}, \code{"FishLenComps_discard_pop"}: The matching
#'       discard composition indicators
#'     \item \code{"SrvIdx"}, \code{"SrvIdx_pop"}: \code{UseSrvIdx}, \code{UseSrvIdx_pop}
#'     \item \code{"SrvAgeComps"}, \code{"SrvAgeComps_pop"}, \code{"SrvLenComps"},
#'       \code{"SrvLenComps_pop"}: The matching survey composition indicators
#'     \item \code{"conv_tagging"}: Tag cohorts released in \code{unused_years} are removed
#'       from \code{conv_tagged_fish}, \code{obs_conv_tag_fish_recap} and
#'       \code{conv_tag_release_indicator}, and \code{n_conv_tag_cohorts} is updated. Only
#'       used when any \code{use_conv_fish_tagging = 1}
#'   }
#'
#' @return Updated \code{data} with the chosen indicators set to \code{0} in
#'   \code{unused_years}, and tag cohorts from those years removed.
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
      data <- keep_tag_cohorts(data, seq_len(nrow(data$conv_tag_release_indicator))[-tags_to_remove])
    }
  }

  return(data)

} # end function

# Option Parsing ------------------------------------------------------------

#' Convert option names to integer codes
#'
#' Helper function that converts option names to their integer codes through a named lookup,
#' while numeric input is returned as given. Arrays keep their dimensions, and a name not in
#' the lookup stops with the valid options.
#'
#' @param x Option names or codes, as a vector or array.
#' @param lookup Named list or vector of codes, such as
#'   \code{list(none = 999, Multinomial = 0)}.
#'
#' @return Numeric vector or array with the same shape as \code{x}, without names.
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

} # end function

#' Convert integer codes to option names
#'
#' Helper function that lets an option checked by name also take its integer code. Anything
#' that is not numeric is returned as given, and a code shared by two names, such as
#' \code{1} for \code{"iid"} and \code{"dsem"}, returns the first name.
#'
#' @param x Option names, integer codes, or \code{NULL}.
#' @param lookup Named vector or list of codes, such as
#'   \code{c(none = 0, vb_schnute = 1, richards = 2)}.
#' @param option_name Option name used in the error message.
#'
#' @return \code{x} as option names, keeping its names and dimensions.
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

#' Build a bin selection array for each fleet
#'
#' Helper function that turns a per-fleet selection of bins into the
#' \code{[n_bins x n_fleets]} array of 0/1 weights read by the objective. It is used for the
#' ages in an index (\code{fish_idx_ages}, \code{srv_idx_ages}), and for the bins a
#' composition is fit over (the \code{*_bins} arguments).
#'
#' @param idx_bins List with one element per fleet (bin indices, or \code{NULL} for all
#'   bins), an array \code{[n_bins x n_fleets]}, or \code{NULL} for all bins.
#' @param n_bins Number of bins, model ages for an index and observed bins for a composition.
#' @param n_fleets Number of fleets.
#' @param what Name used in error messages.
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

} # end function

#' Check the coefficient of variation and correlation of a multivariate normal index
#'
#' @param idx_cv Coefficient of variation \code{[n_fleets]}, \code{NA} for fleets without one,
#'   or \code{NULL}.
#' @param idx_corr Correlation between observations \code{[n_fleets]}, or \code{NULL}.
#' @param like_type_vals Index likelihood codes \code{[n_fleets]}.
#' @param n_fleets Number of fleets.
#' @param what Index name for error messages, \code{"FishIdx"} or \code{"SrvIdx"}.
#'
#' @return List with \code{cv} and \code{corr}, each \code{[n_fleets]} and \code{NA} for
#'   fleets without them.
#'
#' @keywords internal
parse_idx_cv_corr <- function(idx_cv, idx_corr, like_type_vals, n_fleets, what) {

  # not used
  if(is.null(idx_cv) && is.null(idx_corr)) return(list(cv = rep(NA, n_fleets), corr = rep(NA, n_fleets)))

  if(length(idx_cv) != n_fleets || length(idx_corr) != n_fleets) stop(what, "_CV and ", what, "_Corr must both be supplied, with one value per fleet (NA for fleets without one).")
  if(any(is.na(idx_cv) != is.na(idx_corr))) stop(what, "_CV and ", what, "_Corr must be supplied for the same fleets.")

  for(f in seq_len(n_fleets)) {
    if(is.na(idx_cv[f])) next
    if(like_type_vals[f] != 2) stop(what, "_CV is supplied for fleet ", f, ", whose index likelihood is not mvn.")
    if(idx_cv[f] <= 0) stop(what, "_CV for fleet ", f, " must be greater than 0.")
    if(idx_corr[f] < 0 || idx_corr[f] >= 1) stop(what, "_Corr for fleet ", f, " must be from 0 to less than 1.")
  } # end f loop

  return(list(cv = idx_cv, corr = idx_corr))

} # end function

#' Build an index covariance from standard errors and one correlation
#'
#' @param idx_se Index standard errors, arithmetic scale \code{[n_regions x n_years x n_seas]}.
#' @param use_idx Use indicators, the same dimensions.
#' @param idx_corr Correlation between any two observations.
#' @param f Fleet number, for error messages.
#' @param what Index name for error messages, \code{"FishIdx"} or \code{"SrvIdx"}.
#'
#' @return Covariance matrix with one row per fitted observation, in the order of
#'   \code{use_idx}.
#'
#' @keywords internal
build_corr_cov <- function(idx_se, use_idx, idx_corr, f, what) {

  if(idx_corr < 0 || idx_corr >= 1) stop(what, "_Corr for fleet ", f, " must be from 0 to less than 1.")

  # sd of each fitted observation
  obs_sd <- idx_se[which(use_idx == 1)]
  if(any(is.na(obs_sd)) || any(obs_sd <= 0)) stop("Obs", what, "_SE for fleet ", f, " must be greater than 0 for every fitted observation when ", what, "_Corr is supplied.")

  # same correlation for every pair of observations
  corr_mat <- array(idx_corr, dim = c(length(obs_sd), length(obs_sd)))
  diag(corr_mat) <- 1

  return(corr_mat * outer(obs_sd, obs_sd))

} # end function

#' Check the fixed covariance matrices of a multivariate normal index
#'
#' Helper function that checks each fleet's covariance matrix once at setup. Each matrix
#' must be square, symmetric and positive definite, with one row per fitted observation,
#' ordered as they appear in the fleet's \code{Use} array (region varying fastest, then
#' year, then season), since \code{RTMB::dmvnorm} reads only the lower triangle and gives
#' \code{NaN} for a matrix that is not positive definite.
#'
#' @param cov_list List with one covariance matrix (or \code{NULL}) per fleet, or
#'   \code{NULL}.
#' @param like_type_vals Index likelihood code of each fleet, where only \code{2}
#'   (multivariate normal) needs a matrix.
#' @param use_arr Index indicator array \code{[n_regions x n_years x n_seas x n_fleets]}.
#' @param n_fleets Number of fleets.
#' @param what Name used in error messages.
#'
#' @return List with the checked covariance matrix of each multivariate normal fleet, and
#'   \code{NULL} for the other fleets.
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

} # end function

# Selectivity Validation and Setup ------------------------------------------

#' Check a selectivity parameter penalty table
#'
#' Helper function that checks the table read by \code{\link{get_selex_fixed_penalty}}, and
#' turns its \code{par} column into a list so a row can name one parameter or several.
#'
#' @param selex_penalty Data frame with columns \code{region}, \code{fleet}, \code{block},
#'   \code{sex}, \code{par} and \code{wt}, or \code{NULL}.
#' @param use_flag Whether the penalty is used, where \code{0} returns the table unchecked.
#' @param what Name used in error messages.
#'
#' @return The checked table with \code{par} as a list column, or the input when
#'   \code{use_flag = 0}.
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

} # end function

#' Check the type column of a selectivity prior table
#'
#' Helper function that checks the optional \code{type} column read by
#' \code{\link{get_selex_prior}}, which takes \code{"par"} (the default with no column),
#' \code{"par_normal"} or \code{"value"}. On \code{"value"} rows, \code{par} indexes the
#' selectivity bins and \code{block} must be one of the fleet's blocks.
#'
#' @param selex_prior Data frame with columns \code{region}, \code{fleet}, \code{block},
#'   \code{sex}, \code{par}, \code{mu}, \code{sd} and, optionally, \code{type}, or
#'   \code{NULL}.
#' @param use_flag Whether the prior is used, where \code{0} returns the table unchecked.
#' @param what Name used in error messages.
#' @param sel_blocks Selectivity blocks \code{[n_regions x n_years x n_fleets]}.
#' @param n_bins Number of ages or lengths the selectivity is on.
#'
#' @return The checked table, or the input when \code{use_flag = 0}.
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
    if(!selex_prior$block[i] %in% sel_blocks[selex_prior$region[i], , selex_prior$fleet[i]]) {
      stop(what, "$block does not exist in the block map for region ", selex_prior$region[i], ", fleet ", selex_prior$fleet[i], " on a row with type = 'value'.")
    }
  } # end i loop

  return(selex_prior)

} # end function

#' Set up the bins selectivity is standardized over
#'
#' Helper function that records which bins the mean-one standardization of selectivity
#' averages over for each fleet. Every bin is the default, while a fleet whose catchability
#' is defined against part of the bin range is standardized over that part.
#'
#' @param input_list Input list with \code{$data}.
#' @param sel_norm_bins List with one element per fleet (bin indices, or \code{NULL} for all
#'   bins), or \code{NULL} for all bins.
#' @param prefix Selectivity type, \code{"fish"}, \code{"ret"} or \code{"srv"}.
#' @param n_fleets Number of fleets.
#' @param bins Number of bins.
#'
#' @return Updated \code{input_list} with \code{$data$<prefix>_sel_norm_bins}.
#'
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

} # end function

#' Check whether semi-parametric selectivity is mean standardized
#'
#' Helper function that checks whether each fleet's semi-parametric selectivity is divided
#' by its mean over all years and bins. This can only be turned off for fleets with
#' \code{"3dmarg"}, \code{"3dcond"} or \code{"2dar1"} deviations, and not for
#' \code{"nonpar"} selectivity.
#'
#' @param sel_mean_std Standardization for each fleet, \code{"none"} (\code{0}) or
#'   \code{"all_years"} (\code{1}).
#' @param cont_tv_mat Time variation of each region and fleet \code{[n_regions x n_fleets]}.
#' @param sel_model_arr Selectivity forms \code{[n_regions x n_years x n_fleets]}.
#' @param n_fleets Number of fleets.
#' @param what Argument name used in messages.
#' @param fleet_label Fleet label used in messages.
#'
#' @return Numeric vector \code{[n_fleets]} of 0/1 flags.
#'
#' @keywords internal
setup_sel_mean_std <- function(sel_mean_std, cont_tv_mat, sel_model_arr, n_fleets, what, fleet_label) {

  check_fleet_spec_length(sel_mean_std, n_fleets, what)

  # can be a name or an integer code
  std_lookup <- list(none = 0, all_years = 1)
  sel_mean_std <- convert_to_name(sel_mean_std, std_lookup, what)
  if(!all(sel_mean_std %in% names(std_lookup))) stop(what, " is not correctly specified. This needs to be one of these for every fleet: ", paste(names(std_lookup), collapse = ", "))

  for(f in seq_len(n_fleets)) {
    if(sel_mean_std[f] == "all_years") next
    if(!any(cont_tv_mat[,f] %in% 3:5)) stop(what, " is none for ", fleet_label, " ", f, ", but only semi-parametric deviations (3dmarg, 3dcond or 2dar1) can be left unstandardized. Use all_years for this fleet.")
    if(any(sel_model_arr[,,f] == 5)) stop(what, " is none for ", fleet_label, " ", f, ", but nonpar selectivity is always standardized over all years. Use nonparfree (not standardized) or nonparlog (standardized within each year) instead.")
    collect_message("Semi-parametric selectivity for ", fleet_label, " ", f, " is not mean standardized")
  } # end f loop

  convert_to_numeric(sel_mean_std, std_lookup)
}

#' Set up selectivity bin deviations for one selectivity type
#'
#' Helper function that builds the bin deviation parameters, their map and their process
#' error parameters. A bin named here gets a freely estimated selectivity value each year in
#' place of the value from the fleet's functional form.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param bin_dev_bins List with one element per fleet (bins to replace, or \code{NULL} for
#'   none), or \code{NULL} for none.
#' @param pe_model Process error of the bin deviations for each fleet, \code{"none"},
#'   \code{"iid"} or \code{"rw"}.
#' @param prefix Selectivity type, \code{"fish"}, \code{"ret"} or \code{"srv"}.
#' @param n_fleets Number of fleets.
#' @param bins Number of age or length bins.
#' @param starting_values List of user starting values (default = \code{list()}).
#'
#' @return Updated \code{input_list} with the bin deviation parameters, map and data.
#'
#' @keywords internal
setup_sel_bin_devs <- function(input_list, bin_dev_bins, pe_model, prefix, n_fleets, bins, starting_values = list()) {

  # names of the parameters and data fields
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

  # starting values
  if(dev_par_name %in% names(starting_values)) {
    input_list$par[[dev_par_name]] <- starting_values[[dev_par_name]]
  } else {
    input_list$par[[dev_par_name]] <- array(0, dim = c(input_list$data$n_regions, n_yrs_dev, bins, input_list$data$n_sexes, n_fleets))
  }

  if(pe_par_name %in% names(starting_values)) {
    input_list$par[[pe_par_name]] <- starting_values[[pe_par_name]]
  } else {
    input_list$par[[pe_par_name]] <- array(0, dim = c(input_list$data$n_regions, bins, input_list$data$n_sexes, n_fleets))
  }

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

  # input into data
  input_list$data[[dev_bins_field]] <- bins_arr
  input_list$data[[cont_tv_field]] <- pe_vals
  input_list$data[[paste0("map_", dev_par_name)]] <- map_dev

  return(input_list)

} # end function

#' Set starting values for the double normal peak
#'
#' Helper function that starts the peak of every double normal fleet in the middle of the
#' bin range, since a peak left at zero gives a \code{NaN} curve when the first bin is zero.
#' Under a par sex offset, the sexes after the first hold offsets and stay at zero.
#'
#' @param pars Selectivity parameters \code{[n_regions x n_pars x n_blocks x n_sexes x
#'   n_fleets]}.
#' @param sel_model_arr Selectivity forms \code{[n_regions x n_years x n_fleets]}.
#' @param bin_vec Bins selectivity is evaluated over.
#' @param sex_offset Sex offset of each fleet (default = \code{NULL}).
#'
#' @return Updated \code{pars}.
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
  return(pars)

} # end seed_dbnrml_peak

#' Check the raw double normal limb flags
#'
#' Helper function that checks the 0/1 flags for the raw double normal limbs.
#'
#' @param x Flags \code{[n_fleets x 2]}, or \code{NULL}.
#' @param n_fleets Number of fleets.
#' @param what Argument name used in messages.
#'
#' @return Integer matrix \code{[n_fleets x 2]}, all zero for \code{NULL}.
#'
#' @keywords internal
setup_dbnrml_raw <- function(x, n_fleets, what) {
  if(is.null(x)) return(array(0, dim = c(n_fleets, 2)))
  x <- array(as.numeric(x), dim = c(n_fleets, 2))
  if(!all(x %in% c(0, 1))) stop(what, " must hold 0/1 values")
  return(x)
} # end function

#' Set up selectivity sex offsets for one selectivity type
#'
#' Helper function that reads each fleet's sex offset, stores the flags, and builds the
#' scale offset parameters and their map. A \code{"par"} offset makes the parameters of the
#' later sexes offsets on the first sex's parameters, a \code{"scale"} offset is a constant
#' log-scale offset on a later sex's whole curve, and an \code{"apical"} offset is an offset
#' on the height of the double normal, each estimated by region and block.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param sex_offset Sex offset of each fleet, \code{"none"}, \code{"par"}, \code{"scale"},
#'   \code{"par_scale"}, \code{"apical"} or \code{"par_apical"}.
#' @param prefix Selectivity type, \code{"fish"}, \code{"ret"} or \code{"srv"}.
#' @param n_fleets Number of fleets.
#' @param fleet_label Fleet label used in messages.
#' @param sel_model_arr Selectivity forms \code{[n_regions x n_years x n_fleets]}, used to
#'   refuse a scale offset on the mean-standardized forms (\code{5} and \code{9}) and an
#'   apical offset on any form but the double normal.
#' @param cont_tv_mat Time variation of each region and fleet \code{[n_regions x n_fleets]},
#'   used to refuse a scale offset under the semi-parametric forms (\code{3} to \code{5}).
#' @param max_blks Maximum number of selectivity blocks.
#' @param sel_blocks Selectivity blocks \code{[n_regions x n_years x n_fleets]}, so offsets
#'   are only estimated for the blocks a fleet has (default = \code{NULL}).
#' @param fixed_spec Fixed parameter specification of each fleet (default = \code{NULL}),
#'   used to refuse a par offset with \code{"est_shared_s"} or \code{"est_shared_r_s"}.
#' @param starting_values List of user starting values (default = \code{list()}).
#' @param sel_mean_std Whether each fleet's semi-parametric selectivity is mean
#'   standardized, \code{0} or \code{1} (default = \code{1} for every fleet). A scale offset
#'   is allowed when it is not.
#'
#' @return Updated \code{input_list} with the offset flags, scale parameters and map.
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
  starting_values = list(),
  sel_mean_std = rep(1, n_fleets)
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
  if(!is.null(fixed_spec)) {
    for(f in seq_len(n_fleets)) {
      if(par_flag[f] == 1 && fixed_spec[f] %in% c("est_shared_s", "est_shared_r_s")) {
        stop(prefix, "_sel_sex_offset for ", fleet_label, " ", f, " requests a par offset, but its fixed-parameter specification shares the sex slots, which would read the first sex's parameters as their own offsets. Use est_all or est_shared_r with a par offset.")
      }
    } # end f loop
  }

  # a constant multiplier on the curve cancels out when the non-parametric and semi-parametric
  # forms standardize the curve to a mean of one
  for(f in seq_len(n_fleets)) {
    if(scale_flag[f] == 0) next
    if(any(sel_model_arr[,,f] %in% c(5, 9))) stop(prefix, "_sel_sex_offset for ", fleet_label, " ", f, " requests a scale offset, but its non-parametric form is mean-standardized, which cancels a constant multiplier. Use the par offset instead.")
    if(sel_mean_std[f] == 1 && any(cont_tv_mat[,f] %in% 3:5)) stop(prefix, "_sel_sex_offset for ", fleet_label, " ", f, " requests a scale offset, but its semi-parametric time variation is mean-standardized, which cancels a constant multiplier. Use the par offset instead.")
  } # end f loop

  if(sex_scale_par_name %in% names(starting_values)) {
    input_list$par[[sex_scale_par_name]] <- starting_values[[sex_scale_par_name]]
  } else {
    input_list$par[[sex_scale_par_name]] <- array(0, dim = c(input_list$data$n_regions, max_blks, input_list$data$n_sexes, n_fleets))
  }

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
  for(f in seq_len(n_fleets)) {
    if(sex_offset[f] != "none") collect_message("Selectivity sex offset for ", fleet_label, " ", f, " is: ", sex_offset[f])
  } # end f loop

  return(input_list)

} # end function

#' Assign a value to the cells of one selectivity block
#'
#' Helper function that sets every region and year cell of one fleet in a given selectivity
#' block. It indexes with a logical matrix, since \code{which()} on a region by year matrix
#' gives positions rather than years, which writes the wrong years in a spatial model.
#'
#' @param arr Array \code{[n_regions x n_years x n_fleets]} to write into.
#' @param blocks_arr Selectivity blocks \code{[n_regions x n_years x n_fleets]}.
#' @param fleet Index of the fleet.
#' @param block Selectivity block to match.
#' @param value Number to assign.
#'
#' @return Updated \code{arr}.
#'
#' @keywords internal
assign_sel_block <- function(arr, blocks_arr, fleet, block, value) {
  slice <- arr[, , fleet]
  slice[blocks_arr[, , fleet] == block] <- value
  arr[, , fleet] <- slice
  return(arr)
} # end function


#' Expand a fleet-specific ageing error matrix to its full array
#'
#' Helper function used for \code{AgeingError_fish} and \code{AgeingError_srv}, which let
#' each fleet have its own ageing error, with the shared \code{AgeingError} as the default.
#' Every fleet must have the same observed ages.
#'
#' @param x Ageing error \code{[n_ages x n_obs_ages x n_fleets]} (constant over time) or
#'   \code{[n_years x n_ages x n_obs_ages x n_fleets]} (time-varying), or \code{NULL} for
#'   the shared matrix.
#' @param shared The shared ageing error \code{[n_years x n_ages x n_obs_ages]}.
#' @param n_fleets Number of fleets.
#' @param what Argument name used in messages.
#'
#' @return Array \code{[n_years x n_ages x n_obs_ages x n_fleets]}.
#'
#' @keywords internal
expand_fleet_ageing_error <- function(x, shared, n_fleets, what) {

  # dimensions, from the ageing error every fleet shares
  n_years <- dim(shared)[1]
  n_ages <- dim(shared)[2]
  n_obs_ages <- dim(shared)[3]
  out <- array(0, dim = c(n_years, n_ages, n_obs_ages, n_fleets))

  if(is.null(x)) {   # no fleet-specific matrices, so every fleet reads the shared one
    for(f in seq_len(n_fleets)) {
      out[,,,f] <- shared
    } # end f loop
    return(out)
  }

  x_dim <- dim(x)
  if(length(x_dim) == 3) {          # time-invariant, fleet-specific
    if(x_dim[3] != n_fleets) stop(what, " has ", x_dim[3], " fleets but the model has ", n_fleets, ".")
    if(x_dim[1] != n_ages || x_dim[2] != n_obs_ages) {
      stop(what, " slices must be ", n_ages, " model ages by ", n_obs_ages, " observed ages, matching AgeingError, but are ", x_dim[1], " by ", x_dim[2], ".")
    }
    for(f in seq_len(n_fleets)) {
      check_bin_map(x[,,f], n_ages, paste0(what, " fleet ", f), strict = FALSE, tol = 0.05)
      for(i in seq_len(n_years)) {
        out[i,,,f] <- x[,,f]
      } # end i loop
    } # end f loop
    collect_message(what, " is fleet specific and time invariant")
    return(out)
  }

  if(length(x_dim) == 4) {          # time-varying, fleet-specific
    if(x_dim[4] != n_fleets) stop(what, " has ", x_dim[4], " fleets but the model has ", n_fleets, ".")
    if(x_dim[1] != n_years) stop(what, " has ", x_dim[1], " years but the model has ", n_years, ".")
    if(x_dim[2] != n_ages || x_dim[3] != n_obs_ages) {
      stop(what, " slices must be ", n_ages, " model ages by ", n_obs_ages, " observed ages, matching AgeingError, but are ", x_dim[2], " by ", x_dim[3], ".")
    }
    for(f in seq_len(n_fleets)) {
      for(i in seq_len(n_years)) {
        check_bin_map(x[i,,,f], n_ages, paste0(what, " fleet ", f, " year ", i), strict = FALSE, tol = 0.05)
      } # end i loop
    } # end f loop
    collect_message(what, " is fleet specific and time varying")
    return(array(as.numeric(x), dim = c(n_years, n_ages, n_obs_ages, n_fleets)))
  }

  stop(what, " must be NULL, a 3D array [n_ages x n_obs_ages x n_fleets], or a 4D array [n_years x n_ages x n_obs_ages x n_fleets].")

} # end function

#' Read the fleet-specific ageing error of a fitted model
#'
#' Helper function used by the diagnostics to read the same ageing error the objective read.
#' A model fit before \code{AgeingError_fish} and \code{AgeingError_srv} existed has only
#' the shared matrix, which is repeated across fleets.
#'
#' @param data List of data from the fitted model.
#' @param shared The shared ageing error \code{[n_years x n_ages x n_obs_ages]}.
#' @param which Fleet type, \code{"fish"} or \code{"srv"}.
#'
#' @return Array \code{[n_years x n_ages x n_obs_ages x n_fleets]}.
#'
#' @keywords internal
fleet_ageing_error <- function(data, shared, which) {

  ae_name <- paste0("AgeingError_", which)
  n_fleets <- if(which == "srv") data$n_srv_fleets else data$n_fish_fleets
  if(!is.null(data[[ae_name]])) return(data[[ae_name]])
  out <- array(0, dim = c(dim(shared), n_fleets))
  for(f in seq_len(n_fleets)) {
    out[,,,f] <- shared
  } # end f loop
  return(out)

} # end function

#' Move an unused at-age input onto the observed ages
#'
#' Helper function for fits made before the at-age data sources were on the observed ages,
#' which hold their unused inputs on the model ages. An unused input is replaced by a
#' placeholder on the observed ages, while a data source the fit uses is returned as given.
#'
#' @param x The array, or \code{NULL}.
#' @param used Whether the fitted model uses this data source.
#' @param age_dim Position of the age dimension in \code{x}.
#' @param n_obs_ages Number of observed ages.
#' @param fill Value of the placeholder (default = \code{0}).
#'
#' @return \code{x}, or an array of \code{fill} shaped like \code{x} on \code{n_obs_ages}
#'   ages.
#'
#' @keywords internal
unused_at_age_on_obs_ages <- function(x, used, age_dim, n_obs_ages, fill = 0) {
  x_dim <- dim(x)
  if(is.null(x_dim) || used || x_dim[age_dim] == n_obs_ages) return(x)
  x_dim[age_dim] <- n_obs_ages
  return(array(fill, dim = x_dim))
} # end function

#' Set up the at-age residual correlation in the operating model
#'
#' Helper function that stores the correlation form and the unconstrained correlations of
#' one at-age data source under the names the estimation model uses, so the values from a
#' fit pass straight through.
#'
#' @param sim_list Simulation list with \code{n_regions}, \code{n_sexes} and
#'   \code{n_obs_ages}.
#' @param tag Data source, \code{"catch"}, \code{"discard"} or \code{"srv_idx"}.
#' @param corr Correlation form of each fleet, \code{"iid"}, \code{"1dar1"}, \code{"us"} or
#'   \code{"2dar1"} (or codes \code{0} to \code{3}), where \code{NULL} is \code{"iid"}.
#' @param rho Unconstrained correlation across ages \code{[n_regions x n_sexes x n_fleets]},
#'   or \code{NULL} for zero.
#' @param rho_year Unconstrained correlation across years \code{[n_regions x n_sexes x
#'   n_fleets]}, or \code{NULL} for zero.
#' @param us_pars Unconstrained parameters of the unstructured correlation, by pair, region,
#'   sex and fleet, or \code{NULL} for zero.
#' @param n_fleets Number of fleets.
#' @param pop Whether the data source is population-specific, with a leading population
#'   dimension (default = \code{FALSE}).
#'
#' @return Updated \code{sim_list} with \code{AgeObsCorr_<tag>}, \code{trans_rho_<tag>},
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

} # end function

#' Check that a 2d logistic normal composition is joint by sex
#'
#' Helper function that stops operating model setup when a 2d logistic normal composition is
#' not joint across sexes, since the 2d form correlates bins within and across sexes. The
#' estimation model refuses the same pairing.
#'
#' @param comp_like Likelihood code of each fleet, where \code{4} and \code{7} are the 2d
#'   forms.
#' @param comp_type Composition type by year and fleet, or by fleet.
#' @param like_name Name of the likelihood argument, for the message.
#' @param type_name Name of the composition type argument, for the message.
#'
#' @return \code{NULL}, invisibly.
#'
#' @keywords internal
check_sim_2d_comp <- function(comp_like, comp_type, like_name, type_name) {

  for(f in which(comp_like %in% c(4, 7))) {
    type_f <- if(is.null(dim(comp_type))) comp_type[f] else comp_type[,f] # every year of this fleet
    if(any(type_f %in% c(0, 1))) {
      stop(like_name, " is a 2d logistic normal for fleet ", f, ", which correlates the bins across sexes and so ",
           "reads one composition stacked over sexes. Set ", type_name, " to 'spltRjntS' (joint by sex) in every ",
           "year the fleet is drawn, as the estimation model requires.")
    }
  } # end f loop

  invisible(NULL)

} # end check_sim_2d_comp

#' Store the estimated part of an index sd in the operating model
#'
#' Helper function that stores the index sd form and its estimated part, so the operating
#' model draws at the same combination of reported and estimated error the estimation model
#' uses, and the reported errors it passes to a refit are the ones the fit read.
#'
#' @param sim_list Simulation list.
#' @param data_name Index, \code{"FishIdx"}, \code{"FishIdx_pop"}, \code{"SrvIdx"} or
#'   \code{"SrvIdx_pop"}.
#' @param form Sd form, code \code{0} to \code{3} (see \code{\link{combine_idx_sd}}).
#' @param ln_sigma Estimated part of the sd for each fleet, log scale, or \code{NULL} under
#'   form \code{0}.
#' @param n_fleets Number of fleets.
#'
#' @return Updated \code{sim_list} with \code{sigma<data_name>_form} and
#'   \code{ln_sigma<data_name>}.
#'
#' @keywords internal
store_idx_sigma <- function(sim_list, data_name, form, ln_sigma, n_fleets) {

  if(length(form) != 1 || !form %in% 0:3) stop("sigma", data_name, "_form must be one of 'fix', 'est_additive', 'est_quadrature' or 'est_replace'.")
  if(form != 0 && length(ln_sigma) != n_fleets) {
    stop("sigma", data_name, "_form estimates part of the index sd, so ln_sigma", data_name,
         " must give its log, one value per fleet (", n_fleets, ").")
  }

  sim_list[[paste0("sigma", data_name, "_form")]] <- form
  sim_list[[paste0("ln_sigma", data_name)]] <- if(form == 0) rep(0, n_fleets) else ln_sigma # unread under form 0

  return(sim_list)

} # end store_idx_sigma

#' Store the season each fleet's year total is drawn into
#'
#' Helper function that checks and stores the \code{seas_agg_slot} entries given to
#' \code{\link{Setup_Sim_Fishing}} or \code{\link{Setup_Sim_Survey}}, keeping any from the
#' other call.
#'
#' @param sim_list Simulation list with \code{n_yrs} and \code{n_seas}.
#' @param seas_agg_slot Named list of season matrices \code{[n_yrs x n_fleets]}, or
#'   \code{NULL}.
#' @param n_fleets Number of fleets.
#'
#' @return Updated \code{sim_list} with \code{seas_agg_slot}.
#'
#' @keywords internal
store_seas_agg_slot <- function(sim_list, seas_agg_slot, n_fleets) {

  for(data_name in names(seas_agg_slot)) {

    slot <- seas_agg_slot[[data_name]]
    if(!identical(as.numeric(dim(slot)), as.numeric(c(sim_list$n_yrs, n_fleets))) || any(!slot %in% seq_len(sim_list$n_seas))) {
      stop("seas_agg_slot$", data_name, " must be an n_yrs x n_fleets matrix (", sim_list$n_yrs, " x ", n_fleets,
           ") of seasons between 1 and ", sim_list$n_seas, ", the season each fleet's year total is written into.")
    }
    sim_list$seas_agg_slot[[data_name]] <- slot

  } # end data_name loop

  return(sim_list)

} # end store_seas_agg_slot

#' Get a bin selection array, or NULL when every bin is fit
#'
#' Helper function used by both the objective and \code{\link{get_osa}}, so the two agree on
#' which bins are fit. \code{NULL} means every bin is fit, so the restriction is skipped.
#'
#' @param x Bin selection array \code{[n_obs_bins x n_fleets]} of 0/1 weights, or
#'   \code{NULL}.
#'
#' @return \code{x}, or \code{NULL} when it is missing or selects every bin.
#'
#' @keywords internal
bins_or_null <- function(x) {
  if(is.null(x) || all(x == 1)) return(NULL)
  return(x)
} # end function

#' Get one fleet's fitted bins, or NULL when every bin is fit
#'
#' Helper function that makes the same decision as \code{\link{bins_or_null}} for one fleet,
#' and returns the bin numbers the likelihood subsets with.
#'
#' @param bins_arr Bin selection array \code{[n_obs_bins x n_fleets]} of 0/1 weights.
#' @param f Fleet index.
#'
#' @return Integer vector of the bins fleet \code{f} is fit over, or \code{NULL} when every
#'   bin is fit.
#'
#' @keywords internal
fleet_bins_or_null <- function(bins_arr, f) {
  if(all(bins_arr[,f] == 1)) return(NULL) # nothing restricted, so fit the whole range
  return(which(bins_arr[,f] == 1)) # the bins this fleet is fit over
} # end function

#' Check a map from model bins to observed bins
#'
#' Helper function used for \code{AgeingError} and \code{LenBinMap}, each an
#' \code{[n_model_bins x n_obs_bins]} matrix the expected composition is multiplied through
#' to land on the observed bins. Each row is one model bin's share across the observed bins
#' and sums to one, while a row of zeros drops that model bin (such as a shifted identity,
#' \code{diag(1, 10)[, 2:10]}). A column of zeros or a negative entry stops setup.
#'
#' @param x Matrix to check.
#' @param n_model_bins Number of model bins, the required number of rows.
#' @param what Argument name used in messages.
#' @param strict Whether a row sum outside \code{tol} stops setup (\code{TRUE}) or is
#'   reported in the setup messages (\code{FALSE}) (default = \code{TRUE}).
#' @param tol How far a row sum may be from one (default = \code{1e-8}). \code{AgeingError}
#'   uses \code{0.05}, since published matrices are rounded.
#'
#' @return \code{x} as a matrix, invisibly.
#'
#' @keywords internal
check_bin_map <- function(x, n_model_bins, what, strict = TRUE, tol = 1e-8) {

  x <- as.matrix(x)
  if(nrow(x) != n_model_bins) stop(what, " must have one row per model bin (", n_model_bins, "), but has ", nrow(x), ".")
  if(any(x < 0)) stop(what, " must not contain negative values.")

  bin_sums <- rowSums(x)
  bad <- which(abs(bin_sums - 1) > tol & abs(bin_sums) > 1e-8)
  if(length(bad) > 0) {
    msg <- paste0(what, " rows must each sum to one, spreading a model bin over the observed bins, or to zero to drop that model bin from the observations. Rows ",
                  paste(utils::head(bad, 10), collapse = ", "), " sum to neither (worst is ",
                  signif(bin_sums[bad][which.max(abs(bin_sums[bad] - 1))], 6), ").")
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

} # end function

#' Check the length rows of the conditional age-at-length data
#'
#' Helper function that checks \code{CAAL_LenBinMap}, where each column is one length row of
#' the age-at-length data and holds a 1 for every model length bin that row covers.
#'
#' @param x Matrix to check.
#' @param n_model_bins Number of model length bins, the required number of rows.
#' @param what Argument name used in messages.
#'
#' @return \code{x} as a matrix.
#'
#' @keywords internal
check_caal_len_bin_map <- function(x, n_model_bins, what) {
  x <- as.matrix(x)
  if(nrow(x) != n_model_bins) stop(what, " must have one row per model length bin (", n_model_bins, "), but has ", nrow(x), ".")
  if(!all(x %in% c(0, 1))) stop(what, " must hold only 0 and 1, a 1 where an age-at-length row covers a model length bin.")
  empty <- which(colSums(x) == 0)
  if(length(empty) > 0) stop(what, " leaves age-at-length rows ", paste(utils::head(empty, 10), collapse = ", "), " covering no model length bin.")
  return(x)
} # end function

#' Get the length labels of observed length bins
#'
#' Helper function that labels each observed length bin, or each conditional age-at-length
#' row, by the first model length bin it covers. Without a bin map the labels are the model
#' lengths.
#'
#' @param data List of data.
#' @param bin_map Name of the bin map in \code{data}. Options: \code{"LenBinMap"} (observed
#'   length bins) or \code{"CAAL_LenBinMap"} (conditional age-at-length rows).
#'
#' @return Numeric vector with one label per observed length bin or age-at-length row.
#'
#' @keywords internal
len_bin_labels <- function(data, bin_map) {

  tmp_bin_map <- data[[bin_map]] # [n_lens x n_obs_lens]
  if(is.null(tmp_bin_map)) return(data$lens) # observed bins are the model bins

  n_obs_lens <- ncol(tmp_bin_map)
  len_labels <- rep(0, n_obs_lens)

  # label each observed bin by the first model bin it covers
  for(l in seq_len(n_obs_lens)) {
    first_len_idx <- which(tmp_bin_map[,l] != 0)[1]
    len_labels[l] <- data$lens[first_len_idx]
  } # end l loop

  return(len_labels)

} # end function

# composition likelihood codes read by the objective
comp_like_type_codes <- c(none = 999, Multinomial = 0, `Dirichlet-Multinomial` = 1,
                          `iid-Logistic-Normal` = 2, `1d-Logistic-Normal` = 3, `2d-Logistic-Normal` = 4,
                          `iid-Logistic-Normal-miss0` = 5, `1d-Logistic-Normal-miss0` = 6, `2d-Logistic-Normal-miss0` = 7)

#' Check a composition likelihood setting
#'
#' Helper function that names the fleets given a value that is not accepted, and suggests
#' the accepted value when the entry differs only in case, spacing or punctuation.
#'
#' @param x Value given for each fleet.
#' @param what Argument name used in the message.
#' @param allowed Accepted values, in the order the message lists them (default = the nine
#'   composition likelihoods, from \code{"none"} to \code{"2d-Logistic-Normal-miss0"}).
#' @param note Sentence added after the accepted values (default = a note on the
#'   \code{miss0} forms).
#'
#' @return \code{x}, invisibly.
#'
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

  # one line per fleet with a value that is not accepted
  lines <- rep("", length(bad))
  for(i in seq_along(bad)) {
    given <- x[bad[i]]
    given_label <- if(is.na(given)) "NA" else paste0('"', given, '"')
    lines[i] <- paste0("  fleet ", bad[i], " was given ", given_label, nearest(given))
  } # end i loop

  stop(what, " has ", length(bad), " entr", if(length(bad) == 1) "y" else "ies",
       " SPoRC does not recognize:\n", paste(lines, collapse = "\n"),
       "\nAccepted values are: ", paste(allowed, collapse = ", "), ".",
       "\n", note, " \"none\" turns the composition off for that fleet, and the data source is",
       " still supplied. One entry per fleet, in fleet order.",
       call. = FALSE)

} # end function


#' Check that a bin restriction leaves at least two bins
#'
#' Helper function that stops setup when a fleet's compositions would be fit over fewer than
#' two bins, since a composition with one bin has no information and the one-step-ahead
#' residuals fail on it. Fleets that are not fit are skipped.
#'
#' @param bins_arr Bin selection array \code{[n_obs_bins x n_fleets]} from
#'   \code{\link{parse_comp_bins}}.
#' @param like_vals Likelihood code of each fleet, where \code{999} is not fit, or
#'   \code{NULL} to check every fleet.
#' @param what Name of the bins argument, used in the error.
#'
#' @return \code{bins_arr}, invisibly.
#'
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

} # end function

#' Turn off compositions a bin restriction leaves empty
#'
#' Helper function that sets the \code{Use} indicator to \code{0} where a region, year and
#' season has no observations in the bins being fit. The likelihood already skips such a
#' composition, so the fit is unchanged, but the one-step-ahead residuals would otherwise
#' fit a flat composition there. Anything turned off is reported in the setup messages.
#'
#' @param obs Observed composition array.
#' @param use \code{Use} indicator array, with the dimensions of \code{obs} without its bin
#'   and sex dimensions.
#' @param bins_arr Bin selection array \code{[n_obs_bins x n_fleets]}.
#' @param bin_dim Position of the bin dimension in \code{obs}, where sex is the next
#'   dimension and fleet the last.
#' @param what Data source name used in the message.
#'
#' @return Updated \code{use}.
#'
#' @keywords internal
drop_empty_fitted_blocks <- function(obs, use, bins_arr, bin_dim, what) {

  if(is.null(obs) || is.null(use) || is.null(bins_arr)) return(use)
  if(all(bins_arr == 1)) return(use)                 # nothing restricted, nothing to check
  obs_dim <- dim(obs)
  if(is.null(obs_dim) || length(obs_dim) < bin_dim + 1) return(use)
  if(obs_dim[bin_dim] != nrow(bins_arr)) return(use)       # sized for a different data source, left to the packers to reject

  n_dims <- length(obs_dim)
  dims <- setdiff(seq_len(n_dims), c(bin_dim, bin_dim + 1))   # everything but bins and sexes
  cleared <- 0

  for(f in seq_len(ncol(bins_arr))) {
    fit <- which(bins_arr[,f] == 1)
    if(length(fit) == dim(obs)[bin_dim]) next                     # this fleet fits everything

    # this fleet's observations in the bins it fits
    idx <- vector("list", n_dims)
    for(i in seq_len(n_dims)) {
      idx[[i]] <- seq_len(obs_dim[i])
    } # end i loop
    idx[[bin_dim]] <- fit
    idx[[n_dims]] <- f
    sub <- do.call(`[`, c(list(obs), idx, list(drop = FALSE)))
    # the same test the likelihood uses, where a block with no finite values counts as empty just as
    # an all-zero one does
    tot <- apply(sub, dims, function(v) if(!any(is.finite(v))) 0 else sum(v, na.rm = TRUE))
    dim(tot) <- dim(tot)                                          # keep it an array for the assignment below

    # and its use flags
    uidx <- vector("list", length(dim(use)))
    for(i in seq_along(dim(use))) {
      uidx[[i]] <- seq_len(dim(use)[i])
    } # end i loop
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

} # end function

#' Turn off empty compositions again after new observations are simulated
#'
#' Helper function used in self tests and closed loop simulations, where the observations
#' are replaced but the \code{Use} indicators from setup are kept. Under a bin restriction,
#' a simulated composition can be empty in the fitted bins, so
#' \code{\link{drop_empty_fitted_blocks}} is run again on each composition data source.
#' Nothing changes when no data source is restricted.
#'
#' @param data List of data whose observation arrays have just been replaced.
#'
#' @return Updated \code{data}.
#'
#' @keywords internal
resync_fitted_blocks <- function(data) {

  # compositions that can be fit to some bins only, d is the bin dimension's position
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

  # stop using a composition with nothing in its fitted bins
  for(state in data_sources) {
    if(is.null(data[[state$bins]]) || all(data[[state$bins]] == 1)) next
    data[[state$use]] <- drop_empty_fitted_blocks(data[[state$obs]], data[[state$use]], data[[state$bins]], state$d, state$obs)
  } # end state loop
  return(data)

} # end function

#' Get the number of observed bins of a composition data source
#'
#' Helper function that reads the number of bins off the observation array, or, when the
#' array has no dimensions (a data source with no data), uses the observed ages of the
#' ageing error or \code{\link{obs_len_bins}}.
#'
#' @param input_list Input list, used when \code{obs} has no dimensions.
#' @param obs Observation array of the data source.
#' @param dim_i Position of the bin dimension in \code{obs}.
#' @param axis \code{"age"} or \code{"len"}.
#'
#' @return Number of observed bins.
#'
#' @keywords internal
obs_bin_count <- function(input_list, obs, dim_i, axis) {
  obs_dim <- dim(obs)
  if(!is.null(obs_dim) && length(obs_dim) >= dim_i && !is.na(obs_dim[dim_i]) && obs_dim[dim_i] >= 1) return(obs_dim[dim_i])
  if(axis == "len") return(obs_len_bins(input_list))
  ae <- input_list$data$AgeingError
  if(is.null(ae) || is.null(dim(ae))) return(length(input_list$data$ages))
  return(dim(ae)[length(dim(ae))])   # last dimension is the observed ages, 2D or 3D alike
} # end function

#' Parse and report the bins a composition is fit over
#'
#' Helper function used for every \code{*_bins} argument, which calls
#' \code{\link{parse_bin_subset}} and reports the restricted fleets in the setup messages.
#'
#' @param bins List with one element per fleet, an array, or \code{NULL}.
#' @param n_bins Number of observed bins, after any ageing error or length bin map.
#' @param n_fleets Number of fleets.
#' @param what Argument name used in messages and errors.
#'
#' @return Array \code{[n_bins x n_fleets]} of 0/1 weights.
#'
#' @keywords internal
parse_comp_bins <- function(bins, n_bins, n_fleets, what) {
  out <- parse_bin_subset(bins, n_bins, n_fleets, what)
  for(f in seq_len(n_fleets)) {
    if(sum(out[,f]) != n_bins) collect_message(what, " for fleet ", f, " is fitted over observed bins: ", paste(which(out[,f] == 1), collapse = ", "))
  } # end f loop
  return(out)
} # end function

#' Keep a set of tag cohorts in the data
#'
#' Helper function that cuts everything in the data with a value for each release cohort to
#' the same cohorts, in whatever order the cohorts are given.
#'
#' @param data Data list.
#' @param keep Cohorts to keep.
#'
#' @return Updated \code{data}.
#'
#' @keywords internal
keep_tag_cohorts <- function(data, keep) {

  release_indicator <- as.matrix(data$conv_tag_release_indicator)
  n_cohorts <- nrow(release_indicator)

  # releases and recaptures
  data$conv_tagged_fish <- data$conv_tagged_fish[keep,,,,drop = FALSE]
  data$obs_conv_tag_fish_recap <- data$obs_conv_tag_fish_recap[,,keep,,,,,,drop = FALSE]

  # release table and platforms
  data$conv_tag_release_indicator <- release_indicator[keep,,drop = FALSE]
  if(!is.null(data$conv_tag_release_platform)) data$conv_tag_release_platform <- data$conv_tag_release_platform[keep,,drop = FALSE]
  data$n_conv_tag_cohorts <- length(keep)

  # what is known about the fish, and tagging time
  for(i in c("conv_fish_tag_attr", "conv_tag_t_tagging")) {
    if(length(data[[i]]) == n_cohorts) data[[i]] <- data[[i]][keep]
  } # end i loop

  return(data)
} # end function

#' Keep a set of tag cohorts in a retrospective peel
#'
#' Helper function that cuts the data (\code{\link{keep_tag_cohorts}}), and the tag loss
#' parameters and their maps, to the same release cohorts.
#'
#' @param peel List with \code{retro_data}, \code{retro_parameters} and \code{retro_mapping}.
#' @param keep Cohorts to keep.
#'
#' @return Updated \code{peel}.
#'
#' @keywords internal
keep_tag_cohorts_peel <- function(peel, keep) {

  n_cohorts <- nrow(as.matrix(peel$retro_data$conv_tag_release_indicator)) # before the cut
  peel$retro_data <- keep_tag_cohorts(peel$retro_data, keep)

  # tag loss
  if(length(peel$retro_data$map_ln_conv_tag_shed) == n_cohorts) {
    peel$retro_data$map_ln_conv_tag_shed <- peel$retro_data$map_ln_conv_tag_shed[keep]
  }
  for(i in c("ln_init_conv_tag_mort", "ln_conv_tag_shed")) {
    if(length(peel$retro_parameters[[i]]) == n_cohorts) peel$retro_parameters[[i]] <- peel$retro_parameters[[i]][keep]
    if(length(peel$retro_mapping[[i]]) == n_cohorts) peel$retro_mapping[[i]] <- factor(peel$retro_mapping[[i]][keep])
  } # end i loop

  return(peel)
} # end function

#' Get the number of observed length bins
#'
#' Helper function that returns the number of model length bins, or the number of columns of
#' \code{LenBinMap} when one is given.
#'
#' @param input_list Input list after \code{\link{Setup_Mod_Biologicals}}.
#'
#' @return Number of observed length bins.
#'
#' @keywords internal
obs_len_bins <- function(input_list) {
  if(is.null(input_list$data$LenBinMap)) length(input_list$data$lens) else ncol(input_list$data$LenBinMap)
} # end function


#' Check the double normal start bin of each fleet
#'
#' Helper function that checks the bin each fleet's double normal starts from.
#'
#' @param x Start bin of each fleet, or \code{NULL}.
#' @param n_fleets Number of fleets.
#' @param n_bins Number of selectivity bins.
#' @param what Argument name used in messages.
#'
#' @return Integer vector \code{[n_fleets]}, all \code{1} for \code{NULL}.
#'
#' @keywords internal
setup_dbnrml_startbin <- function(x, n_fleets, n_bins, what) {
  if(is.null(x)) return(rep(1, n_fleets))
  if(length(x) != n_fleets) stop(what, " must have one entry per fleet (", n_fleets, ")")
  if(any(x < 1 | x > n_bins | x != round(x))) stop(what, " entries must be bin indices between 1 and ", n_bins)
  return(as.integer(x))
} # end function


#' Flag the bins a fleet does not select
#'
#' Helper function that turns the bins each fleet does not select into a 0/1 matrix.
#'
#' @param x List with one element per fleet (bins with zero selectivity, or \code{NULL} for
#'   none), or \code{NULL}.
#' @param n_fleets Number of fleets.
#' @param n_bins Number of selectivity bins.
#' @param what Argument name used in messages.
#'
#' @return Matrix \code{[n_bins x n_fleets]} of 0/1 flags, or \code{NULL} when \code{x} is
#'   \code{NULL}.
#'
#' @keywords internal
setup_sel_zero_bins <- function(x, n_fleets, n_bins, what) {

  if(is.null(x)) return(NULL)
  if(!is.list(x) || length(x) != n_fleets) {
    stop(what, " must be a list with one element per fleet (", n_fleets, "), each the bins that fleet does not select, or NULL for none. For example, list(1:2, NULL).")
  }

  zero <- array(0, dim = c(n_bins, n_fleets))
  for(f in seq_len(n_fleets)) {

    if(is.null(x[[f]])) next
    if(!all(x[[f]] %in% seq_len(n_bins))) stop(what, " for fleet ", f, " refers to bins outside 1:", n_bins)
    if(length(unique(x[[f]])) == n_bins) stop(what, " for fleet ", f, " names every bin, which leaves that fleet selecting nothing.")
    zero[x[[f]], f] <- 1

  } # end f loop

  return(zero)

} # end function

#' Flag the ages a length-selective fleet does not select
#'
#' Helper function that turns the ages each fleet does not select into a 0/1 matrix. Under
#' selectivity by age the bins are ages already, so \code{*_sel_zero_bins} is used there.
#'
#' @param x List with one element per fleet (age indices with zero selectivity, or
#'   \code{NULL} for none), or \code{NULL}.
#' @param selex_type Whether selectivity is by age (\code{0}) or length (\code{1}).
#' @param n_fleets Number of fleets.
#' @param n_ages Number of model ages.
#' @param what Argument name used in messages.
#'
#' @return Matrix \code{[n_ages x n_fleets]} of 0/1 flags, or \code{NULL} when \code{x} is
#'   \code{NULL}.
#'
#' @keywords internal
setup_sel_zero_ages <- function(x, selex_type, n_fleets, n_ages, what) {

  if(is.null(x)) return(NULL)
  if(selex_type != 1) {
    stop(what, " is for selectivity by length. Selectivity here is by age, so name the ages in ", sub("zero_ages", "zero_bins", what), " instead.")
  }

  return(setup_sel_zero_bins(x = x, n_fleets = n_fleets, n_bins = n_ages, what = what))

} # end function

#' Flag the selectivity parameters whose deviations are additive
#'
#' Helper function that reads whether each fleet's selectivity deviations are multiplicative
#' or additive. Additive deviations are only allowed for iid or random walk deviations on
#' the parameters of a parametric form.
#'
#' @param x Character vector or list with one element per fleet, each
#'   \code{"multiplicative"} or \code{"additive"} for every parameter, or one of those per
#'   parameter.
#' @param cont_tv Time variation code of each region and fleet
#'   \code{[n_regions x n_fleets]}.
#' @param sel_model Selectivity forms \code{[n_regions x n_years x n_fleets]}.
#' @param n_fleets Number of fleets.
#' @param n_bins Length of the deviation parameter dimension.
#' @param what Argument name used in messages.
#'
#' @return Matrix \code{[n_bins x n_fleets]}, \code{1} where a parameter's deviation is
#'   additive.
#'
#' @keywords internal
setup_sel_devs_form <- function(x, cont_tv, sel_model, n_fleets, n_bins, what) {

  if(length(x) != n_fleets) {
    stop(what, " must have one element per fleet (", n_fleets, "), each 'multiplicative' or 'additive', or one of those per selectivity parameter. For example, c('multiplicative', 'additive') or list(c('additive', 'multiplicative'), 'multiplicative').")
  }

  additive <- array(0, dim = c(n_bins, n_fleets))
  for(f in seq_len(n_fleets)) {

    fleet_form <- x[[f]]
    if(!is.character(fleet_form) || !all(fleet_form %in% c("multiplicative", "additive"))) {
      stop(what, " for fleet ", f, " must be 'multiplicative' or 'additive'.")
    }
    if(length(fleet_form) > n_bins) stop(what, " for fleet ", f, " has more entries than the selectivity form has parameters.")
    if(!any(fleet_form == "additive")) next

    if(!all(cont_tv[,f] %in% c(1, 2)) || any(sel_model[,,f] %in% c(5, 8, 9, 10))) {
      stop(what, " is 'additive' for fleet ", f, ", but that fleet's deviations are not iid or a random walk on the parameters of a parametric form.")
    }

    # one string covers every parameter, several are read parameter by parameter
    if(length(fleet_form) == 1) {
      additive[,f] <- 1
    } else {
      additive[which(fleet_form == "additive"), f] <- 1
    }

  } # end f loop

  return(additive)

} # end function

#' Expand a natural mortality array over seasons
#'
#' Helper function that repeats an annual natural mortality rate into every season, giving
#' \code{[n_pop x n_regions x n_years x n_seas x n_ages x n_sexes]} by default. An array
#' that already has seasons is returned as given.
#'
#' @param x Natural mortality array, with or without seasons, or \code{NULL}.
#' @param n_seas Number of seasons.
#' @param seas_dim Position of the season dimension (default = \code{4}). The recruitment
#'   functions use a smaller array with seasons third.
#' @param n_dim Number of dimensions with seasons (default = \code{6}).
#'
#' @return Array with \code{n_dim} dimensions and seasons in \code{seas_dim}.
#'
#' @keywords internal
expand_natmort_seasons <- function(x, n_seas, seas_dim = 4, n_dim = 6) {

  if(is.null(x)) return(NULL)
  x_dim <- dim(x)
  if(length(x_dim) == n_dim) return(x)
  if(length(x_dim) != n_dim - 1) stop("A natural mortality array must have ", n_dim, " dimensions with the season dim in position ", seas_dim, ", or ", n_dim - 1, " without it, but had ", length(x_dim))

  # insert the season dim, same rate in each
  out_d <- append(x_dim, n_seas, after = seas_dim - 1)
  out <- array(0, dim = out_d)

  # index of every dimension
  args <- vector("list", length(out_d))
  for(i in seq_along(out_d)) {
    args[[i]] <- seq_len(out_d[i])
  } # end i loop

  for(seas in seq_len(n_seas)) {
    args[[seas_dim]] <- seas
    out <- do.call(`[<-`, c(list(out), args, list(array(x, dim = x_dim))))
  } # end seas loop

  return(out)

} # end function

#' Collapse a seasonal natural mortality array to an annual rate
#'
#' Helper function that sums the rates over seasons, weighted by season duration, for
#' anything that steps a whole year at once (equilibrium and the plus group).
#'
#' @param natmort Natural mortality array with a season dimension.
#' @param seasdur Season durations, summing to one.
#' @param seas_dim Position of the season dimension (default = \code{4}).
#'
#' @return \code{natmort} with seasons summed out.
#'
#' @keywords internal
collapse_natmort_annual <- function(natmort, seasdur, seas_dim = 4) {

  natmort_dim <- dim(natmort)
  if(is.null(natmort_dim) || length(natmort_dim) < seas_dim) stop("natmort has no season dim in position ", seas_dim)
  if(natmort_dim[seas_dim] != length(seasdur)) stop("The season dimension of natmort is ", natmort_dim[seas_dim], " but seasdur has ", length(seasdur), " entries")

  # index of every dimension
  args <- vector("list", length(natmort_dim))
  for(i in seq_along(natmort_dim)) {
    args[[i]] <- seq_len(natmort_dim[i])
  } # end i loop

  # slice at a time so this stays differentiable on an AD array
  out <- NULL
  for(seas in seq_along(seasdur)) {
    args[[seas_dim]] <- seas
    slice <- do.call(`[`, c(list(natmort), args, list(drop = TRUE)))
    out <- if(is.null(out)) slice * seasdur[seas] else out + (slice * seasdur[seas])
  } # end seas loop

  return(array(out, dim = natmort_dim[-seas_dim]))

} # end function

#' Truncate an array's year dimension
#'
#' Helper function that keeps the first \code{n_years} of one dimension, however many
#' dimensions the array has.
#'
#' @param arr Array to truncate, or \code{NULL}.
#' @param n_years Number of years to keep.
#' @param yr_dim Position of the year dimension (default = \code{3}).
#'
#' @return \code{arr} with its years truncated.
#'
#' @keywords internal
truncate_years <- function(arr, n_years, yr_dim = 3) {

  if(is.null(arr)) return(NULL)
  arr_dim <- dim(arr)
  if(is.null(arr_dim) || length(arr_dim) < yr_dim) stop("The array has no dimension in position ", yr_dim, " to truncate")

  # index of every dimension
  args <- vector("list", length(arr_dim))
  for(i in seq_along(arr_dim)) {
    args[[i]] <- seq_len(arr_dim[i])
  } # end i loop
  args[[yr_dim]] <- seq_len(n_years)
  return(do.call(`[`, c(list(arr), args, list(drop = FALSE))))

} # end function

#' Fill in defaults for input lists from older versions of SPoRC
#'
#' Helper function that adds any data or parameters the current \code{SPoRC_rtmb} expects
#' but an older input list does not have, so those lists evaluate as before. Values are only
#' added when missing.
#'
#' @param env Environment with the unpacked data and parameters, the \code{SPoRC_rtmb} frame
#'   after \code{RTMB::getAll} (default = \code{parent.frame()}).
#'
#' @return \code{NULL}, invisibly.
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

  # Proportions of the recruits by population on one stock-recruit curve, which needed one population before
  if(!has("use_rec_pop_prop_prior")) set("use_rec_pop_prop_prior", 0)
  if(!has("rec_pop_prop_prior")) set("rec_pop_prop_prior", NULL)
  if(!has("rec_pop_prop_model")) set("rec_pop_prop_model", 1) # the same population proportions in every year
  if(!has("rec_pop_prop_devs")) set("rec_pop_prop_devs", NULL)
  if(!has("ln_sigma_rec_pop_prop")) set("ln_sigma_rec_pop_prop", NULL)
  if(!has("rec_pop_prop_rho")) set("rec_pop_prop_rho", NULL)
  if(!has("map_rec_pop_prop_devs")) set("map_rec_pop_prop_devs", NULL)
  if(!has("rec_seas_prop_model")) set("rec_seas_prop_model", 1) # the same seasonal proportions in every year
  if(!has("rec_seas_prop_devs")) set("rec_seas_prop_devs", NULL)
  if(!has("ln_sigma_rec_seas_prop")) set("ln_sigma_rec_seas_prop", NULL)
  if(!has("rec_seas_prop_rho")) set("rec_seas_prop_rho", NULL)
  if(!has("map_rec_seas_prop_devs")) set("map_rec_seas_prop_devs", NULL)
  if(!has("rec_settle_frac")) set("rec_settle_frac", NULL) # recruits settle at the start of every season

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
  if(!has("move_step_dat")) set("move_step_dat", NULL) # seasons not split into steps
  if(!has("comp_const_obs")) set("comp_const_obs", 1)

  # spawning movement switch; NULL keeps the old rule, on with one season and off in a seasonal model
  if(!has("use_spawning_movement")) set("use_spawning_movement", NULL)

  # CAAL
  if(!has("do_caal")) set("do_caal", 0)

  # projection inside the objective, off for input lists that predate it
  if(!has("proj_n_yrs")) set("proj_n_yrs", 0)
  if(!has("proj_catch_input")) set("proj_catch_input", NULL)
  if(!has("proj_recruitment_opt")) set("proj_recruitment_opt", 0)

  # dynamic structural equation model. NULL means no dsem
  if(!has("dsem_model")) set("dsem_model", NULL)
  if(!has("dsem_declared")) set("dsem_declared", character(0))
  if(!has("dsem_x_known")) set("dsem_x_known", NULL) # a dsem list from before the recruitment correction
  if(!has("dsem_link_sd_arrow")) set("dsem_link_sd_arrow", NULL) # or from before sigmaR was read off the arrows
  if(!has("dsem_link_settles")) set("dsem_link_settles", NULL) # saved lists predate it, and every series settled then
  if(!has("dsem_cov_link")) set("dsem_cov_link", NULL) # or from before links and the fixed-sd normal, use each family's default link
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
  if(!has("growth_settle_time")) set("growth_settle_time", rep(0, get("n_pop", envir = env))) # growing from the start of the year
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
    if(!is.null(Fixed_natmort_bc) && length(dim(Fixed_natmort_bc)) == 5) {
      set("Fixed_natmort", expand_natmort_seasons(Fixed_natmort_bc, n_seas_bc))
    }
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
      state_dim <- if(is_pop) c(n_pop_bc, at_age_dim(state$n)) else at_age_dim(state$n)
      sd <- if(is_pop) c(n_pop_bc, n_obs_ages_bc, n_sexes_bc, state$n) else c(n_obs_ages_bc, n_sexes_bc, state$n)

      for(data_name in c(paste0("Obs", tag), paste0("Use", tag), paste0("Obs", tag, "_SE"))) {
        if(!has(data_name)) set(data_name, array(0, dim = state_dim))
      } # end data_name loop

      if(!has(paste0(tag, "_Type"))) set(paste0(tag, "_Type"), rep(1, state$n))
      if(!has(paste0(tag, "_LikeType"))) set(paste0(tag, "_LikeType"), rep(0, state$n))
      if(!has(paste0(tag, "_sigma_form"))) set(paste0(tag, "_sigma_form"), rep(0, state$n))
      if(!has(paste0("AgeObsCorr_", ctag))) {
        set(paste0("AgeObsCorr_", ctag), rep(0, state$n))
      } else {
        set(paste0("AgeObsCorr_", ctag), rep_len(get(paste0("AgeObsCorr_", ctag), envir = env), state$n))
      }

      if(!has(sig)) set(sig, array(log(0.5), dim = sd))
      rho_d <- if(is_pop) c(n_pop_bc, n_regions_bc, n_sexes_bc, state$n) else c(n_regions_bc, n_sexes_bc, state$n)
      if(!has(paste0("trans_rho_", ctag))) set(paste0("trans_rho_", ctag), array(0, dim = rho_d))
      if(!has(paste0("trans_rho_", ctag, "_year"))) set(paste0("trans_rho_", ctag, "_year"), array(0, dim = rho_d))
      if(!has(paste0("trans_rho_", ctag, "_us"))) set(paste0("trans_rho_", ctag, "_us"), array(0, dim = c(n_pairs_bc, rho_d)))

      # an array kept at an older shape would read the wrong age or sex, so refuse it rather than
      # guessing what it holds
      want_dims <- c(length(state_dim), length(state_dim), length(state_dim), length(sd), length(rho_d))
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
  if(!has("InitDevs_pen_center")) set("InitDevs_pen_center", 0)

  # only the initial age penalty's shared-subset case uses this, and setup always stores it, so an
  # older list cannot be using that case
  if(!has("init_age_devs_shared")) set("init_age_devs_shared", NULL)

  # the switch that turns the initial age penalty off came later. an older list penalized whatever
  # equil_init_age_strc penalized, which is what 1 keeps
  if(!has("Use_InitDevs_pen")) set("Use_InitDevs_pen", 1)

  # the initial age penalty used to share Wt_Rec, which worked only while both were scalars
  if(!has("Wt_Init_Rec")) set("Wt_Init_Rec", get("Wt_Rec", envir = env))
  # an array weight from before the sex dim is one weight per age, so repeat it across sexes
  wt_init_bc <- get("Wt_Init_Rec", envir = env)
  if(length(wt_init_bc) > 1 && length(dim(wt_init_bc)) == 3) set("Wt_Init_Rec", array(rep(wt_init_bc, get("n_sexes", envir = env)), dim = c(dim(wt_init_bc), get("n_sexes", envir = env))))

  # The between-sex likelihood on initial age deviations is off unless specified
  if(!has("Use_init_sex_pen")) set("Use_init_sex_pen", 0)
  if(!has("ln_sigma_init_sex")) set("ln_sigma_init_sex", 0)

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
      for(f in seq_len(n_fl_bc)) {
        ae_bc[,,,f] <- shared_ae_bc
      } # end f loop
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
  for(pre_arr in c("fish", "ret")) {
    for(suf in c("binnodes", "yrnodes", "selstyr", "nselbins")) {
      nm_arr <- paste0(pre_arr, "_sel_bicubic_", suf)
      if(!has(nm_arr)) set(nm_arr, array(0, dim = c(get("n_regions", envir = env), length(get("years", envir = env)), n_fish_bc)))
    } # end suf loop
  } # end pre_arr loop
  for(suf in c("binnodes", "yrnodes", "selstyr", "nselbins")) {
    nm_arr <- paste0("srv_sel_bicubic_", suf)
    if(!has(nm_arr)) set(nm_arr, array(0, dim = c(get("n_regions", envir = env), length(get("years", envir = env)), n_srv_bc)))
  } # end suf loop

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
  if(!has("fish_sel_zero_ages")) set("fish_sel_zero_ages", NULL) # nor any ages under selectivity by length
  if(!has("srv_sel_zero_ages")) set("srv_sel_zero_ages", NULL)
  if(!has("fish_sel_mean_std")) set("fish_sel_mean_std", rep(1, n_fish_bc)) # older input lists are always standardized
  if(!has("ret_sel_mean_std")) set("ret_sel_mean_std", rep(1, n_fish_bc))
  if(!has("srv_sel_mean_std")) set("srv_sel_mean_std", rep(1, n_srv_bc))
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
      for(f in seq_along(spec)) {
        if(is.null(spec[[f]]$normalize)) spec[[f]]$normalize <- TRUE
      } # end f loop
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

} # end function

#' Fill in the optional modules when they were not set up
#'
#' Helper function used by \code{\link{fit_model}}. Movement and tagging are optional, so a
#' one-region model without \code{\link{Setup_Mod_Movement}} and a model without
#' \code{\link{Setup_Mod_Tagging}} get those modules turned off, while a model with more
#' than one region and no movement stops. A module that declared \code{"dsem"} without a
#' call to \code{\link{Setup_Mod_DSEM}} also stops.
#'
#' @param data List of data given to \code{\link{fit_model}}.
#' @param parameters Parameter list given to \code{\link{fit_model}}.
#' @param mapping Map list given to \code{\link{fit_model}}.
#'
#' @return List with \code{data}, \code{par} and \code{map}, unchanged where the module was
#'   already set up.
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
    for(switch_name in c("move_year_re", "move_age_re", "move_pop_re", "move_seas_re", "move_sex_re", "move_dsem")) {
      data[[switch_name]] <- 0
    } # end switch_name loop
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

  tmp_list <- list(data = data, par = parameters, map = mapping, verbose = FALSE, store_config = FALSE)

  # one region, so movement is the identity and every movement parameter is mapped off
  if(need_move) tmp_list <- Setup_Mod_Movement(tmp_list, use_fixed_movement = 1)
  if(need_tag) tmp_list <- Setup_Mod_Tagging(tmp_list) # every fleet off, so the tagging likelihood drops out

  return(list(data = tmp_list$data, par = tmp_list$par, map = tmp_list$map))

} # end function
