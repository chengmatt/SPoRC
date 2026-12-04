# Stage 1 of 3: model setup
#
# Parameter map builders shared by more than one Setup_* file. A mapping helper belongs here only if
# more than one Setup_* file calls it; single caller helpers stay with their caller.

# Shared Spec and Map Builders ----------------------------------------------

#' Check that a per-fleet setting has one entry per fleet
#'
#' These settings are read one fleet at a time inside the mapping loops. A vector
#' shorter than the fleet count indexes past its end and yields NA, which the
#' value check downstream then reports as an unrecognized setting: the caller is
#' told their value is wrong when its length is what is wrong, and the value named
#' in the message is often one the message also lists as valid.
#'
#' @param spec The setting.
#' @param n_fleets Number of fleets it must cover.
#' @param what Argument name, used in the message.
#' @param allow_null Whether \code{NULL} is a legal value for this setting.
#'   Settings that are only read when a feature is switched on pass \code{TRUE};
#'   settings the model always reads leave it \code{FALSE}, so a missing one is
#'   caught here rather than further in.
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
}

#' Build a generic sharing/process-error parameter map
#'
#' Assigns a unique estimation ID to every combination of the "key"
#' dimensions (those \emph{not} listed in \code{share_over}), so cells that
#' agree on the key dimensions get the same ID regardless of their value
#' along the \code{share_over} dimensions. This is the general form behind
#' every \code{"est_shared_<dims>"} spec used throughout SPoRC's
#' \code{Setup_*} mapping functions (e.g. \code{est_shared_r},
#' \code{est_shared_r_seas}, ...): rather than hand-enumerating one branch
#' per combination of dimensions, callers just say which dimensions to
#' collapse.
#'
#' @param dims Named integer vector of array dimensions, e.g.
#'   \code{c(region = 3, season = 4, fleet = 2)}. Names must be unique and
#'   non-empty.
#' @param share_over Character vector, subset of \code{names(dims)}, giving
#'   the dimensions across which a single parameter is shared. Use
#'   \code{character(0)} (default) to estimate a unique parameter per cell
#'   (equivalent to \code{"est_all"}), or \code{names(dims)} to share one
#'   value across everything.
#'
#' @return Integer array with \code{dim = dims} and \code{names(dim(.))
#'   = names(dims)}, containing sequential estimation IDs from 1 to the
#'   number of unique groups. No \code{NA} handling is done here; apply
#'   fixing (e.g. \code{"fix"} or use-flags) to the result afterwards.
#'
#' @keywords internal
build_pe_map <- function(dims, share_over = character(0)) {

  if(is.null(names(dims)) || any(names(dims) == "")) stop("build_pe_map: 'dims' must be a fully named vector.")
  if(!all(share_over %in% names(dims))) stop("build_pe_map: 'share_over' must be a subset of names(dims).")

  key_dims <- setdiff(names(dims), share_over)
  grid <- expand.grid(lapply(dims, seq_len), KEEP.OUT.ATTRS = FALSE)

  key <- if(length(key_dims) == 0) rep(1, nrow(grid)) else do.call(paste, c(grid[key_dims], sep = "_"))
  id <- match(key, unique(key))

  arr <- array(id, dim = dims)
  names(dim(arr)) <- names(dims)
  arr
}

#' Build a factor map from an "est_all"/"fix"/"est_shared_..." spec string
#'
#' Calls \code{\link{build_pe_map}} for the common case of a single spec string
#' (as used by e.g. \code{sigmaC_spec},
#' \code{sigmaF_spec}) governing a fixed-effect array with no additional
#' use/fix masking. Validates \code{spec} against every dimension
#' combination implied by \code{dim_abbrev} before building the map, so
#' invalid specs still fail with the same style of error message as the
#' hand-written mapping functions.
#'
#' @param dims Named integer vector of array dimensions (see
#'   \code{\link{build_pe_map}}).
#' @param spec Character scalar: \code{"est_all"}, \code{"fix"}, or
#'   \code{"est_shared_<abbrev>[_<abbrev>...]"}.
#' @param dim_abbrev Named character vector mapping abbreviation to
#'   dimension name, given in canonical order, e.g.
#'   \code{c(r = "region", y = "year", seas = "season", f = "fleet")}.
#'   Values must match \code{names(dims)} exactly.
#' @param use Optional array of the same dimensions as \code{dims}, non-zero
#'   where an observation informs that cell (e.g. \code{UseCatch},
#'   \code{UseSrvIdx}). When supplied, the resulting map is checked for
#'   observation-error parameters that no data can identify. See
#'   \code{\link{check_spec_map_identifiable}}. Defaults to \code{NULL}, which
#'   skips the check and leaves behavior unchanged.
#' @param what Character label for the parameter, used in the check's messages.
#' @param min_obs Integer. A group informed by fewer than this many
#'   observations raises an error. Default \code{2}.
#' @param warn_obs Integer. A group informed by fewer than this many
#'   observations raises a warning. Default \code{5}.
#'
#' @return Factor vector of length \code{prod(dims)}, suitable for direct
#'   assignment to \code{input_list$map$<par>}.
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

  shared_specs <- unlist(lapply(seq_along(dim_abbrev), function(k) {
    combs <- utils::combn(names(dim_abbrev), k)
    apply(combs, 2, function(x) paste0("est_shared_", paste(x, collapse = "_")))
  }))
  valid_specs <- c("fix", "est_all", shared_specs)

  if(!spec %in% valid_specs) stop("spec '", spec, "' not recognized. Valid options: ", paste(valid_specs, collapse = ", "))

  if(spec == "fix") return(factor(rep(NA, prod(dims))))

  share_over <- if(spec == "est_all") character(0) else {
    parts <- strsplit(sub("^est_shared_", "", spec), "_")[[1]]
    unname(dim_abbrev[parts])
  }

  map <- factor(as.vector(build_pe_map(dims, share_over = share_over)))

  if(!is.null(use)) check_spec_map_identifiable(map, use, spec, dims, dim_abbrev, what, min_obs, warn_obs)

  map
}

#' Check that an observation-error spec leaves every parameter identified
#'
#' An observation-error standard deviation needs more than one observation to
#' be estimable. Given one, the likelihood is unbounded: the standard deviation
#' collapses towards zero on whatever residual the model can fit exactly and the
#' \code{log(sigma)} term runs to negative infinity. The optimizer reports
#' convergence, so nothing about the fit announces the problem.
#'
#' This is not confined to \code{"est_all"}. Any spec that leaves a dimension
#' free when the corresponding observation array is one cell deep in the other
#' dimensions has the same failure, so which specs are safe depends on the
#' model's dimensions rather than on the spec string alone. The check therefore
#' counts the observations actually informing each estimation group instead of
#' rejecting particular spec names.
#'
#' @param map Factor map returned by \code{\link{build_shared_spec_map}}.
#' @param use Array of the same dimensions as the parameter, non-zero where an
#'   observation informs that cell.
#' @param spec The spec string, used in messages.
#' @param dims Named integer vector of array dimensions.
#' @param dim_abbrev Named character vector of dimension abbreviations.
#' @param what Character label for the parameter, used in messages.
#' @param min_obs Integer below which a group raises an error.
#' @param warn_obs Integer below which a group raises a warning.
#'
#' @return \code{invisible(NULL)}. Called for its error and warning side effects.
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
}

# At-Age Observation Setup --------------------------------------------------

#' Dimensions of one at-age observation array
#'
#' Every at-age data source is stored region by year by season by observed age by
#' sex by fleet, with a leading population dimension for the population-specific
#' form. The observed ages are the columns of the ageing error matrix, which the
#' likelihood reads the model's predictions through, and the other dims line up
#' with the prediction arrays dim for dim.
#'
#' @param input_list Named list with \code{$data}.
#' @param fleet_field \code{"n_fish_fleets"} or \code{"n_srv_fleets"}.
#' @param pop Logical. \code{TRUE} for the population-specific data source.
#'
#' @return An integer vector of dimensions.
#'
#' @keywords internal
at_age_dims <- function(input_list, fleet_field, pop = FALSE) {
  d <- c(input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas,
         at_age_n_obs_ages(input_list), at_age_n_sexes(input_list), input_list$data[[fleet_field]])
  n_pop <- input_list$data$n_pop
  return(as.integer(if(pop) c(if(is.null(n_pop)) 1 else n_pop, d) else d))
}

#' How many sexes an input list has
#'
#' A list assembled without \code{\link{Setup_Mod_Dim}}, as the mapping unit
#' tests do, has no sex dimension to read. One sex is what such a list means.
#'
#' @param input_list Named list with \code{$data}.
#'
#' @return An integer.
#'
#' @keywords internal
at_age_n_sexes <- function(input_list) {
  n_sexes <- input_list$data$n_sexes
  return(if(is.null(n_sexes)) 1 else n_sexes)
}

#' How many observed ages the at-age data sources are recorded on
#'
#' At-age observations are read through the ageing error matrix, so they sit on
#' its columns, the same observed ages the age compositions use. A list with no
#' ageing error yet, as the mapping unit tests assemble, has them on the model ages.
#'
#' @param input_list Named list with \code{$data}.
#'
#' @return An integer.
#'
#' @keywords internal
at_age_n_obs_ages <- function(input_list) {
  ae <- input_list$data$AgeingError
  if(is.null(dim(ae))) return(length(input_list$data$ages))
  return(dim(ae)[length(dim(ae))]) # observed ages are the last dim, 2D or 3D alike
}

#' Refuse an at-age observation that no model age is read as
#'
#' An observed age whose column of the fleet's ageing error is all zero is predicted as zero
#' whatever the population does, so an observation there cannot be fit. This names the first
#' fleet, year and observed age where that happens.
#'
#' @param input_list Named list with \code{$data}, after
#'   \code{\link{Setup_Mod_Biologicals}}.
#' @param use Use array of the data source.
#' @param fleet_field \code{"n_fish_fleets"} or \code{"n_srv_fleets"}.
#' @param what Name used in the message.
#' @param pop Logical. \code{TRUE} for the population-specific data source.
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
}

#' Refuse an at-age array or parameter that is missing a dimension
#'
#' The at-age data sources have a sex dim, and nothing promotes an array into it:
#' an array one dimension short would otherwise be indexed by position and read
#' the wrong age or sex. This reports what was supplied against what is wanted.
#'
#' @param x The array to check, or \code{NULL} to skip.
#' @param expected_dims Integer vector of the dimensions expected.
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
}

#' Store one at-age data source's observations, use flags and standard errors
#'
#' Shared by the three data sources and their population-specific forms. An absent
#' data source is given a zeroed array so the objective can index it unconditionally.
#'
#' @param input_list Named list with \code{$data}.
#' @param obs,use,se Observation, use and reported standard error arrays, any of
#'   them \code{NULL}.
#' @param data_source Data source tag naming the data elements, e.g. \code{"CatchAA"}.
#' @param fleet_field \code{"n_fish_fleets"} or \code{"n_srv_fleets"}.
#' @param pop Logical. \code{TRUE} for the population-specific data source.
#'
#' @return \code{input_list} with the data source's three data elements set.
#'
#' @keywords internal
do_at_age_data_setup <- function(input_list, obs, use, se, data_source, fleet_field, pop = FALSE) {

  n_sexes <- at_age_n_sexes(input_list)
  tag <- if(pop) paste0(data_source, "_pop") else data_source
  dims <- at_age_dims(input_list, fleet_field, pop)

  supplied <- list(obs = !is.null(obs), use = !is.null(use), se = !is.null(se))

  if(is.null(obs)) {
    obs <- array(0, dim = dims)
    use <- array(0, dim = dims)
  } else if(is.null(use)) {
    stop("Obs", tag, " was supplied without Use", tag, ".")
  }
  if(is.null(se)) se <- array(0, dim = dims)

  # only what the caller supplied is checked: the zeroed placeholders above are correct by
  # construction, and a model with no at-age data needs no age or sex dim to check against
  fleet_args <- list(input_list$data[[fleet_field]])
  names(fleet_args) <- fleet_field
  check_one <- function(x, what) {
    do.call(check_data_dimensions, c(list(
      x,
      n_regions = input_list$data$n_regions,
      n_years = length(input_list$data$years),
      n_seas = input_list$data$n_seas,
      n_ages = at_age_n_obs_ages(input_list), # at-age data sit on the observed ages
      n_sexes = n_sexes,
      n_pop = input_list$data$n_pop,
      what = what
    ), fleet_args))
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
}

#' Should an at-age data source's observation error parameter be estimated?
#'
#' A data source nobody fits has nothing to inform its standard deviation, and a
#' data source taking its error from reported standard errors alone has no parameter
#' to read, so both are kept fixed whatever the spec says.
#'
#' @param spec \code{"est"} or \code{"fix"} as supplied by the caller.
#' @param form The data source's \code{sigma_form}.
#' @param any_used \code{TRUE} when any fleet fits this data source.
#'
#' @return \code{"est"} or \code{"fix"}.
#'
#' @keywords internal
at_age_sigma_spec <- function(spec, form, any_used) {
  forms <- convert_to_numeric(form, list(none = 0, data = 1, est_additive = 2, est_quadrature = 3))
  if(all(forms == 1)) return("fix")
  if(!any_used) return("fix")
  return(spec)
}

#' Name the split dims of one at-age data source
#'
#' An at-age observation is stored over regions and sexes whether or not it is
#' reported that way, and the Type code names which of those dims the fleet
#' reports separately. The vocabulary is the composition one, so a model stating
#' both kinds of data states them the same way.
#'
#' A dim the fleet sums over has its observation in slot one, and a use
#' flag anywhere else on that dim is refused rather than quietly ignored.
#'
#' The setting may change part way through a series, given in the same
#' \code{Value_Year_x-y_Fleet_f} form the composition data sources take. A bare value
#' stands for the whole series, either one setting for every fleet or one per
#' fleet.
#'
#' @param input_list Named list with \code{$data}, \code{$par} and \code{$map}.
#' @param type Character. Either bare values, one of \code{"agg"},
#'   \code{"spltRaggS"}, \code{"aggRspltS"} or \code{"spltRspltS"}, given once
#'   for every fleet or once per fleet; or year and fleet specifications such as
#'   \code{"spltRaggS_Year_1-20_Fleet_1"}, in which case every year of every
#'   fleet needs an entry covering it.
#' @param data_source Data source tag naming the data element, e.g. \code{"CatchAA"}.
#' @param fleet_field \code{"n_fish_fleets"} or \code{"n_srv_fleets"}.
#' @param use_field Name of the use array for this data source.
#' @param pop Logical. \code{TRUE} for the population-specific data source.
#'
#' @return \code{input_list} with \code{$data$<data source>_Type} set to a numeric
#'   matrix \code{[n_yrs, n_fleets]} of codes.
#'
#' @keywords internal
do_at_age_type_setup <- function(input_list, type, data_source, fleet_field, use_field, pop = FALSE) {

  valid <- c("agg", "spltRaggS", "aggRspltS", "spltRspltS")
  n_fleets <- input_list$data[[fleet_field]]
  n_yrs <- length(input_list$data$years)
  tag <- if(pop) paste0(data_source, "_pop") else data_source
  arg <- paste0(tag, "_Type")

  codes <- at_age_type_matrix(type, n_fleets, n_yrs, arg)
  input_list$data[[arg]] <- codes

  # a data source summed over regions or sexes is stored in the first slot, so no other slot may be
  # flagged. checked per year too, since the setting can change between years
  use_arr <- input_list$data[[use_field]]
  nd <- length(dim(use_arr))
  i_r <- if(pop) 2 else 1
  i_y <- i_r + 1
  i_s <- nd - 1
  by_region <- apply(use_arr, c(i_r, i_y, nd), function(x) sum(x != 0))
  by_sex <- apply(use_arr, c(i_s, i_y, nd), function(x) sum(x != 0))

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
}

#' Set the error scale and likelihood of one at-age data source
#'
#' An at-age observation may be lognormal or normal, and its standard deviation
#' may come from an estimated parameter, from reported standard errors, or from
#' both. These are the same choices the aggregated index data sources already
#' allow, stated here for each fleet.
#'
#' @param input_list Named list with \code{$data}, \code{$par} and \code{$map}.
#' @param like_type \code{"lognormal"} or \code{"normal"}, one setting for every
#'   fleet or one per fleet.
#' @param sigma_form \code{"none"} for the parameter alone, \code{"data"} for the
#'   reported standard errors alone, \code{"est_additive"} or
#'   \code{"est_quadrature"} for both.
#' @param data_source,fleet_field,pop See \code{\link{do_at_age_type_setup}}.
#'
#' @return \code{input_list} with \code{$data$<data source>_LikeType} and
#'   \code{$data$<data source>_sigma_form} set.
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
}

#' Set the correlation structure for one at-age data source
#'
#' Each data source is configured where its data are, so the catch and discard
#' data sources are set in \code{\link{Setup_Mod_Catch_and_F}} and the index ones
#' in their own setup functions, and the population-specific form has its own
#' setting rather than borrowing the aggregated one.
#'
#' @param input_list Named list with \code{$data}, \code{$par} and \code{$map}.
#' @param corr Correlation across ages, one setting for every fleet or one per
#'   fleet. \code{"iid"} treats ages as independent. \code{"1dar1"} correlates
#'   them as an AR(1) in age distance, so a fleet skipping ages is spaced
#'   correctly rather than treated as consecutive. \code{"us"} estimates an
#'   unstructured correlation across ages. \code{"2dar1"} correlates over ages and
#'   years jointly through a separable AR(1), which is defined on a complete grid
#'   and so needs the fleet's observed ages and years to form one.
#' @param data_source Data source tag: \code{"catch"}, \code{"discard"},
#'   \code{"fish_idx"} or \code{"srv_idx"}.
#' @param fleet_field \code{"n_fish_fleets"} or \code{"n_srv_fleets"}.
#' @param use_field Name of the use array for this data source.
#' @param starting_values Named list from the caller's \code{...}.
#' @param rho_spec How the correlation parameters are shared: \code{"est_all"},
#'   \code{"fix"}, or \code{"est_shared_"} followed by any combination of
#'   \code{r}, \code{s} and \code{f}, gaining \code{p} for the
#'   population-specific data sources. They sit over region, sex and fleet, so
#'   \code{"est_shared_r_s"} gives one per fleet and \code{"est_shared_r_s_f"} a
#'   single value. \code{NULL} (default) takes \code{"est_shared_r_s"}, or
#'   \code{"est_shared_p_r_s"} under \code{pop}. One spec governs the across-age
#'   correlation, the across-year correlation and the unstructured matrix
#'   together, so two fleets sharing under \code{"us"} share a whole matrix. A
#'   region, sex or population a fleet never observes has no parameter whatever
#'   the spec says.
#' @param pop Logical. \code{TRUE} for the population-specific data source.
#'
#' @return \code{input_list} with the data source's correlation flag and its
#'   correlation parameters set.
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
  nd <- length(dim(use_arr))
  i_a <- nd - 2
  i_y <- nd - 4
  # the correlations sit over the dims the data are split by, so a region or sex a fleet never
  # observes has no parameter
  n_regions <- input_list$data$n_regions
  n_pop <- input_list$data$n_pop
  obs_dims <- if(pop) c(1, 2, nd - 1, nd) else c(1, nd - 1, nd)
  obs_by <- apply(use_arr, obs_dims, function(x) sum(x != 0)) # (pop,) region, sex, fleet

  spec_dims <- if(pop) c(pop = n_pop, region = n_regions, sex = n_sexes, fleet = n_fleets)
               else c(region = n_regions, sex = n_sexes, fleet = n_fleets)
  spec_abbrev <- if(pop) c(p = "pop", r = "region", s = "sex", f = "fleet")
                 else c(r = "region", s = "sex", f = "fleet")
  if(is.null(rho_spec)) rho_spec <- if(pop) "est_shared_p_r_s" else "est_shared_r_s"

  n_pairs <- max(1, n_obs_ages * (n_obs_ages - 1) / 2)
  rho_dims <- as.integer(spec_dims)
  us_dims <- as.integer(c(n_pairs, spec_dims))

  for(par_name in c(rho_name, yr_name)) {
    input_list$par[[par_name]] <- if(par_name %in% names(starting_values)) array(starting_values[[par_name]], dim = rho_dims)
                            else array(0, dim = rho_dims)
  } # end par_name loop
  input_list$par[[us_name]] <- if(us_name %in% names(starting_values)) array(starting_values[[us_name]], dim = us_dims)
                               else array(0, dim = us_dims)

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

  # an unstructured correlation shares whole matrices: cells the spec groups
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

  # limits: an unstructured correlation grows with the square of the ages,
  # and a separable one needs a complete grid
  if(any(codes %in% c(2, 3))) {
    cell_dims <- setdiff(seq_len(nd), i_a)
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
      if(!at_age_block_complete(use_arr, f, nd, i_y, i_a)) {
        stop("AgeObsCorr_", tag, " is '2dar1' for fleet ", f, ", which correlates over ages ",
             "and years jointly and is defined on a complete grid. That fleet's observed ",
             "ages and years do not form one. Use '1dar1' or 'us', which are defined over ",
             "whatever ages a cell observes.")
      }
    } # end f loop
  }

  return(input_list)
}

# Composition Block Helpers -------------------------------------------------

#' Do a fleet's at-age observations fill a complete age by year grid?
#'
#' A separable correlation over ages and years is a statement about a rectangle.
#' This reports whether every combination of the years and ages a fleet observes
#' is present, within each population, region, season and sex.
#'
#' @param use_arr Use array for the data source.
#' @param f Fleet index.
#' @param nd Number of dimensions of \code{use_arr}.
#' @param i_y,i_a Positions of the year and age dimensions.
#'
#' @return \code{TRUE} when every block is complete.
#'
#' @keywords internal
at_age_block_complete <- function(use_arr, f, nd, i_y, i_a) {

  d <- dim(use_arr)
  other <- setdiff(seq_len(nd), c(i_y, i_a, nd))
  grid <- if(length(other)) expand.grid(lapply(d[other], seq_len)) else data.frame(x = 1)

  for(g in seq_len(nrow(grid))) {
    idx <- vector("list", nd)
    for(k in seq_along(other)) idx[[other[k]]] <- grid[g,k]
    idx[[i_y]] <- seq_len(d[i_y])
    idx[[i_a]] <- seq_len(d[i_a])
    idx[[nd]] <- f
    blk <- base::matrix(do.call("[", c(list(use_arr), idx)), nrow = d[i_y])
    obs_yrs <- which(rowSums(blk == 1) > 0)
    obs_ages <- which(colSums(blk == 1) > 0)
    if(length(obs_yrs) == 0) next
    if(!all(blk[obs_yrs, obs_ages] == 1)) return(FALSE)
  } # end g loop

  return(TRUE)
}

#' Is a fleet's selectivity informed by data in some year?
#'
#' Reads both the aggregated use array and its at-age counterpart. A fleet
#' fitting catch at age or an index at age has no aggregated observations,
#' so keying only off the aggregated array maps its selectivity off and silently
#' holds it at the starting value.
#'
#' @param data Model data list.
#' @param use_field Stub, \code{"Catch"}, \code{"Discard"}, \code{"FishIdx"} or
#'   \code{"SrvIdx"}.
#' @param r,f Region and fleet.
#'
#' @return \code{TRUE} when any data source for that region and fleet is fit.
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
}

#' Map an at-age observation error from a key matrix
#'
#' The key is an integer array \code{[n_obs_ages, n_sexes, n_fleets]} in which equal entries
#' share a parameter and \code{NA} excludes one. This is the key matrix
#' convention ICES age-structured assessments use for coupling. One structure
#' covers every sharing pattern that would otherwise need its own spec string:
#' one parameter per age, one per age group, or one for the whole fleet.
#'
#' Shared by every at-age data source: the catch, discard and survey index
#' observation errors and their population-specific counterparts.
#'
#' Coupled parameters are checked against the observations informing them. A
#' standard deviation with a single observation is not merely poorly determined:
#' the likelihood is unbounded, since it collapses onto whatever residual the
#' model can fit exactly and the \code{log(sigma)} term runs to negative
#' infinity. The optimizer reports convergence either way.
#'
#' @param input_list Named list with \code{$data}, \code{$par} and \code{$map}.
#' @param key Integer array \code{[n_obs_ages, n_sexes, n_fleets]}, or \code{NULL}
#'   for the default given by \code{default_shared}. Gains a leading population
#'   dimension when \code{pop} is \code{TRUE}. The sex dim is required: a key
#'   coupling the sexes says so by repeating its entries across them.
#' @param spec \code{"est"} or \code{"fix"}.
#' @param par_name Name of the parameter to map, e.g. \code{"ln_sigmaCAA"}.
#' @param fleet_field \code{"n_fish_fleets"} or \code{"n_srv_fleets"}.
#' @param use_field Name of the use array informing this parameter, e.g.
#'   \code{"UseCatchAA"}. An age a fleet never observes is excluded whatever the
#'   key says.
#' @param starting_values Named list from the caller's \code{...}, read for
#'   \code{par_name}.
#' @param pop Logical. \code{TRUE} for the population-specific data source.
#' @param default_shared Logical. When \code{key} is \code{NULL}, \code{TRUE}
#'   gives one parameter per fleet shared across ages and \code{FALSE} gives one
#'   per age and fleet.
#'
#' @return \code{input_list} with \code{$par$<par_name>} and
#'   \code{$map$<par_name>} set.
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

  n_fleets <- input_list$data[[fleet_field]]
  n_obs_ages <- at_age_n_obs_ages(input_list) # the key runs over the observed ages
  n_sexes <- at_age_n_sexes(input_list)
  n_pop <- input_list$data$n_pop
  dims <- if(pop) as.integer(c(n_pop, n_obs_ages, n_sexes, n_fleets)) else as.integer(c(n_obs_ages, n_sexes, n_fleets))
  shape_msg <- paste0(if(pop) "n_pop, " else "", "n_obs_ages, n_sexes, ", fleet_field)

  if(!spec %in% c("est", "fix")) stop(par_name, " spec is '", spec, "', which is not recognized. Valid options: est, fix")

  if(par_name %in% names(starting_values)) input_list$par[[par_name]] <- starting_values[[par_name]]
  else input_list$par[[par_name]] <- array(log(0.5), dim = dims)

  if(!identical(dim(input_list$par[[par_name]]), dims)) {
    stop(par_name, " is not the correct dimension. Should be ", shape_msg)
  }

  if(spec == "fix") {
    input_list$map[[par_name]] <- factor(array(NA, dim = dims))
    collect_message(par_name, " is specified as: fix")
    return(input_list)
  }

  if(is.null(key)) {
    key <- if(default_shared) array(rep(seq_len(dims[length(dims)]), each = prod(dims[-length(dims)])), dim = dims)
           else array(seq_len(prod(dims)), dim = dims)
  }
  if(!identical(dim(as.array(key)), dims)) {
    stop(par_name, " key is not the correct dimension. Should be ", shape_msg)
  }
  key <- array(as.integer(key), dim = dims)

  # an age and sex a fleet never observes has no parameter, whatever the key says. this is what
  # keeps the unused sexes of a sex-aggregated data source out
  use_arr <- input_list$data[[use_field]]
  nd <- length(dim(use_arr))
  dims <- if(pop) c(1, nd - 2, nd - 1, nd) else c(nd - 2, nd - 1, nd)
  obs_by <- apply(use_arr, dims, function(x) sum(x != 0))
  key[obs_by == 0] <- NA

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
}

#' Map an estimated index observation error standard deviation
#'
#' Shared by \code{\link{Setup_Mod_FishIdx_and_Comps}} and
#' \code{\link{Setup_Mod_SrvIdx_and_Comps}}, which hold the same parameter under
#' different names and over a different fleet dimension.
#'
#' The parameter is one value per fleet. Index standard errors are reported per
#' observation, so a year-resolved estimated standard deviation would place one
#' parameter on one observation and drive the likelihood to negative infinity;
#' see \code{\link{check_spec_map_identifiable}} for the same problem in the
#' catch and fishing mortality sigmas, which are dimensioned that way for other
#' reasons.
#'
#' @param input_list Named list with \code{$data}, \code{$par}, and \code{$map}
#'   sublists.
#' @param spec Character scalar. One of \code{"fix"}, \code{"est_additive"},
#'   \code{"est_quadrature"} or \code{"est_replace"}.
#' @param fleet_field Character. Name of the \code{$data} field giving the
#'   number of fleets, \code{"n_fish_fleets"} or \code{"n_srv_fleets"}.
#' @param par_name Character. Name of the parameter to map, e.g.
#'   \code{"ln_sigmaSrvIdx"}.
#' @param fleet_map Optional integer vector of length \code{n_fleets}. Fleets
#'   sharing a value share a parameter, and \code{NA} fixes that fleet at its
#'   starting value. Defaults to one free parameter per fleet. Useful when a
#'   reference assessment estimated some fleets and pinned others at a bound.
#'
#' @return The input \code{input_list} with \code{$map$<par_name>} set.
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
}

#' Map fishery composition overdispersion (theta) parameters
#'
#' Constructs factor maps for a composition overdispersion parameter (e.g.
#' \code{ln_FishAge_theta}) and its aggregated counterpart (e.g.
#' \code{ln_FishAge_theta_agg}) based on the composition type and likelihood
#' specified in the corresponding \code{$data} fields. Parameters are mapped
#' to \code{NA} for fleets using multinomial likelihoods (\code{LikeType ==
#' 0}), with no observed compositions, or (per-region/per-pop-region) with no
#' active comps for that cell.
#'
#' @param input_list Named list with \code{$data}, \code{$par}, and \code{$map}
#'   sublists.
#' @param comp_prefix Character, either \code{"FishAge"} or \code{"FishLen"}.
#' @param discard Logical. If \code{TRUE}, maps the discard variant
#'   (\code{..._discard_...} fields). Default \code{FALSE}.
#' @param has_pop Logical. If \code{TRUE}, maps the population-specific
#'   variant (\code{..._pop_...} fields, with an added population dimension
#'   and loop). Default \code{FALSE}.
#' @param fleet_field Character. Name of the \code{$data} field giving the
#'   number of fleets to loop over. Default \code{"n_fish_fleets"}; pass
#'   \code{"n_srv_fleets"} for survey composition types (\code{"SrvAge"},
#'   \code{"SrvLen"}), which have no \code{discard} variant.
#'
#' @return The input \code{input_list} with the corresponding
#'   \code{$map$ln_<...>_theta} and \code{$map$ln_<...>_theta_agg} set to
#'   factor vectors. Active parameters receive sequential integer indices;
#'   inactive parameters are \code{NA}.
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
      use_sum <- if(has_pop) sum(input_list$data[[use_data_field]][p,,,,f]) else sum(input_list$data[[use_data_field]][,,,f])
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
}

#' Map fishery composition correlation parameters
#'
#' Constructs factor maps for a composition correlation-parameter array (e.g.
#' \code{FishAge_corr_pars}, region- and sex-specific AR1/sex correlation) and
#' its aggregated counterpart (e.g. \code{FishAge_corr_pars_agg}) for 1D and
#' 2D logistic-normal composition likelihoods. Parameters are activated only
#' when the corresponding \code{LikeType} is in \code{c(3, 4, 6, 7)} (1D and 2D
#' logistic-normal, and the same two with the zeros dropped); all other
#' likelihoods, or fleets with no observed
#' compositions, map correlation parameters to \code{NA}. For the 2D
#' logistic-normal (\code{LikeType == 4} or \code{7}), both trailing elements of the
#' \code{[...,2]} slice are activated: element 1 for the AR1 coefficient and
#' element 2 for the sex correlation (skipped when \code{n_sexes == 1}).
#'
#' One function serves every composition block. \code{comp_prefix} selects age
#' versus length and fishery versus survey, \code{discard} selects the retained
#' or discarded data source, \code{has_pop} selects the aggregated or population
#' specific data source, and \code{fleet_field} names the fleet count to size the map
#' by. Same parameterization as \code{\link{do_comp_theta_mapping}}.
#'
#' @param input_list Named list with \code{$data}, \code{$par}, and \code{$map}
#'   sublists.
#' @param comp_prefix Character, either \code{"FishAge"} or \code{"FishLen"}.
#' @param discard Logical. If \code{TRUE}, maps the discard variant. Default
#'   \code{FALSE}.
#' @param has_pop Logical. If \code{TRUE}, maps the population-specific
#'   variant. Default \code{FALSE}.
#' @param fleet_field Character. Name of the \code{$data} field giving the
#'   number of fleets to loop over. Default \code{"n_fish_fleets"}; pass
#'   \code{"n_srv_fleets"} for survey composition types (\code{"SrvAge"},
#'   \code{"SrvLen"}), which have no \code{discard} variant.
#'
#' @return The input \code{input_list} with the corresponding
#'   \code{$map$<...>_corr_pars} and \code{$map$<...>_corr_pars_agg} set to
#'   factor vectors.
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
      use_sum <- if(has_pop) sum(input_list$data[[use_data_field]][p,,,,f]) else sum(input_list$data[[use_data_field]][,,,f])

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
}

# Catchability Maps ---------------------------------------------------------

#' Map fishery or survey catchability parameters
#'
#' Constructs the factor map for \code{ln_fish_q} or \code{ln_srv_q},
#' controlling whether catchability parameters are estimated independently
#' per region and time block or shared across regions. Cells with no index
#' observations (aggregated or population-specific) are automatically mapped
#' to \code{NA}. Catchability scales the aggregated index alone, so an at-age
#' index data source does not switch one on: its age multiplier lives in the
#' selectivity. Serves both the fishery and the survey; \code{prefix} is
#' \code{"fish"} or \code{"srv"} and picks which parameter and data names to
#' read.
#'
#' @param input_list Named list with \code{$data}, \code{$par}, and \code{$map}
#'   sublists.
#' @param q_spec Character vector of length \code{n_fish_fleets}/\code{n_srv_fleets}.
#'   Options:
#'   \describe{
#'     \item{\code{"est_all"}}{Separate catchability per region × block × fleet.}
#'     \item{\code{"est_shared_r"}}{Single catchability shared across regions,
#'       unique per block × fleet.}
#'     \item{\code{"fix"}}{All catchability parameters fixed (mapped to \code{NA}).}
#'   }
#' @param prefix Character, either \code{"fish"} or \code{"srv"}. Derives
#'   the data/parameter field names: \code{ln_<prefix>_q}, \code{<prefix>_q_blocks},
#'   \code{Use<Fish/Srv>Idx}, \code{Use<Fish/Srv>Idx_pop}.
#' @param fleet_field Character. Name of the \code{$data} field giving the
#'   number of fleets. \code{"n_fish_fleets"} or \code{"n_srv_fleets"}.
#' @param fleet_label Character. Used only in the collected setup message,
#'   e.g. \code{"fishery fleet"} or \code{"survey fleet"}.
#'
#' @return The input \code{input_list} with \code{$map$ln_<prefix>_q} set to a
#'   factor vector.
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
      if(!q_spec[f] %in% c("est_all", "est_shared_r", "fix"))
        stop(prefix, "_q_spec not correctly specified. Should be one of these: est_all, est_shared_r, fix")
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
}

# Selectivity Maps ----------------------------------------------------------

#' Map fixed selectivity parameters (fishery, retention, or survey)
#'
#' Constructs the factor map for fixed-effects selectivity parameters
#' (\code{fish_fixed_sel_pars}, \code{ret_fixed_sel_pars}, or
#' \code{srv_fixed_sel_pars}) across region, bin, block, sex, and fleet,
#' handling every parametric selectivity form (logistic, gamma, exponential,
#' double normal, asymptotic logistic, bicubic spline) as well as
#' non-parametric selectivity with user-defined bin groupings. Fleet sharing
#' (\code{"est_shared_f_x"}) is handled in a second pass, copying the full
#' mapping from a reference fleet.
#'
#' Serves fishery, retention, and survey selectivity. \code{prefix} is
#' \code{"fish"}, \code{"ret"}, or \code{"srv"}; retention takes its own
#' \code{use_field} because it is switched on by the fishery side rather than
#' by a retention specific flag.
#'
#' @param input_list Named list with \code{$data}, \code{$par}, and \code{$map}
#'   sublists.
#' @param sel_pars_spec Character vector of length \code{n_<fleet_field>}.
#'   Options: \code{"est_all"}, \code{"est_shared_r"}, \code{"est_shared_s"},
#'   \code{"est_shared_r_s"}, \code{"fix"}, \code{"fix_<prefix>_sel_input"}, or
#'   \code{"est_shared_f_x"} (copy from fleet \code{x}).
#' @param bins Number of selectivity bins.
#' @param sel_nonpar_est_bins Optional list \code{[[fleet]][[block]]} of bin
#'   index groupings for non-parametric selectivity (model 5).
#' @param prefix Character, one of \code{"fish"}, \code{"ret"}, or \code{"srv"}.
#'   Drives the domain-specific field names: \code{use_fixed_<prefix>_sel},
#'   \code{<prefix>_sel_blocks}, \code{<prefix>_sel_model},
#'   \code{<prefix>_sel_bicubic_binnodes}/\code{_yrnodes},
#'   \code{<prefix>_fixed_sel_pars} (par/map name).
#' @param fleet_field Character. Name of the \code{$data} field giving the
#'   number of fleets to loop over (\code{"n_fish_fleets"} for both
#'   \code{"fish"} and \code{"ret"}, since retention shares fishery fleets;
#'   \code{"n_srv_fleets"} for \code{"srv"}).
#' @param use_field Character. Stub for the usage-indicator fields read by
#'   \code{\link{sel_has_data}}: \code{Use<use_field>} and its at-age
#'   counterpart \code{Use<use_field>AA}, each with a \code{_pop} variant.
#'   \code{"Catch"} for \code{"fish"}/\code{"ret"}; \code{"SrvIdx"} for
#'   \code{"srv"}.
#' @param fleet_label Character. Used only in the collected setup message,
#'   e.g. \code{"fishery fleet"} or \code{"survey fleet"}.
#'
#' @return The input \code{input_list} with \code{$map$<prefix>_fixed_sel_pars}
#'   set to a factor vector.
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
       !stringr::str_detect(sel_pars_spec[f], "est_shared_f_\\d+"))
      stop(prefix, "_fixed_sel_pars_spec not correctly specified. Should be one of these: est_all, est_shared_r, est_shared_r_s, est_shared_s, fix, or est_shared_f_# (where # is fleet number)")
    # checking fixed selex options
    if(input_list$data[[use_fixed_sel_field]][f] == 1 && stringr::str_detect(sel_pars_spec[f], 'est'))
      stop(use_fixed_sel_field, " has 1s for a given fleet, but ", prefix, "_fixed_sel_pars_spec is specified at an est variant.")
    if(input_list$data[[use_fixed_sel_field]][f] == 0 && sel_pars_spec[f] == fix_input_valid)
      stop(use_fixed_sel_field, " has 0s for a given fleet, but ", prefix, "_fixed_sel_pars_spec is specified at ", fix_input_valid)

    # Skip fleet sharing specs in first pass
    if(stringr::str_detect(sel_pars_spec[f], "est_shared_f")) next

    # sharing starts from the fleet's first region with data, since a fleet may never be seen in region one
    data_r <- which(sapply(1:input_list$data$n_regions, function(rr) sel_has_data(input_list$data, use_field, rr, f)))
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
            if(sel_model_this_block == 8) { # bicubic spline: flattened bin-node x year-node grid (group_bins below reduces to a plain 1:max_sel_pars mapping, same as other parametric forms)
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
              if(any(all_bins < 1) || any(all_bins > bins))
                stop(prefix, "_sel_nonpar_est_bins[[", f, "]][[", b, "]] contains indices outside 1:", bins)
              if(anyDuplicated(all_bins) > 0)
                stop(prefix, "_sel_nonpar_est_bins[[", f, "]][[", b, "]] has duplicate bin indices")
            }

            for(i in 1:max_sel_pars) {

              # get non-parametric selectivity bins
              group_bins <- if(sel_model_this_block %in% c(5,9,10)) bin_groups[[i]] else i

              # Estimate all selectivity fixed effects parameters within the constraints of the defined blocks
              if(sel_pars_spec[f] == "est_all") {
                for(bi in group_bins) map_sel_pars[r,bi,b,s,f] <- sel_pars_counter
                sel_pars_counter <- sel_pars_counter + 1
              } # end if

              # Estimating parameters shared across regions (but unique for each sex, fleet, parameter)
              if(sel_pars_spec[f] == 'est_shared_r' && r == anchor_r) {
                for(rr in 1:input_list$data$n_regions) {
                  if(sel_blocks_tmp[b] %in% input_list$data[[sel_blocks_field]][rr,,f]) {
                    for(bi in group_bins) map_sel_pars[rr, bi, b, s, f] <- sel_pars_counter
                  } # end if
                } # end rr loop
                sel_pars_counter <- sel_pars_counter + 1
              } # end if

              # Estimating parameters shared across sexes (but unique for each region, fleet, parameter)
              if(sel_pars_spec[f] == 'est_shared_s' && s == 1) {
                for(ss in 1:input_list$data$n_sexes) {
                  for(bi in group_bins) map_sel_pars[r, bi, b, ss, f] <- sel_pars_counter
                } # end ss loop
                sel_pars_counter <- sel_pars_counter + 1
              } # end if

              # Estimating parameters shared across regions and sexes (but unique for each fleet, parameter)
              if(sel_pars_spec[f] == 'est_shared_r_s' && r == anchor_r && s == 1) {
                for(rr in 1:input_list$data$n_regions) {
                  for(ss in 1:input_list$data$n_sexes) {
                    if(sel_blocks_tmp[b] %in% input_list$data[[sel_blocks_field]][rr,,f]) {
                      for(bi in group_bins) map_sel_pars[rr, bi, b, ss, f] <- sel_pars_counter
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
        for(bi in 1:d_sel[2]) {
          for(b in 1:d_sel[3]) {
            for(s in 1:d_sel[4]) {
              if(!is.na(map_sel_pars[r, bi, b, s, f])) next
              ref_r <- which(!is.na(map_sel_pars[, bi, b, s, flt_shared]))
              if(length(ref_r) > 0) map_sel_pars[r, bi, b, s, f] <- map_sel_pars[ref_r[1], bi, b, s, flt_shared]
            } # end s loop
          } # end b loop
        } # end bi loop
      } # end r loop
      collect_message(prefix, "_fixed_sel_pars_spec is specified as: ", sel_pars_spec[f], " for ", fleet_label, " ", f, " (sharing with fleet ", flt_shared, ")")
    } # end if statement
  } # end f loop

  # input into mapping list
  input_list$map[[par_name]] <- factor(map_sel_pars)
  return(input_list)
}

#' Map selectivity process error hyperparameters (fishery, retention, or survey)
#'
#' Builds the factor map for the variance and correlation hyperparameters of
#' continuous time-varying selectivity (\code{fishsel_pe_pars},
#' \code{retsel_pe_pars} or \code{srvsel_pe_pars}), selected by \code{prefix}
#' exactly as in \code{\link{do_fixed_sel_pars_mapping}}. Which parameters are
#' active follows the time-variation form: the iid and random walk forms use up to
#' two log sigmas, the 3D GMRF forms up to four (the partial correlations over
#' age, year and cohort plus a log sigma), and the 2D AR1 form three (the bin and
#' year correlations plus a log sigma). Fleet sharing is handled in a second pass.
#'
#' The hyperparameters have to match the deviation series the likelihood actually
#' evaluates, which is one per shared group read at the group's lowest bin and
#' first sex. Under iid or a random walk on a non-parametric fleet the log sigmas
#' are indexed by bin, so \code{"est_shared_b"} leaves one per bin group, and
#' sharing deviations across sexes leaves one set for the first sex under every
#' form. The rest are fixed. Deviations shared across regions share their sigmas
#' across regions, read at the fleet's first region with data, and a fleet using
#' another fleet's deviations (\code{"est_shared_f_x"}) uses that fleet's sigmas,
#' whatever \code{pe_pars_spec} says, since one series has one variance.
#'
#' @param input_list Named list with \code{$data}, \code{$par} and \code{$map}.
#' @param pe_pars_spec Character vector, one entry per fleet: \code{"est_all"},
#'   \code{"est_shared_r"}, \code{"est_shared_s"}, \code{"est_shared_r_s"}, those
#'   four with \code{_b} added, which put one standard deviation across every bin
#'   the fleet reads, \code{"fix"} or \code{"none"}, or
#'   \code{"est_shared_f_x"}.
#' @param corr_opt_semipar Character vector, one entry per fleet, of which
#'   correlation components to suppress under the semi-parametric forms:
#'   \code{NA}, \code{"corr_zero_y"}, \code{"corr_zero_b"},
#'   \code{"corr_zero_y_b"}, \code{"corr_zero_c"}, \code{"corr_zero_y_c"},
#'   \code{"corr_zero_b_c"} or \code{"corr_zero_y_b_c"}. The cohort options are
#'   valid for the 3D GMRF forms only.
#' @param bins Number of selectivity bins.
#' @param sel_devs_spec Character vector, one entry per fleet, the deviation
#'   specification passed to \code{\link{do_sel_devs_mapping}}. Read only to
#'   recognize which dims the deviations are shared over, and
#'   \code{"est_shared_f_x"} resolves to the referenced fleet's.
#' @param sel_devs_shared_bins List of integer vectors grouping the bins that
#'   share one estimated deviation, as passed to
#'   \code{\link{do_sel_devs_mapping}}.
#' @param sel_devs_pars List with one element per fleet naming the curve
#'   parameters that fleet's deviations apply to, as passed to
#'   \code{\link{do_sel_devs_mapping}}, or \code{NULL}. Only the named
#'   parameters keep a standard deviation.
#' @param prefix \code{"fish"}, \code{"ret"} or \code{"srv"}, which drives the
#'   field names \code{cont_tv_<prefix>_sel}, \code{<prefix>_sel_model},
#'   \code{<prefix>_selex_type} and \code{<prefix>sel_pe_pars}.
#' @param fleet_field Name of the \code{$data} field giving the number of fleets:
#'   \code{"n_fish_fleets"} for \code{"fish"} and \code{"ret"},
#'   \code{"n_srv_fleets"} for \code{"srv"}.
#' @param use_field Stub for the use indicator fields \code{\link{sel_has_data}}
#'   reads, \code{Use<use_field>} and \code{Use<use_field>AA} with their
#'   \code{_pop} variants: \code{"Catch"} for \code{"fish"} and \code{"ret"},
#'   \code{"SrvIdx"} for \code{"srv"}.
#' @param fleet_label Used only in the collected setup message.
#'
#' @return \code{input_list} with \code{$map$<prefix>sel_pe_pars} set to a factor
#'   vector.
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
  min_shared_bins <- unlist(lapply(sel_devs_shared_bins, min))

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
         !stringr::str_detect(pe_pars_spec[f], "est_shared_f_\\d+"))
        stop(prefix, "sel_pe_pars_spec not correctly specified. Should be one of these: est_all, est_shared_r, est_shared_r_s, est_shared_s, est_shared_b, est_shared_r_b, est_shared_b_s, est_shared_r_b_s, fix, or est_shared_f_# (where # is fleet number)")
    }

    # Skip fleet sharing specs in first pass
    if(!is.null(pe_pars_spec)) if(stringr::str_detect(pe_pars_spec[f], "est_shared_f")) next

    if(!is.null(pe_pars_spec) && pe_pars_spec[f] %in% shared_bin_pe_specs &&
       any(input_list$data[[cont_tv_field]][,f] %in% c(3,4,5)))
      stop(prefix, "sel_pe_pars_spec is '", pe_pars_spec[f], "' for ", fleet_label, " ", f,
           ", but that fleet's process error parameters are correlations and one standard deviation ",
           "rather than one standard deviation per bin. Sharing across bins is only supported when the ",
           "deviations are iid or a random walk.")

    # sharing anchors on the fleet's first region with data, as for the fixed effects
    data_r <- which(sapply(1:input_list$data$n_regions, function(rr) sel_has_data(input_list$data, use_field, rr, f)))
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

        # for a non-parametric fleet the sigmas sit on bins, so sharing bins leaves one deviation series
        # and one sigma per group, and the rest are never used
        nonpar_fleet <- all(input_list$data[[sel_model_field]][r,,f] %in% c(5,9,10))
        shares_bins <- !is.null(sel_devs_spec) && devs_spec_resolved[f] %in% shared_bin_specs && nonpar_fleet
        pe_slots <- if(shares_bins) min_shared_bins else 1:max_sel_pars # sigma slots this fleet reads

        # deviations on named curve parameters only, so only those parameters keep a sigma
        names_pars <- !is.null(devs_pars_resolved) && !is.null(devs_pars_resolved[[f]])
        if(names_pars && !shares_bins) {
          pe_slots <- devs_pars_resolved[[f]]
          if(!all(pe_slots %in% 1:max_sel_pars) || anyDuplicated(pe_slots) > 0)
            stop(prefix, "_sel_devs_pars for ", fleet_label, " ", f, " must name distinct parameters between 1 and ", max_sel_pars, ", the number that fleet's selectivity form has.")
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

              if(!nonpar_fleet)
                stop(prefix, "sel_pe_pars_spec is '", pe_pars_spec[f], "' for ", fleet_label, " ", f,
                     ", but that fleet's selectivity is parametric, so its process error slots are curve ",
                     "parameters rather than bins. Sharing one standard deviation across them would tie ",
                     "quantities on unrelated scales. Sharing across bins is only supported when the ",
                     "selectivity form is non-parametric.")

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
              if(!corr_opt_semipar[f] %in% c(NA, "corr_zero_y", "corr_zero_b", "corr_zero_y_b", "corr_zero_c", "corr_zero_y_c", "corr_zero_b_c", "corr_zero_y_b_c"))
                stop("corr_opt_semipar not correctly specified. Should be one of these: corr_zero_y, corr_zero_b, corr_zero_y_b, corr_zero_c, corr_zero_y_c, corr_zero_b_c, corr_zero_y_b_c, NA")
              if(opt == 5 && corr_opt_semipar[f] %in% c("corr_zero_c","corr_zero_y_c","corr_zero_b_c","corr_zero_y_b_c"))
                stop("Invalid corr_opt_semipar for 2dar1 (opt=5): cohort correlations are not allowed.")

              if (opt %in% c(3,4,5)) {
                # 2d and 3d options
                if (corr_opt_semipar[f] == "corr_zero_y")    map_pe_pars[,2,,f]     <- NA
                if (corr_opt_semipar[f] == "corr_zero_b")    map_pe_pars[,1,,f]     <- NA
                if (corr_opt_semipar[f] == "corr_zero_y_b")  map_pe_pars[,1:2,,f]   <- NA
              }

              if(opt %in% c(3,4)) {
                # 3d gmrf options only (adds the cohort dimension)
                if (corr_opt_semipar[f] == "corr_zero_c")      map_pe_pars[,3,,f]   <- NA
                if (corr_opt_semipar[f] == "corr_zero_y_c")    map_pe_pars[,2:3,,f] <- NA
                if (corr_opt_semipar[f] == "corr_zero_b_c")    map_pe_pars[,c(1,3),,f] <- NA
                if (corr_opt_semipar[f] == "corr_zero_y_b_c")  map_pe_pars[,1:3,,f] <- NA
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
      data_r <- which(sapply(1:input_list$data$n_regions, function(rr) sel_has_data(input_list$data, use_field, rr, f)))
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
}

#' Map selectivity deviation parameters (fishery, retention, or survey)
#'
#' Constructs the factor map for continuous time-varying selectivity
#' deviations (\code{ln_fishsel_devs}, \code{ln_retsel_devs}, or
#' \code{ln_srvsel_devs}) across region, year, bin, sex, and fleet. For
#' iid/random-walk forms, active bins are governed by the fitted selectivity
#' model's parameter count; for 3D GMRF/2D AR1 forms, every age bin is active.
#' Bin groupings (\code{sel_devs_shared_bins}, used by \code{"est_shared_b"} and
#' its combinations) apply wherever the deviations are indexed by bin: the GMRF
#' and AR1 forms, and the non-parametric selectivity forms under iid or a random
#' walk. Fleet sharing (\code{"est_shared_f_x"}) is handled in a second pass.
#'
#' Serves fishery, retention, and survey selectivity, selected by
#' \code{prefix} exactly as in \code{\link{do_fixed_sel_pars_mapping}}.
#'
#' @param input_list Named list with \code{$data}, \code{$par}, and \code{$map}
#'   sublists.
#' @param sel_devs_spec Character vector of length \code{n_<fleet_field>}.
#'   Options: \code{"est_all"}, \code{"est_shared_r"}, \code{"est_shared_s"},
#'   \code{"est_shared_r_s"}, \code{"est_shared_b"}, \code{"est_shared_r_b"},
#'   \code{"est_shared_b_s"}, \code{"est_shared_r_b_s"},
#'   \code{"fix"}/\code{"none"}, or \code{"est_shared_f_x"}.
#' @param sel_devs_shared_bins List of integer vectors, each defining a group
#'   of bins that share a single estimated deviation. Required when
#'   \code{sel_devs_spec} includes \code{"est_shared_b"} or its variants.
#' @param sel_devs_pars List with one element per fleet naming the curve
#'   parameters that fleet's iid or random walk deviations apply to, or
#'   \code{NULL} for every parameter. \code{list(1:2)} on a double logistic lets
#'   the ascending limb vary by year and keeps the descending limb constant.
#' @param dont_est_dev_first Integer vector \code{[n_<fleet_field>]} of 0/1, or
#'   \code{NULL}. Where \code{1}, the deviations of year one are dropped from
#'   the map so the walk starts in year two and the fixed selectivity parameters
#'   hold year one. Refused for the GMRF and 2D AR1 forms, whose deviations are a
#'   field rather than a walk anchored at year one.
#' @param bins Number of selectivity bins.
#' @param prefix Character, one of \code{"fish"}, \code{"ret"}, or \code{"srv"}.
#'   Drives the domain-specific field names: \code{cont_tv_<prefix>_sel},
#'   \code{<prefix>_sel_model}, \code{ln_<prefix>sel_devs} (par/map name, no
#'   underscore before "sel").
#' @param fleet_field Character. Name of the \code{$data} field giving the
#'   number of fleets (\code{"n_fish_fleets"} for \code{"fish"}/\code{"ret"};
#'   \code{"n_srv_fleets"} for \code{"srv"}).
#' @param use_field Character. Stub for the usage-indicator fields read by
#'   \code{\link{sel_has_data}}: \code{Use<use_field>} and its at-age
#'   counterpart \code{Use<use_field>AA}, each with a \code{_pop} variant.
#'   \code{"Catch"} for \code{"fish"}/\code{"ret"}; \code{"SrvIdx"} for
#'   \code{"srv"}.
#' @param fleet_label Character. Used only in the collected setup message.
#'
#' @return The input \code{input_list} with \code{$map$ln_<prefix>sel_devs}
#'   set to a factor vector, and \code{$data$map_ln_<prefix>sel_devs} set to
#'   the equivalent integer array.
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
           !stringr::str_detect(sel_devs_spec[f], "est_shared_f_\\d+"))
          stop(prefix, "_sel_devs_spec not correctly specified. Should be one of these: est_all, est_shared_r, est_shared_r_s, est_shared_s, est_shared_b, est_shared_r_b, est_shared_r_b_s, est_shared_r_s, fix, or est_shared_f_# (where # is fleet number)")
        # sharing across bins needs the deviations indexed by bin: true for the GMRF and AR1 forms and
        # for non-parametric forms under iid or a walk, not for a parametric form under those
        nonpar_fleet <- all(input_list$data[[sel_model_field]][r,,f] %in% c(5,9,10))
        if(sel_devs_spec[f] %in% c("est_shared_b", "est_shared_r_b", "est_shared_r_b_s", "est_shared_b_s") &&
           !input_list$data[[cont_tv_field]][r,f] %in% c(3,4,5) && !nonpar_fleet)
          stop("Sharing bin deviations is only supported when the deviations are indexed by bin: either a GMRF or AR1 time-varying form, or a non-parametric selectivity form. A parametric form under iid or a random walk indexes its deviations by parameter instead.")
       }

      # named parameters need deviations on curve parameters: iid or a random walk on a parametric form
      names_pars <- !is.null(sel_devs_pars) && !is.null(sel_devs_pars[[f]])
      if(names_pars && (!input_list$data[[cont_tv_field]][r,f] %in% c(1,2) || any(input_list$data[[sel_model_field]][r,,f] %in% c(5,9,10))))
        stop(prefix, "_sel_devs_pars names parameters for ", fleet_label, " ", f, ", but that fleet's deviations are not iid or a random walk on the parameters of a parametric form. Under a GMRF, a 2D AR1 or a non-parametric form the deviations are indexed by bin. Set that fleet's element to NULL.")

      # Skip fleet sharing specs in first pass
      if(!is.null(sel_devs_spec)) if(stringr::str_detect(sel_devs_spec[f], "est_shared_f")) next

      for(s in 1:input_list$data$n_sexes) {
        for(y in 1:(length(input_list$data$years) + input_list$data$n_proj_yrs_devs)) {

          # Which regions actually have data for this fleet
          reg_has_dat <- sapply(1:input_list$data$n_regions, function(rr)
            sel_has_data(input_list$data, use_field, rr, f))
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
            max_sel_pars <- max(sapply(unique(input_list$data[[sel_model_field]][r,,f]), sel_dev_slot_count))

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
      if(input_list$data[[cont_tv_field]][1,f] %in% c(3,4,5))
        stop(prefix, "sel_dont_est_dev_first is 1 for ", fleet_label, " ", f, ", but that fleet's deviations are a ",
             "field over years and bins (3dmarg, 3dcond or 2dar1) rather than a walk anchored at year one. ",
             "Dropping one year from the map would leave those cells inside a joint density they are no longer ",
             "estimated in. Starting the walk in year two is only supported when the deviations are iid or a ",
             "random walk.")
      map_sel_devs[,1,,,f] <- NA
      collect_message(prefix, "sel deviations for ", fleet_label, " ", f, " start in year two, so the fixed selectivity parameters hold year one")
    } # end f loop
  }

  # input into mapping list
  input_list$map[[par_name]] <- factor(map_sel_devs)
  input_list$data[[paste0("map_", par_name)]] <- array(as.numeric(input_list$map[[par_name]]), dim = dim(input_list$par[[par_name]]))

  return(input_list)
}

# Deviation Map Sync --------------------------------------------------------

#' Refresh the map mirrors kept in the data list
#'
#' Several deviation penalties key on a copy of their parameter's factor map
#' kept in the data list under \code{map_<par>}, since the map itself is
#' applied by \code{RTMB::MakeADFun} and is invisible inside the objective.
#' Those copies are written at setup, so a map edited by hand afterwards would
#' otherwise leave the penalty evaluating deviations that are no longer
#' estimated. Rebuilding the mirrors from the map immediately before the model
#' is constructed keeps the two in sync. Anything not previously in map is left untouched.
#'
#'
#' @param data Named list of model data, as passed to \code{RTMB::MakeADFun}.
#' @param mapping Named list of factor maps, as passed to
#'   \code{RTMB::MakeADFun}.
#'
#' @return \code{data} with every \code{map_<par>} element refreshed from
#'   \code{mapping[[par]]}.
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
  }

  # deviations a dsem takes over lose their own penalty (i.e., wt_rec etc)
  data <- apply_dsem_link_switch(data)

  # update the penalization for rec devs in early years
  if(!is.null(data$dont_pen_recdev_first) && data$dont_pen_recdev_first > 0 && !is.null(data$map_ln_RecDevs)) {
    data$map_ln_RecDevs[,,seq_len(data$dont_pen_recdev_first)] <- NA
  }

  return(data)
}

# Prior Jacobian Rows -------------------------------------------------------

#' Which prior rows add a Jacobian, read from the map
#'
#' Under \code{prior_jacobian = 1} only the first row on each estimated
#' parameter adds the log-Jacobian, and a Dirichlet row leaves out the
#' proportions whose logits the map fixes.
#'
#' @param data Named list of model data.
#' @param parameters Named list of parameters, read for their dims.
#' @param mapping Named list of factor maps.
#'
#' @return \code{NULL} unless \code{data$prior_jacobian} is \code{1}. Otherwise
#'   a list with a \code{0} or \code{1} for each row of \code{fish_selex},
#'   \code{ret_selex}, \code{srv_selex}, \code{h}, \code{stray_rate} and
#'   \code{tagrep}, and for each row of \code{movement},
#'   \code{rec_region_prop} and \code{rec_seas_prop} a \code{0} or \code{1}
#'   for each proportion, \code{1} where its logit adds to the Jacobian.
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
    for(i in seq_len(nrow(data$h_prior))) row_par_num[i] <- h_par_num[data$h_prior$pop[i], data$h_prior$region[i]]
    jacobian_rows$h <- get_first_row_on_par(row_par_num)
  }

  # stray rate, by population and block
  if(isTRUE(data$use_stray_rate_prior == 1) && !is.null(data$stray_rate_prior)) {
    stray_par_num <- get_par_map_numbers(parameters$stray_rate_pars, mapping$stray_rate_pars)
    row_par_num <- rep(NA, nrow(data$stray_rate_prior))
    for(i in seq_len(nrow(data$stray_rate_prior))) row_par_num[i] <- stray_par_num[data$stray_rate_prior$pop[i], data$stray_rate_prior$block[i]]
    jacobian_rows$stray_rate <- get_first_row_on_par(row_par_num)
  }

  # tag reporting rate, by region, block and fleet
  if(isTRUE(data$use_conv_tag_fishrep_prior == 1) && !is.null(data$conv_tag_fishrep_prior)) {
    tag_prior <- data$conv_tag_fishrep_prior
    tagrep_par_num <- get_par_map_numbers(parameters$conv_tag_fish_reporting_pars, mapping$conv_tag_fish_reporting_pars)
    row_par_num <- rep(NA, nrow(tag_prior))
    for(i in seq_len(nrow(tag_prior))) row_par_num[i] <- tagrep_par_num[tag_prior$region[i], tag_prior$block[i], tag_prior$fleet[i]]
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
    for(i in seq_len(nrow(move_prior))) jacobian_rows$movement[[i]] <- first_row[i] * as.numeric(!is.na(prop_par_num[[i]]))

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
    for(i in seq_len(nrow(data$rec_region_prop_prior))) jacobian_rows$rec_region_prop[[i]] <- first_row[i] * as.numeric(!is.na(prop_par_num[[i]]))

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
    for(i in seq_len(nrow(data$rec_seas_prop_prior))) jacobian_rows$rec_seas_prop[[i]] <- first_row[i] * as.numeric(!is.na(prop_par_num[[i]]))

  }

  return(jacobian_rows)
} # end function

#' Parameter number of every value of a parameter array, read from its map
#'
#' @param par_array Parameter array.
#' @param par_map Its factor map, \code{NULL} when every value is its own
#'   parameter.
#'
#' @return An array the shape of \code{par_array}, \code{NA} where the map
#'   fixes a value. \code{NULL} when \code{par_array} is.
#'
#' @keywords internal
get_par_map_numbers <- function(par_array, par_map) {
  if(is.null(par_array)) return(NULL)
  par_dims <- dim(par_array)
  if(is.null(par_dims)) par_dims <- length(par_array)
  if(is.null(par_map)) return(array(as.numeric(seq_along(par_array)), dim = par_dims)) # every value its own parameter
  array(as.numeric(par_map), dim = par_dims)
}

#' First prior row on each estimated parameter
#'
#' @param row_par_num Parameter number each row reads, \code{NA} where the map
#'   fixes it. For Dirichlet rows, a list with the logits' parameter numbers
#'   for each row.
#'
#' @return \code{1} for the first row on each estimated parameter, or set of
#'   parameters, and \code{0} for every other row.
#'
#' @keywords internal
get_first_row_on_par <- function(row_par_num) {
  first_row <- rep(0, length(row_par_num))
  for(i in seq_along(row_par_num)) {
    if(all(is.na(row_par_num[[i]]))) next # fixed by the map
    on_earlier_row <- FALSE
    for(j in seq_len(i - 1)) if(identical(row_par_num[[j]], row_par_num[[i]])) on_earlier_row <- TRUE # an earlier row already adds this jacobian
    if(!on_earlier_row) first_row[i] <- 1
  } # end i loop
  first_row
}
