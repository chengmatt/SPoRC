# Stage 3 of 3: post fit
#
# One step ahead residuals for compositions, indices and tags. The internal routines read what the objective
# stored; run_external_comp_osa recomputes them for compositions the objective did not have.

#' Internal function to compute OSA residuals for a single composition slice
#'
#' Backend function used by [get_osa()] to calculate one-step-ahead (OSA) residuals
#' from observed and expected composition data.
#'
#' @param obs Matrix of observed compositions (rows = years, columns = bins)
#' @param exp Matrix of expected compositions (same shape as obs)
#' @param N Sample size for multinomial/Dirichlet-multinomial
#' @param DM_theta Dirichlet-multinomial overdispersion parameter(s)
#' @param LN_Sigma Logistic-normal covariance matrix
#' @param fleet Fleet identifier
#' @param index Vector of composition bins (last entry dropped for logistic-normal)
#' @param years Vector of years corresponding to rows of obs/exp
#' @param index_label Character describing ages or lengths
#' @param comp_like Integer specifying likelihood:
#'   \describe{
#'     \item{0}{multinomial}
#'     \item{1}{Dirichlet-multinomial}
#'     \item{2-4}{logistic-normal variants}
#'   }
#'
#' @return A list containing:
#' \describe{
#'   \item{res}{Data frame of OSA residuals with columns fleet, index_label, year, index, resid}
#' }
#'
#' @keywords internal
run_external_comp_osa <- function(obs,
                    exp,
                    N = NULL,
                    DM_theta = NULL,
                    LN_Sigma = NULL,
                    fleet,
                    index,
                    years,
                    index_label,
                    comp_like) {

  if(!requireNamespace("compResidual", quietly = TRUE)) {
    stop("Package 'compResidual' is required for get_osa(). Please install it with remotes::install_github('fishfollower/compResidual/compResidual').")
  } else{
    set.seed(722533474)

    # Multinomial
    if(comp_like == 0) {
      if(is.null(N)) stop("N is NULL. Please provide the appropriate values for the Multinomial!")
      o <- round(N * obs / rowSums(obs), 0) # get observed (needs to be integers)
      p <- exp / rowSums(exp) # get expected
      res <- compResidual::resMulti(t(o), t(p)) # get residuals
      # clean up residual dataframe
      mat <- t(matrix(res, nrow = nrow(res), ncol = ncol(res))) # coerce into matrix
      dimnames(mat) <- list(year = years, index = index[1:(length(index) - 1)]) # name matrix
    }

    # Dirichlet-Multinomial
    if(comp_like == 1) {
      if(is.null(N) || is.null(DM_theta)) stop("N or DM_theta is NULL. Please provide the appropriate values for the Dirichlet-multinomial!")
      o <- round(N * obs / rowSums(obs), 0) # get observed (needs to be integers)
      p <- N * DM_theta * exp / rowSums(exp) # get expected
      res <- compResidual::resDirM(obs = t(o), alpha = t(p)) # get residuals
      # clean up residual dataframe
      mat <- t(matrix(res, nrow = nrow(res), ncol = ncol(res))) # coerce into matrix
      dimnames(mat) <- list(year = years, index = index[1:(length(index) - 1)]) # name matrix
    }

    # Logistic Normal
    if(comp_like %in% c(2:4)) {
      if(is.null(LN_Sigma)) stop("LN_Sigma is NULL. Please provide the appropriate values for the Logistic Normal!")
      # create residual dataframe
      mat <-  matrix(NA, ncol = ncol(t(obs)), nrow = nrow(t(obs)) - 1)
      # Transpose
      obs <- t(obs)
      exp <- t(exp)

      # loop through to normalize compositions and get OSAs
      for(i in seq_along(years)) {

        # normalize compositions
        tmp_obs <- obs[,i] / sum(obs[,i])
        tmp_exp <- exp[,i] / sum(exp[,i])

        # figure out zeros and keep track of original indices
        zeros <- which(tmp_obs == 0)
        original_length <- length(tmp_obs)

        if(length(zeros) > 0) {
          # Keep track of non-zero indices for mapping back
          non_zero_indices <- setdiff(1:original_length, zeros)
          tmp_obs <- tmp_obs[-zeros] / sum(tmp_obs[-zeros]) # renormalize w/o zeros
          tmp_exp <- tmp_exp[-zeros] / sum(tmp_exp[-zeros]) # renormalize w/o zeros
          tmp_Sigma <- LN_Sigma[-zeros, -zeros]
        } else {
          tmp_Sigma <- LN_Sigma
          non_zero_indices <- 1:original_length
        }

        # transform and drop last bin after filtering zeros
        tmp_obs <- compResidual::logistictransf(tmp_obs, FALSE)
        tmp_exp <- compResidual::logistictransf(tmp_exp, FALSE)
        tmp_Sigma <- tmp_Sigma[-nrow(tmp_Sigma), -ncol(tmp_Sigma)] # remove last bins

        # Update non_zero_indices to account for dropped last bin
        non_zero_indices <- non_zero_indices[-length(non_zero_indices)]

        # set up TMB OSA lists
        dat <- list()
        dat$code <- 4
        dat$obs <- tmp_obs
        dat$mu <- tmp_exp
        dat$Sigma <- tmp_Sigma
        param <- list(dummy = 0)

        # get OSAs
        obj <- TMB::MakeADFun(dat, param, DLL = "compResidual", silent = FALSE)
        nlminb(obj$par, obj$fn, obj$gr)
        tmp <- TMB::oneStepPredict(
          obj,
          observation.name = "obs",
          data.term.indicator = "keep",
          method = "oneStepGaussianOffMode",
          trace = FALSE,
          reverse = TRUE
        )

        # store OSAs
        mat[non_zero_indices, i] <- tmp$residual
      } # end i loop

      # clean up amtrix
      mat <- t(mat) # transpose to year x bins
      dimnames(mat) <- list(year = years, index = index[1:(length(index) - 1)]) # name matrix

    } # end logistic normal

    res_df <- reshape2::melt(mat, value.name = "resid") %>% # turn into dataframe
      dplyr::mutate(fleet = fleet, index_label = index_label) %>%
      dplyr::relocate(fleet, index_label, .before = year)

    return(list(res = res_df))
  }

}

#' Map a composition data source to its internal-OSA field names
#'
#' Translates a composition data source identifier into the exact field names
#' used in the model \code{data} list and the RTMB-tracked OSA vector name,
#' following the naming convention used throughout \code{SPoRC_rtmb.R} (e.g.
#' \code{ObsFishAgeComps}, \code{ISS_FishAgeComps}, \code{FishAgeComps_Type},
#' \code{ObsFishAgeComps_osa_discrete}).
#'
#' @param comp_source One of \code{"FishAge"}, \code{"FishLen"}, \code{"SrvAge"}, \code{"SrvLen"}.
#' @param pop Logical; population-specific composition source.
#' @param discard Logical; discard composition source (only valid for Fish* sources).
#'
#' @return A named list of field names: \code{Obs}, \code{ISS}, \code{Wt}, \code{Use},
#'   \code{Type}, \code{LikeType}, \code{n_fleets_field}.
#' @keywords internal
comp_osa_field_map <- function(comp_source, pop = FALSE, discard = FALSE) {
  valid_sources <- c("FishAge", "FishLen", "SrvAge", "SrvLen")
  if(!comp_source %in% valid_sources) {
    stop("`comp_source` must be one of: ", paste(valid_sources, collapse = ", "))
  }
  if(discard && grepl("^Srv", comp_source)) {
    stop("`discard = TRUE` is only valid for Fish* sources (FishAge, FishLen).")
  }
  suffix <- paste0(if(discard) "_discard" else "", if(pop) "_pop" else "")
  list(
    Obs      = paste0("Obs", comp_source, "Comps", suffix),
    ISS      = paste0("ISS_", comp_source, "Comps", suffix),
    Wt       = paste0("Wt_", comp_source, "Comps", suffix),
    Use      = paste0("Use", comp_source, "Comps", suffix),
    Type     = paste0(comp_source, "Comps", suffix, "_Type"),
    LikeType = paste0(comp_source, "Comps", suffix, "_LikeType"),
    Bins     = paste0(comp_source, "Comps", suffix, "_bins"),
    n_fleets_field = if(grepl("^Srv", comp_source)) "n_srv_fleets" else "n_fish_fleets"
  )
}

#' Default bin labels for an internal OSA call
#'
#' \code{bins} and \code{bin_label} label the residual's bin axis, and
#' \code{\link{plot_resids}} draws its second panel against them. Left empty
#' the label columns never reach the residual frame and that panel errors when it
#' is printed, so they are filled from the data here: the observed age bins for
#' an age or conditional age-at-length source and the length bins for a length
#' source. The observed bins are read off the observation array, since ageing
#' error can leave fewer of them than the model has.
#'
#' @param data Data list from the fitted model.
#' @param comp_source Composition source name, as \code{\link{get_osa}} takes it.
#' @param pop,discard Whether the source is population-specific or the discard
#'   data source, as \code{\link{get_osa}} takes them.
#'
#' @returns List with \code{bins} and \code{bin_label}.
#'
#' @keywords internal
osa_default_bins <- function(data, comp_source, pop = FALSE, discard = FALSE) {

  is_caal <- comp_source %in% c("Fish_caal", "Srv_caal")
  is_len <- grepl("Len$", comp_source)

  if(is_caal) {
    obs_data_field <- paste0("Obs", comp_source)
    n_bins <- dim(data[[obs_data_field]])[5] # region, year, season, len, AGE, sex, fleet
  } else {
    obs_data_field <- comp_osa_field_map(comp_source, pop = pop, discard = discard)$Obs
    n_bins <- dim(data[[obs_data_field]])[if(pop) 5 else 4]
  }

  if(is_len) {
    recorded <- obs_len_labels(data) # the first model length in each recorded bin
    bins <- if(length(recorded) == n_bins) recorded else seq_len(n_bins)
    return(list(bins = bins, bin_label = "Length"))
  }

  # ages: the model's own when the observation has all of them, the bin index otherwise,
  # since which model ages an observed bin covers is the ageing error's business
  bins <- if(length(data$ages) == n_bins) data$ages else seq_len(n_bins)
  return(list(bins = bins, bin_label = "Age"))
}

#' Keep-subset for internal OSA residuals
#'
#' Elements flagged \code{last_in_group == TRUE} are the statistically
#' determined/reference cell of their group (excluded from the discrete OSA
#' evaluation).
#'
#' @param last_in_group Logical vector (with possible NAs), as produced by
#'   \code{pack_comp_osa(..., return_labels = TRUE)} or
#'   \code{pack_tag_osa(..., return_labels = TRUE)}.
#' @return Integer vector of positions to keep.
#' @keywords internal
osa_keep_subset <- function(last_in_group) {
  which(is.na(last_in_group) | !last_in_group)
}

#' Validate an internal-OSA \code{method}
#'
#' The internal OSA path deliberately restricts \code{RTMB::oneStepPredict()}'s
#' \code{method} to the generic/Gaussian family. In particular the \code{"cdf"}
#' method is disallowed: it is numerically fragile for the discrete
#' (multinomial / count) likelihoods used here and can silently return
#' mis-calibrated residuals, so only \code{"oneStepGeneric"},
#' \code{"oneStepGaussian"}, and \code{"oneStepGaussianOffMode"} are accepted.
#'
#' @param method Character scalar method name.
#' @return \code{method} invisibly, if valid; otherwise an error is raised.
#' @keywords internal
validate_osa_method <- function(method) {
  allowed <- c("oneStepGeneric", "oneStepGaussianOffMode", "oneStepGaussian")
  if(!method %in% allowed) {
    stop("OSA method '", method, "' is invalid! Must be one of: ",
         paste(allowed, collapse = ", "),
         " (the 'cdf' method is not permitted for internal OSA residuals).")
  }
  invisible(method)
}

#' Call \code{RTMB::oneStepPredict()} with the model's TMB DLL resolved
#'
#' Used by the internal OSA routines, and works around two quirks of
#' \code{\link[RTMB]{oneStepPredict}}:
#' \itemize{
#'   \item Its \code{parallel} branch calls \code{TMB::openmp()} without a
#'     \code{DLL} argument, so TMB falls back to guessing the DLL and errors
#'     with "Multiple TMB models loaded" whenever a session has more than one
#'     TMB DLL loaded (e.g. RTMB alongside compResidual, which
#'     \code{\link{run_external_comp_osa}} loads).
#'   \item \code{discreteSupport} and \code{range} are detected with
#'     \code{missing()}, so giving either a \code{NULL} is not the same as
#'     omitting it: a \code{NULL} support puts a continuous family on the mixed
#'     discrete/continuous path, which then errors under every Gaussian method
#'     and demands a \code{range} under \code{oneStepGeneric}. Both are
#'     forwarded here only when they are non-\code{NULL}.
#' }
#'
#' @param model A fitted RTMB model object from \code{\link{fit_model}}.
#' @param ... Further arguments passed to \code{\link[RTMB]{oneStepPredict}}.
#' @param discreteSupport Values a discrete observation can take, or \code{NULL}
#'   (the default) to omit the argument.
#' @param range Interval a part discrete observation's continuous part is integrated
#'   over (a tweedie's is \code{c(0, Inf)}), or \code{NULL} (the default) to omit it.
#' @param parallel Whether or not to parallelize OSA computation. Defaults to
#'   \code{FALSE}.
#'
#' @return The \code{\link[RTMB]{oneStepPredict}} result.
#' @keywords internal
osa_one_step_predict <- function(model, ..., discreteSupport = NULL, range = NULL, parallel = FALSE) {

  run_osa <- function(use_parallel) {
    extra <- list()
    if(!is.null(discreteSupport)) extra$discreteSupport <- discreteSupport
    if(!is.null(range)) extra$range <- range
    do.call(RTMB::oneStepPredict, c(list(model), list(...), extra, list(parallel = use_parallel)))
  }

  # only the parallel branch uses TMB's DLL guess, so a serial call needs nothing done to it
  if(!isTRUE(parallel)) return(run_osa(parallel))

  # with no DLL to work from, use oneStepPredict's usual path
  dll <- model$env$DLL
  if(!is.character(dll) || length(dll) != 1 || !nzchar(dll)) return(run_osa(parallel))

  openmp_orig <- get("openmp", envir = asNamespace("TMB"))
  openmp_dll <- openmp_orig
  formals(openmp_dll)$DLL <- dll

  bound <- tryCatch({
    utils::assignInNamespace("openmp", openmp_dll, ns = "TMB")
    TRUE
  }, error = function(e) FALSE)

  if(!bound) {
    warning("Unable to bind TMB DLL '", dll, "' for parallel OSA computation; running serially instead.")
    return(run_osa(FALSE))
  }

  on.exit(utils::assignInNamespace("openmp", openmp_orig, ns = "TMB"), add = TRUE)
  run_osa(TRUE)
}

#' Run internal (model-based) OSA residuals for a composition data source
#'
#' Internal counterpart to \code{\link{run_external_comp_osa}}'s external (post-hoc,
#' compResidual-based) path, called by \code{\link{get_osa}} when a fitted
#' \code{model} is supplied. Calls \code{RTMB::oneStepPredict()} directly on
#' the model's internally tracked OSA vector (built via
#' \code{do_internal_comp_osa = TRUE} in \code{\link{Setup_Mod_Dim}}), and
#' relabels the resulting residuals using \code{\link{pack_comp_osa}}'s
#' \code{return_labels = TRUE} output so the result matches the same
#' \code{res} columns produced by the external path.
#'
#' @param model A fitted RTMB model object from \code{\link{fit_model}}, built
#'   with \code{do_internal_comp_osa = TRUE}.
#' @param data The model \code{data} list (e.g. \code{input_list$data}) used
#'   to build \code{model}.
#' @param comp_source One of \code{"FishAge"}, \code{"FishLen"}, \code{"SrvAge"}, \code{"SrvLen"}.
#' @param family \code{"discrete"} or \code{"continuous"}, which tracked vector to read for
#'   \code{comp_source}. Under \code{dsem = TRUE} the covariate kind: \code{"continuous"},
#'   \code{"bernoulli"}, \code{"poisson"} or \code{"tweedie"}.
#' @param pop Logical; population-specific composition source. Default \code{FALSE}.
#' @param discard Logical; discard composition source. Default \code{FALSE}.
#' @param bins Vector of age or length bin labels for display. Must span every observed bin of the data source, not just
#'   the ones a \code{*_bins} restriction fits: residuals are labeled by true
#'   observed bin number, so a subset here shifts every label.
#' @param bin_label Character label describing whether bins represent ages or lengths.
#' @param parallel Whether or not to parallelize OSA computation. Defaults to \code{FALSE}.
#' @param seed Seed for the uniform draw that places a discrete residual in its CDF
#'   step, \code{RTMB::oneStepPredict}'s 123 by default. Vary it across simulation
#'   replicates, or they all take the same draws.
#' @param osa_method Optional override for \code{RTMB::oneStepPredict}'s \code{method}.
#'   Must be one of \code{"oneStepGeneric"}, \code{"oneStepGaussianOffMode"}, or
#'   \code{"oneStepGaussian"}; the \code{"cdf"} method is not permitted (it is
#'   numerically fragile for the discrete likelihoods used here). Defaults to
#'   \code{"oneStepGeneric"} for discrete data and \code{"oneStepGaussianOffMode"}
#'   for continuous (logistic-normal) data. See
#'   \code{\link[TMB:oneStepPredict]{TMB::oneStepPredict}} for further details.
#'   Note that if data are discrete, the only valid option is \code{"oneStepGeneric"}.
#'
#' @return A list with one element \code{res}, matching \code{\link{get_osa}}'s
#'   external-mode columns (\code{fleet}, \code{index_label}, \code{year},
#'   \code{index}, \code{resid}, \code{region}, \code{sex}, \code{seas},
#'   \code{comp_type}) plus a \code{pop} column (population index; always 1 for
#'   \code{pop = FALSE} sources), or \code{NULL} if no data of the requested
#'   family/source is present.
#' @keywords internal
run_internal_comp_osa <- function(
  model,
  data,
  comp_source,
  family,
  pop = FALSE,
  discard = FALSE,
  parallel = FALSE,
  bins,
  bin_label,
  osa_method = NULL,
  seed = 123
) {

  field_map <- comp_osa_field_map(comp_source, pop = pop, discard = discard)
  n_pop <- if(pop) data$n_pop else 1

  packed <- pack_comp_osa(
    ObsArr = data[[field_map$Obs]], ISSArr = data[[field_map$ISS]], WtArr = data[[field_map$Wt]],
    UseArr = data[[field_map$Use]], TypeMat = data[[field_map$Type]], LikeTypeVec = data[[field_map$LikeType]],
    n_yrs = length(data$years), n_seas = data$n_seas, n_fleets = data[[field_map$n_fleets_field]],
    n_sexes = data$n_sexes, addtocomp = data$addtocomp, family = family,
    pop = pop, n_pop = n_pop, return_labels = TRUE,
    # must match what the objective packed, or the tracked vector is a different length
    BinsArr = bins_or_null(data[[field_map$Bins]])
  )

  if(is.null(packed)) {
    warning("No '", family, "' family data found for comp_source '", comp_source, "'; returning NULL.")
    return(NULL)
  }

  tracked_name <- paste0(field_map$Obs, "_osa_", family)
  discrete <- (family == "discrete")
  method <- if(!is.null(osa_method)) osa_method else if(discrete) "oneStepGeneric" else "oneStepGaussianOffMode"
  validate_osa_method(method)
  subset_idx <- osa_keep_subset(packed$labels$last_in_group)

  osa <- osa_one_step_predict(
    model,
    observation.name = tracked_name,
    seed = seed,
    method = method,
    discrete = discrete,
    parallel = parallel,
    subset = subset_idx,
    trace = FALSE,
    discreteSupport = if(discrete) 0:max(model$env$obs[[tracked_name]]) else NULL
  )

  lab <- packed$labels[subset_idx, ]
  lab$resid <- osa$residual

  res <- lab %>%
    dplyr::transmute(
      fleet = as.character(fleet),
      index_label = bin_label,
      year = year,
      index = bins[bin],
      resid = resid,
      region = region,
      sex = sex,
      seas = season,
      pop = pop,
      comp_type = dplyr::case_when(
        comp_type == 0 ~ "Aggregated",
        comp_type == 1 ~ "SpltR_SpltS",
        TRUE           ~ "SpltR_JntS"
      )
    )

  osa_out <- list(res = res)
  class(osa_out) <- c("sporc_osa", class(osa_out)) # label for plot()
  osa_out
}

#' Run internal (model-based) OSA residuals for conditional age-at-length data
#'
#' Internal counterpart to \code{\link{run_internal_comp_osa}} for CAAL data
#' packed via \code{\link{pack_caal_osa}} (requires
#' \code{do_internal_comp_osa = TRUE} in \code{\link{Setup_Mod_Dim}}). Called by
#' \code{\link{get_osa}} when \code{comp_source} is \code{"Fish_caal"} or
#' \code{"Srv_caal"}. CAAL has only the discrete families, so there is no
#' family argument; the residuals come back with an extra \code{len} column
#' giving the length bin each age composition was conditioned on.
#'
#' @param model Fitted model object.
#' @param data The data list the model was built from.
#' @param comp_source Either \code{"Fish_caal"} or \code{"Srv_caal"}.
#' @param bins Age bins, used to label the residuals. Must span every observed bin of the data source, not just
#'   the ones a \code{*_bins} restriction fits: residuals are labeled by true
#'   observed bin number, so a subset here shifts every label.
#' @param bin_label Label for the bin axis, typically \code{"Age"}.
#' @param osa_method Optional override for the \code{oneStepPredict} method.
#' @param parallel Logical, passed to \code{oneStepPredict}.
#'
#' @return A list with one element \code{res}, matching
#'   \code{\link{run_internal_comp_osa}}'s columns plus a \code{len} column.
#'
#' @keywords internal
run_internal_caal_osa <- function(model, data, comp_source, bins, bin_label,
                                  osa_method = NULL, parallel = FALSE, seed = 123) {

  if(!comp_source %in% c("Fish_caal", "Srv_caal")) stop("`comp_source` for CAAL must be one of: Fish_caal, Srv_caal")

  obs_data_field <- paste0("Obs", comp_source)
  n_fleets_field <- if(comp_source == "Srv_caal") "n_srv_fleets" else "n_fish_fleets"

  packed <- pack_caal_osa(
    ObsArr = data[[obs_data_field]], ISSArr = data[[paste0("ISS_", comp_source)]],
    WtArr = data[[paste0("Wt_", comp_source)]], UseArr = data[[paste0("Use", comp_source)]],
    TypeMat = data[[paste0(comp_source, "_Type")]], LikeTypeVec = data[[paste0(comp_source, "_LikeType")]],
    n_yrs = length(data$years), n_seas = data$n_seas, n_lens = length(caal_row_lens(data)),
    n_fleets = data[[n_fleets_field]], n_sexes = data$n_sexes, addtocomp = data$addtocomp,
    return_labels = TRUE,
    # must match what the objective packed, or the tracked vector is a different length
    BinsArr = bins_or_null(data[[paste0(comp_source, "_bins")]])
  )

  if(is.null(packed)) {
    warning("No conditional age-at-length data found for comp_source '", comp_source, "'; returning NULL.")
    return(NULL)
  }

  tracked_name <- paste0(obs_data_field, "_osa")
  method <- if(!is.null(osa_method)) osa_method else "oneStepGeneric"
  validate_osa_method(method)
  subset_idx <- osa_keep_subset(packed$labels$last_in_group)

  osa <- osa_one_step_predict(
    model,
    observation.name = tracked_name,
    seed = seed,
    method = method,
    discrete = TRUE,
    parallel = parallel,
    subset = subset_idx,
    trace = FALSE,
    discreteSupport = 0:max(model$env$obs[[tracked_name]])
  )

  lab <- packed$labels[subset_idx, ]
  lab$resid <- osa$residual

  res <- lab %>%
    dplyr::transmute(
      fleet = as.character(fleet),
      index_label = bin_label,
      year = year,
      index = bins[bin],
      len = caal_row_lens(data)[len], # the row's first model length bin
      resid = resid,
      region = region,
      sex = sex,
      seas = season,
      pop = 1,
      comp_type = dplyr::case_when(
        comp_type == 0 ~ "Aggregated",
        comp_type == 1 ~ "SpltR_SpltS",
        TRUE           ~ "SpltR_JntS"
      )
    )

  osa_out <- list(res = res)
  class(osa_out) <- c("sporc_osa", class(osa_out)) # label for plot()
  osa_out
}

#' Run internal (model-based) OSA residuals for conventional tagging data
#'
#' Internal counterpart to \code{\link{run_internal_comp_osa}} for
#' conventional tag recapture data packed via \code{\link{pack_tag_osa}}
#' (requires \code{do_internal_conv_tag_osa = TRUE} in
#' \code{\link{Setup_Mod_Dim}}). Called by \code{\link{get_osa}} when
#' \code{tag = TRUE} and a fitted \code{model} is supplied.
#'
#' @param model A fitted RTMB model object from \code{\link{fit_model}}, built
#'   with \code{do_internal_conv_tag_osa = TRUE}.
#' @param data The model \code{data} list (e.g. \code{input_list$data}) used
#'   to build \code{model}.
#' @param osa_method Optional override for \code{RTMB::oneStepPredict}'s \code{method}.
#'   Must be one of \code{"oneStepGeneric"}, \code{"oneStepGaussianOffMode"}, or
#'   \code{"oneStepGaussian"} (the \code{"cdf"} method is not permitted). Defaults
#'   to \code{"oneStepGeneric"} (tag recapture data are always discrete/count-valued).
#' @param parallel Whether or not to parallelize OSA computation. Defaults to \code{FALSE}.
#' @param seed Seed for the discrete residuals' uniform draw, as \code{\link{get_osa}} takes it.
#'
#' @return A list with one element \code{res}: columns \code{fleet}, \code{region},
#'   \code{pop_pool}, \code{age_pool}, \code{sex_pool}, \code{cohort},
#'   \code{release_year}, \code{release_region}, \code{release_season},
#'   \code{recovery_year}, \code{recovery_season}, \code{years_at_liberty},
#'   \code{is_tail}, \code{resid}, \code{family}, \code{comp_type = "Tag"},
#'   or \code{NULL} if no tagging data is present.
#' @keywords internal
run_internal_tag_osa <- function(model, data, osa_method = NULL, parallel = FALSE, seed = 123) {

  family <- tag_fam_of(data$conv_fish_tag_like)

  packed <- pack_tag_osa(
    family = family,
    like_type = data$conv_fish_tag_like,
    obs_recap = data$obs_conv_tag_fish_recap,
    pred_recap = data$obs_conv_tag_fish_recap,
    tagged_fish = data$conv_tagged_fish,
    conv_tag_release_indicator = data$conv_tag_release_indicator,
    conv_tag_max_liberty = data$conv_tag_max_liberty,
    n_conv_tag_cohorts = data$n_conv_tag_cohorts,
    n_yrs = length(data$years),
    n_seas = data$n_seas,
    n_regions = data$n_regions,
    n_fish_fleets = data$n_fish_fleets,
    n_pop_pool = length(data$conv_tag_pop_pool),
    n_age_pool = length(data$conv_tag_age_pool),
    n_sex_pool = length(data$conv_tag_sex_pool),
    pop_pool = data$conv_tag_pop_pool,
    age_pool = data$conv_tag_age_pool,
    sex_pool = data$conv_tag_sex_pool,
    use_fish_tagging = data$use_conv_fish_tagging,
    conv_tag_mixing_period = data$conv_tag_mixing_period,
    addtotag = data$addtotag,
    return_labels = TRUE
  )

  if(is.null(packed$vec)) {
    warning("No conventional tagging data found; returning NULL.")
    return(NULL)
  }

  tracked_name <- paste0("ObsConvTag_osa_", family)
  method <- if(!is.null(osa_method)) osa_method else "oneStepGeneric"
  validate_osa_method(method)
  subset_idx <- osa_keep_subset(packed$labels$last_in_group)

  osa <- osa_one_step_predict(
    model,
    observation.name = tracked_name,
    seed = seed,
    method = method,
    discreteSupport = 0:max(model$env$obs[[tracked_name]]),
    discrete = TRUE,
    parallel = parallel,
    subset = subset_idx,
    trace = FALSE
  )

  lab <- packed$labels[subset_idx, ]
  lab$resid <- osa$residual

  res <- lab %>%
    dplyr::mutate(
      fleet = as.character(fleet),
      region = region,
      pop_pool = pop_pool,
      age_pool = age_pool,
      sex_pool = sex_pool,
      cohort = tc,
      release_year = data$years[ty],
      release_region = tr,
      release_season = tseas,
      recovery_year = data$years[ty + ry - 1],
      recovery_season = rseas,
      years_at_liberty = ry,
      is_tail = is_tail,
      resid = resid,
      family = family,
      comp_type = "Tag",
      .keep = 'none'
    )

  osa_out <- list(res = res)
  class(osa_out) <- c("sporc_osa", class(osa_out)) # label for plot()
  osa_out
}

#' Map an index-type data source to its internal-OSA field names
#'
#' Translates an index-type data source identifier into the exact field names
#' used in the model \code{data} list, following the naming convention used
#' throughout \code{SPoRC_rtmb.R} (e.g. \code{ObsFishIdx}, \code{UseFishIdx}).
#'
#' @param index_source One of \code{"Catch"}, \code{"Discard"}, \code{"FishIdx"},
#'   \code{"SrvIdx"}, or their at-age forms \code{"CatchAA"}, \code{"DiscardAA"},
#'   \code{"SrvIdxAA"}. At-age sources return extra
#'   \code{age} and \code{sex} columns.
#' @param pop Logical; population-specific index source.
#'
#' @return A named list of field names: \code{Obs}, \code{Use}.
#' @keywords internal
index_osa_field_map <- function(index_source, pop = FALSE) {
  valid_sources <- c("Catch", "Discard", "FishIdx", "SrvIdx",
                     "CatchAA", "DiscardAA", "SrvIdxAA")
  if(!index_source %in% valid_sources) {
    stop("`index_source` must be one of: ", paste(valid_sources, collapse = ", "))
  }
  suffix <- if(pop) "_pop" else ""
  list(
    Obs = paste0("Obs", index_source, suffix),
    Use = paste0("Use", index_source, suffix)
  )
}

#' Run internal (model-based) OSA residuals for an index-type data source
#'
#' Internal counterpart to \code{\link{run_internal_comp_osa}} for
#' catch/discard/index data (\code{ObsCatch}, \code{ObsDiscard},
#' \code{ObsFishIdx}, \code{ObsSrvIdx}, and their \code{_pop} variants). These
#' are always continuous observations.
#'
#' @param model A fitted RTMB model object from \code{\link{fit_model}}.
#' @param data The model \code{data} list (e.g. \code{input_list$data}) used
#'   to build \code{model}.
#' @param index_source One of \code{"Catch"}, \code{"Discard"}, \code{"FishIdx"},
#'   \code{"SrvIdx"}, or their at-age forms \code{"CatchAA"}, \code{"DiscardAA"},
#'   \code{"SrvIdxAA"}. At-age sources return extra
#'   \code{age} and \code{sex} columns.
#' @param pop Logical; population-specific index source. Default \code{FALSE}.
#' @param osa_method Optional override for \code{RTMB::oneStepPredict}'s
#'   \code{method}. Must be one of \code{"oneStepGeneric"},
#'   \code{"oneStepGaussianOffMode"}, or \code{"oneStepGaussian"} (the
#'   \code{"cdf"} method is not permitted). Defaults to \code{"oneStepGeneric"}.
#' @param parallel Whether or not to parallelize OSA computation. Defaults to \code{FALSE}.
#' @param seed Seed for the discrete residuals' uniform draw, as \code{\link{get_osa}} takes it.
#'
#' @return A list with one element \code{res}: columns \code{fleet},
#'   \code{region}, \code{year}, \code{season}, \code{pop}, \code{age},
#'   \code{sex}, \code{resid}, and \code{idx_type} (set to
#'   \code{index_source}; named \code{idx_type} rather than \code{comp_type}
#'   because index-type sources are not compositions), or \code{NULL} if no data
#'   of the requested source is present. \code{age} and \code{sex} are
#'   \code{NA} for the aggregated sources.
#' @keywords internal
run_internal_index_osa <- function(
  model,
  data,
  index_source,
  pop = FALSE,
  osa_method = NULL,
  parallel = FALSE, seed = 123
) {

  field_map <- index_osa_field_map(index_source, pop = pop)
  use_arr <- data[[field_map$Use]]

  if(is.null(use_arr) || !any(use_arr == 1, na.rm = TRUE)) {
    warning("No data found for index_source '", index_source, "'", if(pop) " (pop)" else "", "; returning NULL.")
    return(NULL)
  }

  valid_idx <- which(use_arr == 1)
  # at-age sources have an age and a sex dimension before the fleet
  at_age <- grepl("AA$", index_source)
  dim_names <- c(if(pop) "pop", "region", "year", "season", if(at_age) c("age", "sex"), "fleet")
  map <- as.data.frame(arrayInd(valid_idx, dim(use_arr)))
  colnames(map) <- dim_names

  # a data source summed over regions or sexes is stored in the first slot, which is not region one
  # or sex one, so labeling it that way would mix aggregated residuals with split ones
  aa_split <- list(region = TRUE, sex = TRUE)
  if(at_age) {
    aa_type <- data[[paste0(index_source, if(pop) "_pop", "_Type")]]
    code <- if(is.null(aa_type)) rep(3, nrow(map)) else
            if(is.null(dim(aa_type))) aa_type[map$fleet] else
            aa_type[cbind(map$year, map$fleet)]
    aa_split <- at_age_split(code)
  }

  tracked_name <- field_map$Obs
  method <- if(!is.null(osa_method)) osa_method else "oneStepGeneric"
  validate_osa_method(method)

  osa <- osa_one_step_predict(
    model,
    observation.name = tracked_name,
    seed = seed,
    method = method,
    discrete = FALSE,
    parallel = parallel,
    trace = FALSE
  )

  # observed ages take the model's age labels when the two sets coincide, else their observed bin number
  age_labels <- data$ages
  if(at_age) {
    n_obs_ages <- dim(use_arr)[if(pop) 5 else 4]
    if(n_obs_ages != length(data$ages)) age_labels <- seq_len(n_obs_ages)
  }

  res <- data.frame(
    fleet = as.character(map$fleet),
    region = if(at_age) ifelse(aa_split$region, as.character(map$region), "summed") else map$region,
    year = data$years[map$year],
    season = map$season,
    pop = if(pop) map$pop else 1,
    age = if(at_age) age_labels[map$age] else NA,
    sex = if(at_age) ifelse(aa_split$sex, as.character(map$sex), "summed") else NA,
    resid = osa$residual,
    idx_type = index_source
  )

  osa_out <- list(res = res)
  class(osa_out) <- c("sporc_osa", class(osa_out)) # label for plot()
  osa_out
}

#' Run internal (model-based) OSA residuals for a dsem's covariate observations
#'
#' Internal counterpart to \code{\link{run_internal_index_osa}} for the
#' covariates a dsem observes with error, packed into a tracked vector by
#' \code{\link{pack_dsem_cov_osa}}. Every family has residuals but
#' \code{"fixed"}, where the covariate is the grid cell itself and there is no
#' observation to peel.
#'
#' @param model A fitted RTMB model object from \code{\link{fit_model}}.
#' @param data The model \code{data} list (e.g. \code{input_list$data}) used to
#'   build \code{model}.
#' @param family \code{"continuous"} for the normal, gamma, fixed sd normal and
#'   lognormal covariates, or \code{"bernoulli"}, \code{"poisson"} or
#'   \code{"tweedie"}.
#' @param parallel Whether or not to parallelize OSA computation. Defaults to \code{FALSE}.
#' @param seed Seed for the discrete residuals' uniform draw, as \code{\link{get_osa}} takes it.
#'
#' @return A list with one element \code{res}: columns \code{covariate},
#'   \code{year}, \code{family}, \code{resid} and \code{idx_type} (set to
#'   \code{"DsemCov"}), or \code{NULL} when the model has no dsem or no covariate
#'   on the requested family.
#' @keywords internal
run_internal_dsem_osa <- function(model,
                                  data,
                                  family = "continuous",
                                  parallel = FALSE,
                                  seed = 123) {

  if(is.null(data$dsem_model)) {
    warning("No dsem in this model; returning NULL.")
    return(NULL)
  }

  packed <- pack_dsem_cov_osa(data$dsem_cov_obs, data$dsem_cov_family, family = family)

  if(is.null(packed)) {
    warning("No covariate on the '", family, "' family; returning NULL.")
    return(NULL)
  }

  tracked_name <- paste0("ObsDsemCov_osa_", family)

  # define support for distributions
  support <- NULL
  if(family == "bernoulli") support <- 0:1
  if(family == "poisson") {
    max_obs <- max(model$env$obs[[tracked_name]])
    support <- 0:ceiling(max_obs + 10 * sqrt(max_obs + 1))
  }

  osa <- osa_one_step_predict(
    model,
    observation.name = tracked_name,
    seed = seed,
    method = "oneStepGeneric", # default to one step generic to be safe ...
    discrete = family %in% c("bernoulli", "poisson"),
    parallel = parallel,
    trace = FALSE,
    discreteSupport = if(family == "tweedie") 0 else support, # the tweedie's point mass / the counts' outcomes
    range = if(family == "tweedie") c(0, Inf) else NULL, # the tweedie's positive part; the rest take oneStepPredict's own
    splineApprox = family != "tweedie" # tweedie doesn't use spline approx b/c of mixed obs support (everything else does)
  )

  # more warnings
  warning("Every '", family, "' residual is non-finite: the state fits its observations exactly. Hold the series' own sd.")

  # the grid starts at the first model year and runs a row per year, the way Setup_Mod_DSEM builds it
  grid_years <- data$years[1] + seq_len(nrow(data$dsem_cov_obs)) - 1
  cov_names <- data$dsem_var_names[data$dsem_cov_var_idx]
  family_names <- names(dsem_family_codes())[match(data$dsem_cov_family, dsem_family_codes())]

  res <- data.frame(
    covariate = cov_names[packed$map[,"cov"]],
    year = grid_years[packed$map[,"grid_yr"]],
    family = family_names[packed$map[,"cov"]],
    resid = osa$residual,
    idx_type = "DsemCov"
  )

  osa_out <- list(res = res)
  class(osa_out) <- c("sporc_osa", class(osa_out)) # label for plot()
  osa_out
}

#' Compute OSA residuals for composition data
#'
#' One-step-ahead residuals under the multinomial, Dirichlet-multinomial or
#' logistic-normal likelihoods. The external path formats the observed and
#' expected compositions and calls [run_external_comp_osa()]; supplying
#' \code{model} switches to the internal path, which calls
#' \code{RTMB::oneStepPredict()} on the model's own tracked OSA vector.
#'
#' @param obs_mat,exp_mat Observed and expected composition arrays \code{[region,
#'   year, bin, sex, fleet]}. \code{NA}s are removed when filtering by
#'   \code{years}.
#' @param N Input sample size, or the effective one under the multinomial, always
#'   at the model's full year dim: \code{years} selects the years used, the same
#'   way it selects them from \code{obs_mat}, so \code{N} is never pre-filtered.
#'   It is a vector of length \code{n_years} under \code{comp_type = 0}, an array
#'   \code{[n_regions, n_years, n_sexes]} under \code{1}, and a matrix
#'   \code{[n_regions, n_years]} under \code{2}. Years without data may hold
#'   \code{NA} or anything else, since they are filtered out. This is the
#'   \code{ISS_*Comps} array from the model's data list, so it usually passes
#'   straight through.
#' @param years Years with composition data, either a plain vector used for every
#'   region or a list with one vector per region. Both forms work for every
#'   composition type, and a region with no years is skipped.
#' @param fleet Fleet identifier, character or numeric, to filter to.
#' @param bins Age or length bin labels for the composition categories.
#' @param comp_type Integer: 0 aggregated across regions and sexes, 1 split by
#'   region and sex, 2 split by region and joint by sex.
#' @param bin_label Character label saying whether the bins are ages or lengths.
#' @param comp_like Integer likelihood: 0 multinomial (default), 1
#'   Dirichlet-multinomial, 2-4 the logistic-normal forms.
#' @param DM_theta Dirichlet-multinomial overdispersion, dimensioned to match
#'   \code{N}: a scalar when aggregated, a matrix \code{[n_regions, n_sexes]} when
#'   split by sex, and a vector of length \code{n_regions} when joint by sex.
#' @param LN_Sigma Logistic-normal covariance: a matrix \code{[n_bins, n_bins]}
#'   when aggregated, an array \code{[n_regions, n_bins, n_bins, n_sexes]} when
#'   split by region and sex, and \code{[n_regions, n_bins, n_bins]} when joint by
#'   sex. Use [get_logistN_Sigma()] to build it.
#' @param addtocomp Constant added to the compositions.
#' @param seas Season index.
#' @param model A fitted RTMB model from \code{\link{fit_model}}, built with
#'   \code{do_internal_comp_osa = TRUE} or \code{do_internal_conv_tag_osa = TRUE}.
#'   Supplying it switches to the internal path and every argument above is
#'   ignored.
#' @param data The model \code{data} list used to build \code{model}. Required when
#'   \code{model} is supplied.
#' @param comp_source Which composition data source to pull internal residuals for:
#'   \code{"FishAge"}, \code{"FishLen"}, \code{"SrvAge"} or \code{"SrvLen"}.
#'   Conditional age-at-length takes \code{"Fish_caal"} or \code{"Srv_caal"}, which
#'   return an extra \code{len} column giving the length bin each age composition
#'   was conditioned on and ignore \code{family}, CAAL having only the discrete
#'   likelihoods. Required when \code{model} is supplied, \code{index_source} is
#'   \code{NULL} and \code{tag = FALSE}.
#' @param index_source Which continuous index-type data source to pull internal
#'   residuals for: \code{"Catch"}, \code{"Discard"}, \code{"FishIdx"} or
#'   \code{"SrvIdx"}. A call returns one data source, and this one is read ahead of
#'   \code{dsem}, \code{tag} and \code{comp_source}.
#' @param family \code{"discrete"} or \code{"continuous"}, which of the two tracked
#'   OSA vectors to read for \code{comp_source}, since a source can have both. Under
#'   \code{dsem = TRUE} it says which covariates to read and takes \code{"continuous"},
#'   \code{"bernoulli"}, \code{"poisson"} or \code{"tweedie"}. Read when \code{model} is
#'   supplied, \code{tag = FALSE} and \code{index_source} is \code{NULL}.
#' @param pop Logical, whether the source is population-specific. Read when
#'   \code{model} is supplied and \code{tag = FALSE}. Default \code{FALSE}.
#' @param discard Logical, whether the source is the discard compositions, valid
#'   for \code{comp_source \%in\% c("FishAge","FishLen")} only. Default
#'   \code{FALSE}.
#' @param tag Logical, \code{TRUE} to compute internal residuals for conventional
#'   tag recaptures instead of compositions. Default \code{FALSE}.
#' @param dsem Logical, \code{TRUE} for the covariates a dsem observes with error,
#'   \code{family} picking \code{"continuous"}, \code{"bernoulli"}, \code{"poisson"} or
#'   \code{"tweedie"}. A \code{"fixed"} covariate has no observation. Default \code{FALSE}.
#' @param osa_method Optional override for \code{RTMB::oneStepPredict}'s
#'   \code{method} in internal mode: \code{"oneStepGeneric"},
#'   \code{"oneStepGaussianOffMode"} or \code{"oneStepGaussian"}. The \code{"cdf"}
#'   method is not permitted, being numerically fragile for the discrete
#'   likelihoods. Defaults to \code{"oneStepGeneric"} for the discrete families
#'   and tags, and \code{"oneStepGaussianOffMode"} for the continuous ones.
#' @param parallel Whether to parallelize the internal computation. Default
#'   \code{FALSE}.
#' @param seed Seed for the uniform draw that places a discrete residual inside its
#'   step of the CDF, passed to \code{RTMB::oneStepPredict}. Its default is that
#'   function's own, so one call on one data set is reproducible. A simulation
#'   study must vary it: left at one value, every replicate takes the same draws,
#'   and whatever they average shows up as a bias that is not there.
#'
#' @details
#' For population-specific compositions, slice the leading population dim off
#' \code{obs_mat} and \code{exp_mat} first. The arrays
#' \code{\link{get_comp_prop}} returns are \code{[n_pop × n_regions × n_years ×
#' n_seas × n_bins × n_sexes × n_fleets]}, so slicing on \code{p} gives the 6D
#' array this function expects:
#'
#' \preformatted{
#' get_osa(obs_mat = Obs_FishAge_pop_mat[p,,,,,,],
#'         exp_mat = Pred_FishAge_pop_mat[p,,,,,,],
#'         ...)
#' }
#'
#' For internal residuals, fit with \code{do_internal_comp_osa = TRUE} or
#' \code{do_internal_conv_tag_osa = TRUE}, set in \code{\link{Setup_Mod_Dim}}:
#'
#' \preformatted{
#' get_osa(model = fitted_obj, data = input_list$data, comp_source = "FishAge",
#'         family = "discrete", bins = input_list$data$ages, bin_label = "Age")
#' get_osa(model = fitted_obj, data = input_list$data, tag = TRUE)
#' get_osa(model = fitted_obj, data = input_list$data, index_source = "SrvIdx")
#' get_osa(model = fitted_obj, data = input_list$data, dsem = TRUE)
#' }
#'
#' @return A list with one element, \code{res}, a data frame of residuals. A
#'   composition source gives \code{fleet}, \code{index_label}, \code{year},
#'   \code{index}, \code{resid}, \code{region}, \code{seas}, \code{sex} and
#'   \code{comp_type}. \code{tag = TRUE} gives \code{fleet}, \code{region},
#'   \code{cohort}, the release and recovery year, region and season,
#'   \code{years_at_liberty}, \code{resid} and \code{comp_type = "Tag"}. An
#'   \code{index_source} gives \code{fleet}, \code{region}, \code{year},
#'   \code{season}, \code{pop}, \code{resid} and \code{idx_type}.
#'   \code{dsem = TRUE} gives \code{covariate}, \code{year}, \code{family},
#'   \code{resid} and \code{idx_type = "DsemCov"}.
#'
#' @family Model Diagnostics
#' @import dplyr
#' @export get_osa
get_osa <- function(obs_mat = NULL,
                    exp_mat = NULL,
                    N = NULL,
                    DM_theta = NULL,
                    LN_Sigma = NULL,
                    years = NULL,
                    seas = NULL,
                    fleet = NULL,
                    bins = NULL,
                    comp_type = NULL,
                    bin_label = NULL,
                    comp_like = 0,
                    addtocomp = 0,
                    model = NULL,
                    data = NULL,
                    comp_source = NULL,
                    index_source = NULL,
                    family = "discrete",
                    pop = FALSE,
                    discard = FALSE,
                    tag = FALSE,
                    dsem = FALSE,
                    osa_method = NULL,
                    parallel = FALSE,
                    seed = 123
                    ) {

  # Internal (model-based) OSA path, via RTMB::oneStepPredict
  if(!is.null(model)) {

    # plot_resids draws its second panel against the bin labels, so fill them
    # from the data when the caller leaves them out
    if(!is.null(comp_source) && (is.null(bins) || is.null(bin_label))) {
      defaults <- osa_default_bins(data, comp_source, pop = pop, discard = discard)
      if(is.null(bins)) bins <- defaults$bins
      if(is.null(bin_label)) bin_label <- defaults$bin_label
    }

    if(!is.null(index_source)) {
      return(run_internal_index_osa(
        model = model,
        data = data,
        index_source = index_source,
        pop = pop,
        osa_method = osa_method,
        parallel = parallel,
        seed = seed
      ))
    } else if(dsem) {
      # a covariate residual takes one method, and an override passed here would otherwise go unread
      if(!is.null(osa_method)) {
        stop("osa_method is not read for a dsem covariate, which takes oneStepGeneric.")
      }
      # the comp sources take the discrete family by default, where a dsem covariate is usually continuous
      return(run_internal_dsem_osa(model = model, data = data,
                                   family = if(missing(family)) "continuous" else family,
                                   parallel = parallel, seed = seed))
    } else if(tag) {
      return(run_internal_tag_osa(model = model, data = data, osa_method = osa_method, parallel = parallel, seed = seed))
    } else if(!is.null(comp_source) && comp_source %in% c("Fish_caal", "Srv_caal")) {
      return(run_internal_caal_osa(
        model = model,
        data = data,
        comp_source = comp_source,
        bins = bins,
        bin_label = bin_label,
        osa_method = osa_method,
        parallel = parallel,
        seed = seed
      ))
    } else {
      return(run_internal_comp_osa(
        model = model,
        data = data,
        comp_source = comp_source,
        family = family,
        pop = pop,
        discard = discard,
        bins = bins,
        bin_label = bin_label,
        osa_method = osa_method,
        parallel = parallel,
        seed = seed
      ))
    }
  }

  if(!requireNamespace("compResidual", quietly = TRUE)) {
    stop("Package 'compResidual' is required for get_osa(). Please follow installation instructions from https://github.com/fishfollower/compResidual/compResidual")
  } else{

    # get dimensions
    n_regions <- dim(obs_mat)[1]
    n_sexes <- dim(obs_mat)[5]

    # split composition types read one year vector per region, the aggregated type a single
    # vector. accept either form for any type so a caller need not know which branch it hits
    years_by_region <- if(is.list(years)) years else replicate(n_regions, years, simplify = FALSE)

    # if comps are aggregated
    if(comp_type == 0) {

      obs <- obs_mat[,years,seas,,,fleet, drop = FALSE] # get filtered observed matrix
      exp <- exp_mat[,years,seas,,,fleet, drop = FALSE] # get filtered expected matrix
      tmp_obs <- obs[1,,1,,1,1] # only get a single sex and single region out since aggregated
      tmp_exp <- exp[1,,1,,1,1] # only get a single sex and single region out since aggregated

      # normalize
      tmp_obs <- (tmp_obs + addtocomp) / rowSums(tmp_obs + addtocomp)
      tmp_exp <- (tmp_exp + addtocomp) / rowSums(tmp_exp + addtocomp)

      # compute OSA
      tmp_osa <- run_external_comp_osa(
        obs = tmp_obs,
        exp = tmp_exp,
        N = N[years],
        DM_theta = DM_theta,
        years = years,
        comp_like = comp_like,
        LN_Sigma = LN_Sigma,
        index = bins,
        fleet = as.character(fleet),
        index_label = bin_label
      )

      # Doing some naming stuff
      tmp_osa$res$region <- 1 # 1s below b/c aggregated across all dimensions
      tmp_osa$res$sex <- 1
      tmp_osa$res$seas <- seas
      tmp_osa$res$comp_type <- "Aggregated"
      osa_all <- tmp_osa
    }

    # if comps are split by region and sex
    if(comp_type == 1) {

      # empty dataframes to bind to
      res_all <- data.frame()

      for(r in 1:n_regions) {

        # a region a fleet never sampled has nothing to compute a residual from
        if(length(years_by_region[[r]]) == 0) next

        for(s in 1:n_sexes) {

          obs <- obs_mat[,years_by_region[[r]],seas,,,fleet, drop = FALSE] # get filtered observed matrix
          exp <- exp_mat[,years_by_region[[r]],seas,,,fleet, drop = FALSE] # get filtered expected matrix

          tmp_obs <- obs[r,,1,,s,1] # get observations
          tmp_exp <- exp[r,,1,,s,1] # get expected

          # a plain year vector says which years, not which regions sampled them, so an empty
          # cell is skipped rather than normalized into a residual with no data behind it
          if(!any(is.finite(tmp_obs)) || sum(tmp_obs, na.rm = TRUE) == 0) next

          # normalize
          tmp_obs <- (tmp_obs + addtocomp) / rowSums(tmp_obs + addtocomp)
          tmp_exp <- (tmp_exp + addtocomp) / rowSums(tmp_exp + addtocomp)

          # compute OSA
          tmp_osa <- run_external_comp_osa(
            obs = tmp_obs,
            exp = tmp_exp,
            N = N[r,years_by_region[[r]],s],
            DM_theta = DM_theta[r,s],
            years = years_by_region[[r]],
            comp_like = comp_like,
            LN_Sigma = LN_Sigma[r,,,s],
            index = bins,
            fleet = as.character(fleet),
            index_label = bin_label
          )

          # Doing some naming stuff
          tmp_osa$res$region <- r
          tmp_osa$res$sex <- s
          tmp_osa$res$seas <- seas
          tmp_osa$res$comp_type <- "SpltR_SpltS"

          res_all <- rbind(res_all, tmp_osa$res)

        } # end s loop
      } # end r loop

      osa_all <- list(res = res_all)

    } # end split region and sex

    # if comp types are join by sex, split by region
    if(comp_type == 2) {

      # empty dataframes to bind to
      res_all <- data.frame()

      for(r in 1:n_regions) {

        # a region a fleet never sampled has nothing to compute a residual from
        if(length(years_by_region[[r]]) == 0) next

        obs <- obs_mat[,years_by_region[[r]],seas,,,fleet, drop = FALSE] # get filtered observed matrix
        exp <- exp_mat[,years_by_region[[r]],seas,,,fleet, drop = FALSE] # get filtered expected matrix

        # initialize to cbind
        tmp_obs <- NULL
        tmp_exp <- NULL

        for(s in 1:n_sexes) {
          tmp_obs <- cbind(tmp_obs, obs[r,,1,,s,1]) # get observations
          tmp_exp <- cbind(tmp_exp, exp[r,,1,,s,1]) # get expected
        } # end s loop

        # a plain year vector says which years, not which regions sampled them, so an empty
        # region is skipped rather than normalized into a residual with no data behind it
        if(!any(is.finite(tmp_obs)) || sum(tmp_obs, na.rm = TRUE) == 0) next

        # normalize
        tmp_obs <- (tmp_obs + addtocomp) / rowSums(tmp_obs + addtocomp)
        tmp_exp <- (tmp_exp + addtocomp) / rowSums(tmp_exp + addtocomp)

        # compute OSA
        tmp_osa <- run_external_comp_osa(
          obs = tmp_obs,
          exp = tmp_exp,
          N = N[r,years_by_region[[r]]],
          DM_theta = DM_theta[r],
          years = years_by_region[[r]],
          comp_like = comp_like,
          LN_Sigma = LN_Sigma[r,,],
          index = paste(rep(1:n_sexes, each = length(bins)), "_", rep(bins, times = n_sexes), sep = ""),
          fleet = as.character(fleet),
          index_label = bin_label
        )

        # Doing some naming stuff
        tmp_osa$res$region <- r
        tmp_osa$res$seas <- seas
        tmp_osa$res <- tmp_osa$res %>% dplyr::mutate(split_index = stringr::str_split(index, "_"),  # Split once and store as list
                                                     sex = sapply(split_index, `[`, 1),
                                                     index = sapply(split_index, `[`, 2)) %>%
          dplyr::select(-split_index)
        tmp_osa$res$comp_type <- "SpltR_JntS"

        res_all <- rbind(res_all, tmp_osa$res)
      } # end r loop

      osa_all <- list(res = res_all)

    } # end split region, joint by sex

    class(osa_all) <- c("sporc_osa", class(osa_all)) # label for plot()
    return(osa_all)
  }


}

#' Plot OSA residuals from outputs of get_osa
#'
#' Generates diagnostic plots for one-step-ahead (OSA) residuals. Includes
#' QQ-plots with SDNR annotations and bubble plots showing residual magnitude
#' and sign. \code{plot(osa_results)} on the results of \code{\link{get_osa}}
#' draws the same plots.
#'
#' Panels are faceted by every structural dimension the residual data frame
#' actually spans. Composition plots always facet by \code{region}/\code{sex} and additionally facet by \code{fleet}, \code{pop}, and \code{seas}
#' whenever \code{osa_results$res} contains more than one of each (\code{seas} matters because
#' \code{year} + bin alone don't uniquely place a bubble-plot point when compositions are
#' collected in more than one season). Tagging plots only show QQ plots given the number of dimensions in tagging data.
#' Index-type residuals (from \code{get_osa(..., index_source = ...)} or
#' \code{get_osa(..., dsem = TRUE)}, with an \code{idx_type} column instead of
#' \code{comp_type}) facet by \code{region},
#' \code{season}, \code{fleet}, and \code{pop} whenever those span more than
#' one level, a dsem's covariate residuals by \code{covariate}, and pair the
#' QQ-plot with a residual-vs-year point plot instead
#' of a bubble plot (there is no bin/age/length dimension to plot against).
#' Note: these are one-step-ahead residuals; for the simpler raw log-scale
#' (Pearson-style) index residual and the observed-vs-predicted index fit, see
#' \code{\link{get_idx_fits}} / \code{\link{get_idx_fits_plot}} instead.
#'
#' @param osa_results List obtained from get_osa() containing residuals dataframe.
#'
#' @return List of two plots, named and also safe to index by position:
#'   \code{sdnr_plot} (QQ-plot) first, then \code{bubble_plot}
#'   (composition/tag residual magnitude and sign) or \code{resid_plot}
#'   (index-type residual vs. year).
#' @export plot_resids
#' @family Model Diagnostics
#' @import dplyr
#' @import ggplot2
plot_resids <- function(osa_results) {

  # extract results
  res <- osa_results$res %>% dplyr::mutate(sign = ifelse(resid < 0, "Neg", "Pos"))

  # comp_type = composition/tag residuals, idx_type = index-type residuals
  res_type <- if("idx_type" %in% names(res)) as.character(unique(res$idx_type)) else as.character(unique(res$comp_type))

  # Which optional structural dimensions does this result actually span?
  has_multi <- function(v) v %in% names(res) && dplyr::n_distinct(res[[v]], na.rm = TRUE) > 1
  multi_fleet <- has_multi("fleet")
  multi_pop   <- has_multi("pop")
  multi_comp_seas <- has_multi("seas")

  # Facet labels for every dimension we might facet on (only used when present).
  lab_fns <- list(
    region          = function(x) paste0("Region ", x),
    sex             = function(x) paste0("Sex ", x),
    fleet           = function(x) paste0("Fleet ", x),
    pop             = function(x) paste0("Pop ", x),
    recovery_season = function(x) paste0("Seas ", x),
    season          = function(x) paste0("Seas ", x),
    seas            = function(x) paste0("Seas ", x),
    age             = function(x) paste0("Age ", x),
    len             = function(x) paste0("Len ", x),
    covariate       = function(x) as.character(x),
    pop_pool        = function(x) ifelse(x == "tail", "Tail (non-recap)", paste0("Pool ", x))
  )

  # Build a facet_grid() from character vectors of row/column facet variables
  build_facet <- function(row_vars, col_vars) {
    used <- c(row_vars, col_vars)
    if(length(used) == 0) return(NULL)
    lhs <- if(length(row_vars)) paste(row_vars, collapse = " + ") else "."
    rhs <- if(length(col_vars)) paste(col_vars, collapse = " + ") else "."
    facet_grid(stats::as.formula(paste(lhs, "~", rhs)),
               labeller = do.call(labeller, lab_fns[used]))
  }

  # SDNR annotation table
  sdnr_table <- function(res, grp_vars) {
    grouped <- if(length(grp_vars)) dplyr::group_by(res, dplyr::across(dplyr::all_of(grp_vars))) else res
    grouped %>%
      dplyr::summarize(
        df  = n() - 1,
        HCI = sqrt(qchisq(0.975, df) / df),
        LCI = sqrt(qchisq(0.025, df) / df),
        est = sd(resid),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        sdnr = paste0('SDNR=', sprintf('%.2f', est)),
        sdnr = paste0(sdnr, '\n(', sprintf('%.2f', LCI), '-', sprintf('%.2f', HCI), ')')
      )
  }

  qq_base <- function(res, sdnr) {
    ggplot() +
      geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 1.3) +
      stat_qq(data = res, aes(sample = resid), color = "blue", size = 2, alpha = 0.5) +
      theme_bw(base_size = 20) +
      labs(x = "Theoretical quantiles", y = "Sample quantiles") +
      geom_text(data = sdnr, aes(x = -Inf, y = Inf, label = sdnr), hjust = -0.5, vjust = 2.5, size = 4)
  }

  # Extra (non-structural) composition facet columns
  comp_extra_cols <- c(if(multi_fleet) "fleet", if(multi_pop) "pop", if(multi_comp_seas) "seas")

  # Conventional Tagging OSA Residuals ----------------------------------------
  if(res_type == "Tag") {

    multi_region   <- has_multi("region")
    multi_seas     <- has_multi("recovery_season")
    multi_pop_pool <- has_multi("pop_pool")

    if(multi_pop_pool) {
      # the release-conditioned "tail" (non-recap) has no pop_pool of its own
      res <- res %>% dplyr::mutate(pop_pool = ifelse(is.na(pop_pool), "tail", as.character(pop_pool)))
    }
    tag_row_vars <- if(multi_region) "region"
    tag_col_vars <- c(if(multi_seas) "recovery_season", if(multi_fleet) "fleet", if(multi_pop_pool) "pop_pool")

    sdnr <- sdnr_table(res, c(tag_row_vars, tag_col_vars))
    sdnr_plot <- qq_base(res, sdnr) + build_facet(tag_row_vars, tag_col_vars)

    return(list(sdnr_plot))
  }

  # Index-type OSA Residuals (Catch/Discard/FishIdx/SrvIdx/DsemCov) -----------
  if(res_type %in% c("Catch", "Discard", "FishIdx", "SrvIdx",
                     "CatchAA", "DiscardAA", "SrvIdxAA", "DsemCov")) {

    multi_region <- has_multi("region")
    multi_seas   <- has_multi("season")
    multi_age    <- has_multi("age")   # at-age sources only
    multi_sex    <- has_multi("sex")   # and only when the data source splits sexes
    multi_cov    <- has_multi("covariate") # dsem covariates

    idx_row_vars <- c(if(multi_region) "region", if(multi_age) "age")
    idx_col_vars <- c(if(multi_seas) "season", if(multi_fleet) "fleet", if(multi_pop) "pop",
                      if(multi_sex) "sex", if(multi_cov) "covariate")

    sdnr <- sdnr_table(res, c(idx_row_vars, idx_col_vars))
    sdnr_plot <- qq_base(res, sdnr) + build_facet(idx_row_vars, idx_col_vars)

    resid_plot <- ggplot(data = res, aes(x = year, y = resid, color = sign)) +
      geom_point(size = 2.5) +
      geom_hline(yintercept = 0, linetype = 2) +
      scale_color_manual(values = c("blue", "red")) +
      labs(x = "Year", y = "OSA Residual", color = "Sign") +
      theme_bw(base_size = 20) +
      theme(legend.position = 'top') +
      build_facet(idx_row_vars, idx_col_vars)

    return(list(sdnr_plot = sdnr_plot, resid_plot = resid_plot))
  }

  # Aggregated Comps ----------------------------------------------------------
  if(res_type == "Aggregated") {
    sdnr <- sdnr_table(res, comp_extra_cols)
    sdnr_plot <- qq_base(res, sdnr) + build_facet(character(0), comp_extra_cols)
  }

  # Split Sex and Split Region ------------------------------------------------
  if(res_type == "SpltR_SpltS") {
    grp <- c("region", "sex", comp_extra_cols)
    sdnr <- sdnr_table(res, grp)
    sdnr_plot <- qq_base(res, sdnr) + build_facet("region", c("sex", comp_extra_cols))
  }

  # Joint Sex and Split Region ------------------------------------------------
  if(res_type == "SpltR_JntS") {
    grp <- c("region", comp_extra_cols)
    sdnr <- sdnr_table(res, grp)
    sdnr_plot <- qq_base(res, sdnr) + build_facet(character(0), c("region", comp_extra_cols))
  }

  # bubble plot (shared across composition comp types) ------------------------
  # conditional age-at-length residuals hold the length bin they were aged from, so it has to be
  # in the facets or every bin lands on the same year and age. subset on len when there are many
  has_len <- has_multi("len")

  bubble_plot <- ggplot(data = res, aes(x = year, y = as.numeric(index),
                                        color = sign, size = abs(resid), alpha = abs(resid))) +
    geom_point() +
    scale_color_manual(values = c("blue", "red")) +
    labs(
      x = "Year",
      y = unique(res$index_label),
      color = "Sign",
      size = "abs(Resid)",
      alpha = "abs(Resid)"
    ) +
    theme_bw(base_size = 20) +
    theme(legend.position = 'top') +
    build_facet(c("region", if(has_len) "len"), c("sex", comp_extra_cols))

  return(list(sdnr_plot = sdnr_plot, bubble_plot = bubble_plot))

}
