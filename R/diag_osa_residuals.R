# Stage 3 of 3: post fit
#
# One step ahead residuals for compositions, indices and tags. The internal routines read what the objective
# stored; run_external_comp_osa recomputes them for compositions the objective did not have.

#' Compute external OSA residuals for one set of compositions
#'
#' Helper function used within \code{\link{get_osa}} when observed and expected
#' compositions are supplied directly. Computes one-step-ahead residuals with the
#' \code{compResidual} package, which must be installed.
#'
#' @param obs Observed compositions \code{[n_years x n_bins]}.
#' @param exp Expected compositions, dimensioned the same as \code{obs}.
#' @param N Input sample sizes, required for the multinomial and Dirichlet-multinomial
#'   (default = \code{NULL}).
#' @param DM_theta Dirichlet-multinomial overdispersion parameter, required for the
#'   Dirichlet-multinomial (default = \code{NULL}).
#' @param LN_Sigma Logistic-normal covariance matrix \code{[n_bins x n_bins]}, required for
#'   the logistic-normal (default = \code{NULL}).
#' @param fleet Fleet label.
#' @param index Vector of age or length bins. The last bin is dropped from the residuals.
#' @param years Vector of years, one for each row of \code{obs}.
#' @param index_label Label for the bins, e.g., \code{"Age"} or \code{"Length"}.
#' @param comp_like Composition likelihood. Options:
#'   \itemize{
#'     \item \code{0}: Multinomial
#'     \item \code{1}: Dirichlet-multinomial
#'     \item \code{2}, \code{3}, \code{4}: Logistic-normal
#'   }
#'
#' @return A list with \code{res}, a data frame of residuals with columns \code{fleet},
#'   \code{index_label}, \code{year}, \code{index} and \code{resid}.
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
      obs_int <- round(N * obs / rowSums(obs), 0) # get observed (needs to be integers)
      p <- exp / rowSums(exp) # get expected
      res <- compResidual::resMulti(t(obs_int), t(p)) # get residuals
      # clean up residual dataframe
      mat <- t(matrix(res, nrow = nrow(res), ncol = ncol(res))) # coerce into matrix
      dimnames(mat) <- list(year = years, index = index[1:(length(index) - 1)]) # name matrix
    }

    # Dirichlet-Multinomial
    if(comp_like == 1) {
      if(is.null(N) || is.null(DM_theta)) stop("N or DM_theta is NULL. Please provide the appropriate values for the Dirichlet-multinomial!")
      obs_int <- round(N * obs / rowSums(obs), 0) # get observed (needs to be integers)
      p <- N * DM_theta * exp / rowSums(exp) # get expected
      res <- compResidual::resDirM(obs = t(obs_int), alpha = t(p)) # get residuals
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

} # end function

#' Get the data list names for a composition data source
#'
#' Helper function that returns the names of the \code{data} elements for a composition
#' data source (e.g., \code{ObsFishAgeComps}, \code{ISS_FishAgeComps},
#' \code{FishAgeComps_Type}).
#'
#' @param comp_source Composition data source, one of \code{"FishAge"}, \code{"FishLen"},
#'   \code{"SrvAge"} or \code{"SrvLen"}.
#' @param pop Whether the data source is population-specific (default = \code{FALSE}).
#' @param discard Whether the data source is discards (default = \code{FALSE}). Only valid
#'   for \code{"FishAge"} and \code{"FishLen"}.
#'
#' @return A named list of names: \code{Obs}, \code{ISS}, \code{Wt}, \code{Use},
#'   \code{Type}, \code{LikeType}, \code{Bins} and \code{n_fleets_field}.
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
  return(list(
    Obs      = paste0("Obs", comp_source, "Comps", suffix),
    ISS      = paste0("ISS_", comp_source, "Comps", suffix),
    Wt       = paste0("Wt_", comp_source, "Comps", suffix),
    Use      = paste0("Use", comp_source, "Comps", suffix),
    Type     = paste0(comp_source, "Comps", suffix, "_Type"),
    LikeType = paste0(comp_source, "Comps", suffix, "_LikeType"),
    Bins     = paste0(comp_source, "Comps", suffix, "_bins"),
    n_fleets_field = if(grepl("^Srv", comp_source)) "n_srv_fleets" else "n_fish_fleets"
  ))

} # end function

#' Get default bin labels for internal OSA residuals
#'
#' Helper function that fills in \code{bins} and \code{bin_label} from the data when they
#' are not supplied to \code{\link{get_osa}}. Uses the model ages (or length bins) when
#' the observations have all of them, and the observed bin index otherwise (e.g., when
#' ageing error gives fewer observed ages than model ages).
#'
#' @param data Data list from the fitted model.
#' @param comp_source Composition data source, as in \code{\link{get_osa}}.
#' @param pop Whether the data source is population-specific (default = \code{FALSE}).
#' @param discard Whether the data source is discards (default = \code{FALSE}).
#'
#' @returns List with \code{bins} and \code{bin_label} (\code{"Age"} or
#'   \code{"Length"}).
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
    recorded <- len_bin_labels(data, "LenBinMap") # the first model length in each recorded bin
    bins <- if(length(recorded) == n_bins) recorded else seq_len(n_bins)
    return(list(bins = bins, bin_label = "Length"))
  }

  # ages are the model's own when the observation has all of them, the bin index otherwise,
  # since which model ages an observed bin covers is the ageing error's business
  bins <- if(length(data$ages) == n_bins) data$ages else seq_len(n_bins)
  return(list(bins = bins, bin_label = "Age"))

} # end function

#' Get the observations kept for internal OSA residuals
#'
#' Helper function that drops the last bin of each composition, which is determined by
#' the others and so has no residual.
#'
#' @param last_in_group Logical vector (may contain \code{NA}) flagging the last bin of
#'   each composition, from \code{pack_comp_osa} or \code{pack_tag_osa} with
#'   \code{return_labels = TRUE}.
#' @return Integer vector of positions to keep.
#' @keywords internal
osa_keep_subset <- function(last_in_group) {
  return(which(is.na(last_in_group) | !last_in_group))
} # end function

#' Get the counts a discrete composition observation can take
#'
#' Helper function that gives the \code{discreteSupport} for internal OSA residuals of
#' multinomial and Dirichlet-multinomial data. The first bin of a composition can hold any
#' count up to the composition's total, so the range runs to the largest total rather than
#' the largest observed count. A shorter range drops the upper tail of the predicted
#' distribution, which shifts the residuals.
#'
#' @param obs Observation vector tracked for OSA residuals.
#' @param group Composition each element of \code{obs} belongs to, in the same order. The
#'   elements of one composition need not be next to each other.
#' @return Integer vector from 0 to the largest composition total.
#' @keywords internal
osa_count_support <- function(obs, group) {
  totals <- tapply(obs, group, sum)
  return(0:ceiling(max(totals)))
} # end function

#' Check the method for internal OSA residuals
#'
#' Helper function that stops with an error unless \code{method} is
#' \code{"oneStepGeneric"}, \code{"oneStepGaussian"} or \code{"oneStepGaussianOffMode"}.
#' The \code{"cdf"} method cannot be chosen. Discrete compositions use it by default when
#' the model has no random effects (see \code{\link{osa_discrete_method}}), and with
#' random effects it is an approximation.
#'
#' @param method Name of the \code{RTMB::oneStepPredict} method.
#' @return \code{method}, invisibly.
#' @keywords internal
validate_osa_method <- function(method) {
  allowed <- c("oneStepGeneric", "oneStepGaussianOffMode", "oneStepGaussian")
  if(!method %in% allowed) {
    stop("OSA method '", method, "' is invalid! Must be one of: ",
         paste(allowed, collapse = ", "),
         " (the 'cdf' method is not permitted as an option; discrete compositions use it by default when the model has no random effects).")
  }
  invisible(method)
} # end function

#' Choose the method for internal OSA residuals of discrete compositions
#'
#' Helper function that validates a method the user gave, or picks the default. Without
#' random effects the \code{"cdf"} method gives the same residuals as
#' \code{"oneStepGeneric"} over every count a bin can hold, from three model evaluations
#' per bin rather than one per count, so it is the default there. With random effects the
#' \code{"cdf"} method takes the CDF through the Laplace approximation, which is not
#' exact, so \code{"oneStepGeneric"} is the default.
#'
#' @param model Fitted model from \code{\link{fit_model}}.
#' @param osa_method Method the user gave, or \code{NULL} for the default.
#' @return Name of the \code{RTMB::oneStepPredict} method.
#' @keywords internal
osa_discrete_method <- function(model, osa_method) {
  if(!is.null(osa_method)) return(validate_osa_method(osa_method))
  if(length(model$env$random) == 0) "cdf" else "oneStepGeneric"
} # end function

#' Call RTMB::oneStepPredict for internal OSA residuals
#'
#' Helper function used by the internal OSA functions. Passes \code{discreteSupport} and
#' \code{range} to \code{\link[RTMB]{oneStepPredict}} only when they are not \code{NULL},
#' and when \code{parallel = TRUE} points \code{TMB::openmp} at the model's DLL, so that
#' parallel runs do not fail when more than one TMB model is loaded (e.g., with
#' \code{compResidual}).
#'
#' @param model Fitted model from \code{\link{fit_model}}.
#' @param ... Further arguments passed to \code{\link[RTMB]{oneStepPredict}}.
#' @param discreteSupport Values a discrete observation can take (default = \code{NULL},
#'   not passed).
#' @param range Interval the continuous part of a partly discrete observation is
#'   integrated over, e.g., \code{c(0, Inf)} for a Tweedie (default = \code{NULL}, not
#'   passed).
#' @param parallel Whether to compute OSA residuals in parallel (default = \code{FALSE}).
#'   Runs serially with a warning if the DLL cannot be set.
#'
#' @return The \code{\link[RTMB]{oneStepPredict}} output.
#' @keywords internal
osa_one_step_predict <- function(model, ..., discreteSupport = NULL, range = NULL, parallel = FALSE) {

  run_osa <- function(use_parallel) {
    extra <- list()
    if(!is.null(discreteSupport)) extra$discreteSupport <- discreteSupport
    if(!is.null(range)) extra$range <- range
    return(do.call(RTMB::oneStepPredict, c(list(model), list(...), extra, list(parallel = use_parallel))))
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
  return(run_osa(TRUE))

} # end function

#' Run internal OSA residuals for a composition data source
#'
#' Helper function used within \code{\link{get_osa}} when a fitted \code{model} is
#' supplied. Computes one-step-ahead residuals with \code{RTMB::oneStepPredict} on the
#' compositions tracked inside the model, which requires
#' \code{do_internal_comp_osa = TRUE} in \code{\link{Setup_Mod_Dim}}.
#'
#' @param model Fitted model from \code{\link{fit_model}}.
#' @param data Data list used to build \code{model}.
#' @param comp_source Composition data source, one of \code{"FishAge"}, \code{"FishLen"},
#'   \code{"SrvAge"} or \code{"SrvLen"}.
#' @param family Which compositions to compute residuals for. Options:
#'   \itemize{
#'     \item \code{"discrete"}: Multinomial and Dirichlet-multinomial
#'     \item \code{"continuous"}: Logistic-normal
#'   }
#' @param pop Whether the data source is population-specific (default = \code{FALSE}).
#' @param discard Whether the data source is discards (default = \code{FALSE}).
#' @param parallel Whether to compute OSA residuals in parallel (default = \code{FALSE}).
#' @param bins Vector of age or length bins used to label the residuals. Must cover every
#'   observed bin, not only those fit under a \code{*_bins} restriction.
#' @param bin_label Label for the bins, \code{"Age"} or \code{"Length"}.
#' @param osa_method \code{RTMB::oneStepPredict} method (default = \code{NULL}, which uses
#'   the method from \code{\link{osa_discrete_method}} for discrete and
#'   \code{"oneStepGaussianOffMode"} for continuous data). See
#'   \code{\link{validate_osa_method}} for the allowed values.
#' @param seed Seed for the uniform draws used for discrete residuals
#'   (default = \code{123}).
#'
#' @return A list (class \code{"sporc_osa"}) with \code{res}, a data frame with columns
#'   \code{fleet}, \code{index_label}, \code{year}, \code{index}, \code{resid},
#'   \code{region}, \code{sex}, \code{seas}, \code{pop} and \code{comp_type}, or
#'   \code{NULL} (with a warning) if there are no data of that family.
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

  # names of the data fields for this composition
  field_map <- comp_osa_field_map(comp_source, pop = pop, discard = discard)
  n_pop <- if(pop) data$n_pop else 1

  # pack the observations as the objective does, for the labels of each one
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

  # residual method for this likelihood family
  tracked_name <- paste0(field_map$Obs, "_osa_", family)
  discrete <- (family == "discrete")
  if(discrete) {
    method <- osa_discrete_method(model, osa_method)
  } else {
    method <- validate_osa_method(if(!is.null(osa_method)) osa_method else "oneStepGaussianOffMode")
  }
  subset_idx <- osa_keep_subset(packed$labels$last_in_group)

  # one composition per pop, year, season, fleet and region, and per sex when split by sex
  lab_all <- packed$labels
  comp_group <- paste(lab_all$pop, lab_all$year, lab_all$season, lab_all$fleet, lab_all$region,
                      ifelse(lab_all$comp_type == 1, lab_all$sex, 0))

  # one step ahead residuals
  osa <- osa_one_step_predict(
    model,
    observation.name = tracked_name,
    seed = seed,
    method = method,
    discrete = discrete,
    parallel = parallel,
    subset = subset_idx,
    trace = FALSE,
    discreteSupport = if(discrete && method != "cdf") osa_count_support(model$env$obs[[tracked_name]], comp_group) else NULL
  )

  # residuals with their labels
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
  return(osa_out)

} # end function

#' Run internal OSA residuals for conditional age-at-length data
#'
#' Helper function used within \code{\link{get_osa}} when \code{comp_source} is
#' \code{"Fish_caal"} or \code{"Srv_caal"}. Conditional age-at-length data only use
#' discrete likelihoods, and require \code{do_internal_comp_osa = TRUE} in
#' \code{\link{Setup_Mod_Dim}}.
#'
#' @param model Fitted model from \code{\link{fit_model}}.
#' @param data Data list used to build \code{model}.
#' @param comp_source Conditional age-at-length data source, \code{"Fish_caal"} or
#'   \code{"Srv_caal"}.
#' @param bins Vector of age bins used to label the residuals. Must cover every observed
#'   bin, not only those fit under a \code{*_bins} restriction.
#' @param bin_label Label for the bins, usually \code{"Age"}.
#' @param osa_method \code{RTMB::oneStepPredict} method (default = \code{NULL}, which uses
#'   the method from \code{\link{osa_discrete_method}}).
#' @param parallel Whether to compute OSA residuals in parallel (default = \code{FALSE}).
#' @param seed Seed for the uniform draws used for discrete residuals
#'   (default = \code{123}).
#'
#' @return A list (class \code{"sporc_osa"}) with \code{res}, a data frame with the same
#'   columns as \code{\link{run_internal_comp_osa}} plus \code{len} (the first model length
#'   bin of each row), or \code{NULL} (with a warning) if there are no data.
#'
#' @keywords internal
run_internal_caal_osa <- function(model, data, comp_source, bins, bin_label,
                                  osa_method = NULL, parallel = FALSE, seed = 123) {

  if(!comp_source %in% c("Fish_caal", "Srv_caal")) stop("`comp_source` for CAAL must be one of: Fish_caal, Srv_caal")

  obs_data_field <- paste0("Obs", comp_source)
  n_fleets_field <- if(comp_source == "Srv_caal") "n_srv_fleets" else "n_fish_fleets"

  # pack the observations as the objective does, for the labels of each one
  packed <- pack_caal_osa(
    ObsArr = data[[obs_data_field]], ISSArr = data[[paste0("ISS_", comp_source)]],
    WtArr = data[[paste0("Wt_", comp_source)]], UseArr = data[[paste0("Use", comp_source)]],
    TypeMat = data[[paste0(comp_source, "_Type")]], LikeTypeVec = data[[paste0(comp_source, "_LikeType")]],
    n_yrs = length(data$years), n_seas = data$n_seas, n_lens = length(len_bin_labels(data, "CAAL_LenBinMap")),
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
  method <- osa_discrete_method(model, osa_method)
  subset_idx <- osa_keep_subset(packed$labels$last_in_group)

  # one composition per year, season, fleet, length row and region, and per sex when split by sex
  lab_all <- packed$labels
  caal_group <- paste(lab_all$year, lab_all$season, lab_all$fleet, lab_all$len, lab_all$region,
                      ifelse(lab_all$comp_type == 1, lab_all$sex, 0))

  # one step ahead residuals
  osa <- osa_one_step_predict(
    model,
    observation.name = tracked_name,
    seed = seed,
    method = method,
    discrete = TRUE,
    parallel = parallel,
    subset = subset_idx,
    trace = FALSE,
    discreteSupport = if(method != "cdf") osa_count_support(model$env$obs[[tracked_name]], caal_group) else NULL
  )

  # residuals with their labels
  lab <- packed$labels[subset_idx, ]
  lab$resid <- osa$residual

  res <- lab %>%
    dplyr::transmute(
      fleet = as.character(fleet),
      index_label = bin_label,
      year = year,
      index = bins[bin],
      len = len_bin_labels(data, "CAAL_LenBinMap")[len], # the row's first model length bin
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
  return(osa_out)

} # end function

#' Run internal OSA residuals for conventional tagging data
#'
#' Helper function used within \code{\link{get_osa}} when \code{tag = TRUE} and a fitted
#' \code{model} is supplied. Requires \code{do_internal_conv_tag_osa = TRUE} in
#' \code{\link{Setup_Mod_Dim}}. A cell with no recaptures where the predicted recaptures are
#' exactly zero has no residual (see \code{\link{pack_tag_osa}}).
#'
#' @param model Fitted model from \code{\link{fit_model}}.
#' @param data Data list used to build \code{model}.
#' @param osa_method \code{RTMB::oneStepPredict} method (default = \code{NULL}, which uses
#'   the method from \code{\link{osa_discrete_method}} for recovery compositions and
#'   \code{"oneStepGeneric"} for recovery counts). See \code{\link{validate_osa_method}}
#'   for the allowed values.
#' @param parallel Whether to compute OSA residuals in parallel (default = \code{FALSE}).
#' @param seed Seed for the uniform draws used for discrete residuals
#'   (default = \code{123}).
#'
#' @return A list (class \code{"sporc_osa"}) with \code{res}, a data frame with columns
#'   \code{fleet}, \code{region}, \code{pop_pool}, \code{age_pool}, \code{sex_pool},
#'   \code{cohort}, \code{release_year}, \code{release_region}, \code{release_season},
#'   \code{recovery_year}, \code{recovery_season}, \code{years_at_liberty},
#'   \code{is_tail}, \code{resid}, \code{family} and \code{comp_type} (\code{"Tag"}), or
#'   \code{NULL} (with a warning) if there are no tagging data.
#' @keywords internal
run_internal_tag_osa <- function(model, data, osa_method = NULL, parallel = FALSE, seed = 123) {

  family <- tag_fam_of(data$conv_fish_tag_like)

  # predicted recaptures at the estimates, which say which cells are packed
  pred_recap <- model$report(model$env$last.par.best)$pred_conv_tag_fish_recap

  # pack the recaptures as the objective does, for the labels of each one
  packed <- pack_tag_osa(
    family = family,
    like_type = data$conv_fish_tag_like,
    obs_recap = data$obs_conv_tag_fish_recap,
    pred_recap = pred_recap,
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

  # residual method for this likelihood family
  tracked_name <- paste0("ObsConvTag_osa_", family)
  if(family == "comp") {
    method <- osa_discrete_method(model, osa_method)
  } else {
    method <- validate_osa_method(if(!is.null(osa_method)) osa_method else "oneStepGeneric")
  }
  subset_idx <- osa_keep_subset(packed$labels$last_in_group)

  # a recovery composition per release cohort, recovery year and recovery season. counts have no total, so
  # their range stays at the largest count
  tracked_obs <- model$env$obs[[tracked_name]]
  if(length(tracked_obs) != length(packed$vec)) {
    stop("The model was built with ", length(tracked_obs), " tag recapture cells and ", length(packed$vec), " are packed from `data` at the ",
         "estimates. Either `data` is not the data the model was built with, or the cells predicted as zero differ from when the ",
         "model was built, in which case fit the model again starting from the estimates.")
  }
  tag_group <- paste(packed$labels$tc, packed$labels$ry, packed$labels$rseas)
  tag_support <- if(family == "comp") osa_count_support(tracked_obs, tag_group) else 0:max(tracked_obs)
  if(method == "cdf") tag_support <- NULL

  # one step ahead residuals
  osa <- osa_one_step_predict(
    model,
    observation.name = tracked_name,
    seed = seed,
    method = method,
    discreteSupport = tag_support,
    discrete = TRUE,
    parallel = parallel,
    subset = subset_idx,
    trace = FALSE
  )

  # residuals with their labels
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
  return(osa_out)

} # end function

#' Get the data list names for an index or catch data source
#'
#' Helper function that returns the names of the observed and \code{Use} elements of
#' \code{data} for an index or catch data source (e.g., \code{ObsFishIdx} and
#' \code{UseFishIdx}).
#'
#' @param index_source Index or catch data source, one of \code{"Catch"},
#'   \code{"Discard"}, \code{"FishIdx"}, \code{"SrvIdx"}, or the at-age forms
#'   \code{"CatchAA"}, \code{"DiscardAA"} and \code{"SrvIdxAA"}.
#' @param pop Whether the data source is population-specific (default = \code{FALSE}).
#'
#' @return A named list with \code{Obs} and \code{Use}.
#' @keywords internal
index_osa_field_map <- function(index_source, pop = FALSE) {

  valid_sources <- c("Catch", "Discard", "FishIdx", "SrvIdx",
                     "CatchAA", "DiscardAA", "SrvIdxAA")
  if(!index_source %in% valid_sources) {
    stop("`index_source` must be one of: ", paste(valid_sources, collapse = ", "))
  }
  suffix <- if(pop) "_pop" else ""
  return(list(
    Obs = paste0("Obs", index_source, suffix),
    Use = paste0("Use", index_source, suffix)
  ))

} # end function

#' Run internal OSA residuals for an index or catch data source
#'
#' Helper function used within \code{\link{get_osa}} for catch, discard, fishery index
#' and survey index data (and their at-age and population-specific forms), which are
#' always continuous observations.
#'
#' @param model Fitted model from \code{\link{fit_model}}.
#' @param data Data list used to build \code{model}.
#' @param index_source Index or catch data source, as in
#'   \code{\link{index_osa_field_map}}.
#' @param pop Whether the data source is population-specific (default = \code{FALSE}).
#' @param osa_method \code{RTMB::oneStepPredict} method (default = \code{NULL}, which uses
#'   \code{"oneStepGaussianOffMode"}). See \code{\link{validate_osa_method}} for the allowed
#'   values.
#' @param parallel Whether to compute OSA residuals in parallel (default = \code{FALSE}).
#' @param seed Seed passed to \code{RTMB::oneStepPredict} (default = \code{123}).
#'
#' @return A list (class \code{"sporc_osa"}) with \code{res}, a data frame with columns
#'   \code{fleet}, \code{region}, \code{year}, \code{season}, \code{pop}, \code{age},
#'   \code{sex}, \code{resid} and \code{idx_type} (the \code{index_source}), or
#'   \code{NULL} (with a warning) if there are no data. Regional index fleets fit with a
#'   multivariate normal have no residuals and are left out with a warning. \code{age} and \code{sex} are
#'   \code{NA} for sources that are not at age, and \code{region} or \code{sex} is
#'   \code{"summed"} for at-age data summed over regions or sexes.
#' @keywords internal
run_internal_index_osa <- function(
  model,
  data,
  index_source,
  pop = FALSE,
  osa_method = NULL,
  parallel = FALSE, seed = 123
) {

  # names of the data fields for this index
  field_map <- index_osa_field_map(index_source, pop = pop)
  use_arr <- data[[field_map$Use]]

  if(is.null(use_arr) || !any(use_arr == 1, na.rm = TRUE)) {
    warning("No data found for index_source '", index_source, "'", if(pop) " (pop)" else "", "; returning NULL.")
    return(NULL)
  }

  # regional index fleets fit with a multivariate normal have no OSA residuals, so take those fleets out
  if(index_source %in% c("FishIdx", "SrvIdx") && !pop) {
    like_type <- data[[paste0(index_source, "_LikeType")]]
    fleet_dim <- length(dim(use_arr))
    left_out <- which(like_type == 2 & apply(use_arr == 1, fleet_dim, any, na.rm = TRUE))
    if(length(left_out) > 0) {
      use_arr[slice.index(use_arr, fleet_dim) %in% left_out] <- 0
      none_left <- !any(use_arr == 1, na.rm = TRUE)
      warning("OSA residuals for index_source '", index_source, "' are not available for multivariate normal ",
              "fleets. Leaving out fleet(s) ", paste(left_out, collapse = ", "),
              if(none_left) "; returning NULL." else ".")
      if(none_left) return(NULL)
    }
  }

  # indices of every fitted observation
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
    if(is.null(aa_type)) {
      code <- rep(3, nrow(map))
    } else if(is.null(dim(aa_type))) {
      code <- aa_type[map$fleet]
    } else {
      code <- aa_type[cbind(map$year, map$fleet)]
    }
    aa_split <- at_age_split(code)
  }

  tracked_name <- field_map$Obs
  # all of these are fit with a normal, most on the log scale. oneStepGeneric cuts off residuals past about 3.5
  method <- if(!is.null(osa_method)) osa_method else "oneStepGaussianOffMode"
  validate_osa_method(method)

  # one step ahead residuals
  osa <- osa_one_step_predict(
    model,
    observation.name = tracked_name,
    seed = seed,
    method = method,
    discrete = FALSE,
    parallel = parallel,
    trace = FALSE
  )

  # stop rather than give a fleet another fleet's residuals
  if(length(osa$residual) != nrow(map)) {
    stop("The model has ", length(osa$residual), " OSA residuals for index_source '", index_source, "', but the data have ",
         nrow(map), " observations. Refit the model with this version of SPoRC and the same data.")
  }

  # observed ages take the model's age labels when the two sets coincide, else their observed bin number
  age_labels <- data$ages
  if(at_age) {
    n_obs_ages <- dim(use_arr)[if(pop) 5 else 4]
    if(n_obs_ages != length(data$ages)) age_labels <- seq_len(n_obs_ages)
  }

  # residuals with their labels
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
  return(osa_out)

} # end function

#' Run internal OSA residuals for dsem covariate observations
#'
#' Helper function used within \code{\link{get_osa}} when \code{dsem = TRUE}. Computes
#' one-step-ahead residuals for the covariates a dsem observes with error. Covariates with
#' the \code{"fixed"} family have no observation error, and so no residuals.
#'
#' @param model Fitted model from \code{\link{fit_model}}.
#' @param data Data list used to build \code{model}.
#' @param family Covariate family to compute residuals for (default =
#'   \code{"continuous"}). Options:
#'   \itemize{
#'     \item \code{"continuous"}: Normal, fixed sd normal, lognormal and gamma covariates
#'     \item \code{"bernoulli"}: Bernoulli covariates
#'     \item \code{"poisson"}: Poisson covariates
#'     \item \code{"tweedie"}: Tweedie covariates
#'   }
#' @param parallel Whether to compute OSA residuals in parallel (default = \code{FALSE}).
#' @param seed Seed for the uniform draws used for discrete residuals
#'   (default = \code{123}).
#'
#' @return A list (class \code{"sporc_osa"}) with \code{res}, a data frame with columns
#'   \code{covariate}, \code{year}, \code{family}, \code{resid} and \code{idx_type}
#'   (\code{"DsemCov"}), or \code{NULL} (with a warning) when the model has no dsem or no
#'   covariate of that family.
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
  family_names <- names(dsem_family_codes)[match(data$dsem_cov_family, dsem_family_codes)]

  res <- data.frame(
    covariate = cov_names[packed$map[,"cov"]],
    year = grid_years[packed$map[,"grid_yr"]],
    family = family_names[packed$map[,"cov"]],
    resid = osa$residual,
    idx_type = "DsemCov"
  )

  osa_out <- list(res = res)
  class(osa_out) <- c("sporc_osa", class(osa_out)) # label for plot()
  return(osa_out)

} # end function

#' Compute one-step-ahead residuals
#'
#' Computes one-step-ahead (OSA) residuals for composition, index, catch, tagging and
#' dsem covariate data. There are two ways to use this function:
#' \itemize{
#'   \item External: users supply observed and expected compositions (\code{obs_mat},
#'     \code{exp_mat} and the arguments up to \code{addtocomp}), and residuals are
#'     computed with the \code{compResidual} package, which must be installed.
#'   \item Internal: users supply a fitted \code{model} and its \code{data}, and residuals
#'     are computed with \code{RTMB::oneStepPredict} on the data tracked inside the model.
#'     This requires \code{do_internal_comp_osa = TRUE} or
#'     \code{do_internal_conv_tag_osa = TRUE} in \code{\link{Setup_Mod_Dim}}.
#' }
#'
#' @param obs_mat Observed compositions
#'   \code{[n_regions x n_years x n_seas x n_bins x n_sexes x n_fleets]} (default =
#'   \code{NULL}). External only.
#' @param exp_mat Expected compositions, dimensioned the same as \code{obs_mat} (default =
#'   \code{NULL}). External only.
#' @param N Input sample sizes, required for the multinomial and Dirichlet-multinomial
#'   (default = \code{NULL}). Dimensioned by all model years, since \code{years} selects
#'   from it. A vector of length \code{n_years} when \code{comp_type = 0},
#'   \code{[n_regions x n_years x n_sexes]} when \code{comp_type = 1}, and
#'   \code{[n_regions x n_years]} when \code{comp_type = 2}. Usually taken from the
#'   \code{ISS_*Comps} array in the data list.
#' @param DM_theta Dirichlet-multinomial overdispersion parameter, required when
#'   \code{comp_like = 1} (default = \code{NULL}). A scalar when \code{comp_type = 0},
#'   \code{[n_regions x n_sexes]} when \code{comp_type = 1}, and a vector of length
#'   \code{n_regions} when \code{comp_type = 2}.
#' @param LN_Sigma Logistic-normal covariance matrix, required when \code{comp_like} is
#'   \code{2}, \code{3} or \code{4} (default = \code{NULL}). \code{[n_bins x n_bins]}
#'   when \code{comp_type = 0}, \code{[n_regions x n_bins x n_bins x n_sexes]} when
#'   \code{comp_type = 1}, and
#'   \code{[n_regions x (n_bins * n_sexes) x (n_bins * n_sexes)]} when
#'   \code{comp_type = 2}. Can be built with \code{\link{get_logistN_Sigma}}.
#' @param years Year indices with composition data, also used to label the residuals
#'   (default = \code{NULL}). External only. Either a vector used for every region, or a
#'   list with one vector per region (a region with no years is skipped).
#' @param seas Season index (default = \code{NULL}). External only.
#' @param fleet Fleet index (default = \code{NULL}). External only.
#' @param bins Vector of age or length bins used to label the residuals (default =
#'   \code{NULL}). In internal mode, these are filled in from \code{data} when not
#'   supplied, and must cover every observed bin, not only those fit under a
#'   \code{*_bins} restriction.
#' @param comp_type Composition type (default = \code{NULL}, required in external mode).
#'   Options:
#'   \itemize{
#'     \item \code{0}: Aggregated across regions and sexes
#'     \item \code{1}: Split by region and sex
#'     \item \code{2}: Split by region, joint by sex
#'   }
#' @param bin_label Label for the bins, \code{"Age"} or \code{"Length"} (default =
#'   \code{NULL}). Filled in from \code{data} in internal mode when not supplied.
#' @param comp_like Composition likelihood (default = \code{0}). External only. Options:
#'   \itemize{
#'     \item \code{0}: Multinomial
#'     \item \code{1}: Dirichlet-multinomial
#'     \item \code{2}: iid logistic-normal
#'     \item \code{3}: 1d logistic-normal
#'     \item \code{4}: 2d logistic-normal
#'   }
#' @param addtocomp Constant added to the observed and expected compositions before they
#'   are normalized (default = \code{0}). External only.
#' @param model Fitted model from \code{\link{fit_model}} (default = \code{NULL}).
#'   Supplying it switches to internal mode, where \code{obs_mat} through
#'   \code{addtocomp} are not used.
#' @param data Data list used to build \code{model} (default = \code{NULL}, required in
#'   internal mode).
#' @param comp_source Composition data source for internal residuals (default =
#'   \code{NULL}). Options:
#'   \itemize{
#'     \item \code{"FishAge"}, \code{"FishLen"}: Fishery age or length compositions
#'     \item \code{"SrvAge"}, \code{"SrvLen"}: Survey age or length compositions
#'     \item \code{"Fish_caal"}, \code{"Srv_caal"}: Fishery or survey conditional
#'       age-at-length, which adds a \code{len} column and ignores \code{family}
#'   }
#' @param index_source Index or catch data source for internal residuals (default =
#'   \code{NULL}). One of \code{"Catch"}, \code{"Discard"}, \code{"FishIdx"},
#'   \code{"SrvIdx"}, or the at-age forms \code{"CatchAA"}, \code{"DiscardAA"} and
#'   \code{"SrvIdxAA"}. Only one data source is returned per call, and
#'   \code{index_source} is read first, then \code{dsem}, \code{tag} and
#'   \code{comp_source}. Regional index fleets fit with a multivariate normal have no
#'   residuals and are left out with a warning.
#' @param family Which observations to compute internal residuals for (default =
#'   \code{"discrete"}). For \code{comp_source}, \code{"discrete"} (multinomial and
#'   Dirichlet-multinomial) or \code{"continuous"} (logistic-normal). When
#'   \code{dsem = TRUE}, \code{"continuous"} (the default there), \code{"bernoulli"},
#'   \code{"poisson"} or \code{"tweedie"}.
#' @param pop Whether the data source is population-specific (default = \code{FALSE}).
#'   For external residuals on population-specific compositions, see Details.
#' @param discard Whether the data source is discard compositions (default =
#'   \code{FALSE}). Only valid for \code{"FishAge"} and \code{"FishLen"}.
#' @param tag Whether to compute internal residuals for conventional tag recoveries
#'   (default = \code{FALSE}).
#' @param dsem Whether to compute internal residuals for the covariates a dsem observes
#'   with error (default = \code{FALSE}). Covariates with the \code{"fixed"} family have no
#'   residuals.
#' @param osa_method \code{RTMB::oneStepPredict} method in internal mode (default =
#'   \code{NULL}). Options are \code{"oneStepGeneric"} (default for discrete data and
#'   tags in a model with random effects), \code{"oneStepGaussianOffMode"} (default for
#'   continuous data) and \code{"oneStepGaussian"}. Discrete compositions in a model
#'   without random effects use the \code{"cdf"} method by default, which cannot be
#'   chosen here. Discrete data should use \code{"oneStepGeneric"} when a method is given.
#'   Must be \code{NULL} when \code{dsem = TRUE}.
#' @param parallel Whether to compute internal residuals in parallel (default =
#'   \code{FALSE}).
#' @param seed Seed for the uniform draws used for discrete residuals (default =
#'   \code{123}). Should be varied across simulation replicates, otherwise every
#'   replicate uses the same draws.
#'
#' @details
#' For external residuals on population-specific compositions, users should first take
#' one population from the arrays returned by \code{\link{get_comp_prop}}:
#'
#' \preformatted{
#' get_osa(obs_mat = Obs_FishAge_pop_mat[p,,,,,,],
#'         exp_mat = Pred_FishAge_pop_mat[p,,,,,,],
#'         ...)
#' }
#'
#' Internal residuals can be computed as follows:
#'
#' \preformatted{
#' get_osa(model = fitted_obj, data = input_list$data, comp_source = "FishAge",
#'         family = "discrete", bins = input_list$data$ages, bin_label = "Age")
#' get_osa(model = fitted_obj, data = input_list$data, tag = TRUE)
#' get_osa(model = fitted_obj, data = input_list$data, index_source = "SrvIdx")
#' get_osa(model = fitted_obj, data = input_list$data, dsem = TRUE)
#' }
#'
#' Internal residuals for discrete compositions (ages, lengths, age-at-length and tag
#' recovery compositions) use the \code{"cdf"} method when the model has no random
#' effects, which takes three model evaluations per bin. With random effects they use
#' \code{"oneStepGeneric"}, which evaluates the model at every count from zero to the
#' largest composition total and finds the random effects again through the Laplace
#' approximation each time, so large samples take longer and \code{parallel = TRUE} helps.
#'
#' @return A list (class \code{"sporc_osa"}) with \code{res}, a data frame of residuals,
#'   which can be plotted with \code{\link{plot_resids}} or \code{plot()}. Columns
#'   depend on the data source:
#'   \itemize{
#'     \item Compositions: \code{fleet}, \code{index_label}, \code{year}, \code{index},
#'       \code{resid}, \code{region}, \code{sex}, \code{seas}, \code{comp_type}, and
#'       \code{pop} in internal mode
#'     \item Tags: \code{fleet}, \code{region}, the pooled population, age and sex,
#'       \code{cohort}, release and recovery year, region and season,
#'       \code{years_at_liberty}, \code{resid} and \code{comp_type} (\code{"Tag"})
#'     \item Index or catch: \code{fleet}, \code{region}, \code{year}, \code{season},
#'       \code{pop}, \code{age}, \code{sex}, \code{resid} and \code{idx_type}
#'     \item dsem covariates: \code{covariate}, \code{year}, \code{family}, \code{resid}
#'       and \code{idx_type} (\code{"DsemCov"})
#'   }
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


} # end function

#' Plot OSA residuals
#'
#' Plots the one-step-ahead residuals from \code{\link{get_osa}} as QQ plots with the
#' standard deviation of normalized residuals (SDNR), along with a bubble plot of residual
#' size and sign for compositions, or residuals over years for index, catch and dsem
#' covariate data. Tagging residuals are only shown as QQ plots. Panels are split by
#' region and sex, and by fleet, population, season or covariate when the residuals have
#' more than one of these. \code{plot()} on the output of \code{\link{get_osa}} gives the
#' same plots.
#'
#' @param osa_results Output of \code{\link{get_osa}}.
#'
#' @return A list of plots: \code{sdnr_plot} (QQ plot) first, then \code{bubble_plot}
#'   (compositions) or \code{resid_plot} (index, catch and dsem covariates). Tagging
#'   residuals return a list with only the QQ plot.
#' @export plot_resids
#' @family Model Diagnostics
#' @import dplyr
#' @import ggplot2
plot_resids <- function(osa_results) {

  # extract results
  res <- osa_results$res %>% dplyr::mutate(sign = ifelse(resid < 0, "Neg", "Pos"))

  # comp_type = composition/tag residuals, idx_type = index-type residuals
  if("idx_type" %in% names(res)) {
    res_type <- as.character(unique(res$idx_type))
  } else {
    res_type <- as.character(unique(res$comp_type))
  }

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
    return(facet_grid(stats::as.formula(paste(lhs, "~", rhs)),
                      labeller = do.call(labeller, lab_fns[used])))
  }

  # SDNR annotation table
  sdnr_table <- function(res, grp_vars) {
    grouped <- if(length(grp_vars)) dplyr::group_by(res, dplyr::across(dplyr::all_of(grp_vars))) else res
    return(grouped %>%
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
             ))
  }

  qq_base <- function(res, sdnr) {
    return(ggplot() +
             geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 1.3) +
             stat_qq(data = res, aes(sample = resid), color = "blue", size = 2, alpha = 0.5) +
             theme_bw(base_size = 20) +
             labs(x = "Theoretical quantiles", y = "Sample quantiles") +
             geom_text(data = sdnr, aes(x = -Inf, y = Inf, label = sdnr), hjust = -0.5, vjust = 2.5, size = 4))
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

} # end function
