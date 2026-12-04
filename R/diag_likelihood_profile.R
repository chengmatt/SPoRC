# Stage 3 of 3: post fit
#
# Likelihood profile over a fixed parameter, showing which data source pulls the estimate where.

# Profile Guards ------------------------------------------------------------

#' Refuse a catchability profile when the model solves q analytically
#'
#' Analytic catchability is solved from the index data inside the model and
#' never reads \code{ln_fish_q}/\code{ln_srv_q}, so profiling those parameters
#' refits the same model at every grid value. The flat surface that comes back
#' looks like an index with nothing to say about catchability, when the
#' parameter was never in the model at all.
#'
#' @param data Data list from the fitted model.
#' @param parameters Parameter list from the fitted model.
#' @param what Character string. Name of the parameter being profiled.
#' @param idx Vector of linear indices into \code{parameters[[what]]}, or \code{NULL}
#'   to treat every fleet as targeted.
#'
#' @return \code{NULL}, invisibly. Called for the error it raises.
#'
#' @keywords internal
#' @noRd
check_analytic_q <- function(data, parameters, what, idx) {

  if(!what %in% c("ln_fish_q", "ln_srv_q")) return(invisible(NULL))

  q_type_name <- if(what == "ln_fish_q") "fish_q_type" else "srv_q_type"
  q_type <- data[[q_type_name]]
  if(is.null(q_type) || all(q_type == 0)) return(invisible(NULL))

  # `idx` holds linear indices into an array dimensioned [region, block, fleet], so the
  # fleets a profile touches come off the third dim
  par_dim <- dim(parameters[[what]])
  if(is.null(idx) || length(par_dim) < 3) fleets <- seq_along(q_type)
  else fleets <- sort(unique(arrayInd(unlist(idx), .dim = par_dim)[,3]))
  fleets <- fleets[fleets %in% seq_along(q_type)]

  analytic <- fleets[q_type[fleets] != 0]
  if(length(analytic) > 0) {
    stop(paste0("Cannot profile `", what, "` for fleet(s) ", paste(analytic, collapse = ", "),
                ", because `", q_type_name, "` is set to ",
                paste(c("est", "arith", "geo")[q_type[analytic] + 1], collapse = ", "),
                " there. Analytic catchability is solved from the index data and overwrites `", what,
                "` before it enters the likelihood, so every profile value would return the same fit. ",
                "Set `", q_type_name, "` to \"est\" for those fleets to profile catchability, or profile a ",
                "scale parameter such as `ln_global_R0` instead."))
  }

  invisible(NULL)
}

#' Build the map for a profiled parameter, but keep the fitted map structure
#'
#' A profile fixes the targeted positions and leaves every other position with the role it
#' kept in the fitted model: positions the fitted map fixed stay fixed, and positions that
#' shared a level keep sharing it. Renumbering every position uniquely instead would give
#' the profile more free parameters than the model being profiled, which lowers the
#' likelihood at every grid value and leaves the difference from the MLE uncomparable.
#'
#' @param par The parameter array being profiled.
#' @param map The fitted model's map entry for \code{par}, or \code{NULL} when the
#'   parameter was estimated without one.
#' @param idx Vector of linear indices into \code{par} to fix at the profile value.
#'
#' @return A factor the length of \code{par}, with the \code{idx} positions set to
#'   \code{NA}.
#'
#' @keywords internal
#' @noRd
build_profile_map <- function(par, map, idx) {

  # ensure profile map doesn't change structure
  if(!is.null(map) && length(map) == length(par)) map_parameter <- as.character(map)
  else map_parameter <- as.character(seq_along(par))

  # `idx` indexes linearly, in the same form the profile uses to set the fixed values
  for(k in seq_along(idx)) {
    map_parameter <- do.call(`[<-`, c(list(map_parameter), idx[k], list(NA)))
  }

  factor(map_parameter)
}

#' Flag profile targets that the fitted map ties to positions outside the profile
#'
#' A targeted position sharing a map level with an untargeted one stays estimated through
#' the shared level, so the grid value never holds and the profile comes back flat.
#'
#' @param par The parameter array being profiled.
#' @param map The fitted model's map entry for \code{par}, or \code{NULL}.
#' @param what Character string. Name of the parameter being profiled.
#' @param idx Vector of linear indices into \code{par} to fix at the profile value.
#'
#' @return \code{NULL}, invisibly. Called for the warning it raises.
#'
#' @keywords internal
#' @noRd
check_profile_mirrors <- function(par, map, what, idx) {

  if(is.null(map) || length(map) != length(par) || length(idx) == 0) return(invisible(NULL))

  target <- rep(FALSE, length(par))
  for(k in seq_along(idx)) {
    target <- do.call(`[<-`, c(list(target), idx[k], list(TRUE)))
  }

  labels <- as.character(map)
  shared <- unique(labels[target & !is.na(labels)])
  shared <- shared[shared %in% labels[!target]]

  if(length(shared) > 0) {
    warning(paste0("`", what, "` positions being profiled share a map level with positions outside `idx`, ",
                   "so the shared parameter stays estimated and the profile value will not hold. ",
                   "Extend `idx` to cover every position tied to the ones you are profiling."))
  }

  invisible(NULL)
}

#' Warn that the data components of a profile cannot be read one by one under random effects
#'
#' At every grid value the random effects are refit to all the data at once, so they couple the
#' data sources and a component no longer tells you that data source's contribution on its own.
#'
#' @param random Character vector of random effects, or \code{NULL}.
#'
#' @return \code{NULL}, invisibly. Called for the warning it raises.
#'
#' @keywords internal
#' @noRd
check_profile_random <- function(random) {

  if(length(random) == 0) return(invisible(NULL))

  warning(paste0("Random effects are estimated (", paste(random, collapse = ", "), "), so the marginal in `jnLL_df` ",
                 "can be looked at but not the data components. The data components are no longer independent and ",
                 "do not independently tell you a data source's contribution to the profile, because the ",
                 "random effects are coupled."))

  invisible(NULL)
}

# Component Weighting -------------------------------------------------------

#' Weight an at-age likelihood component down to the weight's own dimensions
#'
#' An at-age component is reported over age and sex, and its weight is not, so
#' both dims are summed within a cell before the weight is applied. This is
#' what the objective does when it forms \code{jnLL}, and the profile has to
#' match it or the components it reports will not add up to the total.
#'
#' @param component An at-age likelihood array, or \code{NULL}.
#' @param weight The data source's weight.
#'
#' @return The weighted component with age and sex summed out, or \code{NULL}.
#'
#' @keywords internal
weight_over_ages <- function(component, weight) {
  if(is.null(component)) return(NULL)
  n_dim <- length(dim(component))
  return(weight * apply(component, seq_len(n_dim)[-c(n_dim - 2, n_dim - 1)], sum))
}

# Profile Driver ------------------------------------------------------------

#' Run Likelihood Profile
#'
#' Profiles the joint negative log-likelihood and all individual likelihood
#' components across a range of fixed values for a single parameter. Supports
#' both sequential and parallel execution.
#'
#' @param data Data list from the fitted model.
#' @param parameters Parameter list from the fitted model.
#' @param mapping Mapping list from the fitted model. The profile keeps this map for
#'   every position other than the ones it fixes, so positions the fitted model kept
#'   fixed stay fixed and positions it estimated as one shared parameter stay shared,
#'   leaving the profile with the same free parameters as the model being profiled.
#' @param random Character vector of random effects to estimate. Default
#'   \code{NULL}. With random effects, \code{jnLL_df} holds the marginal and the
#'   profile warns that it can be looked at but not the data components, since
#'   the random effects couple the data sources and a component no longer tells
#'   you that data source's contribution on its own.
#' @param what Character string. Name of the parameter to profile. Profiling
#'   \code{ln_fish_q} or \code{ln_srv_q} requires the matching \code{fish_q_type}
#'   or \code{srv_q_type} to be \code{"est"} for the fleets being profiled, since
#'   the analytic forms overwrite catchability before it reaches the likelihood.
#' @param idx Vector pointing to the
#'   specific elements to fix when \code{parameters[[what]]} is an array.
#'   \code{NULL} for scalar parameters.
#' @param min_val Numeric. Minimum value of the profile range.
#' @param max_val Numeric. Maximum value of the profile range.
#' @param inc Numeric. Increment between profile values. Default \code{0.05}.
#' @param do_par Logical. Whether to use parallel processing. Default
#'   \code{FALSE}.
#' @param n_cores Integer. Number of parallel workers. If \code{NULL}
#'   (default), \code{parallel::detectCores() - 1} is used.
#'
#' @return A named list containing one dataframe per likelihood component,
#'   each with a \code{prof_val} column indicating the profiled parameter
#'   value, plus \code{agg_nLL} which aggregates all components across their
#'   respective dimensions. \code{jnLL_df} is the objective the fit minimizes:
#'   the joint negative log-likelihood, or with random effects the marginal,
#'   which is the joint at the random effect mode plus the Laplace term.
#'   \code{laplace_nLL_df} is that Laplace term, zero without random effects,
#'   and is added to \code{agg_nLL} only when \code{random} is set.
#'   Components include:
#'   \describe{
#'     \item{Scalar penalties and priors}{\code{jnLL_df}, \code{rec_nLL_df}
#'       (the recruitment, initial age, initial-age sex tie, recruitment
#'       level, and stock-recruit penalties together, each with its weight),
#'       \code{M_nLL_df}, \code{sel_nLL_df}, \code{srv_sel_block_nLL_df}, \code{srv_q_block_nLL_df}, \code{fish_sel_block_nLL_df}, \code{fish_q_block_nLL_df}, \code{rec_prop_nLL_df},
#'       \code{Movement_nLL_df}, \code{h_nLL_df}, \code{R0_nLL_df}, \code{TagRep_nLL_df},
#'       \code{NAA_state_nLL_df},
#'       \code{Fmort_nLL_df}, \code{fish_q_nLL_df}, \code{srv_q_nLL_df}.}
#'     \item{Pooled data likelihoods}{\code{Catch_nLL_df}
#'       \code{[Region × Year × Seas × Fleet]},
#'       \code{FishIdx_nLL_df} and \code{SrvIdx_nLL_df}, and their
#'       age-disaggregated counterparts \code{CatchAA_nLL_df},
#'       \code{DiscardAA_nLL_df} and \code{SrvIdxAA_nLL_df} with
#'       \code{_pop} variants, each summed over
#'       ages within a cell before its weight is applied
#'       \code{[Region × Year × Seas × Fleet]},
#'       \code{FishAge_nLL_df}, \code{FishLen_nLL_df},
#'       \code{SrvAge_nLL_df}, \code{SrvLen_nLL_df}
#'       \code{[Region × Year × Seas × Sex × Fleet]},
#'       \code{conv_fish_tag_nLL_df}
#'       \code{[Recap_Year × Recap_Seas × Tag_Cohort × Region × Fleet]}.}
#'     \item{Population-specific data likelihoods}{\code{Catch_pop_nLL_df},
#'       \code{FishIdx_pop_nLL_df}, \code{SrvIdx_pop_nLL_df}
#'       \code{[Pop × Region × Year × Seas × Fleet]},
#'       \code{FishAge_pop_nLL_df}, \code{FishLen_pop_nLL_df},
#'       \code{SrvAge_pop_nLL_df}, \code{SrvLen_pop_nLL_df}
#'       \code{[Pop × Region × Year × Seas × Sex × Fleet]}.}
#'   }
#'
#' @import dplyr
#' @import RTMB
#' @importFrom reshape2 melt
#' @importFrom stats rnorm nlminb
#' @importFrom future plan multisession
#' @importFrom future.apply future_lapply
#' @importFrom progressr with_progress progressor
#' @importFrom parallel detectCores
#' @export do_likelihood_profile
#' @family Model Diagnostics
do_likelihood_profile <- function(data,
                                  parameters,
                                  mapping,
                                  random = NULL,
                                  what,
                                  idx = NULL,
                                  min_val,
                                  max_val,
                                  inc = 0.05,
                                  do_par = FALSE,
                                  n_cores = NULL
) {

  if(min_val > max_val) {
    stop("`min_val` is greater than `max_val`. This likely occurred because you are profiling a log-transformed parameter. Try swapping the values: use the current `min_val` as `max_val`, and vice versa.")
  }

  check_analytic_q(data, parameters, what, idx)
  check_profile_random(random)

  # the map the model was fitted with. every grid value rebuilds its map from this copy, so no
  # earlier grid value leaks into a later one
  fitted_map <- mapping[[what]]
  if(length(parameters[[what]]) > 1) check_profile_mirrors(parameters[[what]], fitted_map, what, idx)

  # create values to profile across
  vals <- seq(min_val, max_val, inc)

  # Create objects to store values
  jnLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))
  laplace_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))
  rec_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))
  sel_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))
  srv_sel_block_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))
  srv_q_block_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))
  fish_sel_block_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))
  fish_q_block_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))
  M_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))
  rec_prop_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))
  h_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))
  NAA_state_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))
  R0_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))
  Movement_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))
  TagRep_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))
  Fmort_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))
  dmr_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))
  conv_fish_tag_nLL <- data.frame()
  Catch_nLL <- data.frame()
  CatchAA_nLL <- data.frame()
  DiscardAA_nLL <- data.frame()
  SrvIdxAA_nLL <- data.frame()
  CatchAA_pop_nLL <- data.frame()
  DiscardAA_pop_nLL <- data.frame()
  SrvIdxAA_pop_nLL <- data.frame()
  Discard_nLL <- data.frame()
  Discard_pop_nLL_df <- data.frame()
  FishAge_nLL <- data.frame()
  FishAgeComps_discard_nLL <- data.frame()
  SrvAge_nLL <- data.frame()
  SrvLen_nLL <- data.frame()
  FishLen_nLL <- data.frame()
  FishLenComps_discard_nLL <- data.frame()
  FishIdx_nLL <- data.frame()
  SrvIdx_nLL <- data.frame()
  Catch_pop_nLL <- data.frame()
  Discard_pop_nLL <- data.frame()
  FishAge_pop_nLL <- data.frame()
  FishLen_pop_nLL <- data.frame()
  FishAge_discard_pop_nLL <- data.frame()
  FishLen_discard_pop_nLL <- data.frame()
  SrvAge_pop_nLL <- data.frame()
  SrvLen_pop_nLL <- data.frame()
  FishIdx_pop_nLL <- data.frame()
  SrvIdx_pop_nLL <- data.frame()
  fish_q_nLL <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))
  srv_q_nLL  <- matrix(NA, nrow = length(vals), ncol = 1, dimnames = list(vals, NULL))

  # If there is more than one value in this parameter
  if(do_par == FALSE) {
    for(j in seq_along(vals)) {

      if(length(parameters[[what]]) > 1) {
        # Input fixed values for all indices
        for(k in seq_along(idx)) {
          parameters[[what]] <- do.call(`[<-`, c(list(parameters[[what]]), idx[k], list(vals[j])))
        }
        # Fix the target indices, leaving the rest of the fitted map structure intact
        mapping[[what]] <- build_profile_map(parameters[[what]], fitted_map, idx)
      } else { # else, there is only one value in this parameter
        parameters[[what]] <- vals[j]
        mapping[[what]] <- factor(NA)
      }

      # which prior rows add a jacobian under prior_jacobian = 1, read from this point's map
      data$prior_jacobian_rows <- get_prior_jacobian_rows(data, parameters, mapping)

      # make adfun
      SPoRC_rtmb_model <- RTMB::MakeADFun(
        cmb(SPoRC_rtmb, data),
        parameters = parameters,
        map = mapping,
        random = random,
        silent = TRUE
      )

      # Within loop
      tryCatch({
        stats::nlminb(SPoRC_rtmb_model$par, SPoRC_rtmb_model$fn, SPoRC_rtmb_model$gr,
                      control = list(iter.max = 1e6, eval.max = 1e6, rel.tol = 1e-15))

        # Get report
        report <- SPoRC_rtmb_model$report(SPoRC_rtmb_model$env$last.par.best)

        # Store values and save (note, some need to save wt*nLL, because of how nlL are combined in the jnLL for the model)
        # with random effects the fit minimizes the marginal, which is jnLL at the random effect mode plus the laplace term
        jnLL[j,1] <- if(is.null(random)) report$jnLL else as.numeric(SPoRC_rtmb_model$env$value.best)
        laplace_nLL[j,1] <- jnLL[j,1] - report$jnLL
        rec_nLL[j,1] <- sum(safe_extract(data, "Wt_Init_Rec") * report$Init_Rec_nLL, data$Wt_Rec * report$Rec_nLL, safe_extract(report, "Init_Sex_nLL"), safe_extract(report, "Rec_level_nLL"), safe_extract(report, "SR_pen_nLL"))
        M_nLL[j,1] <- report$M_nLL
        sel_nLL[j,1] <- report$sel_nLL
        srv_sel_block_nLL[j,1] <- if(is.null(report$srv_sel_block_nLL)) NA else report$srv_sel_block_nLL
        srv_q_block_nLL[j,1] <- if(is.null(report$srv_q_block_nLL)) NA else report$srv_q_block_nLL
        fish_sel_block_nLL[j,1] <- if(is.null(report$fish_sel_block_nLL)) NA else report$fish_sel_block_nLL
        fish_q_block_nLL[j,1] <- if(is.null(report$fish_q_block_nLL)) NA else report$fish_q_block_nLL
        rec_prop_nLL[j,1] <- report$rec_prop_nLL
        Movement_nLL[j,1] <- report$Movement_nLL
        h_nLL[j,1] <- report$h_nLL
        NAA_state_nLL[j,1] <- safe_extract(report, "NAA_state_nLL")
        R0_nLL[j,1] <- report$R0_nLL
        TagRep_nLL[j,1] <- report$TagRep_nLL
        Fmort_nLL[j,1] <- sum(data$Wt_F * report$Fmort_nLL)
        dmr_nLL[j,1] <- sum(data$Wt_D * report$dmr_nLL)
        conv_fish_tag_nLL <- rbind(conv_fish_tag_nLL, reshape2::melt(data$Wt_Tagging * report$conv_fish_tag_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        Catch_nLL <- rbind(Catch_nLL, reshape2::melt(data$Wt_Catch * report$Catch_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        CatchAA_nLL <- rbind(CatchAA_nLL, reshape2::melt(weight_over_ages(report$CatchAA_nLL, data$Wt_Catch)) %>% dplyr::mutate(prof_val = vals[j]))
        DiscardAA_nLL <- rbind(DiscardAA_nLL, reshape2::melt(weight_over_ages(report$DiscardAA_nLL, data$Wt_Discard)) %>% dplyr::mutate(prof_val = vals[j]))
        SrvIdxAA_nLL <- rbind(SrvIdxAA_nLL, reshape2::melt(weight_over_ages(report$SrvIdxAA_nLL, data$Wt_SrvIdx)) %>% dplyr::mutate(prof_val = vals[j]))
        CatchAA_pop_nLL <- rbind(CatchAA_pop_nLL, reshape2::melt(weight_over_ages(report$CatchAA_pop_nLL, data$Wt_Catch_pop)) %>% dplyr::mutate(prof_val = vals[j]))
        DiscardAA_pop_nLL <- rbind(DiscardAA_pop_nLL, reshape2::melt(weight_over_ages(report$DiscardAA_pop_nLL, data$Wt_Discard_pop)) %>% dplyr::mutate(prof_val = vals[j]))
        SrvIdxAA_pop_nLL <- rbind(SrvIdxAA_pop_nLL, reshape2::melt(weight_over_ages(report$SrvIdxAA_pop_nLL, data$Wt_SrvIdx_pop)) %>% dplyr::mutate(prof_val = vals[j]))
        Discard_nLL <- rbind(Discard_nLL, reshape2::melt(data$Wt_Discard * report$Discard_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        FishAge_nLL <- rbind(FishAge_nLL, reshape2::melt(report$FishAgeComps_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        FishAgeComps_discard_nLL <- rbind(FishAgeComps_discard_nLL, reshape2::melt(report$FishAgeComps_discard_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        SrvAge_nLL <- rbind(SrvAge_nLL, reshape2::melt(report$SrvAgeComps_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        SrvLen_nLL <- rbind(SrvLen_nLL, reshape2::melt(report$SrvLenComps_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        FishLen_nLL <- rbind(FishLen_nLL, reshape2::melt(report$FishLenComps_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        FishLenComps_discard_nLL <- rbind(FishLenComps_discard_nLL, reshape2::melt(report$FishLenComps_discard_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        FishIdx_nLL <- rbind(FishIdx_nLL, reshape2::melt(data$Wt_FishIdx * report$FishIdx_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        SrvIdx_nLL <- rbind(SrvIdx_nLL, reshape2::melt(data$Wt_SrvIdx * report$SrvIdx_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        fish_q_nLL[j,1] <- report$fish_q_nLL
        srv_q_nLL[j,1]  <- report$srv_q_nLL
        Catch_pop_nLL   <- rbind(Catch_pop_nLL,   reshape2::melt(data$Wt_Catch_pop   * report$Catch_pop_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        Discard_pop_nLL   <- rbind(Discard_pop_nLL,   reshape2::melt(data$Wt_Discard_pop   * report$Discard_pop_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        FishIdx_pop_nLL <- rbind(FishIdx_pop_nLL, reshape2::melt(data$Wt_FishIdx_pop * report$FishIdx_pop_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        SrvIdx_pop_nLL  <- rbind(SrvIdx_pop_nLL,  reshape2::melt(data$Wt_SrvIdx_pop  * report$SrvIdx_pop_nLL)  %>% dplyr::mutate(prof_val = vals[j]))
        FishAge_pop_nLL <- rbind(FishAge_pop_nLL, reshape2::melt(report$FishAgeComps_pop_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        FishLen_pop_nLL <- rbind(FishLen_pop_nLL, reshape2::melt(report$FishLenComps_pop_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        FishAge_discard_pop_nLL <- rbind(FishAge_discard_pop_nLL, reshape2::melt(report$FishAgeComps_discard_pop_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        FishLen_discard_pop_nLL <- rbind(FishLen_discard_pop_nLL, reshape2::melt(report$FishLenComps_discard_pop_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        SrvAge_pop_nLL  <- rbind(SrvAge_pop_nLL,  reshape2::melt(report$SrvAgeComps_pop_nLL) %>% dplyr::mutate(prof_val = vals[j]))
        SrvLen_pop_nLL  <- rbind(SrvLen_pop_nLL,  reshape2::melt(report$SrvLenComps_pop_nLL) %>% dplyr::mutate(prof_val = vals[j]))

        print(paste("Likelihood profile is at:", round(j / length(vals) * 100, 2), "%"))

      }, error = function(e) {
        message("Failed to optimize: ", e$message)
      })

    } # end j loop
  }

  if(do_par == TRUE) {

    # Set up parallel processing
    future::plan(future::multisession, workers = n_cores)

    progressr::with_progress({

      p <- progressr::progressor(along = seq_along(vals))

      # Run parallel processing
      profile_results <- future.apply::future_lapply(seq_along(vals), function(j) {

        # Create local copies to avoid conflicts
        local_data <- data
        local_parameters <- parameters
        local_mapping <- mapping
        local_random <- random

        # Initialize result list
        result <- list(
          j = j,
          prof_val = vals[j],
          success = FALSE,
          jnLL = NA,
          laplace_nLL = NA,
          rec_nLL = NA,
          M_nLL = NA,
          sel_nLL = NA,
          srv_sel_block_nLL = NA,
          srv_q_block_nLL = NA,
          fish_sel_block_nLL = NA,
          fish_q_block_nLL = NA,
          rec_prop_nLL = NA,
          Movement_nLL = NA,
          h_nLL = NA,
          NAA_state_nLL = NA,
          R0_nLL = NA,
          TagRep_nLL = NA,
          Fmort_nLL = NA,
          dmr_nLL = NA,
          conv_fish_tag_nLL = data.frame(),
          Catch_nLL = data.frame(),
          Discard_nLL = data.frame(),
          FishAge_nLL = data.frame(),
          FishAgeComps_discard_nLL = data.frame(),
          SrvAge_nLL = data.frame(),
          SrvLen_nLL = data.frame(),
          FishLen_nLL = data.frame(),
          FishLenComps_discard_nLL = data.frame(),
          FishIdx_nLL = data.frame(),
          SrvIdx_nLL = data.frame(),
          fish_q_nLL = NA,
          srv_q_nLL  = NA,
          Catch_pop_nLL   = data.frame(),
          Discard_pop_nLL = data.frame(),
          FishIdx_pop_nLL = data.frame(),
          SrvIdx_pop_nLL  = data.frame(),
          FishAge_pop_nLL = data.frame(),
          FishLen_pop_nLL = data.frame(),
          FishAge_discard_pop_nLL = data.frame(),
          FishLen_discard_pop_nLL = data.frame(),
          SrvAge_pop_nLL  = data.frame(),
          SrvLen_pop_nLL  = data.frame()
        )

        if(length(local_parameters[[what]]) > 1) {
          # Input fixed values for all indices
          for(k in seq_along(idx)) {
            local_parameters[[what]] <- do.call(`[<-`, c(list(local_parameters[[what]]), idx[k], list(vals[j])))
          }
          # Fix the target indices, leaving the rest of the fitted map structure intact
          local_mapping[[what]] <- build_profile_map(local_parameters[[what]], fitted_map, idx)
        } else { # else, there is only one value in this parameter
          local_parameters[[what]] <- vals[j]
          local_mapping[[what]] <- factor(NA)
        }

        # which prior rows add a jacobian under prior_jacobian = 1, read from this point's map
        local_data$prior_jacobian_rows <- get_prior_jacobian_rows(local_data, local_parameters, local_mapping)

        # make adfun. both branches return the result rather than writing it outside
        result <- tryCatch({
          SPoRC_rtmb_model <- RTMB::MakeADFun(
            cmb(SPoRC_rtmb, local_data),
            parameters = local_parameters,
            map = local_mapping,
            random = local_random,
            silent = TRUE
          )

          stats::nlminb(SPoRC_rtmb_model$par, SPoRC_rtmb_model$fn, SPoRC_rtmb_model$gr,
                        control = list(iter.max = 1e6, eval.max = 1e6, rel.tol = 1e-15))

          # Get report
          report <- SPoRC_rtmb_model$report(SPoRC_rtmb_model$env$last.par.best)

          # Store values and save
          # with random effects the fit minimizes the marginal, which is jnLL at the random effect mode plus the laplace term
          result$jnLL <- if(is.null(local_random)) report$jnLL else as.numeric(SPoRC_rtmb_model$env$value.best)
          result$laplace_nLL <- result$jnLL - report$jnLL
          result$rec_nLL <- sum(safe_extract(data, "Wt_Init_Rec") * report$Init_Rec_nLL, data$Wt_Rec * report$Rec_nLL,
                                safe_extract(report, "Init_Sex_nLL"), safe_extract(report, "Rec_level_nLL"), safe_extract(report, "SR_pen_nLL"))
          result$M_nLL <- report$M_nLL
          result$sel_nLL <- report$sel_nLL
          result$srv_sel_block_nLL <- if(is.null(report$srv_sel_block_nLL)) NA else report$srv_sel_block_nLL
          result$srv_q_block_nLL <- if(is.null(report$srv_q_block_nLL)) NA else report$srv_q_block_nLL
          result$fish_sel_block_nLL <- if(is.null(report$fish_sel_block_nLL)) NA else report$fish_sel_block_nLL
          result$fish_q_block_nLL <- if(is.null(report$fish_q_block_nLL)) NA else report$fish_q_block_nLL
          result$rec_prop_nLL <- report$rec_prop_nLL
          result$Movement_nLL <- report$Movement_nLL
          result$h_nLL <- report$h_nLL
          result$NAA_state_nLL <- safe_extract(report, "NAA_state_nLL")
          result$R0_nLL <- report$R0_nLL
          result$TagRep_nLL <- report$TagRep_nLL
          result$Fmort_nLL <- sum(data$Wt_F * report$Fmort_nLL)
          result$dmr_nLL <- sum(data$Wt_D * report$dmr_nLL)
          result$conv_fish_tag_nLL <- reshape2::melt(data$Wt_Tagging * report$conv_fish_tag_nLL) %>% dplyr::mutate(prof_val = vals[j])
          result$Catch_nLL <- reshape2::melt(data$Wt_Catch * report$Catch_nLL) %>% dplyr::mutate(prof_val = vals[j])
          # the at-age data sources, collapsed the way the serial path does
          result$CatchAA_nLL <- reshape2::melt(weight_over_ages(report$CatchAA_nLL, data$Wt_Catch)) %>% dplyr::mutate(prof_val = vals[j])
          result$DiscardAA_nLL <- reshape2::melt(weight_over_ages(report$DiscardAA_nLL, data$Wt_Discard)) %>% dplyr::mutate(prof_val = vals[j])
          result$SrvIdxAA_nLL <- reshape2::melt(weight_over_ages(report$SrvIdxAA_nLL, data$Wt_SrvIdx)) %>% dplyr::mutate(prof_val = vals[j])
          result$CatchAA_pop_nLL <- reshape2::melt(weight_over_ages(report$CatchAA_pop_nLL, data$Wt_Catch_pop)) %>% dplyr::mutate(prof_val = vals[j])
          result$DiscardAA_pop_nLL <- reshape2::melt(weight_over_ages(report$DiscardAA_pop_nLL, data$Wt_Discard_pop)) %>% dplyr::mutate(prof_val = vals[j])
          result$SrvIdxAA_pop_nLL <- reshape2::melt(weight_over_ages(report$SrvIdxAA_pop_nLL, data$Wt_SrvIdx_pop)) %>% dplyr::mutate(prof_val = vals[j])
          result$Discard_nLL <- reshape2::melt(data$Wt_Discard * report$Discard_nLL) %>% dplyr::mutate(prof_val = vals[j])
          result$FishAge_nLL <- reshape2::melt(report$FishAgeComps_nLL) %>% dplyr::mutate(prof_val = vals[j])
          result$FishAgeComps_discard_nLL <- reshape2::melt(report$FishAgeComps_discard_nLL) %>% dplyr::mutate(prof_val = vals[j])
          result$SrvAge_nLL <- reshape2::melt(report$SrvAgeComps_nLL) %>% dplyr::mutate(prof_val = vals[j])
          result$SrvLen_nLL <- reshape2::melt(report$SrvLenComps_nLL) %>% dplyr::mutate(prof_val = vals[j])
          result$FishLen_nLL <- reshape2::melt(report$FishLenComps_nLL) %>% dplyr::mutate(prof_val = vals[j])
          result$FishLenComps_discard_nLL <- reshape2::melt(report$FishLenComps_discard_nLL) %>% dplyr::mutate(prof_val = vals[j])
          result$FishIdx_nLL <- reshape2::melt(data$Wt_FishIdx * report$FishIdx_nLL) %>% dplyr::mutate(prof_val = vals[j])
          result$SrvIdx_nLL <- reshape2::melt(data$Wt_SrvIdx * report$SrvIdx_nLL) %>% dplyr::mutate(prof_val = vals[j])
          result$fish_q_nLL    <- report$fish_q_nLL
          result$srv_q_nLL     <- report$srv_q_nLL
          result$Catch_pop_nLL   <- reshape2::melt(data$Wt_Catch_pop   * report$Catch_pop_nLL)   %>% dplyr::mutate(prof_val = vals[j])
          result$Discard_pop_nLL   <- reshape2::melt(data$Wt_Discard_pop   * report$Discard_pop_nLL)   %>% dplyr::mutate(prof_val = vals[j])
          result$FishIdx_pop_nLL <- reshape2::melt(data$Wt_FishIdx_pop * report$FishIdx_pop_nLL) %>% dplyr::mutate(prof_val = vals[j])
          result$SrvIdx_pop_nLL  <- reshape2::melt(data$Wt_SrvIdx_pop  * report$SrvIdx_pop_nLL)  %>% dplyr::mutate(prof_val = vals[j])
          result$FishAge_pop_nLL <- reshape2::melt(report$FishAgeComps_pop_nLL) %>% dplyr::mutate(prof_val = vals[j])
          result$FishLen_pop_nLL <- reshape2::melt(report$FishLenComps_pop_nLL) %>% dplyr::mutate(prof_val = vals[j])
          result$FishAge_discard_pop_nLL <- reshape2::melt(report$FishAgeComps_discard_pop_nLL) %>% dplyr::mutate(prof_val = vals[j])
          result$FishLen_discard_pop_nLL <- reshape2::melt(report$FishLenComps_discard_pop_nLL) %>% dplyr::mutate(prof_val = vals[j])
          result$SrvAge_pop_nLL  <- reshape2::melt(report$SrvAgeComps_pop_nLL) %>% dplyr::mutate(prof_val = vals[j])
          result$SrvLen_pop_nLL  <- reshape2::melt(report$SrvLenComps_pop_nLL) %>% dplyr::mutate(prof_val = vals[j])
          result$success <- TRUE
          result

        }, error = function(e) {
          # the failing call is what makes a parallel failure diagnosable at all
          call_txt <- substr(paste(deparse(conditionCall(e)), collapse = " "), 1, 160)
          result$error_msg <- paste0(e$message, " [in: ", call_txt, "]")
          result
        })

        # Update progress
        p(sprintf("j=%g", j))

        return(result)

      }, future.seed = TRUE)

    })

    # Process parallel results back into the original matrices/data.frames
    for(res in profile_results) {
      if(res$success) {
        j <- res$j
        jnLL[j,1] <- res$jnLL
        laplace_nLL[j,1] <- res$laplace_nLL
        rec_nLL[j,1] <- res$rec_nLL
        M_nLL[j,1] <- res$M_nLL
        sel_nLL[j,1] <- res$sel_nLL
        srv_sel_block_nLL[j,1] <- if(is.null(res$srv_sel_block_nLL)) NA else res$srv_sel_block_nLL
        srv_q_block_nLL[j,1] <- if(is.null(res$srv_q_block_nLL)) NA else res$srv_q_block_nLL
        fish_sel_block_nLL[j,1] <- if(is.null(res$fish_sel_block_nLL)) NA else res$fish_sel_block_nLL
        fish_q_block_nLL[j,1] <- if(is.null(res$fish_q_block_nLL)) NA else res$fish_q_block_nLL
        rec_prop_nLL[j,1] <- res$rec_prop_nLL
        Movement_nLL[j,1] <- res$Movement_nLL
        h_nLL[j,1] <- res$h_nLL
        NAA_state_nLL[j,1] <- res$NAA_state_nLL
        R0_nLL[j,1] <- res$R0_nLL
        TagRep_nLL[j,1] <- res$TagRep_nLL
        Fmort_nLL[j,1] <- res$Fmort_nLL
        dmr_nLL[j,1] <- res$dmr_nLL
        conv_fish_tag_nLL <- rbind(conv_fish_tag_nLL, res$conv_fish_tag_nLL)
        Catch_nLL <- rbind(Catch_nLL, res$Catch_nLL)
        at_age_components <- c("CatchAA_nLL", "DiscardAA_nLL", "SrvIdxAA_nLL",
                               "CatchAA_pop_nLL", "DiscardAA_pop_nLL",
                               "SrvIdxAA_pop_nLL")
        for(component_name in at_age_components) {
          assign(component_name, rbind(get(component_name), res[[component_name]]))
        } # end component_name loop
        Discard_nLL <- rbind(Discard_nLL, res$Discard_nLL)
        FishAge_nLL <- rbind(FishAge_nLL, res$FishAge_nLL)
        FishAgeComps_discard_nLL <- rbind(FishAgeComps_discard_nLL, res$FishAgeComps_discard_nLL)
        SrvAge_nLL <- rbind(SrvAge_nLL, res$SrvAge_nLL)
        SrvLen_nLL <- rbind(SrvLen_nLL, res$SrvLen_nLL)
        FishLen_nLL <- rbind(FishLen_nLL, res$FishLen_nLL)
        FishLenComps_discard_nLL <- rbind(FishLenComps_discard_nLL, res$FishLenComps_discard_nLL)
        FishIdx_nLL <- rbind(FishIdx_nLL, res$FishIdx_nLL)
        SrvIdx_nLL <- rbind(SrvIdx_nLL, res$SrvIdx_nLL)
        fish_q_nLL[j,1]  <- res$fish_q_nLL
        srv_q_nLL[j,1]   <- res$srv_q_nLL
        Catch_pop_nLL   <- rbind(Catch_pop_nLL,   res$Catch_pop_nLL)
        Discard_pop_nLL   <- rbind(Discard_pop_nLL,   res$Discard_pop_nLL)
        FishIdx_pop_nLL <- rbind(FishIdx_pop_nLL, res$FishIdx_pop_nLL)
        SrvIdx_pop_nLL  <- rbind(SrvIdx_pop_nLL,  res$SrvIdx_pop_nLL)
        FishAge_pop_nLL <- rbind(FishAge_pop_nLL, res$FishAge_pop_nLL)
        FishLen_pop_nLL <- rbind(FishLen_pop_nLL, res$FishLen_pop_nLL)
        FishAge_discard_pop_nLL <- rbind(FishAge_discard_pop_nLL, res$FishAge_discard_pop_nLL)
        FishLen_discard_pop_nLL <- rbind(FishLen_discard_pop_nLL, res$FishLen_discard_pop_nLL)
        SrvAge_pop_nLL  <- rbind(SrvAge_pop_nLL,  res$SrvAge_pop_nLL)
        SrvLen_pop_nLL  <- rbind(SrvLen_pop_nLL,  res$SrvLen_pop_nLL)

      } else {
        message("Failed iteration ", res$j, " (value = ", res$prof_val, "): ", res$error_msg)
      }
    }

    # Close parallel workers
    future::plan(future::sequential)
    message("Parallel processing completed.")
  }


  # Doing some residual munging into the correct format
  jnLL_df <- reshape2::melt(jnLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'jnLL')
  laplace_nLL_df <- reshape2::melt(laplace_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'Laplace')
  rec_nLL_df <- reshape2::melt(rec_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'RecPen')
  M_nLL_df <- reshape2::melt(M_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'M Prior')
  rec_prop_nLL_df <- reshape2::melt(rec_prop_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'Recruitment Prop Prior')
  sel_nLL_df <- reshape2::melt(sel_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'Selex Pen')
  Movement_nLL_df <- reshape2::melt(Movement_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'Move Prior')
  h_nLL_df <- reshape2::melt(h_nLL) %>% dplyr::select(-Var2) %>% dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = 'h Prior')
  NAA_state_nLL_df <- reshape2::melt(NAA_state_nLL) %>% dplyr::select(-Var2) %>% dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = 'NAA State')
  R0_nLL_df <- reshape2::melt(R0_nLL) %>% dplyr::select(-Var2) %>% dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = 'R0 Prior')
  TagRep_nLL_df <- reshape2::melt(TagRep_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'TagRep Prior')
  Fmort_nLL_df <- reshape2::melt(Fmort_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'FmortPen')
  dmr_nLL_df <- reshape2::melt(dmr_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'dmrPen')
  Catch_nLL_df <- Catch_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'Catch')
  Discard_nLL_df <- Discard_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'Discard')
  FishAge_nLL_df <- FishAge_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishAge')
  FishAgeComps_discard_nLL_df <- FishAgeComps_discard_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishAgeDiscard')
  SrvAge_nLL_df <- SrvAge_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'SrvAge')
  FishLen_nLL_df <- FishLen_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishLen')
  FishLenComps_discard_nLL_df <- FishLenComps_discard_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishLenDiscard')
  SrvLen_nLL_df <- SrvLen_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'SrvLen')
  FishIdx_nLL_df <- FishIdx_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'FishIdx')
  SrvIdx_nLL_df <- SrvIdx_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'SrvIdx')
  conv_fish_tag_nLL_df <- conv_fish_tag_nLL %>%
    dplyr::rename(Recap_Year = Var1, Recap_Seas = Var2, Tag_Cohort = Var3, Region = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'Tagging')
  fish_q_nLL_df <- reshape2::melt(fish_q_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'FishQ Prior')
  srv_q_nLL_df <- reshape2::melt(srv_q_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'SrvQ Prior')
  Catch_pop_nLL_df <- Catch_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'CatchPop')
  Discard_pop_nLL_df <- Discard_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'DiscardPop')
  FishIdx_pop_nLL_df <- FishIdx_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishIdxPop')
  SrvIdx_pop_nLL_df <- SrvIdx_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'SrvIdxPop')
  FishAge_pop_nLL_df <- FishAge_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishAgePop')
  FishAge_discard_pop_nLL_df <- FishAge_discard_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishAgeDiscardPop')
  FishLen_pop_nLL_df <- FishLen_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishLenPop')
  FishLen_discard_pop_nLL_df <- FishLen_discard_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishLenDiscardPop')
  SrvAge_pop_nLL_df <- SrvAge_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'SrvAgePop')
  SrvLen_pop_nLL_df <- SrvLen_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'SrvLenPop')

  srv_sel_block_nLL_df <- reshape2::melt(srv_sel_block_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'Selex Pen')
  Movement_nLL_df <- reshape2::melt(Movement_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'Move Prior')
  h_nLL_df <- reshape2::melt(h_nLL) %>% dplyr::select(-Var2) %>% dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = 'h Prior')
  NAA_state_nLL_df <- reshape2::melt(NAA_state_nLL) %>% dplyr::select(-Var2) %>% dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = 'NAA State')
  R0_nLL_df <- reshape2::melt(R0_nLL) %>% dplyr::select(-Var2) %>% dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = 'R0 Prior')
  TagRep_nLL_df <- reshape2::melt(TagRep_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'TagRep Prior')
  Fmort_nLL_df <- reshape2::melt(Fmort_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'FmortPen')
  dmr_nLL_df <- reshape2::melt(dmr_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'dmrPen')
  Catch_nLL_df <- Catch_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'Catch')
  Discard_nLL_df <- Discard_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'Discard')
  FishAge_nLL_df <- FishAge_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishAge')
  FishAgeComps_discard_nLL_df <- FishAgeComps_discard_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishAgeDiscard')
  SrvAge_nLL_df <- SrvAge_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'SrvAge')
  FishLen_nLL_df <- FishLen_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishLen')
  FishLenComps_discard_nLL_df <- FishLenComps_discard_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishLenDiscard')
  SrvLen_nLL_df <- SrvLen_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'SrvLen')
  FishIdx_nLL_df <- FishIdx_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'FishIdx')
  SrvIdx_nLL_df <- SrvIdx_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'SrvIdx')
  conv_fish_tag_nLL_df <- conv_fish_tag_nLL %>%
    dplyr::rename(Recap_Year = Var1, Recap_Seas = Var2, Tag_Cohort = Var3, Region = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'Tagging')
  fish_q_nLL_df <- reshape2::melt(fish_q_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'FishQ Prior')
  srv_q_nLL_df <- reshape2::melt(srv_q_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'SrvQ Prior')
  Catch_pop_nLL_df <- Catch_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'CatchPop')
  Discard_pop_nLL_df <- Discard_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'DiscardPop')
  FishIdx_pop_nLL_df <- FishIdx_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishIdxPop')
  SrvIdx_pop_nLL_df <- SrvIdx_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'SrvIdxPop')
  FishAge_pop_nLL_df <- FishAge_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishAgePop')
  FishAge_discard_pop_nLL_df <- FishAge_discard_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishAgeDiscardPop')
  FishLen_pop_nLL_df <- FishLen_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishLenPop')
  FishLen_discard_pop_nLL_df <- FishLen_discard_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishLenDiscardPop')
  SrvAge_pop_nLL_df <- SrvAge_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'SrvAgePop')
  SrvLen_pop_nLL_df <- SrvLen_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'SrvLenPop')

  srv_q_block_nLL_df <- reshape2::melt(srv_q_block_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'Selex Pen')
  Movement_nLL_df <- reshape2::melt(Movement_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'Move Prior')
  h_nLL_df <- reshape2::melt(h_nLL) %>% dplyr::select(-Var2) %>% dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = 'h Prior')
  NAA_state_nLL_df <- reshape2::melt(NAA_state_nLL) %>% dplyr::select(-Var2) %>% dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = 'NAA State')
  R0_nLL_df <- reshape2::melt(R0_nLL) %>% dplyr::select(-Var2) %>% dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = 'R0 Prior')
  TagRep_nLL_df <- reshape2::melt(TagRep_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'TagRep Prior')
  Fmort_nLL_df <- reshape2::melt(Fmort_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'FmortPen')
  dmr_nLL_df <- reshape2::melt(dmr_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'dmrPen')
  Catch_nLL_df <- Catch_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'Catch')
  Discard_nLL_df <- Discard_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'Discard')
  FishAge_nLL_df <- FishAge_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishAge')
  FishAgeComps_discard_nLL_df <- FishAgeComps_discard_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishAgeDiscard')
  SrvAge_nLL_df <- SrvAge_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'SrvAge')
  FishLen_nLL_df <- FishLen_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishLen')
  FishLenComps_discard_nLL_df <- FishLenComps_discard_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishLenDiscard')
  SrvLen_nLL_df <- SrvLen_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'SrvLen')
  FishIdx_nLL_df <- FishIdx_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'FishIdx')
  SrvIdx_nLL_df <- SrvIdx_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'SrvIdx')
  conv_fish_tag_nLL_df <- conv_fish_tag_nLL %>%
    dplyr::rename(Recap_Year = Var1, Recap_Seas = Var2, Tag_Cohort = Var3, Region = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'Tagging')
  fish_q_nLL_df <- reshape2::melt(fish_q_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'FishQ Prior')
  srv_q_nLL_df <- reshape2::melt(srv_q_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'SrvQ Prior')
  Catch_pop_nLL_df <- Catch_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'CatchPop')
  Discard_pop_nLL_df <- Discard_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'DiscardPop')
  FishIdx_pop_nLL_df <- FishIdx_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishIdxPop')
  SrvIdx_pop_nLL_df <- SrvIdx_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'SrvIdxPop')
  FishAge_pop_nLL_df <- FishAge_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishAgePop')
  FishAge_discard_pop_nLL_df <- FishAge_discard_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishAgeDiscardPop')
  FishLen_pop_nLL_df <- FishLen_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishLenPop')
  FishLen_discard_pop_nLL_df <- FishLen_discard_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishLenDiscardPop')
  SrvAge_pop_nLL_df <- SrvAge_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'SrvAgePop')
  SrvLen_pop_nLL_df <- SrvLen_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'SrvLenPop')

  fish_sel_block_nLL_df <- reshape2::melt(fish_sel_block_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'Selex Pen')
  Movement_nLL_df <- reshape2::melt(Movement_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'Move Prior')
  h_nLL_df <- reshape2::melt(h_nLL) %>% dplyr::select(-Var2) %>% dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = 'h Prior')
  NAA_state_nLL_df <- reshape2::melt(NAA_state_nLL) %>% dplyr::select(-Var2) %>% dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = 'NAA State')
  R0_nLL_df <- reshape2::melt(R0_nLL) %>% dplyr::select(-Var2) %>% dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = 'R0 Prior')
  TagRep_nLL_df <- reshape2::melt(TagRep_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'TagRep Prior')
  Fmort_nLL_df <- reshape2::melt(Fmort_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'FmortPen')
  dmr_nLL_df <- reshape2::melt(dmr_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'dmrPen')
  Catch_nLL_df <- Catch_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'Catch')
  Discard_nLL_df <- Discard_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'Discard')
  FishAge_nLL_df <- FishAge_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishAge')
  FishAgeComps_discard_nLL_df <- FishAgeComps_discard_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishAgeDiscard')
  SrvAge_nLL_df <- SrvAge_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'SrvAge')
  FishLen_nLL_df <- FishLen_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishLen')
  FishLenComps_discard_nLL_df <- FishLenComps_discard_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishLenDiscard')
  SrvLen_nLL_df <- SrvLen_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'SrvLen')
  FishIdx_nLL_df <- FishIdx_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'FishIdx')
  SrvIdx_nLL_df <- SrvIdx_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'SrvIdx')
  conv_fish_tag_nLL_df <- conv_fish_tag_nLL %>%
    dplyr::rename(Recap_Year = Var1, Recap_Seas = Var2, Tag_Cohort = Var3, Region = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'Tagging')
  fish_q_nLL_df <- reshape2::melt(fish_q_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'FishQ Prior')
  srv_q_nLL_df <- reshape2::melt(srv_q_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'SrvQ Prior')
  Catch_pop_nLL_df <- Catch_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'CatchPop')
  Discard_pop_nLL_df <- Discard_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'DiscardPop')
  FishIdx_pop_nLL_df <- FishIdx_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishIdxPop')
  SrvIdx_pop_nLL_df <- SrvIdx_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'SrvIdxPop')
  FishAge_pop_nLL_df <- FishAge_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishAgePop')
  FishAge_discard_pop_nLL_df <- FishAge_discard_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishAgeDiscardPop')
  FishLen_pop_nLL_df <- FishLen_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishLenPop')
  FishLen_discard_pop_nLL_df <- FishLen_discard_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishLenDiscardPop')
  SrvAge_pop_nLL_df <- SrvAge_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'SrvAgePop')
  SrvLen_pop_nLL_df <- SrvLen_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'SrvLenPop')

  fish_q_block_nLL_df <- reshape2::melt(fish_q_block_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'Selex Pen')
  Movement_nLL_df <- reshape2::melt(Movement_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'Move Prior')
  h_nLL_df <- reshape2::melt(h_nLL) %>% dplyr::select(-Var2) %>% dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = 'h Prior')
  NAA_state_nLL_df <- reshape2::melt(NAA_state_nLL) %>% dplyr::select(-Var2) %>% dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = 'NAA State')
  R0_nLL_df <- reshape2::melt(R0_nLL) %>% dplyr::select(-Var2) %>% dplyr::rename(prof_val = Var1) %>% dplyr::mutate(type = 'R0 Prior')
  TagRep_nLL_df <- reshape2::melt(TagRep_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'TagRep Prior')
  Fmort_nLL_df <- reshape2::melt(Fmort_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'FmortPen')
  dmr_nLL_df <- reshape2::melt(dmr_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'dmrPen')
  Catch_nLL_df <- Catch_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'Catch')
  Discard_nLL_df <- Discard_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'Discard')
  FishAge_nLL_df <- FishAge_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishAge')
  FishAgeComps_discard_nLL_df <- FishAgeComps_discard_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishAgeDiscard')
  SrvAge_nLL_df <- SrvAge_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'SrvAge')
  FishLen_nLL_df <- FishLen_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishLen')
  FishLenComps_discard_nLL_df <- FishLenComps_discard_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishLenDiscard')
  SrvLen_nLL_df <- SrvLen_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Sex = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'SrvLen')
  FishIdx_nLL_df <- FishIdx_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'FishIdx')
  SrvIdx_nLL_df <- SrvIdx_nLL %>%
    dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
    dplyr::mutate(type = 'SrvIdx')
  conv_fish_tag_nLL_df <- conv_fish_tag_nLL %>%
    dplyr::rename(Recap_Year = Var1, Recap_Seas = Var2, Tag_Cohort = Var3, Region = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'Tagging')
  fish_q_nLL_df <- reshape2::melt(fish_q_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'FishQ Prior')
  srv_q_nLL_df <- reshape2::melt(srv_q_nLL) %>%
    dplyr::select(-Var2) %>%
    dplyr::rename(prof_val = Var1) %>%
    dplyr::mutate(type = 'SrvQ Prior')
  Catch_pop_nLL_df <- Catch_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'CatchPop')
  Discard_pop_nLL_df <- Discard_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'DiscardPop')
  FishIdx_pop_nLL_df <- FishIdx_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'FishIdxPop')
  SrvIdx_pop_nLL_df <- SrvIdx_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
    dplyr::mutate(type = 'SrvIdxPop')
  FishAge_pop_nLL_df <- FishAge_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishAgePop')
  FishAge_discard_pop_nLL_df <- FishAge_discard_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishAgeDiscardPop')
  FishLen_pop_nLL_df <- FishLen_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishLenPop')
  FishLen_discard_pop_nLL_df <- FishLen_discard_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'FishLenDiscardPop')
  SrvAge_pop_nLL_df <- SrvAge_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'SrvAgePop')
  SrvLen_pop_nLL_df <- SrvLen_pop_nLL %>%
    dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Sex = Var5, Fleet = Var6) %>%
    dplyr::mutate(type = 'SrvLenPop')

  # Get likelihoods aggregated across all dimensions. the laplace term is zero without random effects, so leave it out
  agg_nLL <- rbind(jnLL_df, if(!is.null(random)) laplace_nLL_df, rec_nLL_df, M_nLL_df, rec_prop_nLL_df, Movement_nLL_df, h_nLL_df, R0_nLL_df,
                   NAA_state_nLL_df,
                   TagRep_nLL_df,Fmort_nLL_df, dmr_nLL_df, sel_nLL_df,
                   srv_sel_block_nLL_df,
                   srv_q_block_nLL_df,
                   fish_sel_block_nLL_df,
                   fish_q_block_nLL_df,
                   Catch_nLL_df %>%
                     dplyr::group_by(prof_val, type) %>%
                     dplyr::summarize(value = sum(value)),
                   Discard_nLL_df %>%
                     dplyr::group_by(prof_val, type) %>%
                     dplyr::summarize(value = sum(value)),
                   conv_fish_tag_nLL_df %>%
                     dplyr::group_by(prof_val, type) %>%
                     dplyr::summarize(value = sum(value, na.rm = TRUE)),
                   FishAge_nLL_df %>%
                     dplyr::group_by(prof_val, type) %>%
                     dplyr::summarize(value = sum(value, na.rm = TRUE)),
                   FishAgeComps_discard_nLL_df %>%
                     dplyr::group_by(prof_val, type) %>%
                     dplyr::summarize(value = sum(value, na.rm = TRUE)),
                   SrvAge_nLL_df %>%
                     dplyr::group_by(prof_val, type) %>%
                     dplyr::summarize(value = sum(value, na.rm = TRUE)),
                   FishLen_nLL_df %>%
                     dplyr::group_by(prof_val, type) %>%
                     dplyr::summarize(value = sum(value, na.rm = TRUE)),
                   FishLenComps_discard_nLL_df %>%
                     dplyr::group_by(prof_val, type) %>%
                     dplyr::summarize(value = sum(value, na.rm = TRUE)),
                   SrvLen_nLL_df %>%
                     dplyr::group_by(prof_val, type) %>%
                     dplyr::summarize(value = sum(value, na.rm = TRUE)),
                   FishIdx_nLL_df %>%
                     dplyr::group_by(prof_val, type) %>%
                     dplyr::summarize(value = sum(value, na.rm = TRUE)),
                   SrvIdx_nLL_df %>%
                     dplyr::group_by(prof_val, type) %>%
                     dplyr::summarize(value = sum(value, na.rm = TRUE)),
                   fish_q_nLL_df,
                   srv_q_nLL_df,
                   Catch_pop_nLL_df   %>% dplyr::group_by(prof_val, type) %>% dplyr::summarize(value = sum(value, na.rm = TRUE)),
                   Discard_pop_nLL_df   %>% dplyr::group_by(prof_val, type) %>% dplyr::summarize(value = sum(value, na.rm = TRUE)),
                   FishIdx_pop_nLL_df %>% dplyr::group_by(prof_val, type) %>% dplyr::summarize(value = sum(value, na.rm = TRUE)),
                   SrvIdx_pop_nLL_df  %>% dplyr::group_by(prof_val, type) %>% dplyr::summarize(value = sum(value, na.rm = TRUE)),
                   FishAge_pop_nLL_df %>% dplyr::group_by(prof_val, type) %>% dplyr::summarize(value = sum(value, na.rm = TRUE)),
                   FishLen_pop_nLL_df %>% dplyr::group_by(prof_val, type) %>% dplyr::summarize(value = sum(value, na.rm = TRUE)),
                   FishAge_discard_pop_nLL_df %>% dplyr::group_by(prof_val, type) %>% dplyr::summarize(value = sum(value, na.rm = TRUE)),
                   FishLen_discard_pop_nLL_df %>% dplyr::group_by(prof_val, type) %>% dplyr::summarize(value = sum(value, na.rm = TRUE)),
                   SrvAge_pop_nLL_df  %>% dplyr::group_by(prof_val, type) %>% dplyr::summarize(value = sum(value, na.rm = TRUE)),
                   SrvLen_pop_nLL_df  %>% dplyr::group_by(prof_val, type) %>% dplyr::summarize(value = sum(value, na.rm = TRUE))
  )

  profile_list <- list(
    jnLL_df = jnLL_df,
    laplace_nLL_df = laplace_nLL_df,
    rec_nLL_df = rec_nLL_df,
    M_nLL_df = M_nLL_df,
    sel_nLL_df = sel_nLL_df,
    srv_sel_block_nLL_df = srv_sel_block_nLL_df,
    srv_q_block_nLL_df = srv_q_block_nLL_df,
    fish_sel_block_nLL_df = fish_sel_block_nLL_df,
    fish_q_block_nLL_df = fish_q_block_nLL_df,
    rec_prop_nLL_df = rec_prop_nLL_df,
    Movement_nLL_df = Movement_nLL_df,
    h_nLL_df = h_nLL_df,
    NAA_state_nLL_df = NAA_state_nLL_df,
    R0_nLL_df = R0_nLL_df,
    TagRep_nLL_df = TagRep_nLL_df,
    Fmort_nLL_df = Fmort_nLL_df,
    dmr_nLL_df = dmr_nLL_df,
    Catch_nLL_df = Catch_nLL_df,
    CatchAA_nLL_df = CatchAA_nLL,
    DiscardAA_nLL_df = DiscardAA_nLL,
    SrvIdxAA_nLL_df = SrvIdxAA_nLL,
    CatchAA_pop_nLL_df = CatchAA_pop_nLL,
    DiscardAA_pop_nLL_df = DiscardAA_pop_nLL,
    SrvIdxAA_pop_nLL_df = SrvIdxAA_pop_nLL,
    Discard_nLL_df = Discard_nLL_df,
    conv_fish_tag_nLL_df = conv_fish_tag_nLL_df,
    FishAge_nLL_df = FishAge_nLL_df,
    FishAgeComps_discard_nLL_df = FishAgeComps_discard_nLL_df,
    SrvAge_nLL_df = SrvAge_nLL_df,
    FishLen_nLL_df = FishLen_nLL_df,
    FishLenComps_discard_nLL_df = FishLenComps_discard_nLL_df,
    SrvLen_nLL_df = SrvLen_nLL_df,
    FishIdx_nLL_df = FishIdx_nLL_df,
    SrvIdx_nLL_df = SrvIdx_nLL_df,
    agg_nLL = agg_nLL,
    fish_q_nLL_df    = fish_q_nLL_df,
    srv_q_nLL_df     = srv_q_nLL_df,
    Catch_pop_nLL_df   = Catch_pop_nLL_df,
    Discard_pop_nLL_df   = Discard_pop_nLL_df,
    FishIdx_pop_nLL_df = FishIdx_pop_nLL_df,
    SrvIdx_pop_nLL_df  = SrvIdx_pop_nLL_df,
    FishAge_pop_nLL_df = FishAge_pop_nLL_df,
    FishLen_pop_nLL_df = FishLen_pop_nLL_df,
    FishAge_discard_pop_nLL_df = FishAge_discard_pop_nLL_df,
    FishLen_discard_pop_nLL_df = FishLen_discard_pop_nLL_df,
    SrvAge_pop_nLL_df  = SrvAge_pop_nLL_df,
    SrvLen_pop_nLL_df  = SrvLen_pop_nLL_df
  )

  return(profile_list)
}
