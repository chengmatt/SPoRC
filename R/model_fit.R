# Stage 2 of 3: objective function
#
# Wraps RTMB::MakeADFun around SPoRC_rtmb, optimizes with nlminb plus Newton refinement, and
# returns the fitted object every post fit routine reads. cmb curries the data list in.

#' Fit a SPoRC RTMB model
#'
#' Builds the RTMB model with \code{RTMB::MakeADFun}, optimizes it with
#' \code{stats::nlminb}, and then takes Newton steps to bring the gradients down. The
#' model report is evaluated at the best parameter vector (\code{obj$env$last.par.best})
#' and attached to the returned object.
#'
#' When a projection is set up with \code{\link{Setup_Mod_Projection}}, the model is first
#' fit with the projection turned off, since the projection adds nothing to the
#' likelihood, and is then rebuilt at the estimates with the projection turned on. This
#' way, any harvest control rule or catch cap in the projection is evaluated at the
#' estimated stock rather than the starting values, and \code{do_sdrep = TRUE} also gives
#' standard errors for the projected quantities.
#'
#' @param data Data list from the \code{Setup_Mod_*} functions (\code{input_list$data}).
#' @param parameters Parameter list of starting values (\code{input_list$par}).
#' @param mapping Mapping list of the parameters that are fixed or shared
#'   (\code{input_list$map}).
#' @param random Names of the parameters integrated out as random effects
#'   (default = \code{NULL}, a fixed effects model).
#' @param newton_loops Number of Newton steps taken after \code{nlminb} to bring the
#'   gradients down (default = \code{3}). A step that would raise the largest absolute
#'   gradient is not taken and the steps stop there. If a step fails, or the Hessian is
#'   not finite (generally in a model that has not converged), the steps also stop without
#'   a message, and the solution before that step is kept.
#' @param newton_hessian How the Hessian for each Newton step is computed
#'   (default = \code{"exact"}):
#'   \itemize{
#'     \item \code{"exact"}: From the model's tape (\code{obj$he})
#'     \item \code{"diff"}: From \code{\link[stats]{optimHess}}, which differences the
#'       exact gradient twice for each parameter. Slower for most models, but needs little
#'       more memory than the fit, so it is for models whose exact Hessian does not fit in
#'       memory
#'   }
#'   With \code{random} set there is no exact Hessian, and \code{optimHess} is used for
#'   either.
#' @param silent Whether RTMB and optimizer output is suppressed (default = \code{FALSE}).
#' @param do_optim Whether the model is optimized (default = \code{TRUE}). If
#'   \code{FALSE}, the model is built and returned at the starting values without
#'   \code{nlminb} or Newton steps.
#' @param nlminb_control List of controls passed to \code{stats::nlminb}
#'   (default = \code{list(iter.max = 1e5, eval.max = 1e5, rel.tol = 1e-12)}).
#' @param lower Lower bounds for the estimated parameters (\code{obj$par}, after mapping
#'   and without the random effects), passed to \code{nlminb} and used to bound each
#'   Newton step (default = \code{NULL}, no lower bounds).
#' @param upper Upper bounds for the estimated parameters, passed to \code{nlminb} and
#'   used to bound each Newton step (default = \code{NULL}, no upper bounds).
#' @param model Model function of the form \code{function(pars, data)}
#'   (default = \code{\link{SPoRC_rtmb}}). Other RTMB models can be fit with the same
#'   optimization and Newton steps. A \code{data} list without the dimensions from
#'   \code{\link{Setup_Mod_Dim}} (\code{years}, \code{n_regions}, \code{ages},
#'   \code{lens}, \code{n_sexes}, \code{n_fish_fleets} and \code{n_srv_fleets}) is taken
#'   as such a model, and the SPoRC setup steps (filling in movement and tagging when they
#'   are not set up, and updating the copies of the mapping kept in \code{data}) are
#'   skipped.
#' @param do_sdrep Whether \code{RTMB::sdreport} is run at the estimates and checked with
#'   \code{\link{post_optim_sanity_checks}} (default = \code{FALSE}). Note that
#'   \code{sdreport} differences the gradient for its Hessian, so on a poorly conditioned
#'   fit it can report a Hessian that is not positive definite. Rerunning it as
#'   \code{RTMB::sdreport(obj, hessian.fixed = obj$he())} shows whether this is a real
#'   failure.
#' @param post_optim_sanity_checks_control List of tolerances passed to
#'   \code{\link{post_optim_sanity_checks}} when \code{do_sdrep = TRUE}
#'   (default = \code{list(gradient_tol = 1e-3, se_tol = 100, corr_tol = 0.99)}):
#'   \itemize{
#'     \item \code{gradient_tol}: Largest absolute gradient
#'     \item \code{se_tol}: Largest standard error
#'     \item \code{corr_tol}: Largest absolute correlation between two parameters
#'   }
#'   Tolerances left out take their defaults, and any other name stops with an error. The
#'   checks print their messages whatever \code{silent} is set to.
#' @param tape_config List of settings for how RTMB records the model, passed to
#'   \code{RTMB::TapeConfig()} before it is built (default = \code{NULL}, the session's
#'   settings are left as they are). Each element is a single string, and \code{"NA"}
#'   leaves it as set:
#'   \itemize{
#'     \item \code{vectorize}: \code{"enable"} records arithmetic, math functions, sums
#'       and sparse matrix products once per vector rather than once per element.
#'       \code{"disable"} is RTMB's default
#'     \item \code{atomic}: \code{"enable"} records each matrix product as one operation.
#'       \code{"disable"} records matrix products and multivariate normal densities
#'       element by element (RTMB's default does this for the products only)
#'     \item \code{comparison}: What happens when the model compares two quantities it is
#'       differentiating. \code{"forbid"} (RTMB's default) stops with an error,
#'       \code{"tape"} records the comparison, and \code{"allow"} (for testing only)
#'       decides it once at the starting values
#'   }
#'   Each setting gives the same objective and gradient. With \code{random} set,
#'   \code{vectorize = "enable"} (and \code{atomic = "enable"} when one product spans many
#'   random effects) makes the random effects Hessian dense and each Laplace gradient
#'   several times slower, so a fit should be timed both ways before keeping either.
#' @param tmb_config List of TMB settings passed to \code{TMB::config(..., DLL = "RTMB")}
#'   before the model is built (default = \code{NULL}, the settings are left as they are).
#'   Any name returned by \code{TMB::config(DLL = "RTMB")} is allowed, each a single 0 or
#'   1 (or a count for \code{nthreads}). The ones that change a fit:
#'   \itemize{
#'     \item \code{tmbad.sparse_hessian_compress} (default \code{0}): \code{1} compresses
#'       the sparse random effects Hessian, which uses less memory but can be slower. Only
#'       used when \code{random} is set
#'     \item \code{tmbad.atomic_sparse_log_determinant} (default \code{1}): \code{0}
#'       computes the Laplace log determinant from the plain factorization, which has
#'       second derivatives. \code{\link{Setup_Mod_DSEM}} sets \code{0} itself when a
#'       moderated arrow needs it, and setting \code{1} then gives NaN
#'     \item \code{optimize.instantly} (default \code{1}): \code{0} keeps every recorded
#'       operation in order, which is slower but lets each be traced to the line that
#'       recorded it
#'   }
#'   Both \code{tape_config} and \code{tmb_config} apply to the model builds, Newton steps
#'   and \code{sdreport} within \code{fit_model}, and the previous settings are restored
#'   on exit. Note that \code{\link{do_retrospective}}, \code{\link{do_jitter}} and
#'   \code{\link{do_likelihood_profile}} do not reuse these settings when they refit the
#'   model.
#' @param ... Additional arguments passed to \code{RTMB::MakeADFun}.
#'
#' @return The RTMB \code{MakeADFun} object, of class \code{sporc_fit} (with \code{print},
#'   \code{summary} and \code{plot} methods, see \code{\link{sporc_fit}}), with these
#'   elements added:
#'   \describe{
#'     \item{\code{optim}}{The \code{nlminb} output, with the bounds used (\code{lower},
#'       \code{upper}) and the gradient at the estimates (\code{gradient})}
#'     \item{\code{rep}}{The model report at \code{obj$env$last.par.best}. With
#'       \code{random} set, \code{jnLL} is at the random effects mode, and
#'       \code{marginal_nLL} (the marginal negative log likelihood the fit minimized) and
#'       \code{laplace_nLL} (\code{marginal_nLL} minus \code{jnLL}) are added}
#'     \item{\code{data}, \code{parameters}, \code{mapping}, \code{random}}{The inputs
#'       used to build the model}
#'     \item{\code{provenance}}{Package version and commit that built the fit, see
#'       \code{\link{fit_provenance}}}
#'     \item{\code{hessian}}{Hessian from the last Newton step (\code{NULL} if none was
#'       taken), which can be passed to
#'       \code{RTMB::sdreport(obj, hessian.fixed = obj$hessian)}}
#'     \item{\code{sd_rep}}{The \code{sdreport} (only under \code{do_sdrep = TRUE})}
#'     \item{\code{post_optim_sanity_checks}}{\code{TRUE} if every check passed and
#'       \code{FALSE} otherwise (only under \code{do_sdrep = TRUE})}
#'   }
#'
#' @importFrom stats nlminb optimHess
#' @export fit_model
#' @family Utility
#'
#' @examples
#' \dontrun{
#' obj <- fit_model(data, parameters, mapping, random = NULL, newton_loops = 3)
#' obj$rep$SSB
#' }
fit_model <- function(
  data,
  parameters,
  mapping,
  random = NULL,
  newton_loops = 3,
  newton_hessian = "exact",
  silent = FALSE,
  do_optim = TRUE,
  nlminb_control = list(iter.max = 1e5, eval.max = 1e5, rel.tol = 1e-12),
  lower = NULL,
  upper = NULL,
  model = SPoRC_rtmb,
  do_sdrep = FALSE,
  post_optim_sanity_checks_control = list(gradient_tol = 1e-3, se_tol = 100, corr_tol = 0.99),
  tape_config = NULL,
  tmb_config = NULL,
  ...
) {

  # check the hessian option before fitting
  if(!is.character(newton_hessian) || length(newton_hessian) != 1 || !newton_hessian %in% c("exact", "diff")) stop("newton_hessian must be 'exact' or 'diff'.")

  # check par n map len
  check_par_map_lengths(parameters, mapping)

  # check tape settings before fitting, so a misspelled name or value stops here rather than inside RTMB or TMB
  check_fit_tape_settings(tape_config = tape_config, tmb_config = tmb_config)

  # modifyList below would drop a misspelled tolerance without a word, so stop on it before fitting
  tol_names <- names(post_optim_sanity_checks_control)
  if(is.null(tol_names)) tol_names <- rep("", length(post_optim_sanity_checks_control))
  bad_tol <- setdiff(tol_names, c("gradient_tol", "se_tol", "corr_tol"))
  if(length(bad_tol) > 0) stop("post_optim_sanity_checks_control takes only gradient_tol, se_tol and corr_tol, not: ",
                               paste0("'", bad_tol, "'", collapse = ", "))

  # a data list without the dims Setup_Mod_Dim has always written is a model of the user's own, which has none of the setup fields below
  sporc_data <- all(c("years", "n_regions", "ages", "lens", "n_sexes", "n_fish_fleets", "n_srv_fleets") %in% names(data))

  if(sporc_data) {

    # movement, tagging and the dsem are optional, so figure out what each needs when not set up
    filled <- fill_optional_modules(data, parameters, mapping)
    data <- filled$data
    parameters <- filled$par
    mapping <- filled$map

    # refresh data mapping stuff if mapping declared after setup
    data <- sync_dev_map_data(data, mapping)

    # which prior rows add a jacobian under prior_jacobian = 1, once for each parameter the map leaves estimated
    data$prior_jacobian_rows <- get_prior_jacobian_rows(data, parameters, mapping)

  } # end if sporc_data

  # the projection adds nothing to the likelihood, so the model is fitted without it
  proj_on <- !is.null(data$proj_n_yrs) && data$proj_n_yrs > 0
  data_fit <- data # new data object for fitting only
  if(proj_on) data_fit$proj_n_yrs <- 0 # set projection years to zero here if actually projection since the devs aren't actually fit

  # tape settings are global to the session, so set them for the builds, newton steps and sdreport below and put the old ones back after
  if(!is.null(tape_config)) {
    old_tape_config <- RTMB::TapeConfig() # no arguments reads the current settings
    on.exit(RTMB::TapeConfig(old_tape_config), add = TRUE) # a list as the only argument restores all seven
    do.call(RTMB::TapeConfig, tape_config)
  } # end if tape_config

  if(!is.null(tmb_config)) {
    old_tmb_config <- TMB::config(DLL = "RTMB") # no settings reads the current ones
    on.exit(do.call(TMB::config, c(old_tmb_config, list(DLL = "RTMB"))), add = TRUE)
    do.call(TMB::config, c(tmb_config, list(DLL = "RTMB")))
  } # end if tmb_config

  # make AD model function
  obj <- RTMB::MakeADFun(
    cmb(model, data_fit),
    parameters = parameters,
    map = mapping,
    random = random,
    silent = silent,
    ...
  )

  if(do_optim == TRUE) {

    # set bounds on optimizaiton
    if(is.null(lower)) lower <- rep(-Inf, length(obj$par))
    if(is.null(upper)) upper <- rep(Inf, length(obj$par))

    # Now, optimize the function
    optim <- stats::nlminb(
      obj$par,
      obj$fn,
      obj$gr,
      control = nlminb_control,
      lower = lower,
      upper = upper
    )

    # newton steps
    tryCatch(expr =
               for(i in seq_len(newton_loops)) { # 1:0 would run two steps when asked for none
                 grad = as.numeric(obj$gr(optim$par))

                 # the tape gives the Hessian exactly in one call while optimHess differences the gradient once per parameter
                 if(is.null(random) && newton_hessian == "exact") {
                   hess = as.matrix(obj$he(optim$par)) # analytical hessian from obj
                 } else if(is.null(random)) {
                   hess = stats::optimHess(optim$par, fn = obj$fn, gr = obj$gr, control = list(ndeps = rep(1e-5, length(grad)))) # difference the exact gradient, small steps so weakly informed parameters keep their curvature
                 } else {
                   hess = stats::optimHess(optim$par, fn = obj$fn, gr = obj$gr) # do finite difference if re present
                 } # end if else for hessian source

                 # some second derivatives are undefined where the objective and
                 # gradient still are, showing up as a non-finite Hessian
                 if(!all(is.finite(hess))) break

                 obj$hessian = hess
                 new_par = pmax(lower, pmin(upper, optim$par - solve(hess,grad))) # keep Newton step within bounds
                 if(max(abs(obj$gr(new_par))) >= max(abs(grad))) break # a step that raises the gradient (an indefinite Hessian) is not taken
                 optim$par = new_par
                 optim$objective = as.numeric(obj$fn(optim$par))
               }
             , error = function(e) {e}, warning = function(w) {w})

    # return obj estimate here
    optim$objective = as.numeric(obj$fn(optim$par))

    # gradient at the estimates, so convergence can be read off the fit without the sdreport
    optim$gradient = as.numeric(obj$gr(optim$par))

    # record bounds used alongside optim output
    optim$lower <- lower
    optim$upper <- upper

    # save optim
    obj$optim <- optim

    # with random effects the fit minimizes the marginal, which is jnLL at the random effect mode plus the laplace term
    if(!is.null(random)) marginal_nLL <- as.numeric(obj$env$value.best)
  }

  # make sure to rename if naming got stripped by nlminb
  if(is.null(names(obj$env$last.par.best)) && !is.null(names(obj$par)) && length(obj$env$last.par.best) == length(obj$par)) {
    names(obj$env$last.par.best) <- names(obj$par)
  }

  # RTMB records arithmetic only and an if statement in the an HCR or a cap is decided by R on the plain numbers (ad_value) while
  # recording, so the record keeps the estiamtes bascially held at the starting values / optimized mle values
  if(proj_on) {
    obj_proj <- RTMB::MakeADFun(
      cmb(model, data), # use actual data (fitting + projection options to do the projections)
      parameters = obj$env$parList(),
      map = mapping,
      random = random,
      silent = silent,
      ...
    )
    obj_proj$optim <- obj$optim
    obj_proj$hessian <- obj$hessian # the likelihood's, which the projection leaves as it was
    obj <- obj_proj # replace obj with obj_proj here
  }

  # save report
  obj$rep <- obj$report(obj$env$last.par.best)

  # the report's jnLL is at the random effect mode, so add the marginal and the laplace term
  if(do_optim && !is.null(random)) {
    obj$rep$marginal_nLL <- marginal_nLL # marginal negative log likelihood the fit minimized
    obj$rep$laplace_nLL <- marginal_nLL - obj$rep$jnLL # laplace term, marginal minus jnLL at the mode
  } # end if random effects

  # if doing sdrep
  if(do_sdrep) obj$sd_rep <- RTMB::sdreport(obj)

  # attach inputs used to construct the model for reference
  obj$data <- data
  obj$parameters <- parameters
  obj$mapping <- mapping
  obj$random <- random

  # input the fit with the package build
  obj$provenance <- fit_provenance()

  # check convergence, tolerances left out of the control list take defaults
  if(do_sdrep) {
    check_control <- utils::modifyList(list(gradient_tol = 1e-3, se_tol = 100, corr_tol = 0.99), post_optim_sanity_checks_control)
    obj$post_optim_sanity_checks <- post_optim_sanity_checks(sd_rep = obj$sd_rep, rep = obj$rep,
                                                             gradient_tol = check_control$gradient_tol,
                                                             se_tol = check_control$se_tol,
                                                             corr_tol = check_control$corr_tol
    )
  }

  # class for the methods in utils_s3_methods.R, the fit is still a list
  class(obj) <- c("sporc_fit", class(obj))

  return(obj)

} # end function

#' Combine a model function and a data list for RTMB
#'
#' Returns a function of the parameters alone, \code{function(p) f(p, d)}, which is the
#' form \code{RTMB::MakeADFun} takes.
#'
#' @param f Model function of the form \code{function(pars, data)}, usually
#'   \code{\link{SPoRC_rtmb}}.
#' @param d Data list passed to \code{f} on every call.
#'
#' @return A function of the parameters, \code{function(p)}, equal to \code{f(p, d)}.
#'
#' @keywords internal
cmb <- function(f, d) {
  function(p) f(p, d)
} # end function

#' Check the tape settings passed to fit_model
#'
#' @param tape_config \code{NULL} or a named list of \code{comparison}, \code{atomic} and
#'   \code{vectorize}, as in \code{\link{fit_model}}.
#' @param tmb_config \code{NULL} or a named list of TMB settings, as in
#'   \code{\link{fit_model}}.
#'
#' @return \code{NULL}, invisibly. Stops if a name or value is not allowed.
#'
#' @keywords internal
check_fit_tape_settings <- function(tape_config,
                                    tmb_config) {

  # check RTMB settings
  if(!is.null(tape_config)) {
    if(!is.list(tape_config)) stop("tape_config must be NULL or a named list, such as list(vectorize = 'enable').")

    # number of settings with an allowed name should be all of them
    n_allowed <- sum(names(tape_config) %in% c("comparison", "atomic", "vectorize"))
    if(n_allowed != length(tape_config)) stop("tape_config takes only comparison, atomic and vectorize.")

    # check values
    if(!all(tape_config$comparison %in% c("NA", "forbid", "tape", "allow"))) stop("tape_config$comparison must be one of 'NA', 'forbid', 'tape', 'allow'.")
    if(!all(tape_config$atomic %in% c("NA", "enable", "disable"))) stop("tape_config$atomic must be one of 'NA', 'enable', 'disable'.")
    if(!all(tape_config$vectorize %in% c("NA", "enable", "disable"))) stop("tape_config$vectorize must be one of 'NA', 'enable', 'disable'.")
  } # end if tape_config

  # check TMB settings (TMB ignores a misspelled name without an error)
  if(!is.null(tmb_config)) {
    if(!is.list(tmb_config)) stop("tmb_config must be NULL or a named list, such as list(tmbad.sparse_hessian_compress = 1).")

    tmb_names <- names(TMB::config(DLL = "RTMB")) # all TMB settings
    n_allowed <- sum(names(tmb_config) %in% tmb_names)
    if(n_allowed != length(tmb_config)) stop("tmb_config takes only ", paste(tmb_names, collapse = ", "), ".")

    # check values
    for(i in seq_along(tmb_config)) {
      tmb_value <- tmb_config[[i]]
      if(length(tmb_value) != 1 || is.na(tmb_value) || is.character(tmb_value)) stop("tmb_config$", names(tmb_config)[i], " must be a single number or TRUE/FALSE.")
    } # end i loop
  } # end if tmb_config

  return(invisible(NULL))

} # end function

#' Get the SPoRC version and commit used for a fit
#'
#' The commit comes from the GitHub install, or from the local git repository under
#' \code{devtools::load_all}. It is \code{NA} for any other install.
#'
#' @return Named list: \code{package_version}, \code{commit_sha}, \code{commit_source}
#'   (\code{"github"}, \code{"local_git"} or \code{"unknown"}), \code{r_version},
#'   \code{rtmb_version} and \code{fit_time}.
#'
#' @keywords internal
fit_provenance <- function() {

  commit_sha <- utils::packageDescription("SPoRC")$RemoteSha # only there if installed from GitHub
  commit_source <- "github"

  # not installed from GitHub, so look for a local git repository
  if(is.null(commit_sha)) {
    commit_sha <- NA
    commit_source <- "unknown"
    pkg_dir <- find.package("SPoRC") # the repository itself under load_all

    if(file.exists(file.path(pkg_dir, ".git"))) {
      # NA if git is not installed or fails, so that a finished fit is still returned
      commit_sha <- tryCatch(system2("git", c("-C", shQuote(pkg_dir), "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE),
                             error = function(e) NA, warning = function(w) NA)
      if(!is.na(commit_sha)) commit_source <- "local_git"
    }
  } # end if not from GitHub

  provenance <- list(
    package_version = as.character(utils::packageVersion("SPoRC")),
    commit_sha = commit_sha,
    commit_source = commit_source,
    r_version = R.version.string,
    rtmb_version = as.character(utils::packageVersion("RTMB")),
    fit_time = Sys.time()
  )

  return(provenance)

} # end function
