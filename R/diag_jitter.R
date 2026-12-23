# Stage 3 of 3: post fit
#
# Jitter analysis. Refits from perturbed starting values to check the optimizer is finding the same
# minimum.

#' Draw jittered starting values for one jitter iteration
#'
#' Helper function used within \code{\link{do_jitter}}. Adds normal noise to the starting
#' values and returns the fixed and random effects separately, since \code{nlminb()} only
#' sees the fixed effects and the random effects have to be written into
#' \code{obj$env$last.par} by the caller.
#'
#' @param obj RTMB model object from \code{\link[RTMB]{MakeADFun}}.
#' @param par_vec Starting values, either the fixed-effect vector (\code{length(obj$par)})
#'   or the joint fixed and random vector (\code{length(obj$env$par)}). \code{NULL} uses
#'   the model's own start.
#' @param sd Standard deviation of the additive normal draws.
#' @param jitter_random Whether the random effects are jittered as well.
#'
#' @return A list with \code{fixed} (jittered fixed effects), \code{random} (random-effect
#'   starting values in \code{obj$env$random} order, jittered only when
#'   \code{jitter_random = TRUE} and empty when there are no random effects), and
#'   \code{joint} (both combined in \code{obj$env$par} order).
#' @keywords internal
#' @importFrom stats rnorm
jitter_start_values <- function(obj, par_vec, sd, jitter_random) {

  n_fixed <- length(obj$par)
  n_joint <- length(obj$env$par)
  rand_idx <- obj$env$random # NULL when the model has no random effects

  # a joint vector splits on the random indices; a fixed-length one leaves the
  # random effects at whatever start the model was built with
  if(is.null(par_vec)) {
    fixed_start <- obj$par
    rand_start <- if(is.null(rand_idx)) numeric(0) else obj$env$par[rand_idx]
  } else if(length(par_vec) == n_fixed) {
    fixed_start <- par_vec
    rand_start <- if(is.null(rand_idx)) numeric(0) else obj$env$par[rand_idx]
  } else if(!is.null(rand_idx) && length(par_vec) == n_joint) {
    fixed_start <- par_vec[-rand_idx]
    rand_start <- par_vec[rand_idx]
  } else {
    stop("par_vec has length ", length(par_vec), ", but this model has ", n_fixed,
         " fixed effects",
         if(is.null(rand_idx)) "" else paste0(" and ", n_joint, " joint fixed and random values"),
         ". Pass a vector of one of those lengths.")
  }

  fixed <- fixed_start + stats::rnorm(length(fixed_start), 0, sd)

  # the random effects are integrated out, so these only move the starting point of
  # the inner solve; they are returned jittered or not so the caller always seeds them
  if(is.null(rand_idx)) {
    random <- numeric(0)
  } else if(isTRUE(jitter_random)) {
    random <- rand_start + stats::rnorm(length(rand_start), 0, sd)
  } else {
    random <- rand_start
  }

  # the whole start in tape order, so passing it back as par_vec with sd = 0 reruns this draw
  joint <- obj$env$par # keeps the parameter names
  if(is.null(rand_idx)) {
    joint[] <- fixed
  } else {
    joint[-rand_idx] <- fixed
    joint[rand_idx] <- random
  }

  return(list(fixed = fixed, random = random, joint = joint))

} # end function

#' Run a jitter analysis
#'
#' Refits the model from starting values perturbed with additive normal noise, to check
#' whether the optimizer converges to the same minimum. For each jitter, the model is fit
#' with \code{stats::nlminb()} (followed by optional Newton steps), and spawning stock
#' biomass, recruitment and convergence diagnostics are recorded. Jitters can be run in
#' sequence or in parallel.
#'
#' @param data List of data inputs used for the RTMB model.
#' @param parameters Parameter list used for the RTMB model.
#' @param mapping List of parameter mappings used for the RTMB model.
#' @param random Character vector of random effects (default = \code{NULL}).
#' @param sd Standard deviation of the additive normal jitter (required).
#' @param n_jitter Number of jitters to do (required).
#' @param n_newton_loops Number of Newton steps taken after \code{nlminb()}
#'   (default = \code{0}).
#' @param do_par Whether to run the jitters in parallel, \code{TRUE} or \code{FALSE}
#'   (required).
#' @param n_cores Number of cores to use (required when \code{do_par = TRUE}).
#' @param par_vec Starting values to jitter around (default = \code{NULL}, the model's own
#'   start). Either the fixed-effect vector (\code{length(obj$par)}, such as
#'   \code{fit$optim$par}) or the joint fixed and random vector
#'   (\code{length(obj$env$par)}, such as \code{fit$env$last.par.best}). If the MLE is
#'   supplied, the jitter is initialized at the MLE.
#' @param jitter_random Whether the random effects are jittered as well
#'   (default = \code{FALSE}). The random effects only set the starting point of the inner
#'   Laplace solve, which otherwise starts from the random effects in \code{par_vec} (or
#'   the model's own start).
#' @param return_start_values Whether to also return the starting values of each jitter
#'   (default = \code{FALSE}).
#'
#' @return A data frame of spawning stock biomass and recruitment from each jitter, with
#'   columns:
#'   \itemize{
#'     \item \code{Pop}, \code{Region}, \code{Year}: Population, region and year index
#'     \item \code{value}: Estimated value
#'     \item \code{Type}: \code{"SSB"} or \code{"Recruitment"}
#'     \item \code{jitter}: Jitter index
#'     \item \code{Hessian}: Whether the Hessian is positive definite
#'     \item \code{jnLL}: Objective that was minimized (the marginal negative
#'       log-likelihood when there are random effects)
#'     \item \code{Max_Gradient}: Maximum absolute gradient of the fixed effects
#'   }
#'   When \code{return_start_values = TRUE}, a list with:
#'   \describe{
#'     \item{\code{jitter_df}}{The data frame above.}
#'     \item{\code{start_values}}{Matrix of starting values, with one row per jitter and
#'       one column per element of the joint parameter vector (\code{obj$env$par}).
#'       Passing row \code{i} back as \code{par_vec} with \code{sd = 0} and
#'       \code{n_jitter = 1} repeats jitter \code{i}.}
#'   }
#'
#' @import RTMB
#' @import future
#' @import future.apply
#' @import progressr
#' @import dplyr
#' @importFrom reshape2 melt
#' @importFrom stats rnorm nlminb optimHess
#'
#' @family Model Diagnostics
#' @export do_jitter
do_jitter <- function(data,
                      parameters,
                      mapping,
                      random = NULL,
                      sd,
                      n_jitter,
                      n_newton_loops = 0,
                      do_par,
                      n_cores,
                      par_vec = NULL,
                      jitter_random = FALSE,
                      return_start_values = FALSE
                      ) {

  jitter_all <- data.frame()

  # which prior rows add a jacobian under prior_jacobian = 1, as fit_model reads them from the map
  data$prior_jacobian_rows <- get_prior_jacobian_rows(data, parameters, mapping)

  obj <- RTMB::MakeADFun(
    cmb(SPoRC_rtmb, data),
    parameters = parameters,
    map = mapping,
    random = random,
    silent = TRUE
  )

  if(do_par == FALSE) {

    par_start <- obj$env$par # the model's own start, before any iteration moves the tape
    start_values <- matrix(NA, n_jitter, length(par_start), dimnames = list(NULL, names(par_start))) # jitter by joint par

    for(i in 1:n_jitter) {

      # one tape serves every iteration, so reset it to the model start each time. a stale value.best
      # would make a later fit report the earlier one's numbers
      obj$env$last.par <- par_start
      obj$env$last.par.best <- par_start
      obj$env$value.best <- Inf

      # jitter starting values (additive normal draws)
      jit <- jitter_start_values(obj = obj, par_vec = par_vec, sd = sd, jitter_random = jitter_random)
      start_values[i, ] <- jit$joint # record where this run starts

      # the inner Laplace solve starts from last.par, so the random start goes there,
      # whether it came from par_vec, the model's own start, or a draw around either
      if(length(jit$random) > 0) {
        obj$env$last.par[obj$env$random] <- jit$random
        obj$env$last.par.best[obj$env$random] <- jit$random
      }

      # Now, optimize the function
      optim <- stats::nlminb(jit$fixed,
                             obj$fn,
                             obj$gr,
                             control = list(iter.max = 1e5, eval.max = 1e5, rel.tol = 1e-15))

      # newton steps
      tryCatch(
        expr =
                 for(j in seq_len(n_newton_loops)) { # 1:0 would run two steps when asked for none
                   grad = as.numeric(obj$gr(optim$par))
                   h = optimHess(optim$par, fn = obj$fn, gr = obj$gr)
                   optim$par = optim$par - solve(h,grad)
                   optim$objective = as.numeric(obj$fn(optim$par))
                 },
        error = function(e) {e},
        warning = function(w) {w}
      )

      obj$rep <- obj$report(obj$env$last.par.best) # Get report
      # with random effects the fit minimizes the marginal, not jnLL at the random effect mode
      marginal_nLL <- if(is.null(random)) obj$rep$jnLL else as.numeric(obj$env$value.best)
      obj$sd_rep <- RTMB::sdreport(obj) # Get sd report

      # put jitter results into a dataframe
      jitter_ts_df <- reshape2::melt(obj$rep$SSB) %>%
        dplyr::rename(Pop = Var1, Region = Var2, Year = Var3) %>%
        dplyr::mutate(Type = 'SSB') %>%
        dplyr::bind_rows(reshape2::melt(obj$rep$Rec) %>%
                           dplyr::rename(Pop = Var1, Region = Var2, Year = Var3) %>%
                           dplyr::mutate(Type = 'Recruitment')) %>%
        dplyr::mutate(jitter = i,
                      Hessian = obj$sd_rep$pdHess,
                      jnLL = marginal_nLL,
                      Max_Gradient = max(abs(obj$sd_rep$gradient.fixed)))

      jitter_all <- rbind(jitter_all, jitter_ts_df) # bind dataframes

    } # end i loop
  } # don't parrallelize

  if(do_par == TRUE) {

    future::plan(future::multisession, workers = n_cores) # set up cores

    progressr::with_progress({

      p <- progressr::progressor(along = 1:n_jitter) # progress bar

      jitter_results <- future.apply::future_lapply(1:n_jitter, function(i) {

        # make obj
        obj <- RTMB::MakeADFun(
          cmb(SPoRC_rtmb, data),
          parameters = parameters,
          map = mapping,
          random = random,
          silent = TRUE
        )

        # Jitter starting values
        jit <- jitter_start_values(obj = obj, par_vec = par_vec, sd = sd, jitter_random = jitter_random)

        # the inner Laplace solve starts from last.par, so the random draws go there
        if(length(jit$random) > 0) {
          obj$env$last.par[obj$env$random] <- jit$random
          obj$env$last.par.best[obj$env$random] <- jit$random
        }

        # Optimize function
        optim <- stats::nlminb(jit$fixed,
                               obj$fn,
                               obj$gr,
                               control = list(iter.max = 1e5, eval.max = 1e5, rel.tol = 1e-15))

        # Newton steps
        tryCatch({
          for(j in seq_len(n_newton_loops)) { # 1:0 would run two steps when asked for none
            grad <- as.numeric(obj$gr(optim$par))
            h <- optimHess(optim$par, fn = obj$fn, gr = obj$gr)
            optim$par <- optim$par - solve(h, grad)
            optim$objective <- as.numeric(obj$fn(optim$par))
          } # end j loop
        }, error = function(e) e, warning = function(w) w)

        # get reports
        obj$rep <- obj$report(obj$env$last.par.best)
        # with random effects the fit minimizes the marginal, not jnLL at the random effect mode
        marginal_nLL <- if(is.null(random)) obj$rep$jnLL else as.numeric(obj$env$value.best)
        obj$sd_rep <- RTMB::sdreport(obj)

        # put jitter results into a dataframe
        jitter_ts_df <- reshape2::melt(obj$rep$SSB) %>%
          dplyr::rename(Pop = Var1, Region = Var2, Year = Var3) %>%
          dplyr::mutate(Type = 'SSB') %>%
          dplyr::bind_rows(reshape2::melt(obj$rep$Rec) %>%
                             dplyr::rename(Pop = Var1, Region = Var2, Year = Var3) %>%
                             dplyr::mutate(Type = 'Recruitment')) %>%
          dplyr::mutate(jitter = i,
                        Hessian = obj$sd_rep$pdHess,
                        jnLL = marginal_nLL,
                        Max_Gradient = max(abs(obj$sd_rep$gradient.fixed)))

        p() # update progress

        list(df = jitter_ts_df, start = jit$joint)

      }, future.seed = TRUE)

      future::plan(future::sequential)  # Reset

    })

    # collate results
    start_values <- matrix(NA, n_jitter, length(obj$env$par), dimnames = list(NULL, names(obj$env$par))) # jitter by joint par
    for(i in 1:n_jitter) {
      jitter_all <- rbind(jitter_all, jitter_results[[i]]$df) # bind dataframes
      start_values[i, ] <- jitter_results[[i]]$start # where run i started
    } # end i loop

  } # end dor par

  # return starting values
  if(return_start_values) {
    return(list(
      jitter_df    = jitter_all,
      start_values = start_values
    ))
  } else {
    return(jitter_all)
  }

} # end function
