# Stage 1 of 3: model setup
#
# Links any SPoRC deviation process to covariate time series using dsem arrow lag notation. Holds the
# arrow reader, the table of processes that can be linked, and the setup function itself.
#
# The arrow notation, covariate families and density follow the dsem package by James Thorson
# (Thorson et al. 2024), https://github.com/James-Thorson-NOAA/dsem.

#' Turn TMB's atomic sparse log determinant on or off
#'
#' Helper function used by \code{\link{Setup_Mod_DSEM}}. A moderated arrow puts a random
#' effect in the precision, and TMB's atomic sparse log determinant has no second
#' derivative, so it is turned off for the session when the arrows need it.
#'
#' @param value \code{0} for the plain factorization, \code{1} for TMB's default.
#'
#' @return The previous value, invisibly, or \code{NA} if RTMB does not expose the setting.
#'
#' @keywords internal
set_dsem_logdet_atomic <- function(value) {

  config_symbol <- tryCatch(getNativeSymbolInfo("TMBconfig", PACKAGE = "RTMB"), error = function(e) NULL)

  if(is.null(config_symbol)) {
    warning("This version of RTMB does not expose TMB's settings, so a moderated dsem that needs the determinant will return NaN.")
    return(invisible(NA))
  }

  settings_env <- new.env()
  .Call(config_symbol, settings_env, 1L) # 1 reads the settings into the environment
  settings <- eapply(settings_env, as.integer)
  previous <- settings$tmbad.atomic_sparse_log_determinant

  settings$tmbad.atomic_sparse_log_determinant <- as.integer(value) # the other settings are integers already
  .Call(config_symbol, list2env(settings, new.env()), 2L) # 2 writes them back

  return(invisible(previous))

} # end function

#' Get the map level of every cell of a deviation array
#'
#' Helper function that reads the map of a deviation array as one vector, with \code{NA} at
#' a fixed cell. An array with no map entry has every cell estimated.
#'
#' @param input_list Input list with \code{$par} and \code{$map}.
#' @param par_name Name of the deviation array.
#'
#' @return Integer vector with the map level of each cell, \code{NA} where fixed.
#'
#' @keywords internal
dev_map_levels <- function(input_list,
                           par_name) {

  if(is.null(input_list$map[[par_name]])) return(seq_along(input_list$par[[par_name]])) # no map, so every cell is estimated
  return(as.integer(input_list$map[[par_name]]))

} # end function

#' Order dsem series within a year
#'
#' Helper function that orders the series so that everything a series needs within a year
#' comes before it.
#'
#' @param n_series Number of series.
#' @param edge_from Series each dependency within a year comes from (the same-year paths and
#'   each moderated arrow's moderating series).
#' @param edge_to Series each dependency within a year points to.
#'
#' @return List with \code{order}, \code{NULL} when the dependencies form a loop, and
#'   \code{stuck}, the series left in that loop.
#'
#' @keywords internal
peel_series_order <- function(n_series,
                              edge_from,
                              edge_to) {

  left <- seq_len(n_series) # series still to be ordered
  series_order <- integer(0)

  repeat {
    live <- edge_from %in% left & edge_to %in% left # an edge out of a placed series no longer blocks
    ready <- setdiff(left, edge_to[live]) # nothing left pointing at them
    if(length(ready) == 0 || length(left) == 0) break
    series_order <- c(series_order, ready)
    left <- setdiff(left, ready)
  } # end repeat

  if(length(left) > 0) return(list(order = NULL, stuck = left)) # a loop, so no order exists

  return(list(order = series_order, stuck = integer(0)))

} # end function

#' Read dsem arrow and lag notation
#'
#' Reads arrow lines into the paths, sds and covariances of a dynamic structural equation
#' model (dsem), one arrow per line. The notation is that of the \code{dsem} package
#' (Thorson et al. 2024).
#'
#' @details Each line takes one of three forms:
#' \itemize{
#'   \item \code{"from -> to, lag, name, start"}: A path, where series \code{from} in year
#'     \code{t - lag} affects series \code{to} in year \code{t}
#'   \item \code{"a <-> a, 0, name, start"}: The innovation sd of series \code{a}
#'   \item \code{"a <-> b, 0, name, start"}: A covariance between the innovations of
#'     \code{a} and \code{b}
#' }
#' A name of \code{NA} fixes the arrow at \code{start}, a name used on several arrows is one
#' shared parameter, and a name that is a series makes the arrow moderated by that series. A
#' series with no sd line is given an estimated one. Note that a negative lag reads
#' \code{from} in a later year, so it is meant for axes that are not time, such as ages or
#' length bins.
#'
#' @param dsem_arrows Arrow lines, as a character vector with one arrow per element or a
#'   string with one arrow per line (required). \code{#} starts a comment.
#' @param variables Names of the series the arrows may use (required).
#' @param covs Groups of series whose innovations may covary, each group one string such as
#'   \code{"a, b"} (default = \code{NULL}). A covariance is added for every pair in a group.
#' @param mod_var_logscale Whether a moderated sd or covariance is the exponential of its
#'   moderating series (default = \code{FALSE}, natural scale).
#' @param variance What an sd line means (default = \code{"conditional"}). Options:
#'   \itemize{
#'     \item \code{"conditional"}: The innovation sd, so the spread of a series also
#'       includes what its paths add, \eqn{s / \sqrt{1 - \rho^2}} under a self path
#'       \eqn{\rho}
#'     \item \code{"diagonal"}: The marginal sd of the series, with the innovation sd solved
#'       each year as if the innovations were independent
#'     \item \code{"marginal"}: The marginal sd of the series, keeping the innovation
#'       correlations from the covariance lines, so every cell lands on its sd line exactly
#'   }
#'   The two marginal forms only differ with covariance lines, and are the
#'   \code{constant_variance} settings of the \code{dsem} package. They need stationary
#'   paths, and cannot be used with an sd of zero or a moderated sd.
#'
#' @return A list with:
#'   \describe{
#'     \item{\code{arrows}}{Data frame with one row per arrow: \code{type}, \code{from},
#'       \code{to}, \code{lag}, \code{name}, \code{start}, \code{par}, \code{from_idx},
#'       \code{to_idx} and \code{mod_idx}}
#'     \item{\code{variables}}{Series names}
#'     \item{\code{beta_names}}{Names of the estimated paths and covariances, natural scale}
#'     \item{\code{ln_sd_names}}{Names of the estimated sds, log scale}
#'     \item{\code{mod_var_logscale}}{As given}
#'     \item{\code{series_order}}{Order the series can be drawn in within a year,
#'       \code{NULL} when same-year paths form a loop}
#'     \item{\code{project_k}}{Whether each series has its sd fixed at zero}
#'     \item{\code{variance}}{As given}
#'   }
#'
#' @references Thorson, J. T., Andrews, A. G., Essington, T. E., and Large, S. I. 2024.
#'   Dynamic structural equation models synthesize ecosystem dynamics constrained by
#'   ecological mechanisms. Methods in Ecology and Evolution, 15: 744-755.
#'   \doi{10.1111/2041-210X.14289}
#'
#'   Thorson, J. T. dsem: Dynamic structural equation models. R package.
#'   \url{https://james-thorson-noaa.github.io/dsem/}
#'
#' @export
read_dsem_arrows <- function(dsem_arrows,
                             variables,
                             covs = NULL,
                             mod_var_logscale = FALSE,
                             variance = "conditional") {

  if(!is.character(variance) || length(variance) != 1 || !variance %in% c("conditional", "diagonal", "marginal")) {
    stop("variance should be 'conditional' (an sd line is the innovation sd), or 'diagonal' or 'marginal' ",
         "(an sd line is the marginal sd of its series).")
  }

  # get number of arrows from dsem map
  dsem_arrows <- paste(dsem_arrows, collapse = "\n") # one string with a line per arrow, or one arrow per element
  arrow_lines <- trimws(sub("#.*$", "", strsplit(dsem_arrows, "\n")[[1]]))
  arrow_lines <- arrow_lines[arrow_lines != ""] # drop blank lines
  n_arrows <- length(arrow_lines)
  if(n_arrows == 0) stop("dsem_arrows has no arrows. Please provide a valid map!")

  # setup dataframe for arrow
  arrows <- data.frame(type = character(n_arrows), # path, sd or covarince
                       from = character(n_arrows), # series the arrow comes from
                       to = character(n_arrows), # series the arrow points at
                       lag = integer(n_arrows), # years between from, to
                       name = character(n_arrows), # parameter name, NA when fixed
                       start = numeric(n_arrows)) # fixed value or starting value when estimated

  # fill in arrow dataframe
  for(i in seq_len(n_arrows)) {

    fields <- trimws(strsplit(arrow_lines[i], ",")[[1]]) # split commas
    fields <- c(fields, rep(NA, 4 - length(fields))) # some cleaning up (should only have 4 entires in a given line)
    two_headed <- grepl("<->", fields[1]) # see if there are double headed arrows
    ends <- trimws(strsplit(fields[1], if(two_headed) "<->" else "->")[[1]]) # figure out from, to

    # some checks
    if(length(ends) != 2 || any(ends == "")) {
      stop("Could not read the arrow in '", arrow_lines[i], "'. ",
           "Use 'from -> to, lag, name, start' or 'a <-> a, 0, name, start'.")
    }

    if(!all(ends %in% variables)) {
      stop("'", arrow_lines[i], "' uses a series that is not defined. Series available: ",
           paste(variables, collapse = ", "), ".")
    }

    if(is.na(fields[2]) || is.na(suppressWarnings(as.integer(fields[2])))) {
      stop("'", arrow_lines[i], "' needs an integer lag in years as its second field.")
    }

    # fill in arrow dataframe
    arrows$type[i] <- if(!two_headed) "path" else if(ends[1] == ends[2]) "sd" else "cov"
    arrows$from[i] <- ends[1]
    arrows$to[i] <- ends[2]
    arrows$lag[i] <- as.integer(fields[2])
    arrows$name[i] <- if(is.na(fields[3]) || fields[3] %in% c("", "NA")) NA else fields[3]
    arrows$start[i] <- suppressWarnings(as.numeric(fields[4]))

  } # end i loop

  # fill in covariances if left out of the map, before the variances, which is dsem's order
  for(group in covs) {

    pair_vars <- trimws(strsplit(group, "[ ,]+")[[1]])

    if(!all(pair_vars %in% variables)) {
      stop("covs names a series that is not defined: ", paste(setdiff(pair_vars, variables), collapse = ", "), ".")
    }

    for(i1 in seq_along(pair_vars)) {
      for(i2 in seq_along(pair_vars)) {
        if(i2 <= i1) next
        if(any(arrows$type == "cov" & arrows$from == pair_vars[i1] & arrows$to == pair_vars[i2] & arrows$lag == 0)) next # already in the map
        arrows <- rbind(arrows, data.frame(type = "cov",
                                           from = pair_vars[i1],
                                           to = pair_vars[i2],
                                           lag = 0,
                                           name = paste0("C[", pair_vars[i1], ",", pair_vars[i2], "]"),
                                           start = NA))
      } # end i2 loop
    } # end i1 loop
  } # end group loop

  # fill in variances if not provided, so every series has an sd line
  for(series in setdiff(variables, arrows$to[arrows$type == "sd"])) {
    arrows <- rbind(arrows, data.frame(type = "sd",
                                       from = series,
                                       to = series,
                                       lag = 0,
                                       name = paste0("V[", series, "]"),
                                       start = NA))
  } # end series loop

  # more checks on valid notation
  if(any(abs(arrows$lag) >= 1 & arrows$type != "path")) {
    stop("Two-headed arrows (sds and covariances) cannot be lagged. Give them a lag of 0.")
  }

  if(any(arrows$type == "path" & arrows$lag == 0 & arrows$from == arrows$to)) {
    stop("A series cannot affect itself in the same year. Use a lag of 1 or more for an ",
         "autoregressive path, for example 'env -> env, 1, rho_env'.")
  }

  if(any(is.na(arrows$name) & is.na(arrows$start))) {
    stop("A fixed arrow (name NA) needs a value in its fourth field, for example ",
         "'rec -> rec, 1, NA, 1' for a random walk.")
  }

  if(anyDuplicated(paste(arrows$type, arrows$from, arrows$to, arrows$lag))) {
    stop("The same arrow is given twice. Give each from, to and lag combination one line.")
  }

  if(anyDuplicated(arrows$to[arrows$type == "sd"]) || !setequal(arrows$to[arrows$type == "sd"], variables)) {
    stop("Give every series exactly one sd line ('a <-> a, 0, name, start'). Series: ",
         paste(variables, collapse = ", "), ".")
  }

  if(any(arrows$type == "sd" & is.na(arrows$name) & !(arrows$start >= 0))) stop("A fixed sd cannot be negative.")

  # figure out arrow indexing stuff inside path matrix
  arrows$from_idx <- match(arrows$from, variables) # column of the from series
  arrows$to_idx <- match(arrows$to, variables) # column of the to series
  arrows$mod_idx <- match(arrows$name, variables, nomatch = 0) # match arrow name to a variable for a moderating / latent var

  # setup moderating var stuff using Kahn's algorithim
  same_yr <- arrows$type == "path" & arrows$lag == 0 # find arrows that impact same year
  moderated <- arrows$mod_idx > 0

  # ordering to make sure things happen in a coherent order... (e.g., env before recruitment, moderating var, then recruitment)
  path_peel <- peel_series_order(length(variables), arrows$from_idx[same_yr], arrows$to_idx[same_yr]) # same-year paths on their own
  full_peel <- peel_series_order(length(variables),
                                 c(arrows$from_idx[same_yr], arrows$mod_idx[moderated]),
                                 c(arrows$to_idx[same_yr], arrows$to_idx[moderated])) # and the moderating edges
  series_order <- full_peel$order # NULL under a same-year loop, which dgmrf handles but the draw cannot

  # refuse a moderating series that reads a value the arrow it moderates sets in the same year
  if(is.null(series_order) && !is.null(path_peel$order)) {
    stop("A moderating series reads a value that the arrow it moderates sets in the same year, through: ",
         paste(variables[full_peel$stuck], collapse = ", "), ".")
  }

  # check par naming stuff
  est_sd <- !is.na(arrows$name) & arrows$mod_idx == 0 & arrows$type == "sd"
  est_beta <- !is.na(arrows$name) & arrows$mod_idx == 0 & arrows$type != "sd"

  if(any(arrows$name[est_sd] %in% arrows$name[est_beta])) {
    stop("A parameter name is used for both an sd and a path or covariance. sds are estimated ",
         "on the log scale, so give them their own names.")
  }

  # figure out parameter indexing stuff (par is 0 if fixed or moderated)
  beta_names <- unique(arrows$name[est_beta])
  ln_sd_names <- unique(arrows$name[est_sd])
  arrows$par <- 0
  arrows$par[est_beta] <- match(arrows$name[est_beta], beta_names)
  arrows$par[est_sd] <- match(arrows$name[est_sd], ln_sd_names)

  # a series with an sd of zero has no process error, so the arrows alone set its value
  project_k <- logical(length(variables))
  zero_sd <- arrows$type == "sd" & arrows$par == 0 & arrows$mod_idx == 0 & arrows$start == 0
  project_k[arrows$to_idx[zero_sd]] <- TRUE

  if(any(project_k)) {

    # a series with no process error has nothing to covary, so a covariance arrow onto one is refused
    cov_on_project <- arrows$type == "cov" & (project_k[arrows$from_idx] | project_k[arrows$to_idx])

    if(any(cov_on_project)) {
      stop("A covariance arrow reaches a series with an sd of zero, which has no innovation to ",
           "covary: ", paste(unique(paste(arrows$from[cov_on_project], "<->", arrows$to[cov_on_project])),
                             collapse = ", "), ".")
    }
    no_path_in <- setdiff(which(project_k), arrows$to_idx[arrows$type == "path"])

    if(length(no_path_in) > 0) {
      stop("These series have an sd of zero and no path into them, so nothing sets their value: ",
           paste(variables[no_path_in], collapse = ", "), ".")
    }

    # a series with no process error cannot also set the coefficient on an arrow
    mod_project <- unique(arrows$mod_idx[arrows$mod_idx > 0])
    mod_project <- mod_project[project_k[mod_project]]

    if(length(mod_project) > 0) {
      stop("These series have an sd of zero and also set the coefficient on an arrow: ",
           paste(variables[mod_project], collapse = ", "), ". Give them an sd, or name the arrow after a ",
           "series that has one.")
    }

  } # end if any series is solved out

  # the marginal and diagonal forms make each sd line a whole series' sd, which needs one number
  if(variance != "conditional") {

    if(any(project_k)) {
      stop("variance = '", variance, "' makes each sd line the marginal sd of its series, and a series ",
           "with an sd of zero has no variance to solve for. Give every series an sd, or use ",
           "variance = 'conditional'.")
    }

    if(any(arrows$mod_idx > 0 & arrows$type != "path")) {
      stop("variance = '", variance, "' needs one number per sd line, and a moderated sd changes ",
           "year by year. Use variance = 'conditional' with a moderated sd.")
    }

  } # end if an sd line is a marginal sd

  # return stuff
  return(list(arrows = arrows,
              variables = variables,
              beta_names = beta_names,
              ln_sd_names = ln_sd_names,
              mod_var_logscale = mod_var_logscale,
              series_order = series_order,
              project_k = project_k,
              variance = variance))

} # end function

#' Get the grid cells each dsem arrow lands on
#'
#' Helper function that places each arrow in \eqn{I - B} and \eqn{\Gamma}. Cells of the year
#' by series grid are numbered series by series, with years within a series, and a path from
#' series \code{j} to series \code{k} at lag \code{L} fills row \code{(t, k)} and column
#' \code{(t - L, j)} of \eqn{B} for every year \code{t > L}.
#'
#' @param dsem_model Output of \code{\link{read_dsem_arrows}}.
#' @param n_grid_yrs Number of years in the grid.
#'
#' @return A list with:
#'   \describe{
#'     \item{\code{n_cells}, \code{n_grid_yrs}}{Grid size}
#'     \item{\code{IminusB}, \code{Gamma}}{For each matrix, a numbered sparse template
#'       (\code{m}), the entry filling each stored value (\code{slot_entry}), the arrow
#'       behind each entry (\code{entry_arrow}, \code{0} for the diagonal of \eqn{I - B}),
#'       and the row, column and year of each entry (\code{entry_row}, \code{entry_col},
#'       \code{entry_yr})}
#'     \item{\code{has_cov}, \code{has_mod}, \code{has_lead}}{Whether any arrow is a
#'       covariance, is moderated, or has a negative lag}
#'     \item{\code{det_is_one}}{Whether the cells can be ordered so that everything an arrow
#'       comes from is set before what it points to}
#'     \item{\code{project_k}, \code{obs_idx}, \code{unobs_idx}}{Cells of the series with an
#'       sd of zero, and the split of cells into those that keep their innovation and those
#'       that are solved}
#'     \item{\code{solve_uu_identity}, \code{solve_has_ou}}{Whether no path runs between two
#'       solved cells, and whether any path runs from a solved cell into one that keeps its
#'       innovation, read by \code{\link{get_dsem_solve_mat}} and
#'       \code{\link{get_dsem_Q_oo}}}
#'     \item{\code{needs_dense_logdet}}{Whether a random effect enters the precision}
#'   }
#'
#' @keywords internal
get_dsem_cells <- function(dsem_model,
                           n_grid_yrs) {

  # get dsem stuff
  arrows <- dsem_model$arrows
  n_cells <- n_grid_yrs * length(dsem_model$variables)

  # I - B starts from its diagonal of ones, entries of Gamma are all arrows
  path_row <- path_col <- path_arrow <- integer(0)
  gamma_row <- gamma_col <- gamma_arrow <- integer(0)

  # set up path matrices
  for(i in seq_len(nrow(arrows))) {

    if(abs(arrows$lag[i]) >= n_grid_yrs) next # the lag reaches past the grid, so the arrow lands nowhere

    # figure out where to put path coefficients
    to_yrs <- if(arrows$lag[i] >= 0) (arrows$lag[i] + 1):n_grid_yrs else 1:(n_grid_yrs + arrows$lag[i]) # to years
    rows <- (arrows$to_idx[i] - 1) * n_grid_yrs + to_yrs # to cells
    cols <- (arrows$from_idx[i] - 1) * n_grid_yrs + to_yrs - arrows$lag[i] # from cells

    if(arrows$type[i] == "path") {
      path_row <- c(path_row, rows)
      path_col <- c(path_col, cols)
      path_arrow <- c(path_arrow, rep(i, length(rows)))
    } else { # not a path coefficient
      gamma_row <- c(gamma_row, rows)
      gamma_col <- c(gamma_col, cols)
      gamma_arrow <- c(gamma_arrow, rep(i, length(rows)))
    } # end if path or two-headed

  } # end i loop

  # setup matrices for dsem to overwrite in the AD tape
  IminusB_entry_row <- c(1:n_cells, path_row) # fill in 1:n_cells b/c I - B

  # get path matrix (labels where coefficients will go in tape)
  IminusB_m <- Matrix::sparseMatrix(i = IminusB_entry_row,
                                    j = c(1:n_cells, path_col),
                                    x = seq_along(IminusB_entry_row),
                                    dims = c(n_cells, n_cells))

  # get sd and covariance matrix (labels where coefficients will go in tape)
  Gamma_m <- Matrix::sparseMatrix(i = gamma_row,
                                  j = gamma_col,
                                  x = seq_along(gamma_row),
                                  dims = c(n_cells, n_cells))

  # figure out if we can fill grid one cell at a time
  left <- seq_len(n_cells)
  repeat {
    live <- path_col %in% left & path_row %in% left
    ready <- setdiff(left, path_row[live])
    if(length(ready) == 0 || length(left) == 0) break
    left <- setdiff(left, ready)
  } # end repeat

  det_is_one <- length(left) == 0 # det(I-B) = 1 implies there is an ordering that allows 1 cell at a time
  has_lead <- any(arrows$lag < 0)
  has_cov <- any(arrows$type == "cov")
  IminusB_entry_yr <- (IminusB_entry_row - 1) %% n_grid_yrs + 1 # year of each cell, which a moderated arrow needs
  gamma_entry_yr <- (gamma_row - 1) %% n_grid_yrs + 1

  # the density covers the series that keep their process error, which is all of them when none
  # is solved out
  project_cell <- rep(dsem_model$project_k, each = n_grid_yrs)
  unobs_idx <- which(project_cell)
  obs_idx <- which(!project_cell)

  # a fixed time-series can often be costly since solving a dense amtrix ... figure out which parts are fixed and solve another way
  solve_uu_identity <- !any(path_row %in% unobs_idx & path_col %in% unobs_idx)
  solve_has_ou <- any(path_row %in% obs_idx & path_col %in% unobs_idx)

  # a moderated arrow puts a random effect in the precision, and TMB's atomic sparse log determinant
  # has no second derivative
  needs_dense_logdet <- any(arrows$mod_idx > 0)

  # where each matrix's entries sit, for the objective to fill in
  IminusB <- list(m = IminusB_m,
                  slot_entry = as.integer(IminusB_m@x),
                  entry_arrow = c(rep(0, n_cells), path_arrow), # 0 marks the diagonal of I - B
                  entry_row = IminusB_entry_row,
                  entry_col = c(1:n_cells, path_col),
                  entry_yr = IminusB_entry_yr)

  Gamma <- list(m = Gamma_m,
                slot_entry = as.integer(Gamma_m@x),
                entry_arrow = gamma_arrow,
                entry_row = gamma_row,
                entry_col = gamma_col,
                entry_yr = gamma_entry_yr)

  return(list(n_cells = n_cells,
              n_grid_yrs = n_grid_yrs,
              IminusB = IminusB,
              Gamma = Gamma,
              has_cov = has_cov,
              has_mod = any(arrows$mod_idx > 0),
              has_lead = has_lead,
              det_is_one = det_is_one,
              project_k = project_cell,
              obs_idx = obs_idx,
              unobs_idx = unobs_idx,
              solve_uu_identity = solve_uu_identity,
              solve_has_ou = solve_has_ou,
              needs_dense_logdet = needs_dense_logdet))

} # end function

#' List the processes a dsem can link to
#'
#' Helper function with one entry for each deviation process a dsem can link.
#'
#' @return List with one entry per process, giving the \code{label} its series names start
#'   with, the parameter array (\code{par}), the operating model array a drawn series is
#'   written into (\code{sim_par}), every dimension of the parameter array in order
#'   (\code{dim_names}, where \code{"Yr"} marks the year), the sigma its own penalty uses
#'   (\code{sigma_par}), and whether that penalty reads the map mirror of the array
#'   (\code{penalty_reads_map}), which is how the dsem turns it off.
#'
#' @keywords internal
dsem_process_table <- function() {

  return(list(
    list(
      label = "rec",
      par = "ln_RecDevs",
      sim_par = "ln_RecDevs",
      dim_names = c("Pop", "Region", "Yr"),
      sigma_par = "ln_sigmaR",
      penalty_reads_map = TRUE,
      why_not = ""
    ),
    list(
      label = "growth",
      par = "ln_growth_devs",
      sim_par = "ln_growth_devs",
      dim_names = c("Pop", "Region", "Yr", "Par", "Sex"),
      sigma_par = NA,
      penalty_reads_map = TRUE,
      why_not = ""
    ),
    list(
      label = "growth_semipar",
      par = "ln_growth_semipar_devs",
      sim_par = "ln_growth_semipar_devs",
      dim_names = c("Pop", "Region", "Yr", "Age", "Sex"),
      sigma_par = NA,
      penalty_reads_map = TRUE,
      why_not = ""
    ),
    list(
      label = "NAA",
      par = "ln_NAA",
      sim_par = "naa_eta_all",
      dim_names = c("Pop", "Region", "Yr", "Seas", "Age", "Sex"),
      sigma_par = "ln_sigmaNAA",
      penalty_reads_map = TRUE,
      why_not = ""
    ),
    list(
      label = "move",
      par = "move_devs",
      sim_par = "move_devs",
      dim_names = c("Pop", "From", "To", "Yr", "Seas", "Age", "Sex"),
      sigma_par = NA,
      penalty_reads_map = TRUE,
      why_not = ""
    ),
    list(
      label = "fish_q",
      par = "ln_fish_q_devs",
      sim_par = "ln_fish_q_devs",
      dim_names = c("Region", "Yr", "Fleet"),
      sigma_par = "ln_sigma_fish_q",
      penalty_reads_map = TRUE,
      why_not = ""
    ),
    list(
      label = "srv_q",
      par = "ln_srv_q_devs",
      sim_par = "ln_srv_q_devs",
      dim_names = c("Region", "Yr", "Fleet"),
      sigma_par = "ln_sigma_srv_q",
      penalty_reads_map = TRUE,
      why_not = ""
    )
  ))

} # end function

#' Find the series a dsem links and where their cells sit
#'
#' Helper function used by \code{\link{Setup_Mod_DSEM}}. Each deviation array gives one
#' series per index other than the year, so \code{ln_growth_devs} of a two sex model gives
#' one series per population, region, parameter and sex, and the arrows name the ones to
#' link.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param dsem_processes Labels from \code{\link{dsem_process_table}} to offer.
#' @param arrow_text Arrow lines as one string, with comments removed.
#' @param n_grid_yrs Number of years in the dsem grid.
#'
#' @return List with \code{offered} (every name the processes could give, with
#'   \code{offered_label}, \code{offered_par} and \code{offered_cell}) and, for the linked
#'   series, \code{name}, \code{par}, \code{label}, \code{sigma_par},
#'   \code{penalty_reads_map}, \code{grid_row} (the grid rows each array reaches) and
#'   \code{cell} (where each of those rows sits in the flattened array).
#'
#' @keywords internal
get_dsem_link <- function(input_list,
                          dsem_processes,
                          arrow_text,
                          n_grid_yrs) {

  arrow_text <- paste(arrow_text, collapse = " ") # one string, whether the lines came joined or one per element
  process_table <- dsem_process_table()
  labels <- rep("", length(process_table)) # name of every process that can be linked
  for(i in seq_along(process_table)) {
    labels[i] <- process_table[[i]]$label
  } # end i loop
  unknown <- setdiff(dsem_processes, labels)

  if(length(unknown) > 0) {
    stop("dsem_processes names processes that cannot be linked: ", paste(unknown, collapse = ", "),
         ". Available: ", paste(labels, collapse = ", "), ".")
  }

  offered <- offered_label <- offered_par <- link_name <- link_par <- link_label <- link_sigma <- link_why <- character(0)
  link_reads_map <- logical(0)
  link_yr_dim <- integer(0)
  link_idx <- list()
  link_row <- link_cell <- offered_cell <- offered_idx <- list()

  for(entry in process_table) {

    if(!entry$label %in% dsem_processes) next
    if(is.null(input_list$par[[entry$par]])) next # this model does not hold that process

    dims <- dim(input_list$par[[entry$par]])

    if(length(dims) != length(entry$dim_names)) {
      stop(entry$par, " has ", length(dims), " dims, and the process table expects ",
           length(entry$dim_names), " (", paste(entry$dim_names, collapse = ", "),
           "). Update dsem_process_table.")
    }

    if(any(dims == 0)) next # an empty dim, so this model does not use the process (dusky's move_devs has no destination)

    yr_dim <- match("Yr", entry$dim_names)
    idx_dims <- setdiff(seq_along(dims), yr_dim) # every dim the series name is kept at
    stride <- cumprod(c(1, dims[-length(dims)])) # step in the flattened array per dim

    # the numbers at age state covers only the chosen years, seasons and ages, so a series can be
    # linked nowhere else
    level <- vector("list", length(dims))
    for(i in seq_along(dims)) {
      level[[i]] <- seq_len(dims[i])
    } # end i loop
    live_yrs <- seq_len(dims[yr_dim])

    if(entry$par == "ln_NAA") {
      live_yrs <- input_list$data$naa_re_yrs
      level[[match("Seas", entry$dim_names)]] <- input_list$data$naa_re_seas
      level[[match("Age", entry$dim_names)]] <- input_list$data$naa_re_ages
      if(length(live_yrs) == 0) next # the state is off, so nothing to link
    }

    # one series per combination of the dims that are not years, and one series when there are none
    combos <- if(length(idx_dims) == 0) matrix(integer(0), nrow = 1) else as.matrix(expand.grid(level[idx_dims]))

    for(k in seq_len(nrow(combos))) {

      idx <- integer(length(dims))
      idx[idx_dims] <- combos[k,]

      # a process with a single series is named by its label alone, as recruitment is
      if(all(dims[idx_dims] == 1)) {
        name <- entry$label
      } else {
        name <- paste0(entry$label, "_", paste(entry$dim_names[idx_dims], combos[k,], sep = "_", collapse = "_"))
      }

      # rows past the array's own years stay latent, and the dsem forecasts them
      grid_row <- live_yrs[live_yrs <= n_grid_yrs] # the state's own years, which need not start at one
      cell <- integer(length(grid_row))

      for(y in seq_along(grid_row)) {
        idx[yr_dim] <- grid_row[y]
        cell[y] <- 1 + sum((idx - 1) * stride)
      } # end y loop

      offered <- c(offered, name)
      offered_label <- c(offered_label, entry$label)
      offered_par <- c(offered_par, entry$par)
      offered_cell[[length(offered)]] <- cell
      offered_idx[[length(offered)]] <- idx

      if(!grepl(paste0("(^|[^A-Za-z0-9_.])", name, "([^A-Za-z0-9_.]|$)"), arrow_text)) next # no arrow names it

      link_name <- c(link_name, name)
      link_par <- c(link_par, entry$par)
      link_label <- c(link_label, entry$label)
      link_sigma <- c(link_sigma, entry$sigma_par)
      link_reads_map <- c(link_reads_map, entry$penalty_reads_map)
      link_yr_dim <- c(link_yr_dim, yr_dim)
      idx[yr_dim] <- 0 # a placeholder, written per year wherever the cells are built
      link_idx[[length(link_idx) + 1]] <- idx
      link_why <- c(link_why, entry$why_not)
      link_row[[length(link_row) + 1]] <- grid_row
      link_cell[[length(link_cell) + 1]] <- cell

    } # end k loop

  } # end process loop

  return(list(offered = offered,
              offered_label = offered_label,
              offered_par = offered_par,
              offered_cell = offered_cell,
              offered_idx = offered_idx,
              name = link_name,
              par = link_par,
              label = link_label,
              sigma_par = link_sigma,
              penalty_reads_map = link_reads_map,
              why_not = link_why,
              yr_dim = link_yr_dim,
              idx = link_idx,
              grid_row = link_row,
              cell = link_cell))

} # end function

#' Shorten a dsem to fewer grid years
#'
#' Helper function used in a retrospective peel. The arrows do not change, but the cells
#' they land on do, so a linked series' cells are rebuilt from where that series sits rather
#' than trimmed.
#'
#' @param data List of data with the dsem fields.
#' @param parameters Parameter list, with its deviation arrays already peeled.
#' @param mapping Map list.
#' @param n_grid_yrs Number of grid years to keep.
#'
#' @return List with the peeled \code{data}, \code{parameters} and \code{mapping}.
#'
#' @keywords internal
peel_dsem_years <- function(data,
                            parameters,
                            mapping,
                            n_grid_yrs) {

  if(is.null(data$dsem_model)) return(list(data = data, parameters = parameters, mapping = mapping)) # no dsem to peel

  keep_rows <- seq_len(n_grid_yrs)
  old_rows <- data$dsem_n_grid_yrs
  n_var <- length(data$dsem_var_names)

  # a retro peel drops the same years from each of these
  data$dsem_n_grid_yrs <- n_grid_yrs
  data$dsem_cells <- get_dsem_cells(data$dsem_model, n_grid_yrs) # where each arrow lands on the shorter grid
  data$dsem_cov_obs <- data$dsem_cov_obs[keep_rows,,drop = FALSE]
  if(!is.null(data$dsem_cov_fixed_sd)) data$dsem_cov_fixed_sd <- data$dsem_cov_fixed_sd[keep_rows,,drop = FALSE]
  if(!is.null(data$dsem_x_known)) data$dsem_x_known <- data$dsem_x_known[keep_rows,,drop = FALSE]
  parameters$dsem_x <- parameters$dsem_x[keep_rows,,drop = FALSE]

  # the map arrives flattened, so reshape it before dropping the peeled years
  if(!is.null(mapping$dsem_x)) {
    mapping$dsem_x <- factor(matrix(as.integer(mapping$dsem_x), old_rows, n_var)[keep_rows,,drop = FALSE])
  }

  # a peel moves where a linked cell sits unless years are the last dim. recruitment's are, growth's
  # are not, so rebuild the positions rather than trimming them
  for(s in seq_along(data$dsem_link_par)) {

    dims <- dim(parameters[[data$dsem_link_par[s]]])
    stride <- cumprod(c(1, dims[-length(dims)])) # step in the flattened array per dim
    yr_dim <- data$dsem_link_yr_dim[s]
    idx <- data$dsem_link_idx[[s]]

    grid_row <- data$dsem_link_row[[s]][data$dsem_link_row[[s]] <= n_grid_yrs] # the rows that series had
    cell <- integer(length(grid_row))

    for(y in seq_along(grid_row)) {
      idx[yr_dim] <- grid_row[y]
      cell[y] <- 1 + sum((idx - 1) * stride)
    } # end y loop

    data$dsem_link_row[[s]] <- grid_row
    data$dsem_link_cell[[s]] <- cell

  } # end s loop

  return(list(data = data, parameters = parameters, mapping = mapping))

} # end function

#' Take the linked deviations out of their own penalty
#'
#' Helper function used by \code{sync_dev_map_data}. Every deviation penalty reads
#' \code{data$map_<parameter>} rather than the map itself, so setting the linked cells to
#' \code{NA} there takes those deviations out of their own penalty.
#'
#' @param data List of data with \code{dsem_link_par} and \code{dsem_link_cell}.
#'
#' @return Updated \code{data} with the linked cells set to \code{NA} in each map mirror.
#'
#' @keywords internal
apply_dsem_link_switch <- function(data) {

  if(is.null(data$dsem_link_par)) return(data) # no dsem, or no linked series

  for(s in seq_along(data$dsem_link_par)) {
    mirror <- paste0("map_", data$dsem_link_par[s])
    if(is.null(data[[mirror]])) next # no mirror, so no penalty to take these cells out of
    data[[mirror]][data$dsem_link_cell[[s]]] <- NA
  } # end s loop

  return(data)

} # end function

#' Find which linked series settle on one variance
#'
#' Helper function used for the initial age deviations, which need a single spread. A series
#' is only read through its marginal variance when that variance settles, where a moderated
#' sd or a self path with a lag of one or more never settles, and those series use
#' \code{ln_sigmaR} instead.
#'
#' @param dsem_model Output of \code{\link{read_dsem_arrows}}.
#' @param link_col Grid column of each linked series.
#' @param sd_arrow Arrow row of each series' own sd line, \code{0} when moderated.
#'
#' @return Integer vector, \code{1} where the series settles.
#'
#' @keywords internal
get_dsem_link_settles <- function(dsem_model,
                                  link_col,
                                  sd_arrow) {

  arrows <- dsem_model$arrows
  settles <- rep(1L, length(link_col))

  for(s in seq_along(link_col)) {

    self_walk <- arrows$type == "path" & arrows$lag == 1 &
                 arrows$from_idx == link_col[s] & arrows$to_idx == link_col[s] &
                 is.na(arrows$name) & abs(arrows$start) >= 1

    if(sd_arrow[s] == 0 || any(self_walk, na.rm = TRUE)) settles[s] <- 0L

  } # end s loop

  return(settles)

} # end function

#' Find whether a dsem series, or one that it depends on, is a random walk
#'
#' A random walk is a self path with a lag of one that is fixed at one.
#'
#' @param dsem_model Output of \code{\link{read_dsem_arrows}}.
#' @param series Grid column of the series.
#'
#' @return \code{TRUE} or \code{FALSE}.
#'
#' @keywords internal
has_dsem_walk <- function(dsem_model,
                          series) {

  arrows <- dsem_model$arrows
  is_path <- arrows$type == "path"

  # the series with a path into this one, directly or through another
  for(i in seq_len(max(arrows$to_idx))) {
    series <- union(series, arrows$from_idx[is_path & arrows$to_idx %in% series])
  } # end i loop

  walks <- is_path & arrows$lag == 1 & arrows$from_idx == arrows$to_idx & is.na(arrows$name) & arrows$start >= 1
  return(any(walks & arrows$to_idx %in% series, na.rm = TRUE))

} # end function

#' Find the sd line of each linked series
#'
#' Helper function that finds the sd line of each linked series (the two-headed arrow from
#' it to itself at lag zero). Under \code{RecDevs_model = "dsem"} that value stands in for
#' \code{sigmaR}, while a moderated sd changes by year and cannot, so that series gets a
#' \code{0}.
#'
#' @param dsem_model Output of \code{\link{read_dsem_arrows}}.
#' @param link_col Grid column of each linked series.
#'
#' @return Integer vector with the arrow row of each linked series' sd line, \code{0} where
#'   there is none.
#'
#' @keywords internal
get_dsem_link_sd_arrow <- function(dsem_model,
                                   link_col) {

  arrows <- dsem_model$arrows
  sd_arrow <- integer(length(link_col))

  for(s in seq_along(link_col)) {
    i <- which(arrows$type == "sd" & arrows$to_idx == link_col[s] & arrows$lag == 0 & arrows$mod_idx == 0)
    if(length(i) == 1) sd_arrow[s] <- i # none when the sd is moderated, which cannot stand in for sigmaR
  } # end s loop

  return(sd_arrow)

} # end function

#' Get the setup call that puts each process on a dsem
#'
#' Helper function that names the setup function and argument that declares \code{"dsem"}
#' for each process, for error messages.
#'
#' @return Named character vector with the declaration for each parameter that can be
#'   linked.
#'
#' @keywords internal
dsem_declared_by <- function() {

  return(c(ln_RecDevs = "RecDevs_model = 'dsem' in Setup_Mod_Rec",
           ln_NAA = "NAA_re = 'dsem' in Setup_Mod_Biologicals",
           ln_growth_devs = "growth_tv_model = 'dsem' in Setup_Mod_Biologicals",
           ln_growth_semipar_devs = "growth_semipar = 'dsem' in Setup_Mod_Biologicals",
           move_devs = "move_year_re = 'dsem' in Setup_Mod_Movement",
           ln_fish_q_devs = "fish_q_model = 'dsem' in Setup_Mod_Fishsel_and_Q",
           ln_srv_q_devs = "srv_q_model = 'dsem' in Setup_Mod_Srvsel_and_Q"))

} # end function

# covariate family and link codes read by the objective
dsem_family_codes <- c(fixed = 0, normal = 1, gaussian = 1, bernoulli = 2, binomial = 2, poisson = 3,
                       gamma = 4, gaussian_fixed_sd = 5, lognormal = 6, tweedie = 7)
dsem_link_codes <- c(identity = 0, log = 1, logit = 2, cloglog = 3)

#' Get the usual link of a covariate family
#'
#' Helper function that gives each covariate family its usual link, except the gamma, which
#' gets the log rather than the inverse.
#'
#' @param family Code of the covariate family (fixed \code{0}, gaussian or normal \code{1},
#'   bernoulli or binomial \code{2}, poisson \code{3}, gamma \code{4}, gaussian_fixed_sd
#'   \code{5}, lognormal \code{6}, tweedie \code{7}).
#'
#' @return Link code (identity \code{0}, log \code{1}, logit \code{2}, cloglog \code{3}).
#'
#' @keywords internal
dsem_default_link <- function(family) {

  return(c(0, 0, 2, 1, 1, 0, 1, 1)[family + 1]) # by family code 0 to 7

} # end function

#' Check covariate values against their family
#'
#' Helper function that stops setup when a covariate has a value its family cannot produce.
#'
#' @param y Observations, with \code{NA} for missing years.
#' @param family Code of the covariate family.
#' @param name Covariate name for the message.
#'
#' @return \code{invisible(NULL)}.
#'
#' @keywords internal
check_dsem_cov_support <- function(y,
                                   family,
                                   name) {

  y <- y[!is.na(y)]

  support <- switch(as.character(family),
                    "2" = list(ok = all(y %in% c(0, 1)), text = "0 or 1"), # bernoulli
                    "3" = list(ok = all(y >= 0 & y == round(y)), text = "non-negative integers"), # poisson
                    "4" = , "6" = list(ok = all(y > 0), text = "positive"), # gamma and lognormal
                    "7" = list(ok = all(y >= 0), text = "non-negative"), # tweedie, zeros allowed
                    list(ok = TRUE, text = "")) # the rest take any value

  if(!support$ok) {
    stop("Covariate ", name, " has values outside its family's support; ",
         names(dsem_family_codes)[match(family, dsem_family_codes)], " needs ", support$text, ".")
  }

  return(invisible(NULL))

} # end function

#' Get the starting mean of a covariate on its link scale
#'
#' Helper function that returns the observed mean through the link (the mean itself under
#' the identity, its log under the log link, and its logit or complementary log-log under
#' those, after keeping the mean between 0.02 and 0.98). A lognormal uses the mean log
#' instead.
#'
#' @param y Observations, with \code{NA} for missing years.
#' @param family Code of the covariate family.
#' @param link Code of the link.
#'
#' @return Scalar, \code{0} when nothing is observed or the value is not finite.
#'
#' @keywords internal
dsem_cov_link_mean <- function(y,
                               family,
                               link) {

  y <- y[!is.na(y)]
  if(length(y) == 0) return(0)

  mean_obs <- mean(y)
  inside <- min(max(mean_obs, 0.02), 0.98) # a logit or cloglog link needs a mean strictly inside 0 and 1

  # a lognormal covariate is modeled on the log scale, so start at the mean of the logs
  if(family == 6 && link == 1) {
    start <- mean(log(y))
  } else {
    start <- switch(as.character(link),
                         "1" = if(mean_obs > 0) log(mean_obs) else 0, # log
                         "2" = stats::qlogis(inside), # logit
                         "3" = log(-log(1 - inside)), # cloglog
                         mean_obs) # identity
  }

  if(!is.finite(start)) start <- 0

  return(start)

} # end function

#' Get the starting log sd of a covariate's observation error
#'
#' Helper function that returns half the observed spread on each family's own scale (the sd
#' for the normal, the CV for the gamma and the sd of the log for the lognormal). The
#' tweedie and the families without a spread parameter start at zero, a dispersion of one.
#'
#' @param y Observations, with \code{NA} for missing years.
#' @param family Code of the covariate family.
#'
#' @return Scalar log sd.
#'
#' @keywords internal
dsem_cov_sd_start <- function(y,
                              family) {

  y <- y[!is.na(y)]
  if(length(y) < 2) return(0)

  start <- switch(as.character(family),
                  "1" = log(stats::sd(y) / 2), # normal
                  "4" = log(stats::sd(y) / mean(y) / 2), # gamma, on its CV
                  "6" = log(stats::sd(log(y)) / 2), # lognormal, on the log scale
                  0)

  if(!is.finite(start)) start <- 0

  return(start)

} # end function


#' Set up a dynamic structural equation model on deviation processes
#'
#' Links deviation processes (recruitment, numbers at age, growth, movement and
#' catchability) and covariate time series through a dynamic structural equation model
#' (dsem) written as arrow and lag lines. The deviations and covariates become the columns
#' of one year by series grid, and a linked series takes its penalty from the dsem density
#' instead of its own. Fit with \code{random = c(<linked arrays>, "dsem_x")} in
#' \code{\link{fit_model}}. The model and its notation were developed by Thorson et al.
#' (2024) in the \code{dsem} package, which should be cited when this function is used.
#'
#' Note that a linked recruitment deviation is a random effect, and takes the full lognormal
#' correction whenever its own penalty would, where its mean drops by half its variance
#' under the arrows (\code{\link{get_dsem_margvar}}). A bias ramp of zero means no
#' correction, and a nonzero ramp on a linked year is refused.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param dsem_arrows Arrow lines in the form read by \code{\link{read_dsem_arrows}}, as a
#'   character vector with one arrow per element or a string with one arrow per line
#'   (required). Deviation series are named for their process and every index dimension,
#'   such as \code{rec}, \code{rec_Pop_1_Region_2} or
#'   \code{NAA_Pop_1_Region_1_Seas_1_Age_3_Sex_1} (see \code{\link{dsem_series}}), and
#'   covariates by the columns of \code{dsem_data}. A name of \code{NA} with a value in the
#'   fourth field fixes an arrow (an sd on the natural scale), so a parameter shared by
#'   several arrows is fixed by writing the value on each of them.
#' @param dsem_data Covariate data frame with a \code{year} column and one column per
#'   covariate, \code{NA} where a covariate is not observed (required). Use \code{NULL} for
#'   a dsem among deviation series alone.
#' @param dsem_processes Processes whose series the arrows may name (default = \code{NULL},
#'   the processes whose setup function declared \code{"dsem"}, or \code{"rec"} when none
#'   did). Options:
#'   \itemize{
#'     \item \code{"rec"}: \code{RecDevs_model} in \code{\link{Setup_Mod_Rec}}
#'     \item \code{"NAA"}: \code{NAA_re} in \code{\link{Setup_Mod_Biologicals}}
#'     \item \code{"growth"}: \code{growth_tv_model} in \code{\link{Setup_Mod_Biologicals}}
#'     \item \code{"growth_semipar"}: \code{growth_semipar} in
#'       \code{\link{Setup_Mod_Biologicals}}
#'     \item \code{"move"}: \code{move_year_re} in \code{\link{Setup_Mod_Movement}}
#'     \item \code{"fish_q"}: \code{fish_q_model} in \code{\link{Setup_Mod_Fishsel_and_Q}}
#'     \item \code{"srv_q"}: \code{srv_q_model} in \code{\link{Setup_Mod_Srvsel_and_Q}}
#'   }
#'   A declared process needs every series with an estimated cell in the arrows, since its
#'   own penalty is turned off, while a process linked without a declaration keeps its
#'   penalty on the cells left out. A cell mapped off inside a linked series is read at its
#'   fixed starting value (refused for recruitment), and under CTMC movement a
#'   \code{preference_formula} term that varies over years is refused once a movement series
#'   is linked.
#' @param dsem_family Distribution of each covariate's observations given its grid cells, as
#'   a named character vector with one entry per covariate (default = \code{NULL},
#'   \code{"fixed"} for every covariate). Options:
#'   \itemize{
#'     \item \code{"fixed"}: An observed year is the cell itself, and a missing year is
#'       latent
#'     \item \code{"normal"} or \code{"gaussian"}: Normal about the cell with sd
#'       \code{exp(ln_dsem_obs_sd)}, with every year latent
#'     \item \code{"bernoulli"} or \code{"binomial"}: 0/1 observations, with the cell the
#'       logit of the probability
#'     \item \code{"poisson"}: Counts, with the cell the log mean
#'     \item \code{"gamma"}: Positive values, with the cell the log mean and
#'       \code{exp(ln_dsem_obs_sd)} the CV
#'     \item \code{"gaussian_fixed_sd"}: Normal about the cell, with a known sd for each
#'       observed year from \code{dsem_fixed_sd}
#'     \item \code{"lognormal"}: Positive values, with the cell the log median and
#'       \code{exp(ln_dsem_obs_sd)} the log-scale sd
#'     \item \code{"tweedie"}: Non-negative values including zeros, with the cell the log
#'       mean, \code{exp(ln_dsem_obs_sd)} the dispersion, and a power between 1 and 2 from
#'       \code{logit_dsem_tweedie_p} (starting at 1.5)
#'   }
#'   Under a link other than the identity, the arrows, the means and the grid are all on the
#'   link scale, and every latent cell starts at the series mean.
#' @param dsem_link Link from each covariate's cell to the mean of its observations, as a
#'   named character vector with one entry per covariate (default = \code{NULL}, identity
#'   for \code{"fixed"}, \code{"normal"} and \code{"gaussian_fixed_sd"}, logit for
#'   \code{"bernoulli"}, and log for the rest). Options are \code{"identity"}, \code{"log"},
#'   \code{"logit"} and \code{"cloglog"}. A link applies whatever the family, so a Poisson
#'   under the identity link can have a negative mean.
#' @param dsem_fixed_sd Known observation sd of each \code{"gaussian_fixed_sd"} covariate,
#'   as a data frame with a \code{year} column and one column per such covariate
#'   (default = \code{NULL}). Needed on every observed year of those covariates.
#' @param dsem_mu_spec How the covariate means are set (default = \code{"zero"}). Options:
#'   \itemize{
#'     \item \code{"zero"}: Identity-link covariates fixed at zero, and the others fixed at
#'       their observed means
#'     \item \code{"fix"}: Every mean fixed at its observed mean
#'     \item \code{"est"}: Every mean estimated
#'     \item A character vector of covariate names: Only those means estimated
#'     \item A named numeric vector: Those means fixed at the values given, and the rest at
#'       their observed means
#'   }
#'   A linked series' mean is always zero. Under \code{"zero"}, an identity-link covariate
#'   should be centered first (or use \code{"fix"}), and a warning is given when its
#'   observed mean is further from zero than its spread.
#' @param covs Groups of series whose innovations may covary, passed to
#'   \code{\link{read_dsem_arrows}} (default = \code{NULL}).
#' @param dsem_delta0_spec Series whose first-year offset is estimated
#'   (default = \code{"none"}). Options are \code{"none"}, \code{"est"} (every series), or a
#'   character vector of series names.
#' @param mod_var_logscale Whether a moderated sd is the exponential of its moderating
#'   series, passed to \code{\link{read_dsem_arrows}} (default = \code{FALSE}).
#' @param dsem_variance What each sd line means, passed to \code{\link{read_dsem_arrows}} as
#'   \code{variance} (default = \code{"conditional"}). Options:
#'   \itemize{
#'     \item \code{"conditional"}: The innovation sd
#'     \item \code{"diagonal"}: The marginal sd of the series, solved as if the innovations
#'       were independent
#'     \item \code{"marginal"}: The marginal sd of the series, keeping the innovation
#'       correlations from the covariance lines
#'   }
#'   The two marginal forms only differ with covariance lines, and cannot be used with a
#'   random walk, since its paths alone push a cell past any fixed spread after the first
#'   year.
#'
#' @return Updated \code{input_list} with dsem data, parameters (\code{dsem_beta},
#'   \code{ln_dsem_sd}, \code{dsem_mu}, \code{dsem_x}, \code{ln_dsem_obs_sd},
#'   \code{logit_dsem_tweedie_p} and \code{dsem_delta0}) and mapping.
#'
#' @references Thorson, J. T., Andrews, A. G., Essington, T. E., and Large, S. I. 2024.
#'   Dynamic structural equation models synthesize ecosystem dynamics constrained by
#'   ecological mechanisms. Methods in Ecology and Evolution, 15: 744-755.
#'   \doi{10.1111/2041-210X.14289}
#'
#'   Thorson, J. T., and Kristensen, K. 2026. Ecological examples of nonstationarity,
#'   nonlinearity and statistical interactions in dynamic structural equation models.
#'   Methods in Ecology and Evolution, 17: 2510-2523. \doi{10.1111/2041-210x.70334}
#'
#'   Thorson, J. T. dsem: Dynamic structural equation models. R package.
#'   \url{https://james-thorson-noaa.github.io/dsem/}
#'
#' @seealso \code{\link{dsem_estimates}}, \code{\link{dsem_total_effect}},
#'   \code{\link{plot_dsem_dag}}
#'
#' @export
Setup_Mod_DSEM <- function(input_list,
                           dsem_arrows,
                           dsem_data,
                           dsem_processes = NULL,
                           dsem_family = NULL,
                           dsem_link = NULL,
                           dsem_fixed_sd = NULL,
                           dsem_mu_spec = "zero",
                           covs = NULL,
                           dsem_delta0_spec = "none",
                           mod_var_logscale = FALSE,
                           dsem_variance = "conditional") {

  messages_list <<- character(0)

  # Options -----------------------------------------------------------------

  years <- input_list$data$years
  n_grid_yrs <- length(years) + input_list$data$n_proj_yrs_devs # model years plus any projected deviation years
  grid_years <- years[1] + 0:(n_grid_yrs - 1) # calendar year of each grid row

  declared <- if(is.null(input_list$data$dsem_declared)) character(0) else input_list$data$dsem_declared # processes whose module said "dsem"
  if(is.null(dsem_processes)) dsem_processes <- if(length(declared) > 0) declared else "rec"

  cov_names <- if(is.null(dsem_data)) character(0) else setdiff(names(dsem_data), "year") # none is allowed, which leaves arrows among deviation series alone
  n_cov <- length(cov_names)

  if(is.null(dsem_family)) dsem_family <- stats::setNames(rep("fixed", n_cov), cov_names)
  family_code <- unname(dsem_family_codes[dsem_family[cov_names]]) # the dsem package's own codes
  # and its links
  if(is.null(dsem_link)) {
    link_code <- dsem_default_link(family_code)
  } else {
    link_code <- unname(dsem_link_codes[dsem_link[cov_names]])
  }

  # Input Validation --------------------------------------------------------

  if(!is.character(dsem_arrows) || length(dsem_arrows) == 0) {
    stop("dsem_arrows should be arrow lines, one per element of a character vector or one per line ",
         "of a string, for example c('env -> rec, 0, b_env', 'rec <-> rec, 0, sd_rec').")
  }

  dsem_arrows <- paste(dsem_arrows, collapse = "\n")

  if(!is.null(dsem_data) && (!is.data.frame(dsem_data) || !"year" %in% names(dsem_data))) {
    stop("dsem_data should be a data frame with a 'year' column and one column per covariate, ",
         "or NULL for no covariate.")
  }

  if(!is.null(dsem_data) && n_cov == 0) {
    stop("dsem_data has no covariate columns besides 'year'. Pass NULL for a dsem with no covariate.")
  }

  if(anyDuplicated(dsem_data$year)) stop("dsem_data has duplicated years. Give one row per year.")

  if(any(!dsem_data$year %in% grid_years)) {
    stop("dsem_data years should fall within ", min(grid_years), " to ", max(grid_years),
         " (model years plus n_proj_yrs_devs).")
  }

  if(any(!grepl("^[A-Za-z][A-Za-z0-9_.]*$", cov_names))) {
    stop("Covariate names should start with a letter and hold only letters, numbers, '_' and '.'.")
  }

  if(any(is.na(family_code))) {
    stop("dsem_family should name every covariate with one of '",
         paste(names(dsem_family_codes), collapse = "', '"), "'.")
  }

  if(any(is.na(link_code))) {
    stop("dsem_link should name every covariate with one of '",
         paste(names(dsem_link_codes), collapse = "', '"), "'.")
  }

  if(any(family_code == 5) && (!is.data.frame(dsem_fixed_sd) || !"year" %in% names(dsem_fixed_sd))) {
    stop("A gaussian_fixed_sd covariate needs dsem_fixed_sd, a data frame with a 'year' column ",
         "and one column of known sds per such covariate.")
  }

  # only gaussian_fixed_sd reads these, so a covariate on any other family would take none of it
  if(!is.null(dsem_fixed_sd) && !any(family_code == 5)) {
    stop("dsem_fixed_sd is only read under dsem_family = 'gaussian_fixed_sd', and no covariate is on ",
         "it. The families given are ", paste(paste0(cov_names, " = '", names(dsem_family_codes)[
           match(family_code, dsem_family_codes)], "'"), collapse = ", "),
         ". Set the family to 'gaussian_fixed_sd' to use a known sd, or to 'normal' to estimate one.")
  }

  if(!is.null(dsem_fixed_sd) && !all(cov_names[family_code == 5] %in% names(dsem_fixed_sd))) {
    stop("dsem_fixed_sd is missing a column for: ",
         paste(setdiff(cov_names[family_code == 5], names(dsem_fixed_sd)), collapse = ", "), ".")
  }

  # which deviation series the arrows name, and where each one's cells sit
  arrow_text <- paste(sub("#.*$", "", strsplit(dsem_arrows, "\n")[[1]]), collapse = " ")
  link <- get_dsem_link(input_list, dsem_processes, arrow_text, n_grid_yrs)

  if(length(link$name) == 0) {

    # nothing on offer means the processes named have no deviations yet, so say which call makes them
    if(length(link$offered) == 0) {

      # label and parameter array of every process
      process_table <- dsem_process_table()
      process_labels <- rep("", length(process_table))
      process_pars <- rep("", length(process_table))
      for(i in seq_along(process_table)) {
        process_labels[i] <- process_table[[i]]$label
        process_pars[i] <- process_table[[i]]$par
      } # end i loop

      # setup call that declares the deviations of each process named
      named_pars <- process_pars[match(dsem_processes, process_labels)]
      declared_by <- dsem_declared_by()[named_pars]
      stop("None of dsem_processes = c('", paste(dsem_processes, collapse = "', '"), "') has any ",
           "deviation to describe. Set ", paste(unique(declared_by[!is.na(declared_by)]), collapse = ", or "),
           ", then name the series in dsem_arrows.")
    }

    stop("No deviation series appears in dsem_arrows. With dsem_processes = c('",
         paste(dsem_processes, collapse = "', '"), "') the series available are: ",
         paste(utils::head(link$offered, 20), collapse = ", "),
         if(length(link$offered) > 20) ", ..." else "", ".")
  }

  if(any(cov_names %in% link$offered)) {
    stop("A covariate column has the name of a deviation series: ",
         paste(intersect(cov_names, link$offered), collapse = ", "), ". Rename the covariate.")
  }

  # a linked deviation would be penalized twice, by the dsem and by its own penalty, so that penalty
  # has to be switched off for it
  no_mirror <- unique(link$par[!paste0("map_", link$par) %in% names(input_list$data)])

  if(length(no_mirror) > 0) {
    stop("These arrays have no map mirror in the data list, so their own penalty cannot be switched ",
         "off and a linked deviation would be penalized twice, once there and once by the dsem: ",
         paste(no_mirror, collapse = ", "), ".")
  }

  deaf <- which(!link$penalty_reads_map)

  if(length(deaf) > 0) {
    stop("The penalty on ", paste(unique(link$par[deaf]), collapse = ", "), " does not read its map ",
         "mirror, so a linked deviation would be penalized twice, once there and once by the dsem. ",
         unique(link$why_not[deaf])[1], ".")
  }

  if("move_devs" %in% link$par && isTRUE(input_list$data$use_fixed_movement == 1)) {
    stop("A movement series is linked, but movement is fixed (use_fixed_movement = 1), so the model ",
         "never reads move_devs and the dsem would describe deviations that change nothing.")
  }

  # a correlated surface is penalized whole, so one of its series cannot leave for the dsem on its own
  if("move_devs" %in% link$par && isTRUE(input_list$data$move_dsem == 0) &&
     any(c(input_list$data$move_year_re, input_list$data$move_age_re, input_list$data$move_pop_re, input_list$data$move_seas_re, input_list$data$move_sex_re) == 2)) {
    stop("A movement series is linked, but the movement deviations are correlated ('ar1' or 'us') over some dim, and a ",
         "correlated surface is penalized as a whole. Use move_year_re = 'dsem', which gives every cell to ",
         "the arrows, or 'iid' and 'none' forms, whose cells leave the penalty one at a time.")
  }

  # under CTMC movement the deviations already move preference from year to year, so a covariate on
  # preference would move it again and the two could not be told apart
  if("move_devs" %in% link$par) {

    yr_pref <- get_yr_varying_pref_terms(input_list)

    if(length(yr_pref) > 0) {
      stop("A movement series is linked, and these preference_formula terms vary over years: ",
           paste(utils::head(yr_pref, 10), collapse = ", "), if(length(yr_pref) > 10) ", ..." else "",
           ". The deviations already are the year to year part of preference, so the formula would ",
           "fit it a second time with no penalty on it. Keep preference_formula to terms that stay ",
           "the same across years (region, age, depth) and give the year varying covariate to ",
           "dsem_data with an arrow into the movement series.")
    }

  } # end if a movement series is linked

  # a process set to dsem gives up its own penalty, so every estimated series of it must appear in
  # the arrows or those deviations would have no density
  for(lab in intersect(declared, dsem_processes)) {

    required <- character(0)

    for(i in which(link$offered_label == lab)) {
      # growth is set to dsem one parameter at a time, so only those parameters need an arrow
      if(lab == "growth" && !isTRUE(input_list$data$growth_tv_dsem[link$offered_idx[[i]][4]] == 1)) next
      map_levels <- dev_map_levels(input_list, link$offered_par[i])
      if(any(!is.na(map_levels[link$offered_cell[[i]]]))) required <- c(required, link$offered[i])
    } # end i loop

    left_out <- setdiff(required, link$name)

    if(length(left_out) > 0) {
      stop("The ", lab, " module declared 'dsem', so every one of its series needs an arrow, and these ",
           "have none: ", paste(utils::head(left_out, 10), collapse = ", "),
           if(length(left_out) > 10) ", ..." else "",
           ". Add an sd line for each, or take the declaration back.")
    }

  } # end lab loop

  # dont_pen_recdev_first drops the first years from the penalty, which a linked series cannot do,
  # because the dsem is what gives those years their density
  if("ln_RecDevs" %in% link$par && isTRUE(input_list$data$dont_pen_recdev_first > 0)) {
    stop("dont_pen_recdev_first is ", input_list$data$dont_pen_recdev_first, " and recruitment is linked ",
         "to the dsem. The setting takes the first years out of SPoRC's recruitment penalty, but the ",
         "dsem density replaces that penalty and still reads every year, so the setting would do ",
         "nothing. Set dont_pen_recdev_first = 0, or leave recruitment out of the arrows.")
  }

  # the bias ramp scales the lognormal correction year by year, and a linked year takes the whole
  # correction or none of it, so there is nothing to scale
  if("ln_RecDevs" %in% link$par && isTRUE(input_list$data$do_rec_bias_ramp == 1)) {

    ramp <- get_rec_bias_ramp(1, input_list$data$bias_year, dim(input_list$par$ln_RecDevs)[3], input_list$data$max_bias_ramp_fct)
    linked_yrs <- unique(unlist(link$grid_row[link$par == "ln_RecDevs"]))

    if(any(ramp[linked_yrs[linked_yrs <= length(ramp)]] != 0)) {
      stop("The bias ramp is nonzero on recruitment years the dsem describes. Those deviations are ",
           "random effects under the arrows and take the full lognormal correction or none, so the ramp ",
           "has nothing to act on there. Set do_rec_bias_ramp = 0 for the full correction, or move ",
           "bias_year past the linked years for none.")
    }

  } # end if the bias ramp is on

  # dont_est_recdev_last drops the last recruitment deviations, but the dsem grid still runs to the
  # final year, so it would predict years the population never uses
  if("ln_RecDevs" %in% link$par) {

    n_dropped <- length(input_list$data$years) - (dim(input_list$par$ln_RecDevs)[3] - input_list$data$n_proj_yrs_devs)

    if(isTRUE(n_dropped > 0)) {
      stop("dont_est_recdev_last leaves the last ", n_dropped, " recruitment deviation(s) out of the ",
           "model, and recruitment is linked to the dsem, whose grid runs to the last year. Those rows ",
           "would be estimated by the dsem alone and read by nothing. Set dont_est_recdev_last = 0, or ",
           "leave recruitment out of the arrows.")
    }

  } # end if recruitment is linked

  # a linked series covers every year, so a cell mapped off still enters at its fixed value and still
  # gets an innovation. recruitment refuses that mix, the other processes only report it
  for(s in seq_along(link$name)) {

    map_levels <- dev_map_levels(input_list, link$par[s])
    n_off <- sum(is.na(map_levels[link$cell[[s]]]))
    if(n_off == 0 || n_off == length(link$cell[[s]])) next # all estimated, or all fixed, which is checked below

    mix_msg <- paste0(n_off, " of the ", length(link$cell[[s]]), " cells of ", link$name[s],
                      " are mapped off (NA in map$", link$par[s], "), and the series is linked to the ",
                      "dsem. A linked series covers every year, so those cells are not left out: the ",
                      "dsem reads them at their fixed starting values and still evaluates their ",
                      "innovations, anchoring the process there.")

    if(link$par[s] == "ln_RecDevs") stop(mix_msg, " Estimate every year of the series, or leave it out of the arrows.")
    collect_message(mix_msg)

  } # end s loop

  variables <- c(cov_names, link$name) # grid column order is covariates, then linked series
  n_var <- length(variables)
  link_col <- match(link$name, variables)
  dsem_model <- read_dsem_arrows(dsem_arrows, variables, covs = covs, mod_var_logscale = mod_var_logscale, variance = dsem_variance)

  # a named numeric vector fixes those covariates' means at the values given and the rest at the
  # observed mean. the character forms say which means are estimated
  mu_given <- NULL

  # zero is a centering convention, and only an identity link has a center there. under a log or logit
  # link it is a particular value in the covariate's own units, so those families keep their observed mean
  mu_zero <- identical(dsem_mu_spec, "zero")
  identity_link_covs <- if(mu_zero) cov_names[link_code == 0] else character(0)

  if(mu_zero) {
    mu_given <- stats::setNames(rep(0, length(identity_link_covs)), identity_link_covs)
    dsem_mu_spec <- "fix"
  }

  if(is.numeric(dsem_mu_spec)) {

    if(is.null(names(dsem_mu_spec)) || !all(names(dsem_mu_spec) %in% cov_names)) {
      stop("A numeric dsem_mu_spec fixes covariate means at the values given and needs their names. ",
           "Covariates here: ", paste(cov_names, collapse = ", "), ".")
    }

    mu_given <- dsem_mu_spec
    dsem_mu_spec <- "fix"

  } # end if the means are given as numbers

  if(!is.character(dsem_mu_spec)) {
    stop("dsem_mu_spec should be 'zero', 'est', 'fix', the names of the covariates whose means are ",
         "estimated, or a named numeric vector of means to fix at.")
  }

  if(identical(dsem_mu_spec, "est")) {
    mu_est <- cov_names
  } else if(identical(dsem_mu_spec, "fix")) {
    mu_est <- character(0)
  } else {
    mu_est <- dsem_mu_spec
  }

  if(!all(mu_est %in% cov_names)) {
    stop("dsem_mu_spec names series that are not covariates: ",
         paste(setdiff(mu_est, cov_names), collapse = ", "), ". Covariates here: ",
         paste(cov_names, collapse = ", "), ".")
  }

  if(!is.character(dsem_delta0_spec)) {
    stop("dsem_delta0_spec should be 'none', 'est', or the names of the series whose first year offset ",
         "is estimated.")
  }

  if(identical(dsem_delta0_spec, "est")) {
    delta0_est <- variables
  } else if(identical(dsem_delta0_spec, "none")) {
    delta0_est <- character(0)
  } else {
    delta0_est <- dsem_delta0_spec
  }

  if(!all(delta0_est %in% variables)) {
    stop("dsem_delta0_spec names series the arrows do not use: ",
         paste(setdiff(delta0_est, variables), collapse = ", "), ". Series here: ",
         paste(variables, collapse = ", "), ".")
  }

  # a linked series needs at least one estimated deviation for the dsem to describe, and the cells
  # fixed by the map inside it enter as known values
  for(s in seq_along(link$name)) {

    map_levels <- dev_map_levels(input_list, link$par[s])
    level_count <- table(map_levels) # how many cells of the whole array sit on each level
    levels_here <- map_levels[link$cell[[s]]]

    if(all(is.na(levels_here))) {
      declared_by <- dsem_declared_by()[link$par[s]]
      set_it <- if(is.na(declared_by)) "Estimate them" else paste0("Set ", declared_by)
      stop("Every deviation of ", link$name[s], " is fixed by the map, so there is nothing for the dsem ",
           "to describe. ", set_it, ", or leave the series out of the arrows.")
    }

    if(any(is.na(levels_here))) {
      collect_message(link$name[s], ": ", sum(is.na(levels_here)), " of ", length(levels_here),
                      " cells are fixed by the map and enter the dsem as known values.")
    }

    levels_here <- stats::na.omit(levels_here)

    if(any(level_count[as.character(levels_here)] > 1)) {
      stop("Deviations of ", link$name[s], " share map levels with other cells. Shared deviations are ",
           "not supported for a linked series.")
    }

  } # end s loop

  # Populate Data List ------------------------------------------------------

  cov_obs <- matrix(NA, n_grid_yrs, n_cov, dimnames = list(grid_years, cov_names)) # [year, covariate], NA where unobserved
  for(k in seq_len(n_cov)) {
    cov_obs[match(dsem_data$year, grid_years), k] <- dsem_data[[cov_names[k]]]
  } # end k loop

  input_list$data$dsem_model <- dsem_model # arrows read from the lines
  input_list$data$dsem_cells <- get_dsem_cells(dsem_model, n_grid_yrs) # where each arrow lands

  # a moderated arrow puts a random effect in the precision, and TMB's atomic sparse log determinant
  # has no second derivative. the flag is read when MakeADFun builds the tape, so set it here
  if(input_list$data$dsem_cells$needs_dense_logdet) {
    set_dsem_logdet_atomic(0)
    collect_message("A moderated arrow puts a random effect in the precision, so TMB's atomic sparse ",
                    "log determinant is switched off for the rest of the session. ",
                    "Put it back with set_dsem_logdet_atomic(1).")
  }

  input_list$data$dsem_n_grid_yrs <- n_grid_yrs
  input_list$data$dsem_var_names <- variables
  for(k in seq_len(n_cov)) {
    check_dsem_cov_support(cov_obs[,k], family_code[k], cov_names[k]) # each family's support, on the observed years
  } # end k loop

  # a known sd per observed year for the fixed-sd normal, on the grid like the observations
  cov_fixed_sd <- matrix(NA, n_grid_yrs, n_cov, dimnames = list(grid_years, cov_names))

  for(k in which(family_code == 5)) {

    cov_fixed_sd[match(dsem_fixed_sd$year, grid_years),k] <- dsem_fixed_sd[[cov_names[k]]]
    seen <- !is.na(cov_obs[,k]) # the years this covariate is observed in

    if(any(is.na(cov_fixed_sd[seen,k]) | cov_fixed_sd[seen,k] <= 0)) {
      stop("Covariate ", cov_names[k], " is gaussian_fixed_sd and needs a positive sd in dsem_fixed_sd ",
           "for every observed year.")
    }

  } # end k loop

  # a fixed family hands the observed value straight to the cell, and a series with an sd of zero has its
  # cell worked out from the arrows, so the two cannot both set the same year
  fixed_project <- which(family_code == 0 & dsem_model$project_k[match(cov_names, variables)] & colSums(!is.na(cov_obs)) > 0)

  if(length(fixed_project) > 0) {
    stop("These covariates have an sd of zero and observations under dsem_family = 'fixed': ",
         paste(cov_names[fixed_project], collapse = ", "), ". The arrows already set those cells, so give ",
         "them a family with a measurement sd ('normal', 'lognormal') or an sd line of their own.")
  }

  input_list$data$dsem_cov_obs <- cov_obs
  input_list$data$dsem_cov_link <- link_code
  input_list$data$dsem_cov_fixed_sd <- cov_fixed_sd
  input_list$data$dsem_cov_var_idx <- match(cov_names, variables) # grid column of each covariate
  input_list$data$dsem_cov_family <- family_code
  input_list$data$dsem_link_par <- link$par # parameter array each linked series reads
  input_list$data$dsem_link_col <- link_col # its grid column
  input_list$data$dsem_link_row <- link$grid_row # the grid rows that array reaches
  input_list$data$dsem_link_cell <- link$cell # where those rows sit in the flattened array
  input_list$data$dsem_link_idx <- link$idx # the index each series sits at, so a resize can rebuild the cells
  input_list$data$dsem_link_yr_dim <- link$yr_dim # which dim of that array is years
  input_list$data$dsem_link_sd_arrow <- get_dsem_link_sd_arrow(dsem_model, link_col) # each series' own sd line, 0 when moderated

  # a solved series has no innovation, so its value is whatever the arrows give it. leaving the deviation
  # parameter free would put a second, unpenalized copy of it behind the computed one
  fillable <- q_dev_par_names() # the arrays the objective works out before the observations

  for(s in which(dsem_model$project_k[link_col])) {

    par_name <- link$par[s]

    if(!par_name %in% fillable) {
      stop(link$name[s], " has an sd of zero, which makes it a function of its covariates rather than ",
           "a deviation with a density. ", par_name, " is built before the dsem runs, so nothing would ",
           "write that function into it and the deviations would stay at zero. Give the series an sd ",
           "line, or use a zero sd only on a catchability series.")
    }

    map_par <- dev_map_levels(input_list, par_name)
    map_par[link$cell[[s]]] <- NA # the computed cells are no longer parameters
    input_list$map[[par_name]] <- factor(renumber_map_levels(array(map_par, dim = dim(input_list$par[[par_name]]))))
    collect_message(link$name[s], " has an sd of zero, so its deviations are worked out from the arrows and the parameter is fixed.")

  } # end s loop

  # the arrows take over the recruitment deviations' density, which leaves a walk or an ar1 penalty
  # switched off with its correlation and its own centering unread, so refuse the pairing outright
  rec_linked <- any(link$par == "ln_RecDevs")
  if(rec_linked && isTRUE(input_list$data$RecDevs_model %in% c(2, 3))) {
    stop("A recruitment series under the arrows takes its density from them, so RecDevs_model = '",
         c("rw", "ar1")[input_list$data$RecDevs_model - 1], "' would be switched off and its correlation left unread. ",
         "Use RecDevs_model = 'dsem' and write the process as arrows: a lagged self path of 1 is a random walk, ",
         "and a self path of rho is an ar1.")
  }

  # a declared recruitment series hands its sd to sigmaR, which the initial age deviations read, so it needs one of its own
  if("rec" %in% input_list$data$dsem_declared) {

    rec_series <- which(link$par == "ln_RecDevs")

    if(any(dsem_model$project_k[link_col[rec_series]])) {
      stop("A recruitment series declared 'dsem' has its sd fixed at zero, so nothing stands in for ",
           "sigmaR, which the initial age deviations read. Give it an sd line.")
    }

    # a moderated sd changes year to year, so there is no one variance to center the deviations on. the
    # initial ages, born before the grid, have no defensible one at all. the spread is still taken from the
    # arrows, at the moderator's mean, but the correction has to be off
    for(s in rec_series) {

      if(input_list$data$dsem_link_sd_arrow[s] != 0) next

      if(!isTRUE(input_list$data$bias_correct_pe == 0)) {
        stop(link$name[s], "'s sd is moderated, so its variance moves year to year and there is no one ",
             "value to bias correct on, least of all for the initial ages born before the grid starts. ",
             "Set bias_correct_pe = 'none' in Setup_Mod_Dim, or give the series a plain sd line.")
      }

      collect_message(link$name[s], "'s sd is moderated, so no sd line stands in for sigmaR. The initial age ",
                      "deviations read the series' settled marginal variance, taken with every moderator at ",
                      "its mean, and take no bias correction.")

    } # end s loop

  } # end if recruitment is declared

  input_list$data$dsem_delta0_use <- as.integer(length(delta0_est) > 0)

  # Populate Parameter List -------------------------------------------------

  arrows <- dsem_model$arrows
  beta_start <- arrows$start[match(dsem_model$beta_names, arrows$name)]
  sd_start <- arrows$start[match(dsem_model$ln_sd_names, arrows$name)]

  series_mean <- rep(0, n_var) # a linked series sits under its process' own level parameter

  # each covariate starts at its observed mean through its link, which is the scale the arrows work on
  for(k in seq_len(n_cov)) {
    series_mean[match(cov_names[k], variables)] <- dsem_cov_link_mean(cov_obs[,k], family_code[k], link_code[k])
  } # end k loop

  if(!is.null(mu_given)) series_mean[match(names(mu_given), variables)] <- mu_given

  # zero is a convention, not a measurement, so an uncentered covariate held there reads as one long excursion
  if(mu_zero) {
    for(k in seq_len(n_cov)) {
      if(link_code[k] != 0) next # a covariate on another link kept its observed mean, so it is not at risk
      obs_mean <- dsem_cov_link_mean(cov_obs[,k], family_code[k], link_code[k])
      obs_sd <- stats::sd(cov_obs[,k], na.rm = TRUE)
      # a slow series wanders, so its sample mean sits a way off zero by chance; three spreads is well
      # past that drift and well short of a covariate that was never centered at all
      if(!is.finite(obs_sd) || obs_sd <= 0 || abs(obs_mean) <= 3 * obs_sd) next
      warning(cov_names[k], " has an observed mean of ", signif(obs_mean, 3), " against a spread of ",
              signif(obs_sd, 3), ", so it looks like it was never centered, and dsem_mu_spec holds every ",
              "identity-link covariate at zero by default. Center it, or pass dsem_mu_spec = 'fix' to hold ",
              "it at its observed mean instead.", call. = FALSE)
    } # end k loop
  } # end if the means are held at zero

  input_list$par$dsem_beta <- ifelse(is.na(beta_start), 0, beta_start) # paths start at no effect
  input_list$par$ln_dsem_sd <- log(ifelse(is.na(sd_start), 1, sd_start)) # sds start at one
  input_list$par$dsem_mu <- series_mean
  input_list$par$dsem_x <- matrix(rep(series_mean, each = n_grid_yrs), n_grid_yrs, n_var) # [year, series], one column per series

  for(k in seq_len(n_cov)) {
    seen <- !is.na(cov_obs[,k]) & family_code[k] %in% c(0, 1, 5) & link_code[k] == 0 # a link-scale covariate starts every cell at its mean instead
    input_list$par$dsem_x[seen,match(cov_names[k], variables)] <- cov_obs[seen,k]
  } # end k loop

  # observation error starts at half the observed spread, on each family's own scale
  input_list$par$ln_dsem_obs_sd <- rep(0, n_cov)
  for(k in seq_len(n_cov)) {
    input_list$par$ln_dsem_obs_sd[k] <- dsem_cov_sd_start(cov_obs[,k], family_code[k])
  } # end k loop
  input_list$par$logit_dsem_tweedie_p <- rep(0, n_cov) # power 1.5
  input_list$par$dsem_delta0 <- rep(0, n_var)

  # under the diagonal form the innovation variance is what the sd line leaves after the paths, and a path can
  # leave nothing, since a random walk's cells sit at or past any fixed spread from year two on. check at the start
  if(dsem_variance != "conditional") {

    start_parts <- get_dsem_matrices(input_list$par$dsem_beta, input_list$par$ln_dsem_sd, dsem_model, input_list$data$dsem_cells)

    # every cell's variance under the solved innovations. an innovation sd of zero or NaN makes the
    # precision singular, so the solve is guarded and a failure reads as no room left
    start_var <- tryCatch({
      Q_start <- Matrix::t(start_parts$IminusB) %*% start_parts$Vinv %*% start_parts$IminusB # precision at the starting values
      as.numeric(Matrix::diag(Matrix::solve(Q_start))) # its inverse diagonal is each cell's variance
    }, error = function(e) rep(NaN, n_grid_yrs * n_var))
    if(!is.null(start_parts$sd_cell)) start_var[!is.finite(as.numeric(start_parts$sd_cell)) | as.numeric(start_parts$sd_cell) <= 0] <- NaN

    no_room <- which(!is.finite(start_var))

    if(length(no_room) > 0) {
      where <- paste0(variables[(no_room - 1) %/% n_grid_yrs + 1], " in grid year ", (no_room - 1) %% n_grid_yrs + 1)
      stop("dsem_variance = '", dsem_variance, "' reads each sd line as the series' marginal sd, and at ",
           "the starting values the paths alone carry these cells to or past that spread, so no ",
           "innovation variance is left: ", paste(utils::head(where, 5), collapse = "; "),
           if(length(where) > 5) "; ..." else "", ". A random walk cannot be written under this form. ",
           "Use an autoregressive path with |rho| < 1, or dsem_variance = 'conditional'.")
    }

    # what each series' sd line asks for, which the marginal form has to land on
    is_sd <- arrows$type == "sd"
    est_line <- !is.na(arrows$name[is_sd]) # an estimated line reads its parameter, a fixed one its own value
    sd_line <- arrows$start[is_sd]
    sd_line[est_line] <- exp(input_list$par$ln_dsem_sd)[arrows$par[is_sd][est_line]]
    target_var <- rep(sd_line[match(variables, arrows$to[is_sd])]^2, each = n_grid_yrs)
    miss <- max(abs(start_var - target_var) / target_var)

    if(dsem_variance == "marginal" && miss > 1e-6) {
      stop("dsem_variance = 'marginal' did not land every cell on its sd line at the starting values ",
           "(largest relative miss ", signif(miss, 3), "). The covariance lines are too strong for the ",
           "fixed point to settle; use dsem_variance = 'diagonal' or 'conditional'.")
    }

    approx_note <- "" # the diagonal form only lands on the sd lines exactly without covariance lines
    if(dsem_variance == "diagonal" && any(arrows$type == "cov")) {
      approx_note <- paste0(" (with covariance lines the diagonal form is approximate: largest relative ",
                            "miss at the start ", signif(miss, 3), ")")
    }

    collect_message("dsem_variance = '", dsem_variance, "': each sd line is the marginal sd of its ",
                    "series, and the innovation sd is solved for year by year", approx_note, ".")

  } # end if an sd line is a marginal sd

  # whether each linked series settles on one variance, which is what the initial age deviations can be held
  # at. a moderated sd moves with its moderator and a lagged self path of one or more never settles, so those
  # fall back to ln_sigmaR, the prior the user set for exactly this
  input_list$data$dsem_link_settles <- get_dsem_link_settles(dsem_model, link_col, input_list$data$dsem_link_sd_arrow)

  # under the conditional form the correction reads each cell's marginal variance, not the sd line
  if(dsem_variance == "conditional" && any(link$par == "ln_RecDevs")) {

    rec_vars <- variables[link_col[link$par == "ln_RecDevs"]]
    rec_paths <- arrows$type == "path" & arrows$to %in% rec_vars

    if(any(rec_paths)) {
      collect_message("dsem_variance = 'conditional' with a path into recruitment: the lognormal correction is half each ",
                      "cell's marginal variance under the arrows (dsem_margvar_grid), not half the sd line squared.")
    }

  } # end if a path points into recruitment

  # Mapping Options ---------------------------------------------------------

  input_list$map$dsem_beta <- factor(seq_along(input_list$par$dsem_beta)) # a fixed arrow (NA name) has no parameter here
  input_list$map$ln_dsem_sd <- factor(seq_along(input_list$par$ln_dsem_sd))

  map_mu <- rep(NA, n_var) # a linked series' mean stays at zero
  map_mu[match(mu_est, variables)] <- seq_along(mu_est)
  input_list$map$dsem_mu <- factor(map_mu)

  # a cell is estimated here only when nothing else sets it, so not a known covariate or a linked deviation.
  # rows before a linked series starts sit at its mean, so the first live year starts the way dsem starts a series
  map_x <- array(1:(n_grid_yrs * n_var), dim = c(n_grid_yrs, n_var))
  for(k in seq_len(n_cov)) {
    if(family_code[k] == 0) map_x[!is.na(cov_obs[,k]), match(cov_names[k], variables)] <- NA
  } # end k loop
  for(s in seq_along(link$name)) {
    map_x[c(seq_len(min(link$grid_row[[s]]) - 1), link$grid_row[[s]]), link_col[s]] <- NA
  } # end s loop
  map_x[, dsem_model$project_k] <- NA # a solved cell comes from the arrows, so it needs no parameter of its own
  input_list$map$dsem_x <- factor(map_x)

  # the values the dsem is given rather than estimating, which are a covariate's observed years, and the years
  # before a linked series starts, which sit at its mean
  x_known <- matrix(FALSE, n_grid_yrs, n_var)
  for(k in seq_len(n_cov)) {
    x_known[!is.na(cov_obs[,k]), match(cov_names[k], variables)] <- TRUE
  } # end k loop
  for(s in seq_along(link$name)) {
    x_known[seq_len(min(link$grid_row[[s]]) - 1), link_col[s]] <- TRUE
  } # end s loop
  x_known[, dsem_model$project_k] <- FALSE # a solved cell is always worked out from the arrows, whatever is observed of it
  input_list$data$dsem_x_known <- x_known

  input_list$map$ln_dsem_obs_sd <- factor(ifelse(family_code %in% c(1, 4, 6, 7), seq_len(n_cov), NA)) # normal, gamma, lognormal, tweedie
  input_list$map$logit_dsem_tweedie_p <- factor(ifelse(family_code == 7, seq_len(n_cov), NA))

  map_delta0 <- rep(NA, n_var)
  map_delta0[match(delta0_est, variables)] <- seq_along(delta0_est)
  input_list$map$dsem_delta0 <- factor(map_delta0)

  # Print Messages ----------------------------------------------------------

  collect_message("DSEM series: ", paste(variables, collapse = ", "))
  collect_message("DSEM grid: ", n_grid_yrs, " years, ", n_var, " series, ", nrow(arrows), " arrows")
  collect_message("Deviations linked (their own penalty comes off in sync_dev_map_data): ", paste(link$name, collapse = ", "))

  for(s in seq_along(link$name)) {
    short <- setdiff(1:n_grid_yrs, link$grid_row[[s]]) # grid years this series does not reach
    if(length(short) > 0) {
      collect_message(link$name[s], " reaches ", length(link$grid_row[[s]]), " of ", n_grid_yrs,
                      " grid years, so ", grid_years[min(short)], " onward is forecast by the dsem. ",
                      "Fix those rows in map$dsem_x if that is not wanted.")
    }
  } # end s loop

  # every estimated cell of an array linked leaves its sigma read by nothing through that penalty; the module's
  # own declaration fixes the sigma, so an estimated one here is a setup that was never told
  declaration_of <- dsem_declared_by()

  for(par_name in unique(link$par)) {

    sigma_par <- link$sigma_par[match(par_name, link$par)]
    map_levels <- dev_map_levels(input_list, par_name)
    all_linked <- length(setdiff(which(!is.na(map_levels)), unlist(link$cell[link$par == par_name]))) == 0
    sigma_estimated <- !is.na(sigma_par) && !is.null(input_list$map[[sigma_par]]) && any(!is.na(input_list$map[[sigma_par]]))

    if(all_linked && sigma_estimated) {
      stop("Every estimated ", par_name, " cell is linked, so nothing reads ", sigma_par, " through that ",
           "penalty any more, yet it is still estimated. Declare ", declaration_of[[par_name]],
           ", which fixes it, or fix it yourself.")
    }

  } # end par_name loop

  collect_message("DSEM means estimated: ", if(length(mu_est) == 0) "none" else paste(mu_est, collapse = ", "))
  if(length(delta0_est) > 0) collect_message("DSEM first year offsets estimated: ", paste(delta0_est, collapse = ", "))
  if(input_list$verbose) {
    for(msg in messages_list) {
      message(msg)
    } # end msg loop
  }

  return(input_list)

} # end function

#' Get the names of the deviation series a dsem can link
#'
#' Writes the names of deviation series from array indices, for use in arrow lines. A series
#' is one time series of deviations at fixed indices of every dimension but the year, so
#' recruitment in three regions is three series, \code{rec_Pop_1_Region_1} through
#' \code{rec_Pop_1_Region_3}.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}, after the
#'   setup function for that process.
#' @param process Deviations to name (required). Options are \code{"rec"}, \code{"growth"},
#'   \code{"growth_semipar"}, \code{"NAA"}, \code{"move"}, \code{"fish_q"} and
#'   \code{"srv_q"}.
#' @param ... Indices to keep, named by dimension in any case: \code{pop}, \code{region},
#'   \code{from}, \code{to}, \code{seas}, \code{age}, \code{sex}, \code{par} or
#'   \code{fleet}, whichever the process has. These are array indices, so \code{age = 3} is
#'   the third model age, and a dimension left out keeps every level. Under CTMC movement,
#'   \code{to} has one level and \code{from} is the region itself.
#' @param estimated Whether to leave out series the map fixes, which an arrow has no
#'   parameter to link (default = \code{TRUE}).
#'
#' @return Character vector of series names, in the order \code{\link{Setup_Mod_DSEM}} reads
#'   them, and empty when the model has no such series (such as movement with one region).
#'
#' @seealso \code{\link{Setup_Mod_DSEM}}
#'
#' @export dsem_series
#'
#' @examples
#' \dontrun{
#'   dsem_series(input_list, "rec")                          # every recruitment series
#'   s <- dsem_series(input_list, "move", from = 1, to = 2)   # one exchange, every age
#'   paste0(s, " <-> ", s, ", 0, sd_move")                    # arrow lines sharing one sd
#' }
dsem_series <- function(input_list,
                        process,
                        ...,
                        estimated = TRUE) {

  # Input Validation --------------------------------------------------------
  process_table <- dsem_process_table() # one entry per process, naming its array and that array's dims
  process_labels <- rep("", length(process_table))
  for(i in seq_along(process_table)) {
    process_labels[i] <- process_table[[i]]$label
  } # end i loop
  if(!is.character(process) || length(process) != 1 || !process %in% process_labels) {
    stop("process should be one of: ", paste(process_labels, collapse = ", "), ".")
  }
  entry <- process_table[[match(process, process_labels)]]
  name_dims <- setdiff(entry$dim_names, "Yr") # the dims a series name spells out, in the order it writes them
  filters <- list(...) # one vector of indices per dim being filtered
  if(length(filters) > 0 && (is.null(names(filters)) || any(names(filters) == ""))) {
    stop("Name every filter by its dim: ", paste(tolower(name_dims), collapse = ", "), ".")
  }
  filter_dim <- match(tolower(names(filters)), tolower(name_dims)) # the dim each filter picks on
  if(any(is.na(filter_dim))) {
    stop("'", paste(names(filters)[is.na(filter_dim)], collapse = "', '"), "' is not a dim of the ",
         process, " series. Dims: ", paste(tolower(name_dims), collapse = ", "), ".")
  }

  if(anyDuplicated(filter_dim)) stop("A dim is filtered twice. Give each dim one vector of indices.")
  dev_array <- input_list$par[[entry$par]] # the deviations this process estimates
  if(is.null(dev_array)) return(character(0)) # the model does not have the process at all
  n_levels <- dim(dev_array)[match(name_dims, entry$dim_names)] # levels each named dim has

  for(k in seq_along(filters)) {
    filter_idx <- filters[[k]] # the indices asked for on this dim
    if(!is.numeric(filter_idx) || any(filter_idx != round(filter_idx)) ||
       any(filter_idx < 1) || any(filter_idx > n_levels[filter_dim[k]])) {
      stop(names(filters)[k], " should be whole indices from 1 to ", n_levels[filter_dim[k]],
           ", the levels that dim has in ", entry$par, ".")
    }

  } # end k loop

  # Every Series the Array Has ----------------------------------------------
  n_grid_yrs <- length(input_list$data$years) + input_list$data$n_proj_yrs_devs # rows of the dsem grid
  all_series <- get_dsem_link(input_list, process, "", n_grid_yrs) # empty arrow text, so nothing is linked yet
  series_names <- all_series$offered # one name per series, in the order Setup_Mod_DSEM reads them
  series_index <- all_series$offered_idx # the array index each name sits at, in the array's own dim order
  series_cells <- all_series$offered_cell # where a series' years sit in the flattened array
  map_levels <- dev_map_levels(input_list, entry$par) # NA at a cell the map fixes

  # Keep the Series Asked For -----------------------------------------------
  keep <- rep(TRUE, length(series_names))
  for(s in seq_along(series_names)) {
    series_idx <- series_index[[s]][match(name_dims, entry$dim_names)] # this series' index per named dim
    for(k in seq_along(filters)) {
      if(!series_idx[filter_dim[k]] %in% filters[[k]]) keep[s] <- FALSE # a filter leaves this index out
    } # end k loop
    # nothing for an arrow to link when the map fixes the series in every year
    if(estimated && keep[s] && all(is.na(map_levels[series_cells[[s]]]))) keep[s] <- FALSE
  } # end s loop

  return(series_names[keep])

} # end function

#' Gates on a linked recruitment series
#'
#' Helper functions read by both the objective and the operating model, so the two cannot
#' decide differently. \code{dsem_rec_margvar_on} says the arrows' marginal variance stands
#' in for an iid recruitment penalty (which the initial age deviations use), and
#' \code{dsem_rec_correction_on} says the lognormal correction is also applied. The bias
#' ramp has no part in either, since a linked deviation is a random effect that takes the
#' whole correction or none.
#'
#' @param rec_linked Whether any series is linked to \code{ln_RecDevs}.
#' @param RecDevs_model Form of the recruitment deviations, \code{1} for iid (a declared
#'   dsem stores \code{1}).
#' @param RecDevs_pen_center \code{1} when the penalty is centered on the deviations' own
#'   mean, which leaves nothing to correct.
#' @param bias_correct_pe \code{0} for no correction.
#'
#' @return \code{TRUE} when the gate is open.
#'
#' @name dsem_rec_gates
#' @keywords internal
NULL

#' @rdname dsem_rec_gates
#' @keywords internal
dsem_rec_margvar_on <- function(rec_linked,
                                RecDevs_model) {

  return(isTRUE(rec_linked) && isTRUE(RecDevs_model == 1))

} # end function

#' @rdname dsem_rec_gates
#' @keywords internal
dsem_rec_correction_on <- function(rec_linked,
                                   RecDevs_model,
                                   RecDevs_pen_center,
                                   bias_correct_pe) {

  return(dsem_rec_margvar_on(rec_linked, RecDevs_model) &&
           !isTRUE(RecDevs_pen_center == 1) &&
           !isTRUE(bias_correct_pe == 0))

} # end function
