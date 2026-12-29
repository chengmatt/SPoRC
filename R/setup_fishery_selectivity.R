# Stage 1 of 3: model setup
#
# Fishery selectivity, retention and catchability inputs, with Setup_Mod_Fishsel_and_Q for the gear's
# selectivity on the stock, Setup_Mod_Retsel for what fraction of encountered fish are kept.

#' Set up fishery retention
#'
#' Sets up the retention forms, time blocks, continuous time variation, deviations and
#' parameters. Called by \code{\link{Setup_Mod_Fishsel_and_Q}}, where the arguments are
#' described in more detail.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param cont_tv_ret_sel Continuous time variation in retention for each fleet, specified
#'   as \code{"<type>_Fleet_<f>"}. Options: \code{"none"}, \code{"iid"}, \code{"rw"},
#'   \code{"3dmarg"}, \code{"3dcond"} or \code{"2dar1"}.
#' @param ret_sel_blocks Retention time blocks for each fleet, specified as
#'   \code{"none_Fleet_<f>"} or \code{"Block_<b>_Year_<start>-<end>_Fleet_<f>"}.
#' @param ret_sel_model Retention form for each fleet (and block), with the same options as
#'   \code{fish_sel_model} in \code{\link{Setup_Mod_Fishsel_and_Q}}.
#' @param retsel_pe_pars_spec How the retention process error parameters are estimated for
#'   each fleet.
#' @param ret_fixed_sel_pars_spec How the retention parameters are estimated for each fleet.
#' @param ret_sel_devs_spec How the retention deviations are estimated for each fleet.
#' @param ret_sel_corr_opt_semipar Which retention correlations are turned off under
#'   semi-parametric time variation, one per fleet.
#' @param Use_ret_selex_prior Whether priors are used on the retention parameters, \code{0}
#'   or \code{1}.
#' @param ret_selex_prior Data frame of retention priors, as \code{fish_selex_prior} in
#'   \code{\link{Setup_Mod_Fishsel_and_Q}}.
#' @param retsel_devs_shared_bins List of bins that share one retention deviation series.
#' @param ret_selex_type Whether retention is age or length based. Options: \code{"age"}
#'   (\code{0}) or \code{"length"} (\code{1}).
#' @param use_fixed_ret_sel Whether retention is fixed at \code{ret_sel_input} for each
#'   fleet, \code{0} or \code{1}.
#' @param ret_sel_input Fixed retention
#'   \code{[n_pop x n_regions x n_years x n_seas x n_bins x n_sexes x n_fish_fleets]}.
#' @param ret_sel_bin_dev_bins List with one element per fleet of the bins that take a
#'   freely estimated value each year, or \code{NULL} for none (default = \code{NULL}).
#' @param cont_tv_retsel_bin_devs Process error for the \code{ret_sel_bin_dev_bins}
#'   deviations for each fleet (default = \code{"none"}). Options: \code{"none"},
#'   \code{"iid"} or \code{"rw"}.
#' @param retsel_pe_wt Weight on the retention process error likelihood for each fleet
#'   (default = \code{1}).
#' @param retsel_rw_init_sigma Standard deviation for the first year of a random walk on
#'   retention for each fleet (default = \code{5}). \code{NA} starts the walk at zero.
#' @param retsel_dont_est_dev_first Whether the retention deviations start in year 2 for
#'   each fleet (default = \code{0}). Options: \code{0} (no) or \code{1} (yes).
#' @param ret_sel_nonpar_est_bins Bins that share a parameter in non-parametric retention,
#'   by fleet and block.
#' @param ret_sel_sex_offset How retention is linked across sexes for each fleet
#'   (default = \code{"none"}), as \code{fish_sel_sex_offset} in
#'   \code{\link{Setup_Mod_Fishsel_and_Q}}.
#' @param ret_sel_mean_std Whether semi-parametric retention is divided by its mean over all
#'   fitted years and bins for each fleet (default = \code{"all_years"}), as
#'   \code{fish_sel_mean_std} in \code{\link{Setup_Mod_Fishsel_and_Q}}.
#' @param ... Optional starting values for the retention parameters and deviations.
#'
#' @return Updated \code{input_list} with retention data, parameters and mapping.
#'
#' @keywords internal
#' @importFrom stringr str_detect
#' @family Model Setup
Setup_Mod_Retsel <- function(
  input_list,
  cont_tv_ret_sel,
  ret_sel_blocks,
  ret_sel_model,
  retsel_pe_pars_spec,
  ret_fixed_sel_pars_spec,
  ret_sel_devs_spec,
  ret_sel_corr_opt_semipar,
  Use_ret_selex_prior,
  ret_selex_prior,
  retsel_devs_shared_bins,
  ret_selex_type,
  use_fixed_ret_sel,
  ret_sel_input,
  ret_sel_bin_dev_bins = NULL,
  cont_tv_retsel_bin_devs = rep("none", input_list$data$n_fish_fleets),
  retsel_pe_wt = rep(1, input_list$data$n_fish_fleets),
  retsel_rw_init_sigma = rep(5, input_list$data$n_fish_fleets),
  retsel_dont_est_dev_first = rep(0, input_list$data$n_fish_fleets),
  ret_sel_nonpar_est_bins,
  ret_sel_sex_offset = rep("none", input_list$data$n_fish_fleets),
  ret_sel_mean_std = rep("all_years", input_list$data$n_fish_fleets),
  ...
) {

  messages_list <<- character(0) # string to attach to for printing messages
  starting_values <- list(...)
  if(input_list$store_config) input_list$config$Setup_Mod_Fishsel_and_Q <- c(input_list$config$Setup_Mod_Fishsel_and_Q, mget(names(formals()))[-1])

  # ret_selex_type can be a name or an integer code
  ret_selex_type <- convert_to_name(ret_selex_type, c(age = 0, length = 1), "ret_selex_type")

  # get dimensions
  n_yrs <- length(input_list$data$years) # number of years
  n_regions <- input_list$data$n_regions # number of regions
  n_fish_fleets <- input_list$data$n_fish_fleets # number of fishery fleets
  n_pop <- input_list$data$n_pop # number of populations
  n_seas <- input_list$data$n_seas # number of seasons
  n_sexes <- input_list$data$n_sexes # number of sexes
  n_ages <- length(input_list$data$ages) # number of ages
  n_lens <- length(input_list$data$lens) # number of length bins

  # Input Validation --------------------------------------------------------
  # Continuous Selectivity Deviations
  check_fleet_spec_length(retsel_pe_pars_spec, n_fish_fleets, "retsel_pe_pars_spec", allow_null = TRUE)
  check_fleet_spec_length(ret_sel_devs_spec, n_fish_fleets, "ret_sel_devs_spec", allow_null = TRUE)
  check_fleet_spec_length(ret_sel_corr_opt_semipar, n_fish_fleets, "ret_sel_corr_opt_semipar", allow_null = TRUE)

  # A short vector here is read per fleet in the objective, so a length mismatch
  # silently becomes NA rather than being recycled.
  check_fleet_spec_length(retsel_pe_wt, n_fish_fleets, "retsel_pe_wt")
  check_fleet_spec_length(retsel_rw_init_sigma, n_fish_fleets, "retsel_rw_init_sigma")
  check_fleet_spec_length(retsel_dont_est_dev_first, n_fish_fleets, "retsel_dont_est_dev_first")
  if(!all(retsel_dont_est_dev_first %in% c(0, 1))) stop("retsel_dont_est_dev_first must be 0 or 1 for every fleet")

  # Selectivity Priors
  if(!Use_ret_selex_prior %in% c(0,1)) stop("Values for Use_ret_selex_prior are not valid. They are == 0 (don't use prior), or == 1 (use prior)")
  # Checking selectivity priors
  if(Use_ret_selex_prior == 1) {
    required_cols <- c("region", "fleet", "block", "sex", "par", "mu", "sd")
    missing_cols <- setdiff(required_cols, names(ret_selex_prior))
    if(length(missing_cols) > 0) {
      stop("ret_selex_prior is missing required columns: ", paste(missing_cols, collapse = ", "))
    }
  }
  collect_message("Retained Fishery Selectivity priors are: ", ifelse(Use_ret_selex_prior == 0, "Not Used", "Used"))

  if(any(use_fixed_ret_sel == 1) && is.null(ret_sel_input)) stop("ret_sel_input is NULL, please provide an input array.")
  if(any(use_fixed_ret_sel == 1) && ret_selex_type == 'age') check_data_dimensions(
    ret_sel_input,
    n_pop = n_pop,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_ages = n_ages,
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'ret_sel_input_age'
  )
  if(any(use_fixed_ret_sel == 1) && ret_selex_type == 'length') check_data_dimensions(
    ret_sel_input,
    n_pop = n_pop,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_lens = n_lens,
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'ret_sel_input_len'
  )

  # Selectivity Options -----------------------------------------------------
  # the bins are kept as well as how many there are, because the starting values further down are
  # stated on the bin scale
  if(ret_selex_type == 'age') {
    ret_selex_type <- 0
    ret_sel_bin_vec <- input_list$data$ages
    collect_message("Retained Fishery Selectivity is aged-based.")
  } else if(ret_selex_type == 'length') {
    if(input_list$data$fit_lengths == 0) {
      stop("Length composition data are not fit, but retained selectivity is length-based. This is not allowed. Please change to a valid option (either fit lengths or use age-based selectivity).")
    }
    ret_selex_type <- 1
    ret_sel_bin_vec <- input_list$data$lens
    collect_message("Retained Fishery Selectivity is length-based")
  } else {
    stop("ret_selex_type must be 'age' or 'length', but was: ", ret_selex_type)
  }

  bins <- length(ret_sel_bin_vec)


  # Continuous Retained Time-Varying Selectivity Options -----------------------------
  cont_tv_ret_sel_mat <- array(NA, dim = c(n_regions, n_fish_fleets))
  cont_tv_map <- data.frame(type = c("none", "iid", "rw", "3dmarg", "3dcond", "2dar1"), num = c(0,1,2,3,4,5)) # set up values we map to

  for(i in seq_along(cont_tv_ret_sel)) {
    # Extract out components from list
    tmp <- cont_tv_ret_sel[i]
    tmp_vec <- unlist(strsplit(tmp, "_"))
    cont_tv_type <- tmp_vec[1] # get continuous selex type
    fleet <- as.numeric(tmp_vec[3]) # extract fleet index

    # Validate options
    if(!fleet %in% c(1:n_fish_fleets)) stop("Invalid fleet specified for cont_tv_ret_sel This needs to be specified as timevarytype_Fleet_x")
    if(!cont_tv_type %in% c(cont_tv_map$type)) {
      stop("cont_tv_ret_sel is not correctly specified. This needs to be one of these: none, iid, rw, 3dmarg, 3dcond, 2dar1 (the timevarytypes) and specified as timevarytype_Fleet_x")
    }

    # Input options
    cont_tv_ret_sel_mat[,fleet] <- cont_tv_map$num[which(cont_tv_map$type == cont_tv_type)]
    collect_message("Continuous retained fishery time-varying selectivity specified as: ", cont_tv_type, " for fishery fleet ", fleet)
  } # end i loop

  if(any(cont_tv_ret_sel_mat > 0) && (is.null(retsel_pe_pars_spec) || is.null(ret_sel_devs_spec))) {
    stop("Continuous time-varying selectivity specified, but retsel_pe_pars_spec and/or ret_sel_devs_spec is NULL (i.e., not specified)!")
  }

  # Blocked Retained Time-Varying Selectivity Options --------------------------------
  ret_sel_blocks_arr <- array(NA, dim = c(n_regions, n_yrs, n_fish_fleets))
  for(i in seq_along(ret_sel_blocks)) {

    # Extract out components from list
    tmp <- ret_sel_blocks[i]
    tmp_vec <- unlist(strsplit(tmp, "_"))

    # Validate options
    if(!tmp_vec[1] %in% c("none", "Block")) {
      stop("Retained Fishery Selectivity Blocks not correctly specified. This should be either none_Fleet_x or Block_x_Year_x-y_Fleet_x")
    }

    # extract out fleets if constant
    if(tmp_vec[1] == "none") {
      fleet <- as.numeric(tmp_vec[3]) # get fleet number
      ret_sel_blocks_arr[,,fleet] <- 1 # input only 1 fishery time block
    }

    if(tmp_vec[1] == "Block") {

      block_val <- as.numeric(tmp_vec[2]) # get block value
      fleet <- as.numeric(tmp_vec[6]) # extract fleet index

      # get year ranges
      if(!str_detect(tmp, "terminal")) { # if not terminal year
        year_range <- as.numeric(unlist(strsplit(tmp_vec[4], "-")))
        years <- year_range[1]:year_range[2] # get sequence of years
      } else { # if terminal year
        year_range <- unlist(strsplit(tmp_vec[4], '-'))[1] # get year range
        years <- as.numeric(year_range):n_yrs # get sequence of years
      }

      ret_sel_blocks_arr[,years,fleet] <- block_val
    }

  } # end i loop

  if(any(is.na(ret_sel_blocks_arr))) {
    stop("Retained Fishery Selectivtiy Blocks are returning an NA. Did you forget to specify the year range of ret_sel_blocks?")
  }
  for(f in 1:n_fish_fleets) {
    collect_message(paste("Retained Fishery Selectivity Time Blocks for fishery", f, "is specified at:", length(unique(ret_sel_blocks_arr[,,f]))))
  } # end f loop

  # Retained Selectivity Functional Forms --------------------------------------------
  # set up values we can map to
  sel_map <- data.frame(sel = c('logist1', "gamma", "exponential", "logist2", "dbnrml", 'nonpar', 'asymplogist1',
                                "asymplogist2", "bicubic", "nonparlog", "nonparfree", "desclogist1", "dbllogist1"),
                        num = c(0,1,2,3,4,5,6,7,8,9,10,11,12))
  ret_sel_model_arr <- array(NA, dim = c(n_regions, n_yrs, n_fish_fleets))
  # number of bin nodes, only set where ret_sel_model == 8 (bicubic)
  ret_sel_bicubic_binnodes_arr <- array(0, dim = c(n_regions, n_yrs, n_fish_fleets))
  # number of year nodes, only set where ret_sel_model == 8 (bicubic)
  ret_sel_bicubic_yrnodes_arr <- array(0, dim = c(n_regions, n_yrs, n_fish_fleets))
  # calendar year the bicubic surface is actually fit from (0 = block's own start year); years before this are edge-kept, matching fish_sel_model's SelStyr
  ret_sel_bicubic_selstyr_arr <- array(0, dim = c(n_regions, n_yrs, n_fish_fleets))
  # number of bins the bicubic surface is actually fit over (0 = all bins); bins beyond this are edge-kept, matching fish_sel_model's NSelBins
  ret_sel_bicubic_nselbins_arr <- array(0, dim = c(n_regions, n_yrs, n_fish_fleets))

  for(i in seq_along(ret_sel_model)) {

    # Extract out retained fishery selectivity components from vector
    tmp_sel_form <- ret_sel_model[i]
    tmp_sel_form_vec <- unlist(strsplit(tmp_sel_form, "_")) # split string
    sel_form <- tmp_sel_form_vec[1] # get selectivity type

    if(sel_form == "bicubic") {
      # bicubic spline, given as bicubic_Bin_<n_bin_nodes>_Yr_<n_yr_nodes>_Fleet_<f>[_Block_<b>][_SelStyr_<year>][_NSelBins_<n>]
      bin_pos <- which(tmp_sel_form_vec == "Bin")
      yr_pos <- which(tmp_sel_form_vec == "Yr")
      fleet_pos <- which(tmp_sel_form_vec == "Fleet")
      block_pos <- which(tmp_sel_form_vec == "Block")
      selstyr_pos <- which(tmp_sel_form_vec == "SelStyr")
      nselbins_pos <- which(tmp_sel_form_vec == "NSelBins")
      if(length(bin_pos) != 1 || length(yr_pos) != 1 || length(fleet_pos) != 1) {
        stop("ret_sel_model 'bicubic' entries must be specified as bicubic_Bin_<n_bin_nodes>_Yr_<n_yr_nodes>_Fleet_<f> or bicubic_Bin_<n_bin_nodes>_Yr_<n_yr_nodes>_Block_<b>_Fleet_<f>, optionally with _SelStyr_<year> and/or _NSelBins_<n>")
      }
      tmp_n_bin_nodes <- suppressWarnings(as.numeric(tmp_sel_form_vec[bin_pos + 1]))
      tmp_n_yr_nodes <- suppressWarnings(as.numeric(tmp_sel_form_vec[yr_pos + 1]))
      tmp_fleet <- suppressWarnings(as.numeric(tmp_sel_form_vec[fleet_pos + 1]))
      if(length(block_pos) == 1) {
        tmp_block <- suppressWarnings(as.numeric(tmp_sel_form_vec[block_pos + 1]))
      } else {
        tmp_block <- NULL
      }
      if(length(selstyr_pos) == 1) {
        tmp_selstyr <- suppressWarnings(as.numeric(tmp_sel_form_vec[selstyr_pos + 1]))
      } else {
        tmp_selstyr <- 0
      }
      if(length(nselbins_pos) == 1) {
        tmp_nselbins <- suppressWarnings(as.numeric(tmp_sel_form_vec[nselbins_pos + 1]))
      } else {
        tmp_nselbins <- 0
      }
      if(is.na(tmp_n_bin_nodes) || tmp_n_bin_nodes < 2) stop("bicubic ret_sel_model requires at least 2 bin nodes (n_bin_nodes >= 2)")
      if(is.na(tmp_n_yr_nodes) || tmp_n_yr_nodes < 1) {
        stop("bicubic ret_sel_model requires at least 1 year node (n_yr_nodes >= 1). Use n_yr_nodes == 1 for a time-invariant bin-only spline.")
      }
      if(length(selstyr_pos) == 1 && (is.na(tmp_selstyr) || !tmp_selstyr %in% input_list$data$years)) {
        stop("bicubic ret_sel_model SelStyr must be a calendar year within the modeled years")
      }
      if(length(nselbins_pos) == 1 && (is.na(tmp_nselbins) || tmp_nselbins < 2 || tmp_nselbins > bins)) {
        stop("bicubic ret_sel_model NSelBins must be an integer between 2 and the total number of bins (ages or lengths)")
      }
    } else {
      # optional _NSelBins_<n> plateau suffix is joined with  _Block_<b> in either order for any parametric form
      fleet_pos <- which(tmp_sel_form_vec == "Fleet")
      block_pos <- which(tmp_sel_form_vec == "Block")
      nselbins_pos <- which(tmp_sel_form_vec == "NSelBins")
      if(length(fleet_pos) != 1) stop("ret_sel_model entries must name their fleet exactly once, as _Fleet_<f>")
      tmp_fleet <- suppressWarnings(as.numeric(tmp_sel_form_vec[fleet_pos + 1]))
      if(length(block_pos) == 1) {
        tmp_block <- suppressWarnings(as.numeric(tmp_sel_form_vec[block_pos + 1]))
      } else {
        tmp_block <- NULL
      }
      if(length(nselbins_pos) == 1) {
        tmp_nselbins <- suppressWarnings(as.numeric(tmp_sel_form_vec[nselbins_pos + 1]))
      } else {
        tmp_nselbins <- 0
      }
      if(length(nselbins_pos) == 1 && (is.na(tmp_nselbins) || tmp_nselbins < 2 || tmp_nselbins > bins)) {
        stop("ret_sel_model NSelBins must be an integer between 2 and the total number of bins (ages or lengths)")
      }
      if(length(nselbins_pos) == 1 && sel_form %in% c("nonpar", "nonparlog", "nonparfree")) {
        stop("ret_sel_model NSelBins is for the parametric forms; a non-parametric form would keep estimating the bins it then overwrites. Group those bins through ret_sel_nonpar_est_bins instead.")
      }
    }

    # validate options
    if(!sel_form %in% c(sel_map$sel)) {
      stop("ret_sel_model is not correctly specified. This needs to be one of these: logist1, gamma, exponential, logist2, dbnrml, nonpar, nonparlog, nonparfree, asymplogist1, asymplogist2, desclogist1, dbllogist1, bicubic (the seltypes) and specified as seltype_Fleet_x")
    }
    if(!tmp_fleet %in% c(1:n_fish_fleets)) {
      stop("Invalid fleet specified for ret_sel_model This needs to be specified as seltype_Fleet_x or seltype_Fleet_x_Block_x (if blocks are specified to change for a fleet)")
    }

    # Input options
    if(is.null(tmp_block)) {
      ret_sel_model_arr[,,tmp_fleet] <- sel_map$num[which(sel_map$sel == sel_form)] # same selectivity form across blocks
      if(sel_form == "bicubic") {
        ret_sel_bicubic_binnodes_arr[,,tmp_fleet] <- tmp_n_bin_nodes
        ret_sel_bicubic_yrnodes_arr[,,tmp_fleet] <- tmp_n_yr_nodes
        ret_sel_bicubic_selstyr_arr[,,tmp_fleet] <- tmp_selstyr
      }
      ret_sel_bicubic_nselbins_arr[,,tmp_fleet] <- tmp_nselbins # plateau bin; read by every form (0 = none)
    } else {
      ret_sel_model_arr <- assign_sel_block(ret_sel_model_arr, ret_sel_blocks_arr, tmp_fleet, tmp_block,
                                           sel_map$num[which(sel_map$sel == sel_form)])
      if(sel_form == "bicubic") {
        ret_sel_bicubic_binnodes_arr <- assign_sel_block(ret_sel_bicubic_binnodes_arr, ret_sel_blocks_arr, tmp_fleet, tmp_block, tmp_n_bin_nodes)
        ret_sel_bicubic_yrnodes_arr <- assign_sel_block(ret_sel_bicubic_yrnodes_arr, ret_sel_blocks_arr, tmp_fleet, tmp_block, tmp_n_yr_nodes)
        ret_sel_bicubic_selstyr_arr <- assign_sel_block(ret_sel_bicubic_selstyr_arr, ret_sel_blocks_arr, tmp_fleet, tmp_block, tmp_selstyr)
      }
      ret_sel_bicubic_nselbins_arr <- assign_sel_block(ret_sel_bicubic_nselbins_arr, ret_sel_blocks_arr, tmp_fleet, tmp_block, tmp_nselbins)
    }
    rm(tmp_block) # remove tmp block to start next loop
    collect_message("Retained Fishery selectivity functional form specified as:", sel_form, " for fishery fleet ", tmp_fleet)
  } # end i loop

  # Validate that blocks and continuous time-variation aren't both specified for same fleet
  for(f in 1:n_fish_fleets) {
    has_blocks <- length(unique(ret_sel_blocks_arr[1,,f])) > 1
    has_cont_tv <- cont_tv_ret_sel_mat[1,f] != 0  # 0 = "none"
    if(has_blocks && has_cont_tv) {
      stop("Fleet ", f, " has both selectivity blocks and continuous time-varying selectivity specified. ",
           "These are mutually exclusive - choose one approach to time-variation.")
    }
  } # end f loop

  # Populate Data List ------------------------------------------------------

  input_list$data$cont_tv_ret_sel <- cont_tv_ret_sel_mat
  input_list$data$ret_sel_blocks <- ret_sel_blocks_arr
  input_list$data$ret_sel_model <- ret_sel_model_arr
  input_list$data$ret_sel_bicubic_binnodes <- ret_sel_bicubic_binnodes_arr
  input_list$data$ret_sel_bicubic_yrnodes <- ret_sel_bicubic_yrnodes_arr
  input_list$data$ret_sel_bicubic_selstyr <- ret_sel_bicubic_selstyr_arr
  input_list$data$ret_sel_bicubic_nselbins <- ret_sel_bicubic_nselbins_arr
  input_list$data$Use_ret_selex_prior <- Use_ret_selex_prior
  input_list$data$ret_selex_prior <- validate_selex_prior_types(ret_selex_prior, Use_ret_selex_prior, "ret_selex_prior",
                                                                sel_blocks = ret_sel_blocks_arr, n_bins = bins)
  input_list$data$ret_selex_type <- ret_selex_type
  input_list$data$use_fixed_ret_sel <- use_fixed_ret_sel
  input_list$data$ret_sel_input <- ret_sel_input
  input_list$data$retsel_pe_wt <- retsel_pe_wt
  input_list$data$retsel_rw_init_sigma <- retsel_rw_init_sigma
  input_list <- setup_sel_bin_devs(
    input_list,
    ret_sel_bin_dev_bins,
    cont_tv_retsel_bin_devs,
    prefix = "ret",
    n_fleets = n_fish_fleets,
    bins = bins,
    starting_values = starting_values
  )

  # lowest bin of each group that shares selectivity deviations, every bin its own group if not specified
  retsel_min_shared_bins <- seq_along(input_list$data$ages)
  if(!is.null(retsel_devs_shared_bins)) {
    retsel_min_shared_bins <- c()
    for(b in seq_along(retsel_devs_shared_bins)) {
      retsel_min_shared_bins <- c(retsel_min_shared_bins, min(retsel_devs_shared_bins[[b]]))
    } # end b loop
  } # end if sharing bins
  input_list$data$retsel_devs_min_shared_bins <- retsel_min_shared_bins

  # whether semi-parametric retention is divided by its mean over all years and bins
  input_list$data$ret_sel_mean_std <- setup_sel_mean_std(ret_sel_mean_std, cont_tv_ret_sel_mat, ret_sel_model_arr,
                                                         n_fish_fleets, "ret_sel_mean_std", "retained fishery fleet")

  # Populate Parameter List -------------------------------------------------

  # Figure out number of selectivity parameters for a given functional form
  unique_retsel_vals <- unique(as.vector(input_list$data$ret_sel_model))
  sel_pars_vec <- vector() # create empty vector to populate

  for(i in seq_along(unique_retsel_vals)) {
    if(unique_retsel_vals[i] %in% c(2)) sel_pars_vec[i] <- 1 # exponential
    if(unique_retsel_vals[i] %in% c(0,1,3,11)) sel_pars_vec[i] <- 2 # logistic (ascending or descending) or gamma
    if(unique_retsel_vals[i] == 12) sel_pars_vec[i] <- 4 # double logistic
    if(unique_retsel_vals[i] %in% c(4)) sel_pars_vec[i] <- 6 # double normal
    if(unique_retsel_vals[i] %in% c(5,9,10)) sel_pars_vec[i] <- bins # non-parametric
    if(unique_retsel_vals[i] %in% c(6,7)) sel_pars_vec[i] <- 3 # logistic w/ asymptote parameter
    # bicubic, flattened bin-node x year-node grid
    if(unique_retsel_vals[i] == 8) {
      sel_pars_vec[i] <- max(input_list$data$ret_sel_bicubic_binnodes * input_list$data$ret_sel_bicubic_yrnodes)
    }
  } # end i loop

  # figure out maximum number of retained fishery selectivity blocks for a given reigon and fleet
  max_retsel_blks <- max(apply(input_list$data$ret_sel_blocks, c(1,3), FUN = function(x) length(unique(x))))
  # maximum number of selectivity parameters across all forms
  max_retsel_pars <- max(sel_pars_vec)
  input_list$par$ret_fixed_sel_pars <- array(0, dim = c(n_regions, max_retsel_pars, max_retsel_blks, n_sexes, n_fish_fleets))
  input_list$par$ret_fixed_sel_pars <- use_starting_value(input_list$par$ret_fixed_sel_pars, starting_values, "ret_fixed_sel_pars")

  # a double normal has its peak on the bin scale, so a default of zero
  # would put it at bin zero, where the ascending limb has no extent
  if(!"ret_fixed_sel_pars" %in% names(starting_values)) {
    input_list$par$ret_fixed_sel_pars <- seed_dbnrml_peak(input_list$par$ret_fixed_sel_pars, ret_sel_model_arr,
                                          ret_sel_bin_vec,
                                          ret_sel_sex_offset)
  }

  # Bicubic spline interpolation weight matrices (bin node x year node grid) for retention selectivity,
  # mirroring fish_sel_bicubic_Wbin/Wyr above (see Get_Selex documentation).
  has_bicubic_ret_sel <- any(input_list$data$ret_sel_model == 8)
  max_bin_nodes_bicubic_ret <- if(has_bicubic_ret_sel) max(input_list$data$ret_sel_bicubic_binnodes) else 1
  max_yr_nodes_bicubic_ret <- if(has_bicubic_ret_sel) max(input_list$data$ret_sel_bicubic_yrnodes) else 1
  n_yrs_total_bicubic_ret <- n_yrs + input_list$data$n_proj_yrs_devs

  ret_sel_bicubic_Wbin <- array(0, dim = c(n_regions, bins, max_bin_nodes_bicubic_ret, max_retsel_blks, n_fish_fleets))
  ret_sel_bicubic_Wyr <- array(0, dim = c(n_regions, n_yrs_total_bicubic_ret, max_yr_nodes_bicubic_ret, max_retsel_blks, n_fish_fleets))

  if(has_bicubic_ret_sel) {
    for(f in 1:n_fish_fleets) {
      for(r in 1:n_regions) {

        retsel_blocks_tmp <- unique(as.vector(input_list$data$ret_sel_blocks[r,,f]))

        for(b in seq_along(retsel_blocks_tmp)) {

          block_years <- which(input_list$data$ret_sel_blocks[r,,f] == retsel_blocks_tmp[b])
          if(unique(input_list$data$ret_sel_model[r, block_years, f]) != 8) next # only bicubic blocks need weight matrices

          n_bin_nodes_this <- unique(input_list$data$ret_sel_bicubic_binnodes[r, block_years, f])
          n_yr_nodes_this <- unique(input_list$data$ret_sel_bicubic_yrnodes[r, block_years, f])

          # Bin dimension, see fish_sel_bicubic_Wbin construction above for NSelBins truncation/plateau details
          nselbins_this <- unique(input_list$data$ret_sel_bicubic_nselbins[r, block_years, f])
          n_fit_bins <- if(nselbins_this == 0) bins else nselbins_this

          bin_nodes_scaled <- seq(0, 1, length.out = n_bin_nodes_this)
          fit_bin_scaled <- seq(0, 1, length.out = n_fit_bins)
          Wbin_fit <- Get_Natural_Cubic_Spline_Weights(bin_nodes_scaled, fit_bin_scaled)

          Wbin_this <- matrix(0, nrow = bins, ncol = n_bin_nodes_this)
          Wbin_this[1:n_fit_bins, ] <- Wbin_fit
          if(n_fit_bins < bins) Wbin_this[(n_fit_bins + 1):bins, ] <- matrix(
            Wbin_fit[nrow(Wbin_fit), ],
            nrow = bins - n_fit_bins,
            ncol = n_bin_nodes_this,
            byrow = TRUE
          )

          ret_sel_bicubic_Wbin[r, , 1:n_bin_nodes_this, b, f] <- Wbin_this

          # Year dimension, see fish_sel_bicubic_Wyr construction above for SelStyr truncation/edge-hold details
          selstyr_this <- unique(input_list$data$ret_sel_bicubic_selstyr[r, block_years, f])
          selstyr_idx <- if(selstyr_this == 0) min(block_years) else which(input_list$data$years == selstyr_this)
          fit_years <- block_years[block_years >= selstyr_idx]
          pre_fit_years <- block_years[block_years < selstyr_idx]

          yr_nodes_scaled <- seq(0, 1, length.out = n_yr_nodes_this)
          fit_yr_scaled <- seq(0, 1, length.out = length(fit_years))
          Wyr_block <- Get_Natural_Cubic_Spline_Weights(yr_nodes_scaled, fit_yr_scaled)

          Wyr_this <- matrix(0, nrow = n_yrs_total_bicubic_ret, ncol = n_yr_nodes_this)
          Wyr_this[fit_years, ] <- Wyr_block
          if(length(pre_fit_years) > 0) {
            Wyr_this[pre_fit_years, ] <- matrix(Wyr_block[1, ], nrow = length(pre_fit_years), ncol = n_yr_nodes_this, byrow = TRUE)
          }
          if(min(block_years) > 1) {
            Wyr_this[1:(min(block_years) - 1), ] <- matrix(Wyr_block[1, ], nrow = min(block_years) - 1, ncol = n_yr_nodes_this, byrow = TRUE)
          }
          if(max(block_years) < n_yrs_total_bicubic_ret) Wyr_this[(max(block_years) + 1):n_yrs_total_bicubic_ret, ] <- matrix(
            Wyr_block[nrow(Wyr_block), ],
            nrow = n_yrs_total_bicubic_ret - max(block_years),
            ncol = n_yr_nodes_this,
            byrow = TRUE
          )

          ret_sel_bicubic_Wyr[r, , 1:n_yr_nodes_this, b, f] <- Wyr_this
        } # end b loop
      } # end r loop
    } # end f loop
  } # end if has_bicubic_ret_sel

  input_list$data$ret_sel_bicubic_Wbin <- ret_sel_bicubic_Wbin
  input_list$data$ret_sel_bicubic_Wyr <- ret_sel_bicubic_Wyr

  # Retained Fishery selectivity process error parameters
  # dimensioned 4 as the max number of pars for process errors (e.g., sigmas), and then just map off if not using
  input_list$par$retsel_pe_pars <- array(0, dim = c(n_regions, max(max_retsel_pars, 4), n_sexes, n_fish_fleets))
  input_list$par$retsel_pe_pars <- use_starting_value(input_list$par$retsel_pe_pars, starting_values, "retsel_pe_pars")

  # Retained Fishery selectivity deviations
  if(input_list$data$ret_selex_type == 0) bins <- n_ages # age based deviations
  if(input_list$data$ret_selex_type == 1) bins <- n_lens # length based deviations
  input_list$par$ln_retsel_devs <- array(0, dim = c(n_regions, n_yrs + input_list$data$n_proj_yrs_devs, bins, n_sexes, n_fish_fleets))
  input_list$par$ln_retsel_devs <- use_starting_value(input_list$par$ln_retsel_devs, starting_values, "ln_retsel_devs")

  # Sex offsets on retention selectivity (parameter offsets and/or a curve scale offset)
  input_list <- setup_sel_sex_offset(
    input_list,
    ret_sel_sex_offset,
    prefix = "ret",
    n_fleets = n_fish_fleets,
    fleet_label = "fishery fleet (retention)",
    sel_model_arr = input_list$data$ret_sel_model,
    cont_tv_mat = cont_tv_ret_sel_mat,
    max_blks = max_retsel_blks,
    sel_blocks = input_list$data$ret_sel_blocks,
    fixed_spec = ret_fixed_sel_pars_spec,
    starting_values = starting_values,
    sel_mean_std = input_list$data$ret_sel_mean_std
  )

  # Mapping Options ---------------------------------------------------------
  input_list <- do_fixed_sel_pars_mapping(
    input_list,
    ret_fixed_sel_pars_spec,
    bins,
    ret_sel_nonpar_est_bins,
    prefix = "ret",
    fleet_field = "n_fish_fleets",
    use_field = "Catch",
    fleet_label = "fishery fleet"
  )
  input_list <- do_sel_pe_pars_mapping(
    input_list,
    retsel_pe_pars_spec,
    ret_sel_corr_opt_semipar,
    bins,
    sel_devs_spec = ret_sel_devs_spec,
    sel_devs_shared_bins = retsel_devs_shared_bins,
    prefix = "ret",
    fleet_field = "n_fish_fleets",
    use_field = "Catch",
    fleet_label = "fishery fleet"
  )
  input_list <- do_sel_devs_mapping(
    input_list,
    ret_sel_devs_spec,
    retsel_devs_shared_bins,
    bins,
    dont_est_dev_first = retsel_dont_est_dev_first,
    prefix = "ret",
    fleet_field = "n_fish_fleets",
    use_field = "Catch",
    fleet_label = "fishery fleet"
  )

   return(input_list)

} # end function

#' Set up fishery selectivity, retention and catchability for the estimation model
#'
#' Sets up fishery selectivity and retention (functional forms, time blocks, continuous time
#' variation and deviations) and fishery catchability. Time blocks and continuous time
#' variation cannot both be used for a fleet. Call after
#' \code{\link{Setup_Mod_FishIdx_and_Comps}}.
#'
#' @param input_list Input list from \code{\link{Setup_Mod_FishIdx_and_Comps}}, with
#'   \code{$data}, \code{$par} and \code{$map}.
#' @param cont_tv_fish_sel Continuous time variation in selectivity for each fleet,
#'   specified as \code{"<type>_Fleet_<f>"} (default = \code{"none"} for every fleet).
#'   Options:
#'   \itemize{
#'     \item \code{"none"}: Constant over time
#'     \item \code{"iid"}: Independent deviations on the selectivity parameters
#'     \item \code{"rw"}: Random walk deviations on the selectivity parameters
#'     \item \code{"3dmarg"}: 3D GMRF over bin, year and cohort (marginal variance)
#'     \item \code{"3dcond"}: 3D GMRF over bin, year and cohort (conditional variance)
#'     \item \code{"2dar1"}: AR1 over bins and years
#'   }
#'   Anything other than \code{"none"} requires \code{fishsel_pe_pars_spec} and
#'   \code{fish_sel_devs_spec}.
#' @param fish_sel_blocks Selectivity time blocks for each fleet, specified as
#'   \code{"none_Fleet_<f>"} (one block, the default) or
#'   \code{"Block_<b>_Year_<start>-<end>_Fleet_<f>"}, where \code{"terminal"} can be used as
#'   the end year. Blocks must cover every model year without overlapping.
#' @param fish_sel_model Selectivity form for each fleet (required), specified as
#'   \code{"<form>_Fleet_<f>"} or \code{"<form>_Fleet_<f>_Block_<b>"}. Options:
#'   \itemize{
#'     \item \code{"logist1"}: Logistic, with \eqn{a_{50}} and slope
#'     \item \code{"logist2"}: Logistic, with \eqn{a_{50}} and \eqn{a_{95}}
#'     \item \code{"gamma"}: Dome-shaped gamma, with \eqn{a_{max}} and \eqn{\delta}
#'     \item \code{"exponential"}: Exponential, with one power parameter
#'     \item \code{"dbnrml"}: Double normal, with six parameters
#'     \item \code{"asymplogist1"}, \code{"asymplogist2"}: \code{"logist1"} and
#'       \code{"logist2"} with an asymptote
#'     \item \code{"desclogist1"}: Descending logistic, with \eqn{a_{50}} and slope
#'     \item \code{"dbllogist1"}: Double logistic, an ascending times a descending logistic
#'       (not rescaled to a maximum of one)
#'     \item \code{"nonpar"}: Non-parametric on the logit scale, scaled so the mean over
#'       years and bins is one
#'     \item \code{"nonparlog"}: Non-parametric on the log scale, scaled so each year has a
#'       mean of one over \code{fish_sel_norm_bins}
#'     \item \code{"nonparfree"}: Non-parametric on the log scale with no scaling (for data
#'       fit at age, where no catchability is used)
#'     \item \code{"bicubic"}: Bicubic spline over bins and years, specified as
#'       \code{"bicubic_Bin_<n_bin_nodes>_Yr_<n_yr_nodes>_Fleet_<f>"}, with optional
#'       \code{_Block_<b>}, \code{_SelStyr_<year>} and \code{_NSelBins_<n>}
#'   }
#'   For the non-parametric forms, one bin should be fixed (left out of the estimated bins)
#'   when the mean it multiplies is also estimated. Parametric forms also accept
#'   \code{_NSelBins_<n>}, which fits the first \code{n} bins and holds the rest at the last
#'   fitted bin. See \code{\link{Get_Selex}}.
#' @param Use_fish_q_prior Whether lognormal priors are used on catchability
#'   (default = \code{0}). Options: \code{0} (no) or \code{1} (yes).
#' @param fish_q_prior Data frame of catchability priors with columns \code{region},
#'   \code{fleet}, \code{block}, \code{mu} (natural scale) and \code{sd} (log scale)
#'   (default = \code{NULL}).
#' @param fish_q_blocks Catchability time blocks for each fleet, specified as in
#'   \code{fish_sel_blocks} (default = one block per fleet).
#' @param fish_q_type How catchability is obtained for each fleet (default = \code{"est"}).
#'   Options:
#'   \itemize{
#'     \item \code{"est"} (\code{0}): Estimated
#'     \item \code{"arith"} (\code{1}): Solved as the ratio of the mean observed to the mean
#'       predicted index
#'     \item \code{"geo"} (\code{2}): Solved as \code{exp(mean(log(obs) - log(pred)))}
#'   }
#'   \code{"arith"} and \code{"geo"} are solved within each block, and \code{ln_fish_q} is
#'   fixed for that fleet.
#' @param fish_q_model Process error model for annual catchability deviations for each fleet
#'   (default = \code{NULL}, none). Options: \code{"none"}, \code{"iid"}, \code{"rw"},
#'   \code{"ar1"} or \code{"dsem"} (from \code{\link{Setup_Mod_DSEM}}). A fleet with
#'   deviations cannot have catchability blocks or \code{fish_q_type} other than
#'   \code{"est"}.
#' @param sigma_fish_q_spec How the standard deviation of the catchability deviations is
#'   estimated (default = \code{"est_all"}). Options: \code{"est_all"},
#'   \code{"est_shared_r"}, \code{"est_shared_f"}, \code{"est_shared_r_f"} or \code{"fix"}.
#' @param fish_q_rho_spec How the AR1 correlation of the catchability deviations is
#'   estimated, same options as \code{sigma_fish_q_spec} (default = \code{"est_all"}). Only
#'   used under \code{fish_q_model = "ar1"}.
#' @param fish_q_rw_init_sigma Standard deviation for the first year of a random walk on
#'   catchability (default = \code{NULL}, the walk starts at zero).
#' @param fish_q_re_years List with one element per fleet of the year indices (not calendar
#'   years) where catchability deviations are estimated, or \code{NULL} for all years
#'   (default = \code{NULL}). Deviations in other years are fixed at zero.
#' @param fishsel_pe_pars_spec How the selectivity process error parameters are estimated,
#'   one value per fleet (default = \code{NULL}). Required with continuous time variation.
#'   Options:
#'   \itemize{
#'     \item \code{"est_all"}: Estimated for every region and sex
#'     \item \code{"est_shared_r"}, \code{"est_shared_s"}, \code{"est_shared_r_s"}: Shared
#'       across regions, sexes, or both
#'     \item \code{"est_shared_b"}, \code{"est_shared_r_b"}, \code{"est_shared_b_s"},
#'       \code{"est_shared_r_b_s"}: As above, with one standard deviation across bins
#'       (only for non-parametric forms under \code{"iid"} or \code{"rw"})
#'     \item \code{"est_shared_f_<x>"}: Shared with fleet \code{x}
#'     \item \code{"fix"}, \code{"none"}: Fixed at the starting values
#'   }
#'   Deviations shared across regions or fleets in \code{fish_sel_devs_spec} share these
#'   in the same way.
#' @param fish_fixed_sel_pars_spec How the selectivity parameters are estimated, one value
#'   per fleet (default = \code{NULL}). Options:
#'   \itemize{
#'     \item \code{"est_all"}: Estimated for every region, block and sex
#'     \item \code{"est_shared_r"}, \code{"est_shared_s"}, \code{"est_shared_r_s"}: Shared
#'       across regions, sexes, or both
#'     \item \code{"est_shared_f_<x>"}: Shared with fleet \code{x}
#'     \item \code{"fix"}: Fixed at the starting values
#'     \item \code{"fix_fish_sel_input"}: Fixed at \code{fish_sel_input}, used with
#'       \code{use_fixed_fish_sel = 1}
#'   }
#' @param fish_q_spec How catchability is estimated, one value per fleet
#'   (default = \code{NULL}). Options:
#'   \itemize{
#'     \item \code{"est_all"}: Estimated for every region and block
#'     \item \code{"est_shared_r"}: Estimated for every block, shared across regions
#'     \item \code{"fix"}: Fixed at the starting values
#'   }
#'   Required when a fishery index is fit. Fleets with an analytical \code{fish_q_type} are
#'   set to \code{"fix"}.
#' @param fish_sel_devs_spec How the selectivity deviations are estimated, one value per
#'   fleet (default = \code{NULL}). Required with continuous time variation. Options:
#'   \itemize{
#'     \item \code{"est_all"}: Estimated for every region, bin (or parameter) and sex
#'     \item \code{"est_shared_r"}, \code{"est_shared_s"}, \code{"est_shared_r_s"}: Shared
#'       across regions, sexes, or both
#'     \item \code{"est_shared_b"}, \code{"est_shared_r_b"}, \code{"est_shared_b_s"},
#'       \code{"est_shared_r_b_s"}: As above, and shared within the bin groups in
#'       \code{fishsel_devs_shared_bins} (not for parametric forms under \code{"iid"} or
#'       \code{"rw"})
#'     \item \code{"est_shared_f_<x>"}: Shared with fleet \code{x}
#'     \item \code{"fix"}, \code{"none"}: Not estimated
#'   }
#' @param corr_opt_semipar Which correlations are set to zero under \code{"3dmarg"},
#'   \code{"3dcond"} or \code{"2dar1"}, one value per fleet (default = \code{NULL}, none).
#'   Options:
#'   \itemize{
#'     \item \code{NA}: None
#'     \item \code{"corr_zero_y"}, \code{"corr_zero_b"}, \code{"corr_zero_y_b"}: Year,
#'       bin, or both
#'     \item \code{"corr_zero_c"}, \code{"corr_zero_y_c"}, \code{"corr_zero_b_c"},
#'       \code{"corr_zero_y_b_c"}: Cohort, alone or with year, bin, or both (only for
#'       \code{"3dmarg"} and \code{"3dcond"})
#'   }
#' @param Use_fish_selex_prior Whether priors are used on the selectivity parameters
#'   (default = \code{0}). Options: \code{0} (no) or \code{1} (yes).
#' @param fish_selex_prior Data frame of selectivity priors with columns \code{region},
#'   \code{fleet}, \code{block}, \code{sex}, \code{par}, \code{mu}, \code{sd}, and
#'   optionally \code{type} (default = \code{NULL}). Options for \code{type}:
#'   \itemize{
#'     \item \code{"par"}: Lognormal prior on a selectivity parameter, with \code{mu} on the
#'       natural scale and \code{sd} on the log scale (the default)
#'     \item \code{"par_normal"}: Normal prior on a selectivity parameter on the natural
#'       scale
#'     \item \code{"value"}: Normal prior on selectivity at bin \code{par}, read in the
#'       first year of \code{block}
#'   }
#' @param Use_fish_selex_penalty Whether a penalty is used to center sets of selectivity
#'   parameters (default = \code{0}). Options: \code{0} (no) or \code{1} (yes).
#' @param fish_sel_norm_bins List with one element per fleet of the bins that
#'   \code{"nonparlog"} selectivity is scaled over, or \code{NULL} for all bins
#'   (default = \code{NULL}).
#' @param fish_sel_bin_dev_bins List with one element per fleet of the bins that take a
#'   freely estimated value each year in place of the selectivity form, or \code{NULL} for
#'   none (default = \code{NULL}). For example, \code{list(1, NULL)}.
#' @param fish_sel_zero_bins List with one element per fleet of the bins with selectivity
#'   set to zero, or \code{NULL} for none (default = \code{NULL}). For example,
#'   \code{list(1:2, NULL)}. Ignored for fleets with fixed selectivity.
#' @param fish_sel_zero_ages List with one element per fleet of the ages (as indices) with
#'   selectivity set to zero under \code{fish_selex_type = "length"}, or \code{NULL} for
#'   none (default = \code{NULL}). For example, \code{list(1, NULL)} for a first fleet that
#'   takes no fish of the first age, whatever their length. These fish are not caught, so
#'   they are left out of the catch, discards, index and compositions. The curve at length
#'   and any other age are not changed. Also applies to fleets with fixed selectivity. Under
#'   \code{fish_selex_type = "age"}, use \code{fish_sel_zero_bins}.
#' @param fishsel_pe_wt Weight on the selectivity process error likelihood for each fleet
#'   (default = \code{1}). \code{0} turns off that fleet's process error, while the
#'   deviations are still estimated in the fitted years (projected years are fixed at zero).
#' @param fishsel_rw_init_sigma Standard deviation for the first year of a random walk on
#'   selectivity for each fleet (default = \code{5}). \code{NA} starts the walk at zero.
#' @param fishsel_dont_est_dev_first Whether the selectivity deviations start in year 2 for
#'   each fleet (default = \code{0}). Options: \code{0} (no) or \code{1} (yes). Not allowed
#'   with \code{"3dmarg"}, \code{"3dcond"} or \code{"2dar1"}.
#' @param cont_tv_fishsel_bin_devs Process error for the \code{fish_sel_bin_dev_bins}
#'   deviations for each fleet (default = \code{"none"}). Options: \code{"none"},
#'   \code{"iid"} or \code{"rw"}.
#' @param fish_selex_penalty Data frame of selectivity centering penalties with columns
#'   \code{region}, \code{fleet}, \code{block}, \code{sex}, \code{par} and \code{wt}
#'   (default = \code{NULL}). Each row adds \code{wt * log(mean(exp(pars)))^2} over the
#'   parameters in \code{par}. Required when \code{Use_fish_selex_penalty = 1}.
#' @param fishsel_devs_shared_bins List of bins that share one deviation series, e.g.,
#'   \code{list(1:5, 6:10, 11:30)} (default = \code{NULL}). Only used with the
#'   \code{"est_shared_b"} options of \code{fish_sel_devs_spec}.
#' @param fish_sel_devs_pars List with one element per fleet of the selectivity parameters
#'   that have \code{"iid"} or \code{"rw"} deviations, or \code{NULL} for all parameters
#'   (default = \code{NULL}). For example, \code{list(1:2)} on \code{"dbllogist1"} lets only
#'   the ascending limb vary.
#' @param fish_sel_devs_form How \code{"iid"} or \code{"rw"} deviations enter the
#'   selectivity parameters for each fleet (default = \code{"multiplicative"}). Options:
#'   \code{"multiplicative"} or \code{"additive"}. A list element with one value per
#'   parameter can mix the two within a fleet.
#' @param fish_selex_type Whether fishery selectivity is age or length based
#'   (default = \code{"age"}). Options: \code{"age"} (\code{0}) or \code{"length"}
#'   (\code{1}). \code{"length"} requires length compositions to be fit.
#' @param use_fixed_fish_sel Whether selectivity is fixed at \code{fish_sel_input} for each
#'   fleet (default = \code{0}). Options: \code{0} (no) or \code{1} (yes).
#' @param fish_sel_input Fixed selectivity
#'   \code{[n_pop x n_regions x n_years x n_seas x n_bins x n_sexes x n_fish_fleets]}
#'   (default = \code{NULL}). Required when \code{use_fixed_fish_sel = 1}.
#' @param fish_sel_nonpar_est_bins Bins that share a parameter in non-parametric
#'   selectivity, as a list by fleet and block (\code{[[fleet]][[block]]}) of lists of bin
#'   indices (default = \code{NULL}).
#' @param fish_sel_sex_offset How selectivity is linked across sexes for each fleet when
#'   \code{n_sexes > 1} (default = \code{"none"}). Options:
#'   \itemize{
#'     \item \code{"none"}: Each sex has its own parameters
#'     \item \code{"par"}: Parameters of later sexes are offsets from the first sex
#'     \item \code{"scale"}: The curve of later sexes is scaled by
#'       \code{exp(ln_fishsel_sex_scale)} (not for the non-parametric forms or
#'       semi-parametric time variation)
#'     \item \code{"apical"}: The double normal peaks at \code{exp(ln_fishsel_sex_scale)}
#'       rather than one (\code{"dbnrml"} only)
#'     \item \code{"par_scale"}, \code{"par_apical"}: \code{"par"} combined with
#'       \code{"scale"} or \code{"apical"}
#'   }
#' @param fish_sel_dbnrml_raw Which limbs of the double normal are left unscaled for each
#'   fleet, a 0/1 matrix \code{[n_fish_fleets x 2]} (default = \code{NULL}). Column 1 is the
#'   ascending limb (not scaled to \code{p5} at the first bin) and column 2 the descending
#'   limb (not scaled to \code{p6}).
#' @param fish_sel_dbnrml_startbin First bin of the double normal for each fleet
#'   (default = \code{NULL}). Selectivity below it is the selectivity at the start bin times
#'   the squared ratio of the bin to the start bin.
#' @param fish_sel_mean_std Whether semi-parametric selectivity (\code{"3dmarg"},
#'   \code{"3dcond"} or \code{"2dar1"}) is divided by its mean for each fleet
#'   (default = \code{"all_years"}). Options:
#'   \itemize{
#'     \item \code{"none"} (\code{0}): Not divided by the mean. The level of selectivity
#'       comes from the selectivity form and its deviations, and fishing mortality and
#'       catchability change to match. Not allowed for other deviations or for
#'       \code{"nonpar"}, and makes no difference for \code{"nonparlog"} and
#'       \code{"nonparfree"}
#'     \item \code{"all_years"} (\code{1}): Divided by the mean over all fitted years and
#'       bins. This links every year, so \code{"none"} is faster when the deviations are
#'       random effects
#'   }
#' @param cont_tv_ret_sel Continuous time variation in retention for each fleet, same
#'   options as \code{cont_tv_fish_sel} (default = \code{"none"} for every fleet). Anything
#'   other than \code{"none"} requires \code{retsel_pe_pars_spec} and
#'   \code{ret_sel_devs_spec}.
#' @param ret_sel_blocks Retention time blocks for each fleet, specified as in
#'   \code{fish_sel_blocks} (default = one block per fleet).
#' @param ret_sel_model Retention form for each fleet, same options as \code{fish_sel_model}
#'   (default = \code{"logist1"} for every fleet).
#' @param retsel_pe_pars_spec How the retention process error parameters are estimated, as
#'   in \code{fishsel_pe_pars_spec} (default = \code{NULL}).
#' @param ret_fixed_sel_pars_spec How the retention parameters are estimated, as in
#'   \code{fish_fixed_sel_pars_spec} (default = \code{"fix_ret_sel_input"} for every fleet).
#' @param ret_sel_devs_spec How the retention deviations are estimated, as in
#'   \code{fish_sel_devs_spec} (default = \code{NULL}).
#' @param ret_sel_corr_opt_semipar Which retention correlations are turned off, as in
#'   \code{corr_opt_semipar} (default = \code{NULL}).
#' @param Use_ret_selex_prior Whether priors are used on the retention parameters
#'   (default = \code{0}). Options: \code{0} (no) or \code{1} (yes).
#' @param ret_selex_prior Data frame of retention priors, as in \code{fish_selex_prior}
#'   (default = \code{NULL}).
#' @param retsel_devs_shared_bins List of bins that share one retention deviation series, as
#'   in \code{fishsel_devs_shared_bins} (default = \code{NULL}).
#' @param retsel_pe_wt Weight on the retention process error likelihood for each fleet, as
#'   in \code{fishsel_pe_wt} (default = \code{1}).
#' @param retsel_rw_init_sigma Standard deviation for the first year of a random walk on
#'   retention for each fleet, as in \code{fishsel_rw_init_sigma} (default = \code{5}).
#' @param retsel_dont_est_dev_first Whether the retention deviations start in year 2 for
#'   each fleet, as in \code{fishsel_dont_est_dev_first} (default = \code{0}).
#' @param ret_selex_type Whether retention is age or length based (default = \code{"age"}).
#'   Options: \code{"age"} (\code{0}) or \code{"length"} (\code{1}). When selectivity is also
#'   length based, retention at age is averaged over the fish the fleet selects rather than
#'   over every fish of the age. Discards in weight then need \code{fish_waa_selected = 1} in
#'   \code{\link{Setup_Mod_FishIdx_and_Comps}} for the fish thrown back to weigh less than the
#'   fish landed.
#' @param use_fixed_ret_sel Whether retention is fixed at \code{ret_sel_input} for each
#'   fleet (default = \code{1}). Options: \code{0} (no) or \code{1} (yes).
#' @param ret_sel_input Fixed retention
#'   \code{[n_pop x n_regions x n_years x n_seas x n_bins x n_sexes x n_fish_fleets]}
#'   (default = \code{1}, all fish retained).
#' @param ret_sel_nonpar_est_bins Bins that share a parameter in non-parametric retention,
#'   as in \code{fish_sel_nonpar_est_bins} (default = \code{NULL}).
#' @param ret_sel_sex_offset How retention is linked across sexes for each fleet, as in
#'   \code{fish_sel_sex_offset} (default = \code{"none"}). Note that nothing keeps a scaled
#'   retention curve at or below one.
#' @param ret_sel_mean_std Whether semi-parametric retention is divided by its mean over all
#'   fitted years and bins for each fleet, as in \code{fish_sel_mean_std}
#'   (default = \code{"all_years"}).
#' @param ... Optional starting values for the selectivity, retention and catchability
#'   parameters.
#'
#' @return Updated \code{input_list} with fishery selectivity, retention and catchability
#'   data, parameters and mapping.
#'
#' @export Setup_Mod_Fishsel_and_Q
#' @importFrom stringr str_detect
#' @family Model Setup
Setup_Mod_Fishsel_and_Q <- function(input_list,

                                    # Total Selectivity
                                    cont_tv_fish_sel = paste("none_Fleet_", 1:input_list$data$n_fish_fleets, sep = ''),
                                    fish_sel_blocks = paste("none_Fleet_", 1:input_list$data$n_fish_fleets, sep = ''),
                                    fish_sel_model,
                                    Use_fish_q_prior = 0,
                                    fish_q_prior = NULL,
                                    fish_q_blocks = paste("none_Fleet_", 1:input_list$data$n_fish_fleets, sep = ''),
                                    fish_q_type = rep("est", input_list$data$n_fish_fleets),
                                    fish_q_model = NULL,
                                    sigma_fish_q_spec = "est_all",
                                    fish_q_rho_spec = "est_all",
                                    fish_q_rw_init_sigma = NULL,
                                    fish_q_re_years = NULL,
                                    fishsel_pe_pars_spec = NULL,
                                    fish_fixed_sel_pars_spec = NULL,
                                    fish_q_spec = NULL,
                                    fish_sel_devs_spec = NULL,
                                    corr_opt_semipar = NULL,
                                    Use_fish_selex_prior = 0,
                                    fish_selex_prior = NULL,
                                    Use_fish_selex_penalty = 0,
                                    fish_sel_norm_bins = NULL,
                                    fish_sel_bin_dev_bins = NULL,
                                    fish_sel_zero_bins = NULL,
                                    fish_sel_zero_ages = NULL,
                                    fishsel_pe_wt = rep(1, input_list$data$n_fish_fleets),
                                    fishsel_rw_init_sigma = rep(5, input_list$data$n_fish_fleets),
                                    fishsel_dont_est_dev_first = rep(0, input_list$data$n_fish_fleets),
                                    cont_tv_fishsel_bin_devs = rep("none", input_list$data$n_fish_fleets),
                                    fish_selex_penalty = NULL,
                                    fishsel_devs_shared_bins = NULL,
                                    fish_sel_devs_pars = NULL,
                                    fish_sel_devs_form = rep("multiplicative", input_list$data$n_fish_fleets),
                                    fish_selex_type = 'age',
                                    use_fixed_fish_sel = rep(0, input_list$data$n_fish_fleets),
                                    fish_sel_input = NULL,
                                    fish_sel_nonpar_est_bins = NULL,
                                    fish_sel_sex_offset = rep("none", input_list$data$n_fish_fleets),
                                    fish_sel_dbnrml_raw = NULL,
                                    fish_sel_dbnrml_startbin = NULL,
                                    fish_sel_mean_std = rep("all_years", input_list$data$n_fish_fleets),

                                    # Retained Selectivity
                                    cont_tv_ret_sel = paste("none_Fleet_", 1:input_list$data$n_fish_fleets, sep = ''),
                                    ret_sel_blocks = paste("none_Fleet_", 1:input_list$data$n_fish_fleets, sep = ''),
                                    ret_sel_model = paste("logist1_Fleet_", 1:input_list$data$n_fish_fleets, sep = ''),
                                    retsel_pe_pars_spec = NULL,
                                    ret_fixed_sel_pars_spec = rep("fix_ret_sel_input", input_list$data$n_fish_fleets),
                                    ret_sel_devs_spec = NULL,
                                    ret_sel_corr_opt_semipar = NULL,
                                    Use_ret_selex_prior = 0,
                                    ret_selex_prior = NULL,
                                    retsel_devs_shared_bins = NULL,
                                    retsel_pe_wt = rep(1, input_list$data$n_fish_fleets),
                                    retsel_rw_init_sigma = rep(5, input_list$data$n_fish_fleets),
                                    retsel_dont_est_dev_first = rep(0, input_list$data$n_fish_fleets),
                                    ret_selex_type = 'age',
                                    use_fixed_ret_sel = rep(1, input_list$data$n_fish_fleets),
                                    ret_sel_input = array(1, dim = c(input_list$data$n_pop, input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, length(input_list$data$ages), input_list$data$n_sexes, input_list$data$n_fish_fleets)),
                                    ret_sel_nonpar_est_bins = NULL,
                                    ret_sel_sex_offset = rep("none", input_list$data$n_fish_fleets),
                                    ret_sel_mean_std = rep("all_years", input_list$data$n_fish_fleets),
                                    ...
                                    ) {

  messages_list <<- character(0) # string to attach to for printing messages
  starting_values <- list(...)
  if(input_list$store_config) input_list$config$Setup_Mod_Fishsel_and_Q <- mget(names(formals()))[-1]

  # left NULL, these are stored as NA, which is how the model reads an input that is not given
  if(is.null(fish_q_prior)) fish_q_prior <- NA
  if(is.null(fish_q_rw_init_sigma)) fish_q_rw_init_sigma <- NA

  # options can be names or integer codes, so codes become names here
  fish_q_type <- convert_to_name(fish_q_type, c(est = 0, arith = 1, geo = 2), "fish_q_type")
  fish_selex_type <- convert_to_name(fish_selex_type, c(age = 0, length = 1), "fish_selex_type")

  # get dimensions
  n_yrs <- length(input_list$data$years) # number of years
  n_regions <- input_list$data$n_regions # number of regions
  n_fish_fleets <- input_list$data$n_fish_fleets # number of fishery fleets
  n_pop <- input_list$data$n_pop # number of populations
  n_seas <- input_list$data$n_seas # number of seasons
  n_sexes <- input_list$data$n_sexes # number of sexes
  n_ages <- length(input_list$data$ages) # number of ages
  n_lens <- length(input_list$data$lens) # number of length bins

  # Input Validation --------------------------------------------------------

  # Selectivity
  # Continuous Selectivity Deviations
  check_fleet_spec_length(fishsel_pe_pars_spec, n_fish_fleets, "fishsel_pe_pars_spec", allow_null = TRUE)
  check_fleet_spec_length(fish_sel_devs_spec, n_fish_fleets, "fish_sel_devs_spec", allow_null = TRUE)
  check_fleet_spec_length(corr_opt_semipar, n_fish_fleets, "corr_opt_semipar", allow_null = TRUE)

  # A short vector here is read per fleet in the objective, so a length mismatch
  # silently becomes NA rather than being recycled.
  check_fleet_spec_length(fishsel_pe_wt, n_fish_fleets, "fishsel_pe_wt")
  check_fleet_spec_length(fishsel_rw_init_sigma, n_fish_fleets, "fishsel_rw_init_sigma")
  check_fleet_spec_length(fishsel_dont_est_dev_first, n_fish_fleets, "fishsel_dont_est_dev_first")

  # one element per fleet, the parameters its deviations apply to, NULL for all of them
  if(!is.null(fish_sel_devs_pars) && (!is.list(fish_sel_devs_pars) || length(fish_sel_devs_pars) != n_fish_fleets)) {
    stop("fish_sel_devs_pars must be a list with one element per fishery fleet (", n_fish_fleets, "), each the selectivity parameters that fleet's deviations apply to, or NULL for every parameter. For example, list(1:2, NULL).")
  }
  if(!all(fishsel_dont_est_dev_first %in% c(0, 1))) stop("fishsel_dont_est_dev_first must be 0 or 1 for every fleet")

  # Catchability Priors
  if(!Use_fish_q_prior %in% c(0,1)) stop("Values for Use_fish_q_prior are not valid. They are == 0 (don't use prior), or == 1 (use prior)")
  # Checking catchability priors
  if(Use_fish_q_prior == 1) {
    required_cols <- c("region", "fleet", "block", "mu", "sd")
    missing_cols <- setdiff(required_cols, names(fish_q_prior))
    if(length(missing_cols) > 0) {
      stop("fish_q_prior is missing required columns: ", paste(missing_cols, collapse = ", "))
    }
  }
  collect_message("Fishery Catchability priors are: ", ifelse(Use_fish_q_prior == 0, "Not Used", "Used"))

  # fishery catchability type, mirroring srv_q_type. "est" estimates ln_fish_q; "arith" and "geo"
  # concentrate it out, and a concentrated fleet's ln_fish_q is never read, so map it off as well
  if(!all(fish_q_type %in% c("est", "arith", "geo"))) stop("Invalid specification for fish_q_type. Should be one of est, arith, or geo.")
  check_fleet_spec_length(fish_q_type, n_fish_fleets, "fish_q_type")
  fish_q_type_val <- match(fish_q_type, c("est", "arith", "geo")) - 1
  for(f in 1:n_fish_fleets) {
    collect_message(paste0("Fishery Catchability for fishery ", f, " is: ", fish_q_type[f]))
  } # end f loop

  if(any(fish_q_type_val != 0)) {
    if(is.null(fish_q_spec)) fish_q_spec <- rep("est_all", n_fish_fleets)
    fish_q_spec[fish_q_type_val != 0] <- "fix"
  }

  # Selectivity Priors
  if(!Use_fish_selex_prior %in% c(0,1)) stop("Values for Use_fish_selex_prior are not valid. They are == 0 (don't use prior), or == 1 (use prior)")
  # Checking selectivity priors
  if(Use_fish_selex_prior == 1) {
    required_cols <- c("region", "fleet", "block", "sex", "par", "mu", "sd")
    missing_cols <- setdiff(required_cols, names(fish_selex_prior))
    if(length(missing_cols) > 0) {
      stop("fish_selex_prior is missing required columns: ", paste(missing_cols, collapse = ", "))
    }
  }
  collect_message("Fishery Selectivity priors are: ", ifelse(Use_fish_selex_prior == 0, "Not Used", "Used"))

  # Fixed selectivity options
  if(any(use_fixed_fish_sel == 1) && is.null(fish_sel_input)) stop("fish_sel_input is NULL, please provide an input array.")
  if(any(use_fixed_fish_sel == 1) && fish_selex_type == 'age') check_data_dimensions(
    fish_sel_input,
    n_pop = n_pop,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_ages = n_ages,
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'fish_sel_input_age'
  )
  if(any(use_fixed_fish_sel == 1) && fish_selex_type == 'length') check_data_dimensions(
    fish_sel_input,
    n_pop = n_pop,
    n_regions = n_regions,
    n_years = n_yrs,
    n_seas = n_seas,
    n_lens = n_lens,
    n_sexes = n_sexes,
    n_fish_fleets = n_fish_fleets,
    what = 'fish_sel_input_len'
  )

  # Selectivity Options -----------------------------------------------------
  # the bins are kept as well as how many there are, because the starting values further down are
  # stated on the bin scale
  if(fish_selex_type == 'age') {
    fish_selex_type <- 0
    fish_sel_bin_vec <- input_list$data$ages
    collect_message("Total Fishery Selectivity is aged-based.")
  } else if(fish_selex_type == 'length') {
    if(input_list$data$fit_lengths == 0) {
      stop("Length composition data are not fit, but total selectivity is length-based. This is not allowed. Please change to a valid option (either fit lengths or use age-based selectivity).")
    }
    fish_selex_type <- 1
    fish_sel_bin_vec <- input_list$data$lens
    collect_message("Total Fishery Selectivity is length-based")
  } else {
    stop("fish_selex_type must be 'age' or 'length', but was: ", fish_selex_type)
  }

  bins <- length(fish_sel_bin_vec)

  # Continuous Time-Varying Selectivity Options -----------------------------
  cont_tv_fish_sel_mat <- array(NA, dim = c(n_regions, n_fish_fleets))
  cont_tv_map <- data.frame(type = c("none", "iid", "rw", "3dmarg", "3dcond", "2dar1"), num = c(0,1,2,3,4,5)) # set up values we map to

  for(i in seq_along(cont_tv_fish_sel)) {
    # Extract out components from list
    tmp <- cont_tv_fish_sel[i]
    tmp_vec <- unlist(strsplit(tmp, "_"))
    cont_tv_type <- tmp_vec[1] # get continuous selex type
    fleet <- as.numeric(tmp_vec[3]) # extract fleet index

    # Validate options
    if(!fleet %in% c(1:n_fish_fleets)) stop("Invalid fleet specified for cont_tv_fish_sel This needs to be specified as timevarytype_Fleet_x")
    if(!cont_tv_type %in% c(cont_tv_map$type)) {
      stop("cont_tv_fish_sel is not correctly specified. This needs to be one of these: none, iid, rw, 3dmarg, 3dcond, 2dar1 (the timevarytypes) and specified as timevarytype_Fleet_x")
    }

    # Input options
    cont_tv_fish_sel_mat[,fleet] <- cont_tv_map$num[which(cont_tv_map$type == cont_tv_type)]
    collect_message("Continuous fishery time-varying selectivity specified as: ", cont_tv_type, " for fishery fleet ", fleet)
  } # end i loop

  if(any(cont_tv_fish_sel_mat > 0) && (is.null(fishsel_pe_pars_spec) || is.null(fish_sel_devs_spec))) {
    stop("Continuous time-varying selectivity specified, but fishsel_pe_pars_spec and/or fish_sel_devs_spec is NULL (i.e., not specified)!")
  }

  # Blocked Time-Varying Selectivity Options --------------------------------
  fish_sel_blocks_arr <- array(NA, dim = c(n_regions, n_yrs, n_fish_fleets))
  for(i in seq_along(fish_sel_blocks)) {

    # Extract out components from list
    tmp <- fish_sel_blocks[i]
    tmp_vec <- unlist(strsplit(tmp, "_"))

    # Validate options
    if(!tmp_vec[1] %in% c("none", "Block")) {
      stop("Fishery Selectivity Blocks not correctly specified. This should be either none_Fleet_x or Block_x_Year_x-y_Fleet_x")
    }

    # extract out fleets if constant
    if(tmp_vec[1] == "none") {
      fleet <- as.numeric(tmp_vec[3]) # get fleet number
      fish_sel_blocks_arr[,,fleet] <- 1 # input only 1 fishery time block
    }

    if(tmp_vec[1] == "Block") {

      block_val <- as.numeric(tmp_vec[2]) # get block value
      fleet <- as.numeric(tmp_vec[6]) # extract fleet index

      # get year ranges
      if(!str_detect(tmp, "terminal")) { # if not terminal year
        year_range <- as.numeric(unlist(strsplit(tmp_vec[4], "-")))
        years <- year_range[1]:year_range[2] # get sequence of years
      } else { # if terminal year
        year_range <- unlist(strsplit(tmp_vec[4], '-'))[1] # get year range
        years <- as.numeric(year_range):n_yrs # get sequence of years
      }

      fish_sel_blocks_arr[,years,fleet] <- block_val
    }

  } # end i loop

  if(any(is.na(fish_sel_blocks_arr))) {
    stop("Fishery Selectivtiy Blocks are returning an NA. Did you forget to specify the year range of fish_sel_blocks?")
  }
  for(f in 1:n_fish_fleets) {
    collect_message(paste("Fishery Selectivity Time Blocks for fishery", f, "is specified at:", length(unique(fish_sel_blocks_arr[,,f]))))
  } # end f loop

  # Selectivity Functional Forms --------------------------------------------
  # set up values we can map to
  sel_map <- data.frame(sel = c('logist1', "gamma", "exponential", "logist2", "dbnrml", 'nonpar', 'asymplogist1',
                                "asymplogist2", "bicubic", "nonparlog", "nonparfree", "desclogist1", "dbllogist1"),
                        num = c(0,1,2,3,4,5,6,7,8,9,10,11,12))
  fish_sel_model_arr <- array(NA, dim = c(n_regions, n_yrs, n_fish_fleets))
  # number of bin nodes, only set where fish_sel_model == 8 (bicubic)
  fish_sel_bicubic_binnodes_arr <- array(0, dim = c(n_regions, n_yrs, n_fish_fleets))
  # number of year nodes, only set where fish_sel_model == 8 (bicubic)
  fish_sel_bicubic_yrnodes_arr <- array(0, dim = c(n_regions, n_yrs, n_fish_fleets))
  # calendar year the bicubic surface is actually fit from (0 = block's own start year, i.e. no offset); years within the block before this are edge-kept at this year's fitted curve
  fish_sel_bicubic_selstyr_arr <- array(0, dim = c(n_regions, n_yrs, n_fish_fleets))
  # number of bins (starting from the first) the bicubic surface is actually fit over (0 = all bins, i.e. no truncation); bins beyond this are kept flat at the last fitted bin's value
  fish_sel_bicubic_nselbins_arr <- array(0, dim = c(n_regions, n_yrs, n_fish_fleets))

  for(i in seq_along(fish_sel_model)) {

    # Extract out fishery selectivity components from vector
    tmp_sel_form <- fish_sel_model[i]
    tmp_sel_form_vec <- unlist(strsplit(tmp_sel_form, "_")) # split string
    sel_form <- tmp_sel_form_vec[1] # get selectivity type

    if(sel_form == "bicubic") {
      # bicubic spline, given as bicubic_Bin_<n_bin_nodes>_Yr_<n_yr_nodes>_Fleet_<f>[_Block_<b>][_SelStyr_<year>][_NSelBins_<n>]
      bin_pos <- which(tmp_sel_form_vec == "Bin")
      yr_pos <- which(tmp_sel_form_vec == "Yr")
      fleet_pos <- which(tmp_sel_form_vec == "Fleet")
      block_pos <- which(tmp_sel_form_vec == "Block")
      selstyr_pos <- which(tmp_sel_form_vec == "SelStyr")
      nselbins_pos <- which(tmp_sel_form_vec == "NSelBins")
      if(length(bin_pos) != 1 || length(yr_pos) != 1 || length(fleet_pos) != 1) {
        stop("fish_sel_model 'bicubic' entries must be specified as bicubic_Bin_<n_bin_nodes>_Yr_<n_yr_nodes>_Fleet_<f> or bicubic_Bin_<n_bin_nodes>_Yr_<n_yr_nodes>_Block_<b>_Fleet_<f>, optionally with _SelStyr_<year> and/or _NSelBins_<n>")
      }
      tmp_n_bin_nodes <- suppressWarnings(as.numeric(tmp_sel_form_vec[bin_pos + 1]))
      tmp_n_yr_nodes <- suppressWarnings(as.numeric(tmp_sel_form_vec[yr_pos + 1]))
      tmp_fleet <- suppressWarnings(as.numeric(tmp_sel_form_vec[fleet_pos + 1]))
      if(length(block_pos) == 1) {
        tmp_block <- suppressWarnings(as.numeric(tmp_sel_form_vec[block_pos + 1]))
      } else {
        tmp_block <- NULL
      }
      if(length(selstyr_pos) == 1) {
        tmp_selstyr <- suppressWarnings(as.numeric(tmp_sel_form_vec[selstyr_pos + 1]))
      } else {
        tmp_selstyr <- 0
      }
      if(length(nselbins_pos) == 1) {
        tmp_nselbins <- suppressWarnings(as.numeric(tmp_sel_form_vec[nselbins_pos + 1]))
      } else {
        tmp_nselbins <- 0
      }
      if(is.na(tmp_n_bin_nodes) || tmp_n_bin_nodes < 2) stop("bicubic fish_sel_model requires at least 2 bin nodes (n_bin_nodes >= 2)")
      if(is.na(tmp_n_yr_nodes) || tmp_n_yr_nodes < 1) {
        stop("bicubic fish_sel_model requires at least 1 year node (n_yr_nodes >= 1). Use n_yr_nodes == 1 for a time-invariant bin-only spline.")
      }
      if(length(selstyr_pos) == 1 && (is.na(tmp_selstyr) || !tmp_selstyr %in% input_list$data$years)) {
        stop("bicubic fish_sel_model SelStyr must be a calendar year within the modeled years")
      }
      if(length(nselbins_pos) == 1 && (is.na(tmp_nselbins) || tmp_nselbins < 2 || tmp_nselbins > bins)) {
        stop("bicubic fish_sel_model NSelBins must be an integer between 2 and the total number of bins (ages or lengths)")
      }
    } else {
      # optional _NSelBins_<n> plateau suffix is joined with  _Block_<b> in either order for any parametric form
      fleet_pos <- which(tmp_sel_form_vec == "Fleet")
      block_pos <- which(tmp_sel_form_vec == "Block")
      nselbins_pos <- which(tmp_sel_form_vec == "NSelBins")
      if(length(fleet_pos) != 1) stop("fish_sel_model entries must name their fleet exactly once, as _Fleet_<f>")
      tmp_fleet <- suppressWarnings(as.numeric(tmp_sel_form_vec[fleet_pos + 1]))
      if(length(block_pos) == 1) {
        tmp_block <- suppressWarnings(as.numeric(tmp_sel_form_vec[block_pos + 1]))
      } else {
        tmp_block <- NULL
      }
      if(length(nselbins_pos) == 1) {
        tmp_nselbins <- suppressWarnings(as.numeric(tmp_sel_form_vec[nselbins_pos + 1]))
      } else {
        tmp_nselbins <- 0
      }
      if(length(nselbins_pos) == 1 && (is.na(tmp_nselbins) || tmp_nselbins < 2 || tmp_nselbins > bins)) {
        stop("fish_sel_model NSelBins must be an integer between 2 and the total number of bins (ages or lengths)")
      }
      if(length(nselbins_pos) == 1 && sel_form %in% c("nonpar", "nonparlog", "nonparfree")) {
        stop("fish_sel_model NSelBins is for the parametric forms; a non-parametric form would keep estimating the bins it then overwrites. Group those bins through fish_sel_nonpar_est_bins instead.")
      }
    }

    # validate options
    if(!sel_form %in% c(sel_map$sel)) {
      stop("fish_sel_model is not correctly specified. This needs to be one of these: logist1, gamma, exponential, logist2, dbnrml, nonpar, nonparlog, nonparfree, asymplogist1, asymplogist2, desclogist1, dbllogist1, bicubic (the seltypes) and specified as seltype_Fleet_x")
    }
    if(!tmp_fleet %in% c(1:n_fish_fleets)) {
      stop("Invalid fleet specified for fish_sel_model This needs to be specified as seltype_Fleet_x or seltype_Fleet_x_Block_x (if blocks are specified to change for a fleet)")
    }

    # Input options
    if(is.null(tmp_block)) {
      fish_sel_model_arr[,,tmp_fleet] <- sel_map$num[which(sel_map$sel == sel_form)] # same selectivity form across blocks
      if(sel_form == "bicubic") {
        fish_sel_bicubic_binnodes_arr[,,tmp_fleet] <- tmp_n_bin_nodes
        fish_sel_bicubic_yrnodes_arr[,,tmp_fleet] <- tmp_n_yr_nodes
        fish_sel_bicubic_selstyr_arr[,,tmp_fleet] <- tmp_selstyr
      }
      fish_sel_bicubic_nselbins_arr[,,tmp_fleet] <- tmp_nselbins # plateau bin; read by every form (0 = none)
    } else {
      fish_sel_model_arr <- assign_sel_block(fish_sel_model_arr, fish_sel_blocks_arr, tmp_fleet, tmp_block,
                                           sel_map$num[which(sel_map$sel == sel_form)])
      if(sel_form == "bicubic") {
        fish_sel_bicubic_binnodes_arr <- assign_sel_block(fish_sel_bicubic_binnodes_arr, fish_sel_blocks_arr, tmp_fleet, tmp_block, tmp_n_bin_nodes)
        fish_sel_bicubic_yrnodes_arr <- assign_sel_block(fish_sel_bicubic_yrnodes_arr, fish_sel_blocks_arr, tmp_fleet, tmp_block, tmp_n_yr_nodes)
        fish_sel_bicubic_selstyr_arr <- assign_sel_block(fish_sel_bicubic_selstyr_arr, fish_sel_blocks_arr, tmp_fleet, tmp_block, tmp_selstyr)
      }
      fish_sel_bicubic_nselbins_arr <- assign_sel_block(fish_sel_bicubic_nselbins_arr, fish_sel_blocks_arr, tmp_fleet, tmp_block, tmp_nselbins)
    }
    rm(tmp_block) # remove tmp block to start next loop
    collect_message("Fishery selectivity functional form specified as:", sel_form, " for fishery fleet ", tmp_fleet)
  } # end i loop

  # Validate that blocks and continuous time-variation aren't both specified for same fleet
  for(f in 1:n_fish_fleets) {
    has_blocks <- length(unique(fish_sel_blocks_arr[1,,f])) > 1
    has_cont_tv <- cont_tv_fish_sel_mat[1,f] != 0  # 0 = "none"
    if(has_blocks && has_cont_tv) {
      stop("Fleet ", f, " has both selectivity blocks and continuous time-varying selectivity specified. ",
           "These are mutually exclusive - choose one approach to time-variation.")
    }
  } # end f loop

  # Blocked Catchability Options --------------------------------------------
  fish_q_blocks_arr <- array(NA, dim = c(n_regions, n_yrs, n_fish_fleets))
  for(i in seq_along(fish_q_blocks)) {
    # Extract out components from list
    tmp <- fish_q_blocks[i]
    tmp_vec <- unlist(strsplit(tmp, "_"))

    # Validate options
    if(!tmp_vec[1] %in% c("none", "Block")) {
      stop("Fishery Catchability Blocks not correctly specified. This should be either none_Fleet_x or Block_x_Year_x-y_Fleet_x")
    }

    # extract out fleets if constant
    if(tmp_vec[1] == "none") {
      fleet <- as.numeric(tmp_vec[3]) # get fleet number
      fish_q_blocks_arr[,,fleet] <- 1 # input only 1 fishery catchability time block
    }

    if(tmp_vec[1] == "Block") {

      block_val <- as.numeric(tmp_vec[2]) # get block value
      fleet <- as.numeric(tmp_vec[6]) # get fleet number

      # get year ranges
      if(!str_detect(tmp, "terminal")) { # if not terminal year
        year_range <- as.numeric(unlist(strsplit(tmp_vec[4], "-")))
        years <- year_range[1]:year_range[2] # get sequence of years
      } else { # if terminal year
        year_range <- unlist(strsplit(tmp_vec[4], '-'))[1] # get year range
        years <- as.numeric(year_range):n_yrs # get sequence of years
      }

      fish_q_blocks_arr[,years,fleet] <- block_val # input catchability time block
    }
  } # end i loop

  if(any(is.na(fish_q_blocks_arr))) {
    stop("Fishery Catchability Blocks are returning an NA. Did you forget to specify the year range of fish_q_blocks?")
  }
  for(f in 1:n_fish_fleets) {
    collect_message(paste("Fishery Catchability Time Blocks for fishery", f, "is specified at:", length(unique(fish_q_blocks_arr[,,f]))))
  } # end f loop

  # Populate Data List ------------------------------------------------------

  input_list$data$cont_tv_fish_sel <- cont_tv_fish_sel_mat
  input_list$data$fish_sel_blocks <- fish_sel_blocks_arr
  input_list$data$fish_sel_model <- fish_sel_model_arr
  input_list$data$fish_sel_bicubic_binnodes <- fish_sel_bicubic_binnodes_arr
  input_list$data$fish_sel_bicubic_yrnodes <- fish_sel_bicubic_yrnodes_arr
  input_list$data$fish_sel_bicubic_selstyr <- fish_sel_bicubic_selstyr_arr
  input_list$data$fish_sel_bicubic_nselbins <- fish_sel_bicubic_nselbins_arr
  input_list$data$fish_q_type <- fish_q_type_val
  input_list$data$fish_q_blocks <- fish_q_blocks_arr
  input_list$data$fish_q_prior <- fish_q_prior
  input_list$data$Use_fish_q_prior <- Use_fish_q_prior
  input_list$data$Use_fish_selex_prior <- Use_fish_selex_prior
  input_list$data$fish_selex_prior <- validate_selex_prior_types(fish_selex_prior, Use_fish_selex_prior, "fish_selex_prior",
                                                                 sel_blocks = fish_sel_blocks_arr, n_bins = bins)
  input_list$data$Use_fish_selex_penalty <- Use_fish_selex_penalty
  input_list$data$fishsel_pe_wt <- fishsel_pe_wt
  input_list$data$fishsel_rw_init_sigma <- fishsel_rw_init_sigma
  input_list <- setup_sel_bin_devs(
    input_list,
    fish_sel_bin_dev_bins,
    cont_tv_fishsel_bin_devs,
    prefix = "fish",
    n_fleets = n_fish_fleets,
    bins = bins,
    starting_values = starting_values
  )
  input_list <- setup_sel_norm_bins(
    input_list,
    fish_sel_norm_bins,
    prefix = "fish",
    n_fleets = n_fish_fleets,
    bins = bins
  )
  input_list$data$fish_selex_penalty <- validate_selex_penalty(fish_selex_penalty, Use_fish_selex_penalty, "fish_selex_penalty")
  input_list$data$fish_selex_type <- fish_selex_type
  if(!is.null(input_list$data$fish_len_comp_sel) && any(input_list$data$fish_len_comp_sel == 1) && fish_selex_type != 1) {
    stop("FishLenComps_sel = 'length' in Setup_Mod_FishIdx_and_Comps applies the length selectivity at length, so fish_selex_type must be length")
  }
  if(!is.null(input_list$data$fish_waa_selected) && any(input_list$data$fish_waa_selected == 1) && fish_selex_type != 1) {
    stop("fish_waa_selected = 1 in Setup_Mod_FishIdx_and_Comps weights the fishery weight at age by length selectivity, so fish_selex_type must be length")
  }
  input_list$data$use_fixed_fish_sel <- use_fixed_fish_sel
  input_list$data$fish_sel_input <- fish_sel_input

  # lowest bin of each group that shares selectivity deviations, every bin its own group if not specified
  fishsel_min_shared_bins <- seq_along(input_list$data$ages)
  if(!is.null(fishsel_devs_shared_bins)) {
    fishsel_min_shared_bins <- c()
    for(b in seq_along(fishsel_devs_shared_bins)) {
      fishsel_min_shared_bins <- c(fishsel_min_shared_bins, min(fishsel_devs_shared_bins[[b]]))
    } # end b loop
  } # end if sharing bins
  input_list$data$fishsel_devs_min_shared_bins <- fishsel_min_shared_bins

  # whether semi-parametric selectivity is divided by its mean over all years and bins
  input_list$data$fish_sel_mean_std <- setup_sel_mean_std(fish_sel_mean_std, cont_tv_fish_sel_mat, fish_sel_model_arr,
                                                          n_fish_fleets, "fish_sel_mean_std", "fishery fleet")

  # Populate Parameter List -------------------------------------------------

  # Figure out number of selectivity parameters for a given functional form
  unique_fishsel_vals <- unique(as.vector(input_list$data$fish_sel_model))
  sel_pars_vec <- vector() # create empty vector to populate

  for(i in seq_along(unique_fishsel_vals)) {
    if(unique_fishsel_vals[i] %in% c(2)) sel_pars_vec[i] <- 1 # exponential
    if(unique_fishsel_vals[i] %in% c(0,1,3,11)) sel_pars_vec[i] <- 2 # logistic (ascending or descending) or gamma
    if(unique_fishsel_vals[i] == 12) sel_pars_vec[i] <- 4 # double logistic
    if(unique_fishsel_vals[i] %in% c(4)) sel_pars_vec[i] <- 6 # double normal
    if(unique_fishsel_vals[i] %in% c(5,9,10)) sel_pars_vec[i] <- bins # non-parametric selex
    if(unique_fishsel_vals[i] %in% c(6,7)) sel_pars_vec[i] <- 3 # logistic selex w/ asymptote
    # bicubic, flattened bin-node x year-node grid
    if(unique_fishsel_vals[i] == 8) {
      sel_pars_vec[i] <- max(input_list$data$fish_sel_bicubic_binnodes * input_list$data$fish_sel_bicubic_yrnodes)
    }
  } # end i loop

  # figure out maximum number of fishery selectivity blocks for a given reigon and fleet
  max_fishsel_blks <- max(apply(input_list$data$fish_sel_blocks, c(1,3), FUN = function(x) length(unique(x))))

  # bicubic spline interpolation weight matrices (bin node by year node grid), passed through the
  # model with the flattened node parameters. zero-weight rows and columns never contribute
  has_bicubic_fish_sel <- any(input_list$data$fish_sel_model == 8)
  max_bin_nodes_bicubic <- if(has_bicubic_fish_sel) max(input_list$data$fish_sel_bicubic_binnodes) else 1
  max_yr_nodes_bicubic <- if(has_bicubic_fish_sel) max(input_list$data$fish_sel_bicubic_yrnodes) else 1
  n_yrs_total_bicubic <- n_yrs + input_list$data$n_proj_yrs_devs

  fish_sel_bicubic_Wbin <- array(0, dim = c(n_regions, bins, max_bin_nodes_bicubic, max_fishsel_blks, n_fish_fleets))
  fish_sel_bicubic_Wyr <- array(0, dim = c(n_regions, n_yrs_total_bicubic, max_yr_nodes_bicubic, max_fishsel_blks, n_fish_fleets))

  if(has_bicubic_fish_sel) {
    for(f in 1:n_fish_fleets) {
      for(r in 1:n_regions) {

        fishsel_blocks_tmp <- unique(as.vector(input_list$data$fish_sel_blocks[r,,f]))

        for(b in seq_along(fishsel_blocks_tmp)) {

          block_years <- which(input_list$data$fish_sel_blocks[r,,f] == fishsel_blocks_tmp[b])
          if(unique(input_list$data$fish_sel_model[r, block_years, f]) != 8) next # only bicubic blocks need weight matrices

          n_bin_nodes_this <- unique(input_list$data$fish_sel_bicubic_binnodes[r, block_years, f])
          n_yr_nodes_this <- unique(input_list$data$fish_sel_bicubic_yrnodes[r, block_years, f])

          # bin nodes evenly spaced over [0,1]. the spline is fit over all bins unless NSelBins is
          # set, beyond which bins are edge-kept at the last fitted bin's weights
          nselbins_this <- unique(input_list$data$fish_sel_bicubic_nselbins[r, block_years, f])
          n_fit_bins <- if(nselbins_this == 0) bins else nselbins_this

          bin_nodes_scaled <- seq(0, 1, length.out = n_bin_nodes_this)
          fit_bin_scaled <- seq(0, 1, length.out = n_fit_bins)
          Wbin_fit <- Get_Natural_Cubic_Spline_Weights(bin_nodes_scaled, fit_bin_scaled)

          Wbin_this <- matrix(0, nrow = bins, ncol = n_bin_nodes_this)
          Wbin_this[1:n_fit_bins, ] <- Wbin_fit
          if(n_fit_bins < bins) Wbin_this[(n_fit_bins + 1):bins, ] <- matrix(
            Wbin_fit[nrow(Wbin_fit), ],
            nrow = bins - n_fit_bins,
            ncol = n_bin_nodes_this,
            byrow = TRUE
          )

          fish_sel_bicubic_Wbin[r, , 1:n_bin_nodes_this, b, f] <- Wbin_this

          # year nodes are evenly spaced over the block's fit range, which is the whole block unless
          # SelStyr is set. years outside that range hold the boundary node weights constant
          selstyr_this <- unique(input_list$data$fish_sel_bicubic_selstyr[r, block_years, f])
          selstyr_idx <- if(selstyr_this == 0) min(block_years) else which(input_list$data$years == selstyr_this)
          fit_years <- block_years[block_years >= selstyr_idx]
          pre_fit_years <- block_years[block_years < selstyr_idx]

          yr_nodes_scaled <- seq(0, 1, length.out = n_yr_nodes_this)
          fit_yr_scaled <- seq(0, 1, length.out = length(fit_years))
          Wyr_block <- Get_Natural_Cubic_Spline_Weights(yr_nodes_scaled, fit_yr_scaled)

          Wyr_this <- matrix(0, nrow = n_yrs_total_bicubic, ncol = n_yr_nodes_this)
          Wyr_this[fit_years, ] <- Wyr_block
          if(length(pre_fit_years) > 0) {
            Wyr_this[pre_fit_years, ] <- matrix(Wyr_block[1, ], nrow = length(pre_fit_years), ncol = n_yr_nodes_this, byrow = TRUE)
          }
          if(min(block_years) > 1) {
            Wyr_this[1:(min(block_years) - 1), ] <- matrix(Wyr_block[1, ], nrow = min(block_years) - 1, ncol = n_yr_nodes_this, byrow = TRUE)
          }
          if(max(block_years) < n_yrs_total_bicubic) Wyr_this[(max(block_years) + 1):n_yrs_total_bicubic, ] <- matrix(
            Wyr_block[nrow(Wyr_block), ],
            nrow = n_yrs_total_bicubic - max(block_years),
            ncol = n_yr_nodes_this,
            byrow = TRUE
          )

          fish_sel_bicubic_Wyr[r, , 1:n_yr_nodes_this, b, f] <- Wyr_this

        } # end b loop
      } # end r loop
    } # end f loop
  } # end if has_bicubic_fish_sel

  input_list$data$fish_sel_bicubic_Wbin <- fish_sel_bicubic_Wbin
  input_list$data$fish_sel_bicubic_Wyr <- fish_sel_bicubic_Wyr

  # maximum number of selectivity parameters across all forms
  max_fishsel_pars <- max(sel_pars_vec)
  input_list$par$fish_fixed_sel_pars <- array(0, dim = c(n_regions, max_fishsel_pars, max_fishsel_blks, n_sexes, n_fish_fleets))
  input_list$par$fish_fixed_sel_pars <- use_starting_value(input_list$par$fish_fixed_sel_pars, starting_values, "fish_fixed_sel_pars")

  # a double normal has its peak on the bin scale, so a default of zero
  # would put it at bin zero, where the ascending limb has no extent
  if(!"fish_fixed_sel_pars" %in% names(starting_values)) {
    input_list$par$fish_fixed_sel_pars <- seed_dbnrml_peak(input_list$par$fish_fixed_sel_pars, fish_sel_model_arr,
                                          fish_sel_bin_vec,
                                          fish_sel_sex_offset)
  }

  # Fishery catchability
  # figure out maximum number of fishery catchability blocks for a given reigon and fleet
  max_fishq_blks <- max(apply(input_list$data$fish_q_blocks, c(1,3), FUN = function(x) length(unique(x))))
  input_list$par$ln_fish_q <- array(0, dim = c(n_regions, max_fishq_blks, n_fish_fleets))
  input_list$par$ln_fish_q <- use_starting_value(input_list$par$ln_fish_q, starting_values, "ln_fish_q")

  # Fishery selectivity process error parameters
  # dimensioned 4 as the max number of pars for process errors (e.g., sigmas), and then just map off if not using
  input_list$par$fishsel_pe_pars <- array(0, dim = c(n_regions, max(max_fishsel_pars, 4), n_sexes, n_fish_fleets))
  input_list$par$fishsel_pe_pars <- use_starting_value(input_list$par$fishsel_pe_pars, starting_values, "fishsel_pe_pars")

  # Fishery selectivity deviations
  input_list$par$ln_fishsel_devs <- array(0, dim = c(n_regions, n_yrs + input_list$data$n_proj_yrs_devs, bins, n_sexes, n_fish_fleets))
  input_list$par$ln_fishsel_devs <- use_starting_value(input_list$par$ln_fishsel_devs, starting_values, "ln_fishsel_devs")

  # Sex offsets on selectivity (parameter offsets and/or a curve scale offset)
  input_list <- setup_sel_sex_offset(
    input_list,
    fish_sel_sex_offset,
    prefix = "fish",
    n_fleets = n_fish_fleets,
    fleet_label = "fishery fleet",
    sel_model_arr = input_list$data$fish_sel_model,
    cont_tv_mat = cont_tv_fish_sel_mat,
    max_blks = max_fishsel_blks,
    sel_blocks = input_list$data$fish_sel_blocks,
    fixed_spec = fish_fixed_sel_pars_spec,
    starting_values = starting_values,
    sel_mean_std = input_list$data$fish_sel_mean_std
  )

  # Raw (unanchored) double normal limbs; retention keeps anchored limbs
  input_list$data$fish_dbnrml_raw <- setup_dbnrml_raw(fish_sel_dbnrml_raw, n_fish_fleets, "fish_sel_dbnrml_raw")
  input_list$data$ret_dbnrml_raw <- array(0, dim = c(n_fish_fleets, 2))
  input_list$data$fish_dbnrml_startbin <- setup_dbnrml_startbin(fish_sel_dbnrml_startbin, n_fish_fleets, bins, "fish_sel_dbnrml_startbin")
  input_list$data$ret_dbnrml_startbin <- rep(1, n_fish_fleets)

  # bins the fleet does not select at all
  input_list$data$fish_sel_zero_bins <- setup_sel_zero_bins(fish_sel_zero_bins, n_fish_fleets, bins, "fish_sel_zero_bins")
  input_list$data$fish_sel_zero_ages <- setup_sel_zero_ages(fish_sel_zero_ages, fish_selex_type, n_fish_fleets, length(input_list$data$ages), "fish_sel_zero_ages")

  # parameters whose deviations are added on the natural scale
  input_list$data$fish_sel_devs_additive <- setup_sel_devs_form(fish_sel_devs_form, input_list$data$cont_tv_fish_sel, input_list$data$fish_sel_model,
                                                                n_fish_fleets, bins, "fish_sel_devs_form")

  # Mapping Options ---------------------------------------------------------
  input_list <- do_fixed_sel_pars_mapping(
    input_list,
    fish_fixed_sel_pars_spec,
    bins,
    fish_sel_nonpar_est_bins,
    prefix = "fish",
    fleet_field = "n_fish_fleets",
    use_field = "Catch",
    fleet_label = "fishery fleet"
  )
  input_list <- do_q_mapping(
    input_list,
    fish_q_spec,
    prefix = "fish",
    fleet_field = "n_fish_fleets",
    fleet_label = "fishery fleet"
  )
  input_list <- setup_q_devs(
    input_list,
    q_model = fish_q_model,
    sigma_q_spec = sigma_fish_q_spec,
    q_rho_spec = fish_q_rho_spec,
    q_rw_init_sigma = fish_q_rw_init_sigma,
    q_type = fish_q_type,
    prefix = "fish",
    fleet_field = "n_fish_fleets",
    use_field = "UseFishIdx",
    fleet_label = "fishery fleet",
    starting_values = starting_values,
    q_re_years = fish_q_re_years
  )
  input_list <- do_sel_pe_pars_mapping(
    input_list,
    fishsel_pe_pars_spec,
    corr_opt_semipar,
    bins,
    sel_devs_spec = fish_sel_devs_spec,
    sel_devs_shared_bins = fishsel_devs_shared_bins,
    sel_devs_pars = fish_sel_devs_pars,
    prefix = "fish",
    fleet_field = "n_fish_fleets",
    use_field = "Catch",
    fleet_label = "fishery fleet"
  )
  input_list <- do_sel_devs_mapping(
    input_list,
    fish_sel_devs_spec,
    fishsel_devs_shared_bins,
    bins,
    dont_est_dev_first = fishsel_dont_est_dev_first,
    sel_devs_pars = fish_sel_devs_pars,
    prefix = "fish",
    fleet_field = "n_fish_fleets",
    use_field = "Catch",
    fleet_label = "fishery fleet"
  )


  # Retained Selectivity ---------------------------------------------
  input_list <- Setup_Mod_Retsel(input_list,
                                 cont_tv_ret_sel = cont_tv_ret_sel,
                                 ret_sel_blocks = ret_sel_blocks,
                                 ret_sel_model = ret_sel_model,
                                 retsel_pe_pars_spec = retsel_pe_pars_spec,
                                 ret_fixed_sel_pars_spec = ret_fixed_sel_pars_spec,
                                 ret_sel_devs_spec = ret_sel_devs_spec,
                                 ret_sel_corr_opt_semipar = ret_sel_corr_opt_semipar,
                                 Use_ret_selex_prior = Use_ret_selex_prior,
                                 ret_selex_prior = ret_selex_prior,
                                 retsel_devs_shared_bins = retsel_devs_shared_bins,
                                 retsel_pe_wt = retsel_pe_wt,
                                 retsel_rw_init_sigma = retsel_rw_init_sigma,
                                 retsel_dont_est_dev_first = retsel_dont_est_dev_first,
                                 ret_selex_type = ret_selex_type,
                                 use_fixed_ret_sel = use_fixed_ret_sel,
                                 ret_sel_input = ret_sel_input,
                                 ret_sel_nonpar_est_bins = ret_sel_nonpar_est_bins,
                                 ret_sel_sex_offset = ret_sel_sex_offset,
                                 ret_sel_mean_std = ret_sel_mean_std,
                                 ...)

  # Print Messages ----------------------------------------------------------
  if(input_list$verbose) {
    for(msg in messages_list) {
      message(msg)
    } # end msg loop
  }

  return(input_list)

} # end function
