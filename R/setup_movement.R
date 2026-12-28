# Stage 1 of 3: model setup
#
# Movement inputs, which set how fish redistribute among regions and when in the season. Chooses unstructured matrices
# (move_type 0) or a continuous time generator (move_type 1), sets move_timing, and builds the map.

#' Map the movement mean parameters
#'
#' Helper function used by \code{\link{Setup_Mod_Movement}} to build the maps for
#' \code{move_pars} (unstructured movement), \code{log_move_diffusion_pars} and
#' \code{move_preference_pars} (CTMC movement). Under unstructured movement, cells in the
#' same combination of blocks share a parameter and the CTMC parameters are mapped off,
#' while under CTMC movement \code{move_pars} is mapped off.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param Movement_popblk_spec Population blocks, \code{"constant"} or a list of population
#'   indices.
#' @param Movement_ageblk_spec Age blocks, \code{"constant"} or a list of age indices.
#' @param Movement_yearblk_spec Year blocks, \code{"constant"} or a list of year indices.
#' @param Movement_sexblk_spec Sex blocks, \code{"constant"} or a list of sex indices.
#' @param Movement_seasblk_spec Season blocks, \code{"constant"} or a list of season
#'   indices.
#' @param use_fixed_movement Whether movement is fixed (\code{1}), in which case every
#'   \code{move_pars} is mapped off, or estimated (\code{0}).
#'
#' @return Updated \code{input_list} with the maps of \code{move_pars},
#'   \code{log_move_diffusion_pars} and \code{move_preference_pars}.
#'
#' @keywords internal
do_move_pars_mapping <- function(input_list, Movement_popblk_spec,
                                 Movement_ageblk_spec, Movement_yearblk_spec,
                                 Movement_sexblk_spec, Movement_seasblk_spec, use_fixed_movement) {

  # Setup mapping list
  map_Movement_Pars <- input_list$par$move_pars # initialize array with same dimensions as parameters
  map_Movement_Pars[] <- NA # any cell no block covers stays fixed rather than sharing a level
  map_log_move_diffusion_pars <- input_list$par$log_move_diffusion_pars # initialize array with same dimensions as parameters
  map_move_preference_pars <- input_list$par$move_preference_pars # initialize array with same dimensions as parameters

  if(input_list$data$move_type == 0) {

    # Setup dimensions
    n_regions_from <- dim(map_Movement_Pars)[2]
    n_regions_to <- dim(map_Movement_Pars)[3]

    # If movement is constant for populations
    if(is.character(Movement_popblk_spec)) {
      if(!identical(Movement_popblk_spec, "constant")) stop("Movement_popblk_spec must be \"constant\" or a list of population blocks, but was: ", Movement_popblk_spec)
      Movement_popblk_spec_vals <- list(1:input_list$data$n_pop)
    } else {
      Movement_popblk_spec_vals <- Movement_popblk_spec
    }


    # If movement is constant for ages
    if(is.character(Movement_ageblk_spec)) {
      if(!identical(Movement_ageblk_spec, "constant")) stop("Movement_ageblk_spec must be \"constant\" or a list of age blocks, but was: ", Movement_ageblk_spec)
      Movement_ageblk_spec_vals <- list(seq_along(input_list$data$ages))
    } else {
      Movement_ageblk_spec_vals <- Movement_ageblk_spec
    }

    # If movement is constant across years
    if(is.character(Movement_yearblk_spec)) {
      if(!identical(Movement_yearblk_spec, "constant")) stop("Movement_yearblk_spec must be \"constant\" or a list of year blocks, but was: ", Movement_yearblk_spec)
      Movement_yearblk_spec_vals <- list(seq_along(input_list$data$years))
    } else {
      Movement_yearblk_spec_vals <- Movement_yearblk_spec
    }

    # If movement is constant across sexes
    if(is.character(Movement_sexblk_spec)) {
      if(!identical(Movement_sexblk_spec, "constant")) stop("Movement_sexblk_spec must be \"constant\" or a list of sex blocks, but was: ", Movement_sexblk_spec)
      Movement_sexblk_spec_vals <- list(1:input_list$data$n_sexes)
    } else {
      Movement_sexblk_spec_vals <- Movement_sexblk_spec
    }

    # If movement is constant across seasons
    if(is.character(Movement_seasblk_spec)) {
      if(!identical(Movement_seasblk_spec, "constant")) stop("Movement_seasblk_spec must be \"constant\" or a list of season blocks, but was: ", Movement_seasblk_spec)
      Movement_seasblk_spec_vals <- list(1:input_list$data$n_seas)
    } else {
      Movement_seasblk_spec_vals <- Movement_seasblk_spec
    }

    # If spatial model
    if(input_list$data$n_regions > 1 &&
       input_list$data$use_fixed_movement == 0 # if not using fixed movement matrix
       ) {

      # Initialize counter
      counter <- 1

      for(popblk in seq_along(Movement_popblk_spec_vals)) {
        # get populations to block and map off
        map_p <- Movement_popblk_spec_vals[[popblk]]

        for(ageblk in seq_along(Movement_ageblk_spec_vals)) {
          # get ages to block and map off
          map_a <- Movement_ageblk_spec_vals[[ageblk]]

          for(yearblk in seq_along(Movement_yearblk_spec_vals)) {
            # get years to block and map off
            map_y <- Movement_yearblk_spec_vals[[yearblk]]

            for(seasblk in seq_along(Movement_seasblk_spec_vals)) {
              # get seasons to block and map off
              map_seas <- Movement_seasblk_spec_vals[[seasblk]]

              for(sexblk in seq_along(Movement_sexblk_spec_vals)) {
                # get sexes to block and map off
                map_s <- Movement_sexblk_spec_vals[[sexblk]]

                # Now, loop through each combination and increment get unique indices
                map_idx <- array(0, dim = c(n_regions_from, n_regions_to))

                # Each region from and to has a new counter variable
                for(i in 1:n_regions_from) {
                  for(j in 1:n_regions_to) {
                    map_idx[i,j] <- counter
                    counter <- counter + 1 # increment counter
                  } # end j loop
                } # end i loop

                # Input unique counters into unique pop, age, year, season, and sex blocks
                for(p in map_p) {
                  for(a in map_a) {
                    for(y in map_y) {
                      for(seas in map_seas) {
                        for(s in map_s) {
                          map_Movement_Pars[p,,,y,seas,a,s] <- map_idx
                        } # end s loop
                      } # end seas loop
                    } # end y loop
                  } # end a loop
                } # end p loop

              } # end sex block
            } # end season block
          } # end year block
        } # end age block
      } # end pop block

    } else map_Movement_Pars <- factor(rep(NA, length(input_list$par$move_pars))) # don't estimate movement

    # Turn off parameters for CTMC
    map_log_move_diffusion_pars <- factor(rep(NA, length(map_log_move_diffusion_pars)))
    map_move_preference_pars <- factor(rep(NA, length(map_move_preference_pars)))
  }

  # CTMC movement
  if(input_list$data$move_type == 1) {
    # turn off parameters for unstructured markov
    map_Movement_Pars <- factor(rep(NA, length(input_list$par$move_pars))) # don't estimate movement
    # estimate parameters for CTMC
    if(length(map_log_move_diffusion_pars) != 0) map_log_move_diffusion_pars <- factor(seq_along(map_log_move_diffusion_pars))
    if(length(map_move_preference_pars) != 0) map_move_preference_pars <- factor(seq_along(map_move_preference_pars))
  }

  # Input into mapping list
  input_list$map$move_pars <- factor(map_Movement_Pars)
  input_list$map$log_move_diffusion_pars <- factor(map_log_move_diffusion_pars)
  input_list$map$move_preference_pars <- factor(map_move_preference_pars)

  return(input_list)

} # end function

#' Find preference terms that vary over years
#'
#' Helper function used by \code{\link{Setup_Mod_DSEM}}. A dsem on the movement deviations
#' describes the year to year variation in preference, so a preference covariate that also
#' varies over years describes that variation a second time, and the formula's part is not
#' penalized.
#'
#' @param input_list Input list with \code{$data}, after \code{\link{Setup_Mod_Movement}}.
#'
#' @return Character vector of the preference design columns that change across years within
#'   a population, region, season, age and sex. Empty when movement is not CTMC, when the
#'   preference formula has no terms, or when none of its terms vary over years.
#'
#' @keywords internal
get_yr_varying_pref_terms <- function(input_list) {

  dat <- input_list$data$ctmc_move_dat
  if(!isTRUE(input_list$data$move_type == 1) || is.null(dat)) return(character(0))

  design <- get_movement_dp_design_matrix(dat, input_list$data$preference_formula, input_list$data$diffusion_formula)
  if(design$n_gamma == 0) return(character(0)) # pure diffusion, so there is no preference term to write twice
  W_zk <- design$W_zk

  # rows of one stratum differ only in their year, so comparing each with the first finds every
  # column the formula lets vary from year to year
  key <- paste(dat[,"pop"], dat[,"regions"], dat[,"seas"], dat[,"ages"], dat[,"sexes"], sep = "_")
  first <- match(key, key)
  varies <- apply(W_zk != W_zk[first,,drop = FALSE], 2, any)

  return(colnames(W_zk)[varies])

} # end function

#' Get the blocks of one movement deviation dimension
#'
#' Helper function that turns one switch of \code{\link{Setup_Mod_Movement}} into a block
#' for each level. Inactive levels get \code{NA}, \code{"none"} gives one block,
#' \code{"iid"}, \code{"ar1"} and \code{"us"} give a block per active level, and a list
#' gives the blocks as listed. Under a dsem, \code{"none"} also gives a block per active
#' level, since the dsem has one series per cell.
#'
#' @param switch Value of the switch.
#' @param active Integer vector of the active levels.
#' @param n_levels Number of levels in the dimension.
#' @param dsem Whether the deviations follow a dsem (default = \code{FALSE}).
#'
#' @return Integer vector of length \code{n_levels} with the block of each level.
#'
#' @keywords internal
move_dim_blocks <- function(switch, active, n_levels, dsem = FALSE) {

  block_of <- rep(NA, n_levels)
  if(is.list(switch)) {
    for(b in seq_along(switch)) {
      block_of[switch[[b]]] <- b
    } # end b loop
  } else if(switch == "none" && !dsem) {
    block_of[active] <- 1
  } else {
    block_of[active] <- seq_along(active)
  }
  return(block_of)

} # end function

#' Map the movement deviations and their process error parameters
#'
#' Helper function used by \code{\link{Setup_Mod_Movement}}. Each origin and destination
#' pair (region under CTMC movement) has its own deviations, and the other dimensions are
#' split into blocks by their switch (\code{\link{move_dim_blocks}}), where cells in the
#' same blocks share one deviation. The process error parameters are a log sd and two AR1
#' correlations for each block of pairs in \code{move_pe_spec}, where a correlation is
#' mapped off unless its dimension is \code{"ar1"}, and all three are mapped off under a
#' dsem or \code{"fix"}. Nothing is estimated when movement is fixed, the model has one
#' region, or every switch is \code{"none"}.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}, with the
#'   \code{move_re_*} levels already in \code{$data}.
#' @param move_year_re How the deviations vary across years, as in
#'   \code{\link{Setup_Mod_Movement}}.
#' @param move_age_re How the deviations vary across ages, as in
#'   \code{\link{Setup_Mod_Movement}}.
#' @param move_pop_re How the deviations vary across populations, as in
#'   \code{\link{Setup_Mod_Movement}}.
#' @param move_seas_re How the deviations vary across seasons, as in
#'   \code{\link{Setup_Mod_Movement}}.
#' @param move_sex_re How the deviations vary across sexes, as in
#'   \code{\link{Setup_Mod_Movement}}.
#' @param move_pe_spec How the process error parameters are shared across pairs, as in
#'   \code{\link{Setup_Mod_Movement}}.
#'
#' @return Updated \code{input_list} with the maps of \code{move_devs}, \code{move_pe_pars}
#'   and the three correlation vectors, and with \code{$data$map_move_devs}, the pair table
#'   \code{$data$move_pairs}, the block of every population, year, season, age and sex
#'   (\code{$data$move_*_block}) and the process error block of every pair
#'   (\code{$data$move_pe_block}).
#'
#' @keywords internal
do_move_re_mapping <- function(input_list, move_year_re, move_age_re, move_pop_re, move_seas_re, move_sex_re, move_pe_spec) {

  data <- input_list$data
  n_pop <- data$n_pop
  n_regions <- data$n_regions
  n_regions_to <- dim(input_list$par$move_devs)[3] # one under the ctmc, n_regions - 1 otherwise
  n_years_fit <- length(data$years)
  n_years_devs <- n_years_fit + data$n_proj_yrs_devs
  n_seas <- data$n_seas
  n_ages <- length(data$ages)
  n_sexes <- data$n_sexes
  dev_dims <- c(n_pop, n_regions, n_regions_to, n_years_devs, n_seas, n_ages, n_sexes)

  # nothing estimated until deviations are asked for in a spatial model with movement estimated
  map_move_devs <- array(NA, dim = dev_dims)
  map_move_pe_pars <- array(NA, dim = c(n_regions, n_regions_to, 3))
  map_pop_corr <- rep(NA, length(input_list$par$move_pop_corr_pars))
  map_seas_corr <- rep(NA, length(input_list$par$move_seas_corr_pars))
  map_sex_corr <- rep(NA, length(input_list$par$move_sex_corr_pars))
  move_pairs <- matrix(0, nrow = 0, ncol = 2)
  pe_block <- numeric(0)
  pop_block <- rep(NA, n_pop); year_block <- rep(NA, n_years_devs); seas_block <- rep(NA, n_seas); age_block <- rep(NA, n_ages); sex_block <- rep(NA, n_sexes)
  is_none <- function(switch) !is.list(switch) && switch == "none"
  deviations_on <- n_regions > 1 && data$use_fixed_movement == 0 &&
    !(is_none(move_year_re) && is_none(move_age_re) && is_none(move_pop_re) && is_none(move_seas_re) && is_none(move_sex_re))

  if(deviations_on) {

    # the pair table has every origin and destination with an edge, in origin then destination order. under the
    # ctmc a pair is a region, and one no edge touches is left out
    for(region_from in 1:n_regions) {
      for(region_to in 1:n_regions_to) {
        if(data$move_type == 0) {
          has_edge <- data$adjacency_collapsed[region_from, region_to] == 1
        } else {
          has_edge <- any(data$adjacency_mat[region_from,] == 1) || any(data$adjacency_mat[,region_from] == 1)
        }
        if(has_edge) move_pairs <- rbind(move_pairs, c(region_from, region_to))
      } # end region_to loop
    } # end region_from loop
    n_pairs <- nrow(move_pairs)

    # the block of every level on every dim, which is what the deviations share within
    dsem <- !is.list(move_year_re) && move_year_re == "dsem"
    active_years <- c(data$move_re_years, seq_len(n_years_devs)[-seq_len(n_years_fit)]) # projection years are always active
    pop_block <- move_dim_blocks(move_pop_re, data$move_re_pops, n_pop, dsem)
    year_block <- move_dim_blocks(move_year_re, active_years, n_years_devs, dsem)
    seas_block <- move_dim_blocks(move_seas_re, data$move_re_seas, n_seas, dsem)
    age_block <- move_dim_blocks(move_age_re, data$move_re_ages, n_ages, dsem)
    sex_block <- move_dim_blocks(move_sex_re, data$move_re_sexes, n_sexes, dsem)
    n_blocks <- function(block_of) max(c(0, block_of), na.rm = TRUE)

    # one level per combination of blocks, and every cell reads the level of its own blocks
    level_by_block <- build_pe_map(c(pair = n_pairs, pop = n_blocks(pop_block), year = n_blocks(year_block),
                                     season = n_blocks(seas_block), age = n_blocks(age_block), sex = n_blocks(sex_block)))
    pair_of_cell <- matrix(NA, n_regions, n_regions_to) # the pair table row of each origin and destination
    pair_of_cell[move_pairs] <- seq_len(n_pairs)
    cell <- function(k) as.vector(slice.index(map_move_devs, k)) # the index on dim k of every cell
    map_move_devs[] <- level_by_block[cbind(pair_of_cell[cbind(cell(2), cell(3))], pop_block[cell(1)], year_block[cell(4)],
                                            seas_block[cell(5)], age_block[cell(6)], sex_block[cell(7)])]

    # figure out process error parameter mapping
    fix_pe <- identical(move_pe_spec, "fix")
    if(is.list(move_pe_spec)) {
      pe_block <- move_dim_blocks(move_pe_spec, seq_len(n_pairs), n_pairs)
    } else if(move_pe_spec == "est_shared") {
      pe_block <- rep(1, n_pairs)
    } else {
      pe_block <- seq_len(n_pairs)
    }
    if(any(is.na(pe_block))) stop("move_pe_spec blocks must cover each of the ", n_pairs, " pairs exactly once.")
    if(!dsem) {
      n_pe_blocks <- n_blocks(pe_block)
      if(!fix_pe) {
        for(i in 1:n_pairs) {
          region_from <- move_pairs[i, 1]
          region_to <- move_pairs[i, 2]
          map_move_pe_pars[region_from, region_to, 1] <- pe_block[i] # log sd
          if(!is.list(move_age_re) && move_age_re == "ar1") map_move_pe_pars[region_from, region_to, 2] <- n_pe_blocks + pe_block[i] # age correlation
          if(!is.list(move_year_re) && move_year_re == "ar1") map_move_pe_pars[region_from, region_to, 3] <- 2 * n_pe_blocks + pe_block[i] # year correlation
        } # end i loop
      }
      if(identical(move_pop_re, "us")) map_pop_corr <- seq_along(map_pop_corr)
      if(identical(move_seas_re, "us")) map_seas_corr <- seq_along(map_seas_corr)
      if(identical(move_sex_re, "us")) map_sex_corr <- seq_along(map_sex_corr)
    }

  } # end if deviations are on

  colnames(move_pairs) <- c("region_from", "region_to")
  input_list$map$move_devs <- factor(as.vector(map_move_devs))
  input_list$data$map_move_devs <- array(as.numeric(input_list$map$move_devs), dim = dev_dims)
  input_list$map$move_pe_pars <- factor(as.vector(map_move_pe_pars))
  input_list$map$move_pop_corr_pars <- factor(map_pop_corr)
  input_list$map$move_seas_corr_pars <- factor(map_seas_corr)
  input_list$map$move_sex_corr_pars <- factor(map_sex_corr)
  input_list$data$move_pairs <- move_pairs
  input_list$data$move_pe_block <- pe_block
  input_list$data$move_pop_block <- pop_block
  input_list$data$move_year_block <- year_block
  input_list$data$move_seas_block <- seas_block
  input_list$data$move_age_block <- age_block
  input_list$data$move_sex_block <- sex_block
  return(input_list)

} # end function

#' Set up movement among regions
#'
#' Sets up unstructured Markov movement (\code{move_type = 0}) or continuous time Markov
#' chain (CTMC) movement (\code{move_type = 1}) among regions, with optional random effects
#' on movement, and builds the movement parameters and their mapping. Call after
#' \code{\link{Setup_Mod_Biologicals}}.
#'
#' @section Unstructured Markov movement (\code{move_type = 0}):
#' Movement out of each region is a multinomial logit with a reference cell, so
#' \code{move_pars} is
#' \code{[n_pop x n_regions x (n_regions - 1) x n_years x n_seas x n_ages x n_sexes]}. The
#' \code{Movement_*blk_spec} arguments share parameters within blocks, and a fully connected
#' adjacency matrix is built automatically. Here, a year block gives a structural break,
#' while \code{move_year_re} gives variation from year to year.
#'
#' @section CTMC movement (\code{move_type = 1}):
#' The rate matrix \eqn{Q} is built from diffusion and preference (taxis) parts, with design
#' matrices from \code{diffusion_formula} and \code{preference_formula} evaluated on
#' \code{ctmc_move_dat}, and the movement matrix in each season is \eqn{\exp(Q \Delta t)}.
#' Blocks are not used, so every \code{Movement_*blk_spec} must be \code{"constant"}, and
#' structure across populations, ages, sexes or seasons goes into the formula covariates
#' instead.
#'
#' @section Movement random effects:
#' Deviations are added to the movement logits under unstructured movement, or to each
#' region's preference under CTMC movement. Each origin and destination pair has its own
#' deviations (\code{[n_regions x (n_regions - 1)]}), or each region under CTMC movement
#' (\code{[n_regions x 1]}), and five switches (\code{move_year_re}, \code{move_age_re},
#' \code{move_pop_re}, \code{move_seas_re} and \code{move_sex_re}) set how they vary over
#' the other dimensions. The density is the Kronecker product of an AR1 over years, an AR1
#' over ages and an unstructured correlation over each of the other dimensions, as for the
#' numbers at age state, where \code{move_pe_pars} holds the log conditional sd and the two
#' AR1 correlations of each process error block, and \code{move_pop_corr_pars},
#' \code{move_seas_corr_pars} and \code{move_sex_corr_pars} hold the unstructured
#' correlations. Note that the marginal sd is larger than the conditional sd by
#' \eqn{1 / \sqrt{1 - \rho^2}} for each \code{"ar1"} dimension. The deviations are random
#' effects with \code{random = "move_devs"} in \code{\link{fit_model}}, or penalized fixed
#' effects without it.
#'
#' The \code{move_re_*} arguments restrict the deviations to some populations, years,
#' seasons, ages and sexes, where every other cell stays at zero and an AR1 or unstructured
#' correlation runs over the active levels only.
#'
#' Under CTMC movement, only differences in preference among regions affect movement, so a
#' constant added to every region's deviation leaves movement unchanged, and only the
#' process error penalty holds the level of the deviations. A deviation larger than an
#' edge's diffusion rate also drives that rate negative, so use
#' \code{ctmc_diffusion_bounds = "upwind"} or \code{"softplus"} whenever the deviations are
#' estimated.

#' @param input_list Input list with \code{$data}, \code{$par}, \code{$map} and
#'   \code{$verbose}.
#' @param move_type Movement model (default = \code{0}). Options:
#'   \itemize{
#'     \item \code{"unstructured"} (\code{0}): Unstructured Markov movement, a multinomial
#'       logit for each region
#'     \item \code{"ctmc"} (\code{1}): Continuous time Markov chain, with diffusion and
#'       preference from formulas
#'   }
#' @param do_recruits_move Whether recruits move (default = \code{0}). Options:
#'   \itemize{
#'     \item \code{0}: Recruits do not move, and age 1 holds no movement deviations
#'     \item \code{1}: Recruits move
#'   }
#' @param use_fixed_movement Whether movement is estimated or fixed (default = \code{0}).
#'   Options:
#'   \itemize{
#'     \item \code{0}: Estimated
#'     \item \code{1}: Fixed at \code{Fixed_Movement}, with every movement parameter mapped
#'       off
#'   }
#' @param Fixed_Movement Fixed movement fractions
#'   \code{[n_pop x n_regions x n_regions x n_years x n_seas x n_ages x n_sexes]}, where
#'   each row (the fish leaving one region) sums to one (default = \code{NULL}, no movement).
#'   Required when \code{use_fixed_movement = 1}, where a matrix with only some values
#'   missing is refused.
#' @param Use_Movement_Prior Whether Dirichlet priors from \code{Movement_prior} are placed
#'   on the movement rows (default = \code{0}). Options:
#'   \itemize{
#'     \item \code{0}: Not used
#'     \item \code{1}: Used
#'   }
#' @param Movement_prior Data frame of Dirichlet priors with columns \code{pop},
#'   \code{region_from}, \code{year}, \code{seas}, \code{age}, \code{sex} and \code{alpha}
#'   (default = \code{NULL}). \code{alpha} is a list column, each element a vector of
#'   \code{n_regions} concentrations for movement out of \code{region_from}, where values
#'   near 1 are uninformative and larger values concentrate toward equal movement. Read when
#'   \code{Use_Movement_Prior = 1}.
#' @param Movement_popblk_spec Population blocks for the movement parameters,
#'   \code{"constant"} or a list of population indices, such as \code{list(c(1, 2), 3)}
#'   (default = \code{"constant"}). Must be \code{"constant"} under \code{move_type = 1}.
#' @param Movement_ageblk_spec Age blocks for the movement parameters, \code{"constant"} or
#'   a list of age indices, such as \code{list(1:4, 5:10)} for a juvenile and an adult block
#'   (default = \code{"constant"}). Must be \code{"constant"} under \code{move_type = 1},
#'   and cannot be used together with \code{move_age_re}.
#' @param Movement_yearblk_spec Year blocks for the movement parameters, \code{"constant"}
#'   or a list of year indices, such as \code{list(1:20, 21:40)} for a structural break
#'   (default = \code{"constant"}). Must be \code{"constant"} under \code{move_type = 1},
#'   and cannot be used together with \code{move_year_re}.
#' @param Movement_seasblk_spec Season blocks for the movement parameters, \code{"constant"}
#'   or a list of season indices (default = \code{"constant"}). Must be \code{"constant"}
#'   under \code{move_type = 1}.
#' @param Movement_sexblk_spec Sex blocks for the movement parameters, \code{"constant"} or
#'   a list of sex indices, such as \code{list(1, 2)} for sex-specific movement
#'   (default = \code{"constant"}). Must be \code{"constant"} under \code{move_type = 1}.
#' @param move_year_re How the movement deviations vary across years
#'   (default = \code{"none"}). Options:
#'   \itemize{
#'     \item \code{"none"}: One deviation shared across years
#'     \item \code{"iid"}: Independent across years
#'     \item \code{"ar1"}: AR1 across years
#'     \item \code{"dsem"}: The density comes from the arrows given to
#'       \code{\link{Setup_Mod_DSEM}}, with one series per cell, and \code{move_pe_pars} are
#'       not used
#'   }
#'   Cannot be used with a \code{Movement_yearblk_spec} other than \code{"constant"}. When
#'   every switch is \code{"none"}, there are no deviations.
#' @param move_age_re How the movement deviations vary across ages
#'   (default = \code{"none"}). Options:
#'   \itemize{
#'     \item \code{"none"}: One deviation shared across ages
#'     \item \code{"iid"}: Independent across ages
#'     \item \code{"ar1"}: AR1 across ages
#'   }
#'   Must be \code{"none"} under \code{move_year_re = "dsem"}, and cannot be used with a
#'   \code{Movement_ageblk_spec} other than \code{"constant"}.
#' @param move_pop_re How the movement deviations vary across populations
#'   (default = \code{"none"}). Options:
#'   \itemize{
#'     \item \code{"none"}: One deviation shared across populations
#'     \item \code{"iid"}: Independent across populations
#'     \item \code{"us"}: Unstructured correlation, with \eqn{n(n-1)/2} parameters shared by
#'       every pair
#'     \item A list of blocks, such as \code{list(1:2, 3)}: Populations in a block share one
#'       deviation, and blocks are independent
#'   }
#'   Blocks must cover each active population once, and \code{"us"} needs at least two.
#'   Neither \code{"us"} nor a list can be used under \code{move_year_re = "dsem"}.
#' @param move_seas_re How the movement deviations vary across seasons, with the same
#'   options as \code{move_pop_re} (default = \code{"none"}).
#' @param move_sex_re How the movement deviations vary across sexes, with the same options
#'   as \code{move_pop_re} (default = \code{"none"}).
#' @param move_re_pops Populations the movement deviations are estimated for
#'   (default = \code{NULL}, all populations).
#' @param move_re_years Year indices the movement deviations are estimated for
#'   (default = \code{NULL}, all years). Projection years are always included.
#' @param move_re_seas Seasons the movement deviations are estimated for
#'   (default = \code{NULL}, all seasons).
#' @param move_re_ages Age indices the movement deviations are estimated for
#'   (default = \code{NULL}, all ages, or ages 2 and up when \code{do_recruits_move = 0}).
#' @param move_re_sexes Sexes the movement deviations are estimated for
#'   (default = \code{NULL}, all sexes).
#' @param move_pe_spec How the process error parameters (\code{move_pe_pars}) are shared
#'   across pairs (default = \code{"est_all"}). Options:
#'   \itemize{
#'     \item \code{"est_all"}: Each pair has its own log sd and AR1 correlations
#'     \item \code{"est_shared"}: One set shared by every pair
#'     \item \code{"fix"}: Log sd and AR1 correlations fixed at their starting values, while
#'       the deviations are still estimated
#'     \item A list of blocks of rows of the pair table (\code{input_list$data$move_pairs}):
#'       One set per block
#'   }
#'   The pair table lists origins and destinations with an edge in the adjacency matrix, in
#'   origin then destination order (one row per region under CTMC movement). The
#'   unstructured correlations are always shared by every pair.
#' @param ctmc_move_dat Data frame of CTMC covariates, one row per population, region, year,
#'   season, age and sex, with columns \code{pop}, \code{regions}, \code{years},
#'   \code{seas}, \code{ages}, \code{sexes} and every covariate the formulas use
#'   (default = \code{NULL}). Required under \code{move_type = 1}. Years past the last model
#'   year are set to the last model year, so splines are not extrapolated.
#' @param adjacency_mat Adjacency matrix \code{[n_regions x n_regions]}, with \code{1} for
#'   regions that are connected and \code{0} otherwise (default = \code{NULL}). Required
#'   under \code{move_type = 1}, and built as fully connected under \code{move_type = 0}.
#'   The diagonal must be \code{0}, since staying in a region comes from the rate matrix, so
#'   a fully connected matrix is \code{1 - diag(n_regions)}.
#' @param area_r Region areas \code{[n_regions]}, used to scale the CTMC diffusion rates
#'   (default = \code{rep(1, n_regions)}). Only used under \code{move_type = 1}.
#' @param diffusion_formula Formula for the CTMC diffusion linear predictor, on the log scale
#'   (diffusion = \code{exp(2 * X \%*\% log_move_diffusion_pars)}), such as
#'   \code{~ bs(depth, df = 4)} or, with \code{move_steps}, \code{~ 0 + factor(regions) +
#'   factor(regions):(cospi(2 * doy) + sinpi(2 * doy))} for each region's speed over the year (default =
#'   \code{NULL}). Required under \code{move_type = 1}, and every variable must be in
#'   \code{ctmc_move_dat}.
#' @param preference_formula Formula for the CTMC preference (taxis) linear predictor
#'   (default = \code{NULL}). Required under \code{move_type = 1}. A formula with no terms
#'   gives pure diffusion.
#' @param ctmc_diffusion_bounds How the CTMC rate matrix is kept valid (no negative rates
#'   between regions) where preference outweighs diffusion (default = \code{0}). Options:
#'   \itemize{
#'     \item \code{"none"} (\code{0}): No bound
#'     \item \code{"softplus"} (\code{1}): Softplus of diffusion plus the preference
#'       difference, with width \code{ctmc_diffusion_eps}
#'     \item \code{"upwind"} (\code{2}): Diffusion kept whole, with only the down-gradient
#'       preference added, \eqn{\theta + \max(d, 0)}
#'     \item \code{"sg"} (\code{3}): Scharfetter-Gummel flux, smooth and positive with no
#'       width to choose
#'   }
#'   A bounded form is recommended whenever the preference formula has terms or the movement
#'   deviations are estimated.
#' @param ctmc_diffusion_eps Width of the softplus under
#'   \code{ctmc_diffusion_bounds = "softplus"} (default = \code{0.1}). An edge where
#'   preference cancels diffusion has a rate of \code{eps * log(2)}, so this is also a floor
#'   on movement.
#' @param move_timing Order of movement and mortality within a season (default = \code{0}).
#'   Options:
#'   \itemize{
#'     \item \code{"movement_first"} (\code{0}): Movement, then mortality
#'     \item \code{"mortality_first"} (\code{1}): Mortality, then movement
#'     \item \code{"simultaneous"} (\code{2}): Both together, through the matrix exponential
#'       of \eqn{Q \Delta - \mathrm{diag}(Z)}. Requires \code{move_type = 1} and
#'       \code{use_fixed_movement = 0}
#'   }
#' @param ctmc_scale_by_seasdur Time units of the CTMC rate matrix (default = \code{1}).
#'   Options:
#'   \itemize{
#'     \item \code{0}: A rate per season, exponentiated once per season whatever its
#'       duration
#'     \item \code{1}: An annual rate, scaled by the season duration (\code{seasdur}), so
#'       movement and mortality share time units
#'   }
#'   Only matters under \code{move_type = 1} with \code{n_seas > 1}, and is set to \code{1}
#'   under \code{move_timing = 2}.
#' @param move_expm_nsub How the matrix exponential of the CTMC rate matrix is computed
#'   (default = \code{0}). \code{0} uses \code{Matrix::expm}, while a power of two \eqn{n}
#'   uses \eqn{n} implicit backward Euler substeps, \eqn{(I - A/n)^{-n}}, which gives a
#'   faster gradient but is a first-order approximation. Only used under
#'   \code{move_type = 1} with \code{use_fixed_movement = 0}.
#' @param move_steps Splits seasons into steps, so movement rates can change within a season
#'   while catch, fishing and data stay by season (default = \code{NULL}, one set of rates per
#'   season). A vector of step lengths in time order from 1 January, where only the relative
#'   lengths matter: \code{rep(1, 12)} for equal months, \code{rep(1, 365)} for days. A step
#'   that spans two seasons is cut where the first one ends. Requires \code{move_type = 1}, and
#'   is meant for \code{move_timing = 2}. Under 0 and 1 only the season's movement matrix changes.
#'
#'   Each row of \code{ctmc_move_dat} is repeated for every step in its season, with columns
#'   \code{step} and \code{doy} (the middle of the step, as a fraction of the year) that the
#'   formulas can use, for example \code{~ 0 + factor(regions) +
#'   factor(regions):(cospi(2 * doy) + sinpi(2 * doy))} for a yearly cycle in each region. To use
#'   covariates that change by step, supply \code{ctmc_move_dat} with its own \code{step} column.
#'
#'   The report gives each step's rates in \code{Mrate_step} and their season averages in
#'   \code{Mrate}. Projections and simulations need \code{Mrate_step} and \code{move_step_dat} to
#'   move fish by step, and use the season average otherwise. More steps take longer to run.
#' @param ... Starting values by name:
#'   \itemize{
#'     \item \code{move_pars}:
#'       \code{[n_pop x n_regions x (n_regions - 1) x n_years x n_seas x n_ages x n_sexes]}
#'       (default = \code{0})
#'     \item \code{log_move_diffusion_pars}: One per diffusion design column
#'       (default = \code{log(0.1)})
#'     \item \code{move_preference_pars}: One per preference design column
#'       (default = \code{0})
#'     \item \code{move_devs}: \code{[n_pop x n_regions x (n_regions - 1) x (n_years +
#'       n_proj_yrs_devs) x n_seas x n_ages x n_sexes]}, with the third dimension \code{1}
#'       under \code{move_type = 1} (default = \code{0})
#'     \item \code{move_pe_pars}: \code{[n_regions x (n_regions - 1) x 3]}, with the second
#'       dimension \code{1} under \code{move_type = 1} (default = \code{0})
#'     \item \code{move_pop_corr_pars}, \code{move_seas_corr_pars},
#'       \code{move_sex_corr_pars}: Unstructured correlations (default = \code{0})
#'   }
#'
#' @return Updated \code{input_list} with movement data, parameters and mapping.
#'
#' @export Setup_Mod_Movement
#' @family Model Setup
Setup_Mod_Movement <- function(input_list,
                               move_type = 0,
                               do_recruits_move = 0,
                               use_fixed_movement = 0,
                               Fixed_Movement = NULL,
                               Use_Movement_Prior = 0,
                               Movement_prior = NULL,
                               Movement_popblk_spec = 'constant',
                               Movement_ageblk_spec = 'constant',
                               Movement_yearblk_spec = 'constant',
                               Movement_seasblk_spec = 'constant',
                               Movement_sexblk_spec = 'constant',
                               move_year_re = 'none',
                               move_age_re = 'none',
                               move_pop_re = 'none',
                               move_seas_re = 'none',
                               move_sex_re = 'none',
                               move_re_pops = NULL,
                               move_re_years = NULL,
                               move_re_seas = NULL,
                               move_re_ages = NULL,
                               move_re_sexes = NULL,
                               move_pe_spec = 'est_all',
                               ctmc_move_dat = NULL,
                               adjacency_mat = NULL,
                               area_r = rep(1, input_list$data$n_regions),
                               diffusion_formula = NULL,
                               preference_formula = NULL,
                               ctmc_diffusion_bounds = 0,
                               ctmc_diffusion_eps = 0.1,
                               move_timing = 0,
                               ctmc_scale_by_seasdur = 1,
                               move_expm_nsub = 0,
                               move_steps = NULL,
                               ...
) {

  messages_list <<- character(0) # string to attach to for printing messages
  starting_values <- list(...) # get starting values if there are any
  move_step_dat <- NULL # seasons not split into steps unless move_steps is given
  if(input_list$store_config) input_list$config$Setup_Mod_Movement <- mget(names(formals()))[-1]
  if(is.null(Fixed_Movement)) Fixed_Movement <- NA # left NULL, filled in as no movement below

  # options can be names or integer codes, so names become codes here
  move_type <- convert_to_numeric(move_type, list(unstructured = 0, ctmc = 1))
  move_timing <- convert_to_numeric(move_timing, list(movement_first = 0, mortality_first = 1, simultaneous = 2))
  if(!is.null(move_steps) && move_type != 1) stop("move_steps needs CTMC movement (move_type = 1).")

  # Input Validation --------------------------------------------------------

  # a matrix that is used and only partly given is refused, since filling in no movement would hide the gap
  movement_missing <- is.na(Fixed_Movement)
  if(any(movement_missing) && !all(movement_missing) && isTRUE(use_fixed_movement == 1)) {
    stop("Fixed_Movement has ", sum(movement_missing), " missing values among its ", length(Fixed_Movement),
         " fractions. Give every fraction, or Fixed_Movement = NULL for no movement.")
  }

  # If no movement matrix is provided
  if(any(movement_missing)) {
    Fixed_Movement <- array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions, input_list$data$n_regions,
                                       length(input_list$data$years), input_list$data$n_seas,
                                       length(input_list$data$ages), input_list$data$n_sexes))
    for(p in 1:input_list$data$n_pop) {
      Fixed_Movement[p,,,,,,] <- diag(1, input_list$data$n_regions)
    } # end p loop
  }

  # Check fixed movement matrix
  if(!use_fixed_movement %in% c(0,1)) {
    stop('Options for fixing movement are not correctly specified. The options are use_fixed_movement == 0 (dont use and estiamte movement parameters), or == 1 (use)')
  } else {
    collect_message("Movement is: ", ifelse(use_fixed_movement == 0, "Estimated", "Fixed"))
  }
  if(use_fixed_movement == 1) check_data_dimensions(
    Fixed_Movement,
    n_pop = input_list$data$n_pop,
    n_regions = input_list$data$n_regions,
    n_years = length(input_list$data$years),
    n_ages = length(input_list$data$ages),
    n_sexes = input_list$data$n_sexes,
    n_seas = input_list$data$n_seas,
    what = 'Fixed_Movement'
  )
  if(use_fixed_movement == 1) check_movement_rows(Fixed_Movement, "Fixed_Movement") # every region's fish go somewhere

  # Check for movement priors
  if(!Use_Movement_Prior %in% c(0,1)) {
    stop('Options for movement priors not correctly specified. The options are Use_Movement_Prior == 0 (dont use), or == 1 (use)')
  } else {
    collect_message("Movement priors are: ", ifelse(Use_Movement_Prior == 0, "Not Used", "Used"))
  }
  if(Use_Movement_Prior == 1 && isTRUE(input_list$data$prior_jacobian == 1) && move_type == 1) collect_message("prior_jacobian = 1 adds nothing to the movement prior under CTMC movement, which has no closed form Jacobian.")

  # Check for recruits moving
  if(!do_recruits_move %in% c(0,1)) {
    stop('Movement for recruits is not correctly specified. The options are do_recruits_move == 0 (they dont move), or == 1 (they move)')
  } else {
    collect_message("Recruits are: ", ifelse(do_recruits_move == 0, "Not Moving", "Moving"))
  }

  # the active levels of each dim; every other level holds no deviation
  n_yrs <- length(input_list$data$years); n_ages <- length(input_list$data$ages)
  if(is.null(move_re_pops)) move_re_pops <- seq_len(input_list$data$n_pop)
  if(is.null(move_re_sexes)) move_re_sexes <- seq_len(input_list$data$n_sexes)
  if(is.null(move_re_years)) move_re_years <- seq_len(n_yrs)
  if(is.null(move_re_seas)) move_re_seas <- seq_len(input_list$data$n_seas)
  if(is.null(move_re_ages)) move_re_ages <- if(do_recruits_move == 0 && n_ages >= 2) 2:n_ages else seq_len(n_ages)
  if(!all(move_re_pops %in% seq_len(input_list$data$n_pop)) || length(move_re_pops) == 0) stop("move_re_pops must index the populations.")
  if(!all(move_re_sexes %in% seq_len(input_list$data$n_sexes)) || length(move_re_sexes) == 0) stop("move_re_sexes must index the sexes.")
  if(!all(move_re_years %in% seq_len(n_yrs)) || length(move_re_years) == 0) stop("move_re_years must index the model years.")
  if(!all(move_re_seas %in% seq_len(input_list$data$n_seas)) || length(move_re_seas) == 0) stop("move_re_seas must index the seasons.")
  if(!all(move_re_ages %in% seq_len(n_ages)) || length(move_re_ages) == 0) stop("move_re_ages must index the model ages.")
  if(do_recruits_move == 0 && n_ages >= 2 && 1 %in% move_re_ages) stop("move_re_ages names age 1, but recruits do not move (do_recruits_move = 0), so age 1 can hold no deviation.")

  # movement random effects, how the deviations vary over each dim. a list of blocks shares one deviation within each block
  is_switch <- function(value, allowed) !is.list(value) && length(value) == 1 && value %in% allowed
  if(!is_switch(move_year_re, c("none", "iid", "ar1", "dsem"))) stop("move_year_re should be 'none', 'iid', 'ar1' or 'dsem'. Blocks over years belong on the mean (Movement_yearblk_spec).")
  if(!is_switch(move_age_re, c("none", "iid", "ar1"))) stop("move_age_re should be 'none', 'iid' or 'ar1'. Blocks over ages belong on the mean (Movement_ageblk_spec).")
  check_blocks <- function(value, name, active) {
    if(is.list(value)) {
      in_blocks <- unlist(value)
      if(any(duplicated(in_blocks)) || !setequal(in_blocks, active)) stop(name, " blocks must cover each active level exactly once: ", paste(active, collapse = ", "), ".")
    } else if(!is_switch(value, c("none", "iid", "us"))) stop(name, " should be 'none', 'iid', 'us', or a list of blocks of levels sharing one deviation.")
  }
  check_blocks(move_pop_re, "move_pop_re", move_re_pops)
  check_blocks(move_seas_re, "move_seas_re", move_re_seas)
  check_blocks(move_sex_re, "move_sex_re", move_re_sexes)
  if(!is.list(move_pe_spec) && !is_switch(move_pe_spec, c("est_all", "est_shared", "fix"))) stop("move_pe_spec should be 'est_all', 'est_shared', 'fix', or a list of blocks of pairs sharing an sd and correlations.")
  if(identical(move_pop_re, "us") && length(move_re_pops) < 2) stop("move_pop_re = 'us' needs at least two active populations.")
  if(identical(move_seas_re, "us") && length(move_re_seas) < 2) stop("move_seas_re = 'us' needs at least two active seasons.")
  if(identical(move_sex_re, "us") && length(move_re_sexes) < 2) stop("move_sex_re = 'us' needs at least two active sexes.")
  if(identical(move_year_re, "ar1") && length(move_re_years) < 2) stop("move_year_re = 'ar1' needs at least two active years.")
  if(identical(move_age_re, "ar1") && length(move_re_ages) < 2) stop("move_age_re = 'ar1' needs at least two active ages.")
  move_dsem <- identical(move_year_re, "dsem")
  takes_structure <- function(value) is.list(value) || identical(value, "us")
  any_structure <- takes_structure(move_pop_re) || takes_structure(move_seas_re) || takes_structure(move_sex_re)
  if(move_dsem && (!identical(move_age_re, "none") || any_structure)) {
    stop("move_year_re = 'dsem' gives every cell its density through the dsem arrows, so move_age_re must be 'none' and no other switch can be 'us' or a block list.")
  }

  # a year or age block on the mean and deviations over the same dim describe one thing twice
  if(!identical(move_year_re, "none") && !identical(Movement_yearblk_spec, "constant")) stop("Movement_yearblk_spec blocks the mean over years while move_year_re gives the deviations their own variation over years. Use one or the other.")
  if(!identical(move_age_re, "none") && !identical(Movement_ageblk_spec, "constant")) stop("Movement_ageblk_spec blocks the mean over ages while move_age_re gives the deviations their own variation over ages. Use one or the other.")
  describe <- function(value) if(is.list(value)) paste0(length(value), " blocks") else value
  collect_message("Movement deviations vary over years: ", move_year_re, ", ages: ", move_age_re, ", populations: ", describe(move_pop_re), ", seasons: ", describe(move_seas_re), ", sexes: ", describe(move_sex_re), "; process error: ", describe(move_pe_spec))

  # the dsem supplies the deviations' density, so the movement process error parameters are read by nothing
  if(move_dsem) {
    input_list$data$dsem_declared <- union(input_list$data$dsem_declared, "move")
    collect_message("move_year_re = 'dsem': the movement deviations' density comes from Setup_Mod_DSEM, and move_pe_pars stay at their start.")
  }
  code_of <- function(value) if(is.list(value)) 1 else c(none = 0, iid = 1, ar1 = 2, us = 2, dsem = 1)[[value]] # 0 none, 1 iid or blocks, 2 ar1 or unstructured
  input_list$data$move_dsem <- as.numeric(move_dsem)
  input_list$data$move_year_re <- code_of(move_year_re)
  input_list$data$move_age_re <- code_of(move_age_re)
  input_list$data$move_pop_re <- code_of(move_pop_re)
  input_list$data$move_seas_re <- code_of(move_seas_re)
  input_list$data$move_sex_re <- code_of(move_sex_re)
  input_list$data$move_re_pops <- as.integer(sort(move_re_pops))
  input_list$data$move_re_sexes <- as.integer(sort(move_re_sexes))
  input_list$data$move_re_years <- as.integer(sort(move_re_years))
  input_list$data$move_re_seas <- as.integer(sort(move_re_seas))
  input_list$data$move_re_ages <- as.integer(sort(move_re_ages))



  if(!move_type %in% c(0, 1)) stop('move_type must be 0 (unstructured) or 1 (Continuous Time Markov Chain)')
  collect_message("Movement type is: ", ifelse(move_type == 0, "Unstructured Markov", "Continuous Time Markov Chain"))

  # Check movement / mortality sequencing
  if(!move_timing %in% c(0, 1, 2)) {
    stop('move_timing is not correctly specified. The options are move_timing == 0 (movement then mortality),
         == 1 (mortality then movement), or == 2 (continuous, simultaneous movement and mortality)')
  }

  collect_message("Movement timing is: ", c("Movement then mortality",
                                            "Mortality then movement",
                                            "Continuous (simultaneous)")[move_timing + 1])

  # continuous movement needs an instantaneous rate matrix, which only exists for an estimated CTMC.
  # a discrete multinomial-logit matrix has no guaranteed real generator, so refuse rather than try
  if(move_timing == 2) {
    if(move_type != 1) {
      stop("move_timing == 2 (continuous movement) requires move_type == 1 (CTMC). ",
           "Unstructured multinomial-logit movement has no instantaneous rate matrix, and one ",
           "cannot in general be recovered from the movement fractions.")
    }
    if(use_fixed_movement == 1) {
      stop("move_timing == 2 (continuous movement) requires use_fixed_movement == 0. ",
           "A fixed movement matrix supplies transition fractions, not the instantaneous rates ",
           "that continuous movement needs.")
    }
  }

  if(!ctmc_scale_by_seasdur %in% c(0, 1)) {
    stop('ctmc_scale_by_seasdur is not correctly specified. The options are 0 (unscaled, one exponentiation per season) or 1 (scale by season duration)')
  }

  # Matrix exponential evaluation. Backward Euler trades accuracy for a quicker eval
  if(!is.numeric(move_expm_nsub) || length(move_expm_nsub) != 1 || is.na(move_expm_nsub) ||
     move_expm_nsub != as.integer(move_expm_nsub) || move_expm_nsub < 0) {
    stop('move_expm_nsub is not correctly specified. It must be a single non-negative integer: 0 (exact, Matrix::expm) or the number of implicit backward Euler substeps.')
  }

  move_expm_nsub <- as.integer(move_expm_nsub)

  # Substeps are applied by repeated squaring, which reaches powers of two exactly and
  # nothing else. The scheme is first order regardless, so a finer ladder would buy nothing.
  if(move_expm_nsub > 0 && bitwAnd(move_expm_nsub, move_expm_nsub - 1) != 0) {
    stop('move_expm_nsub must be a power of two (1, 2, 4, 8, ... ), since substeps are applied by repeated squaring. Got ', move_expm_nsub, '.')
  }

  if(move_type == 1 && use_fixed_movement == 0) {
    if(move_expm_nsub == 0) {
      collect_message("Matrix exponential is: exact (Matrix::expm)")
    } else {
      collect_message("Matrix exponential is: implicit backward Euler with ", move_expm_nsub,
                           " substep(s), (I - A/n)^-n. First order in 1/n; the exponential is approximated, not reproduced.")
    }
  } else if(move_expm_nsub != 0) {
    collect_message("move_expm_nsub ignored: matrix exponentials are only taken for an estimated CTMC generator (move_type = 1 with use_fixed_movement = 0).")
    move_expm_nsub <- 0
  }

  # Mixing an unscaled generator with seasdur-scaled mortality is dimensionally inconsistent,
  # so continuous movement forces the scaling on.
  if(move_timing == 2 && ctmc_scale_by_seasdur == 0) {
    collect_message("ctmc_scale_by_seasdur forced to 1: continuous movement requires the generator and mortality to share time units.")
    ctmc_scale_by_seasdur <- 1
  }

  if(move_type == 1 && input_list$data$n_seas > 1) {
    collect_message("CTMC generator time units: ", ifelse(ctmc_scale_by_seasdur == 1,
                                                          "annual rate, scaled by seasdur each season",
                                                          "per-season rate, unscaled"))
  }

  # Check movement blocks (for unstructured markov)
  if(move_type == 0) {
    if(!is.null(Movement_popblk_spec)) if(!typeof(Movement_popblk_spec) %in% c("list", "character", NULL)) stop("Movement fixed effects population blocks are not correctly specified, it needs to be either a list object or set at 'constant'. For example, if we had 10 years and wanted 2 population blocks, this would be list(1,2).")
    if(!is.null(Movement_ageblk_spec)) if(!typeof(Movement_ageblk_spec) %in% c("list", "character", NULL)) stop("Movement fixed effects age blocks are not correctly specified, it needs to be either a list object or set at 'constant'. For example, if we had 10 ages and wanted 2 age blocks, this would be list(c(1:5), c(6:10)) such that ages 1 - 5 are a block, and ages 6 - 10 are a block.")
    if(!is.null(Movement_yearblk_spec)) if(!typeof(Movement_yearblk_spec) %in% c("list", "character", NULL)) stop("Movement fixed effects year blocks are not correctly specified, it needs to be either a list object or set at 'constant'. For example, if we had 10 years and wanted 2 year blocks, this would be list(c(1:5), c(6:10)) such that years 1 - 5 are a block, and years 6 - 10 are a block.")
    if(!is.null(Movement_sexblk_spec)) if(!typeof(Movement_sexblk_spec) %in% c("list", "character", NULL)) stop("Movement fixed effects sex blocks are not correctly specified, it needs to be either a list object or set at 'constant'. For example, if we had 2 sexes and wanted sex-specific movement, this would be list(1, 2).")
    if(!is.null(Movement_seasblk_spec)) if(!typeof(Movement_seasblk_spec) %in% c("list", "character", NULL)) stop("Movement fixed effects season blocks are not correctly specified, it needs to be either a list object or set at 'constant'. For example, if we had 4 seasons and wanted 2 season blocks, this would be list(c(1:2), c(3:4)) such that seasons 1 - 2 are a block, and seasons 3 - 4 are a block.")
    if(is.list(Movement_popblk_spec)) {
      collect_message("Movement fixed effect blocks are specified with ", length(Movement_popblk_spec), " population blocks")
    } else {
      collect_message("Movement fixed effect blocks are population-invariant")
    }
    if(is.list(Movement_seasblk_spec)) {
      collect_message("Movement fixed effect blocks are specified with ", length(Movement_seasblk_spec), " seas blocks")
    } else {
      collect_message("Movement fixed effect blocks are season-invariant")
    }
    if(is.list(Movement_sexblk_spec)) {
      collect_message("Movement fixed effect blocks are specified with ", length(Movement_sexblk_spec), " sex blocks")
    } else {
      collect_message("Movement fixed effect blocks are sex-invariant")
    }
    if(is.list(Movement_yearblk_spec)) {
      collect_message("Movement fixed effect blocks are specified with ", length(Movement_yearblk_spec), " year blocks")
    } else {
      collect_message("Movement fixed effect blocks are time-invariant")
    }
    if(is.list(Movement_ageblk_spec)) {
      collect_message("Movement fixed effect blocks are specified with ", length(Movement_ageblk_spec), " age blocks")
    } else {
      collect_message("Movement fixed effect blocks are age-invariant")
    }
    # create fully connected adjacency matrix
    adjacency_mat <- base::matrix(1, nrow = input_list$data$n_regions, ncol = input_list$data$n_regions)
    diag(adjacency_mat) <- 0
  }

  # Check CTMC movement
  if(move_type == 1) {

    # Make sure blocks are not specified
    if(!identical(Movement_popblk_spec, "constant") ||
       !identical(Movement_ageblk_spec, "constant") ||
       !identical(Movement_yearblk_spec, "constant") ||
       !identical(Movement_sexblk_spec, "constant") ||
       !identical(Movement_seasblk_spec, "constant")) {
      stop("Movement blocks (pop, age, year, seas, or sex) must be 'constant' when CTMC movement is used.")
    }

    # check adjacency matrix
    if(is.null(adjacency_mat)) stop("adjacency_mat is required for CTMC movement (move_type = 1)")
    if(nrow(adjacency_mat) != input_list$data$n_regions ||
       ncol(adjacency_mat) != input_list$data$n_regions) {
      stop("adjacency_mat must be a square matrix with dimensions n_regions x n_regions")
    }
    if(anyNA(adjacency_mat)) stop("adjacency_mat cannot contain NA values")
    if(!all(adjacency_mat %in% c(0, 1))) stop("adjacency_mat entries must be 0 (not connected) or 1 (connected)")

    # Guard for adjacency matrix
    if(any(diag(adjacency_mat) != 0)) {
      stop("adjacency_mat must have a zero diagonal, since residency is implied by the generator rather than specified. ",
           "Non-zero diagonal entries in region(s): ", paste(which(diag(adjacency_mat) != 0), collapse = ", "), ". ",
           "Note that diag(1, n_regions) is the identity matrix, not an adjacency matrix; ",
           "a fully connected matrix is 1 - diag(n_regions).")
    }

    # with no off-diagonal connections nothing can move and diffusion is unidentifiable
    if(use_fixed_movement == 0 && all(adjacency_mat == 0)) {
      stop("adjacency_mat has no off-diagonal connections, so no transitions are possible and the CTMC diffusion ",
           "parameters are unidentifiable. Set use_fixed_movement = 1 to run without movement.")
    }

    # check area sizes
    if(is.null(area_r)) stop("area_r is required for CTMC movement (move_type = 1)")
    if(length(area_r) != input_list$data$n_regions) stop("area_r must have length n_regions")

    # check ctmc data frame
    required_cols <- c("pop", "regions", "years", "seas", "ages", "sexes")
    if(!all(required_cols %in% names(ctmc_move_dat))) {
      missing <- setdiff(required_cols, names(ctmc_move_dat))
      stop("ctmc_move_dat must have columns: ", paste(required_cols, collapse = ", "),
           "\n  Missing: ", paste(missing, collapse = ", "))
    }

    # seasons split into steps, with each row repeated for every step of its season, with the step's day of year
    if(!is.null(move_steps)) {
      if(use_fixed_movement == 1) stop("move_steps needs estimated CTMC movement (use_fixed_movement = 0).")
      move_step_dat <- make_move_steps(move_steps, input_list$data$seasdur)
      if(!"step" %in% names(ctmc_move_dat)) {
        step_cols <- move_step_dat[, c("step", "seas", setdiff("doy", names(ctmc_move_dat)))] # a doy already there is kept
        ctmc_move_dat <- merge(ctmc_move_dat, step_cols, by = "seas", sort = FALSE)
      }
      if(any(!ctmc_move_dat$step %in% move_step_dat$step) || any(move_step_dat$seas[ctmc_move_dat$step] != ctmc_move_dat$seas)) {
        stop("ctmc_move_dat has a step column that does not match the steps and seasons of move_steps.")
      }
      if(move_timing != 2) collect_message("move_steps under move_timing ", move_timing, ": only each season's movement matrix (its steps in order) changes. move_timing = 2 is recommended.")
      collect_message("Movement steps: ", nrow(move_step_dat), " a year, each season's fish moving through its own in order")
    }

    # Extract variables from formulas and check they exist in ctmc_move_dat
    diffusion_vars <- all.vars(diffusion_formula)
    preference_vars <- all.vars(preference_formula)

    # Check formulas
    if(is.null(diffusion_formula)) stop("diffusion_formula is required for CTMC movement")
    if(is.null(preference_formula)) stop("preference_formula is required for CTMC movement")

    # Check diffusion formula variables
    missing_diff <- setdiff(diffusion_vars, names(ctmc_move_dat))
    if(length(missing_diff) > 0) {
      stop("Variables in diffusion_formula not found in ctmc_move_dat:\n",
           "  Missing: ", paste(missing_diff, collapse = ", "), "\n",
           "  Available: ", paste(names(ctmc_move_dat), collapse = ", "))
    }

    # Check preference formula variables
    missing_pref <- setdiff(preference_vars, names(ctmc_move_dat))
    if(length(missing_pref) > 0) {
      stop("Variables in preference_formula not found in ctmc_move_dat:\n",
           "  Missing: ", paste(missing_pref, collapse = ", "), "\n",
           "  Available: ", paste(names(ctmc_move_dat), collapse = ", "))
    }

    # Coerce CTMC years > n_yrs to equal n_yrs if that is the case; makes sure we are not extrapolating splines
    # while allowing for covariate projections
    proj_year_idx <- which(ctmc_move_dat$years > length(input_list$data$years))
    if(length(proj_year_idx) > 0) {
      ctmc_move_dat$model_year <- ctmc_move_dat$years # each row's own year, which its covariates are used in
      ctmc_move_dat$years[proj_year_idx] <- length(input_list$data$years)
      skipped <- setdiff(seq(length(input_list$data$years) + 1, max(ctmc_move_dat$model_year)), ctmc_move_dat$model_year)
      if(length(skipped) > 0) stop("ctmc_move_dat has no rows for year(s) ", paste(skipped, collapse = ", "), " but has later ones. Give covariates for every projected year up to the last one.")
      collect_message("ctmc_move_dat has years > n_yrs for projections. These years are capped at n_yrs to prevent spline extrapolation, while allowing for covariate projections.")
    }
  }

  # check movement prior
  if(!is.null(Movement_prior)) {
    required_cols <- c("pop", "region_from", 'year', 'seas', "age", "sex", "alpha")
    missing_cols <- setdiff(required_cols, names(Movement_prior))
    if(length(missing_cols) > 0) stop("Movement_prior is missing required columns: ", paste(missing_cols, collapse = ", "))

    # check dimensions for alpha
    for(i in seq_len(nrow(Movement_prior))) {
      alpha_vec <- Movement_prior$alpha[[i]]
      if(length(alpha_vec) != input_list$data$n_regions) stop("Row ", i, ": alpha vector has length ", length(alpha_vec), " but should have length ", input_list$data$n_regions)
    } # end i loop
  }

  # make collapsed adjacency matrix
  adjacency_collapsed = base::matrix(NA, nrow = input_list$data$n_regions, ncol = input_list$data$n_regions - 1) # get collapsed adjacency matrix
  # create collapsed adjacency matrix for indexing devs that should be penalized
  for(r in 1:input_list$data$n_regions) {
    counter_col <- 1
    for(rr_full in 1:input_list$data$n_regions) {
      if(r != rr_full) {  # Skip diagonal
        adjacency_collapsed[r, counter_col] = as.numeric(adjacency_mat[r, rr_full])
        counter_col = counter_col + 1
      } # end if
    } # end rr_full
  } # end r loop

  # Populate Data List ------------------------------------------------------
  input_list$data$move_type <- move_type
  input_list$data$do_recruits_move <- do_recruits_move
  input_list$data$use_fixed_movement <- use_fixed_movement
  input_list$data$Fixed_Movement <- Fixed_Movement
  input_list$data$Use_Movement_Prior <- Use_Movement_Prior
  input_list$data$Movement_prior <- Movement_prior

  # define things for CTMC movement
  input_list$data$adjacency_mat <- adjacency_mat
  input_list$data$adjacency_collapsed <- adjacency_collapsed
  input_list$data$area_r <- area_r
  input_list$data$ctmc_move_dat <- ctmc_move_dat
  input_list$data$move_step_dat <- move_step_dat

  input_list$data$diffusion_formula <- diffusion_formula
  input_list$data$preference_formula <- preference_formula

  # taxis makes Q = D + Z, so without a bound an off diagonal of Q can go negative
  bound_form <- get_ctmc_bound_form(ctmc_diffusion_bounds)
  if(is.na(bound_form)) stop('ctmc_diffusion_bounds must be 0, 1, 2, 3, or the matching name "none", "softplus", "upwind", "sg"')

  if(move_type == 1 && !is.null(preference_formula) && bound_form == "none") {
    pref_terms <- length(attr(stats::terms(preference_formula), "term.labels")) + attr(stats::terms(preference_formula), "intercept")
    if(pref_terms > 0) warning('preference_formula has terms but ctmc_diffusion_bounds is "none"; the generator can go invalid where taxis outweighs diffusion. A bounded form is recommended.')
    # the deviations are preference too, so they make taxis out of a model whose formula has none
    if(pref_terms == 0 && (move_year_re != "none" || move_age_re != "none")) collect_message('Movement deviations sit on preference, but ctmc_diffusion_bounds is "none"; a deviation larger than the diffusion rate makes the generator invalid. A bounded form is recommended.')
  }

  input_list$data$ctmc_diffusion_bounds <- ctmc_diffusion_bounds

  # softplus width for the bounds
  if(!is.numeric(ctmc_diffusion_eps) || length(ctmc_diffusion_eps) != 1 || !is.finite(ctmc_diffusion_eps) || ctmc_diffusion_eps <= 0) stop('ctmc_diffusion_eps must be a single positive number: the softplus width used when ctmc_diffusion_bounds = "softplus" (default 0.1)')
  if(move_type == 1) {
    msg <- switch(
      bound_form,
      none = "unbounded generator",
      softplus = paste0("softplus of width ", ctmc_diffusion_eps, " on the adjacency edges, so a canceled edge has a floor of ", signif(ctmc_diffusion_eps * log(2), 3)),
      upwind = "discontinuous Galerkin upwind flux, diffusion kept whole",
      sg = "Scharfetter-Gummel flux, smooth and positive with no width"
    )
    collect_message("CTMC generator bounds: ", msg)
    if(bound_form %in% c("upwind", "sg") && ctmc_diffusion_eps != 0.1) collect_message('ctmc_diffusion_eps is not read by the "', bound_form, '" form.')
  }
  input_list$data$ctmc_diffusion_eps <- ctmc_diffusion_eps
  input_list$data$move_timing <- move_timing
  input_list$data$ctmc_scale_by_seasdur <- ctmc_scale_by_seasdur
  input_list$data$move_expm_nsub <- move_expm_nsub


  # Populate Parameter List -------------------------------------------------

  # Movement Parameters (for unstructured markov; move_type == 0)
  input_list$par$move_pars <- array(0, dim = c(input_list$data$n_pop,
                                                    input_list$data$n_regions, input_list$data$n_regions - 1,
                                                    length(input_list$data$years), input_list$data$n_seas,
                                                    length(input_list$data$ages), input_list$data$n_sexes))
  input_list$par$move_pars <- use_starting_value(input_list$par$move_pars, starting_values, "move_pars")

  # Movement Parameters (for CTMTC; move_type == 1)
  # get design matrix to figure out number of parameters needed
  if(move_type == 0) n_gamma <- n_theta <- 1 # if unstructered markov, then use 1 as place holder
  if(move_type == 1) {
    if(do_recruits_move == 0) {
      recruit_idx <- which(input_list$data$ctmc_move_dat$ages == min(input_list$data$ctmc_move_dat$ages))
      if(length(recruit_idx) == 1) input_list$data$ctmc_move_dat <- input_list$data$ctmc_move_dat[-recruit_idx,] # remove recruits
    }
    designs = get_movement_dp_design_matrix(data = input_list$data$ctmc_move_dat,
                                            preference_formula = input_list$data$preference_formula,
                                            diffusion_formula = input_list$data$diffusion_formula)
    n_theta <- designs$n_theta # extract out number of pars
    n_gamma <- designs$n_gamma # extract out number of pars
  }

  # diffusion parameters
  input_list$par$log_move_diffusion_pars <- rep(log(0.1), n_theta)
  input_list$par$log_move_diffusion_pars <- use_starting_value(input_list$par$log_move_diffusion_pars, starting_values, "log_move_diffusion_pars")

  # preference parameters
  input_list$par$move_preference_pars <- rep(0, max(n_gamma, 1))
  input_list$par$move_preference_pars <- use_starting_value(input_list$par$move_preference_pars, starting_values, "move_preference_pars")

  # Movement deviations. The unstructured model holds one per origin-destination pair, while the
  # CTMC holds one per region, on that region's preference, so its destination axis has length one
  {
    n_dev_to <- if(move_type == 1) 1 else input_list$data$n_regions - 1
    input_list$par$move_devs <- array(0, c(input_list$data$n_pop,
                                           input_list$data$n_regions, n_dev_to,
                                           length(input_list$data$years) + input_list$data$n_proj_yrs_devs,
                                           input_list$data$n_seas,
                                           length(input_list$data$ages),
                                           input_list$data$n_sexes))
  }
  input_list$par$move_devs <- use_starting_value(input_list$par$move_devs, starting_values, "move_devs")

  # movement process error, with log sd, age correlation and year correlation per surface, and the
  # unstructured correlations across populations, seasons and sexes, shared by every surface
  input_list$par$move_pe_pars <- array(0, dim = c(input_list$data$n_regions, n_dev_to, 3))
  input_list$par$move_pe_pars <- use_starting_value(input_list$par$move_pe_pars, starting_values, "move_pe_pars")
  n_corr <- function(n) max(1, n * (n - 1) / 2) # lower triangle of a correlation matrix
  input_list$par$move_pop_corr_pars <- use_starting_value(rep(0, n_corr(input_list$data$n_pop)), starting_values, "move_pop_corr_pars")
  input_list$par$move_seas_corr_pars <- use_starting_value(rep(0, n_corr(input_list$data$n_seas)), starting_values, "move_seas_corr_pars")
  input_list$par$move_sex_corr_pars <- use_starting_value(rep(0, n_corr(input_list$data$n_sexes)), starting_values, "move_sex_corr_pars")


  # Mapping Options ---------------------------------------------------------
  input_list <- do_move_pars_mapping(input_list, Movement_popblk_spec, Movement_ageblk_spec, Movement_yearblk_spec, Movement_sexblk_spec, Movement_seasblk_spec, use_fixed_movement)
  input_list <- do_move_re_mapping(input_list, move_year_re, move_age_re, move_pop_re, move_seas_re, move_sex_re, move_pe_spec)


  # Pure diffusion (preference formula with no terms)
  if(move_type == 1 && n_gamma == 0) {
    input_list$map$move_preference_pars <- factor(rep(NA, length(input_list$par$move_preference_pars)))
    collect_message("Preference formula has no terms: movement is pure diffusion (no taxis).")
  }

  # Print Messages ----------------------------------------------------------
  if(input_list$verbose) {
    for(msg in messages_list) {
      message(msg)
    } # end msg loop
  }

  return(input_list)

} # end function


#' Split each season into movement steps
#'
#' Builds the steps for \code{move_steps} in \code{\link{Setup_Mod_Movement}}. The steps make up
#' the year from 1 January, so everything is worked out as a fraction of the year, as
#' \code{seasdur} is. The steps are cut where each season ends (from the cumulative
#' \code{seasdur}), so no step spans two seasons.
#'
#' @param move_steps Each step's length in time order, in any unit (only their relative lengths
#'   matter). A step cut by a season's end leaves two pieces; give lengths that end where the
#'   season does to avoid a short one (calendar months with a season ending a quarter of the way
#'   through the year, for example, as
#'   \code{c(31, 28, 32.25, 28.75, 31, 30, 31, 31, 30, 31, 30, 31)}).
#' @param seasdur Season durations, as fractions of the year.
#'
#' @return Data frame with one row per step, in time order: \code{step}, \code{seas},
#'   \code{start} and \code{end} (as fractions of the year), \code{len} (its proportion of its
#'   season) and \code{doy} (its middle as a fraction of the year).
#'
#' @keywords internal
make_move_steps <- function(move_steps, seasdur) {

  if(!is.numeric(move_steps) || length(move_steps) < 2 || any(!is.finite(move_steps)) || any(move_steps <= 0)) {
    stop("move_steps must be each step's length, in time order (two or more, all above 0).")
  }

  # where each season and each step ends, as a fraction of the year
  seas_end <- cumsum(seasdur) / sum(seasdur)
  step_end <- cumsum(move_steps) / sum(move_steps)

  # cut the steps where a season ends
  end <- sort(c(step_end, seas_end))
  end <- end[c(diff(end) > 1e-10, TRUE)] # a step and a season ending together are one cut from the vector
  start <- c(0, end[-length(end)]) # where the step starts

  doy <- (start + end) / 2 # derive middle of the step
  seas <- findInterval(doy, c(0, seas_end)) # figure out season the step is in
  len <- (end - start) / diff(c(0, seas_end))[seas] # proportion of its season
  return(data.frame(step = seq_along(end), seas, start, end, len, doy))

} # end function
