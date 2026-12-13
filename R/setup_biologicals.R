# Stage 1 of 3: model setup
#
# Growth, weight at age, maturity and natural mortality inputs, for both the estimation model
# (Setup_Mod_Biologicals) and the operating model (Setup_Sim_Biologicals).

#' Set up biological parameter inputs for closed-loop simulation
#'
#' Sets natural mortality, weight-at-age, maturity-at-age, ageing error and an
#' optional size-age transition for the operating model. All arrays are validated
#' against the dimensions in \code{sim_list}. Call after \code{\link{Setup_Sim_Dim}}.
#'
#' @param sim_list Simulation list returned by \code{\link{Setup_Sim_Dim}}.
#' @param natmort_input Natural mortality array, either \code{[n_pop × n_regions ×
#'   n_yrs × n_ages × n_sexes × n_sims]} or with \code{n_seas} between years and
#'   ages. Values are rates per year in both forms, so mortality within a season is
#'   the rate times \code{seasdur}.
#' @param WAA_input Spawning weight-at-age array \code{[n_pop × n_regions × n_yrs ×
#'   n_seas × n_ages × n_sexes × n_sims]}.
#' @param WAA_fish_input Fishery weight-at-age array, \code{WAA_input} with an
#'   \code{n_fish_fleets} dim before the simulations.
#' @param WAA_srv_input Survey weight-at-age array, \code{WAA_input} with an
#'   \code{n_srv_fleets} dim before the simulations.
#' @param MatAA_input Maturity-at-age array dimensioned like \code{WAA_input}. Only
#'   the product \code{WAA_input * MatAA_input} is used for SSB, so fecundity-at-age
#'   can be supplied as \code{MatAA_input = fecundity / WAA_input}, in which case SSB
#'   is in units of fecundity. Maturity at the first age must be exactly \code{0}
#'   under \code{rec_lag = 0}, set through \code{\link{Setup_Sim_Rec}}.
#' @param AgeingError_fish_input Optional per-fleet ageing error for the fishery
#'   fleets, \code{[n_yrs × n_ages × n_obs_ages × n_fish_fleets × n_sims]}, or
#'   \code{NULL} (default) to read \code{AgeingError_input}.
#' @param AgeingError_srv_input As \code{AgeingError_fish_input} with
#'   \code{n_srv_fleets} in place of \code{n_fish_fleets}.
#' @param AgeingError_input Ageing error array \code{[n_yrs × n_model_ages ×
#'   n_obs_ages × n_sims]}, each slice row-stochastic. \code{NULL} (default) builds
#'   an identity matrix per year and simulation. For observed bins that are a subset
#'   of the model ages, supply a shifted identity such as
#'   \code{diag(1, n_model_ages)[, obs_age_index]} instead.
#' @param LenBinMap_input Matrix \code{[n_lens × n_obs_lens]} mapping the model's
#'   length bins onto the bins the length compositions are recorded on, the
#'   \code{LenBinMap} of \code{\link{Setup_Mod_Biologicals}}. \code{NULL} (default)
#'   when the two coincide.
#' @param CAAL_LenBinMap_input 0/1 matrix \code{[n_lens × n_caal_lens]} of the model
#'   length bins each conditional age-at-length row covers, the \code{CAAL_LenBinMap}
#'   of \code{\link{Setup_Mod_Biologicals}}. \code{NULL} (default) gives one row per
#'   model bin.
#' @param SizeAgeTrans_fish_input,SizeAgeTrans_srv_input Optional per-fleet size-age
#'   arrays \code{[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x
#'   n_fleets x n_sims]}, each read at that fleet's own timing and used in place of
#'   \code{SizeAgeTrans_input}. The self-test passes the fitted model's own keys
#'   here when growth was estimated.
#' @param SizeAgeTrans_input Size-age transition array \code{[n_pop × n_regions ×
#'   n_yrs × n_seas × n_lens × n_ages × n_sexes × n_sims]}, column-stochastic over
#'   ages. Only needed when fitting length compositions. Default \code{NULL}.
#'
#' @return \code{sim_list} with \code{$natmort}, \code{$WAA}, \code{$WAA_fish},
#'   \code{$WAA_srv}, \code{$MatAA}, \code{$AgeingError} (an identity matrix when
#'   none was supplied) and, when supplied, \code{$LenBinMap} and
#'   \code{$SizeAgeTrans}.
#'
#' @export Setup_Sim_Biologicals
#' @family Simulation Setup
Setup_Sim_Biologicals <- function(
                                  sim_list,
                                  natmort_input,
                                  WAA_input,
                                  WAA_fish_input,
                                  WAA_srv_input,
                                  MatAA_input,
                                  AgeingError_input = NULL,
                                  AgeingError_fish_input = NULL,
                                  AgeingError_srv_input = NULL,
                                  LenBinMap_input = NULL,
                                  CAAL_LenBinMap_input = NULL,
                                  SizeAgeTrans_input = NULL,
                                  SizeAgeTrans_fish_input = NULL,
                                  SizeAgeTrans_srv_input = NULL
                                  ) {

  check_sim_dimensions(
    natmort_input,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_pop = sim_list$n_pop,
    n_ages = sim_list$n_ages,
    n_sexes = sim_list$n_sexes,
    n_sims = sim_list$n_sims,
    what = 'natmort_input'
  )
  check_sim_dimensions(
    WAA_input,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_pop = sim_list$n_pop,
    n_ages = sim_list$n_ages,
    n_sexes = sim_list$n_sexes,
    n_sims = sim_list$n_sims,
    what = 'WAA_input'
  )
  check_sim_dimensions(
    WAA_fish_input,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_pop = sim_list$n_pop,
    n_ages = sim_list$n_ages,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    n_sims = sim_list$n_sims,
    what = 'WAA_fish_input'
  )
  check_sim_dimensions(
    WAA_srv_input,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_pop = sim_list$n_pop,
    n_ages = sim_list$n_ages,
    n_sexes = sim_list$n_sexes,
    n_srv_fleets = sim_list$n_srv_fleets,
    n_sims = sim_list$n_sims,
    what = 'WAA_srv_input'
  )
  check_sim_dimensions(
    MatAA_input,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_pop = sim_list$n_pop,
    n_ages = sim_list$n_ages,
    n_sexes = sim_list$n_sexes,
    n_sims = sim_list$n_sims,
    what = 'MatAA_input'
  )

  # age-0 recruitment needs the first age immature everywhere, since age-0 fish cannot spawn the
  # year they are born. needs Setup_Sim_Rec() to have run first so $rec_lag is set
  if(!is.null(sim_list$rec_lag) && sim_list$rec_lag == 0 && any(MatAA_input[,,,,1,,] != 0)) {
    stop("rec_lag = 0 (age-0 recruitment) requires MatAA_input to be zero at the recruit age (the first age class) for all populations, regions, years, seasons, and sexes, since age-0 fish cannot be mature.")
  }
  if(!is.null(SizeAgeTrans_input)) check_sim_dimensions(
    SizeAgeTrans_input,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_lens = sim_list$n_lens,
    n_seas = sim_list$n_seas,
    n_pop = sim_list$n_pop,
    n_ages = sim_list$n_ages,
    n_sexes = sim_list$n_sexes,
    n_sims = sim_list$n_sims,
    what = 'SizeAgeTrans_input'
  )

  # length comps recorded on coarser bins than the model need the map onto them
  if(!is.null(LenBinMap_input)) {
    LenBinMap_input <- check_bin_map(LenBinMap_input, sim_list$n_lens, "LenBinMap_input")
    if(ncol(LenBinMap_input) != sim_list$n_obs_lens) stop("LenBinMap_input maps onto ", ncol(LenBinMap_input), " length bins, but Setup_Sim_Dim was given n_obs_lens = ", sim_list$n_obs_lens, ". Give Setup_Sim_Dim the number of columns of the map.")
  } else if(isTRUE(sim_list$n_obs_lens != sim_list$n_lens)) {
    stop("Setup_Sim_Dim was given ", sim_list$n_obs_lens, " observed length bins for ", sim_list$n_lens, " model length bins, so supply LenBinMap_input mapping one onto the other.")
  }

  # age-at-length rows on coarser bins than the model need the bins each row covers
  if(!is.null(CAAL_LenBinMap_input)) {
    CAAL_LenBinMap_input <- check_caal_len_bin_map(CAAL_LenBinMap_input, sim_list$n_lens, "CAAL_LenBinMap_input")
    if(ncol(CAAL_LenBinMap_input) != sim_list$n_caal_lens) stop("CAAL_LenBinMap_input has ", ncol(CAAL_LenBinMap_input), " age-at-length rows, but Setup_Sim_Dim was given n_caal_lens = ", sim_list$n_caal_lens, ". Give Setup_Sim_Dim the number of columns of the map.")
  } else if(isTRUE(sim_list$n_caal_lens != sim_list$n_lens)) {
    stop("Setup_Sim_Dim was given ", sim_list$n_caal_lens, " age-at-length rows for ", sim_list$n_lens, " model length bins, so supply CAAL_LenBinMap_input saying which bins each row covers.")
  }

  # expand seasonal array for backwards compatibility
  if(length(dim(natmort_input)) == 6) {
    d <- dim(natmort_input)
    natmort_input <- array(expand_natmort_seasons(array(natmort_input, dim = c(d[1], d[2], d[3], d[4], d[5] * d[6])), sim_list$n_seas), dim = c(d[1], d[2], d[3], sim_list$n_seas, d[4], d[5], d[6]))
  }

  sim_list$natmort <- natmort_input
  sim_list$WAA <- WAA_input
  sim_list$WAA_fish <- WAA_fish_input
  sim_list$WAA_srv <- WAA_srv_input
  sim_list$MatAA <- MatAA_input
  sim_list$LenBinMap <- LenBinMap_input # NULL when lengths are recorded on the model's bins
  sim_list$CAAL_LenBinMap <- CAAL_LenBinMap_input # NULL for one age-at-length row per model bin
  if(!is.null(SizeAgeTrans_input)) sim_list$SizeAgeTrans <- SizeAgeTrans_input
  # keys per fleet, read at each fleet's own timing, take precedence over the shared one
  if(!is.null(SizeAgeTrans_fish_input)) {
    if(length(dim(SizeAgeTrans_fish_input)) != 9) stop("SizeAgeTrans_fish_input must be dimensioned n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x n_fish_fleets x n_sims")
    sim_list$SizeAgeTrans_fish <- SizeAgeTrans_fish_input
  }
  if(!is.null(SizeAgeTrans_srv_input)) {
    if(length(dim(SizeAgeTrans_srv_input)) != 9) stop("SizeAgeTrans_srv_input must be dimensioned n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x n_srv_fleets x n_sims")
    sim_list$SizeAgeTrans_srv <- SizeAgeTrans_srv_input
  }
  if(!is.null(AgeingError_input)) sim_list$AgeingError <- AgeingError_input
  else {
    # if null, create an identity matrix
    identity_AgeingError <- array(0, dim = c(sim_list$n_yrs, sim_list$n_ages, sim_list$n_ages, sim_list$n_sims))
    for(i in 1:sim_list$n_yrs) for(sim in 1:sim_list$n_sims) diag(identity_AgeingError[i,,,sim]) <- 1 # create identity matrix for each year
    sim_list$AgeingError <- identity_AgeingError
    warning("No ageing error matrix was provided. A default identity matrix was used, which assumes that the number and structure of modeled age bins exactly match the observed age bins. If the observed age composition data includes fewer age bins than the model (e.g., observed ages 2-10 while modeled ages are 1-10), this default assumption will cause a dimensional mismatch and potentially misalign the modeled and observed compositions. To avoid this, please provide an ageing error matrix of dimension n_model_ages x n_obs_ages that correctly maps modeled ages to observed age bins. For example, if observed ages are 2-10, supply a matrix that drops the first model age by using a shifted identity matrix: diag(1, 10)[, 2:10]. This will ensure the age bins are correctly aligned for likelihood calculations.")
  }

  # expand fleet-specific ageing error for the OM for backwards compatbility
  expand_sim_ae <- function(x, n_fleets, what) {
    shared <- sim_list$AgeingError
    d <- dim(shared)   # [n_yrs, n_ages, n_obs_ages, n_sims]
    if(is.null(x)) {
      out <- array(0, dim = c(d[1], d[2], d[3], n_fleets, d[4]))
      for(f in seq_len(n_fleets)) out[,,,f,] <- shared
      return(out)
    }
    if(length(dim(x)) != 5) stop(what, " must be dimensioned n_yrs x n_ages x n_obs_ages x n_fleets x n_sims")
    if(dim(x)[4] != n_fleets) stop(what, " has ", dim(x)[4], " fleets but the operating model has ", n_fleets, ".")
    if(!all(dim(x)[c(1,2,3,5)] == d)) stop(what, " must match AgeingError on years, ages, observed ages and sims.")
    return(x)
  }
  sim_list$AgeingError_fish <- expand_sim_ae(AgeingError_fish_input, sim_list$n_fish_fleets, "AgeingError_fish_input")
  sim_list$AgeingError_srv <- expand_sim_ae(AgeingError_srv_input, sim_list$n_srv_fleets, "AgeingError_srv_input")

  return(sim_list)

}

#' Map natural mortality parameters to a block structure
#'
#' Builds the \code{M_blocks} index array and the \code{ln_M} factor map. Each
#' cell holds its block's position in \code{ln_M}, so every cell in a block shares
#' \code{ln_M[popblk, regionblk, yearblk, seasblk, ageblk, sexblk]}.
#'
#' @param input_list Named list with \code{$data}, \code{$par} and \code{$map}.
#' @param M_spec \code{"est_ln_M"} estimates \code{ln_M} across the blocks,
#'   \code{"fix"} maps every parameter to \code{NA}.
#' @param M_popblk_spec_vals List of integer vectors assigning population indices to
#'   blocks, e.g. \code{list(1, 2)} or \code{list(1:2)}.
#' @param M_regionblk_spec_vals List of integer vectors assigning region indices to
#'   blocks, e.g. \code{list(1:3, 4:5)}.
#' @param M_yearblk_spec_vals List of integer vectors assigning year indices to
#'   blocks, e.g. \code{list(1:10, 11:30)}.
#' @param M_seasblk_spec_vals List of integer vectors assigning season indices to
#'   blocks, e.g. \code{list(1, 2)}.
#' @param M_ageblk_spec_vals List of integer vectors assigning age indices to
#'   blocks, e.g. \code{list(1:5, 6:10)}.
#' @param M_sexblk_spec_vals List of integer vectors assigning sex indices to
#'   blocks, \code{list(1:2)} for one shared rate or \code{list(1, 2)} for
#'   sex-specific mortality.
#'
#' @return \code{input_list} with \code{$map$ln_M}, a factor vector of length
#'   \code{prod(dim(par$ln_M))} holding estimation indices or \code{NA}, and
#'   \code{$data$M_blocks}, an integer array \code{[n_pop × n_regions × n_years ×
#'   n_seas × n_ages × n_sexes]} giving each cell's \code{ln_M} index.
#'
#' @keywords internal
do_natmort_mapping <- function(input_list,
                         M_spec,
                         M_popblk_spec_vals,
                         M_regionblk_spec_vals,
                         M_yearblk_spec_vals,
                         M_seasblk_spec_vals,
                         M_ageblk_spec_vals,
                         M_sexblk_spec_vals) {

  # Validate options
  if(!M_spec %in% c('est_ln_M', 'fix')) stop("M_spec needs to be specified as either est_ln_M or fix")

  # set up whether fixing M or estimating
  if(M_spec == 'est_ln_M') input_list$map$ln_M <- factor(seq_along(input_list$par$ln_M))
  if(M_spec == 'fix') input_list$map$ln_M <- factor(rep(NA, length(input_list$par$ln_M)))

  # create array for blocks
  M_blocks <- array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, length(input_list$data$ages), input_list$data$n_sexes))

  # each cell reads ln_M at its block's position. ln_M is stored population block fastest, so
  # ln_M[popblk, regionblk, yearblk, seasblk, ageblk, sexblk] is the rate for that block
  n_blks <- c(length(M_popblk_spec_vals), length(M_regionblk_spec_vals), length(M_yearblk_spec_vals),
              length(M_seasblk_spec_vals), length(M_ageblk_spec_vals), length(M_sexblk_spec_vals))
  blk_pos <- array(seq_len(prod(n_blks)), dim = n_blks) # position of each block in ln_M
  for(popblk in seq_along(M_popblk_spec_vals)) {
    map_p <- M_popblk_spec_vals[[popblk]]

    for(regionblk in seq_along(M_regionblk_spec_vals)) {
      map_r <- M_regionblk_spec_vals[[regionblk]]

      for(yearblk in seq_along(M_yearblk_spec_vals)) {
        map_y <- M_yearblk_spec_vals[[yearblk]]

        for(seasblk in seq_along(M_seasblk_spec_vals)) {
          map_seas <- M_seasblk_spec_vals[[seasblk]]

          for(ageblk in seq_along(M_ageblk_spec_vals)) {
            map_a <- M_ageblk_spec_vals[[ageblk]]

            for(sexblk in seq_along(M_sexblk_spec_vals)) {
              map_s <- M_sexblk_spec_vals[[sexblk]]

              M_blocks[map_p, map_r, map_y, map_seas, map_a, map_s] <- blk_pos[popblk, regionblk, yearblk, seasblk, ageblk, sexblk]

            } # end sexblk
          } # end ageblk
        } # end seasblk
      } # end yearblk
    } # end regionblk
  } # end popblk

  collect_message("Natural Mortality specified as: ", M_spec)
  collect_message("Natural Mortality Population Blocks is specified as: ", length(M_popblk_spec_vals))
  collect_message("Natural Mortality Region Blocks is specified as: ", length(M_regionblk_spec_vals))
  collect_message("Natural Mortality Year Blocks is specified as: ", length(M_yearblk_spec_vals))
  collect_message("Natural Mortality Season Blocks is specified as: ", length(M_seasblk_spec_vals))
  collect_message("Natural Mortality Age Blocks is specified as: ", length(M_ageblk_spec_vals))
  collect_message("Natural Mortality Sex Blocks is specified as: ", length(M_sexblk_spec_vals))

  input_list$data$M_blocks <- M_blocks

  return(input_list)
}

#' Set up mapping for growth
#'
#' Builds the estimation maps for the growth parameters, for the deviations of
#' any parameter that varies over time, and for the semi-parametric surface on
#' mean length at age. Called by \code{\link{Setup_Mod_Biologicals}} once the
#' parameter list is populated, since every map is dimensioned off its parameter.
#'
#' @param input_list List containing data, parameter, and map lists, with the
#'   growth parameters already populated.
#' @param growth_spec Character. How the growth parameters are estimated, one of
#'   \code{"est_all"}, \code{"est_shared_r"}, \code{"est_shared_s"},
#'   \code{"est_shared_r_s"} or \code{"fix"}.
#' @param growth_fix Logical vector, one entry per growth parameter, naming any
#'   kept at its starting value while the others are estimated.
#' @param tv_vals Integer vector, one entry per growth parameter, of the time
#'   variation each has (0 none, 1 iid, 2 random walk).
#' @param tv_active Matrix \code{[n_years x n_growth_pars]} of ones in the years each
#'   parameter's deviations are estimated in.
#' @param growth_tv_spec Character. How the deviation series are shared across
#'   regions and sexes.
#' @param growth_tv_sigma_spec Character. \code{"fix"} holds the process error
#'   standard deviations, \code{"est"} estimates them.
#' @param semipar_val Integer code of the semi-parametric form (0 none, 1 iid,
#'   2 random walk, 3 \code{3dmarg}, 4 \code{3dcond}, 5 \code{2dar1}).
#' @param growth_semipar_spec Character. Whether the surface's process error
#'   parameters are estimated.
#' @param semipar_age_idx,semipar_yr_idx Integer vectors of the age and year
#'   indices the surface is estimated over.
#'
#' @return The input \code{input_list} with \code{$map$ln_growth_pars},
#'   \code{$map$ln_growth_devs}, \code{$map$growth_pe_pars} and
#'   \code{$map$ln_growth_semipar_devs} set, along with the
#'   \code{$data$map_ln_growth_devs} and
#'   \code{$data$map_ln_growth_semipar_devs} mirrors the deviation penalties
#'   read.
#'
#' @keywords internal
do_growth_mapping <- function(input_list,
                              growth_spec,
                              growth_fix,
                              tv_vals,
                              tv_active,
                              growth_tv_spec,
                              growth_tv_sigma_spec,
                              semipar_val,
                              growth_semipar_spec,
                              semipar_age_idx,
                              semipar_yr_idx) {

  n_pop <- input_list$data$n_pop
  n_regions <- input_list$data$n_regions
  n_sexes <- input_list$data$n_sexes
  n_growth_pars <- dim(input_list$par$ln_growth_pars)[4]

  # growth_spec and growth_tv_spec both share over region, sex or both; translate either into build_pe_map's share_over argument
  shared_dims <- function(spec) {
    dims <- character(0)
    if(spec %in% c("est_shared_r", "est_shared_r_s")) dims <- c(dims, "region")
    if(spec %in% c("est_shared_s", "est_shared_r_s")) dims <- c(dims, "sex")
    return(dims)
  }

  # Growth parameters ---------------------------------------------------------
  # one index per estimated cell, shared across regions and sexes as growth_spec
  # says, NA wherever the parameter is kept fixed
  map_growth <- array(NA, dim = dim(input_list$par$ln_growth_pars))
  active_k <- which(!vapply(seq_len(n_growth_pars), function(k) isTRUE(growth_fix[k]), logical(1)))

  if(growth_spec != "fix" && length(active_k) > 0) {
    dims_growth <- c(pop = n_pop, region = n_regions, sex = n_sexes, growth_par = length(active_k))
    map_growth[, , , active_k] <- build_pe_map(dims_growth, share_over = shared_dims(growth_spec))
  }

  input_list$map$ln_growth_pars <- factor(map_growth)

  # Time-varying growth parameters --------------------------------------------

  # one deviation per year a parameter is used in, and one process error parameter for a given varying par
  map_devs <- array(NA, dim = dim(input_list$par$ln_growth_devs))
  map_pe <- array(NA, dim = dim(input_list$par$growth_pe_pars))
  counter_pe <- 1
  tv_k <- which(tv_vals > 0)

  if(length(tv_k) > 0) {

    dims_devs <- c(pop = n_pop, region = n_regions, year = dim(map_devs)[3], growth_par = length(tv_k), sex = n_sexes)
    map_tv <- build_pe_map(dims_devs, share_over = shared_dims(growth_tv_spec))
    for(i in seq_along(tv_k)) map_tv[, , tv_active[, tv_k[i]] == 0, i, ] <- NA # inactive years
    map_devs[, , , tv_k, ] <- map_tv

    if(growth_tv_sigma_spec == "est") {

      dims_pe <- c(pop = n_pop, region = n_regions, growth_par = length(tv_k), sex = n_sexes)
      map_tv_pe <- build_pe_map(dims_pe, share_over = shared_dims(growth_tv_spec))
      held_by_dsem <- vapply(tv_k, function(k) isTRUE(input_list$data$growth_tv_dsem[k] == 1), logical(1))
      map_tv_pe[, , held_by_dsem, ] <- NA # a dsem supplies its own variance, no parameter to estimate here
      map_pe[, , tv_k, , 1] <- map_tv_pe
      counter_pe <- max(c(0, map_tv_pe), na.rm = TRUE) + 1 # the semipar half below continues numbering from here

    }
  }

  input_list$map$ln_growth_devs <- factor(map_devs)
  input_list$data$map_ln_growth_devs <- array(as.numeric(input_list$map$ln_growth_devs), dim = dim(map_devs))

  # Semi-parametric growth surface --------------------------------------------
  # a deviation in every age and year the surface is estimated over, and process
  # error parameters in the semi-parametric half's slots the form reads
  map_semi <- array(NA, dim = dim(input_list$par$ln_growth_semipar_devs))

  if(semipar_val > 0) {

    counter <- 1

    for(p in 1:n_pop) {
      for(r in 1:n_regions) {
        for(s in 1:n_sexes) {
          for(y in semipar_yr_idx) {
            for(a in semipar_age_idx) {

              map_semi[p, r, y, a, s] <- counter
              counter <- counter + 1

            } # end a loop
          } # end y loop
        } # end s loop
      } # end r loop
    } # end p loop

    if(growth_semipar_spec == "est") {

      # the correlated forms read three correlations and a scale, iid and the
      # random walk one sigma per age
      slots <- if(semipar_val %in% 1:2) semipar_age_idx else if(semipar_val %in% 3:4) 1:4 else c(1, 2, 4)

      for(p in 1:n_pop) {
        for(r in 1:n_regions) {
          for(s in 1:n_sexes) {
            for(k in slots) {

              map_pe[p, r, k, s, 2] <- counter_pe
              counter_pe <- counter_pe + 1

            } # end k loop
          } # end s loop
        } # end r loop
      } # end p loop
    }
  }

  input_list$map$ln_growth_semipar_devs <- factor(map_semi)
  input_list$map$growth_pe_pars <- factor(map_pe)
  input_list$data$map_ln_growth_semipar_devs <- array(as.numeric(input_list$map$ln_growth_semipar_devs), dim = dim(map_semi))

  return(input_list)
}

#' Set up biological inputs for the estimation model
#'
#' Sets weight-at-age, maturity-at-age, ageing error, the size-age transition and
#' any growth model, the numbers-at-age state, and the natural mortality blocks and
#' mapping. Call after \code{\link{Setup_Mod_Dim}}.
#'
#' @param input_list Named list with \code{$data}, \code{$par}, \code{$map} and
#'   \code{$verbose}, as returned by \code{\link{Setup_Mod_Dim}}.
#' @param WAA Spawning weight-at-age array \code{[n_pop × n_regions × n_years ×
#'   n_seas × n_ages × n_sexes]}, also the fallback for \code{WAA_fish} and
#'   \code{WAA_srv}.
#' @param WAA_fish Fishery weight-at-age array, \code{WAA} with a trailing
#'   \code{n_fish_fleets} dim. \code{NULL} (default) reads \code{WAA} for every fleet.
#' @param WAA_srv Survey weight-at-age array, \code{WAA} with a trailing
#'   \code{n_srv_fleets} dim. \code{NULL} (default) reads \code{WAA} for every fleet.
#' @param MatAA Maturity-at-age array, dimensioned like \code{WAA}. Only the product
#'   \code{WAA * MatAA} is used for SSB, so fecundity-at-age can be supplied as
#'   \code{MatAA = fecundity / WAA}, in which case SSB is in units of fecundity. Note
#'   that this is not exact under \code{waa_model = "wt_len"}, where \code{WAA} changes
#'   with growth. Maturity at the first age must be exactly \code{0} under
#'   \code{rec_lag = 0}, so \code{\link{Setup_Mod_Rec}} must have been called first.
#' @param addtocomp Deprecated here, pass it to \code{\link{Setup_Mod_Weighting}}.
#'   Still forwarded with a message. The constant added to composition proportions
#'   to avoid \code{log(0)}, ignored by the logistic normal.
#' @param comp_const_obs Deprecated here, pass it to
#'   \code{\link{Setup_Mod_Weighting}}. Still forwarded with a message. Integer
#'   switch for where \code{addtocomp} enters the multinomial: \code{1} adds it to
#'   the observed proportions that weight the likelihood as well as inside the
#'   logarithms, so the likelihood is stationary at \code{pred = obs}, \code{0}
#'   weights by the raw observed proportions.
#' @param addtofishidx,addtosrvidx,addtotag Deprecated here, pass them to
#'   \code{\link{Setup_Mod_Weighting}}. Still forwarded with a message. Constants
#'   added to the fishery indices, survey indices and tag recoveries.
#' @param AgeingError Ageing error array mapping true model ages onto observed age
#'   bins. Each row is one model age's share across the observed bins, summing to
#'   one, or to zero to drop that age. The age-axis twin of \code{LenBinMap}: the
#'   likelihood applies and validates the two identically. It sets which bins
#'   \code{ObsCatchAA}, \code{ObsDiscardAA} and \code{ObsSrvIdxAA} are dimensioned
#'   by; use the \code{*_bins} arguments to leave bins out of the likelihood
#'   instead. A \code{[n_model_ages × n_obs_ages]} matrix is time-invariant and
#'   expanded across years, a \code{[n_years × n_model_ages × n_obs_ages]} array is
#'   time-varying, and \code{NULL} (default) builds an identity matrix. For observed
#'   bins that are a subset of the model ages, supply a shifted identity such as
#'   \code{diag(1, n_model_ages)[, obs_age_index]}.
#' @param AgeingError_fish Optional per-fleet ageing error for the fishery fleets,
#'   either \code{[n_model_ages × n_obs_ages × n_fish_fleets]} or with a leading
#'   \code{n_years} dim, or \code{NULL} (default) to read the shared
#'   \code{AgeingError}. Each slice is validated as \code{AgeingError} is, and every
#'   fleet must land on the same observed bins. Read by a fleet's age compositions
#'   and its catch and discards at age.
#' @param AgeingError_srv As \code{AgeingError_fish} with \code{n_srv_fleets} in
#'   place of \code{n_fish_fleets}. Read by a fleet's age compositions and its index
#'   at age.
#' @param Use_M_prior Integer flag for a lognormal prior on natural mortality.
#'   \code{0} (default) or \code{1}.
#' @param M_prior Data frame of prior hyperparameters, one row per block
#'   combination, with columns \code{popblk}, \code{regionblk}, \code{yearblk},
#'   \code{ageblk}, \code{sexblk}, \code{mu} on the natural scale, \code{sd}, and
#'   optionally \code{seasblk} (left out, it reads the block covering season one).
#'   The block columns are block numbers, the order of the blocks in each
#'   \code{M_*blk_spec} list, not ages or years.
#'   Only used when \code{Use_M_prior = 1}.
#' @param fit_lengths Integer flag for fitting length compositions, \code{0}
#'   (default) or \code{1}. Requires a valid \code{SizeAgeTrans}.
#' @param SizeAgeTrans Size-at-age transition array \code{[n_pop × n_regions ×
#'   n_years × n_seas × n_lens × n_ages × n_sexes]}, column-stochastic over ages.
#'   Required when \code{fit_lengths = 1}. Read by every fleet unless overridden.
#' @param SizeAgeTrans_fish,SizeAgeTrans_srv Optional per-fleet size-at-age arrays,
#'   dimensioned like \code{SizeAgeTrans} with a trailing fleet dim. \code{NULL}
#'   (default) reads the shared array. Only meaningful under
#'   \code{growth_model = "none"}; a growth model already derives one key per fleet
#'   at that fleet's timing and refuses these.
#' @param do_caal Integer flag for building the joint arrays at length and age,
#'   \code{0} (default) or \code{1}. Requires \code{fit_lengths = 1} and adds
#'   \code{Fish_caal}, \code{Fish_caal_discard} and \code{Srv_caal} to the report.
#' @param growth_model \code{"none"} (default) keeps \code{SizeAgeTrans} and the
#'   weight-at-age arrays as data. \code{"vb_schnute"} builds the size-age key from
#'   estimable von Bertalanffy parameters in Schnute's form: length \code{L1} at
#'   \code{growth_A1}, \code{L2} at \code{growth_A2}, rate \code{K}, and CVs
#'   \code{CV1} and \code{CV2} at the two reference ages. \code{"richards"} adds the
#'   coefficient \code{rho}, with \code{rho = 1} recovering von Bertalanffy. Both
#'   require \code{fit_lengths = 1} and ignore \code{SizeAgeTrans}.
#'   Integer codes also work: \code{0} = \code{"none"}, \code{1} =
#'   \code{"vb_schnute"}, \code{2} = \code{"richards"}.
#' @param growth_spec How the growth parameters are estimated: \code{"est_all"}
#'   (default, one set per population, region and sex), \code{"est_shared_r"},
#'   \code{"est_shared_s"}, \code{"est_shared_r_s"}, or \code{"fix"}.
#' @param growth_fix Logical vector, one entry per growth parameter, naming which of
#'   L1, L2, K, CV1, CV2 and rho stay at their starting values whatever
#'   \code{growth_spec} says.
#' @param growth_tv_model Time variation of the growth parameters. \code{NULL}
#'   (default) holds every parameter constant. Otherwise a character vector of
#'   length \code{n_growth_pars} in parameter order, or named by parameter, each
#'   \code{"none"}, \code{"iid"}, \code{"rw"}, or \code{"dsem"}. A varying parameter
#'   gets a deviation series \code{ln_growth_devs} and a log sigma in the
#'   time-varying half of \code{growth_pe_pars}; under \code{"dsem"} the density
#'   comes from \code{\link{Setup_Mod_DSEM}} and that sigma stays at its start.
#'   Integer codes also work: \code{0} = \code{"none"}, \code{1} = \code{"iid"},
#'   \code{2} = \code{"rw"}.
#' @param growth_tv_years Calendar years the deviations are active in. \code{NULL}
#'   (default) for every model year, a vector for every varying parameter, or a list
#'   named by parameter. Deviations outside the range are kept at zero.
#' @param growth_tv_link The scale a deviation enters on. \code{"log"} (default)
#'   multiplies the parameter by \eqn{e^{\delta}}; \code{"logit"} keeps it inside
#'   \code{growth_par_bounds}, so the parameter approaches a bound instead of
#'   crossing it.
#'   Integer codes also work: \code{0} = \code{"log"}, \code{1} = \code{"logit"}.
#' @param growth_par_bounds Matrix \code{[n_growth_pars x 2]} of lower and upper bounds on
#'   the natural scale, required under the logit link.
#' @param growth_tv_sigma_spec \code{"fix"} (default) holds the process error
#'   sds of the deviations at their starting values, \code{"est"} estimates them.
#'   Both read the time-varying half of \code{growth_pe_pars}, one slot per
#'   growth parameter.
#' @param growth_tv_spec How the deviations are shared across strata, in the
#'   \code{growth_spec} vocabulary: \code{"est_all"} (default),
#'   \code{"est_shared_r"}, \code{"est_shared_s"} or \code{"est_shared_r_s"}.
#' @param growth_tv_type \code{"curve"} (default) reads every year's size at age off
#'   that year's curve. \code{"cohort"} advances size at age cohort by cohort: each
#'   cohort grows by the increment the current year's parameters imply from the size
#'   it reached, ages still in the linear phase keep their birth year's length at
#'   \code{growth_A1}, the first age past \code{growth_A1} is placed on the current
#'   year's curve, and the plus group blends the entering cohort with the fish
#'   already there by numbers at age. The CV at age stays at the first year's sizes,
#'   and propagation starts in the first year any deviation is active.
#'   Integer codes also work: \code{0} = \code{"curve"}, \code{1} = \code{"cohort"}.
#' @param growth_rw_init_sigma Standard deviation given to the first year of a
#'   random walk on a growth parameter, as \code{srvsel_rw_init_sigma} for
#'   selectivity. Default \code{5}.
#' @param growth_semipar Semi-parametric growth: a year by age surface of deviations
#'   multiplying the parametric curve, so the deviations move mean length around it.
#'   \code{"none"} (default) keeps growth parametric; otherwise \code{"iid"},
#'   \code{"rw"} over years within an age, \code{"3dmarg"} or \code{"3dcond"} (a
#'   Gaussian Markov random field over age, year and cohort on the marginal or
#'   conditional variance), \code{"2dar1"} (separable over ages and years), or
#'   \code{"dsem"} (density from \code{\link{Setup_Mod_DSEM}}, one series per age,
#'   which refuses \code{growth_semipar_spec = "est"}). The spread at age follows
#'   the deviated mean, leaving the CV at age to the parametric part.
#'   Integer codes also work: \code{0} = \code{"none"}, \code{1} = \code{"iid"},
#'   \code{2} = \code{"rw"}, \code{3} = \code{"3dmarg"}, \code{4} = \code{"3dcond"},
#'   \code{5} = \code{"2dar1"}.
#' @param growth_semipar_spec Whether the semi-parametric half of
#'   \code{growth_pe_pars} is estimated (\code{"est"}) or kept at its starting
#'   values (\code{"fix"}, default). The deviations themselves are always estimated.
#' @param growth_semipar_ages Ages the deviations are estimated over, as ages rather
#'   than indices. \code{NULL} (default) uses every age; ages outside the set stay
#'   at zero.
#' @param growth_semipar_years Calendar years the deviations are estimated over.
#'   \code{NULL} (default) uses every year.
#' @param LenBinMap Optional matrix \code{[n_lens x n_obs_lens]} mapping the model's
#'   length bins onto the bins the compositions are recorded on, for compositions on
#'   coarser bins than the model has. Each row is one model bin's share across the
#'   observed bins, summing to one, or to zero to drop that bin. The length-axis
#'   twin of \code{AgeingError}, applied and validated identically. Use the
#'   \code{*LenComps_bins} arguments to leave bins out of the likelihood instead.
#'   \code{NULL} (default) fits on the model bins.
#' @param CAAL_LenBinMap Optional 0/1 matrix \code{[n_lens x n_caal_lens]} saying
#'   which model length bins each length row of the conditional age-at-length data
#'   covers, one column per row. A row's expected ages are the numbers at length and
#'   age summed over the bins it covers, so rows can sit on coarser bins than the
#'   model, and need not cover every bin. Unlike \code{LenBinMap}, its rows need not
#'   sum to one, since a model bin can sit in no row or in several. The
#'   age-at-length arrays are then dimensioned by \code{n_caal_lens}. \code{NULL}
#'   (default) gives one row per model bin.
#' @param growth_A1,growth_A2 Reference ages for \code{L1} and \code{L2}.
#'   \code{growth_A2 = "Linf"} makes \code{L2} the asymptotic length itself.
#' @param growth_len_lower Lower edges of the length bins. \code{lens} in
#'   \code{Setup_Mod_Dim} are midpoints; the key is built on the edges.
#' @param growth_L0 Length at age zero anchoring the linear phase. Defaults to
#'   \code{growth_len_lower[1]}.
#' @param growth_cv_type \code{"len"} (default) interpolates the CV on mean length
#'   between \code{L1} and \code{L2}, \code{"age"} on age.
#'   Integer codes also work: \code{0} = \code{"len"}, \code{1} = \code{"age"}.
#' @param growth_sd_type \code{"cv"} (default) scales the mean by the CV parameters,
#'   \code{"sd"} reads them as standard deviations.
#'   Integer codes also work: \code{0} = \code{"cv"}, \code{1} = \code{"sd"}.
#' @param growth_dist \code{"normal"} (default) or \code{"lognormal"} length at age.
#'   Integer codes also work: \code{0} = \code{"normal"}, \code{1} =
#'   \code{"lognormal"}.
#' @param growth_plus_group \code{"mixture"} (default) takes the plus group's mean
#'   length as the survivorship-weighted mixture of the ages it holds, their numbers
#'   declining at an assumed 0.2 per year; \code{"curve"} reads the curve at the
#'   accumulator age.
#'   Integer codes also work: \code{0} = \code{"curve"}, \code{1} = \code{"mixture"}.
#' @param waa_model Where weight at age comes from. \code{"data"} (default) reads
#'   \code{WAA}, \code{WAA_fish} and \code{WAA_srv}. \code{"wt_len"} builds them
#'   from the size-age key and \eqn{W = a L^b} at the bin midpoints, so weight at
#'   age holds the spread of length at age; the spawning weight uses the key at
#'   spawning time, each fishery fleet's weight the key at mid season, and each
#'   survey's weight the key at \code{t_srv}. Under \code{"wt_len"} \code{WAA} may be \code{NULL}, and
#'   reference point and projection code still read \code{data$WAA}, so copy the
#'   reported arrays into the data list before calling them.
#'   Integer codes also work: \code{0} = \code{"data"}, \code{1} = \code{"wt_len"}.
#' @param wt_len_pars Weight-length parameters \eqn{a, b}, a vector of two or an
#'   array \code{[n_pop x n_regions x n_sexes x 2]}. Required under
#'   \code{waa_model = "wt_len"}.
#' @param M_spec Natural mortality estimation. \code{"est_ln_M"} (default) estimates
#'   \code{ln_M} across the blocks; \code{"fix"} holds mortality at
#'   \code{Fixed_natmort} and maps \code{ln_M} off.
#' @param NAA_re State-space numbers at age: the log numbers become parameters for
#'   ages two and older including the plus group, and the deterministic mortality
#'   and ageing step becomes the prediction they are penalized against.
#'   \code{"none"} (default) keeps numbers deterministic; otherwise \code{"iid"},
#'   \code{"1dar1_a"} over ages, \code{"1dar1_y"} over years, \code{"2dar1"}
#'   separable over both, \code{"3dcond"} or \code{"3dmarg"} over age, year and
#'   cohort, or \code{"dsem"}, which takes the density from
#'   \code{\link{Setup_Mod_DSEM}} one series per state age, leaves
#'   \code{ln_sigmaNAA} at its start and refuses \code{NAA_sigma_spec = "est"}. Each
#'   series is the log state with the log deterministic prediction as its mean.
#'   Age one belongs to \code{ln_RecDevs} and year one at ages two and older to
#'   \code{ln_InitDevs}, so the three partition the numbers at age. Which cells are
#'   estimated is set by \code{map$ln_NAA} and \code{data$n_est_naa_re}, never by
#'   \code{dim(ln_NAA)}. With \code{n_proj_yrs_devs} in \code{\link{Setup_Mod_Dim}},
#'   a state that reaches the terminal year runs on over the projection years, so
#'   \code{ln_NAA} has \code{n_years + n_proj_yrs_devs} years. Those cells hold the
#'   innovation itself rather than log numbers, since the estimation model makes no prediction
#'   there, and are penalized under the same process with no data behind them:
#'   so their estimates are the forecast of the process error given the fitted years.
#'   \code{\link{Do_Population_Projection}} applies them through \code{naa_devs}.
#'   Under \code{"dsem"} \code{ln_NAA} keeps the fitted years and the dsem grid
#'   forecasts the state instead.
#'   Integer codes also work: \code{0} = \code{"none"}, \code{1} = \code{"iid"},
#'   \code{2} = \code{"1dar1_a"}, \code{3} = \code{"1dar1_y"}, \code{4} =
#'   \code{"2dar1"}, \code{5} = \code{"3dcond"}, \code{6} = \code{"3dmarg"}.
#' @param NAA_re_ages Ages the state is estimated over, matched against
#'   \code{input_list$data$ages} by value. A model on ages \code{0:4} takes
#'   \code{c(1, 2, 3, 4)} for the full state. \code{NULL} (default) uses
#'   \code{ages[-1]}. Must be a contiguous run.
#' @param NAA_re_years Calendar years the state is estimated over, matched against
#'   \code{input_list$data$years} by value. \code{NULL} (default) uses
#'   \code{years[-1]}. Must be a contiguous run.
#' @param NAA_re_where Integer matrix \code{[population, region]}, \code{1} where the
#'   state runs and \code{0} where a population never occupies that region.
#'   \code{NULL} (default) gives every cell a state. A cell holding no fish has an
#'   undefined lognormal state, so \code{0} drops it from the map and the penalty;
#'   such cells need the region and population correlations off.
#' @param NAA_re_seasons Seasons the state is estimated over. \code{"annual"}
#'   (default) puts a state at season one only, leaving the numbers within a year
#'   deterministic. \code{"all"} puts one at the start of every season, and an
#'   integer vector selects specific seasons, which need not be contiguous. Use it
#'   when only some seasons have observations, since a season with no data returns
#'   its prior as its posterior. The age, year and cohort correlations in
#'   \code{NAA_pe_pars} have no season dim, so every active season shares them
#'   within a population, region and sex; only the standard deviation varies by
#'   season, through \code{NAA_sigma_seasblk_spec}.
#' @param NAA_re_season Correlation across seasons within a year. \code{"iid"}
#'   (default) leaves the seasonal innovations independent; \code{"us"} estimates an
#'   unstructured correlation, \eqn{n_k(n_k-1)/2} parameters over the \eqn{n_k}
#'   active seasons. Needs more than one active season.
#'   Integer codes also work: \code{0} = \code{"iid"}, \code{1} = \code{"us"}.
#' @param NAA_re_season_spec How the season correlations are shared, taking the same
#'   values as \code{NAA_re_region_spec}.
#' @param NAA_pe_spec How the age, year and cohort correlations in
#'   \code{NAA_pe_pars} are shared. \code{"est_all"} (default) gives a free set per
#'   population, region and sex. \code{"est_shared_p"}, \code{"est_shared_r"} and
#'   \code{"est_shared_s"} share one dim, \code{"est_shared_p_r"},
#'   \code{"est_shared_p_s"} and \code{"est_shared_r_s"} two, and
#'   \code{"est_shared_p_r_s"} gives one set for the model. \code{"fix"} holds them
#'   at their starting values. Sharing a correlation is not correlating the
#'   innovations: regions that share \eqn{\rho} still get independent shocks,
#'   whereas \code{NAA_re_region = "us"} makes the shocks covary.
#' @param NAA_re_region Correlation across regions, composed with the age and year
#'   grid. \code{"iid"} (default) leaves regions independent, \code{"us"} estimates
#'   an unstructured correlation of \eqn{n_r(n_r-1)/2} parameters.
#'   Integer codes also work: \code{0} = \code{"iid"}, \code{1} = \code{"us"}.
#' @param NAA_re_region_spec How the region correlations are shared.
#'   \code{"est_all"} (default) gives a free matrix per population and sex,
#'   \code{"est_shared_p"} and \code{"est_shared_s"} share one dim,
#'   \code{"est_shared_p_s"} gives a single matrix, and \code{"fix"} holds them.
#' @param NAA_re_pop,NAA_re_sex Correlation across populations and across sexes,
#'   composed with the region, age and year structures. \code{"iid"} (default)
#'   leaves them independent, \code{"us"} estimates an unstructured correlation.
#'   Both are global, so a two-sex model spends one parameter on
#'   \code{NAA_re_sex = "us"}.
#'   Integer codes also work: \code{0} = \code{"iid"}, \code{1} = \code{"us"}.
#' @param NAA_sigma_spec Whether the process error standard deviations are estimated
#'   (\code{"est"}, default) or kept at their starting values (\code{"fix"}). The
#'   states themselves are always estimated.
#' @param NAA_sigma_popblk_spec,NAA_sigma_regionblk_spec,NAA_sigma_yearblk_spec,NAA_sigma_seasblk_spec,NAA_sigma_ageblk_spec,NAA_sigma_sexblk_spec
#'   Blocking for the process error standard deviation, each \code{"constant"}
#'   (default) or a list of integer vectors, exactly as the \code{M_*blk_spec}
#'   arguments. The vectors hold positions in the dim and must name each one once,
#'   the first age and first year included, and a block with no state cell in it
#'   is kept at its starting value. Blocking shares a standard deviation and never
#'   removes a cell from the state. Only \code{NAA_re = "iid"} admits one varying over years or ages;
#'   every other form is separable or Markov in a dim. The season dim is the
#'   exception, being whitened outside the age and year density, and is ruled out
#'   only by \code{NAA_re_season = "us"}.
#' @param Fixed_natmort Fixed natural mortality array, either \code{[n_pop ×
#'   n_regions × n_years × n_ages × n_sexes]} or the same with \code{n_seas}
#'   between years and ages; the 5d form is expanded across seasons. Values are
#'   rates per year either way, so mortality in a season is the rate times
#'   \code{seasdur}. Required when \code{M_spec = "fix"}.
#' @param M_popblk_spec Blocking for \code{ln_M} across populations, either
#'   \code{"constant"} (default) or a list of integer index vectors, e.g.
#'   \code{list(1, 2)}.
#' @param M_regionblk_spec Blocking across regions, \code{"constant"} (default) or a
#'   list of integer index vectors, e.g. \code{list(1:3, 4:5)}.
#' @param M_yearblk_spec Blocking across years, \code{"constant"} (default) or a
#'   list of integer index vectors, e.g. \code{list(1:10, 11:30)}.
#' @param M_seasblk_spec Blocking across seasons, \code{"constant"} (default, one
#'   rate all year) or a list of integer index vectors, e.g. \code{list(1:2, 3:4)}.
#'   Blocks hold rates per year, so two half-year seasons at \code{0.2} and
#'   \code{0.4} accumulate an annual \code{0.3}. Only identifiable off within-year
#'   data (seasonal catch, seasonal comps, or surveys in more than one season), and
#'   even then the annual total comes back much better than the split, so prefer
#'   fixing the split and estimating the level. Warns for a single season model.
#' @param M_ageblk_spec Blocking across ages, \code{"constant"} (default) or a list
#'   of integer index vectors, e.g. \code{list(1:5, 6:10)}.
#' @param M_sexblk_spec Blocking across sexes, \code{"constant"} (default) or a list
#'   of integer index vectors, e.g. \code{list(1, 2)}.
#' @param ... Optional starting values by name. \code{ln_M} is dimensioned
#' \code{[n_popblks × n_regionblks × n_yearblks × n_seasblks × n_ageblks × n_sexblks]}
#' and defaults to \code{log(0.5)}; a 5d array from an older script works when
#' there is one season block. \code{ln_growth_pars} is
#' \code{[n_pop × n_regions × n_sexes × n_growth_pars]} in the order
#' \code{L1, L2, K, CV1, CV2} and \code{rho}, defaulting to the ends of the
#' length bins with a rate of \code{0.15} and CVs of \code{0.1}, so supply your
#' own for any real model. \code{growth_pe_pars} is
#' \code{[n_pop × n_regions × max(4, n_ages, n_growth_pars) × n_sexes × 2]}: the
#' time-varying half holds one log sigma per growth parameter, and the
#' semi-parametric half holds the surface's correlations by age, year and
#' cohort in slots one to three with a log scale in slot four, or one log sigma
#' per age under \code{"iid"} and \code{"rw"}. Slots a form does not read are
#' mapped off. All \code{...} arguments are ignored when \code{M_spec = "fix"}.
#'
#' @return \code{input_list} with \code{$data}, \code{$par} and \code{$map} updated,
#'   including \code{$data$WAA}, \code{$data$WAA_fish}, \code{$data$WAA_srv},
#'   \code{$data$MatAA}, \code{$data$AgeingError}, \code{$data$M_blocks},
#'   \code{$par$ln_M} and \code{$map$ln_M}.
#'
#' @export Setup_Mod_Biologicals
#' @family Model Setup
Setup_Mod_Biologicals <- function(input_list,
                                  WAA,
                                  WAA_fish = NULL,
                                  WAA_srv = NULL,
                                  MatAA,
                                  addtocomp = NULL,
                                  comp_const_obs = NULL,
                                  addtofishidx = NULL,
                                  addtosrvidx = NULL,
                                  addtotag = NULL,
                                  AgeingError = NULL,
                                  AgeingError_fish = NULL,
                                  AgeingError_srv = NULL,
                                  Use_M_prior = 0,
                                  M_prior = NA,
                                  fit_lengths = 0,
                                  SizeAgeTrans = NA,
                                  SizeAgeTrans_fish = NULL,
                                  SizeAgeTrans_srv = NULL,
                                  do_caal = 0,
                                  growth_model = "none",
                                  growth_spec = "est_all",
                                  growth_fix = NULL,
                                  growth_tv_model = NULL,
                                  growth_tv_years = NULL,
                                  growth_tv_link = "log",
                                  growth_par_bounds = NULL,
                                  growth_tv_sigma_spec = "fix",
                                  growth_tv_spec = "est_all",
                                  growth_tv_type = "curve",
                                  growth_rw_init_sigma = 5,
                                  growth_semipar = "none",
                                  growth_semipar_spec = "fix",
                                  growth_semipar_ages = NULL,
                                  growth_semipar_years = NULL,
                                  LenBinMap = NULL,
                                  CAAL_LenBinMap = NULL,
                                  growth_A1 = NULL,
                                  growth_A2 = NULL,
                                  growth_len_lower = NULL,
                                  growth_L0 = NULL,
                                  growth_cv_type = "len",
                                  growth_sd_type = "cv",
                                  growth_dist = "normal",
                                  growth_plus_group = "mixture",
                                  waa_model = "data",
                                  wt_len_pars = NULL,
                                  M_spec = "est_ln_M",
                                  M_popblk_spec = 'constant',
                                  M_ageblk_spec = 'constant',
                                  M_regionblk_spec = 'constant',
                                  M_yearblk_spec = 'constant',
                                  M_seasblk_spec = 'constant',
                                  M_sexblk_spec = 'constant',
                                  Fixed_natmort = NULL,
                                  NAA_re = "none",
                                  NAA_re_ages = NULL,
                                  NAA_re_years = NULL,
                                  NAA_re_seasons = "annual",
                                  NAA_re_season = "iid",
                                  NAA_re_season_spec = "est_all",
                                  NAA_re_where = NULL,
                                  NAA_pe_spec = "est_all",
                                  NAA_sigma_spec = "est",
                                  NAA_re_region = "iid",
                                  NAA_re_region_spec = "est_all",
                                  NAA_re_pop = "iid",
                                  NAA_re_sex = "iid",
                                  NAA_sigma_popblk_spec = 'constant',
                                  NAA_sigma_regionblk_spec = 'constant',
                                  NAA_sigma_yearblk_spec = 'constant',
                                  NAA_sigma_seasblk_spec = 'constant',
                                  NAA_sigma_ageblk_spec = 'constant',
                                  NAA_sigma_sexblk_spec = 'constant',
                                  ...
                                  ) {

  semipar_spec_given <- !missing(growth_semipar_spec) # read before anything assigns it
  messages_list <<- character(0) # string to attach to for printing messages
  starting_values <- list(...)
  if(input_list$store_config) input_list$config$Setup_Mod_Biologicals <- mget(names(formals()))[-1]

  # Growth Options ---------------------------------------------------------

  # options can be names or integer codes, so codes become names here
  growth_model_codes <- c(none = 0, vb_schnute = 1, richards = 2)
  growth_tv_model_codes <- c(none = 0, iid = 1, rw = 2, dsem = 1) # dsem uses iid's code
  growth_tv_link_codes <- c(log = 0, logit = 1)
  growth_tv_type_codes <- c(curve = 0, cohort = 1)
  growth_semipar_codes <- c(none = 0, iid = 1, rw = 2, `3dmarg` = 3, `3dcond` = 4, `2dar1` = 5, dsem = 1) # dsem uses iid's code
  growth_cv_type_codes <- c(len = 0, age = 1)
  growth_sd_type_codes <- c(cv = 0, sd = 1)
  growth_dist_codes <- c(normal = 0, lognormal = 1)
  growth_plus_group_codes <- c(mixture = 1, curve = 0)
  waa_model_codes <- c(data = 0, wt_len = 1)

  growth_model <- convert_to_name(growth_model, growth_model_codes, "growth_model")
  growth_tv_model <- convert_to_name(growth_tv_model, growth_tv_model_codes, "growth_tv_model")
  growth_tv_link <- convert_to_name(growth_tv_link, growth_tv_link_codes, "growth_tv_link")
  growth_tv_type <- convert_to_name(growth_tv_type, growth_tv_type_codes, "growth_tv_type")
  growth_semipar <- convert_to_name(growth_semipar, growth_semipar_codes, "growth_semipar")
  growth_cv_type <- convert_to_name(growth_cv_type, growth_cv_type_codes, "growth_cv_type")
  growth_sd_type <- convert_to_name(growth_sd_type, growth_sd_type_codes, "growth_sd_type")
  growth_dist <- convert_to_name(growth_dist, growth_dist_codes, "growth_dist")
  growth_plus_group <- convert_to_name(growth_plus_group, growth_plus_group_codes, "growth_plus_group")
  waa_model <- convert_to_name(waa_model, waa_model_codes, "waa_model")

  n_pop <- input_list$data$n_pop
  n_regions <- input_list$data$n_regions
  n_sexes <- input_list$data$n_sexes
  n_yrs <- length(input_list$data$years)
  n_proj_yrs_devs <- if(is.null(input_list$data$n_proj_yrs_devs)) 0 else input_list$data$n_proj_yrs_devs # projected deviation years, added to every deviation array
  n_ages <- length(input_list$data$ages)
  n_seas <- input_list$data$n_seas

  if(!growth_model %in% c("none", "vb_schnute", "richards")) stop("growth_model must be one of: none, vb_schnute, richards")
  growth_model_val <- growth_model_codes[[growth_model]]
  growth_par_names <- c("L1", "L2", "K", "CV1", "CV2", "rho")
  n_growth_pars <- if(growth_model_val == 2) 6 else 5 # richards vs vonB

  if(growth_model_val != 0) {
    if(fit_lengths != 1) stop("growth_model = '", growth_model, "' builds the size-age transition inside the model, so fit_lengths must be 1")
    if(is.null(growth_len_lower)) stop("growth_len_lower (lower edges of the length bins) is required when growth is estimated")
    if(length(growth_len_lower) != length(input_list$data$lens)) stop("growth_len_lower must have one entry per length bin in Setup_Mod_Dim")
    if(is.null(growth_A1) || is.null(growth_A2)) stop("growth_A1 and growth_A2 (reference ages for L1 and L2) are required when growth is estimated")
    # L2 is either the length at a second reference age or the asymptote itself,
    # in which case the CV interpolation and the plus group read the accumulator age
    growth_L2_asymptote <- as.numeric(identical(growth_A2, "Linf"))
    if(growth_L2_asymptote == 1) growth_A2 <- max(input_list$data$ages)
    if(!is.numeric(growth_A1) || length(growth_A1) != 1) stop("growth_A1 must be a single reference age")
    if(!is.numeric(growth_A2) || length(growth_A2) != 1) stop("growth_A2 must be a single reference age, or \"Linf\" when L2 is the asymptote")
    if(is.null(growth_L0)) growth_L0 <- growth_len_lower[1]
    if(!growth_cv_type %in% c("len", "age")) stop("growth_cv_type must be len or age")
    if(!growth_sd_type %in% c("cv", "sd")) stop("growth_sd_type must be cv or sd")
    if(!growth_dist %in% c("normal", "lognormal")) stop("growth_dist must be normal or lognormal")
    if(!growth_plus_group %in% c("mixture", "curve")) stop("growth_plus_group must be mixture or curve")
    if(!growth_spec %in% c("est_all", "est_shared_r", "est_shared_s", "est_shared_r_s", "fix")) stop("growth_spec must be one of: est_all, est_shared_r, est_shared_s, est_shared_r_s, fix")
    if(is.null(growth_fix)) growth_fix <- rep(FALSE, n_growth_pars)
    if(length(growth_fix) != n_growth_pars) stop("growth_fix must be a logical vector of length ", n_growth_pars, " (", paste(growth_par_names[1:n_growth_pars], collapse = ", "), ")")

    # some default starting values here based on model dimensions
    growth_par_arr <- array(NA, dim = c(n_pop, n_regions, n_sexes, n_growth_pars))
    growth_par_default <- c(
      L1 = min(input_list$data$lens),
      L2 = max(input_list$data$lens),
      K = 0.15,
      CV1 = 0.1,
      CV2 = 0.1,
      rho = 1
    )

    if("ln_growth_pars" %in% names(starting_values)) {
      sv_growth <- starting_values$ln_growth_pars
      if(is.null(dim(sv_growth)) || !all(dim(sv_growth) == dim(growth_par_arr))) stop("starting_values$ln_growth_pars must be an array [n_pop, n_regions, n_sexes, ", n_growth_pars, "]")
      growth_par_arr[] <- exp(sv_growth)
      if(any(!is.finite(growth_par_arr))) stop("starting_values$ln_growth_pars must be finite; the growth parameters are estimated on the log scale")
    } else {
      for(k in 1:n_growth_pars) growth_par_arr[, , , k] <- growth_par_default[[growth_par_names[k]]]
      collect_message("No starting_values$ln_growth_pars supplied; starting from the length bins with K = 0.15")
    }
    # the size-age transition is built inside the model, so this is only a placeholder for the checks
    SizeAgeTrans <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, length(input_list$data$lens), n_ages, n_sexes))
    collect_message("Growth is estimated (", if(growth_model_val == 1) "von Bertalanffy, Schnute form" else "Richards", "); SizeAgeTrans is built inside the model")

    # Time variation of the growth parameters ---------------------------------
    tv_vals <- rep(0, n_growth_pars)
    names(tv_vals) <- growth_par_names[1:n_growth_pars]
    if(!is.null(growth_tv_model)) {
      if(!all(growth_tv_model %in% names(growth_tv_model_codes))) stop("growth_tv_model entries must be one of: none, iid, rw, dsem")
      if(!is.null(names(growth_tv_model)) && all(names(growth_tv_model) != "")) {
        bad <- setdiff(names(growth_tv_model), growth_par_names[1:n_growth_pars])
        if(length(bad) > 0) stop("growth_tv_model names not growth parameters: ", paste(bad, collapse = ", "), ". Use ", paste(growth_par_names[1:n_growth_pars], collapse = ", "))
        for(name in names(growth_tv_model)) tv_vals[name] <- growth_tv_model_codes[[growth_tv_model[[name]]]]
      } else {
        if(length(growth_tv_model) != n_growth_pars) stop("an unnamed growth_tv_model must have one entry per growth parameter (", n_growth_pars, "), or be named by parameter")
        for(k in 1:n_growth_pars) tv_vals[k] <- growth_tv_model_codes[[growth_tv_model[k]]]
      }
    }

    if(!growth_tv_link %in% c("log", "logit")) stop("growth_tv_link must be log or logit")
    growth_tv_link_val <- growth_tv_link_codes[[growth_tv_link]]
    if(growth_tv_link_val == 1) {
      if(is.null(growth_par_bounds)) stop("growth_par_bounds ([n_growth_pars x 2], natural scale) is required under the logit link")
      growth_par_bounds <- matrix(growth_par_bounds, ncol = 2)
      if(nrow(growth_par_bounds) != n_growth_pars) stop("growth_par_bounds must have one row per growth parameter (", n_growth_pars, ")")
      for(k in which(tv_vals > 0)) if(any(growth_par_arr[,,,k] <= growth_par_bounds[k, 1] | growth_par_arr[,,,k] >= growth_par_bounds[k, 2])) stop("growth_pars for ", growth_par_names[k], " must lie strictly inside growth_par_bounds under the logit link")
    } else growth_par_bounds <- matrix(0, n_growth_pars, 2)
    if(!growth_tv_type %in% c("curve", "cohort")) stop("growth_tv_type must be curve or cohort")
    growth_tv_type_val <- growth_tv_type_codes[[growth_tv_type]]
    if(!growth_tv_spec %in% c("est_all", "est_shared_r", "est_shared_s", "est_shared_r_s")) stop("growth_tv_spec must be one of: est_all, est_shared_r, est_shared_s, est_shared_r_s")

    # a parameter whose deviations go to the dsem, so its own process error sd is never used
    tv_dsem <- rep(0, n_growth_pars)
    names(tv_dsem) <- growth_par_names[1:n_growth_pars]
    if(!is.null(growth_tv_model)) {
      if(!is.null(names(growth_tv_model)) && all(names(growth_tv_model) != "")) tv_dsem[names(growth_tv_model)] <- as.numeric(growth_tv_model == "dsem")
      else tv_dsem[] <- as.numeric(growth_tv_model == "dsem")
    }

    if(any(tv_dsem == 1)) {
      input_list$data$dsem_declared <- union(input_list$data$dsem_declared, "growth")
      collect_message("growth_tv_model = 'dsem' on ", paste(names(tv_dsem)[tv_dsem == 1], collapse = ", "), ": those deviations' density comes from Setup_Mod_DSEM, and their process error sd stays at its start.")
    }

    input_list$data$growth_tv_dsem <- as.numeric(tv_dsem)
    if(!growth_tv_sigma_spec %in% c("fix", "est")) stop("growth_tv_sigma_spec must be fix or est")
    # active years per parameter, calendar years into indices
    tv_active <- matrix(0, n_yrs + n_proj_yrs_devs, n_growth_pars)

    for(k in which(tv_vals > 0)) {
      yrs_k <- if(is.null(growth_tv_years)) input_list$data$years else if(is.list(growth_tv_years)) growth_tv_years[[growth_par_names[k]]] else growth_tv_years
      if(is.null(yrs_k)) yrs_k <- input_list$data$years
      if(!all(yrs_k %in% input_list$data$years)) stop("growth_tv_years for ", growth_par_names[k], " has years outside the model years")
      tv_active[match(yrs_k, input_list$data$years), k] <- 1
      if(n_proj_yrs_devs > 0) tv_active[n_yrs + seq_len(n_proj_yrs_devs), k] <- 1 # projected years, penalized toward zero and read by the projection
    }

    growth_cohort_styr <- if(any(tv_vals > 0)) min(which(rowSums(tv_active) > 0)) else 1
    tv_labels <- c("none", "iid", "rw")[tv_vals + 1]
    tv_labels[tv_dsem == 1] <- "dsem" # a dsem parameter holds iid's code, so its label comes from tv_dsem
    if(any(tv_vals > 0)) collect_message("Growth parameters varying over time: ", paste(paste0(growth_par_names[tv_vals > 0], " (", tv_labels[tv_vals > 0], ")"), collapse = ", "),
                                         "; link ", growth_tv_link, "; size at age read from ", if(growth_tv_type_val == 1) paste0("cohort propagation from ", input_list$data$years[growth_cohort_styr]) else "each year's curve")
    if(!waa_model %in% c("data", "wt_len")) stop("waa_model must be data or wt_len")
    if(waa_model == "wt_len") {
      if(is.null(wt_len_pars)) stop("wt_len_pars (a, b in W = a L^b) are required when waa_model = 'wt_len'")
      wl_arr <- array(NA, dim = c(n_pop, n_regions, n_sexes, 2))
      if(is.null(dim(wt_len_pars))) {
        if(length(wt_len_pars) != 2) stop("wt_len_pars must be two values (a, b) or an array [n_pop, n_regions, n_sexes, 2]")
        for(k in 1:2) wl_arr[,,,k] <- wt_len_pars[k]
      } else {
        if(!all(dim(wt_len_pars) == c(n_pop, n_regions, n_sexes, 2))) stop("wt_len_pars array must be [n_pop, n_regions, n_sexes, 2]")
        wl_arr[] <- wt_len_pars
      }
      wt_len_pars <- wl_arr
      # weight at age is derived, so the inputs become placeholders too
      if(is.null(WAA)) WAA <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes))
      collect_message("Weight at age (spawning, fishery, survey) is derived from growth and the weight-length relationship")
    }

    # Semi-parametric growth: a deviation surface over years and ages ---------
    if(length(growth_semipar) != 1 || !growth_semipar %in% names(growth_semipar_codes)) stop("growth_semipar must be one of: ", paste(names(growth_semipar_codes), collapse = ", "))
    semipar_val <- growth_semipar_codes[[growth_semipar]]
    if(!growth_semipar_spec %in% c("fix", "est")) stop("growth_semipar_spec must be fix or est")
    if(growth_semipar == "dsem") {
      if(semipar_spec_given && growth_semipar_spec != "fix") stop("growth_semipar = 'dsem' takes the surface's density from the dsem arrows, so its process error parameters are read by nothing and cannot be estimated. Leave growth_semipar_spec out (it is set to 'fix') or set it to 'fix'.")
      growth_semipar_spec <- "fix"
      input_list$data$dsem_declared <- union(input_list$data$dsem_declared, "growth_semipar")
      collect_message("growth_semipar = 'dsem': the surface's density comes from Setup_Mod_DSEM, and its process error parameters stay at their start.")
    }
    input_list$data$growth_semipar_dsem <- as.numeric(growth_semipar == "dsem")
    # the unconstrained scale a correlation is read on, 2/(1+exp(-2x))-1 inverted
    rho_untrans <- function(x) 0.5 * log((1 + x) / (1 - x))
    semipar_age_idx <- seq_len(n_ages)
    semipar_yr_idx <- seq_len(n_yrs)
    if(semipar_val > 0) {
      ages_use <- if(is.null(growth_semipar_ages)) input_list$data$ages else growth_semipar_ages
      yrs_use <- if(is.null(growth_semipar_years)) input_list$data$years else growth_semipar_years
      if(!all(ages_use %in% input_list$data$ages)) stop("growth_semipar_ages has ages outside the model ages")
      if(!all(yrs_use %in% input_list$data$years)) stop("growth_semipar_years has years outside the model years")
      semipar_age_idx <- match(ages_use, input_list$data$ages)
      semipar_yr_idx <- match(yrs_use, input_list$data$years)
      collect_message("Semi-parametric growth: ", growth_semipar, " deviations on mean length at age over ",
                      length(yrs_use), " years and ", length(ages_use), " ages, process error ", growth_semipar_spec)
    }
  } else {
    if(waa_model == "wt_len") stop("waa_model = 'wt_len' needs growth_model = 'vb_schnute' or 'richards'")
  }

  # Length Bin Map Options --------------------------------------------------
  if(!is.null(LenBinMap)) {
    LenBinMap <- as.matrix(LenBinMap)
    check_bin_map(LenBinMap, length(input_list$data$lens), "LenBinMap")
    collect_message("Length compositions are recorded on ", ncol(LenBinMap), " bins, mapped from the model's ", nrow(LenBinMap), " bins inside the likelihood")
  }
  if(!is.null(CAAL_LenBinMap)) {
    CAAL_LenBinMap <- check_caal_len_bin_map(CAAL_LenBinMap, length(input_list$data$lens), "CAAL_LenBinMap")
    collect_message("Conditional age-at-length data are on ", ncol(CAAL_LenBinMap), " length rows, each summing the model length bins it covers")
  }

  # Input Validation --------------------------------------------------------

  # Weight at age checking

  check_data_dimensions(
    WAA,
    n_pop = input_list$data$n_pop,
    n_regions = input_list$data$n_regions,
    n_years = length(input_list$data$years),
    n_ages = length(input_list$data$ages),
    n_sexes = input_list$data$n_sexes,
    n_seas = input_list$data$n_seas,
    what = 'WAA'
  )
  if(!is.null(WAA_fish)) check_data_dimensions(
    WAA_fish,
    n_pop = input_list$data$n_pop,
    n_regions = input_list$data$n_regions,
    n_years = length(input_list$data$years),
    n_seas = input_list$data$n_seas,
    n_ages = length(input_list$data$ages),
    n_sexes = input_list$data$n_sexes,
    n_fish_fleets = input_list$data$n_fish_fleets,
    what = 'WAA_fish'
  )
  if(!is.null(WAA_srv)) check_data_dimensions(
    WAA_srv,
    n_pop = input_list$data$n_pop,
    n_regions = input_list$data$n_regions,
    n_years = length(input_list$data$years),
    n_seas = input_list$data$n_seas,
    n_ages = length(input_list$data$ages),
    n_sexes = input_list$data$n_sexes,
    n_srv_fleets = input_list$data$n_srv_fleets,
    what = 'WAA_srv'
  )

  # Maturity at age checking
  check_data_dimensions(
    MatAA,
    n_pop = input_list$data$n_pop,
    n_regions = input_list$data$n_regions,
    n_years = length(input_list$data$years),
    n_seas = input_list$data$n_seas,
    n_ages = length(input_list$data$ages),
    n_sexes = input_list$data$n_sexes,
    what = 'MatAA'
  )

  # age-0 recruitment needs the first age immature everywhere, since age-0 fish cannot spawn the
  # year they are born. relied on when excluding age 0 from spawning biomass per recruit
  if(!is.null(input_list$data$rec_lag) && input_list$data$rec_lag == 0 && any(MatAA[,,,,1,] != 0)) {
    stop("rec_lag = 0 (age-0 recruitment) requires MatAA to be zero at the recruit age (the first age class) for all populations, regions, years, seasons, and sexes, since age-0 fish cannot be mature.")
  }

  # Length checking
  if(!fit_lengths %in% c(0,1)) stop("Values for fit_lengths are not valid. They are == 0 (not used), or == 1 (used)")
  collect_message("Length Composition data are: ", ifelse(fit_lengths == 0, "Not Used", "Used"))

  # Size Age Transition checking
  if(fit_lengths == 1) check_data_dimensions(
    SizeAgeTrans,
    n_pop = input_list$data$n_pop,
    n_regions = input_list$data$n_regions,
    n_years = length(input_list$data$years),
    n_seas = input_list$data$n_seas,
    n_lens = length(input_list$data$lens),
    n_ages = length(input_list$data$ages),
    n_sexes = input_list$data$n_sexes,
    what = 'SizeAgeTrans'
  )
  if(fit_lengths == 1 && is.na(sum(SizeAgeTrans))) stop("Length composition are fit to, but the size-age transition matrix is NA")

  # fixed size-age transitions per fleet, only used without a growth model, which derives its own
  if(!is.null(SizeAgeTrans_fish) || !is.null(SizeAgeTrans_srv)) {
    if(growth_model_val != 0) stop("SizeAgeTrans_fish/SizeAgeTrans_srv are for growth_model = 'none'; a growth model already derives one key per fleet")
    if(!is.null(SizeAgeTrans_fish)) check_data_dimensions(
      SizeAgeTrans_fish,
      n_pop = input_list$data$n_pop,
      n_regions = input_list$data$n_regions,
      n_years = length(input_list$data$years),
      n_seas = input_list$data$n_seas,
      n_lens = length(input_list$data$lens),
      n_ages = length(input_list$data$ages),
      n_sexes = input_list$data$n_sexes,
      n_fish_fleets = input_list$data$n_fish_fleets,
      what = 'SizeAgeTrans_fish'
    )
    if(!is.null(SizeAgeTrans_srv)) check_data_dimensions(
      SizeAgeTrans_srv,
      n_pop = input_list$data$n_pop,
      n_regions = input_list$data$n_regions,
      n_years = length(input_list$data$years),
      n_seas = input_list$data$n_seas,
      n_lens = length(input_list$data$lens),
      n_ages = length(input_list$data$ages),
      n_sexes = input_list$data$n_sexes,
      n_srv_fleets = input_list$data$n_srv_fleets,
      what = 'SizeAgeTrans_srv'
    )
    if(!is.null(SizeAgeTrans_fish)) collect_message("Fishery keys read per fleet from SizeAgeTrans_fish rather than the shared SizeAgeTrans")
    if(!is.null(SizeAgeTrans_srv)) collect_message("Survey keys read per fleet from SizeAgeTrans_srv rather than the shared SizeAgeTrans")
  }

  # Joint length and age array checking
  if(!do_caal %in% c(0,1)) stop("Values for do_caal are not valid. They are == 0 (not used), or == 1 (used)")
  if(do_caal == 1 && fit_lengths == 0) stop("do_caal == 1 requires fit_lengths == 1, since the joint arrays are built from the size-age transition matrix")
  if(do_caal == 1) collect_message("Joint arrays at length and age (Fish_caal, Fish_caal_discard, Srv_caal) are: Reported")

  # Natural Mortality checking
  if(!is.null(M_spec)) {
    if(M_spec == 'fix') {
      if(is.null(Fixed_natmort)) stop("Please provide a fixed natural mortality array dimensioned by n_pop, n_regions, n_years, n_ages, and n_sexes, or by n_pop, n_regions, n_years, n_seas, n_ages, and n_sexes!")
      check_data_dimensions(
        Fixed_natmort,
        n_pop = input_list$data$n_pop,
        n_regions = input_list$data$n_regions,
        n_years = length(input_list$data$years),
        n_seas = input_list$data$n_seas,
        n_ages = length(input_list$data$ages),
        n_sexes = input_list$data$n_sexes,
        what = 'Fixed_natmort'
      )
      # expand a 5d array over seasons
      Fixed_natmort <- expand_natmort_seasons(Fixed_natmort, input_list$data$n_seas)
    }
  }

  # Check M blocks
  if(!is.null(M_ageblk_spec)) if(!typeof(M_ageblk_spec) %in% c("list", "character", NULL)) stop("M fixed effects age blocks are not correctly specified, it needs to be either a list object or set at 'constant'. For example, if we had 10 ages and wanted 2 age blocks, this would be list(c(1:5), c(6:10)) such that ages 1 - 5 are a block, and ages 6 - 10 are a block.")
  if(!is.null(M_yearblk_spec)) if(!typeof(M_yearblk_spec) %in% c("list", "character", NULL)) stop("M fixed effects year blocks are not correctly specified, it needs to be either a list object or set at 'constant'. For example, if we had 10 years and wanted 2 year blocks, this would be list(c(1:5), c(6:10)) such that years 1 - 5 are a block, and years 6 - 10 are a block.")
  if(!is.null(M_seasblk_spec)) if(!typeof(M_seasblk_spec) %in% c("list", "character", NULL)) stop("M fixed effects season blocks are not correctly specified, it needs to be either a list object or set at 'constant'. For example, if we had 2 seasons and wanted a separate rate in each, this would be list(1, 2).")
  if(is.list(M_seasblk_spec) && input_list$data$n_seas == 1) warning("M_seasblk_spec was given season blocks for a model with a single season, where seasonal mortality cannot vary. It is being ignored.")
  if(is.list(M_seasblk_spec) && length(M_seasblk_spec) > 1) collect_message("Natural mortality varies by season, which is only identifiable from within-year data. Check that seasonal M is not standing in for seasonal selectivity or seasonal F.")
  if(!is.null(M_sexblk_spec)) if(!typeof(M_sexblk_spec) %in% c("list", "character", NULL)) stop("M fixed effects sex blocks are not correctly specified, it needs to be either a list object or set at 'constant'. For example, if we had 2 sexes and wanted sex-specific M, this would be list(1, 2).")
  if(!is.null(M_regionblk_spec)) if(!typeof(M_regionblk_spec) %in% c("list", "character", NULL)) stop("M fixed effects region blocks are not correctly specified, it needs to be either a list object or set at 'constant'. For example, if we had 2 regions and wanted region-specific M, this would be list(1, 2).")
  if(!is.null(M_popblk_spec)) if(!typeof(M_popblk_spec) %in% c("list", "character", NULL)) stop("M fixed effects population blocks are not correctly specified, it needs to be either a list object or set at 'constant'. For example, if we had 2 populations and wanted population-specific M, this would be list(1, 2).")

  # Natural Mortality prior checking
  if(!Use_M_prior %in% c(0,1)) stop("Values for Use_M_prior are not valid. They are == 0 (don't use prior), or == 1 (use prior)")
  collect_message("Natural Mortality priors are: ", ifelse(Use_M_prior == 0, "Not Used", "Used"))

  if(Use_M_prior == 1) {
    required_cols <- c("popblk", "regionblk", "yearblk", "ageblk", "sexblk", "mu", "sd")
    missing_cols <- setdiff(required_cols, names(M_prior))
    if(length(missing_cols) > 0) {
      stop("M_prior is missing required columns: ", paste(missing_cols, collapse = ", "))
    }
    # each column is a block number, so it must be one of the blocks its M_*blk_spec makes. seasblk is optional
    # so older priors without seasons still work
    n_M_blks <- c(popblk = if(is.list(M_popblk_spec)) length(M_popblk_spec) else 1,
                  regionblk = if(is.list(M_regionblk_spec)) length(M_regionblk_spec) else 1,
                  yearblk = if(is.list(M_yearblk_spec)) length(M_yearblk_spec) else 1,
                  seasblk = if(is.list(M_seasblk_spec)) length(M_seasblk_spec) else 1,
                  ageblk = if(is.list(M_ageblk_spec)) length(M_ageblk_spec) else 1,
                  sexblk = if(is.list(M_sexblk_spec)) length(M_sexblk_spec) else 1)
    for(col_name in names(n_M_blks)) {
      if(is.null(M_prior[[col_name]])) next
      bad_blk <- unique(M_prior[[col_name]][!M_prior[[col_name]] %in% seq_len(n_M_blks[[col_name]])])
      if(length(bad_blk) > 0)
        stop("M_prior$", col_name, " has ", paste(bad_blk, collapse = ", "), ", but M_", col_name, "_spec makes ",
             n_M_blks[[col_name]], if(n_M_blks[[col_name]] == 1) " block" else " blocks",
             ". The prior columns are block numbers (the order of the blocks in the spec list), not ages, years or ",
             "other positions in the model.")
    } # end col_name loop
  }

  # AgeingError and LenBinMap both map model bins onto observed bins, one on ages and one on
  # lengths, so they are checked the same way
  if(!is.null(AgeingError)) {
    if(length(dim(AgeingError)) == 2) { # user supplied ageing error is not time-varying
      check_data_dimensions(AgeingError, n_ages = length(input_list$data$ages), what = 'AgeingError')
      check_bin_map(AgeingError, length(input_list$data$ages), "AgeingError", strict = FALSE, tol = 0.05)
    }
    if(length(dim(AgeingError)) == 3) { # user supplied ageing error is time-varying
      check_data_dimensions(
        AgeingError,
        n_ages = length(input_list$data$ages),
        n_years = length(input_list$data$years),
        what = 'AgeingError_t'
      )
      for(i in seq_len(dim(AgeingError)[1])) check_bin_map(AgeingError[i,,], length(input_list$data$ages), paste0("AgeingError year ", i), strict = FALSE, tol = 0.05)
    } # end i loop
  }

  # Defaults for Unsupplied Inputs ------------------------------------------
  ## Weight at Age ----------------------------------------------------------

  # setup fishery and survey specific weight at age (if not specified - just uses the WAA (spawning) already supplied)
  if(is.null(WAA_fish)) { # if no fishery WAA provided, use spawning WAA supplied
    WAA_fish <- array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions, length(input_list$data$years), n_seas = input_list$data$n_seas, length(input_list$data$ages), input_list$data$n_sexes, input_list$data$n_fish_fleets))
    for(f in 1:input_list$data$n_fish_fleets) WAA_fish[,,,,,,f] <- WAA
    collect_message("WAA_fish was specified at NULL. Using the spawning WAA for WAA_fish")
  }

  # if no survey WAA provided, use spawning WAA supplied
  if(is.null(WAA_srv)) {
    WAA_srv <- array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions, length(input_list$data$years), n_seas = input_list$data$n_seas, length(input_list$data$ages), input_list$data$n_sexes, input_list$data$n_srv_fleets))
    for(f in 1:input_list$data$n_srv_fleets) WAA_srv[,,,,,,f] <- WAA
    collect_message("WAA_srv was specified at NULL. Using the spawning WAA for WAA_srv")
  }

  ## Ageing Error -----------------------------------------------------------

  # setup ageing error if not provided
  if(is.null(AgeingError)) {
    AgeingError <- diag(1, length(input_list$data$ages)) # if no inputs for ageing error, then create identity matrix
    AgeingError_t <- array(0, dim = c(length(input_list$data$years), dim(AgeingError)))
    for(i in seq_along(input_list$data$years)) AgeingError_t[i,,] <- AgeingError
    warning("No ageing error matrix was provided. A default identity matrix was used, which assumes that the number and structure of modeled age bins exactly match the observed age bins. If the observed age composition data includes fewer age bins than the model (e.g., observed ages 2-10 while modeled ages are 1-10), this default assumption will cause a dimensional mismatch and potentially misalign the modeled and observed compositions. To avoid this, please provide an ageing error matrix of dimension n_model_ages x n_obs_ages that correctly maps modeled ages to observed age bins. For example, if observed ages are 2-10, supply a matrix that drops the first model age by using a shifted identity matrix: diag(1, 10)[, 2:10]. This will ensure the age bins are correctly aligned for likelihood calculations.")
  } else if(length(dim(AgeingError)) == 2) {   # setup ageing error if user-supplied is not year specific
    AgeingError_t <- array(0, dim = c(length(input_list$data$years), dim(AgeingError)))
    for(i in seq_along(input_list$data$years)) AgeingError_t[i,,] <- AgeingError
    collect_message("Ageing Error is specified to be time-invariant")
  } else if(length(dim(AgeingError)) == 3) {   # ageing error if it is year specific (just reassigning)
    AgeingError_t <- AgeingError
    collect_message("Ageing Error is specified to be time-varying")
  }

  # expand fleet-specific ageing error
  AgeingError_fish_t <- expand_fleet_ageing_error(AgeingError_fish, AgeingError_t, input_list$data$n_fish_fleets, "AgeingError_fish")
  AgeingError_srv_t <- expand_fleet_ageing_error(AgeingError_srv, AgeingError_t, input_list$data$n_srv_fleets, "AgeingError_srv")

  ## Natural Mortality ------------------------------------------------------
  # Input indicator for estimating or not estimating M
  if(is.null(M_spec) || M_spec == "est_ln_M") input_list$data$use_fixed_natmort <- 0
  else if(M_spec == "fix") input_list$data$use_fixed_natmort <- 1

  # Populate Data List ------------------------------------------------------

  input_list$data$WAA <- WAA
  input_list$data$WAA_fish <- WAA_fish
  input_list$data$WAA_srv <- WAA_srv
  input_list$data$MatAA <- MatAA
  input_list$data$AgeingError <- AgeingError_t
  input_list$data$AgeingError_fish <- AgeingError_fish_t
  input_list$data$AgeingError_srv <- AgeingError_srv_t
  input_list$data$fit_lengths <- fit_lengths
  input_list$data$SizeAgeTrans <- SizeAgeTrans
  input_list$data$SizeAgeTrans_fish <- SizeAgeTrans_fish
  input_list$data$SizeAgeTrans_srv <- SizeAgeTrans_srv
  input_list$data$do_caal <- do_caal

  # Growth module storage
  input_list$data$growth_model <- growth_model_val
  if(growth_model_val != 0) {
    input_list$data$growth_A1 <- growth_A1
    input_list$data$growth_A2 <- growth_A2
    input_list$data$growth_L2_asymptote <- growth_L2_asymptote
    input_list$data$growth_L0 <- growth_L0
    input_list$data$growth_len_lower <- growth_len_lower
    input_list$data$growth_cv_type <- growth_cv_type_codes[[growth_cv_type]]
    input_list$data$growth_sd_type <- growth_sd_type_codes[[growth_sd_type]]
    input_list$data$growth_dist <- growth_dist_codes[[growth_dist]]
    input_list$data$growth_plus_group <- growth_plus_group_codes[[growth_plus_group]]
    input_list$data$derive_waa <- waa_model_codes[[waa_model]]
    input_list$data$wt_len_pars <- if(waa_model == "wt_len") wt_len_pars else array(0, dim = c(n_pop, n_regions, n_sexes, 2))
    # time variation of the growth parameters
    input_list$data$growth_tv_model <- as.numeric(tv_vals)
    input_list$data$growth_tv_link <- growth_tv_link_val
    input_list$data$growth_par_bounds <- growth_par_bounds
    input_list$data$growth_tv_type <- growth_tv_type_val
    input_list$data$growth_cohort_styr <- growth_cohort_styr
    input_list$data$growth_rw_init_sigma <- growth_rw_init_sigma
    # semi-parametric surface
    input_list$data$growth_semipar <- semipar_val
    input_list$data$growth_semipar_bins <- semipar_age_idx
  }
  input_list$data$LenBinMap <- LenBinMap
  input_list$data$CAAL_LenBinMap <- CAAL_LenBinMap
  input_list$data$Use_M_prior <- Use_M_prior
  input_list$data$M_prior <- M_prior
  input_list$data$Fixed_natmort <- Fixed_natmort
  # addtocomp, comp_const_obs, addtofishidx, addtosrvidx and addtotag belong to
  # Setup_Mod_Weighting; a value still passed here is stashed and picked up there
  legacy_weighting <- list(
    addtocomp = addtocomp,
    comp_const_obs = comp_const_obs,
    addtofishidx = addtofishidx,
    addtosrvidx = addtosrvidx,
    addtotag = addtotag
  )
  if(any(!vapply(legacy_weighting, is.null, logical(1))))
    collect_message("addtocomp/comp_const_obs/addtofishidx/addtosrvidx/addtotag passed to Setup_Mod_Biologicals are deprecated; pass them to Setup_Mod_Weighting instead.")
  input_list$.legacy_weighting <- legacy_weighting

  # Populate Parameter List -------------------------------------------------

  # If M is constant for ages
  if(is.character(M_ageblk_spec)) {
    if(!identical(M_ageblk_spec, "constant")) stop("M_ageblk_spec must be \"constant\" or a list of age blocks, but was: ", M_ageblk_spec)
    M_ageblk_spec_vals <- list(seq_along(input_list$data$ages))
  } else M_ageblk_spec_vals <- M_ageblk_spec

  # If M is constant across years
  if(is.character(M_yearblk_spec)) {
    if(!identical(M_yearblk_spec, "constant")) stop("M_yearblk_spec must be \"constant\" or a list of year blocks, but was: ", M_yearblk_spec)
    M_yearblk_spec_vals <- list(seq_along(input_list$data$years))
  } else M_yearblk_spec_vals <- M_yearblk_spec

  # If M is constant across seasons
  if(is.character(M_seasblk_spec)) {
    if(!identical(M_seasblk_spec, "constant")) stop("M_seasblk_spec must be \"constant\" or a list of season blocks, but was: ", M_seasblk_spec)
    M_seasblk_spec_vals <- list(1:input_list$data$n_seas)
  } else M_seasblk_spec_vals <- M_seasblk_spec

  # If M is constant across sexes
  if(is.character(M_sexblk_spec)) {
    if(!identical(M_sexblk_spec, "constant")) stop("M_sexblk_spec must be \"constant\" or a list of sex blocks, but was: ", M_sexblk_spec)
    M_sexblk_spec_vals <- list(1:input_list$data$n_sexes)
  } else M_sexblk_spec_vals <- M_sexblk_spec

  # If M is constant across regions
  if(is.character(M_regionblk_spec)) {
    if(!identical(M_regionblk_spec, "constant")) stop("M_regionblk_spec must be \"constant\" or a list of region blocks, but was: ", M_regionblk_spec)
    M_regionblk_spec_vals <- list(1:input_list$data$n_regions)
  } else M_regionblk_spec_vals <- M_regionblk_spec

  # If M is constant across populations
  if(is.character(M_popblk_spec)) {
    if(!identical(M_popblk_spec, "constant")) stop("M_popblk_spec must be \"constant\" or a list of population blocks, but was: ", M_popblk_spec)
    M_popblk_spec_vals <- list(1:input_list$data$n_pop)
  } else M_popblk_spec_vals <- M_popblk_spec

  input_list$par$ln_M <- array(log(0.5), dim = c(length(M_popblk_spec_vals),
                                                      length(M_regionblk_spec_vals),
                                                      length(M_yearblk_spec_vals),
                                                      length(M_seasblk_spec_vals),
                                                      length(M_ageblk_spec_vals),
                                                      length(M_sexblk_spec_vals)))
  input_list$par$ln_M <- use_starting_value(input_list$par$ln_M, starting_values, "ln_M")

  # Growth parameters, the deviations of any that vary over time, and the
  # semi-parametric surface on mean length at age
  if(growth_model_val != 0) {

    input_list$par$ln_growth_pars <- log(growth_par_arr)
    input_list$par$ln_growth_pars <- use_starting_value(input_list$par$ln_growth_pars, starting_values, "ln_growth_pars")

    input_list$par$ln_growth_devs <- array(0, dim = c(n_pop, n_regions, n_yrs + n_proj_yrs_devs, n_growth_pars, n_sexes)) # projected years too, as ln_RecDevs has
    input_list$par$ln_growth_semipar_devs <- array(0, dim = c(n_pop, n_regions, n_yrs + n_proj_yrs_devs, n_ages, n_sexes))

    # growth process erorr parameter starting value stuff ...
    if("growth_pe_pars" %in% names(starting_values)) {
      input_list$par$growth_pe_pars <- starting_values$growth_pe_pars
    } else {
      pe <- array(0, dim = c(n_pop, n_regions, max(4, n_ages, n_growth_pars), n_sexes, 2))
      pe[, , , , 1] <- log(0.1)  # time-varying growth parameters
      pe[, , , , 2] <- log(0.05) # the surface's scale, and its per-age sigmas
      # the correlated forms read correlations in the first three slots
      if(semipar_val %in% 3:5) {
        pe[, , 1, , 2] <- rho_untrans(0.3)
        pe[, , 2, , 2] <- rho_untrans(0.3)
        if(semipar_val %in% 3:4) pe[, , 3, , 2] <- rho_untrans(0.3)
      }
      input_list$par$growth_pe_pars <- pe
    }
  }

  # Mapping Options ---------------------------------------------------------
  input_list <- do_natmort_mapping(input_list, M_spec, M_popblk_spec_vals, M_regionblk_spec_vals,
                             M_yearblk_spec_vals, M_seasblk_spec_vals, M_ageblk_spec_vals,
                             M_sexblk_spec_vals) # natural mortality mapping

  # State-space numbers at age
  NAA_sigma_blk_vals <- lapply(
    list(
      pop = NAA_sigma_popblk_spec,
      region = NAA_sigma_regionblk_spec,
      year = NAA_sigma_yearblk_spec,
      seas = NAA_sigma_seasblk_spec,
      age = NAA_sigma_ageblk_spec,
      sex = NAA_sigma_sexblk_spec
    ),
    function(x) x)
  n_by_dim <- list(
    pop = input_list$data$n_pop,
    region = input_list$data$n_regions,
    year = length(input_list$data$years),
    seas = input_list$data$n_seas,
    age = length(input_list$data$ages),
    sex = input_list$data$n_sexes
  )
  for(name in names(NAA_sigma_blk_vals)) {
    if(is.character(NAA_sigma_blk_vals[[name]])) {
      if(!identical(NAA_sigma_blk_vals[[name]], "constant"))
        stop("NAA_sigma_", name, "blk_spec must be \"constant\" or a list of blocks, but was: ",
             NAA_sigma_blk_vals[[name]])
      NAA_sigma_blk_vals[[name]] <- list(1:n_by_dim[[name]])
    }
  } # end name loop

  input_list <- do_NAAstate_mapping(
    input_list,
    NAA_re,
    NAA_re_ages,
    NAA_re_years,
    NAA_sigma_spec,
    NAA_re_region,
    NAA_re_region_spec,
    NAA_re_pop,
    NAA_re_sex,
    starting_values,
    naa_sigma_given = !missing(NAA_sigma_spec),
    NAA_sigma_blk_vals$pop,
    NAA_sigma_blk_vals$region,
    NAA_sigma_blk_vals$year,
    NAA_sigma_blk_vals$seas,
    NAA_sigma_blk_vals$age,
    NAA_sigma_blk_vals$sex,
    NAA_pe_spec = NAA_pe_spec,
    NAA_re_seasons = NAA_re_seasons,
    NAA_re_season = NAA_re_season,
    NAA_re_season_spec = NAA_re_season_spec,
    NAA_re_where = NAA_re_where
  )
  if(growth_model_val != 0) input_list <- do_growth_mapping(input_list, growth_spec, growth_fix, tv_vals, tv_active, growth_tv_spec,
                                                            growth_tv_sigma_spec, semipar_val, growth_semipar_spec,
                                                            semipar_age_idx, semipar_yr_idx) # growth mapping

  # Print Messages ----------------------------------------------------------
  if(input_list$verbose) for(msg in messages_list) message(msg)

  return(input_list)
}


#' Set up the state-space numbers at age
#'
#' Builds the \code{ln_NAA} parameter array and its map, the process error standard
#' deviations and their blocking index, and the data fields the dynamics and the
#' penalty read. The state covers ages 2 and older including the plus group, over
#' years 2 and later; year 1 at those ages belongs to \code{ln_InitDevs} and age 1
#' to \code{ln_RecDevs}. Ages and years must each be a contiguous run, seasons need
#' not be. A cell is the log numbers at the start of its season, so season one alone
#' reproduces the annual state exactly.
#'
#' @param input_list Named list with \code{$data}, \code{$par} and \code{$map}.
#' @param NAA_re \code{"none"} (default) leaves the numbers at age deterministic,
#'   \code{"iid"} gives every active cell an independent Gaussian innovation.
#' @param NAA_pe_spec Sharing spec for \code{NAA_pe_pars}, as documented on
#'   \code{\link{Setup_Mod_Biologicals}}.
#' @param NAA_re_ages Ages the state is active over, as ages rather than indices.
#'   \code{NULL} (default) uses every age from the second onward.
#' @param NAA_re_years Calendar years the state is active over. \code{NULL}
#'   (default) uses every year from the second onward.
#' @param NAA_re_where Integer matrix \code{[population, region]}, \code{1} where the
#'   state runs and \code{0} where a population never occupies that region.
#'   \code{NULL} (default) gives every cell a state. Cells set to \code{0} are
#'   dropped from the map and the penalty, and need the region and population
#'   correlations off.
#' @param NAA_re_seasons Seasons the state is active over: \code{"annual"} (default)
#'   for season one alone, \code{"all"}, or an integer vector of season indices.
#' @param NAA_re_season \code{"iid"} (default) or \code{"us"}, the correlation
#'   across the active seasons.
#' @param NAA_re_season_spec Sharing spec for the season correlations, taking the
#'   same values as \code{NAA_re_region_spec}.
#' @param NAA_sigma_spec \code{"est"} or \code{"fix"}, whether the process error
#'   standard deviations are estimated.
#' @param naa_sigma_given Logical, whether the caller set \code{NAA_sigma_spec}
#'   itself; an explicit \code{"est"} is refused under \code{NAA_re = "dsem"}.
#' @param NAA_sigma_popblk_spec_vals,NAA_sigma_regionblk_spec_vals,NAA_sigma_yearblk_spec_vals,NAA_sigma_seasblk_spec_vals,NAA_sigma_ageblk_spec_vals,NAA_sigma_sexblk_spec_vals
#'   Lists of integer vectors assigning indices to blocks, as the
#'   \code{M_*blk_spec_vals} arguments, each naming every index of its dim once.
#'   Blocking shares the standard deviation, and a block with no state cell in it
#'   is mapped off.
#'
#' @return \code{input_list} with \code{$par$ln_NAA}, \code{$par$ln_sigmaNAA}, their
#'   maps, and the data fields \code{NAA_re}, \code{n_est_naa_re},
#'   \code{naa_re_ages}, \code{naa_re_yrs}, \code{naa_re_seas} and
#'   \code{naa_sigma_blocks}.
#'
#' @keywords internal
do_NAAstate_mapping <- function(input_list,
                                NAA_re,
                                NAA_re_ages,
                                NAA_re_years,
                                NAA_sigma_spec,
                                NAA_re_region = "iid",
                                NAA_re_region_spec = "est_all",
                                NAA_re_pop = "iid",
                                NAA_re_sex = "iid",
                                starting_values = list(),
                                NAA_sigma_popblk_spec_vals,
                                NAA_sigma_regionblk_spec_vals,
                                NAA_sigma_yearblk_spec_vals,
                                NAA_sigma_seasblk_spec_vals,
                                NAA_sigma_ageblk_spec_vals,
                                NAA_sigma_sexblk_spec_vals,
                                NAA_pe_spec = "est_all",
                                NAA_re_seasons = "annual",
                                NAA_re_season = "iid",
                                NAA_re_season_spec = "est_all",
                                NAA_re_where = NULL,
                                naa_sigma_given = TRUE) {

  n_pop <- input_list$data$n_pop
  n_regions <- input_list$data$n_regions
  n_sexes <- input_list$data$n_sexes
  n_seas <- input_list$data$n_seas
  ages <- input_list$data$ages
  years <- input_list$data$years
  n_ages <- length(ages)
  n_yrs <- length(years)

  # dsem takes a nonzero code so the state still replaces the deterministic numbers at age, and the
  # dsem gives it its density in place of the penalty
  naa_codes <- c(none = 0, iid = 1, `1dar1_a` = 2, `1dar1_y` = 3, `2dar1` = 4, `3dcond` = 5, `3dmarg` = 6, dsem = 1)
  region_codes <- c(iid = 0, us = 1) # also used for season, population and sex

  # options can be names or integer codes, so codes become names here
  NAA_re <- convert_to_name(NAA_re, naa_codes, "NAA_re")
  NAA_re_region <- convert_to_name(NAA_re_region, region_codes, "NAA_re_region")
  NAA_re_season <- convert_to_name(NAA_re_season, region_codes, "NAA_re_season")
  NAA_re_pop <- convert_to_name(NAA_re_pop, region_codes, "NAA_re_pop")
  NAA_re_sex <- convert_to_name(NAA_re_sex, region_codes, "NAA_re_sex")

  # every other form has a closed form marginal variance except for 3dcond's cohort so error out here
  if(NAA_re == "3dcond" && isTRUE(input_list$data$bias_correct_pe == 2)) {
    stop("bias_correct_pe = 'all' with NAA_re = '3dcond' has no closed form marginal variance to center on, ",
         "since the cohort term is not separable. Use NAA_re = '3dmarg', whose sd is already the marginal, ",
         "or bias_correct_pe = 'rec', which leaves the state uncorrected.")
  }
  if(length(NAA_re) != 1 || !NAA_re %in% names(naa_codes))
    stop("NAA_re is '", NAA_re, "'. Valid options: ", paste(names(naa_codes), collapse = ", "))
  naa_val <- naa_codes[[NAA_re]]

  # turn off objects associated w/ original naa penalty, and make sure all densities go thorugh the dsem module
  if(NAA_re == "dsem") {
    if(naa_sigma_given && NAA_sigma_spec != "fix") stop("NAA_re = 'dsem' takes the state's density from the dsem arrows, so ln_sigmaNAA is read by nothing and cannot be estimated. Leave NAA_sigma_spec out (it is set to 'fix') or set it to 'fix'.")
    NAA_sigma_spec <- "fix"
    input_list$data$dsem_declared <- union(input_list$data$dsem_declared, "NAA")
    collect_message("NAA_re = 'dsem': the numbers at age state's density comes from Setup_Mod_DSEM, and ln_sigmaNAA stays at its start.")
  }

  # the array always exists so the objective can index it unconditionally; n_est_naa_re says whether
  # any of it is estimated. the cold start is an equilibrium decay from R0, overridden by a seed
  M_bar <- mean(exp(as.vector(input_list$par$ln_M)))
  ln_R0 <- if(is.null(input_list$par$ln_global_R0)) 5 else as.vector(input_list$par$ln_global_R0)[1]
  eq_naa <- ln_R0 - log(n_regions) - log(n_sexes) - M_bar * (seq_len(n_ages) - 1)
  eq_naa[n_ages] <- eq_naa[n_ages] - log(1 - exp(-M_bar)) # plus group at equilibrium
  if(!all(is.finite(eq_naa))) eq_naa <- rep(5, n_ages)

  # a state reaching the terminal year runs on over the n_proj_yrs_devs projection years. the estimation model makes no
  # prediction there, so those cells hold the innovation itself rather than log numbers, and start at zero
  n_proj_devs <- if(is.null(input_list$data$n_proj_yrs_devs)) 0 else input_list$data$n_proj_yrs_devs
  state_end <- if(is.null(NAA_re_years)) years[n_yrs] else max(NAA_re_years)
  n_ext <- if(!NAA_re %in% c("none", "dsem") && state_end == years[n_yrs]) n_proj_devs else 0
  ln_naa_start <- array(0, dim = c(n_pop, n_regions, n_yrs + n_ext, n_seas, n_ages, n_sexes))
  ln_naa_start[,,seq_len(n_yrs),,,] <- rep(eq_naa, each = n_pop * n_regions * n_yrs * n_seas)
  if(n_ext > 0 && isTRUE(dim(starting_values$ln_NAA)[3] == n_yrs)) {
    ln_naa_start[,,seq_len(n_yrs),,,] <- starting_values$ln_NAA # a seed over the fitted years alone leaves the projected cells at zero
    starting_values$ln_NAA <- NULL
  }
  input_list$par$ln_NAA <- use_starting_value(ln_naa_start, starting_values, "ln_NAA")

  # map all of this stuff off if no process error
  if(NAA_re == "none") {
    input_list$map$ln_NAA <- factor(rep(NA, length(input_list$par$ln_NAA)))
    input_list$data$map_ln_NAA <- array(NA, dim = dim(input_list$par$ln_NAA)) # no state, so nothing is penalized
    input_list$par$ln_sigmaNAA <- array(log(0.3), dim = c(1, 1, 1, 1, 1, 1))
    input_list$map$ln_sigmaNAA <- factor(NA)
    input_list$data$NAA_re <- 0
    input_list$data$n_est_naa_re <- 0
    input_list$data$naa_re_ages <- integer(0)
    input_list$data$naa_re_yrs <- integer(0)
    input_list$data$naa_re_seas <- integer(0)
    input_list$data$naa_re_where <- base::matrix(1, n_pop, n_regions)
    input_list$data$naa_sigma_blocks <- array(1, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes))
    input_list$par$NAA_pe_pars <- array(0, dim = c(n_pop, n_regions, 3, n_sexes))
    input_list$map$NAA_pe_pars <- factor(rep(NA, length(input_list$par$NAA_pe_pars)))
    input_list$data$NAA_re_region <- 0
    input_list$par$NAA_region_corr_pars <- array(0, dim = c(n_pop, max(1, n_regions * (n_regions - 1) / 2), n_sexes))
    input_list$map$NAA_region_corr_pars <- factor(rep(NA, length(input_list$par$NAA_region_corr_pars)))
    input_list$data$NAA_re_season <- 0
    input_list$par$NAA_season_corr_pars <- array(0, dim = c(n_pop, max(1, n_seas * (n_seas - 1) / 2), n_sexes))
    input_list$map$NAA_season_corr_pars <- factor(rep(NA, length(input_list$par$NAA_season_corr_pars)))
    input_list$data$NAA_re_pop <- 0
    input_list$data$NAA_re_sex <- 0
    input_list$par$NAA_pop_corr_pars <- rep(0, max(1, n_pop * (n_pop - 1) / 2))
    input_list$map$NAA_pop_corr_pars <- factor(rep(NA, length(input_list$par$NAA_pop_corr_pars)))
    input_list$par$NAA_sex_corr_pars <- rep(0, max(1, n_sexes * (n_sexes - 1) / 2))
    input_list$map$NAA_sex_corr_pars <- factor(rep(NA, length(input_list$par$NAA_sex_corr_pars)))
    return(input_list)
  }

  # Ages and years the state runs over
  age_use <- if(is.null(NAA_re_ages)) ages[-1] else NAA_re_ages
  yr_use <- if(is.null(NAA_re_years)) years[-1] else NAA_re_years
  if(!all(age_use %in% ages))
    stop("NAA_re_ages has ages the model does not have: ", paste(setdiff(age_use, ages), collapse = ", "),
         ". Model ages run ", ages[1], " to ", ages[n_ages],
         ", and NAA_re_ages is read as ages, not as indices into them.")
  if(!all(yr_use %in% years))
    stop("NAA_re_years has years the model does not have: ", paste(setdiff(yr_use, years), collapse = ", "),
         ". Model years run ", years[1], " to ", years[n_yrs],
         ", and NAA_re_years is read as calendar years, not as indices into them.")

  age_idx <- sort(match(age_use, ages))
  yr_idx <- sort(match(yr_use, years))

  if(any(age_idx < 2))
    stop("NAA_re_ages includes age ", ages[1], ", the first age, which is recruitment and belongs ",
         "to ln_RecDevs. The state covers ages ", ages[2], " to ", ages[n_ages], ".")
  if(any(yr_idx < 2))
    stop("NAA_re_years includes year ", years[1], ", the first year, whose ages ", ages[2],
         " and older belong to ln_InitDevs. The state covers years ", years[2], " to ", years[n_yrs], ".")
  if(length(age_idx) > 1 && !all(diff(age_idx) == 1))
    stop("NAA_re_ages must be a contiguous run of ages. The state is penalized as one rectangular ",
         "slice, so a gap would leave penalized cells the dynamics never wrote.")
  if(length(yr_idx) > 1 && !all(diff(yr_idx) == 1))
    stop("NAA_re_years must be a contiguous run of years. The state is penalized as one rectangular ",
         "slice, so a gap would leave penalized cells the dynamics never wrote.")

  # the projection years at attacthed to the state after the terminal year
  if(n_ext > 0) yr_idx <- c(yr_idx, n_yrs + seq_len(n_ext))
  if(n_proj_devs > 0 && n_ext == 0) {
    if(NAA_re == "dsem") collect_message("NAA_re = 'dsem': ln_NAA stays on the fitted years, and the dsem grid's rows past the terminal year forecast the state over the ", n_proj_devs, " projection years.")
    else collect_message("The numbers at age state stops before the terminal year, so it does not run over the ", n_proj_devs, " projection years.")
  }

  # the seasons the state runs over. season one is the year boundary, so it alone is the annual state
  seas_idx <- if(identical(NAA_re_seasons, "annual")) 1 else
              if(identical(NAA_re_seasons, "all")) seq_len(n_seas) else
              sort(unique(as.integer(NAA_re_seasons)))
  if(length(seas_idx) == 0 || anyNA(seas_idx) || !all(seas_idx %in% seq_len(n_seas)))
    stop("NAA_re_seasons is read as season indices into 1:", n_seas, ", or the strings ",
         "\"annual\" and \"all\". It was: ", paste(NAA_re_seasons, collapse = ", "))

  # the population and region cells the state runs over. a natal homing population never reaches
  # some regions, so it has no numbers there to penalize
  if(is.null(NAA_re_where)) NAA_re_where <- base::matrix(1, n_pop, n_regions)
  NAA_re_where <- base::matrix(as.integer(NAA_re_where), n_pop, n_regions)
  if(!all(NAA_re_where %in% c(0, 1)))
    stop("NAA_re_where holds values other than 0 and 1. Give a population by region matrix, 1 where ",
         "the numbers at age state runs and 0 where a population never occupies that region.")
  input_list$data$naa_re_where <- NAA_re_where

  # Map: estimate the active rectangle, hold everything else
  map_naa <- array(NA, dim = dim(input_list$par$ln_NAA))
  n_active <- n_pop * n_regions * length(yr_idx) * length(seas_idx) * length(age_idx) * n_sexes
  map_naa[,,yr_idx,seas_idx,age_idx,] <- seq_len(n_active)
  for(p in 1:n_pop) for(r in 1:n_regions) if(NAA_re_where[p,r] == 0) map_naa[p,r,,,,] <- NA
  input_list$map$ln_NAA <- factor(map_naa)
  input_list$data$map_ln_NAA <- array(as.numeric(input_list$map$ln_NAA), dim = dim(map_naa))

  # Process error standard deviations, blocked the way natural mortality is
  # each block list holds positions in its dim (ages and years by position, not value), each named once
  blk_vals <- list(
    pop = NAA_sigma_popblk_spec_vals,
    region = NAA_sigma_regionblk_spec_vals,
    year = NAA_sigma_yearblk_spec_vals,
    seas = NAA_sigma_seasblk_spec_vals,
    age = NAA_sigma_ageblk_spec_vals,
    sex = NAA_sigma_sexblk_spec_vals
  )
  blk_sizes <- c(pop = n_pop, region = n_regions, year = n_yrs, seas = n_seas, age = n_ages, sex = n_sexes) # positions in each dim
  dim_words <- c(pop = "populations", region = "regions", year = "years", seas = "seasons", age = "ages", sex = "sexes")

  for(dim_name in names(blk_vals)) {

    arg_name <- paste0("NAA_sigma_", dim_name, "blk_spec") # as the user wrote it
    n_dim <- blk_sizes[[dim_name]]
    all_idx <- unlist(blk_vals[[dim_name]]) # every position named in some block

    # ages and years are shown with their values, since the blocks name them by position
    idx_label <- as.character(seq_len(n_dim))
    if(dim_name == "age") idx_label <- paste0(idx_label, " (age ", ages, ")")
    if(dim_name == "year") idx_label <- paste0(idx_label, " (", years, ")")

    # a position the dim does not have
    bad_idx <- unique(all_idx[is.na(all_idx) | !all_idx %in% seq_len(n_dim)])
    if(length(bad_idx) > 0)
      stop(arg_name, " names ", if(length(bad_idx) > 1) "positions " else "position ",
           paste(bad_idx, collapse = ", "), ", but the model has ", n_dim, " ", dim_words[[dim_name]],
           ". Blocks hold positions 1 to ", n_dim, " in the model's ", dim_words[[dim_name]], ", not the ",
           dim_words[[dim_name]], " themselves.")

    # a position no block covers. the first age and first year have no state, but still need a block
    missing_idx <- setdiff(seq_len(n_dim), all_idx)
    if(length(missing_idx) > 0) {
      first_tip <- ""
      if(dim_name == "age" && 1 %in% missing_idx && n_dim > 2)
        first_tip <- paste0(" The first age is recruitment, so the state never reads its block. Put it with the ",
                            "second age, e.g. list(1:2, 3:", n_dim, "), or c(list(1:2), as.list(3:", n_dim,
                            ")) for one block per age.")
      if(dim_name == "year" && 1 %in% missing_idx && n_dim > 2)
        first_tip <- paste0(" The first year's numbers come from ln_InitDevs, so the state never reads its block. ",
                            "Put it with the second year, e.g. list(1:2, 3:", n_dim, ").")
      stop(arg_name, " leaves ", if(length(missing_idx) > 1) "positions " else "position ",
           paste(idx_label[missing_idx], collapse = ", "), " out of every block. The blocks must cover all ",
           n_dim, " ", dim_words[[dim_name]], ", including any the state does not run over.", first_tip)
    }

    # a position in two blocks, where the later block would silently take it
    dup_idx <- unique(all_idx[duplicated(all_idx)])
    if(length(dup_idx) > 0)
      stop(arg_name, " puts ", if(length(dup_idx) > 1) "positions " else "position ",
           paste(idx_label[dup_idx], collapse = ", "), " in more than one block. ",
           "Each position belongs to exactly one block.")

  } # end dim_name loop

  # each cell reads ln_sigmaNAA at its block's position. it is stored population block fastest, so
  # ln_sigmaNAA[popblk, regionblk, yearblk, seasblk, ageblk, sexblk] is the sd for that block
  sigma_blocks <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes))
  blk_pos <- array(seq_len(prod(lengths(blk_vals))), dim = unname(lengths(blk_vals))) # position of each block in ln_sigmaNAA
  blk_index <- arrayInd(seq_along(blk_pos), dim(blk_pos)) # which block of each dim sits at each position
  colnames(blk_index) <- names(blk_vals)
  for(popblk in seq_along(NAA_sigma_popblk_spec_vals)) {
    map_p <- NAA_sigma_popblk_spec_vals[[popblk]]
    for(regionblk in seq_along(NAA_sigma_regionblk_spec_vals)) {
      map_r <- NAA_sigma_regionblk_spec_vals[[regionblk]]
      for(yearblk in seq_along(NAA_sigma_yearblk_spec_vals)) {
        map_y <- NAA_sigma_yearblk_spec_vals[[yearblk]]
        for(seasblk in seq_along(NAA_sigma_seasblk_spec_vals)) {
          map_k <- NAA_sigma_seasblk_spec_vals[[seasblk]]
          for(ageblk in seq_along(NAA_sigma_ageblk_spec_vals)) {
            map_a <- NAA_sigma_ageblk_spec_vals[[ageblk]]
            for(sexblk in seq_along(NAA_sigma_sexblk_spec_vals)) {
              map_s <- NAA_sigma_sexblk_spec_vals[[sexblk]]
              sigma_blocks[map_p, map_r, map_y, map_k, map_a, map_s] <- blk_pos[popblk, regionblk, yearblk, seasblk, ageblk, sexblk]
            } # end sexblk loop
          } # end ageblk loop
        } # end seasblk loop
      } # end yearblk loop
    } # end regionblk loop
  } # end popblk loop

  # the projection years take the terminal year's blocks
  if(n_ext > 0) {
    sigma_blocks_ext <- array(0, dim = c(n_pop, n_regions, n_yrs + n_ext, n_seas, n_ages, n_sexes))
    sigma_blocks_ext[,,seq_len(n_yrs),,,] <- sigma_blocks
    for(k in seq_len(n_ext)) sigma_blocks_ext[,,n_yrs + k,,,] <- sigma_blocks[,,n_yrs,,,]
    sigma_blocks <- sigma_blocks_ext
  }

  input_list$par$ln_sigmaNAA <- array(log(0.3), dim = c(length(NAA_sigma_popblk_spec_vals),
                                                        length(NAA_sigma_regionblk_spec_vals),
                                                        length(NAA_sigma_yearblk_spec_vals),
                                                        length(NAA_sigma_seasblk_spec_vals),
                                                        length(NAA_sigma_ageblk_spec_vals),
                                                        length(NAA_sigma_sexblk_spec_vals)))

  # checking valid options
  if(!NAA_sigma_spec %in% c("est", "fix"))
    stop("NAA_sigma_spec is '", NAA_sigma_spec, "'. Valid options: est, fix")
  if(NAA_sigma_spec == "est") input_list$map$ln_sigmaNAA <- factor(seq_along(input_list$par$ln_sigmaNAA))
  if(NAA_sigma_spec == "fix") input_list$map$ln_sigmaNAA <- factor(rep(NA, length(input_list$par$ln_sigmaNAA)))

  # a block with no state cell in it adds nothing to the likelihood, so keep it at its start rather than estimate it
  read_blks <- unique(sigma_blocks[!is.na(map_naa)]) # blocks of the cells the penalty reads
  unread_blks <- setdiff(seq_len(nrow(blk_index)), read_blks)
  if(NAA_sigma_spec == "est" && length(unread_blks) > 0) {

    map_sigma <- seq_along(input_list$par$ln_sigmaNAA)
    map_sigma[unread_blks] <- NA
    input_list$map$ln_sigmaNAA <- factor(map_sigma)

    # name each block by the dims that are blocked, e.g. "age block 1"
    blk_words <- c(pop = "population", region = "region", year = "year", seas = "season", age = "age", sex = "sex")
    blocked_dims <- names(blk_vals)[lengths(blk_vals) > 1]
    blk_desc <- character(length(unread_blks))
    for(i in seq_along(unread_blks)) {
      blk_desc[i] <- paste(paste(blk_words[blocked_dims], "block", blk_index[unread_blks[i], blocked_dims]), collapse = ", ")
      if(length(blocked_dims) == 0) blk_desc[i] <- "the one block" # nothing blocked, so no dim to name it by
    } # end i loop
    collect_message("ln_sigmaNAA for ", paste(blk_desc, collapse = "; "), " covers no cell the state runs over, ",
                    "so it is kept at its starting value rather than estimated.")

  } # end if unread blocks

  if(naa_val > 1 && (length(NAA_sigma_yearblk_spec_vals) > 1 || length(NAA_sigma_ageblk_spec_vals) > 1)) {
    stop("NAA_re = \"", NAA_re, "\" is a correlated structure over the age and year grid, but the ",
         "process error standard deviation is blocked over ", length(NAA_sigma_yearblk_spec_vals),
         " year and ", length(NAA_sigma_ageblk_spec_vals), " age blocks. A separable or Markov ",
         "correlation has one standard deviation per population, region and sex. Hold ",
         "NAA_sigma_yearblk_spec and NAA_sigma_ageblk_spec at \"constant\", or use NAA_re = \"iid\", ",
         "which is the only form a cell-varying standard deviation is defined for.")
  }

  # Correlation parameters, read as age, year and cohort
  input_list$par$NAA_pe_pars <- array(0, dim = c(n_pop, n_regions, 3, n_sexes))
  input_list$par$NAA_pe_pars <- use_starting_value(input_list$par$NAA_pe_pars, starting_values, "NAA_pe_pars")
  # which of the three slots (age, year, cohort) a form reads; the rest stay at zero and mapped off

  # NAA_pe_pars generally three slots, read as age, year and cohort.
  # 1 iid has no slots so mapp al off, 2 1dar1_a age, 3 1dar1_y year, 4 2dar1 both, 5 3dcond and 6 3dmarg all three.
  pe_slots <- list(`1` = integer(0), `2` = 1, `3` = 2, `4` = c(1, 2), `5` = 1:3, `6` = 1:3)[[as.character(naa_val)]] # pe slot map
  # sharing over population, region and sex. collapsing a dim to index one keys every cell on it to
  # the same parameter, then renumbers in column-major order so "est_all" gives a plain sequence
  valid_pe_spec <- c("est_all", "est_shared_p", "est_shared_r", "est_shared_s", "est_shared_p_r",
                     "est_shared_p_s", "est_shared_r_s", "est_shared_p_r_s", "fix")
  if(length(NAA_pe_spec) != 1 || !NAA_pe_spec %in% valid_pe_spec)
    stop("NAA_pe_spec is '", NAA_pe_spec, "'. Valid options: ", paste(valid_pe_spec, collapse = ", "))

  share_p <- NAA_pe_spec %in% c("est_shared_p", "est_shared_p_r", "est_shared_p_s", "est_shared_p_r_s")
  share_r <- NAA_pe_spec %in% c("est_shared_r", "est_shared_p_r", "est_shared_r_s", "est_shared_p_r_s")
  share_s <- NAA_pe_spec %in% c("est_shared_s", "est_shared_p_s", "est_shared_r_s", "est_shared_p_r_s")

  map_pe <- array(NA, dim = dim(input_list$par$NAA_pe_pars))
  if(length(pe_slots) && NAA_pe_spec != "fix") {
    key <- array(NA, dim = dim(map_pe))
    for(p in 1:n_pop) {
      for(r in 1:n_regions) {
        for(k in pe_slots) {
          for(s in 1:n_sexes) {
            key[p,r,k,s] <- paste(if(share_p) 1 else p, if(share_r) 1 else r,
                                  k, if(share_s) 1 else s, sep = "-")
          } # end s loop
        } # end k loop
      } # end r loop
    } # end p loop
    map_pe[] <- match(key, unique(key[!is.na(key)])) # dense, in the array's own order
  }
  input_list$map$NAA_pe_pars <- factor(map_pe)

  # Correlation across regions
  if(length(NAA_re_region) != 1 || !NAA_re_region %in% names(region_codes))
    stop("NAA_re_region is '", NAA_re_region, "'. Valid options: ", paste(names(region_codes), collapse = ", "))
  region_val <- region_codes[[NAA_re_region]]

  if(region_val > 0 && n_regions == 1)
    stop("NAA_re_region = \"", NAA_re_region, "\" needs more than one region, but the model has one. ",
         "There is nothing for a cross-region correlation to describe; leave it at \"iid\".")

  n_pairs <- max(1, n_regions * (n_regions - 1) / 2)
  input_list$par$NAA_region_corr_pars <- array(0, dim = c(n_pop, n_pairs, n_sexes))
  input_list$par$NAA_region_corr_pars <- use_starting_value(input_list$par$NAA_region_corr_pars,
                                                            starting_values, "NAA_region_corr_pars")

  # The correlation sits over population and sex, so "est_shared_p_s" gives one correlation matrix for the whole
  # model and "est_all" a free one per population and sex.
  valid_spec <- c("est_all", "est_shared_p", "est_shared_s", "est_shared_p_s", "fix")
  if(length(NAA_re_region_spec) != 1 || !NAA_re_region_spec %in% valid_spec)
    stop("NAA_re_region_spec is '", NAA_re_region_spec, "'. Valid options: ",
         paste(valid_spec, collapse = ", "))

  map_rc <- array(NA, dim = c(n_pop, n_pairs, n_sexes))
  if(region_val > 0 && NAA_re_region_spec != "fix") {

    # fig out which cell shsould have same label
    pop_level <- if(NAA_re_region_spec %in% c("est_shared_p", "est_shared_p_s")) rep(1, n_pop) else seq_len(n_pop)
    sex_level <- if(NAA_re_region_spec %in% c("est_shared_s", "est_shared_p_s")) rep(1, n_sexes) else seq_len(n_sexes)

    label <- array(NA, dim = dim(map_rc))
    for(p1 in 1:n_pop) {
      for(k in 1:n_pairs) {
        for(s1 in 1:n_sexes) {
          label[p1,k,s1] <- paste(pop_level[p1], k, sex_level[s1], sep = "-")
        } # end s1 loop
      } # end k loop
    } # end p1 loop

    map_rc[] <- as.integer(factor(label)) # cells sharing a label share a parameter

  }
  input_list$map$NAA_region_corr_pars <- factor(map_rc)
  input_list$data$NAA_re_region <- region_val

  # Correlation across the active seasons, sitting over population and sex as the region one does
  if(length(NAA_re_season) != 1 || !NAA_re_season %in% names(region_codes))
    stop("NAA_re_season is '", NAA_re_season, "'. Valid options: ", paste(names(region_codes), collapse = ", "))
  season_val <- region_codes[[NAA_re_season]]

  n_seas_re <- length(seas_idx)
  if(season_val > 0 && n_seas_re == 1)
    stop("NAA_re_season = \"", NAA_re_season, "\" needs more than one active season, but the state ",
         "runs over ", n_seas_re, ". Widen NAA_re_seasons, or leave NAA_re_season at \"iid\".")

  # the season dim is handled outside the age and year density, so its standard deviation may vary
  # by season. only a correlation across seasons needs a single scale
  if(season_val > 0 && length(NAA_sigma_seasblk_spec_vals) > 1)
    stop("NAA_re_season = \"", NAA_re_season, "\" correlates the season dim, but the process ",
         "error standard deviation is blocked over ", length(NAA_sigma_seasblk_spec_vals),
         " season blocks. A correlation has one standard deviation across the dim it spans. ",
         "Hold NAA_sigma_seasblk_spec at \"constant\", or leave NAA_re_season at \"iid\".")

  n_seas_pairs <- max(1, n_seas_re * (n_seas_re - 1) / 2)
  input_list$par$NAA_season_corr_pars <- array(0, dim = c(n_pop, n_seas_pairs, n_sexes))
  input_list$par$NAA_season_corr_pars <- use_starting_value(input_list$par$NAA_season_corr_pars,
                                                            starting_values, "NAA_season_corr_pars")

  if(length(NAA_re_season_spec) != 1 || !NAA_re_season_spec %in% valid_spec)
    stop("NAA_re_season_spec is '", NAA_re_season_spec, "'. Valid options: ",
         paste(valid_spec, collapse = ", "))

  map_kc <- array(NA, dim = c(n_pop, n_seas_pairs, n_sexes))
  if(season_val > 0 && NAA_re_season_spec != "fix") {

    # fig out which cells should have same label
    pop_level <- if(NAA_re_season_spec %in% c("est_shared_p", "est_shared_p_s")) rep(1, n_pop) else seq_len(n_pop)
    sex_level <- if(NAA_re_season_spec %in% c("est_shared_s", "est_shared_p_s")) rep(1, n_sexes) else seq_len(n_sexes)

    label <- array(NA, dim = dim(map_kc))
    for(p1 in 1:n_pop) {
      for(k in 1:n_seas_pairs) {
        for(s1 in 1:n_sexes) {
          label[p1,k,s1] <- paste(pop_level[p1], k, sex_level[s1], sep = "-")
        } # end s1 loop
      } # end k loop
    } # end p1 loop

    map_kc[] <- as.integer(factor(label)) # cells sharing a label share a parameter

  }
  input_list$map$NAA_season_corr_pars <- factor(map_kc)
  input_list$data$NAA_re_season <- season_val

  # Population correlation
  if(length(NAA_re_pop) != 1 || !NAA_re_pop %in% names(region_codes))
    stop("NAA_re_pop is '", NAA_re_pop, "'. Valid options: ", paste(names(region_codes), collapse = ", "))
  pop_val <- region_codes[[NAA_re_pop]]
  if(pop_val > 0 && n_pop == 1)
    stop("NAA_re_pop = \"", NAA_re_pop, "\" needs more than one population, but the model has one. ",
         "There is nothing for the correlation to describe; leave it at \"iid\".")

  input_list$par$NAA_pop_corr_pars <- rep(0, max(1, n_pop * (n_pop - 1) / 2))
  input_list$par$NAA_pop_corr_pars <- use_starting_value(input_list$par$NAA_pop_corr_pars, starting_values, "NAA_pop_corr_pars")
  input_list$map$NAA_pop_corr_pars <- factor(if(pop_val > 0) seq_along(input_list$par$NAA_pop_corr_pars)
                                             else rep(NA, length(input_list$par$NAA_pop_corr_pars)))
  input_list$data$NAA_re_pop <- pop_val

  # Sex correlation
  if(length(NAA_re_sex) != 1 || !NAA_re_sex %in% names(region_codes))
    stop("NAA_re_sex is '", NAA_re_sex, "'. Valid options: ", paste(names(region_codes), collapse = ", "))
  sex_val <- region_codes[[NAA_re_sex]]
  if(sex_val > 0 && n_sexes == 1)
    stop("NAA_re_sex = \"", NAA_re_sex, "\" needs more than one sex, but the model has one. ",
         "There is nothing for the correlation to describe; leave it at \"iid\".")

  input_list$par$NAA_sex_corr_pars <- rep(0, max(1, n_sexes * (n_sexes - 1) / 2))
  input_list$par$NAA_sex_corr_pars <- use_starting_value(input_list$par$NAA_sex_corr_pars, starting_values, "NAA_sex_corr_pars")
  input_list$map$NAA_sex_corr_pars <- factor(if(sex_val > 0) seq_along(input_list$par$NAA_sex_corr_pars)
                                             else rep(NA, length(input_list$par$NAA_sex_corr_pars)))
  input_list$data$NAA_re_sex <- sex_val

  input_list$data$NAA_re <- naa_val
  input_list$data$n_est_naa_re <- n_active
  input_list$data$naa_re_ages <- age_idx
  input_list$data$naa_re_yrs <- yr_idx
  input_list$data$naa_re_seas <- seas_idx
  input_list$data$naa_sigma_blocks <- sigma_blocks

  collect_message("State-space numbers at age: ", NAA_re, " innovations over ",
                  length(yr_idx) - n_ext, " years", if(n_ext > 0) paste0(" plus ", n_ext, " projection years"),
                  ", ", n_seas_re, " of ", n_seas, " seasons and ",
                  length(age_idx), " ages (", n_active, " states), season correlation ",
                  NAA_re_season, ", process error ", NAA_sigma_spec)

  input_list
}
