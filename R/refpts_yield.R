# Stage 3 of 3: post fit
#
# Yield that the MSY reference points maximize, the landed catch at equilibrium. Every Fmsy solver in
# refpts_msy.R reads it from here.

#' Landed catch at equilibrium under one trial fishing mortality
#'
#' Follows the equilibrium recruits of each sex through every age and season with the catch
#' equation of the model, and adds up what is landed at the weights of each fishery fleet.
#' This is the yield that MSY maximizes, and the catch that a projection at \eqn{F_{MSY}}
#' settles at. Selectivity, retention, natural mortality, movement and fishery weights are
#' averaged over \code{avg_yrs}.
#'
#' @param Fmsy Trial fishing mortality, one value or one by region.
#' @param landings_inputs Named list of:
#'   \itemize{
#'     \item \code{regions}: Regions that fish move among. With one region there is no
#'       movement.
#'     \item \code{avg_yrs}: Years averaged over.
#'     \item \code{F_split}, \code{dmr}: Proportion of each region's F by season and fleet, and
#'       discard mortality \code{[n_regions x n_seas x n_fish_fleets]}.
#'     \item \code{sex_ratio_f}: Female sex ratio at recruitment \code{[n_pop x n_regions]}.
#'       With one sex, every recruit is counted.
#'     \item \code{rec_seas_prop}: Proportion of recruits by season \code{[n_pop x n_seas]}.
#'     \item \code{rec_settle_frac}: Fraction of each season elapsed when its recruits settle
#'       \code{[n_pop x n_seas]}, or \code{NULL} for the start of the season.
#'     \item \code{is_discard_fleet}: Indicator for fleets left out of the yield
#'       \code{[n_fish_fleets]}.
#'     \item \code{fish_sel}, \code{ret_sel}, \code{natmort}, \code{WAA_fish},
#'       \code{Movement}, \code{Mrate}: Model arrays, with every year and sex.
#'     \item \code{move_steps}: Seasons split into steps, with the rates of each step for
#'       every year, or \code{NULL} for none.
#'     \item \code{do_recruits_move}, \code{move_timing}, \code{expm_nsub}, \code{seasdur}:
#'       Model settings.
#'   }
#' @param recruits Equilibrium recruits of both sexes, where they settle
#'   \code{[n_pop x n_regions]}.
#' @return Landed catch in weight, by population and the region it is caught in
#'   \code{[n_pop x n_regions]}.
#' @keywords internal
#' @noRd
get_equilibrium_landings <- function(Fmsy,
                                     landings_inputs,
                                     recruits) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  RTMB::getAll(landings_inputs, warn = FALSE)

  # get dimensions
  n_pop = dim(fish_sel)[1]
  n_regions = length(regions) # only the regions fish move among
  n_seas = dim(fish_sel)[4]
  n_ages = dim(fish_sel)[5]
  n_sexes = dim(fish_sel)[6]
  n_fish_fleets = dim(fish_sel)[7]

  # proportion of recruits in each sex
  sex_prop = array(1, dim = c(n_pop, n_regions, n_sexes)) # one sex has every recruit
  if(n_sexes == 2) {
    sex_prop[,,1] = sex_ratio_f[,regions] # females
    sex_prop[,,2] = 1 - sex_ratio_f[,regions] # males
  }

  # F split and discard mortality in these regions
  F_split = array(F_split[regions,,], dim = c(n_regions, n_seas, n_fish_fleets))
  dmr = array(dmr[regions,,], dim = c(n_regions, n_seas, n_fish_fleets))

  # average demographics over the last years, for every sex
  fish_sel = avg_over_years(x = fish_sel[,regions,,,,,,drop = FALSE], yr_dim = 3, yrs = avg_yrs) # total selectivity
  ret_sel = avg_over_years(x = ret_sel[,regions,,,,,,drop = FALSE], yr_dim = 3, yrs = avg_yrs) # retention
  WAA_fish = avg_over_years(x = WAA_fish[,regions,,,,,,drop = FALSE], yr_dim = 3, yrs = avg_yrs) # fishery weight at age
  natmort = avg_over_years(x = natmort[,regions,,,,,drop = FALSE], yr_dim = 3, yrs = avg_yrs) # natural mortality

  # remove the year dimension
  dim(fish_sel) = dim(ret_sel) = dim(WAA_fish) = c(n_pop, n_regions, n_seas, n_ages, n_sexes, n_fish_fleets)
  dim(natmort) = c(n_pop, n_regions, n_seas, n_ages, n_sexes)

  # weights are only needed where a fleet fishes
  for(r in 1:n_regions) {
    for(seas in 1:n_seas) {
      for(f in 1:n_fish_fleets) {
        if(ad_value(F_split[r,seas,f]) == 0) WAA_fish[,r,seas,,,f] = 0
      } # end f loop
    } # end seas loop
  } # end r loop
  if(anyNA(ad_value(WAA_fish))) stop("WAA_fish has missing values in the last years, which MSY weighs the catch with. Fill them in, for example with the last year that has values.", call. = FALSE)

  # the steps, each season one step unless it is split (move_steps, laid out like Mrate)
  if(is.null(move_steps)) move_steps = list(seas = 1:n_seas, len = rep(1, n_seas), Mrate = Mrate)
  n_steps = length(move_steps$len)

  # average movement over the last years
  if(n_regions == 1) { # no movement with one region
    move_timing = 0
    do_recruits_move = 0
    Movement = array(1, dim = c(n_pop, n_regions, n_regions, n_seas, n_ages, n_sexes))
  } else {
    Movement = avg_over_years(x = Movement, yr_dim = 4, yrs = avg_yrs)
    dim(Movement) = c(n_pop, n_regions, n_regions, n_seas, n_ages, n_sexes)
  }

  # average movement rates, only used when movement is continuous
  if(move_timing == 2) Mrate = avg_over_years(x = move_steps$Mrate, yr_dim = 4, yrs = avg_yrs)
  else Mrate = array(0, dim = c(n_pop, n_regions, n_regions, n_steps, n_ages, n_sexes))
  dim(Mrate) = c(n_pop, n_regions, n_regions, n_steps, n_ages, n_sexes)

  # set up containers
  landings = array(0, dim = c(n_pop, n_regions)) # landed catch in weight, by region caught

  for(p in 1:n_pop) {
    for(s in 1:n_sexes) {

      tmp_NAA = rep(0, n_regions) # numbers by region, followed from recruitment through the plus group

      for(a in 1:n_ages) {

        # get mortality
        Z_seas = array(0, dim = c(n_regions, n_seas)) # total mortality
        landed_F_WAA = array(0, dim = c(n_regions, n_seas)) # landed F times fishery weight, summed across fleets

        for(seas in 1:n_seas) {
          Z_seas[,seas] = natmort[p,,seas,a,s] * seasdur[seas] # natural mortality
          for(f in 1:n_fish_fleets) {
            tot_F = Fmsy * F_split[,seas,f] * fish_sel[p,,seas,a,s,f] # retained and discarded
            ret_F = tot_F * ret_sel[p,,seas,a,s,f] # retained F
            disc_F = (tot_F - ret_F) * dmr[,seas,f] # dead discard F
            Z_seas[,seas] = Z_seas[,seas] + ret_F + disc_F
            if(is_discard_fleet[f] == 0) landed_F_WAA[,seas] = landed_F_WAA[,seas] + ret_F * WAA_fish[p,,seas,a,s,f]
          } # end f loop
        } # end seas loop

        # get movement for this age
        if(do_recruits_move == 1 || a > 1) {
          tmp_move = array(Movement[p,,,,a,s], dim = c(n_regions, n_regions, n_seas))
          tmp_rate = array(Mrate[p,,,,a,s], dim = c(n_regions, n_regions, n_steps))
        } else { # recruits stay where they settle
          tmp_move = array(diag(1, n_regions), dim = c(n_regions, n_regions, n_seas))
          tmp_rate = array(0, dim = c(n_regions, n_regions, n_steps))
        }

        # plus group, fish that reach it this year and those already in it
        if(a == n_ages) {
          T_plus = diag(1, n_regions) # annual survival and movement, from region (rows) to region (columns)
          for(seas in 1:n_seas) {
            step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)
            T_plus = T_plus %*% build_seas_operator(Move = array(tmp_move[,,seas], dim = c(n_regions, n_regions)),
                                                    Z = Z_seas[,seas],
                                                    Q = tmp_rate[,,step_idx],
                                                    dur = seasdur[seas],
                                                    move_timing = move_timing,
                                                    expm_nsub = expm_nsub,
                                                    len = move_steps$len[step_idx])
          } # end seas loop
          tmp_NAA = as.vector(solve(diag(1, n_regions) - t(T_plus), tmp_NAA))
        }

        for(seas in 1:n_seas) {

          step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)
          tmp_move_seas = array(tmp_move[,,seas], dim = c(n_regions, n_regions))

          # add in seasonal recruits
          if(a == 1) {
            settle_scale = get_settle_scale(natmort_rec = natmort[p,,seas,a,s], seasdur = seasdur[seas], rec_settle_frac = rec_settle_frac[p,seas])
            tmp_NAA = tmp_NAA + recruits[p,] * sex_prop[p,,s] * rec_seas_prop[p,seas] * settle_scale
          }

          # landed catch in weight, taken where the fish are during the season per move_timing
          landings[p,] = landings[p,] + catch_at_age(N = tmp_NAA,
                                                     Move = tmp_move_seas,
                                                     Z = Z_seas[,seas],
                                                     Q = tmp_rate[,,step_idx],
                                                     dur = seasdur[seas],
                                                     F_landed = landed_F_WAA[,seas],
                                                     move_timing = move_timing,
                                                     expm_nsub = expm_nsub,
                                                     len = move_steps$len[step_idx])

          # movement and mortality, and ageing after the last season
          tmp_NAA = advance_seas(N = tmp_NAA,
                                 Move = tmp_move_seas,
                                 Z = Z_seas[,seas],
                                 Q = tmp_rate[,,step_idx],
                                 dur = seasdur[seas],
                                 move_timing = move_timing,
                                 expm_nsub = expm_nsub,
                                 len = move_steps$len[step_idx])

        } # end seas loop
      } # end a loop
    } # end s loop
  } # end p loop

  return(landings)

} # end function
