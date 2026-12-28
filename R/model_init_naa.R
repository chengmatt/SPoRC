# Stage 2 of 3: objective function
#
# Initial numbers at age, from the equilibrium age structure the model starts from, and how the
# plus group is closed when there is movement.

#' Initial numbers at age
#'
#' Numbers at age in the first model year, by population, region, age and sex, at the
#' equilibrium given by constant recruitment, mortality and movement. \code{init_age_strc}
#' sets how this equilibrium is solved, and \code{ln_InitDevs} then deviates each age from
#' it.
#'
#' @param init_age_strc How the initial age structure is solved:
#'   \itemize{
#'     \item \code{"iterative"} (\code{0}): The annual cycle is run \code{init_iter} times
#'     \item \code{"scalar_no_move"} (\code{1}): Scalar geometric series, with no movement
#'       at any age
#'     \item \code{"matrix"} (\code{2}): Matrix geometric series, with movement at every
#'       age
#'     \item \code{"scalar_plus_only"} (\code{3}): Movement below the plus group, and a
#'       scalar series for the plus group
#'     \item \code{"free"} (\code{4}): No equilibrium. Ages 2 and older are
#'       \code{exp(ln_InitDevs)}, split by sex ratio
#'   }
#' @param init_iter Number of annual cycles run when \code{init_age_strc = 0}.
#' @param n_regions,n_pop,n_sexes,n_ages,n_seas,n_fish_fleets Model dimensions
#'   (\code{n_ages} includes the plus group).
#' @param seasdur Season durations, as fractions of a year \code{[n_seas]}.
#' @param rec_seas_prop Proportion of annual recruitment entering in each season
#'   \code{[n_pop x n_seas]}.
#' @param natmort Natural mortality as a rate per year within each season
#'   \code{[n_pop x n_regions x n_seas x n_ages x n_sexes]}.
#' @param natmort_annual Annual natural mortality, the sum over seasons weighted by
#'   duration \code{[n_pop x n_regions x n_ages x n_sexes]}, used by the steps that
#'   advance a whole year at once (default = that sum from \code{natmort}).
#' @param init_F Fully selected fishing mortality during initialization
#'   \code{[n_regions x n_seas x n_fish_fleets]}. Zero gives an unfished population.
#' @param dmr Discard mortality rate during initialization
#'   \code{[n_regions x n_seas x n_fish_fleets]}.
#' @param fish_sel,ret_sel Total fishery selectivity at age and the proportion of those
#'   fish retained \code{[n_pop x n_regions x n_seas x n_ages x n_sexes x n_fish_fleets]}.
#' @param R0_r Unfished recruitment in each region \code{[n_pop x n_regions]}.
#' @param sexratio Proportion of recruits by sex \code{[n_pop x n_regions x n_sexes]}.
#' @param Movement Seasonal movement
#'   \code{[n_pop x n_regions (from) x n_regions (to) x n_seas x n_ages x n_sexes]}.
#' @param do_recruits_move Whether recruits move in their first year: \code{0} = no (they
#'   stay in their region), \code{1} = yes (they move with every other age).
#' @param ln_InitDevs Log deviations for ages 2 and older
#'   \code{[n_pop x n_regions x (n_ages - 1) x n_sexes]}. A 3D array without the sex
#'   dimension is shared across sexes. Under \code{init_age_strc = 4} these are the
#'   numbers themselves rather than deviations from an equilibrium.
#' @param Mrate Instantaneous movement rates, with the same dimensions as \code{Movement}
#'   (default = \code{NULL}). Required under \code{move_timing = 2}.
#' @param move_steps The steps in the first year, with each one's season (\code{seas}), share of its season (\code{len})
#'   and rates (\code{Mrate}, laid out as \code{Mrate} with the steps in place of the seasons) (default =
#'   \code{NULL}, each season one step at \code{Mrate}).
#' @param move_timing Order of movement and mortality within a season
#'   (default = \code{0}): \code{0} = movement then mortality, \code{1} = mortality then
#'   movement, \code{2} = both at once. See \code{\link{build_seas_operator}}.
#' @param expm_nsub How the matrix exponential is computed under \code{move_timing = 2}
#'   (default = \code{0}): \code{0} uses \code{Matrix::expm}, and \eqn{n \ge 1} uses the
#'   implicit backward Euler form. See \code{\link{mat_exp}}.
#' @param rec_settle_frac Fraction of each season elapsed when its recruits settle
#'   \code{[n_pop x n_seas]} (default = \code{NULL}, the start of the season). See
#'   \code{\link{get_settle_scale}}.
#'
#' @return Initial numbers at age \code{[n_pop x n_regions x n_ages x n_sexes]}.
#'
#' @keywords internal
Get_Init_NAA <- function(
  init_age_strc,
  init_iter,
  n_regions,
  n_pop,
  n_sexes,
  n_ages,
  n_seas,
  n_fish_fleets,
  seasdur,
  rec_seas_prop,
  natmort,
  natmort_annual = collapse_natmort_annual(natmort, seasdur, seas_dim = 3),
  init_F,
  dmr,
  fish_sel,
  ret_sel,
  R0_r,
  sexratio,
  Movement,
  do_recruits_move,
  ln_InitDevs,
  Mrate = NULL,
  move_timing = 0,
  expm_nsub = 0,
  move_steps = NULL,
  rec_settle_frac = NULL
) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # Backwards compatiability for arrays that previously didn't have the sex dim
  if(length(dim(ln_InitDevs)) == 3) ln_InitDevs = array(rep(ln_InitDevs, n_sexes), dim = c(dim(ln_InitDevs), n_sexes))

  # create containers
  Init_NAA = array(0, dim = c(n_pop, n_regions, n_ages, n_sexes))
  Init_NAA_next_year = array(0, dim = c(n_pop, n_regions, n_ages, n_sexes))
  NAA = array(0, dim = c(n_pop, n_regions, n_ages, n_sexes))
  if(is.null(move_steps)) move_steps = list(seas = seq_len(n_seas), len = rep(1, n_seas), Mrate = Mrate) # each season one step

  # proportion of recruits entering in each season, scaled up to its start when they settle later in it
  rec_entry = array(0, dim = c(n_pop, n_regions, n_seas, n_sexes))
  for(p in 1:n_pop) {
    for(seas in 1:n_seas) {
      for(s in 1:n_sexes) {
        rec_entry[p,,seas,s] = rec_seas_prop[p,seas] * get_settle_scale(natmort[p,,seas,1,s], seasdur[seas], rec_settle_frac[p,seas])
      } # end s loop
    } # end seas loop
  } # end p loop

  # Iterative Solution
  if(init_age_strc == 0) {
    # initialize age structure (starting point)
    for(p in 1:n_pop) {
      for(r in 1:n_regions) {
        for(s in 1:n_sexes) {
          # retained F
          tmp_ret_F = rowSums(sweep(
            array(fish_sel[p,r,1,1:(n_ages - 1),s,, drop = FALSE] * ret_sel[p,r,1,1:(n_ages - 1),s,, drop = FALSE],
                  dim = c(n_ages - 1, n_fish_fleets)),
            2, as.vector(init_F[r,1,]), "*"
          ))
          # discarded F
          tmp_disc_F = rowSums(sweep(
            array(fish_sel[p,r,1,1:(n_ages - 1),s,, drop = FALSE] *
                    (1 - ret_sel[p,r,1,1:(n_ages - 1),s,, drop = FALSE]),
                  dim = c(n_ages - 1, n_fish_fleets)),
            2, as.vector(init_F[r,1,] * dmr[r,1,]), "*" # each fleet's discards die at its own rate
          ))
          tmp_F = tmp_ret_F + tmp_disc_F # total F
          tmp_cumsum_Z = cumsum(natmort_annual[p,r,1:(n_ages - 1),s] + tmp_F)
          Init_NAA[p,r,,s] = c(R0_r[p,r] * sexratio[p,r,s] * rec_entry[p,r,1,s], R0_r[p,r] * sexratio[p,r,s] * rec_entry[p,r,1,s] * exp(-tmp_cumsum_Z))
        } # end s loop
      } # end r loop
    } # end p loop

    # Compute transition and mortality stuff here
    Z_ra_cache <- vector("list", n_pop * n_sexes * n_seas)
    if(move_timing != 0) T_cache <- vector("list", n_pop * n_sexes * n_seas)

    for(p in 1:n_pop) {
      for(s in 1:n_sexes) {
        for(seas in 1:n_seas) {
          Z_ra = matrix(0, n_regions, n_ages) # total mortality by region and age, for the operator branch
          for(r in 1:n_regions) {
            tmp_ret_F = rowSums(sweep(
              array(fish_sel[p,r,seas,1:n_ages,s,, drop = FALSE] * ret_sel[p,r,seas,1:n_ages,s,, drop = FALSE],
                    dim = c(n_ages, n_fish_fleets)),
              2, as.vector(init_F[r,seas,]), "*"
            ))
            tmp_disc_F = rowSums(sweep(
              array(fish_sel[p,r,seas,1:n_ages,s,, drop = FALSE] * (1 - ret_sel[p,r,seas,1:n_ages,s,, drop = FALSE]),
                    dim = c(n_ages, n_fish_fleets)),
              2, as.vector(init_F[r,seas,] * dmr[r,seas,]), "*" # each fleet's discards die at its own rate
            ))
            Z_ra[r,] = (natmort[p,r,seas,1:n_ages,s] * seasdur[seas]) + tmp_ret_F + tmp_disc_F
          } # end r loop

          combo_idx = ((p - 1) * n_sexes + (s - 1)) * n_seas + seas
          Z_ra_cache[[combo_idx]] = Z_ra

          if(move_timing != 0) {
            T_seas = vector("list", n_ages)
            for(a in 1:n_ages) {
              moves = (do_recruits_move == 1 || a > 1)
              tmp_move = if(moves) Movement[p,,,seas,a,s] else diag(n_regions)
              step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)
              if(moves) {
                tmp_rate = move_steps$Mrate[p,,,step_idx,a,s]
              } else {
                tmp_rate = array(0, c(n_regions, n_regions, length(step_idx)))
              }
              T_seas[[a]] = build_seas_operator(tmp_move, Z_ra[,a], tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
            } # end a loop
            T_cache[[combo_idx]] = T_seas
          }
        } # end seas loop
      } # end s loop
    } # end p loop

    # Apply annual cycle and iterate to equilibrium
    for(i in 1:init_iter) {
      for(p in 1:n_pop) {
        for(s in 1:n_sexes) {
          for(seas in 1:n_seas) {

            # recruitment in the first season
            if(seas == 1) {
              Init_NAA[p,,1,s] = R0_r[p,] * sexratio[p,,s] * rec_entry[p,,1,s]
            } else {
              Init_NAA[p,,1,s] = Init_NAA[p,,1,s] + (R0_r[p,] * sexratio[p,,s] * rec_entry[p,,seas,s]) # recruitment not in the first season
            }

            # movement stuff
            if(move_timing == 0) {
              if(do_recruits_move == 0) {
                for(a in 2:n_ages) {
                  Init_NAA[p,,a,s] = t(Init_NAA[p,,a,s]) %*% Movement[p,,,seas,a,s] # recruits don't move
                } # end a loop
              }
              if(do_recruits_move == 1) {
                for(a in 1:n_ages) {
                  Init_NAA[p,,a,s] = t(Init_NAA[p,,a,s]) %*% Movement[p,,,seas,a,s] # recruits move
                } # end a loop
              }
            }

            # extract out right comobination
            combo_idx = ((p - 1) * n_sexes + (s - 1)) * n_seas + seas
            Z_ra = Z_ra_cache[[combo_idx]]

            # mortality within season
            if(move_timing == 0) {
              for(r in 1:n_regions) {
                if(seas < n_seas) {
                  Init_NAA_next_year[p,r,1:n_ages,s] = Init_NAA[p,r,1:n_ages,s] * exp(-Z_ra[r,])
                } else {
                  # ageing and mortality (advance ages in the next year)
                  Init_NAA_next_year[p,r,2:n_ages,s] = Init_NAA[p,r,1:(n_ages - 1),s] * exp(-Z_ra[r,1:(n_ages - 1)])
                  # accumulate plus group
                  Init_NAA_next_year[p,r,n_ages,s] = (Init_NAA_next_year[p,r,n_ages,s]) +
                    (Init_NAA[p,r,n_ages,s] * exp(-Z_ra[r,n_ages]))
                } # end else
              } # end r loop
            } # end if move_timing == 0

            # Movement and mortality together for timings 1 and 2, via the cached operator
            if(move_timing != 0) {
              step_ra = matrix(0, n_regions, n_ages)
              T_seas = T_cache[[combo_idx]]
              for(a in 1:n_ages) {
                step_ra[,a] = as.vector(t(Init_NAA[p,,a,s]) %*% T_seas[[a]])
              } # end a loop
              if(seas < n_seas) {
                Init_NAA_next_year[p,,1:n_ages,s] = step_ra
              } else {
                Init_NAA_next_year[p,,2:n_ages,s] = step_ra[,1:(n_ages - 1)]
                Init_NAA_next_year[p,,n_ages,s] = Init_NAA_next_year[p,,n_ages,s] + step_ra[,n_ages]
              } # end else
            } # end if move_timing != 0

            Init_NAA = Init_NAA_next_year # iterate to next cycle
          } # end seas loop
        } # end s loop
      } # end p loop
    } # end i loop
    # save result
    NAA[] = Init_NAA
  } # end if iterative solution

  # Scalar Geometric Series Solution (no movement in all ages)
  if(init_age_strc == 1) {
    # projection initial abundance forward
    for(p in 1:n_pop) {
      for(i in 1:n_ages) {
        for(s in 1:n_sexes) {
          for(seas in 1:n_seas) {
            # recruitment in the first season
            if(seas == 1) {
              Init_NAA[p,,1,s] = R0_r[p,] * sexratio[p,,s] * rec_entry[p,,1,s]
            } else {
              Init_NAA[p,,1,s] = Init_NAA[p,,1,s] + (R0_r[p,] * sexratio[p,,s] * rec_entry[p,,seas,s]) # recruitment not in the first season
            }
            for(r in 1:n_regions) {
              tmp_ret_F = rowSums(sweep(array(fish_sel[p,r,seas,1:n_ages,s,] * ret_sel[p,r,seas,1:n_ages,s,], dim = c(n_ages, n_fish_fleets)),
                                        2, array(init_F[r,seas,], dim = n_fish_fleets), "*")) # retained F
              tmp_disc_F = rowSums(sweep(array(fish_sel[p,r,seas,1:n_ages,s,] * (1 - ret_sel[p,r,seas,1:n_ages,s,]), dim = c(n_ages, n_fish_fleets)),
                                         2, array(init_F[r,seas,] * dmr[r,seas,], dim = n_fish_fleets), "*")) # discarded F, each fleet's discards dying at its own rate
              tmp_F = tmp_ret_F + tmp_disc_F # total F
              # within season mortality
              if(seas < n_seas) {
                Init_NAA[p,r,1:n_ages,s] = Init_NAA[p,r,1:n_ages,s] *
                  exp(-((natmort[p,r,seas,1:n_ages,s] * seasdur[seas]) + tmp_F))
              } else {
                tmp_plus_befage = Init_NAA[p,r,n_ages,s] # save temporary plus group before ageing
                # ageing and mortality (age advancement)
                Init_NAA[p,r,2:n_ages,s] = Init_NAA[p,r,1:(n_ages - 1),s] * exp(-((natmort[p,r,seas,1:(n_ages - 1),s] * seasdur[seas]) + tmp_F[1:(n_ages - 1)]))
                # accumulate plus group
                Init_NAA[p,r,n_ages,s] = (Init_NAA[p,r,n_ages,s]) + (tmp_plus_befage * exp(-((natmort[p,r,seas,n_ages,s] * seasdur[seas]) + tmp_F[n_ages])))
              }
            } # end r loop
          } # end seas loop
        } # end s loop
      } # end i loop

      # Set up analytical solution for plus group
      for(r in 1:n_regions) {
        for(s in 1:n_sexes) {
          # Plus group - scalar geometric series (summing annual F across seasons and fleets)
          F_annual_penult = sum(array(init_F[r,,] * (fish_sel[p,r,,n_ages - 1,s,] * ret_sel[p,r,,n_ages - 1,s,] + # retained
                                                       fish_sel[p,r,,n_ages - 1,s,] * (1 - ret_sel[p,r,,n_ages - 1,s,]) * dmr[r,,]), # discarded
                                      dim = c(n_seas, n_fish_fleets)))
          F_annual_plus = sum(array(init_F[r,,] * (fish_sel[p,r,,n_ages,s,] * ret_sel[p,r,,n_ages,s,] + # retained
                                                     fish_sel[p,r,,n_ages,s,] * (1 - ret_sel[p,r,,n_ages,s,]) * dmr[r,,]), # discarded
                                    dim = c(n_seas, n_fish_fleets)))
          Z_penult = natmort_annual[p,r,n_ages - 1,s] + F_annual_penult
          Z_plus = natmort_annual[p,r,n_ages,s] + F_annual_plus
          Init_NAA[p,r,n_ages,s] = Init_NAA[p,r,n_ages - 1,s] * exp(-Z_penult) / (1 - exp(-Z_plus))
        } # end s loop
      } # end r loop
    } # end p loop
    # save result
    NAA = Init_NAA
  } # end if

  # Matrix Geometric Series Solution (genearlizes to scalar w/o movement)
  if(init_age_strc == 2) {
    # projection initial abundance forward
    for(p in 1:n_pop) {

      # compute mortaltiy and transition operators first
      Z_ra_cache = vector("list", n_sexes * n_seas)
      if(move_timing != 0) T_cache = vector("list", n_sexes * n_seas)

      for(s in 1:n_sexes) {
        for(seas in 1:n_seas) {
          Z_ra = matrix(0, n_regions, n_ages) # total mortality by region and age, for the operator branch
          for(r in 1:n_regions) {
            tmp_ret_F = rowSums(sweep(array(fish_sel[p,r,seas,1:n_ages,s,] * ret_sel[p,r,seas,1:n_ages,s,], dim = c(n_ages, n_fish_fleets)),
                                      2, array(init_F[r,seas,], dim = n_fish_fleets), "*")) # retained F
            tmp_disc_F = rowSums(sweep(array(fish_sel[p,r,seas,1:n_ages,s,] * (1 - ret_sel[p,r,seas,1:n_ages,s,]), dim = c(n_ages, n_fish_fleets)),
                                       2, array(init_F[r,seas,] * dmr[r,seas,], dim = n_fish_fleets), "*")) # discarded F, each fleet's discards dying at its own rate
            Z_ra[r,] = (natmort[p,r,seas,1:n_ages,s] * seasdur[seas]) + tmp_ret_F + tmp_disc_F
          } # end r loop

          combo_idx = (s - 1) * n_seas + seas
          Z_ra_cache[[combo_idx]] = Z_ra

          if(move_timing != 0) {
            T_seas = vector("list", n_ages)
            for(a in 1:n_ages) {
              moves = (do_recruits_move == 1 || a > 1)
              tmp_move = if(moves) Movement[p,,,seas,a,s] else diag(n_regions)
              step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)
              if(moves) {
                tmp_rate = move_steps$Mrate[p,,,step_idx,a,s]
              } else {
                tmp_rate = array(0, c(n_regions, n_regions, length(step_idx)))
              }
              T_seas[[a]] = build_seas_operator(tmp_move, Z_ra[,a], tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
            } # end a loop
            T_cache[[combo_idx]] = T_seas
          }
        } # end seas loop
      } # end s loop

      for(i in 1:n_ages) {
        for(s in 1:n_sexes) {
          for(seas in 1:n_seas) {

            # recruitment in the first season
            if(seas == 1) {
              Init_NAA[p,,1,s] = R0_r[p,] * sexratio[p,,s] * rec_entry[p,,1,s]
            } else {
              Init_NAA[p,,1,s] = Init_NAA[p,,1,s] + (R0_r[p,] * sexratio[p,,s] * rec_entry[p,,seas,s]) # recruitment not in the first season
            }

            # some movement stuff
            if(move_timing == 0) {
              if(do_recruits_move == 0) {
                for(a in 2:n_ages) {
                  Init_NAA[p,,a,s] = t(Init_NAA[p,,a,s]) %*% Movement[p,,,seas,a,s] # recruits don't move
                } # end a loop
              }
              if(do_recruits_move == 1) {
                for(a in 1:n_ages) {
                  Init_NAA[p,,a,s] = t(Init_NAA[p,,a,s]) %*% Movement[p,,,seas,a,s] # recruits move
                } # end a loop
              }
            }

            combo_idx = (s - 1) * n_seas + seas
            Z_ra = Z_ra_cache[[combo_idx]]

            # within season mortality
            if(move_timing == 0) {
              for(r in 1:n_regions) {
                if(seas < n_seas) {
                  Init_NAA[p,r,1:n_ages,s] = Init_NAA[p,r,1:n_ages,s] * exp(-Z_ra[r,])
                } else {
                  tmp_plus_befage = Init_NAA[p,r,n_ages,s] # save temporary plus group before ageing
                  # ageing and mortality (age advancement)
                  Init_NAA[p,r,2:n_ages,s] = Init_NAA[p,r,1:(n_ages - 1),s] * exp(-Z_ra[r,1:(n_ages - 1)])
                  # accumulate plus group
                  Init_NAA[p,r,n_ages,s] = (Init_NAA[p,r,n_ages,s]) + (tmp_plus_befage * exp(-Z_ra[r,n_ages]))
                }
              } # end r loop
            } # end if move_timing == 0

            # Movement and mortality together for timings 1 and 2, via the cached operator
            if(move_timing != 0) {
              step_ra = matrix(0, n_regions, n_ages)
              T_seas = T_cache[[combo_idx]]
              for(a in 1:n_ages) {
                step_ra[,a] = as.vector(t(Init_NAA[p,,a,s]) %*% T_seas[[a]])
              } # end a loop
              if(seas < n_seas) {
                Init_NAA[p,,1:n_ages,s] = step_ra
              } else {
                Init_NAA[p,,2:n_ages,s] = step_ra[,1:(n_ages - 1)] # ageing
                Init_NAA[p,,n_ages,s] = Init_NAA[p,,n_ages,s] + step_ra[,n_ages] # accumulate plus group
              }
            } # end if move_timing != 0
          } # end seas loop
        } # end s loop
      } # end i loop

      # Set up analytical solution for plus group
      for(s in 1:n_sexes) {
        # build annual transition for penultimate and plus ages
        T_penult = diag(n_regions)
        T_plus = diag(n_regions)
        for(seas in 1:n_seas) {
          F_penult = rowSums(array(init_F[,seas,] * (fish_sel[p,,seas,n_ages - 1,s,] * ret_sel[p,,seas,n_ages - 1,s,] + # retained
                                                       fish_sel[p,,seas,n_ages - 1,s,] * (1 - ret_sel[p,,seas,n_ages - 1,s,]) * dmr[,seas,]), # discarded
                                   dim = c(n_regions, n_fish_fleets)))
          F_plus = rowSums(array(init_F[,seas,] * (fish_sel[p,,seas,n_ages,s,] * ret_sel[p,,seas,n_ages,s,] + # retained
                                                     fish_sel[p,,seas,n_ages,s,] * (1 - ret_sel[p,,seas,n_ages,s,]) * dmr[,seas,]), # discarded
                                 dim = c(n_regions, n_fish_fleets)))
          # Column-convention seasonal operator (build_seas_operator returns row convention),
          # left-composed so that season 1 is applied first.
          Z_penult = (natmort[p,,seas,n_ages - 1,s] * seasdur[seas]) + F_penult
          Z_plus_s = (natmort[p,,seas,n_ages,s] * seasdur[seas]) + F_plus
          step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)
          T_penult = t(build_seas_operator(Movement[p,,,seas,n_ages - 1,s], Z_penult, move_steps$Mrate[p,,,step_idx,n_ages - 1,s], seasdur[seas], move_timing,
                                           expm_nsub = expm_nsub, len = move_steps$len[step_idx])) %*% T_penult
          T_plus = t(build_seas_operator(Movement[p,,,seas,n_ages,s], Z_plus_s, move_steps$Mrate[p,,,step_idx,n_ages,s], seasdur[seas], move_timing,
                                         expm_nsub = expm_nsub, len = move_steps$len[step_idx])) %*% T_plus
        } # end seas loop
        source = T_penult %*% Init_NAA[p,,n_ages - 1,s] # compute forward projection of penultimate age
        Init_NAA[p,,n_ages,s] = solve(diag(n_regions) - T_plus, source)
      } # end s loop
    } # end p loop
    # save result
    NAA = Init_NAA
  } # end matrix approach

  # Scalar approach for last age, but with movement in preceeding ages
  if(init_age_strc == 3) {
    # projection initial abundance forward
    for(p in 1:n_pop) {

      # Mortality, and the seasonal transition operator under timings 1 and 2, depend only
      # on (sex, season, age) for this pop, never on the forward-projection step below, so
      # both are built once here instead of being rebuilt on every one of the n_ages steps.
      Z_ra_cache = vector("list", n_sexes * n_seas)
      if(move_timing != 0) T_cache = vector("list", n_sexes * n_seas)

      for(s in 1:n_sexes) {
        for(seas in 1:n_seas) {
          Z_ra = matrix(0, n_regions, n_ages) # total mortality by region and age, for the operator branch
          for(r in 1:n_regions) {
            tmp_ret_F = rowSums(sweep(array(fish_sel[p,r,seas,1:n_ages,s,] * ret_sel[p,r,seas,1:n_ages,s,], dim = c(n_ages, n_fish_fleets)),
                                      2, array(init_F[r,seas,], dim = n_fish_fleets), "*")) # retained F
            tmp_disc_F = rowSums(sweep(array(fish_sel[p,r,seas,1:n_ages,s,] * (1 - ret_sel[p,r,seas,1:n_ages,s,]), dim = c(n_ages, n_fish_fleets)),
                                       2, array(init_F[r,seas,] * dmr[r,seas,], dim = n_fish_fleets), "*")) # discarded F, each fleet's discards dying at its own rate
            Z_ra[r,] = (natmort[p,r,seas,1:n_ages,s] * seasdur[seas]) + tmp_ret_F + tmp_disc_F
          } # end r loop

          combo_idx = (s - 1) * n_seas + seas
          Z_ra_cache[[combo_idx]] = Z_ra

          if(move_timing != 0) {
            T_seas = vector("list", n_ages)
            for(a in 1:n_ages) {
              moves = (do_recruits_move == 1 || a > 1)
              tmp_move = if(moves) Movement[p,,,seas,a,s] else diag(n_regions)
              step_idx = which(move_steps$seas == seas) # the season's steps (one when it is not split)
              if(moves) {
                tmp_rate = move_steps$Mrate[p,,,step_idx,a,s]
              } else {
                tmp_rate = array(0, c(n_regions, n_regions, length(step_idx)))
              }
              T_seas[[a]] = build_seas_operator(tmp_move, Z_ra[,a], tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
            } # end a loop
            T_cache[[combo_idx]] = T_seas
          }
        } # end seas loop
      } # end s loop

      for(i in 1:n_ages) {
        for(s in 1:n_sexes) {
          for(seas in 1:n_seas) {
            # recruitment in the first season
            if(seas == 1) {
              Init_NAA[p,,1,s] = R0_r[p,] * sexratio[p,,s] * rec_entry[p,,1,s]
            } else {
              Init_NAA[p,,1,s] = Init_NAA[p,,1,s] + (R0_r[p,] * sexratio[p,,s] * rec_entry[p,,seas,s]) # recruitment not in the first season
            }

            # movement stuff
            if(move_timing == 0) {
              if(do_recruits_move == 0) {
                for(a in 2:n_ages) {
                  Init_NAA[p,,a,s] = t(Init_NAA[p,,a,s]) %*% Movement[p,,,seas,a,s] # recruits don't move
                } # end a loop
              }
              if(do_recruits_move == 1) {
                for(a in 1:n_ages) {
                  Init_NAA[p,,a,s] = t(Init_NAA[p,,a,s]) %*% Movement[p,,,seas,a,s] # recruits move
                } # end a loop
              }
            }

            combo_idx = (s - 1) * n_seas + seas
            Z_ra = Z_ra_cache[[combo_idx]]

            # within season mortality
            if(move_timing == 0) {
              for(r in 1:n_regions) {
                if(seas < n_seas) {
                  Init_NAA[p,r,1:n_ages,s] = Init_NAA[p,r,1:n_ages,s] * exp(-Z_ra[r,])
                } else {
                  tmp_plus_befage = Init_NAA[p,r,n_ages,s] # save temporary plus group before ageing
                  # ageing and mortality (age advancement)
                  Init_NAA[p,r,2:n_ages,s] = Init_NAA[p,r,1:(n_ages - 1),s] * exp(-Z_ra[r,1:(n_ages - 1)])
                  # accumulate plus group
                  Init_NAA[p,r,n_ages,s] = (Init_NAA[p,r,n_ages,s]) + (tmp_plus_befage * exp(-Z_ra[r,n_ages]))
                }
              } # end r loop
            } # end if move_timing == 0

            # Movement and mortality together for timings 1 and 2, via the cached operator
            if(move_timing != 0) {
              step_ra = matrix(0, n_regions, n_ages)
              T_seas = T_cache[[combo_idx]]
              for(a in 1:n_ages) {
                step_ra[,a] = as.vector(t(Init_NAA[p,,a,s]) %*% T_seas[[a]])
              } # end a loop
              if(seas < n_seas) {
                Init_NAA[p,,1:n_ages,s] = step_ra
              } else {
                Init_NAA[p,,2:n_ages,s] = step_ra[,1:(n_ages - 1)] # ageing
                Init_NAA[p,,n_ages,s] = Init_NAA[p,,n_ages,s] + step_ra[,n_ages] # accumulate plus group
              }
            } # end if move_timing != 0
          } # end seas loop
        } # end s loop
      } # end i loop

      # Set up analytical solution for plus group
      for(r in 1:n_regions) {
        for(s in 1:n_sexes) {
          # Plus group - scalar geometric series (summing annual F across seasons and fleets)
          F_annual_penult = sum(array(init_F[r,,] * (fish_sel[p,r,,n_ages - 1,s,] * ret_sel[p,r,,n_ages - 1,s,] + # retained
                                                       fish_sel[p,r,,n_ages - 1,s,] * (1 - ret_sel[p,r,,n_ages - 1,s,]) * dmr[r,,]), # discarded
                                      dim = c(n_seas, n_fish_fleets)))
          F_annual_plus = sum(array(init_F[r,,] * (fish_sel[p,r,,n_ages,s,] * ret_sel[p,r,,n_ages,s,] + # retained
                                                     fish_sel[p,r,,n_ages,s,] * (1 - ret_sel[p,r,,n_ages,s,]) * dmr[r,,]), # discarded
                                    dim = c(n_seas, n_fish_fleets)))
          Z_penult = natmort_annual[p,r,n_ages - 1,s] + F_annual_penult
          Z_plus = natmort_annual[p,r,n_ages,s] + F_annual_plus
          Init_NAA[p,r,n_ages,s] = Init_NAA[p,r,n_ages - 1,s] * exp(-Z_penult) / (1 - exp(-Z_plus))
        } # end s loop
      } # end r loop
    } # end p loop
    # save result
    NAA = Init_NAA
  }

  # free initial numbers at age. nothing is projected, so the deviations are the initial numbers (seed w/ sexratio here)
  if(init_age_strc == 4) {
    for(p in 1:n_pop) {
      for(r in 1:n_regions) {
        for(s in 1:n_sexes) {
          NAA[p,r,2:n_ages,s] = sexratio[p,r,s]
        } # end s loop
      } # end r loop
    } # end p loop
  }

  # Overwrite first age and apply age deviations
  for(p in 1:n_pop) {
    # Overwrite first age
    for(s in 1:n_sexes) {
      NAA[p,,1,s] <- R0_r[p,] * sexratio[p,,s] * rec_entry[p,,1,s]
    } # end s loop
    # Apply age deviations; sexes mapped to one shared parameter have identical values here
    for(r in 1:n_regions) {
      for(s1 in 1:n_sexes) {
        NAA[p,r,2:n_ages,s1] <- NAA[p,r,2:n_ages,s1] * exp(ln_InitDevs[p,r,,s1])
      } # end s1 loop
    } # end r loop
  } # end p loop

  return(NAA)

} # end function
