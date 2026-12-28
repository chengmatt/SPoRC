# Stage 2 of 3: objective function
#
#' Threshold harvest control rule
#'
#' A threshold harvest control rule, which gives the target F (\code{frp}) when spawning
#' biomass is above the biomass reference point (\code{brp}), no fishing when it is below
#' \code{alpha * brp}, and a linear ramp in between. This can be passed as
#' \code{hcr_function} in \code{\link{Setup_Mod_Projection}} or as \code{HCR_function} in
#' \code{\link{Do_Population_Projection}}. Note that stock status is compared with
#' \code{\link{ad_value}}, so the rule can also be used inside the model, where
#' \code{\link{fit_model}} builds the projection at the estimates so that the rule is
#' evaluated at the estimated stock.
#'
#' @param x Spawning biomass.
#' @param frp Fishing mortality reference point (the target F).
#' @param brp Biomass reference point.
#' @param alpha Fraction of \code{brp} below which F is zero (default = \code{0.05}).
#'
#' @return The F to apply. Inside the model it still depends on \code{x} and \code{frp},
#'   so \code{sdreport} includes their uncertainty.
#' @export hcr_threshold
#' @family Reference Points and Projections
#' @examples
#' hcr_threshold(x = 80, frp = 0.1, brp = 100) # on the ramp, 0.1 * (0.8 - 0.05) / 0.95
hcr_threshold <- function(x, frp, brp, alpha = 0.05) {
  if(!isTRUE(ad_value(brp) > 0)) stop("hcr_threshold needs a biomass reference point above 0, but brp is ", ad_value(brp), ". Where nothing spawns in a region, use hcr_scope = 'global' (fmort_opt = 'HCR_global'), which reads the whole stock.")
  status <- ad_value(x) / ad_value(brp) # compare status
  if(status >= 1) return(frp) # above the trigger, the target F
  if(status <= alpha) return(0 * frp) # below the cutoff, no fishing
  return(frp * (x / brp - alpha) / (1 - alpha)) # the ramp between
} # end function


#' Average an array over some of its years
#'
#' Used to keep demographics (weight, maturity, natural mortality, selectivity and
#' movement) at their recent average in the projection. The array can have any number of
#' dimensions, and only indexing and addition are used, so this works on the model's own
#' arrays inside the objective.
#'
#' @param x Array with a year dimension.
#' @param yr_dim Which dimension of \code{x} is years.
#' @param yrs Years averaged over, as positions along \code{yr_dim}.
#' @return Array with the same dimensions as \code{x}, with the year dimension kept at
#'   length one so that \code{repeat_proj_years} can repeat it over the projection years.
#' @keywords internal
#' @noRd
avg_over_years <- function(x, yr_dim, yrs) {

  "[<-" <- RTMB::ADoverload("[<-") # so model quantities can be written into the plain array below

  # x's shape with the year dim cut to one
  out_dim <- dim(x)
  out_dim[yr_dim] <- 1
  out <- array(0, dim = out_dim)

  # add the years one at a time, then divide by how many there were
  x_year <- slice.index(x, yr_dim) # the year each cell of x is in
  year_sum <- x[x_year == yrs[1]]
  for(year in yrs[-1]) {
    year_sum <- year_sum + x[x_year == year]
  } # end year loop
  out[] <- year_sum / length(yrs)

  return(out)

} # end function


#' Repeat one year's values over the projection years
#'
#' Fills every projection year with the same values, from \code{avg_over_years} or the
#' terminal year.
#'
#' @param one_yr Array whose year dimension has length one.
#' @param yr_dim Which dimension is years.
#' @param n_proj_yrs Number of projection years.
#' @return Array with the same dimensions as \code{one_yr}, with \code{n_proj_yrs} years.
#' @keywords internal
#' @noRd
repeat_proj_years <- function(one_yr, yr_dim, n_proj_yrs) {

  "[<-" <- RTMB::ADoverload("[<-") # so model quantities can be written into the plain array below

  # one_yr's shape with the year dim stretched to the projection years
  out_dim <- dim(one_yr)
  out_dim[yr_dim] <- n_proj_yrs
  out <- array(0, dim = out_dim)

  # write one_yr into each projection year in turn, every other dim whole
  proj_year <- slice.index(out, yr_dim) # the projection year each cell is in
  for(y in 1:n_proj_yrs) {
    out[proj_year == y] <- one_yr
  } # end y loop

  return(out)

} # end function


#' Recent average over the projection years
#'
#' Projection year 1 is the terminal year again, so it keeps that year's own values. The
#' years after it have the average.
#'
#' @param x Array with a year dimension.
#' @param yr_dim Which dimension of \code{x} is years.
#' @param avg_yrs Years averaged over.
#' @param n_yrs Terminal year.
#' @param n_proj_yrs Number of projection years.
#' @return Array with the same dimensions as \code{x}, with \code{n_proj_yrs} years.
#' @keywords internal
#' @noRd
average_proj_years <- function(x, yr_dim, avg_yrs, n_yrs, n_proj_yrs) {

  "[<-" <- RTMB::ADoverload("[<-") # so model quantities can be written into the plain array below

  # recent average in every projection year, then the terminal year's own values in year 1
  out <- repeat_proj_years(avg_over_years(x, yr_dim, avg_yrs), yr_dim, n_proj_yrs)
  out[slice.index(out, yr_dim) == 1] <- avg_over_years(x, yr_dim, n_yrs)

  return(out)

} # end function


#' Terminal year followed by the years the fit projected
#'
#' For a process the fit already projected past the terminal year through
#' \code{n_proj_yrs_devs} (time-varying selectivity, movement or growth). Projection year
#' 1 takes the terminal year, and projection year \code{y} takes the fit's year
#' \code{n_yrs + y - 1}.
#'
#' @param x Array whose year dimension runs past the fitted years.
#' @param yr_dim Which dimension is years.
#' @param n_yrs Number of fitted years.
#' @param n_proj_yrs Number of projection years, the first being the terminal year.
#' @return Array with the same dimensions as \code{x}, with \code{n_proj_yrs} years.
#' @keywords internal
#' @noRd
extended_proj_years <- function(x, yr_dim, n_yrs, n_proj_yrs) {

  "[<-" <- RTMB::ADoverload("[<-") # so model quantities can be written into the plain array below
  n_yrs_past_fit <- dim(x)[yr_dim] - n_yrs
  if(n_yrs_past_fit < n_proj_yrs - 1) stop("A process projected by the fit needs n_proj_yrs_devs of at least n_proj_yrs - 1 in Setup_Mod_Dim, but this array has ", n_yrs_past_fit, " years past the fit.", call. = FALSE)

  # x's shape with the year dim cut to the projection years
  out_dim <- dim(x)
  out_dim[yr_dim] <- n_proj_yrs
  out <- array(0, dim = out_dim)

  # copy fit year n_yrs + y - 1 into projection year y, every other dim whole
  fit_year <- slice.index(x, yr_dim) # the fit's year each cell of x is in
  proj_year <- slice.index(out, yr_dim) # the projection year each cell of out is in
  for(y in 1:n_proj_yrs) {
    out[proj_year == y] <- x[fit_year == n_yrs + y - 1] # the terminal year, then the years the fit projected
  } # end y loop

  return(out)

} # end function


#' Selectivity at age from selectivity at length, in the projected years
#'
#' Averages each fleet's curve at length over the lengths of the fish at each age,
#' \eqn{\sum_l P(l \mid a) s(l)}. The mortality and survey calculations do this for the
#' fitted years, and this does it for the projected years after them, which a projection
#' reads with \code{sel_opt = "propagate"} (\code{\link{Setup_Mod_Projection}}). A projected
#' year uses its own age-length key where there is one. Supplied keys and growth followed by
#' cohort stop at the last fitted year, and that year's key is then used for every year after
#' it (a projection fills in the keys by cohort itself, see
#' \code{get_proj_cohort_growth_year}).
#'
#' @param sel Selectivity (or retention) at age
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fleets]}.
#' @param sel_l Selectivity (or retention) at length
#'   \code{[n_regions x n_yrs x n_lens x n_sexes x n_fleets]}.
#' @param yrs Year indices to fill.
#' @param SizeAgeTrans Age-length key shared by every fleet
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes]}.
#' @param SizeAgeTrans_fleet Age-length key of each fleet, with \code{n_fleets} as the last
#'   dimension (default = \code{NULL}, \code{SizeAgeTrans} is used).
#' @param taken_l Selectivity at length of the same fleets, given for a retention curve so
#'   that it averages over the lengths taken (see \code{\link{get_ret_at_age}}; default =
#'   \code{NULL}, every fish of the age).
#' @param zero_ages Ages each fleet does not select (\code{1}) \code{[n_ages x n_fleets]}
#'   (default = \code{NULL}, none).
#'
#' @return \code{sel} with \code{yrs} filled.
#'
#' @keywords internal
#' @import RTMB
get_proj_sel_at_age = function(sel, sel_l, yrs, SizeAgeTrans, SizeAgeTrans_fleet = NULL, taken_l = NULL, zero_ages = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # dimensions
  n_pop = dim(sel)[1]
  n_regions = dim(sel)[2]
  n_seas = dim(sel)[4]
  n_sexes = dim(sel)[6]
  n_fleets = dim(sel)[7]
  n_key_yrs = if(is.null(SizeAgeTrans_fleet)) dim(SizeAgeTrans)[3] else dim(SizeAgeTrans_fleet)[3]

  for(p in 1:n_pop) {
    for(r in 1:n_regions) {
      for(y in yrs) {
        y_key = min(y, n_key_yrs) # the last fitted year's key when there is none for this year
        for(seas in 1:n_seas) {
          for(s in 1:n_sexes) {
            for(f in 1:n_fleets) {

              # the fleet's own key when there is one, the shared key otherwise
              if(is.null(SizeAgeTrans_fleet)) {
                key_f = SizeAgeTrans[p,r,y_key,seas,,,s]
              } else {
                key_f = SizeAgeTrans_fleet[p,r,y_key,seas,,,s,f]
              }

              if(is.null(taken_l)) {
                sel[p,r,y,seas,,s,f] = sel_l[r,y,,s,f] %*% key_f
                if(!is.null(zero_ages)) sel[p,r,y,seas,which(zero_ages[,f] == 1),s,f] = 0 # ages the fleet does not select
              } else {
                sel[p,r,y,seas,,s,f] = get_ret_at_age(key_f, sel_l[r,y,,s,f], sel_l = taken_l[r,y,,s,f])
              }

            } # end f loop
          } # end s loop
        } # end seas loop
      } # end y loop
    } # end r loop
  } # end p loop

  return(sel)

} # end function


#' Selectivity and weight at age in the projected years
#'
#' The mortality and survey calculations turn selectivity at length into selectivity at age
#' for the fitted years only. This does the same for the projected years
#' (\code{n_proj_yrs_devs} in \code{\link{Setup_Mod_Dim}}), along with the weight at age of
#' the fish each fleet takes. These years are read by a projection (\code{sel_opt} and
#' \code{growth_opt = "propagate"}), \code{\link{get_key_quants}} and closed loops.
#'
#' @param n_yrs,n_proj_yrs_devs,n_pop,n_regions,n_seas,n_sexes Model dimensions.
#' @param fish_sel,ret_sel,srv_sel Selectivity at age
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fleets]}.
#' @param fish_sel_l,ret_sel_l,srv_sel_l Selectivity at length
#'   \code{[n_regions x n_yrs x n_lens x n_sexes x n_fleets]}.
#' @param fish_selex_type,ret_selex_type,srv_selex_type Whether selectivity is by age
#'   (\code{0}) or length (\code{1}).
#' @param SizeAgeTrans,SizeAgeTrans_fish,SizeAgeTrans_srv Size-age transition matrices, for
#'   the population and for each fishery and survey fleet.
#' @param WAA_fish,WAA_srv Weight at age for each fishery and survey fleet.
#' @param fish_waa_selected,srv_waa_selected Whether each fleet's weight at age is that of
#'   the fish it selects (\code{1}) or of the population (\code{0}).
#' @param has_growth_waa Whether weight at age comes from a growth model that covers the
#'   projected years.
#' @param wt_len_pars,growth_len_mid_vals Weight-length parameters and length bin midpoints.
#' @param fish_sel_zero_ages,srv_sel_zero_ages Ages each fleet does not select (\code{1})
#'   under selectivity by length \code{[n_ages x n_fleets]} (default = \code{NULL}, none).
#'
#' @return A list with \code{fish_sel}, \code{ret_sel}, \code{srv_sel}, \code{WAA_fish} and
#'   \code{WAA_srv}, with the projected years filled in.
#' @keywords internal
#' @noRd
get_proj_sel_and_waa <- function(n_yrs, n_proj_yrs_devs, n_pop, n_regions, n_seas, n_sexes,
                                 fish_sel, ret_sel, srv_sel, fish_sel_l, ret_sel_l, srv_sel_l,
                                 fish_selex_type, ret_selex_type, srv_selex_type,
                                 SizeAgeTrans, SizeAgeTrans_fish, SizeAgeTrans_srv,
                                 WAA_fish, WAA_srv, fish_waa_selected, srv_waa_selected,
                                 has_growth_waa, wt_len_pars, growth_len_mid_vals,
                                 fish_sel_zero_ages = NULL, srv_sel_zero_ages = NULL) {

  proj_yrs <- n_yrs + seq_len(n_proj_yrs_devs)

  # Total fishery selectivity
  if(fish_selex_type == 1) {
    fish_sel <- get_proj_sel_at_age(
      sel = fish_sel,
      sel_l = fish_sel_l,
      yrs = proj_yrs,
      SizeAgeTrans = SizeAgeTrans,
      SizeAgeTrans_fleet = SizeAgeTrans_fish,
      zero_ages = fish_sel_zero_ages
    )
  }

  # Retained fishery selectivity
  if(ret_selex_type == 1) {
    ret_sel <- get_proj_sel_at_age(
      sel = ret_sel,
      sel_l = ret_sel_l,
      yrs = proj_yrs,
      SizeAgeTrans = SizeAgeTrans,
      SizeAgeTrans_fleet = SizeAgeTrans_fish,
      taken_l = if(fish_selex_type == 1) fish_sel_l else NULL # retention averages over the lengths taken
    )
  }

  # Survey selectivity
  if(srv_selex_type == 1) {
    srv_sel <- get_proj_sel_at_age(
      sel = srv_sel,
      sel_l = srv_sel_l,
      yrs = proj_yrs,
      SizeAgeTrans = SizeAgeTrans,
      SizeAgeTrans_fleet = SizeAgeTrans_srv,
      zero_ages = srv_sel_zero_ages
    )
  }

  # weight at age of the fish each fleet takes
  if(has_growth_waa) {
    for(y in proj_yrs) {

      if(fish_selex_type == 1 && any(fish_waa_selected == 1)) {
        WAA_fish <- growth_selected_waa_year(WAA_fish, SizeAgeTrans_fish, fish_sel_l, wt_len_pars,
                                             growth_len_mid_vals, fish_waa_selected, y,
                                             n_pop, n_regions, n_seas, n_sexes,
                                             ret_sel_l = if(ret_selex_type == 1) ret_sel_l else NULL)
      }

      if(srv_selex_type == 1 && any(srv_waa_selected == 1)) {
        WAA_srv <- growth_selected_waa_year(WAA_srv, SizeAgeTrans_srv, srv_sel_l, wt_len_pars,
                                            growth_len_mid_vals, srv_waa_selected, y,
                                            n_pop, n_regions, n_seas, n_sexes)
      }

    } # end y loop
  }

  return(list(fish_sel = fish_sel, ret_sel = ret_sel, srv_sel = srv_sel, WAA_fish = WAA_fish, WAA_srv = WAA_srv))

} # end function


#' Growth followed by cohort over the projection years
#'
#' Under \code{growth_tv_type = "cohort"}, the length of the plus group depends on how many fish
#' enter it, so growth past the fit is only known once the projection reaches each year. This
#' sets up what \code{get_proj_cohort_growth_year} needs, starting from the lengths at the
#' start of the last fitted year.
#'
#' @param n_yrs,n_proj_yrs,n_fish_fleets,n_srv_fleets Number of fitted years, projection years
#'   (the first of which replays the terminal year), and fishery and survey fleets.
#' @param propagate_waa Whether the projection's weight at age comes from the projected growth.
#' @param propagate_sel Whether its selectivity at age, from selectivity or retention by
#'   length, does.
#' @param growth_args Named list of the arguments to \code{\link{Get_Growth_Year}} that do not
#'   change over years.
#' @param L_beg Length at age at the start of each fitted year
#'   \code{[n_pop x n_regions x n_yrs x n_ages x n_sexes]}.
#' @param NAA_bef Numbers at age before movement, as the fit's growth uses.
#' @param fish_sel,ret_sel,fish_sel_l,ret_sel_l Selectivity and retention at age and length,
#'   projected years included.
#' @param fish_selex_type,ret_selex_type Whether they are by age (\code{0}) or length
#'   (\code{1}).
#' @param fish_waa_selected Whether each fleet's weight at age is that of the fish it selects.
#' @param fish_sel_zero_ages Ages each fleet does not select (\code{1}) under selectivity by
#'   length \code{[n_ages x n_fish_fleets]} (default = \code{NULL}, none).
#'
#' @return A list for the \code{cohort_growth} argument of
#'   \code{\link{Do_Population_Projection}}, or \code{NULL} when nothing is propagated.
#' @keywords internal
#' @noRd
get_proj_cohort_growth <- function(n_yrs, n_proj_yrs, n_fish_fleets, n_srv_fleets, propagate_waa, propagate_sel,
                                   growth_args, L_beg, NAA_bef, fish_sel, ret_sel, fish_sel_l, ret_sel_l,
                                   fish_selex_type, ret_selex_type, fish_waa_selected,
                                   fish_sel_zero_ages = NULL) {

  "[<-" <- RTMB::ADoverload("[<-")

  if(!propagate_waa && !propagate_sel) return(NULL)

  # projection year 1 is the last fitted year
  growth <- growth_containers(
    n_pop = growth_args$n_pop,
    n_regions = growth_args$n_regions,
    n_yrs = n_yrs + n_proj_yrs - 1,
    n_seas = growth_args$n_seas,
    n_lens = length(growth_args$growth_len_lower),
    n_ages = length(growth_args$ages),
    n_sexes = growth_args$n_sexes,
    n_fish_fleets = n_fish_fleets,
    n_srv_fleets = n_srv_fleets,
    derive_waa = growth_args$derive_waa
  )
  growth$L_beg[,,n_yrs,,] <- L_beg[,,n_yrs,,]

  return(list(
    n_yrs = n_yrs,
    propagate_waa = propagate_waa,
    propagate_sel = propagate_sel,
    growth = growth,
    growth_args = growth_args,
    terminal_NAA_bef = NAA_bef[,,n_yrs,1,,,drop = FALSE],
    sel_args = list(
      n_proj_yrs_devs = 1, # one year at a time
      n_pop = growth_args$n_pop,
      n_regions = growth_args$n_regions,
      n_seas = growth_args$n_seas,
      n_sexes = growth_args$n_sexes,
      fish_sel = fish_sel,
      ret_sel = ret_sel,
      srv_sel = NULL, # a projection has no survey
      fish_sel_l = fish_sel_l,
      ret_sel_l = ret_sel_l,
      srv_sel_l = NULL,
      fish_selex_type = fish_selex_type,
      ret_selex_type = ret_selex_type,
      srv_selex_type = 0,
      SizeAgeTrans = NULL,
      SizeAgeTrans_srv = NULL,
      WAA_srv = NULL,
      fish_waa_selected = fish_waa_selected,
      srv_waa_selected = 0,
      fish_sel_zero_ages = fish_sel_zero_ages,
      has_growth_waa = growth_args$derive_waa == 1,
      wt_len_pars = growth_args$wt_len_pars,
      growth_len_mid_vals = growth_len_mid(growth_args$growth_len_lower)
    )
  ))

} # end function


#' Growth followed by cohort in one projection year
#'
#' @param y Projection year.
#' @param NAA_y Numbers at age at the start of the year, before movement
#'   \code{[n_pop x n_regions x n_ages x n_sexes]}.
#' @param cohort_growth List from \code{get_proj_cohort_growth}.
#'
#' @return \code{cohort_growth} with the lengths moved on to the start of the next year, and
#'   this year's \code{WAA_y}, \code{WAA_fish_y}, \code{fish_sel_y} and \code{ret_sel_y}.
#' @keywords internal
#' @noRd
get_proj_cohort_growth_year <- function(y, NAA_y, cohort_growth) {

  model_yr <- cohort_growth$n_yrs + y - 1
  if(y == 1) { # the terminal numbers a projection starts from already have movement in them
    NAA_y <- cohort_growth$terminal_NAA_bef
    dim(NAA_y) <- dim(NAA_y)[c(1, 2, 5, 6)]
  }

  # lengths through this year, and at the start of the next
  growth <- do.call(Get_Growth_Year, c(cohort_growth$growth_args, list(growth = cohort_growth$growth, y = model_yr, NAA_y = NAA_y)))

  # selectivity at age and the weight of the fish each fleet takes, at these lengths
  sel_waa <- do.call(get_proj_sel_and_waa, c(cohort_growth$sel_args, list(n_yrs = model_yr - 1, SizeAgeTrans_fish = growth$SizeAgeTrans_fish, WAA_fish = growth$WAA_fish)))

  cohort_growth$growth <- growth
  if(cohort_growth$propagate_waa) {
    cohort_growth$WAA_y <- growth$WAA[,,model_yr,,,]
    cohort_growth$WAA_fish_y <- sel_waa$WAA_fish[,,model_yr,,,,]
  }
  if(cohort_growth$propagate_sel) {
    cohort_growth$fish_sel_y <- sel_waa$fish_sel[,,model_yr,,,,]
    cohort_growth$ret_sel_y <- sel_waa$ret_sel[,,model_yr,,,,]
  }

  return(cohort_growth)

} # end function


#' Center of the projected recruitment deviations
#'
#' What each recruitment deviation past the fit is centered on, and the share of its variance
#' that the fitted years explain, i.e. \code{0} for independent deviations,
#' \eqn{\rho^{2k}} for an AR(1) \eqn{k} years past the fit and \code{1} for a random walk. Both
#' come from the arrows when the deviations are linked to a DSEM. A deviation that is not
#' estimated is used as given, so both are zero.
#'
#' @param bias_ramp Bias ramp by year, projected years included.
#' @param dsem_margvar_grid Variance of each cell of the DSEM, from
#'   \code{\link{get_dsem_margvar}} (\code{NULL} without a DSEM).
#' @param rec_yrs Year indices mean recruitment is averaged over.
#' @param data,pars Data and parameter lists of the model.
#' @param on_curve As in \code{get_proj_rec_devs}.
#'
#' @return A list with \code{center}, \code{known} and \code{fit_center} (the center in the
#'   fitted years), each \code{[n_pop x n_regions x n_proj_yrs_devs]}.
#' @keywords internal
#' @noRd
get_proj_rec_dev_center <- function(bias_ramp, dsem_margvar_grid, rec_yrs, data, pars, on_curve) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # dimensions
  ln_RecDevs <- pars$ln_RecDevs
  n_yrs <- length(data$years)
  n_dev_yrs <- dim(ln_RecDevs)[3]
  years_ahead <- seq_len(n_dev_yrs - n_yrs) # years past the fit
  late_yrs <- data$sigmaR_switch:n_dev_yrs # the late sigma covers the projected years
  is_est <- array(as.numeric(!is.na(data$map_ln_RecDevs)), dim = dim(ln_RecDevs)) # zero for deviations linked to a dsem

  center <- array(0, dim = c(data$n_pop, data$n_regions, length(years_ahead)))
  known <- array(0, dim = c(data$n_pop, data$n_regions, length(years_ahead)))

  for(p in 1:data$n_pop) {
    for(r in 1:data$n_regions) {

      sigma <- exp(pars$ln_sigmaR[2,p,r])
      ramp <- bias_ramp[n_yrs + years_ahead]

      # independent
      if(data$RecDevs_model == 1) {
        center[p,r,] <- -0.5 * sigma^2 * ramp
        if(data$RecDevs_pen_center == 1) center[p,r,] <- dev_own_mean(ln_RecDevs[p,r,late_yrs], is_est[p,r,late_yrs])
      }

      # random walk, which has no mean to return to
      if(data$RecDevs_model == 2) known[p,r,] <- 1

      # ar1
      if(data$RecDevs_model == 3) {
        rho <- rho_trans(pars$RecDevs_rho[p,r])
        center[p,r,] <- -0.5 * sigma^2 / (1 - rho^2) * ramp
        known[p,r,] <- rho^(2 * years_ahead)
      }

      center[p,r,] <- center[p,r,] * is_est[p,r,n_yrs + years_ahead]
      known[p,r,] <- known[p,r,] * is_est[p,r,n_yrs + years_ahead]

    } # end r loop
  } # end p loop
  fit_center <- center

  # deviations linked to a dsem
  rec_links <- if(is.null(dsem_margvar_grid)) integer(0) else which(data$dsem_link_par == "ln_RecDevs")
  if(length(rec_links) > 0) {

    is_corrected <- dsem_rec_correction_on(TRUE, data$RecDevs_model, data$RecDevs_pen_center, data$bias_correct_pe)
    n_grid_yrs <- nrow(dsem_margvar_grid)
    n_series <- ncol(dsem_margvar_grid)

    # covariates and linked deviations on one grid
    x_grid <- pars$dsem_x
    for(s in seq_along(data$dsem_link_par)) {
      x_grid[data$dsem_link_row[[s]],data$dsem_link_col[s]] <- pars[[data$dsem_link_par[s]]][data$dsem_link_cell[[s]]]
    } # end s loop

    dev_year <- slice.index(is_est, 3) # model year of each deviation
    for(s in rec_links) {

      p <- data$dsem_link_idx[[s]][1]
      r <- data$dsem_link_idx[[s]][2]
      grid_col <- data$dsem_link_col[s]
      link_year <- dev_year[data$dsem_link_cell[[s]]]
      past_fit <- which(link_year > n_yrs)
      past_fit_row <- data$dsem_link_row[[s]][past_fit]

      # variance left in the projected years once every fitted year is known, and when nothing is
      is_known <- as.vector(data$dsem_x_known) | rep(seq_len(n_grid_yrs) < min(past_fit_row), times = n_series)
      var_ahead <- get_dsem_margvar(pars$dsem_beta, pars$ln_dsem_sd, x_grid, data$dsem_model, data$dsem_cells, is_known)
      var_total <- get_dsem_margvar(pars$dsem_beta, pars$ln_dsem_sd, x_grid, data$dsem_model, data$dsem_cells, rep(FALSE, length(is_known)))

      # mean recruitment over R0 that the arrows expect in the fitted years, on the log scale
      center_fit <- if(is_corrected) -0.5 * dsem_margvar_grid[rec_yrs,grid_col] else rep(0, length(rec_yrs))
      mean_above_R0 <- log(mean(exp(center_fit + 0.5 * var_total[rec_yrs,grid_col])))

      # a random walk has no mean to return to, and a curve gives its own mean, so both use what the arrows expect
      as_expected <- on_curve || has_dsem_walk(data$dsem_model, grid_col)

      for(i in seq_along(past_fit)) {
        k <- link_year[past_fit[i]] - n_yrs
        if(as_expected) {
          if(is_corrected) center[p,r,k] <- -0.5 * var_ahead[past_fit_row[i],grid_col]
          fit_center[p,r,k] <- 0
          known[p,r,k] <- 1
        } else if(ad_value(var_total[past_fit_row[i],grid_col]) > 0) {
          if(is_corrected) center[p,r,k] <- -0.5 * dsem_margvar_grid[past_fit_row[i],grid_col]
          fit_center[p,r,k] <- mean_above_R0 - 0.5 * var_total[past_fit_row[i],grid_col]
          known[p,r,k] <- 1 - var_ahead[past_fit_row[i],grid_col] / var_total[past_fit_row[i],grid_col]
        }
      } # end i loop

    } # end s loop
  }

  return(list(center = center, known = known, fit_center = fit_center))

} # end function


#' Recruitment in the projection years relative to mean recruitment
#'
#' Multipliers on mean recruitment in each projection year. Recruitment deviations are
#' measured from \eqn{R_0}, whereas a projection starts from mean recruitment
#' (\eqn{\bar{R}}), so a projected deviation (\eqn{\delta_{n + k}}, \eqn{k} years past the
#' fit) is applied as
#'
#' \deqn{\frac{R_{n + k}}{\bar{R}} = \exp\left(\delta_{n + k} - \mu_{k} - \kappa_{k} h\right),
#' \qquad h = \log\left(\frac{\bar{R}}{R_{n}}\right) + \delta_{n} - \mu}
#'
#' where \eqn{\mu_{k}} and \eqn{\mu} are what the deviations are centered on in that year and
#' in the fitted years, and \eqn{\kappa_{k}} is the share of the variance that the fitted
#' years explain (from \code{get_proj_rec_dev_center}). \eqn{h} is how far mean recruitment
#' sits above recruitment at \eqn{\mu} on the log scale, which is half the variance of the
#' deviations on average (and when arrows give each year its own variance, \eqn{\mu} is set
#' so that it still is). This is the recruitment expected in that year over its long-term
#' average. Independent deviations are therefore projected at mean recruitment, an AR(1) goes
#' from the terminal recruitment back to the mean, and a random walk stays at the terminal
#' recruitment.
#'
#' @param rec_opt Recruitment option: \code{1} the projected deviations, \code{2} mean
#'   recruitment, \code{3} the terminal year's recruitment.
#' @param n_proj_yrs Number of projection years, the first of which replays the terminal
#'   year.
#' @param rec_yrs Year indices mean recruitment is averaged over.
#' @param Rec Recruitment \code{[n_pop x n_regions x n_yrs]}.
#' @param bias_ramp,dsem_margvar_grid,data,pars As in \code{get_proj_rec_dev_center}.
#' @param on_curve Whether the projection multiplies a stock-recruitment curve instead of mean
#'   recruitment (default = \code{FALSE}). The deviations are already measured from the
#'   curve, so \eqn{h = -\mu}.
#' @param rec_pop_scale Each population's proportion of the recruits by year, relative to that
#'   without deviations \code{[n_pop x n_yrs]} (default = \code{NULL}, the same in every
#'   year). Projections split recruits by the mean over \code{avg_yrs}, or as in the terminal
#'   year under \code{rec_opt = 3}.
#' @param avg_yrs Year indices \code{rec_pop_scale} is averaged over.
#'
#' @return Multipliers \code{[n_pop x n_regions x n_proj_yrs]}, one in the first year.
#' @keywords internal
#' @noRd
get_proj_rec_devs <- function(rec_opt, n_proj_yrs, rec_yrs, Rec, bias_ramp, dsem_margvar_grid, data, pars, on_curve = FALSE, rec_pop_scale = NULL, avg_yrs = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  rec_devs <- array(1, dim = c(data$n_pop, data$n_regions, n_proj_yrs))
  if(n_proj_yrs == 1) return(rec_devs)

  # the curve splits recruits without the yearly deviations, so they go on here. mean recruitment already has them
  if(!is.null(rec_pop_scale) && on_curve) {
    for(p in 1:data$n_pop) {
      rec_devs[p,,2:n_proj_yrs] <- if(rec_opt == 3) rec_pop_scale[p,length(data$years)] else mean(rec_pop_scale[p,avg_yrs])
    } # end p loop
  }
  if(rec_opt == 2) return(rec_devs)

  ln_RecDevs <- pars$ln_RecDevs
  n_yrs <- length(data$years)

  # an older input list has independent deviations that are all estimated
  if(is.null(data$RecDevs_model)) data$RecDevs_model <- 1
  if(is.null(data$RecDevs_pen_center)) data$RecDevs_pen_center <- 0
  if(is.null(data$map_ln_RecDevs)) data$map_ln_RecDevs <- array(1, dim = dim(ln_RecDevs))
  if(is.null(bias_ramp)) bias_ramp <- rep(1, dim(ln_RecDevs)[3])
  if(rec_opt == 1) dev_center <- get_proj_rec_dev_center(bias_ramp, dsem_margvar_grid, rec_yrs, data, pars, on_curve)

  # mean recruitment over the terminal year's, of all populations together when their split changes by year
  all_mean_over_terminal <- if(is.null(rec_pop_scale)) NULL else sum(Rec[,,rec_yrs]) / length(rec_yrs) / sum(Rec[,,n_yrs])

  for(p in 1:data$n_pop) {
    for(r in 1:data$n_regions) {

      mean_rec <- mean(Rec[p,r,rec_yrs])
      if(ad_value(mean_rec) == 0) next # no recruits in this region
      terminal_dev <- if(n_yrs <= dim(ln_RecDevs)[3]) ln_RecDevs[p,r,n_yrs] else 0 # zero when that year has none

      for(k in 1:(n_proj_yrs - 1)) {

        # the fit's projected deviations
        if(rec_opt == 1) {
          mean_over_terminal <- if(is.null(rec_pop_scale)) mean_rec / Rec[p,r,n_yrs] else all_mean_over_terminal
          mean_above_R0 <- if(on_curve) 0 else log(mean_over_terminal) + terminal_dev
          mean_above_center <- mean_above_R0 - dev_center$fit_center[p,r,k]
          rec_devs[p,r,k + 1] <- rec_devs[p,r,k + 1] * exp(ln_RecDevs[p,r,n_yrs + k] - dev_center$center[p,r,k] - dev_center$known[p,r,k] * mean_above_center)
        }

        # the terminal year's recruitment, or its deviation from the curve
        if(rec_opt == 3) rec_devs[p,r,k + 1] <- if(on_curve) rec_devs[p,r,k + 1] * exp(terminal_dev) else Rec[p,r,n_yrs] / mean_rec

      } # end k loop

    } # end r loop
  } # end p loop

  return(rec_devs)

} # end function


#' Numbers at age innovations in the projection years
#'
#' Multipliers on the projected numbers at age from the state's projected innovations. Under
#' \code{bias_correct_pe = "all"} an innovation is centered on minus half its variance so that
#' the state keeps the mean of its prediction. An innovation at its center would then remove
#' fish in every projected year, so it is applied relative to that center (less the share of
#' the variance that the fitted years explain, for a state correlated over years). A state
#' linked to a DSEM takes its innovations from the projected years of the DSEM.
#'
#' @param naa_opt Numbers at age option: \code{1} the projected innovations, \code{2} none.
#' @param n_proj_yrs Number of projection years, the first of which replays the terminal
#'   year.
#' @param data,pars Data and parameter lists of the model.
#'
#' @return Multipliers \code{[n_pop x n_regions x n_proj_yrs x n_seas x n_ages x n_sexes]},
#'   or \code{NULL} when there are none.
#' @keywords internal
#' @noRd
get_proj_naa_devs <- function(naa_opt, n_proj_yrs, data, pars) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # years past the fit the state was projected over, which sit in the dsem when it describes every age
  n_yrs <- length(data$years)
  has_state <- isTRUE(data$n_est_naa_re > 0) && max(data$naa_re_yrs) >= n_yrs
  naa_links <- which(data$dsem_link_par == "ln_NAA")
  in_dsem <- length(naa_links) > 0 && dim(pars$ln_NAA)[3] <= n_yrs
  n_state_yrs <- if(in_dsem) nrow(pars$dsem_x) else dim(pars$ln_NAA)[3]
  n_ahead <- if(has_state) min(n_proj_yrs - 1, n_state_yrs - n_yrs) else 0
  if(naa_opt == 2 || n_ahead <= 0) return(NULL)

  # innovations linked to a dsem are not centered, and neither are ones that are not estimated
  is_centered <- array(FALSE, dim = dim(pars$ln_NAA))
  if(isTRUE(data$bias_correct_pe == 2)) is_centered[] <- if(is.null(data$map_ln_NAA)) TRUE else !is.na(data$map_ln_NAA)

  naa_devs <- array(1, dim = c(data$n_pop, data$n_regions, n_proj_yrs, data$n_seas, length(data$ages), data$n_sexes))

  # innovations in the dsem
  if(in_dsem) {
    for(s in naa_links) {
      idx <- data$dsem_link_idx[[s]] # population, region, year, season, age and sex
      for(k in 1:n_ahead) {
        naa_devs[idx[1],idx[2],k + 1,idx[4],idx[5],idx[6]] <- exp(pars$dsem_x[n_yrs + k,data$dsem_link_col[s]])
      } # end k loop
    } # end s loop
    return(naa_devs)
  }

  for(p in 1:data$n_pop) {
    for(r in 1:data$n_regions) {
      if(!is.null(data$naa_re_where) && data$naa_re_where[p,r] == 0) next # a population that never reaches this region has no state here
      for(s in 1:data$n_sexes) {

        # correlations over ages and years, which add to the variance of the innovations
        rho_age <- if(data$NAA_re %in% c(2, 4)) rho_trans(pars$NAA_pe_pars[p,r,1,s]) else 0
        rho_year <- if(data$NAA_re %in% c(3, 4)) rho_trans(pars$NAA_pe_pars[p,r,2,s]) else 0

        # share of the variance that the fitted years explain, by projected year and age
        known <- array(0, dim = c(n_ahead, length(data$ages)))
        for(k in 1:n_ahead) known[k,] <- rho_year^(2 * k)
        if(data$NAA_re == 6 && any(is_centered)) {
          Q <- Get_3d_precision(n_ages = length(data$naa_re_ages),
                                n_yrs = length(data$naa_re_yrs),
                                pcorr_age = rho_trans(pars$NAA_pe_pars[p,r,1,s]),
                                pcorr_year = rho_trans(pars$NAA_pe_pars[p,r,2,s]),
                                pcorr_cohort = rho_trans(pars$NAA_pe_pars[p,r,3,s]),
                                ln_var_value = 0, # a variance of one, so what is left is a share
                                Var_Type = 0)
          past_fit <- which(rep(data$naa_re_yrs, each = length(data$naa_re_ages)) > n_yrs) # ages within years
          var_ahead <- diag(solve(Q[past_fit,past_fit,drop = FALSE]))
          for(k in 1:n_ahead) known[k,data$naa_re_ages] <- 1 - var_ahead[(k - 1) * length(data$naa_re_ages) + seq_along(data$naa_re_ages)]
        }

        for(k in 1:n_ahead) {
          for(seas in data$naa_re_seas) {
            for(a in data$naa_re_ages) {
              innovation <- pars$ln_NAA[p,r,n_yrs + k,seas,a,s]
              if(is_centered[p,r,n_yrs + k,seas,a,s]) {
                sigma <- exp(pars$ln_sigmaNAA[data$naa_sigma_blocks[p,r,n_yrs + k,seas,a,s]])
                innovation <- innovation + 0.5 * sigma^2 / ((1 - rho_age^2) * (1 - rho_year^2)) * (1 - known[k,a])
              }
              naa_devs[p,r,k + 1,seas,a,s] <- exp(innovation)
            } # end a loop
          } # end seas loop
        } # end k loop

      } # end s loop
    } # end r loop
  } # end p loop

  return(naa_devs)

} # end function


#' Run the projection inside the objective
#'
#' Builds the inputs to \code{\link{Do_Population_Projection}} from the model's own arrays
#' (the terminal numbers and F, demographics averaged over the terminal years or taken
#' from the years the fit projected, and mean recruitment over the chosen years), and runs
#' the projection under the F option, harvest control rule and constraints stored by
#' \code{\link{Setup_Mod_Projection}}.
#'
#' @param proj_n_yrs,proj_f_opt,proj_f_input,proj_f_ref_pt,proj_b_ref_pt,proj_hcr_function,proj_hcr_scope,proj_F_constraint,proj_catch_input
#'   Projection settings, as stored by \code{Setup_Mod_Projection}.
#' @param proj_refpt_type,proj_refpt_what,proj_spr_x,proj_sex_ratio_f,proj_is_discard_fleet,proj_local_bh_msy_newton_steps,proj_refpt_newton_steps,proj_refpt_log_f_start
#'   Reference point settings, as stored by \code{Setup_Mod_Projection} and passed to
#'   \code{get_refpts_tape} when the reference points are solved inside the model
#'   (\code{proj_f_opt = 4}). A \code{proj_sex_ratio_f} of \code{NULL} uses the model's
#'   own sex ratio averaged over the terminal years (\code{0.5} in a single-sex model).
#' @param proj_n_avg_yrs,proj_sel_opt,proj_move_opt,proj_growth_opt,proj_calc_rec_yrs
#'   Projection settings, as stored by \code{Setup_Mod_Projection}.
#' @param n_yrs,n_pop,n_regions,n_ages,n_sexes,n_seas,n_fish_fleets Model dimensions.
#' @param seasdur,spawn_seas,natal_region,do_recruits_move,move_timing,expm_nsub,t_spawn,rec_model
#'   Model settings.
#' @param NAA,NAA0,Fmort,Rec,natmort,WAA,WAA_fish,MatAA,fish_sel,ret_sel,dmr,Movement,Mrate,sgl_seas_spawning_movement,sexratio,stray_rate,rec_seas_prop,rec_region_prop,R0,h_trans
#'   Model arrays.
#' @param use_spawning_movement Whether \code{sgl_seas_spawning_movement} applies, as in
#'   \code{\link{spawn_move_on}} (default = \code{NULL}).
#' @param move_steps Seasons split into steps (default = \code{NULL}, none), the model's
#'   \code{move_steps} from \code{\link{Get_Movement}}, each step's rates averaged or
#'   extended over the years as \code{Mrate} is.
#' @param rec_devs Multipliers on mean recruitment, from \code{get_proj_rec_devs}.
#' @param naa_devs Multipliers on the projected numbers at age, from
#'   \code{get_proj_naa_devs} (default = \code{NULL}, none).
#' @param proj_recruitment_opt Recruitment \code{rec_devs} multiplies: \code{0} mean
#'   recruitment (default), \code{1} the Beverton-Holt curve, \code{2} the Ricker curve.
#' @param SSB,rec_dd,rec_lag,SR_ref_yr What the curve needs: spawning biomass
#'   \code{[n_pop x n_regions x n_yrs]}, its density dependence and lag, and the year unfished
#'   spawning biomass is taken at. Only used under a curve.
#' @param rec_settle_frac Fraction of each season elapsed when its recruits settle
#'   \code{[n_pop x n_seas]} (default = \code{NULL}, the start of the season).
#' @param rec_pop_prop Each population's proportion of the recruits \code{[n_pop]}, or by year
#'   \code{[n_pop x n_yrs]}, which splits equilibrium recruits by the mean over the terminal
#'   years (default = \code{NULL}).
#' @param cohort_growth Growth followed by cohort, from \code{get_proj_cohort_growth}
#'   (default = \code{NULL}, none).
#'
#' @return Named list: \code{proj_SSB}, \code{proj_Catch}, \code{proj_Catch_reg} (by
#'   region and year, summed over populations, seasons and fleets), \code{proj_F},
#'   \code{proj_F_rule} and \code{proj_Total_Biom}.
#' @keywords internal
#' @noRd
get_internal_projection <- function(proj_n_yrs, proj_f_opt, proj_f_input, proj_f_ref_pt, proj_b_ref_pt,
                                    proj_hcr_function, proj_hcr_scope, proj_F_constraint, proj_catch_input,
                                    proj_refpt_type, proj_refpt_what, proj_spr_x, proj_sex_ratio_f, proj_is_discard_fleet,
                                    proj_local_bh_msy_newton_steps, proj_refpt_newton_steps, proj_refpt_log_f_start,
                                    proj_n_avg_yrs, proj_sel_opt, proj_move_opt, proj_growth_opt, proj_calc_rec_yrs,
                                    n_yrs, n_pop, n_regions, n_ages, n_sexes, n_seas, n_fish_fleets,
                                    seasdur, spawn_seas, natal_region, do_recruits_move, move_timing, expm_nsub, t_spawn, rec_model,
                                    NAA, NAA0, Fmort, Rec, natmort, WAA, WAA_fish, MatAA, fish_sel, ret_sel, dmr,
                                    Movement, Mrate, sgl_seas_spawning_movement, sexratio, stray_rate, rec_seas_prop, rec_region_prop,
                                    R0, h_trans, rec_devs, naa_devs = NULL, rec_settle_frac = NULL, rec_pop_prop = NULL,
                                    use_spawning_movement = NULL, move_steps = NULL,
                                    proj_recruitment_opt = 0, SSB = NULL, rec_dd = NULL, rec_lag = NULL, SR_ref_yr = 1,
                                    cohort_growth = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  avg_yrs <- (n_yrs - proj_n_avg_yrs + 1):n_yrs # terminal years averaged

  # reference points solved on the tape, when the rule reads them
  refpts <- NULL
  if(proj_f_opt == 4) {

    # the female share of recruits the reference points start from, the model's own unless one was given, so an
    # estimated sex ratio and its uncertainty reach them. a one-sex model halves its spawning biomass, so 0.5
    sex_ratio_f <- proj_sex_ratio_f
    if(is.null(sex_ratio_f)) {
      if(n_sexes == 2) {
        sex_ratio_f <- avg_over_years(sexratio[,,,1,drop = FALSE], 3, avg_yrs) # [p, r, 1, 1]
        dim(sex_ratio_f) <- c(n_pop, n_regions)
      } else {
        sex_ratio_f <- array(0.5, dim = c(n_pop, n_regions))
      }
    }

    # and in the year of the stock-recruitment curve
    sex_ratio_curve <- sex_ratio_f
    if(n_sexes == 2) {
      sex_ratio_avg <- avg_over_years(sexratio[,,,1,drop = FALSE], 3, avg_yrs)
      for(r in 1:n_regions) {
        for(p in 1:n_pop) {
          sex_ratio_curve[p,r] <- sex_ratio_f[p,r] * sexratio[p,r,SR_ref_yr,1] / sex_ratio_avg[p,r,1,1]
        } # end p loop
      } # end r loop
    }

    refpts <- get_refpts_tape(refpt_type = proj_refpt_type, refpt_what = proj_refpt_what, SPR_x = proj_spr_x,
                              sex_ratio_f = sex_ratio_f, is_discard_fleet = proj_is_discard_fleet,
                              local_bh_msy_newton_steps = proj_local_bh_msy_newton_steps,
                              newton_steps = proj_refpt_newton_steps, log_F_start = proj_refpt_log_f_start,
                              avg_yrs = avg_yrs, rec_yrs = proj_calc_rec_yrs,
                              n_yrs = n_yrs, n_pop = n_pop, n_regions = n_regions, n_ages = n_ages, n_seas = n_seas, n_fish_fleets = n_fish_fleets,
                              seasdur = seasdur, spawn_seas = spawn_seas, t_spawn = t_spawn, natal_region = natal_region,
                              do_recruits_move = do_recruits_move, move_timing = move_timing, expm_nsub = expm_nsub, rec_model = rec_model,
                              Fmort = Fmort, dmr = dmr, fish_sel = fish_sel, ret_sel = ret_sel, natmort = natmort, WAA = WAA, WAA_fish = WAA_fish, MatAA = MatAA,
                              Movement = Movement, Mrate = Mrate, sgl_seas_spawning_movement = sgl_seas_spawning_movement,
                              use_spawning_movement = use_spawning_movement,
                              stray_rate = stray_rate, rec_seas_prop = rec_seas_prop, rec_region_prop = rec_region_prop,
                              Rec = Rec, R0 = R0, rec_pop_prop = rec_pop_prop, h_trans = h_trans, move_steps = move_steps, rec_dd = rec_dd,
                              SR_ref_yr = SR_ref_yr, sex_ratio_curve = sex_ratio_curve, rec_settle_frac = rec_settle_frac)
  }

  # terminal state
  terminal_NAA <- NAA[,,n_yrs,,,,drop = FALSE]
  dim(terminal_NAA) <- c(n_pop, n_regions, n_seas, n_ages, n_sexes)
  terminal_NAA0 <- NAA0[,,n_yrs,,,,drop = FALSE]
  dim(terminal_NAA0) <- c(n_pop, n_regions, n_seas, n_ages, n_sexes)
  terminal_F <- Fmort[,n_yrs,,,drop = FALSE]
  dim(terminal_F) <- c(n_regions, n_seas, n_fish_fleets)
  last_fished <- get_F_split(Fmort, dmr = dmr) # split of F and discard mortality by region, season and fleet
  recruitment <- Rec[,,proj_calc_rec_yrs,drop = FALSE] # the years mean recruitment is taken over

  # demographics over the projection years. growth followed by cohort fills its years in as the projection reaches them
  if(proj_growth_opt == 1 || !is.null(cohort_growth)) {
    WAA_p <- average_proj_years(WAA, 3, avg_yrs, n_yrs, proj_n_yrs)
  } else {
    WAA_p <- extended_proj_years(WAA, 3, n_yrs, proj_n_yrs)
  }
  if(proj_growth_opt == 1 || !is.null(cohort_growth)) {
    WAA_fish_p <- average_proj_years(WAA_fish, 3, avg_yrs, n_yrs, proj_n_yrs)
  } else {
    WAA_fish_p <- extended_proj_years(WAA_fish, 3, n_yrs, proj_n_yrs)
  }
  MatAA_p <- average_proj_years(MatAA, 3, avg_yrs, n_yrs, proj_n_yrs)
  natmort_p <- average_proj_years(natmort, 3, avg_yrs, n_yrs, proj_n_yrs)
  sexratio_p <- average_proj_years(sexratio, 3, avg_yrs, n_yrs, proj_n_yrs)
  stray_rate_p <- average_proj_years(stray_rate, 2, avg_yrs, n_yrs, proj_n_yrs)
  sgl_seas_p <- average_proj_years(sgl_seas_spawning_movement, 4, avg_yrs, n_yrs, proj_n_yrs)
  if(proj_sel_opt == 1) {
    fish_sel_p <- average_proj_years(fish_sel, 3, avg_yrs, n_yrs, proj_n_yrs)
  } else {
    fish_sel_p <- extended_proj_years(fish_sel, 3, n_yrs, proj_n_yrs)
  }
  if(proj_sel_opt == 1) {
    ret_sel_p <- average_proj_years(ret_sel, 3, avg_yrs, n_yrs, proj_n_yrs)
  } else {
    ret_sel_p <- extended_proj_years(ret_sel, 3, n_yrs, proj_n_yrs)
  }
  if(proj_move_opt == 1) {
    Movement_p <- average_proj_years(Movement, 4, avg_yrs, n_yrs, proj_n_yrs)
  } else {
    Movement_p <- extended_proj_years(Movement, 4, n_yrs, proj_n_yrs)
  }
  Mrate_p <- NULL
  if(move_timing == 2) Mrate_p <- if(proj_move_opt == 1) average_proj_years(Mrate, 4, avg_yrs, n_yrs, proj_n_yrs) else extended_proj_years(Mrate, 4, n_yrs, proj_n_yrs)
  Mrate_step_p <- NULL # each step's rates the same way, if seasons are split into steps
  if(move_timing == 2 && !is.null(move_steps)) {
    if(proj_move_opt == 1) {
      Mrate_step_p <- average_proj_years(move_steps$Mrate, 4, avg_yrs, n_yrs, proj_n_yrs)
    } else {
      Mrate_step_p <- extended_proj_years(move_steps$Mrate, 4, n_yrs, proj_n_yrs)
    }
  }

  # the model's stock-recruitment curve. unfished spawning biomass per recruit is taken at the fit's reference year
  srr_opt <- NULL
  if(proj_recruitment_opt > 0) {
    no_F <- array(0, dim = c(n_regions, n_seas, n_fish_fleets)) # unfished, so the fleets only need the right shape
    srr_opt <- list(
      rec_dd = rec_dd,
      rec_lag = rec_lag,
      R0 = R0,
      h = h_trans,
      rec_region_prop = rec_region_prop,
      rec_seas_prop = avg_rec_seas_prop(rec_seas_prop, SR_ref_yr),
      SSB = SSB,
      WAA = array(WAA[,,SR_ref_yr,,,1], dim = c(n_pop, n_regions, n_seas, n_ages)),
      MatAA = array(MatAA[,,SR_ref_yr,,,1], dim = c(n_pop, n_regions, n_seas, n_ages)),
      natmort = array(natmort[,,SR_ref_yr,,,1], dim = c(n_pop, n_regions, n_seas, n_ages)),
      Movement = array(Movement[,,,SR_ref_yr,,,1], dim = c(n_pop, n_regions, n_regions, n_seas, n_ages)),
      Mrate = if(move_timing == 2) array(Mrate[,,,SR_ref_yr,,,1], dim = c(n_pop, n_regions, n_regions, n_seas, n_ages)) else NULL,
      stray_rate = array(stray_rate[,SR_ref_yr], dim = n_pop),
      stray_rate_yrs = stray_rate,
      sex_ratio_f = if(n_sexes == 1) array(0.5, dim = c(n_pop, n_regions)) else array(sexratio[,,SR_ref_yr,1], dim = c(n_pop, n_regions)),
      sgl_seas_spawning_movement = array(sgl_seas_spawning_movement[,,,SR_ref_yr,,1], dim = c(n_pop, n_regions, n_regions, n_ages)),
      fish_sel = array(0, dim = c(n_pop, n_regions, n_seas, n_ages, n_fish_fleets)),
      ret_sel = array(0, dim = c(n_pop, n_regions, n_seas, n_ages, n_fish_fleets)),
      dmr = no_F,
      init_F = no_F
    )
    if(!is.null(Mrate_step_p)) {
      srr_opt$move_steps <- list(
        seas = move_steps$seas,
        len = move_steps$len,
        Mrate = array(move_steps$Mrate[,,,SR_ref_yr,,,1], dim = c(n_pop, n_regions, n_regions, length(move_steps$len), n_ages))
      )
    } # end if seasons are split into steps
  } # end if recruitment is from the curve

  # fishing mortality by region and year, or the reference points the rule reads
  f_proj <- array(0, dim = c(n_regions, proj_n_yrs))
  b_proj <- array(0, dim = c(n_pop, n_regions, proj_n_yrs))
  if(proj_f_opt == 1) {
    for(r in 1:n_regions) {
      for(seas in 1:n_seas) {
        for(f in 1:n_fish_fleets) {
          f_proj[r,] <- f_proj[r,] + Fmort[r,n_yrs,seas,f] # terminal total F
        } # end f loop
      } # end seas loop
    } # end r loop
  }
  if(proj_f_opt == 2) f_proj <- f_proj + proj_f_input[,c(seq_len(proj_n_yrs)[-1], proj_n_yrs),drop = FALSE] # f_ref_pt[r,y] sets F in year y + 1
  if(proj_f_opt == 3) {
    f_proj <- f_proj + proj_f_ref_pt
    b_proj <- b_proj + proj_b_ref_pt
  }
  if(proj_f_opt == 4) {
    for(y in 1:proj_n_yrs) {
      f_proj[,y] <- refpts$f_ref_pt # the same reference points in every projection year
      b_proj[,,y] <- refpts$b_ref_pt
    } # end y loop
  }
  # with no rule, every year is fished at the F reference point, which is the input F path
  has_rule <- proj_f_opt %in% c(3, 4) && !is.null(proj_hcr_function)
  rule_opt <- if(has_rule) (if(proj_hcr_scope == 2) "HCR_global" else "HCR") else "Input"
  fmort_opt <- if(is.null(proj_catch_input)) rule_opt else "Catch" # years with catch given are solved for F, the rest fished under rule_opt
  rule <- proj_hcr_function

  out <- Do_Population_Projection(n_proj_yrs = proj_n_yrs,
                                  n_pop = n_pop,
                                  n_regions = n_regions,
                                  n_ages = n_ages,
                                  n_sexes = n_sexes,
                                  n_seas = n_seas,
                                  n_fish_fleets = n_fish_fleets,
                                  seasdur = seasdur,
                                  spawn_seas = spawn_seas,
                                  natal_region = natal_region,
                                  do_recruits_move = do_recruits_move,
                                  rec_seas_prop = avg_rec_seas_prop(rec_seas_prop, avg_yrs),
                                  rec_settle_frac = rec_settle_frac,
                                  rec_dd = rec_dd,
                                  t_spawn = t_spawn,
                                  sexratio = sexratio_p,
                                  stray_rate = stray_rate_p,
                                  recruitment = recruitment,
                                  terminal_NAA = terminal_NAA,
                                  terminal_NAA0 = terminal_NAA0,
                                  terminal_F = terminal_F,
                                  natmort = natmort_p,
                                  WAA = WAA_p,
                                  WAA_fish = WAA_fish_p,
                                  MatAA = MatAA_p,
                                  fish_sel = fish_sel_p,
                                  ret_sel = ret_sel_p,
                                  dmr = last_fished$dmr,
                                  Movement = Movement_p,
                                  Mrate = Mrate_p,
                                  move_steps = if(is.null(Mrate_step_p)) NULL else list(seas = move_steps$seas, len = move_steps$len, Mrate = Mrate_step_p),
                                  sgl_seas_spawning_movement = sgl_seas_p,
                                  use_spawning_movement = use_spawning_movement,
                                  move_timing = move_timing,
                                  expm_nsub = expm_nsub,
                                  f_ref_pt = f_proj,
                                  b_ref_pt = b_proj,
                                  HCR_function = rule,
                                  recruitment_opt = c("mean_rec", "bh_rec", "ricker_rec")[proj_recruitment_opt + 1],
                                  srr_opt = srr_opt,
                                  fmort_opt = fmort_opt,
                                  catch_input = proj_catch_input,
                                  catch_fallback_opt = rule_opt,
                                  rec_devs = rec_devs,
                                  naa_devs = naa_devs,
                                  F_constraint = proj_F_constraint,
                                  F_split = last_fished$F_split,
                                  cohort_growth = cohort_growth)

  # catch by region and year, summed over populations, seasons and fleets
  proj_Catch_reg <- array(0, dim = c(n_regions, proj_n_yrs))
  for(r in 1:n_regions) {
    for(y in 1:proj_n_yrs) {
      proj_Catch_reg[r,y] <- sum(out$proj_Catch[,r,y,,])
    } # end y loop
  } # end r loop

  # spawning biomass over its target by region and year, populations summed, what the rule reads
  proj_status <- array(0, dim = c(n_regions, proj_n_yrs))
  if(proj_f_opt %in% c(3, 4)) {
    for(r in 1:n_regions) {
      for(y in 1:proj_n_yrs) {
        if(sum(ad_value(b_proj[,r,y])) > 0) proj_status[r,y] <- sum(out$proj_SSB[,r,y]) / sum(b_proj[,r,y]) # 0 where nothing ever spawns
      } # end y loop
    } # end r loop
  }

  return(list(proj_SSB = out$proj_SSB,
              proj_Catch = out$proj_Catch,
              proj_Catch_reg = proj_Catch_reg,
              proj_F = out$proj_F,
              proj_F_rule = out$proj_F_rule,
              proj_Total_Biom = out$proj_Total_Biom,
              proj_NAA = out$proj_NAA,
              proj_status = proj_status,
              refpts = refpts))

} # end get_internal_projection


#' Newton steps from a solved reference point, so it changes with the estimates
#'
#' \code{nlminb} finds the reference point's log F on plain numbers, so the model treats
#' it as a fixed value. These Newton steps start from that solution and use the model's
#' own quantities, with the gradient and Hessian of the objective from central
#' differences, so the model can differentiate each step. At the minimum a step does not
#' change the value, but its derivative is the derivative of the minimizing log F with
#' respect to the model's parameters (the implicit function theorem). The first step gives
#' that derivative, and the second removes the rounding left by \code{nlminb}.
#'
#' @param objective Function of \code{(log_F, data_list)} returning the value to minimize.
#' @param log_F Starting log F from \code{nlminb}, one F per region under local MSY, and
#'   one shared F otherwise.
#' @param data_list Data the objective uses, including the model's own quantities.
#' @param n_steps Number of Newton steps.
#' @param h Central difference step on \code{log_F}.
#' @param log_F_floor Value below which a log F is taken as no fishing, where the
#'   objective is flat and a step has no meaning, so it is left at the \code{nlminb}
#'   solution (default = \code{log(1e-6)}), as is one at \code{max_ref_F}.
#' @return \code{log_F} after the steps.
#' @keywords internal
#' @noRd
refine_refpt_log_F <- function(objective, log_F, data_list, n_steps, h, log_F_floor = log(1e-6)) {

  "[<-" <- RTMB::ADoverload("[<-") # so model quantities can be written into log_F and the arrays below

  # only the F's with fishing are stepped; one left at zero fishing or at the largest F keeps the plain solve's answer
  fished <- which(ad_value(log_F) > log_F_floor & ad_value(log_F) < log(max_ref_F))
  n_fished <- length(fished)
  if(n_fished == 0) return(log_F)

  for(step in seq_len(n_steps)) {

    # the objective at the current log F, and its slope and curvature in each fished component
    obj_center <- objective(log_F, data_list)
    gradient <- rep(0, n_fished)
    hessian <- matrix(0, n_fished, n_fished)

    for(i in 1:n_fished) {

      # log F with component i moved up, and down, by h
      log_F_up_i <- log_F
      log_F_up_i[fished[i]] <- log_F_up_i[fished[i]] + h
      log_F_down_i <- log_F
      log_F_down_i[fished[i]] <- log_F_down_i[fished[i]] - h
      obj_up_i <- objective(log_F_up_i, data_list)
      obj_down_i <- objective(log_F_down_i, data_list)

      # central differences, with the slope from the two sides, the curvature from the two sides and the center
      gradient[i] <- (obj_up_i - obj_down_i) / (2 * h)
      hessian[i,i] <- (obj_up_i - 2 * obj_center + obj_down_i) / h^2

      # cross curvature with each earlier component j, from moving i and j up or down together
      for(j in seq_len(i - 1)) {
        log_F_up_i_up_j <- log_F_up_i
        log_F_up_i_up_j[fished[j]] <- log_F_up_i_up_j[fished[j]] + h
        log_F_up_i_down_j <- log_F_up_i
        log_F_up_i_down_j[fished[j]] <- log_F_up_i_down_j[fished[j]] - h
        log_F_down_i_up_j <- log_F_down_i
        log_F_down_i_up_j[fished[j]] <- log_F_down_i_up_j[fished[j]] + h
        log_F_down_i_down_j <- log_F_down_i
        log_F_down_i_down_j[fished[j]] <- log_F_down_i_down_j[fished[j]] - h
        hessian[i,j] <- (objective(log_F_up_i_up_j, data_list) - objective(log_F_up_i_down_j, data_list) - objective(log_F_down_i_up_j, data_list) + objective(log_F_down_i_down_j, data_list)) / (4 * h^2)
        hessian[j,i] <- hessian[i,j] # the hessian is symmetric
      } # end j loop

    } # end i loop

    # newton step, the gradient scaled by the inverse curvature, taken off log F
    log_F[fished] <- log_F[fished] - solve(hessian, gradient)

  } # end step loop

  return(log_F)

} # end refine_refpt_log_F


#' Solve a reference point inside the model
#'
#' Finds the minimizing log F on plain numbers with \code{nlminb}, as
#' \code{\link{Get_Reference_Points}} does, and then refines it with
#' \code{refine_refpt_log_F} using the model's own quantities, so the reference point has
#' a derivative with respect to everything in \code{data_list}.
#'
#' @param quantities One of the \code{*_quantities} functions (e.g.,
#'   \code{single_region_SPR_quantities}).
#' @param data_list Data used by \code{quantities}, including the model's own quantities.
#' @param log_F_start Starting log F for \code{nlminb}.
#' @param newton_steps Number of Newton steps after \code{nlminb} (default = \code{2}).
#' @param h Central difference step on log F (default = \code{1e-4}).
#' @return The list from \code{quantities} at the solution, plus \code{log_F}.
#' @keywords internal
#' @noRd
solve_refpt_tape <- function(quantities, data_list, log_F_start, newton_steps = 2, h = 1e-4) {

  # the minimizing log F on plain numbers. inside the model the core returns model quantities even from plain
  # inputs, so the objective nlminb sees is read through ad_value
  data_plain <- ad_value(data_list)
  objective_plain <- function(log_F) ad_value(quantities(log_F, data_plain)$obj_fun)
  plain_solve <- search_log_F(objective_plain, log_F_start)

  # refined with newton steps on the model's own quantities, which gives the reference point its derivative
  objective_model <- function(log_F, model_data) quantities(log_F, model_data)$obj_fun
  log_F <- refine_refpt_log_F(objective_model, plain_solve$par, data_list, newton_steps, h)

  # every quantity the core reports, at the refined log F
  out <- quantities(log_F, data_list)
  out$log_F <- log_F
  return(out)

} # end solve_refpt_tape


#' Reference points from the model's own arrays
#'
#' Solves the reference points inside the model, so their uncertainty is included in the
#' projection. The data list for each solver is built as in
#' \code{\link{Get_Reference_Points}}, but from the model's arrays rather than a fitted
#' report, and solved with \code{solve_refpt_tape}. Demographics are the female values
#' averaged over \code{avg_yrs} (and those of every sex for the yield of the MSY options),
#' and a reference F is split among seasons and fleets as in the terminal year (see
#' \code{get_F_split}).
#'
#' A biomass reference point is spawning biomass per recruit at the solved F times a
#' recruitment, which is mean recruitment over \code{rec_yrs} for the SPR options, and equilibrium
#' recruitment from the stock-recruitment relationship for the MSY options. The unfished
#' forms use F = 0. The population forms add the fish that other populations stray into a
#' population's natal region.
#'
#' @param refpt_type Reference point type: \code{1} = single region, \code{2} =
#'   multi-region.
#' @param refpt_what Reference point, in the order of \code{Get_Reference_Points}:
#'   \code{1} = SPR, \code{2} = MSY, \code{3} = independent_SPR, \code{4} =
#'   independent_MSY, \code{5} = global_SPR, \code{6} = global_MSY, \code{7} = local_MSY.
#' @param SPR_x Target spawning potential ratio.
#' @param sex_ratio_f Female fraction of recruits \code{[n_pop x n_regions]}.
#' @param is_discard_fleet Whether each fleet is a discard fleet \code{[n_fish_fleets]}.
#' @param local_bh_msy_newton_steps Number of inner Newton steps for \code{"local_MSY"}.
#' @param newton_steps,log_F_start Passed to \code{solve_refpt_tape}.
#' @param avg_yrs Terminal years averaged over.
#' @param rec_yrs Years mean recruitment is taken over.
#' @param n_yrs,n_pop,n_regions,n_ages,n_seas,n_fish_fleets,seasdur,spawn_seas,t_spawn,natal_region,do_recruits_move,move_timing,expm_nsub,rec_model
#'   Model dimensions and settings.
#' @param Fmort,dmr,fish_sel,ret_sel,natmort,WAA,WAA_fish,MatAA,Movement,Mrate,sgl_seas_spawning_movement,stray_rate,rec_seas_prop,rec_region_prop,Rec,R0,h_trans
#'   Model arrays.
#' @param use_spawning_movement Whether \code{sgl_seas_spawning_movement} applies, as in
#'   \code{\link{spawn_move_on}} (default = \code{NULL}).
#' @param move_steps Seasons split into steps (default = \code{NULL}, none), the model's
#'   \code{move_steps} from \code{\link{Get_Movement}}, each step's rates averaged or
#'   extended over the years as \code{Mrate} is.
#' @param rec_dd Density dependence of the curve, \code{0} local and \code{1} global (default =
#'   \code{NULL}, local).
#' @param SR_ref_yr Year index of the curve's unfished spawning biomass per recruit (default =
#'   \code{1}).
#' @param sex_ratio_curve Female fraction of recruits in that year (default =
#'   \code{sex_ratio_f}).
#' @param rec_settle_frac Fraction of each season elapsed when its recruits settle
#'   \code{[n_pop x n_seas]} (default = \code{NULL}, the start of the season).
#' @param rec_pop_prop Each population's proportion of the recruits \code{[n_pop]}, or by year
#'   \code{[n_pop x n_yrs]}, which splits equilibrium recruits by the mean over the terminal
#'   years (default = \code{NULL}).
#' @return List with \code{f_ref_pt} \code{[n_regions]}, and \code{b_ref_pt},
#'   \code{virgin_b_ref_pt}, \code{pop_b_ref_pt} and \code{virgin_pop_b_ref_pt}, each
#'   \code{[n_pop x n_regions]}.
#' @keywords internal
#' @noRd
get_refpts_tape <- function(refpt_type, refpt_what, SPR_x, sex_ratio_f, is_discard_fleet, local_bh_msy_newton_steps,
                            newton_steps, log_F_start, avg_yrs, rec_yrs,
                            n_yrs, n_pop, n_regions, n_ages, n_seas, n_fish_fleets, seasdur, spawn_seas, t_spawn,
                            natal_region, do_recruits_move, move_timing, expm_nsub, rec_model,
                            Fmort, dmr, fish_sel, ret_sel, natmort, WAA, WAA_fish, MatAA, Movement, Mrate, sgl_seas_spawning_movement,
                            stray_rate, rec_seas_prop, rec_region_prop, Rec, R0, h_trans, use_spawning_movement = NULL,
                            move_steps = NULL, rec_dd = NULL, SR_ref_yr = 1, sex_ratio_curve = sex_ratio_f, rec_settle_frac = NULL, rec_pop_prop = NULL) {

  "[<-" <- RTMB::ADoverload("[<-") # so model quantities can be written into the plain containers below

  # the option by name, so the branches below read as Get_Reference_Points' options
  what <- c("SPR", "MSY", "independent_SPR", "independent_MSY", "global_SPR", "global_MSY", "local_MSY")[refpt_what]

  # how many populations have each region as their natal region, which shares out the strays arriving there
  n_pop_in_region <- rep(0, n_regions)
  for(p in 1:n_pop) {
    n_pop_in_region[natal_region[p]] <- n_pop_in_region[natal_region[p]] + 1
  } # end p loop

  # whether every population is on one stock-recruit curve, which reads the spawning biomass of them all
  pool_pops <- n_pop > 1 && isTRUE(rec_dd == 1)

  # recruitment proportions by season, averaged over the terminal years, and in the year of the curve
  rec_seas_prop_curve <- avg_rec_seas_prop(rec_seas_prop, SR_ref_yr)
  rec_seas_prop <- avg_rec_seas_prop(rec_seas_prop, avg_yrs)

  # R0 split over populations by their mean proportions in those years. the curve keeps the split without deviations
  R0_avg_split <- split_R0_by_pop(R0, rec_pop_prop, avg_yrs)

  # females' demographics (sex 1) averaged over the terminal years. every dim is kept, so the year and sex dims
  # of length one are dropped below, in the shape each solver reads
  fish_sel_avg <- avg_over_years(fish_sel[,,,,,1,,drop = FALSE], 3, avg_yrs) # [p, r, 1, seas, a, 1, f]
  ret_sel_avg <- avg_over_years(ret_sel[,,,,,1,,drop = FALSE], 3, avg_yrs)
  natmort_avg <- avg_over_years(natmort[,,,,,1,drop = FALSE], 3, avg_yrs) # [p, r, 1, seas, a, 1]
  WAA_avg <- avg_over_years(WAA[,,,,,1,drop = FALSE], 3, avg_yrs)
  MatAA_avg <- avg_over_years(MatAA[,,,,,1,drop = FALSE], 3, avg_yrs)
  Movement_avg <- avg_over_years(Movement[,,,,,,1,drop = FALSE], 4, avg_yrs) # [p, r, r, 1, seas, a, 1]
  Mrate_avg <- if(move_timing == 2) avg_over_years(Mrate[,,,,,,1,drop = FALSE], 4, avg_yrs) else Movement_avg * 0
  # each step's rates, if seasons are split
  if(move_timing == 2 && !is.null(move_steps)) {
    Mrate_step_avg <- avg_over_years(move_steps$Mrate[,,,,,,1,drop = FALSE], 4, avg_yrs)
  } else {
    Mrate_step_avg <- NULL
  }
  sgl_seas_avg <- avg_over_years(sgl_seas_spawning_movement[,,,,,1,drop = FALSE], 4, avg_yrs) # [p, r, r, 1, a, 1]
  stray_rate_avg <- avg_over_years(stray_rate, 2, avg_yrs) # [p, 1]
  dim(stray_rate_avg) <- n_pop

  # share of each region's F by season and fleet, and their discard mortality
  last_fished <- get_F_split(Fmort, dmr = dmr, what = what, is_discard_fleet = is_discard_fleet)
  F_split <- last_fished$F_split
  dmr_terminal <- last_fished$dmr

  # mean recruitment by population and region, which turns spawning biomass per recruit into a biomass target
  mean_rec <- avg_over_years(Rec, 3, rec_yrs) # [p, r, 1]
  dim(mean_rec) <- c(n_pop, n_regions)

  # unfished spawning biomass of the fitted curve, which comes from SR_ref_yr and not from the years averaged above
  curve_SB0_at <- function(regions) {
    get_curve_SB0(
      regions = regions,
      SR_ref_yr = SR_ref_yr,
      R0 = R0,
      rec_region_prop = rec_region_prop,
      rec_seas_prop = rec_seas_prop_curve,
      rec_settle_frac = rec_settle_frac,
      sex_ratio_f = sex_ratio_curve,
      WAA = WAA,
      MatAA = MatAA,
      natmort = natmort,
      Movement = Movement,
      Mrate = Mrate,
      sgl_seas_spawning_movement = sgl_seas_spawning_movement,
      stray_rate = stray_rate,
      natal_region = natal_region,
      n_pop_in_region = n_pop_in_region,
      use_spawning_movement = use_spawning_movement,
      do_recruits_move = do_recruits_move,
      move_timing = move_timing,
      expm_nsub = expm_nsub,
      t_spawn = t_spawn,
      spawn_seas = spawn_seas,
      seasdur = seasdur,
      move_steps = move_steps,
      pool_pops = pool_pops
    )
  }

  # what MSY's yield is made of, the landings of every sex at fishery weights
  landings_inputs_at <- function(regions) {
    list(
      regions = regions,
      avg_yrs = avg_yrs,
      F_split = F_split,
      dmr = dmr_terminal,
      sex_ratio_f = sex_ratio_f,
      rec_seas_prop = rec_seas_prop,
      rec_settle_frac = rec_settle_frac,
      is_discard_fleet = is_discard_fleet,
      fish_sel = fish_sel,
      ret_sel = ret_sel,
      natmort = natmort,
      WAA_fish = WAA_fish,
      Movement = Movement,
      Mrate = Mrate,
      do_recruits_move = do_recruits_move,
      move_timing = move_timing,
      expm_nsub = expm_nsub,
      seasdur = seasdur,
      move_steps = move_steps
    )
  }

  # one region's arrays in the shape the single region solvers read, with no region, year or sex dims
  single_region_data <- function(r) {
    refpt_data <- list(rec_model = rec_model, t_spawn = t_spawn, n_seas = n_seas, seasdur = seasdur, spawn_seas = spawn_seas,
                       n_pop = n_pop, n_ages = n_ages, natal_region = natal_region, n_pop_in_region = n_pop_in_region,
                       SPR_x = SPR_x, newton_steps = local_bh_msy_newton_steps, pool_pops = pool_pops)
    refpt_data$F_fract_flt <- F_split[r,,]
    dim(refpt_data$F_fract_flt) <- c(n_seas, n_fish_fleets)
    refpt_data$dmr <- dmr_terminal[r,,]
    dim(refpt_data$dmr) <- c(n_seas, n_fish_fleets)
    refpt_data$fish_sel <- fish_sel_avg[,r,1,,,1,,drop = FALSE]
    dim(refpt_data$fish_sel) <- c(n_pop, n_seas, n_ages, n_fish_fleets)
    refpt_data$ret_sel <- ret_sel_avg[,r,1,,,1,,drop = FALSE]
    dim(refpt_data$ret_sel) <- c(n_pop, n_seas, n_ages, n_fish_fleets)
    refpt_data$natmort <- natmort_avg[,r,1,,,1,drop = FALSE]
    dim(refpt_data$natmort) <- c(n_pop, n_seas, n_ages)
    refpt_data$WAA <- WAA_avg[,r,1,,,1,drop = FALSE]
    dim(refpt_data$WAA) <- c(n_pop, n_seas, n_ages)
    refpt_data$MatAA <- MatAA_avg[,r,1,,,1,drop = FALSE]
    dim(refpt_data$MatAA) <- c(n_pop, n_seas, n_ages)
    refpt_data$sex_ratio_f <- sex_ratio_f[,r]
    dim(refpt_data$sex_ratio_f) <- n_pop
    refpt_data$stray_rate <- stray_rate_avg
    refpt_data$rec_seas_prop <- rec_seas_prop
    dim(refpt_data$rec_seas_prop) <- c(n_pop, n_seas)
    refpt_data$rec_settle_frac <- rec_settle_frac
    refpt_data$h <- h_trans[,r]
    dim(refpt_data$h) <- n_pop
    refpt_data$R0 <- if(refpt_type == 1) R0_avg_split else R0_avg_split * rec_region_prop[,r] # unfished recruitment, this region's share when regions are solved apart
    dim(refpt_data$R0) <- n_pop
    return(refpt_data)
  }

  # every region's arrays in the shape the spatial solvers read, with no year or sex dims, and under drop_pop no
  # population dim either, for the solvers written for one population
  spatial_data <- function(drop_pop) {
    pop_dim <- if(drop_pop) NULL else n_pop
    refpt_data <- list(rec_model = rec_model, t_spawn = t_spawn, n_seas = n_seas, seasdur = seasdur, spawn_seas = spawn_seas,
                       n_pop = n_pop, n_ages = n_ages, n_regions = n_regions, natal_region = natal_region, n_pop_in_region = n_pop_in_region,
                       SPR_x = SPR_x, move_timing = move_timing, expm_nsub = expm_nsub,
                       do_recruits_move = do_recruits_move, newton_steps = local_bh_msy_newton_steps, pool_pops = pool_pops)
    refpt_data$F_fract_flt <- F_split
    refpt_data$dmr <- dmr_terminal
    refpt_data$fish_sel <- fish_sel_avg
    dim(refpt_data$fish_sel) <- c(n_pop, n_regions, n_seas, n_ages, n_fish_fleets)
    refpt_data$ret_sel <- ret_sel_avg
    dim(refpt_data$ret_sel) <- c(n_pop, n_regions, n_seas, n_ages, n_fish_fleets)
    refpt_data$natmort <- natmort_avg
    dim(refpt_data$natmort) <- c(pop_dim, n_regions, n_seas, n_ages)
    refpt_data$WAA <- WAA_avg
    dim(refpt_data$WAA) <- c(pop_dim, n_regions, n_seas, n_ages)
    refpt_data$MatAA <- MatAA_avg
    dim(refpt_data$MatAA) <- c(pop_dim, n_regions, n_seas, n_ages)
    refpt_data$Movement <- Movement_avg
    dim(refpt_data$Movement) <- c(pop_dim, n_regions, n_regions, n_seas, n_ages)
    refpt_data$Mrate <- Mrate_avg
    dim(refpt_data$Mrate) <- c(pop_dim, n_regions, n_regions, n_seas, n_ages)
    if(!is.null(Mrate_step_avg)) {
      dim(Mrate_step_avg) <- c(pop_dim, n_regions, n_regions, length(move_steps$len), n_ages)
      refpt_data$move_steps <- list(seas = move_steps$seas, len = move_steps$len, Mrate = Mrate_step_avg) # the steps and their rates
    }
    refpt_data$sgl_seas_spawning_movement <- sgl_seas_avg
    dim(refpt_data$sgl_seas_spawning_movement) <- c(n_pop, n_regions, n_regions, n_ages)
    refpt_data$use_spawning_movement <- use_spawning_movement
    refpt_data$sex_ratio_f <- sex_ratio_f
    dim(refpt_data$sex_ratio_f) <- c(pop_dim, n_regions)
    refpt_data$rec_seas_prop <- rec_seas_prop
    dim(refpt_data$rec_seas_prop) <- c(pop_dim, n_seas)
    if(!is.null(rec_settle_frac)) refpt_data$rec_settle_frac <- array(rec_settle_frac, dim = c(pop_dim, n_seas))
    refpt_data$stray_rate <- stray_rate_avg
    refpt_data$h <- h_trans
    dim(refpt_data$h) <- c(pop_dim, n_regions)
    refpt_data$R0 <- R0_avg_split
    refpt_data$rec_region_prop <- rec_region_prop
    dim(refpt_data$rec_region_prop) <- c(pop_dim, n_regions)
    return(refpt_data)
  }

  # a population's effective spawning biomass at region r, which is its own spawning biomass per recruit times its
  # recruitment, plus what each other population strays there, its stray rate shared among the populations
  # of the same natal region. on one curve it is that of every population over the regions of spawn_per_rec
  effective_biomass <- function(p_home, r, spawn_per_rec, rec) {
    if(pool_pops) return(sum(spawn_per_rec * rec)) # rec is recycled over regions
    biomass <- spawn_per_rec[p_home] * rec[p_home]
    for(p_stray in 1:n_pop) {
      if(p_stray == p_home) next
      stray_share <- stray_rate_avg[p_stray] / n_pop_in_region[natal_region[p_home]]
      biomass <- biomass + stray_share * spawn_per_rec[p_stray] * rec[p_stray]
    } # end p_stray loop
    return(biomass)
  }

  f_ref_pt <- rep(0, n_regions)
  b_ref_pt <- virgin_b_ref_pt <- pop_b_ref_pt <- virgin_pop_b_ref_pt <- array(0, dim = c(n_pop, n_regions))

  # one region, or each region on its own, with the single region solvers, region by region
  if(what %in% c("SPR", "MSY", "independent_SPR", "independent_MSY")) {

    for(r in 1:n_regions) {

      refpt_data <- single_region_data(r)

      # F at the target SPR with mean recruitment, or F at maximum yield with its equilibrium recruitment
      if(what %in% c("SPR", "independent_SPR")) {
        if(pool_pops) refpt_data$pop_rec_prop <- mean_rec[,r] / sum(mean_rec[,r]) # one stock, so its SPR weights each population by its recruits
        solved <- solve_refpt_tape(single_region_SPR_quantities, refpt_data, log_F_start, newton_steps)
        f_ref_pt[r] <- solved$F_x
        rec_fished <- rec_unfished <- mean_rec[,r]
      } else {
        curve_SB0 <- curve_SB0_at(r)
        dim(curve_SB0) <- NULL
        refpt_data$curve_SB0 <- curve_SB0
        refpt_data$landings_inputs <- landings_inputs_at(r)
        solved <- solve_refpt_tape(single_region_Fmsy_quantities, refpt_data, log_F_start, newton_steps)
        f_ref_pt[r] <- solved$Fmsy
        rec_fished <- solved$Req
        rec_unfished <- solved$Req0
      }

      # spawning biomass per recruit times recruitment, fished at the reference F and unfished
      b_ref_pt[,r] <- solved$SB * rec_fished
      virgin_b_ref_pt[,r] <- solved$SB0 * rec_unfished

      # each population's effective biomass in this region, with the others' strays
      for(p_home in 1:n_pop) {
        pop_b_ref_pt[p_home,r] <- effective_biomass(p_home, r, solved$SB, rec_fished)
        virgin_pop_b_ref_pt[p_home,r] <- effective_biomass(p_home, r, solved$SB0, rec_unfished)
      } # end p_home loop

    } # end r loop

    # one population has one natal region, so its effective biomass is the total over regions
    if(n_pop == 1) {
      pop_b_ref_pt[] <- 0
      virgin_pop_b_ref_pt[] <- 0
      pop_b_ref_pt[1,1] <- sum(b_ref_pt)
      virgin_pop_b_ref_pt[1,1] <- sum(virgin_b_ref_pt)
    }

  } # end single region solvers

  # one F shared by every region, at the target SPR
  if(what == "global_SPR") {

    refpt_data <- spatial_data(drop_pop = FALSE)
    total_mean_rec <- rep(0, n_pop)
    for(p in 1:n_pop) {
      total_mean_rec[p] <- sum(mean_rec[p,])
    } # end p loop
    refpt_data$rec_region_prop <- mean_rec / total_mean_rec # where recruits settle, read off the fit's own recruitment
    if(pool_pops) refpt_data$pop_rec_prop <- total_mean_rec / sum(total_mean_rec) # one stock, so its SPR weights each population by its recruits
    solved <- solve_refpt_tape(global_SPR_quantities, refpt_data, log_F_start, newton_steps)

    # spawning biomass per recruit by region times each population's total mean recruitment
    f_ref_pt[] <- solved$F_x
    for(r in 1:n_regions) {
      b_ref_pt[,r] <- solved$SB[,r] * total_mean_rec
      virgin_b_ref_pt[,r] <- solved$SB0[,r] * total_mean_rec
    } # end r loop

    # each population's effective biomass at its natal region; one population's is the total over regions
    if(n_pop > 1) {
      for(p_home in 1:n_pop) {
        r_natal <- natal_region[p_home]
        pop_b_ref_pt[p_home,r_natal] <- effective_biomass(p_home, r_natal, solved$SB[,if(pool_pops) 1:n_regions else r_natal], total_mean_rec)
        virgin_pop_b_ref_pt[p_home,r_natal] <- effective_biomass(p_home, r_natal, solved$SB0[,if(pool_pops) 1:n_regions else r_natal], total_mean_rec)
      } # end p_home loop
    } else {
      pop_b_ref_pt[1,1] <- sum(b_ref_pt)
      virgin_pop_b_ref_pt[1,1] <- sum(virgin_b_ref_pt)
    }

  } # end global SPR

  # one F shared by every region, at maximum yield. several populations need one curve
  if(what == "global_MSY" && n_pop > 1 && !pool_pops) {
    stop("global_MSY needs one population, or several on one curve (rec_dd = 'global'). Use independent_SPR, independent_MSY, global_SPR or local_MSY.", call. = FALSE)
  }
  if(what == "global_MSY" && n_pop == 1) {

    refpt_data <- spatial_data(drop_pop = TRUE)
    refpt_data$rec_region_prop <- rec_region_prop[1,]
    refpt_data$sex_ratio_f <- sex_ratio_f[1,]
    refpt_data$rec_seas_prop <- rec_seas_prop[1,]
    if(!is.null(rec_settle_frac)) refpt_data$rec_settle_frac <- rec_settle_frac[1,]
    refpt_data$h <- if(isTRUE(rec_dd == 1)) h_trans[1,1] else mean(h_trans[1,]) # global density dependence reads the first region's
    refpt_data$R0 <- R0[1]
    refpt_data$curve_SB0 <- sum(curve_SB0_at(1:n_regions))
    refpt_data$landings_inputs <- landings_inputs_at(1:n_regions)
    solved <- solve_refpt_tape(global_Fmsy_quantities, refpt_data, log_F_start, newton_steps)

    # spawning biomass by region, fished (row 2) and unfished (row 1), times equilibrium and unfished recruitment
    f_ref_pt[] <- solved$Fmsy
    for(r in 1:n_regions) {
      b_ref_pt[1,r] <- sum(solved$SB_age[2,r,]) * solved$Req
      virgin_b_ref_pt[1,r] <- sum(solved$SB_age[1,r,]) * solved$Req0
    } # end r loop
    pop_b_ref_pt[1,1] <- sum(b_ref_pt)
    virgin_pop_b_ref_pt[1,1] <- sum(virgin_b_ref_pt)

  } # end global MSY

  # one F per region at maximum total yield, or one for all of them with several populations on one curve
  if(what == "local_MSY" || (what == "global_MSY" && pool_pops)) {

    refpt_data <- spatial_data(drop_pop = n_pop == 1)
    curve_SB0 <- curve_SB0_at(1:n_regions) # by region, or at each population's natal region
    refpt_data$curve_SB0 <- if(n_pop == 1) curve_SB0[1,] else curve_SB0[cbind(1:n_pop, natal_region)]
    refpt_data$landings_inputs <- landings_inputs_at(1:n_regions)
    quantities <- if(n_pop == 1) local_Fmsy_sglpop_quantities else local_Fmsy_multipop_quantities
    solved <- solve_refpt_tape(quantities, refpt_data, rep(log_F_start, if(what == "local_MSY") n_regions else 1), newton_steps)
    f_ref_pt[] <- solved$Fmsy

    if(n_pop > 1) {

      # spawning biomass per recruit by region times each population's equilibrium and unfished recruitment
      for(r in 1:n_regions) {
        b_ref_pt[,r] <- solved$SB[,r] * solved$Req_o
        virgin_b_ref_pt[,r] <- solved$SB0[,r] * solved$Req0_o
      } # end r loop

      # each population's effective biomass at its natal region
      for(p_home in 1:n_pop) {
        r_natal <- natal_region[p_home]
        pop_b_ref_pt[p_home,r_natal] <- effective_biomass(p_home, r_natal, solved$SB[,if(pool_pops) 1:n_regions else r_natal], solved$Req_o)
        virgin_pop_b_ref_pt[p_home,r_natal] <- effective_biomass(p_home, r_natal, solved$SB0[,if(pool_pops) 1:n_regions else r_natal], solved$Req0_o)
      } # end p_home loop

    } else {

      # one population, so spawning biomass by region summed over where its recruits settle
      for(r in 1:n_regions) {
        b_ref_pt[1,r] <- sum(solved$SB_fished_mat[,r] * solved$Req_o)
        virgin_b_ref_pt[1,r] <- sum(solved$SB_unfished_mat[,r] * solved$Req0_o)
      } # end r loop
      pop_b_ref_pt[1,1] <- sum(b_ref_pt)
      virgin_pop_b_ref_pt[1,1] <- sum(virgin_b_ref_pt)

    }

  } # end local MSY

  f_ref_pt[apply(ad_value(F_split), 1, sum) == 0] <- 0 # a region that was never fished stays unfished under the global methods

  return(list(f_ref_pt = f_ref_pt,
              b_ref_pt = b_ref_pt,
              virgin_b_ref_pt = virgin_b_ref_pt,
              pop_b_ref_pt = pop_b_ref_pt,
              virgin_pop_b_ref_pt = virgin_pop_b_ref_pt))

} # end get_refpts_tape
