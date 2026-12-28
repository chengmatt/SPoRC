# Models with the seasonal recruitment options on, i.e. seasonal proportions that vary by year, recruits that settle partway
# through a season, and several populations on one stock-recruitment curve.

seas_rec_cfg <- list(
  n_yrs = 14,
  n_ages = 7,
  n_seas = 3,
  n_regions = 2,
  settle_frac = matrix(c(0.25, 0.5, 0, 0.1, 0.75, 0.4), nrow = 2, byrow = TRUE), # population by season
  props = matrix(c(0.5, 0.3, 0.2, 0.2, 0.6, 0.2), nrow = 2, byrow = TRUE),
  rec_pop_prop = c(0.3, 0.7)
)

#' Seasonal proportions given by year
#'
#' @param n_pop,n_yrs Dimensions.
#'
#' @return Proportions \code{[n_pop, n_yrs, n_seas]}, with a different mix in every year.
#'
#' @keywords internal
seas_rec_props_by_yr <- function(n_pop = 2, n_yrs = seas_rec_cfg$n_yrs) {
  props <- array(0, dim = c(n_pop, n_yrs, seas_rec_cfg$n_seas))
  for(p in 1:n_pop) {
    for(y in 1:n_yrs) {
      tmp <- seas_rec_cfg$props[p,] * exp(c(0, 0.4 * sin(y + p), 0.3 * cos(2 * y)))
      props[p,y,] <- tmp / sum(tmp)
    } # end y loop
  } # end p loop
  return(props)
}

#' A seasonal model with the recruitment options on
#'
#' @param n_pop Number of populations.
#' @param rec Arguments for \code{Setup_Mod_Rec}, on top of a Beverton-Holt curve with a steepness of 0.7.
#' @param devs Whether the seasonal proportion deviations are set to values away from zero.
#' @param dims,... Passed to \code{sweep_input}.
#'
#' @return An input list ready for \code{fit_model}.
#'
#' @keywords internal
seas_rec_input <- function(n_pop = 2, rec = list(), devs = TRUE, dims = list(), ...) {

  d <- utils::modifyList(list(n_pop = n_pop, n_regions = seas_rec_cfg$n_regions, n_yrs = seas_rec_cfg$n_yrs, n_ages = seas_rec_cfg$n_ages,
                              n_seas = seas_rec_cfg$n_seas, n_sexes = 1, n_fish_fleets = 1, n_srv_fleets = 1), dims)
  if(is.null(d$natal_region)) d$natal_region <- if(n_pop == 1) NA else (seq_len(n_pop) - 1) %% d$n_regions + 1
  rec <- utils::modifyList(list(
    rec_model = "bh_rec",
    rec_dd = if(n_pop == 1) "global" else "local",
    h_spec = "fix",
    ln_global_R0 = rep(log(1e6), n_pop),
    use_fixed_rec_seas_prop = 1,
    fixed_rec_seas_prop = seas_rec_cfg$props[seq_len(n_pop),,drop = FALSE]
  ), rec)

  input_list <- suppressWarnings(suppressMessages(sweep_input(dims = d, rec = rec, ...)))
  input_list$par$steepness_h[] <- stats::qlogis((0.7 - 0.2) / 0.8)
  if(devs && !is.null(input_list$par$rec_seas_prop_devs)) {
    set.seed(5)
    free <- !is.na(input_list$map$rec_seas_prop_devs)
    values <- stats::rnorm(nlevels(input_list$map$rec_seas_prop_devs), mean = 0, sd = 0.4)
    input_list$par$rec_seas_prop_devs[free] <- values[as.integer(input_list$map$rec_seas_prop_devs)[free]]
  }
  return(input_list)

}
