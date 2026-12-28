# Stage 2 of 3: objective function
#
# The forward projection at the center of the objective. Walks every year and season applying recruitment,
# mortality and movement in the order move_timing sets, recording what each observation model needs.

#' Fishing and total mortality for one year
#'
#' Computes fishing and total mortality for one year, and the selectivity-weighted weight
#' at age for the fleets that use it. This is done a year at a time because under cohort
#' growth, the size-age key that length-based selectivity acts through is only known once
#' the population loop reaches that year (other growth models run it for every year before
#' the loop). The year's values are passed in and returned through \code{state}.
#'
#' When selectivity and retention are both by length, retention at age is the share retained of
#' the fish the fleet selects (\code{\link{get_ret_at_age}}), and \code{WAA_fish} is the weight
#' of the fish landed.
#'
#' @param y Year index.
#' @param state Named list with \code{Fmort}, \code{dmr}, \code{fish_sel}, \code{ret_sel},
#'   \code{ret_FAA}, \code{disc_FAA}, \code{tot_FAA}, \code{ZAA}, \code{WAA_fish},
#'   \code{WAA_srv}, \code{SizeAgeTrans_fish} and \code{SizeAgeTrans_srv}. The last two
#'   can be \code{NULL}, in which case the shared \code{SizeAgeTrans} is used.
#' @param growth_model,derive_waa Growth model and whether weight at age is derived from
#'   growth.
#' @param fish_selex_type,ret_selex_type,srv_selex_type Whether selectivity is by age
#'   (\code{0}) or length (\code{1}).
#' @param fish_waa_selected,srv_waa_selected Whether each fleet uses a
#'   selectivity-weighted weight at age (\code{0} or \code{1}), by fleet.
#' @param fish_sel_l,ret_sel_l,srv_sel_l Selectivity at length
#'   \code{[n_regions x n_yrs x n_lens x n_sexes x n_fleets]}.
#' @param wt_len_pars Weight-length parameters \code{[n_pop x n_regions x n_sexes x 2]}.
#' @param growth_len_mid_vals Length bin midpoints used in the weight-length relationship.
#' @param UseCatch,UseCatch_pop Whether each cell fits an aggregated or
#'   population-specific catch observation.
#' @param missing_catch Logical array, \code{TRUE} where the aggregated catch observation
#'   is missing (rather than a recorded zero).
#' @param UseCatchAA,UseCatchAA_pop Whether each catch at age cell is fit (non-zero)
#'   \code{[n_regions x n_years x n_seas x n_ages x n_sexes x n_fish_fleets]}, with a
#'   leading population dimension for the second. A fleet fitting catch at age is fished
#'   in any cell where at least one age is fit, in either data source.
#' @param use_catch_aa Whether each fleet fits catch at age rather than aggregated catch
#'   (non-zero) \code{[n_fish_fleets]}.
#' @param ln_F_mean,ln_F_devs Log fishing mortality mean and deviations.
#' @param logit_dmr_mean,logit_dmr_devs Discard mortality rate mean and deviations, on the
#'   logit scale.
#' @param SizeAgeTrans Shared size-age transition matrix, used when \code{state} has no
#'   fleet-specific one from growth.
#' @param natmort,seasdur Natural mortality at age as a rate per year
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]}, and season duration.
#' @param n_pop,n_regions,n_seas,n_ages,n_sexes,n_fish_fleets Model dimensions.
#' @param catch_seas_agg,catch_pop_seas_agg Whether each fleet's aggregated and
#'   population-specific catch are fit as a year total (\code{1}) or by season (\code{0})
#'   \code{[n_fish_fleets]} (default = \code{NULL}, all by season). A fleet fit as a year
#'   total is fished in every season of a year with an observation.
#' @param catch_aa_seas_agg,catch_aa_pop_seas_agg The same, for catch at age and
#'   population-specific catch at age (default = \code{NULL}, all by season).
#' @param fish_same_yr,srv_same_yr First year with the same selectivity and size at age for
#'   each fishery and survey fleet \code{[n_regions x n_yrs x n_fleets]}, from
#'   \code{\link{get_age_sel_same_yr}} (default = \code{NULL}, every year is computed). A
#'   year with an earlier match copies it.
#' @param fish_sel_zero_ages Ages each fleet does not select (\code{1}) under selectivity by
#'   length \code{[n_ages x n_fish_fleets]} (default = \code{NULL}, none).
#'
#' @return \code{state} with year \code{y} updated.
#'
#' @keywords internal
#' @import RTMB
compute_mortality_year = function(y, state, growth_model, derive_waa, fish_selex_type, ret_selex_type, srv_selex_type,
                          fish_waa_selected, srv_waa_selected, fish_sel_l, ret_sel_l, srv_sel_l,
                          wt_len_pars, growth_len_mid_vals,
                          UseCatch, UseCatch_pop, missing_catch, UseCatchAA, UseCatchAA_pop, use_catch_aa,
                          ln_F_mean, ln_F_devs, logit_dmr_mean, logit_dmr_devs,
                          SizeAgeTrans, natmort, seasdur,
                          n_pop, n_regions, n_seas, n_ages, n_sexes, n_fish_fleets,
                          catch_seas_agg = NULL, catch_pop_seas_agg = NULL,
                          catch_aa_seas_agg = NULL, catch_aa_pop_seas_agg = NULL,
                          fish_same_yr = NULL, srv_same_yr = NULL, fish_sel_zero_ages = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  # an objective saved before seasonal reporting existed calls this without those settings
  if(is.null(catch_seas_agg)) catch_seas_agg = rep(0, n_fish_fleets)
  if(is.null(catch_pop_seas_agg)) catch_pop_seas_agg = rep(0, n_fish_fleets)
  if(is.null(catch_aa_seas_agg)) catch_aa_seas_agg = rep(0, n_fish_fleets)
  if(is.null(catch_aa_pop_seas_agg)) catch_aa_pop_seas_agg = rep(0, n_fish_fleets)

  # get mortality values kept in from the previous year
  Fmort = state$Fmort
  dmr = state$dmr
  fish_sel = state$fish_sel
  ret_sel = state$ret_sel
  ret_FAA = state$ret_FAA
  disc_FAA = state$disc_FAA
  tot_FAA = state$tot_FAA
  ZAA = state$ZAA

  # get weight at age and sizeage transition at each fleet's timing
  WAA_fish = state$WAA_fish
  SizeAgeTrans_fish = state$SizeAgeTrans_fish
  WAA_srv = state$WAA_srv
  SizeAgeTrans_srv = state$SizeAgeTrans_srv

  # weight at age of the fish landed, the ones kept when the fleet also retains by length
  if(growth_model != 0 && derive_waa == 1 && fish_selex_type == 1 && any(fish_waa_selected == 1)) {
    WAA_fish = growth_selected_waa_year(WAA_fish, SizeAgeTrans_fish, fish_sel_l, wt_len_pars,
                                        growth_len_mid_vals, fish_waa_selected, y,
                                        n_pop, n_regions, n_seas, n_sexes,
                                        ret_sel_l = if(ret_selex_type == 1) ret_sel_l else NULL,
                                        same_yr = fish_same_yr)
  }

  # read in from state list
  if(growth_model != 0 && derive_waa == 1 && srv_selex_type == 1 && any(srv_waa_selected == 1)) {
    WAA_srv = growth_selected_waa_year(WAA_srv, SizeAgeTrans_srv, srv_sel_l, wt_len_pars,
                                       growth_len_mid_vals, srv_waa_selected, y,
                                       n_pop, n_regions, n_seas, n_sexes,
                                       same_yr = srv_same_yr)
  }

  for(r in 1:n_regions) {
    for(seas in 1:n_seas) {
      for(f in 1:n_fish_fleets) {

        # A cell is a true closure only when no catch is fit
        # A fleet reporting one annual total fishes every season of a year it reports in
        catch_open = if(catch_seas_agg[f] == 1) any(UseCatch[r,y,,f] == 1) else UseCatch[r,y,seas,f] == 1
        if(catch_pop_seas_agg[f] == 1) {
          catch_pop_open = any(UseCatch_pop[,r,y,,f] == 1)
        } else {
          catch_pop_open = any(UseCatch_pop[,r,y,seas,f] == 1)
        }

        # A fleet fitting catch at age is fished wherever any age is fit there
        caa_open = if(use_catch_aa[f] == 1) {
          if(catch_aa_seas_agg[f] == 1) any(UseCatchAA[r,y,,,,f] == 1) else any(UseCatchAA[r,y,seas,,,f] == 1)
        } else FALSE

        caa_pop_open = if(use_catch_aa[f] == 1) {
          if(catch_aa_pop_seas_agg[f] == 1) {
            any(UseCatchAA_pop[,r,y,,,,f] == 1)
          } else {
            any(UseCatchAA_pop[,r,y,seas,,,f] == 1)
          }
        } else FALSE

        is_closed = !catch_open && !catch_pop_open && !missing_catch[r,y,seas,f] && !caa_open && !caa_pop_open

        if(is_closed) {
          Fmort[r,y,seas,f] = 0
          dmr[r,y,seas,f] = 0
        } else {
          Fmort[r,y,seas,f] = exp(ln_F_mean[r,seas,f] + ln_F_devs[r,y,seas,f])
          dmr[r,y,seas,f] = RTMB::plogis(logit_dmr_mean[r,seas,f] + logit_dmr_devs[r,y,seas,f])
        }

        # get fishing mortality at age
        for(p in 1:n_pop) {
          # the key is the fleet's own when the growth module built it, the shared data key otherwise
          same_yr = if(is.null(fish_same_yr)) y else fish_same_yr[r,y,f] # first year with the same selectivity and size at age
          if(same_yr < y) {
            if(fish_selex_type == 1) fish_sel[p,r,y,seas,,,f] = fish_sel[p,r,same_yr,seas,,,f]
            if(ret_selex_type == 1) ret_sel[p,r,y,seas,,,f] = ret_sel[p,r,same_yr,seas,,,f]
          } else if(fish_selex_type == 1 || ret_selex_type == 1) {
            for(s in 1:n_sexes) {
              if(is.null(SizeAgeTrans_fish)) {
                key_f = SizeAgeTrans[p,r,y,seas,,,s]
              } else {
                key_f = SizeAgeTrans_fish[p,r,y,seas,,,s,f]
              }
              if(fish_selex_type == 1) {
                fish_sel[p,r,y,seas,,s,f] = fish_sel_l[r,y,,s,f] %*% key_f
                if(!is.null(fish_sel_zero_ages)) fish_sel[p,r,y,seas,which(fish_sel_zero_ages[,f] == 1),s,f] = 0 # ages the fleet does not select
              }
              if(ret_selex_type == 1) {
                taken_l = if(fish_selex_type == 1) fish_sel_l[r,y,,s,f] else NULL # retention averages over the lengths taken
                ret_sel[p,r,y,seas,,s,f] = get_ret_at_age(key_f, ret_sel_l[r,y,,s,f], sel_l = taken_l)
              }
            } # end s loop

          } # length based selectivity
          ret_FAA[p,r,y,seas,,,f] = Fmort[r,y,seas,f] * fish_sel[p,r,y,seas,,,f] * ret_sel[p,r,y,seas,,,f] # Retained fishing mortality at age
          disc_FAA[p,r,y,seas,,,f] = Fmort[r,y,seas,f] * fish_sel[p,r,y,seas,,,f] * (1 - ret_sel[p,r,y,seas,,,f]) * dmr[r,y,seas,f] # Discarded fishing mortality at age
          tot_FAA[p,r,y,seas,,,f] = ret_FAA[p,r,y,seas,,,f] +  disc_FAA[p,r,y,seas,,,f]# Total fishing mortality at age

        } # end p loop

      } # end f loop

      # get total mortality
      for(p1 in 1:n_pop) {
        for(a in 1:n_ages) {
          for(s in 1:n_sexes) {
            ZAA[p1,r,y,seas,a,s] = sum(ret_FAA[p1,r,y,seas,a,s,]) + sum(disc_FAA[p1,r,y,seas,a,s,]) + (natmort[p1,r,y,seas,a,s] * seasdur[seas])
          } # end s loop
        } # end a loop
      } # end p1 loop
    } # end seas loop
  } # end r loop

  state$Fmort = Fmort
  state$dmr = dmr
  state$fish_sel = fish_sel
  state$ret_sel = ret_sel
  state$ret_FAA = ret_FAA
  state$disc_FAA = disc_FAA
  state$tot_FAA = tot_FAA
  state$ZAA = ZAA
  state$WAA_fish = WAA_fish
  state$WAA_srv = WAA_srv

  return(state)

} # end compute_mortality_year

#' Population dynamics (numbers at age)
#'
#' Advances numbers at age through every year and season. Recruitment enters at the timing
#' set by \code{rec_lag}, then movement, the biomass quantities (from
#' \code{compute_biom_y}), and mortality and ageing are applied. \code{ZAA} must already
#' be computed. Arrays named as outputs are passed in with their dimensions set (usually
#' zero, aside from any initial year values) and returned filled over \code{1:n_yrs}.
#' Called from \code{\link{SPoRC_rtmb}}.
#'
#' @param n_pop,n_regions,n_seas,n_ages,n_sexes,n_yrs,n_fish_fleets Model dimensions.
#' @param n_est_rec_devs Number of estimated recruitment deviations.
#' @param rec_lag Recruitment lag. \code{0} adds recruitment within the spawning season's
#'   biomass calculation, while a non-zero value adds it once a year before the seasons.
#' @param rec_model,rec_dd,R0,rec_region_prop,rec_seas_prop,h_trans Recruitment arguments
#'   passed to \code{Get_Det_Recruitment}.
#' @param R0_yr R0 by year when R0 has time blocks \code{[n_pop x n_yrs]}
#'   (default = \code{NULL}, a single \code{R0}). Only used for the recruitment computed
#'   each year; everything that needs one value still uses \code{R0}.
#' @param natal_region,t_spawn,spawn_seas,seasdur,init_F Timing and initial F arguments
#'   passed to \code{Get_Det_Recruitment}.
#' @param ln_RecDevs Log recruitment deviations \code{[n_pop x n_regions x n_yrs]},
#'   multiplying deterministic recruitment for \code{y <= n_est_rec_devs}.
#' @param sexratio Recruitment sex ratio \code{[n_pop x n_regions x n_yrs x n_sexes]}.
#' @param WAA,MatAA,natmort Weight, maturity and natural mortality at age
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]}.
#' @param Movement Movement \code{[n_pop x n_regions (from) x n_regions (to) x n_yrs x
#'   n_seas x n_ages x n_sexes]}.
#' @param stray_rate Stray rate \code{[n_pop x n_yrs]}.
#' @param sgl_seas_spawning_movement Spawning movement onto natal grounds
#'   \code{[n_pop x n_regions (from) x n_regions (to) x n_yrs x n_ages x n_sexes]}.
#' @param use_spawning_movement Whether \code{sgl_seas_spawning_movement} applies, as in
#'   \code{\link{spawn_move_on}} (default = \code{NULL}).
#' @param do_recruits_move Whether age-1 recruits move (\code{0} or \code{1}).
#' @param fish_sel,ret_sel Total and retained fishery selectivity
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]}.
#' @param dmr Discard mortality rate \code{[n_regions x n_yrs x n_seas x n_fish_fleets]}.
#' @param ZAA Total mortality at age, already computed
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]}.
#' @param NAA,NAA0,NAA_bef,NAA_aft Fished and unfished numbers at age, and numbers just
#'   before and after movement
#'   \code{[n_pop x n_regions x (n_yrs + 1) x n_seas x n_ages x n_sexes]}, filled here.
#' @param Rec Total recruitment before it is split among seasons
#'   \code{[n_pop x n_regions x n_yrs]}, filled here.
#' @param SSB,Total_Biom,Dynamic_SSB0 Spawning, total and dynamic unfished spawning
#'   biomass \code{[n_pop x n_regions x n_yrs]}, filled here.
#' @param eff_SSB Effective spawning biomass, adjusted for natal homing
#'   \code{[n_pop x n_yrs]}, filled here.
#' @param Mrate Instantaneous movement rates \code{[n_pop x n_regions (from) x n_regions
#'   (to) x n_yrs x n_seas x n_ages x n_sexes]} (default = \code{NULL}). Required under
#'   \code{move_timing = 2}.
#' @param move_steps The steps, with each one's season (\code{seas}), share of its season (\code{len}) and rates
#'   (\code{Mrate}, laid out as \code{Mrate} with the steps in place of the seasons) (default = \code{NULL}, each
#'   season one step at \code{Mrate}). Used under \code{move_timing = 2}.
#' @param move_timing Order of movement and mortality within a season
#'   (default = \code{0}): \code{0} = movement then mortality, \code{1} = mortality then
#'   movement, \code{2} = continuous (simultaneous) movement and mortality. See
#'   \code{\link{build_seas_operator}}.
#' @param SR_ref_yr Year index for the weight, maturity, natural mortality and movement
#'   used in unfished spawning biomass per recruit, and so in \code{S0}
#'   (default = \code{1}). \code{n_yrs} uses the terminal year's weight at age. A caller
#'   that truncates the years must keep it within range.
#' @param sr_penalty Stock-recruitment curve fit as a penalty under mean recruitment
#'   (default = \code{0}): \code{0} = none, \code{1} = Beverton-Holt, \code{2} = Ricker.
#'   The curve's predicted recruitment is returned as \code{SR_pred}.
#' @param sr_R0 Unfished recruitment the penalty curve is built at \code{[n_pop]}
#'   (default = \code{NULL}). Used when \code{sr_penalty > 0}.
#' @param growth_mortality_year_fn Function of \code{(y, NAA_y, growth_mortality_state)}
#'   called at the start of every year with that year's numbers at age
#'   \code{[n_pop x n_regions x n_ages x n_sexes]} and the state from the previous year
#'   (default = \code{NULL}). It returns a list with \code{state}, passed to the next
#'   call, and \code{ZAA_y}, \code{WAA_y} and \code{MatAA_y}, which replace that year's
#'   values.
#' @param growth_mortality_state Starting state for \code{growth_mortality_year_fn},
#'   passed through the year loop and returned (default = \code{NULL}, the arrays are used
#'   as given). This is how cohort growth, whose plus group is averaged by numbers, is
#'   computed within the year loop.
#' @param expm_nsub How the matrix exponential is computed under \code{move_timing = 2}
#'   (default = \code{0}). See \code{\link{mat_exp}}.
#' @param n_est_naa_re Number of estimated numbers at age random effects
#'   (default = \code{0}, deterministic numbers at age). Not taken from
#'   \code{dim(ln_NAA)}, which is non-zero whenever the setup function has run.
#' @param ln_NAA Log numbers at the start of a season
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]}, which replace the
#'   deterministic prediction wherever the state is turned on (default = \code{NULL}).
#'   Season one is the start of the year (after ageing and the plus group), and later
#'   seasons are states on the survival within the year.
#' @param naa_re_ages,naa_re_yrs,naa_re_seas Ages, years and seasons where the state is
#'   turned on (default = \code{NULL}).
#' @param naa_re_where Whether the state is turned on in each population and region
#'   (\code{0} or \code{1}) \code{[n_pop x n_regions]} (default = \code{NULL}, everywhere).
#' @param rec_settle_frac Fraction of each season elapsed when its recruits settle
#'   \code{[n_pop x n_seas]} (default = \code{NULL}, the start of the season). See
#'   \code{\link{get_settle_scale}}.
#' @param rec_pop_scale Each population's proportion of the recruits by year, relative to that
#'   without deviations \code{[n_pop x n_yrs]} (default = \code{NULL}, the same in every year).
#'
#' @return List with \code{NAA}, \code{NAA0}, \code{NAA_bef}, \code{NAA_aft}, \code{Rec},
#'   \code{SSB}, \code{Total_Biom}, \code{Dynamic_SSB0}, \code{eff_SSB},
#'   \code{Aggregated_SSB} and \code{Dynamic_Aggregated_SSB0} (by year, summed over
#'   populations and regions), and \code{NAA_int}
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]}, the season-integrated
#'   abundance for the spatial Baranov equation (filled only under \code{move_timing = 2},
#'   zero otherwise). Also returned are \code{NAA_pred} (the deterministic numbers at age
#'   before the state replaces them), \code{NAA_scalar} (the ratio of the state to that
#'   prediction, one where the state is turned off), \code{SR_pred} (recruitment predicted
#'   by the \code{sr_penalty} curve, one when it is not used) and
#'   \code{growth_mortality_state} (the last state from \code{growth_mortality_year_fn}).
#'
#' @keywords internal
#' @import RTMB
get_population_projection <- function(
  n_pop,
  n_regions,
  n_seas,
  n_ages,
  n_sexes,
  n_yrs,
  n_fish_fleets,
  n_est_rec_devs,
  rec_lag,
  rec_model,
  rec_dd,
  R0,
  rec_region_prop,
  rec_seas_prop,
  h_trans,
  R0_yr = NULL,
  natal_region,
  t_spawn,
  spawn_seas,
  seasdur,
  init_F,
  ln_RecDevs,
  sexratio,
  WAA,
  MatAA,
  natmort,
  Movement,
  stray_rate,
  sgl_seas_spawning_movement,
  use_spawning_movement = NULL,
  do_recruits_move,
  fish_sel,
  ret_sel,
  dmr,
  ZAA,
  NAA,
  NAA0,
  NAA_bef,
  NAA_aft,
  Rec,
  SSB,
  Total_Biom,
  Dynamic_SSB0,
  eff_SSB,
  Mrate = NULL,
  move_steps = NULL,
  move_timing = 0,
  SR_ref_yr = 1,
  sr_penalty = 0,
  sr_R0 = NULL,
  growth_mortality_year_fn = NULL,
  growth_mortality_state = NULL,
  expm_nsub = 0,
  n_est_naa_re = 0,
  ln_NAA = NULL,
  naa_re_ages = NULL,
  naa_re_yrs = NULL,
  naa_re_seas = NULL,
  naa_re_where = NULL,
  rec_settle_frac = NULL,
  rec_pop_scale = NULL
) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  if(is.null(move_steps)) move_steps <- list(seas = seq_len(n_seas), len = rep(1, n_seas), Mrate = Mrate) # each season one step

  # Season-integrated abundance for the spatial Baranov, filled in below only under move_timing == 2.
  NAA_int <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes))

  # Array for deterministic numbers at age the mortality and ageing step predicts before overwritten by state-space mode
  NAA_pred <- array(0, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes))

  # Array for multiplicative factor the state applies to the deterministic prediction
  NAA_scalar <- array(1, dim = c(n_pop, n_regions, n_yrs, n_seas, n_ages, n_sexes))

  # population and region of each cell with a state
  if(is.null(naa_re_where)) naa_re_where <- array(1, dim = c(n_pop, n_regions))
  state_cells <- which(naa_re_where == 1, arr.ind = TRUE)

  # recruitment proportions by season in every year
  rec_seas_prop <- get_rec_seas_prop(rec_seas_prop, n_yrs)

  # Stock recruitment prediction - only used when mean recruitment, but penalize the mean recruits to an SR curve
  SR_pred <- array(1, dim = c(n_pop, n_regions, n_yrs))

  # whether every population is on one stock-recruit curve, which reads the spawning biomass of them all
  pool_pops <- n_pop > 1 && isTRUE(rec_dd == 1)

  # arguments for deterministic recruitment. every input to unfished spawning biomass per recruit
  # is taken at SR_ref_yr; R0 is the year's own value, since it scales phi0 into S0
  det_rec_args <- list(
    rec_dd = rec_dd,
    rec_region_prop = rec_region_prop,
    rec_seas_prop = array(rec_seas_prop[,SR_ref_yr,], dim = c(n_pop, n_seas)),
    rec_settle_frac = rec_settle_frac,
    h = h_trans,
    n_pop = n_pop,
    n_ages = n_ages,
    n_regions = n_regions,
    sexratio_f = if(n_sexes == 1) array(0.5, dim = c(n_pop, n_regions)) else array(sexratio[,,SR_ref_yr,1], dim = c(n_pop, n_regions)),
    WAA = array(WAA[,,SR_ref_yr,,,1], dim = c(n_pop, n_regions, n_seas, n_ages)),
    MatAA = array(MatAA[,,SR_ref_yr,,,1], dim = c(n_pop, n_regions, n_seas, n_ages)),
    natmort = array(natmort[,,SR_ref_yr,,,1], dim = c(n_pop, n_regions, n_seas, n_ages)),
    Movement = array(Movement[,,,SR_ref_yr,,,1], dim = c(n_pop, n_regions, n_regions, n_seas, n_ages)),
    stray_rate = array(stray_rate[,SR_ref_yr], dim = c(n_pop)),
    stray_rate_yrs = stray_rate, # strays of each year's spawners
    sgl_seas_spawning_movement = array(sgl_seas_spawning_movement[,,,SR_ref_yr,,1], dim = c(n_pop, n_regions, n_regions, n_ages)),
    use_spawning_movement = use_spawning_movement,
    do_recruits_move = do_recruits_move,
    natal_region = natal_region,
    t_spawn = t_spawn,
    n_seas = n_seas,
    spawn_seas = spawn_seas,
    seasdur = seasdur,
    rec_lag = rec_lag,
    n_fish_fleets = n_fish_fleets,
    init_F = init_F, # initF
    fish_sel = array(fish_sel[,,SR_ref_yr,,,1,], dim = c(n_pop, n_regions, n_seas, n_ages, n_fish_fleets)), # total fishery selectivity
    ret_sel = array(ret_sel[,,SR_ref_yr,,,1,], dim = c(n_pop, n_regions, n_seas, n_ages, n_fish_fleets)), # retained fishery selectivity
    dmr = array(dmr[,SR_ref_yr,,], dim = c(n_regions, n_seas, n_fish_fleets)),
    Mrate = if(is.null(Mrate)) NULL else array(Mrate[,,,SR_ref_yr,,,1], dim = c(n_pop, n_regions, n_regions, n_seas, n_ages)),
    move_steps = list(seas = move_steps$seas, len = move_steps$len, Mrate = if(is.null(Mrate)) NULL else array(move_steps$Mrate[,,,SR_ref_yr,,,1], dim = c(n_pop, n_regions, n_regions, length(move_steps$len), n_ages))), # each step's rates
    move_timing = move_timing,
    expm_nsub = expm_nsub # same matrix exponential as the dynamics, so S0 is their unfished equilibrium
  )

  # only call if doing bh or rick rec
  uses_curve <- rec_model %in% c(1, 2) || sr_penalty %in% c(1, 2)
  sbpr_args <- intersect(names(det_rec_args), names(formals(Get_SBPR_Table)))
  if(uses_curve) det_rec_args$sbpr_table <- do.call(Get_SBPR_Table, det_rec_args[sbpr_args])

  for(y in 1:n_yrs) {

    # Growth kept cohort by cohort needs this year's start-of-year numbers
    # before anything else in the year is formed
    if(!is.null(growth_mortality_year_fn)) {
      growth_mort <- growth_mortality_year_fn(y, array(NAA[,,y,1,,], dim = c(n_pop, n_regions, n_ages, n_sexes)), growth_mortality_state)
      growth_mortality_state <- growth_mort$state
      ZAA[,,y,,,] <- growth_mort$ZAA_y
      WAA[,,y,,,] <- growth_mort$WAA_y
      MatAA[,,y,,,] <- growth_mort$MatAA_y

      # the curve reads its reference year's weights, which this year's numbers have just changed
      if(uses_curve && y == SR_ref_yr) {
        det_rec_args$WAA <- array(WAA[,,y,,,1], dim = c(n_pop, n_regions, n_seas, n_ages))
        det_rec_args$sbpr_table <- do.call(Get_SBPR_Table, det_rec_args[sbpr_args])
      }
    }

    # proportion of recruits entering in each season, scaled up to its start when they settle later in it
    rec_entry <- array(0, dim = c(n_pop, n_regions, n_seas, n_sexes))
    for(p in 1:n_pop) {
      for(seas in 1:n_seas) {
        for(s in 1:n_sexes) {
          rec_entry[p,,seas,s] <- rec_seas_prop[p,y,seas] * get_settle_scale(natmort[p,,y,seas,1,s], seasdur[seas], rec_settle_frac[p,seas])
        } # end s loop
      } # end seas loop
    } # end p loop

    ### Annual Recruitment (rec_lag != 0 only) -----------------------------------
    if(rec_lag != 0) {

      # Get Deterministic Recruitment
      tmp_Det_Rec <- do.call(Get_Det_Recruitment, c(det_rec_args, list(
        recruitment_model = rec_model,
        R0 = if(is.null(R0_yr)) R0 else R0_yr[, y],
        SSB_vals = SSB,
        y = y
      )))

      # Predicts the SR curve for use as a penalty
      if(sr_penalty > 0) {
        SR_pred[,, y] <- do.call(Get_Det_Recruitment, c(det_rec_args, list(recruitment_model = sr_penalty, R0 = sr_R0, SSB_vals = SSB, y = y)))
      }

      # this year's split over populations, where the curve has the one without deviations
      if(!is.null(rec_pop_scale)) {
        tmp_Det_Rec <- tmp_Det_Rec * rec_pop_scale[,y]
        if(sr_penalty > 0) SR_pred[,,y] <- SR_pred[,,y] * rec_pop_scale[,y]
      }

      for(p in 1:n_pop) {
        for(r in 1:n_regions) {
          for(s in 1:n_sexes) {
            if(y <= n_est_rec_devs) tmp_total_rec <- tmp_Det_Rec[p,r] * exp(ln_RecDevs[p,r,y])
            if(y > n_est_rec_devs) tmp_total_rec <- tmp_Det_Rec[p,r]
            # season 1 fraction
            NAA[p,r,y,1,1,s] <- tmp_total_rec * rec_entry[p,r,1,s] * sexratio[p,r,y,s]
          } # end s loop
          Rec[p,r,y] <- tmp_total_rec  # store total before seasonal split
          NAA0[p,r,y,1,1,] <- NAA[p,r,y,1,1,]
        } # end r loop
      } # end p loop
    } # end if rec_lag != 0

    for(seas in 1:n_seas) {

      step_idx <- which(move_steps$seas == seas) # the season's steps (one when it is not split)

      # Insert seasonal recruits
      if(if(rec_lag != 0) seas > 1 else seas > spawn_seas) {
        for(p in 1:n_pop) {
          for(r in 1:n_regions) {
            for(s in 1:n_sexes) {
              NAA[p,r,y,seas,1,s]  <- NAA[p,r,y,seas,1,s]  + Rec[p,r,y] * rec_entry[p,r,seas,s] * sexratio[p,r,y,s]
              NAA0[p,r,y,seas,1,s] <- NAA0[p,r,y,seas,1,s] + Rec[p,r,y] * rec_entry[p,r,seas,s] * sexratio[p,r,y,s]
            } # end s loop
          } # end r loop
        } # end p loop
      }

      ### Movement ----------------------------------------------------------------
      # Record values prior to movement
      NAA_bef[,,y,seas,,] <- NAA[,,y,seas,,]

      # Movement is applied at the start of the season only under move_timing == 0, to fished and unfished numbers alike
      if(n_regions > 1 && move_timing == 0) {
        for(p in 1:n_pop) {
          # Recruits don't move
          if(do_recruits_move == 0) {
            # Apply movement after ageing processes - start movement at age 2
            for(a in 2:n_ages) {
              for(s in 1:n_sexes) {
                NAA[p,,y,seas,a,s] <- t(NAA[p,,y,seas,a,s]) %*% Movement[p,,,y,seas,a,s] # Fished
                NAA0[p,,y,seas,a,s] <- t(NAA0[p,,y,seas,a,s]) %*% Movement[p,,,y,seas,a,s] # Unfished
              } # end s loop
            } # end a loop
          } # end if recruits don't move

          # Recruits move here
          if(do_recruits_move == 1) {
            for(a in 1:n_ages) {
              for(s in 1:n_sexes) {
                NAA[p,,y,seas,a,s] <- t(NAA[p,,y,seas,a,s]) %*% Movement[p,,,y,seas,a,s] # Fished
                NAA0[p,,y,seas,a,s] <- t(NAA0[p,,y,seas,a,s]) %*% Movement[p,,,y,seas,a,s] # Unfished
              } # end s loop
            } # end a loop
          } # end if
        } # end p loop

        # Record values after movement
        NAA_aft[,,y,seas,,] <- NAA[,,y,seas,,]

      } # only compute if spatial

      ### Compute Biomass Quantities + Recruitment (rec_lag == 0 only) ------------
      if(rec_lag == 0 && seas == spawn_seas) {

        # SSB from survivors only
        biom <- compute_biom_y(y, seas, NAA, NAA0, WAA, MatAA, ZAA, natmort, t_spawn, seasdur,
                              n_seas, n_pop, n_regions, n_ages, n_sexes,
                              sgl_seas_spawning_movement, natal_region, stray_rate,
                              Movement, Mrate, move_timing, do_recruits_move, expm_nsub = expm_nsub,
                              use_spawning_movement = use_spawning_movement, move_steps = move_steps, pool_pops = pool_pops)
        SSB[,, y] <- biom$SSB_y

        # Deterministic recruitment
        tmp_Det_Rec <- do.call(Get_Det_Recruitment, c(det_rec_args, list(
          recruitment_model = rec_model,
          R0 = if(is.null(R0_yr)) R0 else R0_yr[, y],
          SSB_vals = SSB,
          y = y
        )))

        # stock recruitment penalty against a curve
        if(sr_penalty > 0) {
          SR_pred[,, y] <- do.call(Get_Det_Recruitment, c(det_rec_args, list(recruitment_model = sr_penalty, R0 = sr_R0, SSB_vals = SSB, y = y)))
        }

        # this year's split over populations, where the curve has the one without deviations
        if(!is.null(rec_pop_scale)) {
          tmp_Det_Rec <- tmp_Det_Rec * rec_pop_scale[,y]
          if(sr_penalty > 0) SR_pred[,,y] <- SR_pred[,,y] * rec_pop_scale[,y]
        }

        for(p in 1:n_pop) {
          for(r in 1:n_regions) {
            for(s in 1:n_sexes) {
              if(y <= n_est_rec_devs) tmp_total_rec <- tmp_Det_Rec[p,r] * exp(ln_RecDevs[p,r,y])
              if(y > n_est_rec_devs) tmp_total_rec <- tmp_Det_Rec[p,r]
              NAA[p,r,y,spawn_seas,1,s]  <- tmp_total_rec * rec_entry[p,r,spawn_seas,s] * sexratio[p,r,y,s]
              NAA0[p,r,y,spawn_seas,1,s] <- tmp_total_rec * rec_entry[p,r,spawn_seas,s] * sexratio[p,r,y,s]
            } # end s loop
            Rec[p,r,y] <- tmp_total_rec # store total before seasonal split
          } # end r loop
        } # end p loop

        # recruits just inserted missed this season's movement step, so move them if allowed. only
        # needed under move_timing == 0; under 1 and 2 the end-of-season step picks them up
        if(do_recruits_move == 1 && n_regions > 1 && move_timing == 0) {
          for(p in 1:n_pop) {
            for(s in 1:n_sexes) {
              NAA[p,,y,seas,1,s] <- t(NAA[p,,y,seas,1,s]) %*% Movement[p,,,y,seas,1,s]
              NAA0[p,,y,seas,1,s] <- t(NAA0[p,,y,seas,1,s]) %*% Movement[p,,,y,seas,1,s]
            } # end s loop
          } # end p loop
          NAA_aft[,,y,seas,1,] <- NAA[,,y,seas,1,]
        }

        # Recompute biomass quantities now that this year's recruits are included
        biom <- compute_biom_y(y, seas, NAA, NAA0, WAA, MatAA, ZAA, natmort, t_spawn, seasdur,
                              n_seas, n_pop, n_regions, n_ages, n_sexes,
                              sgl_seas_spawning_movement, natal_region, stray_rate,
                              Movement, Mrate, move_timing, do_recruits_move, expm_nsub = expm_nsub,
                              use_spawning_movement = use_spawning_movement, move_steps = move_steps, pool_pops = pool_pops)
        Total_Biom[,, y] <- biom$Total_Biom_y
        SSB[,, y] <- biom$SSB_y
        Dynamic_SSB0[,,y] <- biom$Dynamic_SSB0_y
        eff_SSB[,y] <- biom$eff_SSB_y

      } # end if rec_lag == 0 && seas == spawn_seas

      ### Season Step: Mortality, Ageing, and End of Season Movement ---------------------------

      # Post-season state at every age, before the ageing shift
      if(n_regions == 1) {
        # One region, so no timing has anything to move and the step is elementwise survival.
        step_NAA <- array(NAA[,,y,seas,1:n_ages,] * exp(-ZAA[,,y,seas,1:n_ages,]), dim = c(n_pop, n_regions, n_ages, n_sexes))
        step_NAA0 <- array(NAA0[,,y,seas,1:n_ages,] * exp(-(natmort[,,y,seas,1:n_ages,] * seasdur[seas])),  dim = c(n_pop, n_regions, n_ages, n_sexes))

        # Get the season integrated abundance here
        if(move_timing == 2) {
          for(p in 1:n_pop) {
            for(a in 1:n_ages) {
              for(s in 1:n_sexes) {
                NAA_int[p,,y,seas,a,s] <- integrate_seas_abundance(NAA[p,,y,seas,a,s], ZAA[p,,y,seas,a,s], move_steps$Mrate[p,,,y,step_idx,a,s], seasdur[seas], expm_nsub = expm_nsub, len = move_steps$len[step_idx])
              } # end s loop
            } # end a loop
          } # end p loop
        }

      } else if(move_timing == 0) {
        # Movement then mortality
        step_NAA <- array(NAA[,,y,seas,1:n_ages,] * exp(-ZAA[,,y,seas,1:n_ages,]), dim = c(n_pop, n_regions, n_ages, n_sexes))
        step_NAA0 <- array(NAA0[,,y,seas,1:n_ages,] * exp(-(natmort[,,y,seas,1:n_ages,] * seasdur[seas])),  dim = c(n_pop, n_regions, n_ages, n_sexes))

      } else if(move_timing == 1) {
        # Mortality then movement
        step_NAA <- array(0, dim = c(n_pop, n_regions, n_ages, n_sexes))
        step_NAA0 <- array(0, dim = c(n_pop, n_regions, n_ages, n_sexes))
        for(p in 1:n_pop) {
          for(a in 1:n_ages) {
            moves <- (do_recruits_move == 1 || a > 1) # recruits only move when allowed
            for(s in 1:n_sexes) {
              tmp_move <- if(moves) Movement[p,,,y,seas,a,s] else diag(n_regions) # identity leaves survival unchanged
              step_NAA[p,,a,s] <- advance_seas(NAA[p,,y,seas,a,s], tmp_move, ZAA[p,,y,seas,a,s], NULL, seasdur[seas], move_timing, expm_nsub = expm_nsub)
              step_NAA0[p,,a,s] <- advance_seas(NAA0[p,,y,seas,a,s], tmp_move, natmort[p,,y,seas,a,s] * seasdur[seas], NULL, seasdur[seas], move_timing, expm_nsub = expm_nsub)
            } # end s loop
          } # end a loop
        } # end p loop

        # Movement happens at season end for discontinuous movement cases so record
        NAA_aft[,,y,seas,,] <- step_NAA

      } else {
        # Continuous movement and mortality, acting simultaneously. This runs off Mrate, the
        # instantaneous rate matrix; Movement plays no part at this timing and is never read.
        step_NAA <- array(0, dim = c(n_pop, n_regions, n_ages, n_sexes))
        step_NAA0 <- array(0, dim = c(n_pop, n_regions, n_ages, n_sexes))
        for(p in 1:n_pop) {
          for(a in 1:n_ages) {
            moves <- (do_recruits_move == 1 || a > 1) # recruits only move when allowed
            for(s in 1:n_sexes) {
              # zero generator leaves survival unchanged for recruits
              if(moves) {
                tmp_rate <- move_steps$Mrate[p,,,y,step_idx,a,s]
              } else {
                tmp_rate <- array(0, c(n_regions, n_regions, length(step_idx)))
              }
              both <- seas_operator_and_integral(ZAA[p,,y,seas,a,s], tmp_rate, seasdur[seas], expm_nsub = expm_nsub, len = move_steps$len[step_idx])
              step_NAA[p,,a,s] <- as.vector(t(NAA[p,,y,seas,a,s]) %*% both$T) # end of season state, forward
              NAA_int[p,,y,seas,a,s] <- as.vector(both$Integral %*% NAA[p,,y,seas,a,s]) # season integral, to the catch equation
              step_NAA0[p,,a,s] <- advance_seas(NAA0[p,,y,seas,a,s], NULL, natmort[p,,y,seas,a,s] * seasdur[seas], tmp_rate, seasdur[seas], move_timing, expm_nsub = expm_nsub, len = move_steps$len[step_idx])
            } # end s loop
          } # end a loop
        } # end p loop

        # Movement happens at season end for discontinuous movement cases so record
        NAA_aft[,,y,seas,,] <- step_NAA
      }

      if(seas < n_seas) {
        # within year / seasonal mortality
        NAA[,,y,seas + 1,1:n_ages,] <- step_NAA
        NAA0[,,y,seas + 1,1:n_ages,] <- step_NAA0

        # State-space numbers at age at a within-year season boundary, on the survival and
        # movement step alone since ageing happens only at the year boundary
        if(n_est_naa_re > 0 && y %in% naa_re_yrs && (seas + 1) %in% naa_re_seas) {
          NAA_pred[,,y,seas + 1,,] <- NAA[,,y,seas + 1,,]
          for(a in naa_re_ages) {
            for(s in 1:n_sexes) {
              cells <- cbind(state_cells, y, seas + 1, a, s)
              delta <- ln_NAA[cells] - log(NAA_pred[cells]) # realized deviation
              NAA[cells] <- exp(ln_NAA[cells]) # input predicted state-space numbers at age
              NAA0[cells] <- NAA0[cells] * exp(delta) # update with scalar
              NAA_scalar[cells] <- exp(delta) # record devs / multiplicative factor for state space mode
            } # end s loop
          } # end a loop
        }
      } else {
        # age advancement and enter into first season of next year
        # Fished
        NAA[,,y + 1,1,2:n_ages,] <- step_NAA[,,1:(n_ages - 1),] # Exponential mortality for individuals not in plus group
        NAA[,,y + 1,1,n_ages,] <- NAA[,,y + 1,1,n_ages,] + step_NAA[,,n_ages,] # Acuumulate plus group
        # Unfished
        NAA0[,,y + 1,1,2:n_ages,] <- step_NAA0[,,1:(n_ages - 1),] # Exponential mortality for individuals not in plus group
        NAA0[,,y + 1,1,n_ages,] <- NAA0[,,y + 1,1,n_ages,] + step_NAA0[,,n_ages,] # Acuumulate plus group

        # State-space numbers at age at the year boundary, applied after the plus group accumulates
        if(n_est_naa_re > 0 && (y + 1) <= n_yrs && (y + 1) %in% naa_re_yrs && 1 %in% naa_re_seas) {
          NAA_pred[,,y + 1,1,,] <- NAA[,,y + 1,1,,]
          for(a in naa_re_ages) {
            for(s in 1:n_sexes) {
              cells <- cbind(state_cells, y + 1, 1, a, s)
              delta <- ln_NAA[cells] - log(NAA_pred[cells]) # realized deviation
              NAA[cells] <- exp(ln_NAA[cells]) # input predicted state-space numbers at age
              NAA0[cells] <- NAA0[cells] * exp(delta) # update with scalar
              NAA_scalar[cells] <- exp(delta) # record devs / multiplicative factor for state space mode
            } # end s loop
          } # end a loop
        }
      }

      ### Compute Biomass Quantities (rec_lag != 0)
      if(rec_lag != 0 && seas == spawn_seas) {
        spawn_biom <- compute_biom_y(y, seas, NAA, NAA0, WAA, MatAA, ZAA, natmort, t_spawn, seasdur, n_seas, n_pop, n_regions, n_ages, n_sexes,
                                    sgl_seas_spawning_movement, natal_region, stray_rate, Movement, Mrate, move_timing, do_recruits_move, expm_nsub = expm_nsub,
                                    use_spawning_movement = use_spawning_movement, move_steps = move_steps, pool_pops = pool_pops)

        # extract out quantities
        Total_Biom[,, y] <- spawn_biom$Total_Biom_y
        SSB[,, y] <- spawn_biom$SSB_y
        Dynamic_SSB0[,,y] <- spawn_biom$Dynamic_SSB0_y
        eff_SSB[,y] <- spawn_biom$eff_SSB_y
      }

    } # end seas loop
  } # end y loop

  # Get aggregated SSB values
  Aggregated_SSB <- apply(SSB, 3, sum)
  Dynamic_Aggregated_SSB0 <- apply(Dynamic_SSB0, 3, sum)

  return(list(
    NAA = NAA,
    NAA0 = NAA0,
    NAA_bef = NAA_bef,
    NAA_aft = NAA_aft,
    Rec = Rec,
    SSB = SSB,
    Total_Biom = Total_Biom,
    Dynamic_SSB0 = Dynamic_SSB0,
    eff_SSB = eff_SSB,
    Aggregated_SSB = Aggregated_SSB,
    Dynamic_Aggregated_SSB0 = Dynamic_Aggregated_SSB0,
    NAA_int = NAA_int,
    NAA_pred = NAA_pred,
    NAA_scalar = NAA_scalar,
    SR_pred = SR_pred,
    growth_mortality_state = growth_mortality_state
  ))

} # end function
