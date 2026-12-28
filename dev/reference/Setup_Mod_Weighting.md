# Set likelihood and penalty weights for the estimation model

Sets the weight on each likelihood component and penalty. Weights can be
used to down-weight a data source, apply an iterative reweighting such
as Francis, or turn a component off with a weight of `0`. Call after all
of the data setup functions.

## Usage

``` r
Setup_Mod_Weighting(
  input_list,
  addtocomp = 0.001,
  comp_const_obs = 1,
  addtofishidx = 1e-04,
  addtosrvidx = 1e-04,
  addtotag = 1e-10,
  Wt_Catch = 1,
  Wt_FishIdx = 1,
  Wt_SrvIdx = 1,
  Wt_Catch_pop = 1,
  Wt_FishIdx_pop = 1,
  Wt_SrvIdx_pop = 1,
  Wt_Rec = 1,
  Wt_Init_Rec = NULL,
  Wt_F = 1,
  Wt_Tagging = 1,
  Wt_FishAgeComps = array(1, dim = c(input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas, input_list$data$n_sexes,
    input_list$data$n_fish_fleets)),
  Wt_SrvAgeComps = array(1, dim = c(input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas, input_list$data$n_sexes,
    input_list$data$n_srv_fleets)),
  Wt_FishLenComps = array(1, dim = c(input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas, input_list$data$n_sexes,
    input_list$data$n_fish_fleets)),
  Wt_SrvLenComps = array(1, dim = c(input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas, input_list$data$n_sexes,
    input_list$data$n_srv_fleets)),
  Wt_FishAgeComps_pop = array(1, dim = c(input_list$data$n_pop,
    input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas,
    input_list$data$n_sexes, input_list$data$n_fish_fleets)),
  Wt_SrvAgeComps_pop = array(1, dim = c(input_list$data$n_pop, input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas, input_list$data$n_sexes,
    input_list$data$n_srv_fleets)),
  Wt_FishLenComps_pop = array(1, dim = c(input_list$data$n_pop,
    input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas,
    input_list$data$n_sexes, input_list$data$n_fish_fleets)),
  Wt_SrvLenComps_pop = array(1, dim = c(input_list$data$n_pop, input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas, input_list$data$n_sexes,
    input_list$data$n_srv_fleets)),
  Wt_Discard = 1,
  Wt_Discard_pop = 1,
  Wt_D = 1,
  Wt_FishAgeComps_discard = array(1, dim = c(input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas, input_list$data$n_sexes,
    input_list$data$n_fish_fleets)),
  Wt_FishLenComps_discard = array(1, dim = c(input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas, input_list$data$n_sexes,
    input_list$data$n_fish_fleets)),
  Wt_FishAgeComps_discard_pop = array(1, dim = c(input_list$data$n_pop,
    input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas,
    input_list$data$n_sexes, input_list$data$n_fish_fleets)),
  Wt_FishLenComps_discard_pop = array(1, dim = c(input_list$data$n_pop,
    input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas,
    input_list$data$n_sexes, input_list$data$n_fish_fleets)),
  Wt_Fish_caal = array(1, dim = c(input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas,
    length(len_bin_labels(input_list$data, "CAAL_LenBinMap")), input_list$data$n_sexes,
    input_list$data$n_fish_fleets)),
  Wt_Srv_caal = array(1, dim = c(input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas,
    length(len_bin_labels(input_list$data, "CAAL_LenBinMap")), input_list$data$n_sexes,
    input_list$data$n_srv_fleets)),
  fish_sel_pen_wts = NULL,
  ret_sel_pen_wts = NULL,
  srv_sel_pen_wts = NULL
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- addtocomp:

  Constant added to the composition proportions to avoid `log(0)`
  (default = `1e-3`). Not used by the logistic normal.

- comp_const_obs:

  Indicator for where `addtocomp` enters the multinomial (default =
  `1`). Options:

  - `0`: Likelihood weighted by the raw observed proportions

  - `1`: `addtocomp` is also added to the observed proportions that
    weight the likelihood, so the best fit is at `pred = obs`

  A warning is given for `1` with a Dirichlet-multinomial conditional
  age-at-length fleet, since the constant biases theta upward when most
  age bins are empty.

- addtofishidx:

  Constant added to the fishery indices (default = `1e-4`).

- addtosrvidx:

  Constant added to the survey indices (default = `1e-4`).

- addtotag:

  Constant added to the tag recovery observations (default = `1e-10`).
  It is added to the predicted recaptures, and to the observed
  recaptures where there is one, such that a count of zero stays zero.
  Can be `0`, in which case a recapture where the model predicts exactly
  zero stops with an error (see
  [`get_conv_tag_likelihoods`](https://chengmatt.github.io/SPoRC/dev/reference/get_conv_tag_likelihoods.md)).

- Wt_Catch:

  Weight on the catch likelihood, a scalar or an array
  `[n_regions x n_years x n_seas x n_fish_fleets]` (default = `1`).

- Wt_FishIdx:

  Weight on the fishery index likelihood, a scalar or an array
  `[n_regions x n_years x n_seas x n_fish_fleets]` (default = `1`).
  Should be `1` when the index observation error is estimated, and must
  be constant within a fleet that uses a multivariate normal likelihood.

- Wt_SrvIdx:

  Weight on the survey index likelihood, a scalar or an array
  `[n_regions x n_years x n_seas x n_srv_fleets]` (default = `1`). Same
  requirements as `Wt_FishIdx`.

- Wt_Catch_pop:

  Weight on the population-specific catch likelihood, a scalar or an
  array `[n_pop x n_regions x n_years x n_seas x n_fish_fleets]`
  (default = `1`).

- Wt_FishIdx_pop:

  Weight on the population-specific fishery index likelihood, a scalar
  or an array `[n_pop x n_regions x n_years x n_seas x n_fish_fleets]`
  (default = `1`).

- Wt_SrvIdx_pop:

  Weight on the population-specific survey index likelihood, a scalar or
  an array `[n_pop x n_regions x n_years x n_seas x n_srv_fleets]`
  (default = `1`).

- Wt_Rec:

  Weight on the recruitment deviation penalty, a scalar or an array
  `[n_pop x n_regions x (n_years - dont_est_recdev_last + n_proj_yrs_devs)]`,
  the dimensions of `ln_RecDevs` (default = `1`). A weight of `0` keeps
  a deviation estimated but removes it from the penalty.

- Wt_Init_Rec:

  Weight on the initial age deviation penalty, a scalar or an array
  `[n_pop x n_regions x (n_ages - 1) x n_sexes]` (default = `NULL`,
  which uses `Wt_Rec`). Must be supplied when `Wt_Rec` is an array.

- Wt_F:

  Weight on the fishing mortality deviation penalty, a scalar (default =
  `1`).

- Wt_Tagging:

  Weight on the tag recovery likelihood, a scalar (default = `1`).

- Wt_FishAgeComps:

  Weight on the fishery age composition likelihood
  `[n_regions x n_years x n_seas x n_sexes x n_fish_fleets]` (default =
  all `1`).

- Wt_SrvAgeComps:

  Weight on the survey age composition likelihood
  `[n_regions x n_years x n_seas x n_sexes x n_srv_fleets]` (default =
  all `1`).

- Wt_FishLenComps:

  Weight on the fishery length composition likelihood
  `[n_regions x n_years x n_seas x n_sexes x n_fish_fleets]` (default =
  all `1`).

- Wt_SrvLenComps:

  Weight on the survey length composition likelihood
  `[n_regions x n_years x n_seas x n_sexes x n_srv_fleets]` (default =
  all `1`).

- Wt_FishAgeComps_pop:

  Weight on the population-specific fishery age composition likelihood
  `[n_pop x n_regions x n_years x n_seas x n_sexes x n_fish_fleets]`
  (default = all `1`).

- Wt_SrvAgeComps_pop:

  Weight on the population-specific survey age composition likelihood
  `[n_pop x n_regions x n_years x n_seas x n_sexes x n_srv_fleets]`
  (default = all `1`).

- Wt_FishLenComps_pop:

  Weight on the population-specific fishery length composition
  likelihood
  `[n_pop x n_regions x n_years x n_seas x n_sexes x n_fish_fleets]`
  (default = all `1`).

- Wt_SrvLenComps_pop:

  Weight on the population-specific survey length composition likelihood
  `[n_pop x n_regions x n_years x n_seas x n_sexes x n_srv_fleets]`
  (default = all `1`).

- Wt_Discard:

  Weight on the aggregated discard (amount or fraction) likelihood, a
  scalar or an array `[n_regions x n_years x n_seas x n_fish_fleets]`
  (default = `1`).

- Wt_Discard_pop:

  Weight on the population-specific discard likelihood, a scalar or an
  array `[n_pop x n_regions x n_years x n_seas x n_fish_fleets]`
  (default = `1`).

- Wt_D:

  Weight on the discard mortality rate deviation penalty, a scalar
  (default = `1`).

- Wt_FishAgeComps_discard:

  Weight on the discard age composition likelihood
  `[n_regions x n_years x n_seas x n_sexes x n_fish_fleets]` (default =
  all `1`).

- Wt_FishLenComps_discard:

  Weight on the discard length composition likelihood
  `[n_regions x n_years x n_seas x n_sexes x n_fish_fleets]` (default =
  all `1`).

- Wt_FishAgeComps_discard_pop:

  Weight on the population-specific discard age composition likelihood
  `[n_pop x n_regions x n_years x n_seas x n_sexes x n_fish_fleets]`
  (default = all `1`).

- Wt_FishLenComps_discard_pop:

  Weight on the population-specific discard length composition
  likelihood
  `[n_pop x n_regions x n_years x n_seas x n_sexes x n_fish_fleets]`
  (default = all `1`).

- Wt_Fish_caal:

  Weight on the fishery conditional age-at-length likelihood
  `[n_regions x n_years x n_seas x n_caal_lens x n_sexes x n_fish_fleets]`,
  the dimensions of `ISS_Fish_caal` (default = all `1`).

- Wt_Srv_caal:

  Weight on the survey conditional age-at-length likelihood
  `[n_regions x n_years x n_seas x n_caal_lens x n_sexes x n_srv_fleets]`,
  the dimensions of `ISS_Srv_caal` (default = all `1`).

- fish_sel_pen_wts:

  Weights on the fishery selectivity smoothness penalties, as a named
  numeric vector or list (default = `NULL`, no penalties). Names left
  out get a weight of `0`. Options:

  - `"smooth_bin_curve"`: Second differences across bins

  - `"smooth_bin_diff"`: First differences across bins

  - `"smooth_yr_diff"`: First differences across years

  - `"smooth_yr_curve"`: Second differences across years

  - `"smooth_dome"`: Decreases across bins (dome shape)

  - `"smooth_mean_center"`: Mean of each year

  Each weight is a scalar or a vector with one value per model year, and
  the list may also hold `"bin_range"` (the first and last bin the
  penalties act over), `"normalize"` (whether the difference terms are
  divided by the number of bins or years, default `TRUE`) and
  `"yr_diff_ref"` (a reference log selectivity the first penalized year
  is pulled toward). An unnamed list of these, one per fleet, gives each
  fleet its own. The penalties act on the realized log selectivity, so
  they apply to any selectivity form. See
  [`resolve_sel_pen_wts`](https://chengmatt.github.io/SPoRC/dev/reference/resolve_sel_pen_wts.md)
  and
  [`Get_Selex_Smoothness_Penalty`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex_Smoothness_Penalty.md).

- ret_sel_pen_wts:

  Weights on the retained fishery selectivity smoothness penalties, in
  the same form as `fish_sel_pen_wts` (default = `NULL`).

- srv_sel_pen_wts:

  Weights on the survey selectivity smoothness penalties, in the same
  form as `fish_sel_pen_wts` (default = `NULL`).

## Value

Updated `input_list` with the likelihood and penalty weights in `$data`.

## See also

Other Model Setup:
[`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md),
[`Setup_Mod_Catch_and_F()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md),
[`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md),
[`Setup_Mod_Discard_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Discard_Comps.md),
[`Setup_Mod_FishIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md),
[`Setup_Mod_Fishsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md),
[`Setup_Mod_Movement()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md),
[`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md),
[`Setup_Mod_Retsel()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Retsel.md),
[`Setup_Mod_SrvIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md),
[`Setup_Mod_Srvsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md),
[`Setup_Mod_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md)
