# Set up catch, discards and fishing mortality for the estimation model

Sets up the observed catch and discards (aggregated or at age), fishing
mortality and its deviations, catch and discard observation error, and
discard mortality. Call after
[`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md).

## Usage

``` r
Setup_Mod_Catch_and_F(
  input_list,
  ObsCatch,
  ObsCatchAA = NULL,
  UseCatchAA = NULL,
  ObsCatchAA_SE = NULL,
  sigmaCAA_key = NULL,
  sigmaCAA_spec = "est",
  ObsDiscardAA = NULL,
  UseDiscardAA = NULL,
  ObsDiscardAA_SE = NULL,
  ObsDiscardAA_pop = NULL,
  UseDiscardAA_pop = NULL,
  ObsDiscardAA_pop_SE = NULL,
  ObsCatchAA_pop = NULL,
  UseCatchAA_pop = NULL,
  ObsCatchAA_pop_SE = NULL,
  sigmaCAA_pop_key = NULL,
  sigmaCAA_pop_spec = "est",
  sigmaDAA_key = NULL,
  sigmaDAA_spec = "est",
  sigmaDAA_pop_key = NULL,
  sigmaDAA_pop_spec = "est",
  CatchAA_Type = "spltRaggS",
  CatchAA_pop_Type = "spltRaggS",
  DiscardAA_Type = "spltRaggS",
  DiscardAA_pop_Type = "spltRaggS",
  Catch_seas_Type = NULL,
  Catch_pop_seas_Type = NULL,
  Discard_seas_Type = NULL,
  Discard_pop_seas_Type = NULL,
  CatchAA_seas_Type = NULL,
  CatchAA_pop_seas_Type = NULL,
  DiscardAA_seas_Type = NULL,
  DiscardAA_pop_seas_Type = NULL,
  CatchAA_LikeType = "lognormal",
  CatchAA_pop_LikeType = "lognormal",
  DiscardAA_LikeType = "lognormal",
  DiscardAA_pop_LikeType = "lognormal",
  CatchAA_sigma_form = "none",
  CatchAA_pop_sigma_form = "none",
  DiscardAA_sigma_form = "none",
  DiscardAA_pop_sigma_form = "none",
  AgeObsCorr_catch = "iid",
  AgeObsCorr_catch_pop = "iid",
  AgeObsCorr_discard = "iid",
  AgeObsCorr_discard_pop = "iid",
  rho_catch_spec = NULL,
  rho_catch_pop_spec = NULL,
  rho_discard_spec = NULL,
  rho_discard_pop_spec = NULL,
  UseCatch,
  catch_units = array("biom", dim = c(input_list$data$n_fish_fleets)),
  UseCatch_pop = array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas,
    input_list$data$n_fish_fleets)),
  ObsCatch_pop = NULL,
  Use_F_pen = 1,
  sigmaC_spec = "fix",
  sigmaC_pop_spec = "fix",
  sigmaF_spec = "fix",
  Fdev_model = "iid",
  Fdev_pen_center = "fixed",
  Fdev_rho_spec = "fix",
  ObsDiscard = NULL,
  UseDiscard = array(0, dim = c(input_list$data$n_regions, length(input_list$data$years),
    input_list$data$n_seas, input_list$data$n_fish_fleets)),
  discard_units = array("biom_frac", dim = c(input_list$data$n_fish_fleets)),
  UseDiscard_pop = array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas,
    input_list$data$n_fish_fleets)),
  ObsDiscard_pop = NULL,
  Use_dmr_pen = 0,
  sigmaD_spec = "fix",
  sigmaD_pop_spec = "fix",
  sigma_dmr_spec = "fix",
  dmr_mean_spec = "fix",
  dmr_dev_spec = "fix",
  ...,
  ln_F_mean_spec = "est"
)
```

## Arguments

- input_list:

  Input list from
  [`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md),
  with `$data`, `$par` and `$map`.

- ObsCatch:

  Observed aggregated catch
  `[n_regions x n_years x n_seas x n_fish_fleets]`, in `catch_units`
  (required). Where catch is not used, `NA` is a missing observation and
  fishing mortality is still estimated, while a recorded value
  (typically `0`) is a closure and fishing mortality is set to zero.

- ObsCatchAA:

  Observed catch at age
  `[n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_fish_fleets]`
  (default = `NULL`). Fits catch at age directly, with each age a
  lognormal observation, instead of aggregated catch and compositions. A
  fleet cannot use both. Ages are the columns of the fishery ageing
  error matrix, and catch summed over sexes goes in sex 1.

- UseCatchAA:

  Whether each catch at age observation is fit, same dimensions as
  `ObsCatchAA` (default = `NULL`). Cells that are not fit are treated as
  closures, as in `UseCatch`.

- ObsCatchAA_SE:

  Standard errors of `ObsCatchAA`, same dimensions (default = `NULL`).
  Only used when `CatchAA_sigma_form` is not `"none"`.

- sigmaCAA_key:

  Which ages, sexes and fleets share a catch at age observation error
  parameter `[n_obs_ages x n_sexes x n_fish_fleets]` (default = `NULL`,
  one per fleet). Equal values share a parameter and `NA` excludes a
  cell. For example, across five ages `1 2 3 4 5` gives one per age,
  `1 1 2 2 2` gives two age groups, and `1 1 1 1 1` gives one for the
  fleet. Each parameter needs at least two observations.

- sigmaCAA_spec:

  Whether `ln_sigmaCAA` is estimated (default = `"est"`). Options:
  `"est"` or `"fix"`.

- ObsDiscardAA:

  Observed discards at age, same dimensions as `ObsCatchAA` (default =
  `NULL`).

- UseDiscardAA:

  Whether each discard at age observation is fit, same dimensions as
  `ObsDiscardAA` (default = `NULL`).

- ObsDiscardAA_SE:

  Standard errors of `ObsDiscardAA` (default = `NULL`). Only used when
  `DiscardAA_sigma_form` is not `"none"`.

- ObsDiscardAA_pop:

  Observed population-specific discards at age
  `[n_pop x n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_fish_fleets]`
  (default = `NULL`).

- UseDiscardAA_pop:

  Whether each population-specific discard at age observation is fit,
  same dimensions as `ObsDiscardAA_pop` (default = `NULL`).

- ObsDiscardAA_pop_SE:

  Standard errors of `ObsDiscardAA_pop` (default = `NULL`). Only used
  when `DiscardAA_pop_sigma_form` is not `"none"`.

- ObsCatchAA_pop:

  Observed population-specific catch at age
  `[n_pop x n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_fish_fleets]`
  (default = `NULL`).

- UseCatchAA_pop:

  Whether each population-specific catch at age observation is fit, same
  dimensions as `ObsCatchAA_pop` (default = `NULL`).

- ObsCatchAA_pop_SE:

  Standard errors of `ObsCatchAA_pop` (default = `NULL`). Only used when
  `CatchAA_pop_sigma_form` is not `"none"`.

- sigmaCAA_pop_key:

  Sharing of the population-specific catch at age observation error
  `[n_pop x n_obs_ages x n_sexes x n_fish_fleets]`, as in `sigmaCAA_key`
  (default = `NULL`).

- sigmaCAA_pop_spec:

  Whether `ln_sigmaCAA_pop` is estimated (default = `"est"`). Options:
  `"est"` or `"fix"`.

- sigmaDAA_key:

  Sharing of the discard at age observation error
  `[n_obs_ages x n_sexes x n_fish_fleets]`, as in `sigmaCAA_key`
  (default = `NULL`).

- sigmaDAA_spec:

  Whether `ln_sigmaDAA` is estimated (default = `"est"`). Options:
  `"est"` or `"fix"`.

- sigmaDAA_pop_key:

  Sharing of the population-specific discard at age observation error
  `[n_pop x n_obs_ages x n_sexes x n_fish_fleets]`, as in `sigmaCAA_key`
  (default = `NULL`).

- sigmaDAA_pop_spec:

  Whether `ln_sigmaDAA_pop` is estimated (default = `"est"`). Options:
  `"est"` or `"fix"`.

- CatchAA_Type:

  How catch at age is reported across regions and sexes (default =
  `"spltRaggS"`). Options:

  - `"agg"` (`0`): Aggregated across regions and sexes

  - `"spltRaggS"` (`1`): Split by region, aggregated across sexes

  - `"aggRspltS"` (`2`): Aggregated across regions, split by sex

  - `"spltRspltS"` (`3`): Split by region and sex

  Specified as one value for all fleets, one per fleet, or by year and
  fleet (e.g., `"spltRaggS_Year_1-20_Fleet_1"`). Aggregated observations
  go in region 1 or sex 1.

- CatchAA_pop_Type:

  How population-specific catch at age is reported, same options as
  `CatchAA_Type` (default = `"spltRaggS"`).

- DiscardAA_Type:

  How discards at age are reported, same options as `CatchAA_Type`
  (default = `"spltRaggS"`).

- DiscardAA_pop_Type:

  How population-specific discards at age are reported, same options as
  `CatchAA_Type` (default = `"spltRaggS"`).

- Catch_seas_Type:

  Whether aggregated catch is reported by season or as an annual total,
  one value for all fleets or one per fleet (default = `NULL`, by
  season). Options:

  - `"spltSeas"` (`0`): Fit to the prediction in the season it is in

  - `"aggSeas"` (`1`): Fit to the prediction summed over seasons

  Under `"aggSeas"`, only one season per region and year can be used.
  Note that fishing mortality is still estimated by season, so the
  seasonal deviations should be shared or fixed.

- Catch_pop_seas_Type:

  Whether population-specific catch is reported by season or as an
  annual total, same options as `Catch_seas_Type` (default = `NULL`).

- Discard_seas_Type:

  Whether aggregated discards are reported by season or as an annual
  total, same options as `Catch_seas_Type` (default = `NULL`).

- Discard_pop_seas_Type:

  Whether population-specific discards are reported by season or as an
  annual total, same options as `Catch_seas_Type` (default = `NULL`).

- CatchAA_seas_Type:

  Whether catch at age is reported by season or as an annual total, same
  options as `Catch_seas_Type` (default = `NULL`).

- CatchAA_pop_seas_Type:

  Whether population-specific catch at age is reported by season or as
  an annual total, same options as `Catch_seas_Type` (default = `NULL`).

- DiscardAA_seas_Type:

  Whether discards at age are reported by season or as an annual total,
  same options as `Catch_seas_Type` (default = `NULL`).

- DiscardAA_pop_seas_Type:

  Whether population-specific discards at age are reported by season or
  as an annual total, same options as `Catch_seas_Type` (default =
  `NULL`).

- CatchAA_LikeType:

  Likelihood for catch at age, one value for all fleets or one per fleet
  (default = `"lognormal"`). Options: `"lognormal"` or `"normal"`.

- CatchAA_pop_LikeType:

  Likelihood for population-specific catch at age, same options as
  `CatchAA_LikeType` (default = `"lognormal"`).

- DiscardAA_LikeType:

  Likelihood for discards at age, same options as `CatchAA_LikeType`
  (default = `"lognormal"`).

- DiscardAA_pop_LikeType:

  Likelihood for population-specific discards at age, same options as
  `CatchAA_LikeType` (default = `"lognormal"`).

- CatchAA_sigma_form:

  Observation error for catch at age, one value for all fleets or one
  per fleet (default = `"none"`). Options:

  - `"none"`: Estimated parameter only

  - `"data"`: Supplied standard errors only (the parameter is fixed)

  - `"est_additive"`: Standard error plus the estimated parameter

  - `"est_quadrature"`: Standard error and estimated parameter added in
    quadrature

- CatchAA_pop_sigma_form:

  Observation error for population-specific catch at age, same options
  as `CatchAA_sigma_form` (default = `"none"`).

- DiscardAA_sigma_form:

  Observation error for discards at age, same options as
  `CatchAA_sigma_form` (default = `"none"`).

- DiscardAA_pop_sigma_form:

  Observation error for population-specific discards at age, same
  options as `CatchAA_sigma_form` (default = `"none"`).

- AgeObsCorr_catch:

  Correlation of catch at age observations across ages, one value for
  all fleets or one per fleet (default = `"iid"`). Options:

  - `"iid"`: Independent

  - `"1dar1"`: AR1 across ages

  - `"us"`: Unstructured correlation across ages

  - `"2dar1"`: AR1 across ages and years (requires the observed ages and
    years of the fleet to form a complete grid)

- AgeObsCorr_catch_pop:

  Correlation of population-specific catch at age observations, same
  options as `AgeObsCorr_catch` (default = `"iid"`).

- AgeObsCorr_discard:

  Correlation of discard at age observations, same options as
  `AgeObsCorr_catch` (default = `"iid"`).

- AgeObsCorr_discard_pop:

  Correlation of population-specific discard at age observations, same
  options as `AgeObsCorr_catch` (default = `"iid"`).

- rho_catch_spec:

  How the catch at age correlation parameters
  `[n_regions x n_sexes x n_fish_fleets]` are estimated (default =
  `NULL`, which is `"est_shared_r_s"`, one per fleet). Options:
  `"est_all"`, `"fix"`, or `"est_shared_"` followed by the dimensions
  shared across, from `r` (region), `s` (sex) and `f` (fleet) in that
  order and joined by underscores.

- rho_catch_pop_spec:

  How the population-specific catch at age correlation parameters are
  estimated, as in `rho_catch_spec` with a leading population dimension
  (token `p`) (default = `NULL`, which is `"est_shared_p_r_s"`).

- rho_discard_spec:

  How the discard at age correlation parameters are estimated, same
  options as `rho_catch_spec` (default = `NULL`, which is
  `"est_shared_r_s"`).

- rho_discard_pop_spec:

  How the population-specific discard at age correlation parameters are
  estimated, same options as `rho_catch_pop_spec` (default = `NULL`,
  which is `"est_shared_p_r_s"`).

- UseCatch:

  Whether each aggregated catch observation is fit, same dimensions as
  `ObsCatch` (required). Fishing mortality is estimated where catch is
  used, or where `ObsCatch` is `NA`.

- catch_units:

  Units of catch for each fleet `[n_fish_fleets]` (default = `"biom"`).
  Options: `"abd"` (`0`, numbers) or `"biom"` (`1`, biomass).

- UseCatch_pop:

  Whether each population-specific catch observation is fit, same
  dimensions as `ObsCatch_pop` (default = `0`).

- ObsCatch_pop:

  Observed population-specific catch
  `[n_pop x n_regions x n_years x n_seas x n_fish_fleets]`, in
  `catch_units` (default = `NULL`).

- Use_F_pen:

  Whether the penalty on the fishing mortality deviations is used
  (default = `1`). Options: `0` (no) or `1` (yes).

- sigmaC_spec:

  How `ln_sigmaC`, the aggregated catch observation error
  `[n_regions x n_years x n_seas x n_fish_fleets]`, is estimated
  (default = `"fix"`). Options:

  - `"est_all"`: One value for each region, year, season and fleet

  - `"est_shared_<dims>"`: Shared across the dimensions named, from `r`
    (region), `y` (year), `seas` (season) and `f` (fleet), in that order
    and joined by underscores. For example, `"est_shared_y"` is one
    value for each region, season and fleet, and
    `"est_shared_r_y_seas_f"` is one value for everything

  - `"fix"`: Fixed at the starting values, `log(0.01)` unless supplied
    through `...`

  Each estimated value must be informed by at least two observations, so
  it generally needs to be shared across years.

- sigmaC_pop_spec:

  How `ln_sigmaC_pop`, the population-specific catch observation error
  `[n_pop x n_regions x n_years x n_seas x n_fish_fleets]`, is estimated
  (default = `"fix"`). Same options as `sigmaC_spec`, and can also be
  shared across `pop` (population), which comes first (e.g.,
  `"est_shared_pop_r_y"`).

- sigmaF_spec:

  How `ln_sigmaF`, the fishing mortality process error
  `[n_regions x n_seas x n_fish_fleets]`, is estimated (default =
  `"fix"`). Options:

  - `"est_all"`: One value for each region, season and fleet

  - `"est_shared_<dims>"`: Shared across the dimensions named, from `r`
    (region), `seas` (season) and `f` (fleet), in that order and joined
    by underscores (e.g., `"est_shared_r_f"`)

  - `"fix"`: Fixed at the starting values, `log(1)` unless supplied
    through `...`

- Fdev_model:

  Process error model for the fishing mortality deviations (default =
  `"iid"`). Options:

  - `"iid"` (`1`): Independent

  - `"rw"` (`2`): Random walk, with a diffuse first year

  - `"ar1"` (`3`): AR1 with correlation `Fdev_rho`

  Under `"rw"` and `"ar1"`, years without catch can be skipped. See
  [`Get_Fdev_PE_loglik`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Fdev_PE_loglik.md).

- Fdev_pen_center:

  Center of the fishing mortality deviation penalty (default =
  `"fixed"`). Options: `"fixed"` (zero) or `"own_mean"` (the mean of the
  deviations). With `"own_mean"`, `ln_F_mean` should generally be fixed
  (`ln_F_mean_spec = "fix"`).

- Fdev_rho_spec:

  How `Fdev_rho` `[n_regions x n_seas x n_fish_fleets]` is estimated,
  same options as `sigmaF_spec` (default = `"fix"`). Only used under
  `Fdev_model = "ar1"`.

- ObsDiscard:

  Observed aggregated discards
  `[n_regions x n_years x n_seas x n_fish_fleets]`, in `discard_units`
  (default = `NULL`).

- UseDiscard:

  Whether each aggregated discard observation is fit, same dimensions as
  `ObsDiscard` (default = `0`).

- discard_units:

  Units of discards for each fleet `[n_fish_fleets]` (default =
  `"biom_frac"`). Options:

  - `"abd"` (`0`): Numbers

  - `"biom"` (`1`): Biomass

  - `"abd_frac"` (`2`): Fraction of catch in numbers

  - `"biom_frac"` (`3`): Fraction of catch in biomass

  Discards at age require `"abd"` or `"biom"`.

- UseDiscard_pop:

  Whether each population-specific discard observation is fit
  `[n_pop x n_regions x n_years x n_seas x n_fish_fleets]` (default =
  `0`).

- ObsDiscard_pop:

  Observed population-specific discards, same dimensions as
  `UseDiscard_pop`, in `discard_units` (default = `NULL`).

- Use_dmr_pen:

  Whether the penalty on the discard mortality deviations is used
  (default = `0`). Options: `0` (no) or `1` (yes). Should be `1` under
  `dmr_dev_spec = "est_all"` (a warning is given otherwise), and must be
  `0` under `dmr_dev_spec = "fix"`.

- sigmaD_spec:

  How `ln_sigmaD`, the aggregated discard observation error
  `[n_regions x n_years x n_seas x n_fish_fleets]`, is estimated, same
  options as `sigmaC_spec` (default = `"fix"`). When fixed, the value is
  `log(0.01)` unless supplied through `...`.

- sigmaD_pop_spec:

  How `ln_sigmaD_pop`, the population-specific discard observation error
  `[n_pop x n_regions x n_years x n_seas x n_fish_fleets]`, is
  estimated, same options as `sigmaC_pop_spec` (default = `"fix"`).

- sigma_dmr_spec:

  How `ln_sigma_dmr`, the discard mortality process error
  `[n_regions x n_seas x n_fish_fleets]`, is estimated, same options as
  `sigmaF_spec` (default = `"fix"`). When fixed, the value is `log(1)`
  unless supplied through `...`.

- dmr_mean_spec:

  How `logit_dmr_mean`, the mean discard mortality rate
  `[n_regions x n_seas x n_fish_fleets]`, is estimated, same options as
  `sigmaF_spec` (default = `"fix"`). When fixed, the value is `0` (a
  rate of 0.5) unless supplied through `...`.

- dmr_dev_spec:

  Whether `logit_dmr_devs`, the discard mortality deviations
  `[n_regions x n_years x n_seas x n_fish_fleets]`, are estimated
  (default = `"fix"`). Options:

  - `"est_all"`: Estimated where a fleet is fished (catch is used, or
    `ObsCatch` is `NA`), with or without discard observations

  - `"fix"`: Fixed at the starting values

- ...:

  Optional starting values: `ln_sigmaC`, `ln_sigmaC_pop`, `ln_sigmaF`,
  `Fdev_rho`, `ln_F_mean`, `ln_F_devs`, `ln_sigmaD`, `ln_sigmaD_pop`,
  `ln_sigma_dmr`, `logit_dmr_mean`, `logit_dmr_devs`, and the at-age
  parameters `ln_sigmaCAA`, `ln_sigmaCAA_pop`, `ln_sigmaDAA` and
  `ln_sigmaDAA_pop`.

- ln_F_mean_spec:

  Whether `ln_F_mean` is estimated (default = `"est"`). Options: `"est"`
  or `"fix"`. Must be named in full, since it comes after `...`. When
  fixed, `ln_F_mean` is `0` unless supplied, so `F = exp(ln_F_devs)`,
  and it must be used with `Fdev_pen_center = "own_mean"`,
  `Fdev_model = "rw"` or `Use_F_pen = 0`.

## Value

Updated `input_list` with catch, discard and fishing mortality data,
parameters and mapping.

## See also

Other Model Setup:
[`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md),
[`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md),
[`Setup_Mod_Discard_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Discard_Comps.md),
[`Setup_Mod_FishIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md),
[`Setup_Mod_Fishsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md),
[`Setup_Mod_Movement()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md),
[`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md),
[`Setup_Mod_Retsel()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Retsel.md),
[`Setup_Mod_SrvIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md),
[`Setup_Mod_Srvsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md),
[`Setup_Mod_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md),
[`Setup_Mod_Weighting()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
