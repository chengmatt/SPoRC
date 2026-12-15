# Set up discard age and length compositions

Helper function used by
[`Setup_Mod_FishIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md)
to set up the discard age and length compositions, pooled and
population-specific, with their likelihoods, overdispersion parameters
and mapping.

## Usage

``` r
Setup_Mod_Discard_Comps(
  input_list,
  ObsFishAgeComps_discard,
  UseFishAgeComps_discard,
  ISS_FishAgeComps_discard,
  ObsFishLenComps_discard,
  UseFishLenComps_discard,
  ISS_FishLenComps_discard,
  FishAgeComps_discard_LikeType,
  FishLenComps_discard_LikeType,
  FishAgeComps_discard_Type,
  FishLenComps_discard_Type,
  ObsFishAgeComps_discard_pop,
  UseFishAgeComps_discard_pop,
  ISS_FishAgeComps_discard_pop,
  ObsFishLenComps_discard_pop,
  UseFishLenComps_discard_pop,
  ISS_FishLenComps_discard_pop,
  FishAgeComps_discard_pop_LikeType,
  FishLenComps_discard_pop_LikeType,
  FishAgeComps_discard_pop_Type,
  FishLenComps_discard_pop_Type,
  FishAgeComps_discard_bins = NULL,
  FishLenComps_discard_bins = NULL,
  FishAgeComps_discard_pop_bins = NULL,
  FishLenComps_discard_pop_bins = NULL,
  ...
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- ObsFishAgeComps_discard:

  Observed discard age compositions
  `[n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_fish_fleets]`
  (required).

- UseFishAgeComps_discard:

  Indicator for whether to fit each discard age composition
  `[n_regions x n_years x n_seas x n_fish_fleets]` (required).

- ISS_FishAgeComps_discard:

  Input sample sizes for the discard age compositions
  `[n_regions x n_years x n_seas x n_sexes x n_fish_fleets]`, or `NULL`
  to sum them from `ObsFishAgeComps_discard`.

- ObsFishLenComps_discard:

  Observed discard length compositions
  `[n_regions x n_years x n_seas x n_lens x n_sexes x n_fish_fleets]`
  (required).

- UseFishLenComps_discard:

  Indicator for whether to fit each discard length composition
  `[n_regions x n_years x n_seas x n_fish_fleets]` (required).

- ISS_FishLenComps_discard:

  Input sample sizes for the discard length compositions
  `[n_regions x n_years x n_seas x n_sexes x n_fish_fleets]`, or `NULL`
  to sum them from `ObsFishLenComps_discard`.

- FishAgeComps_discard_LikeType:

  Likelihood for the discard age compositions, with the same options as
  `FishAgeComps_LikeType` in
  [`Setup_Mod_FishIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md)
  (required).

- FishLenComps_discard_LikeType:

  Likelihood for the discard length compositions, with the same options
  as `FishAgeComps_LikeType` in
  [`Setup_Mod_FishIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md)
  (required).

- FishAgeComps_discard_Type:

  Discard age composition type, in the same form as `FishAgeComps_Type`
  in
  [`Setup_Mod_FishIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md)
  (required).

- FishLenComps_discard_Type:

  Discard length composition type, in the same form as
  `FishAgeComps_Type` in
  [`Setup_Mod_FishIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md)
  (required).

- ObsFishAgeComps_discard_pop:

  Observed population-specific discard age compositions
  `[n_pop x n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_fish_fleets]`
  (required).

- UseFishAgeComps_discard_pop:

  Indicator for whether to fit each population-specific discard age
  composition `[n_pop x n_regions x n_years x n_seas x n_fish_fleets]`
  (required).

- ISS_FishAgeComps_discard_pop:

  Input sample sizes for the population-specific discard age
  compositions
  `[n_pop x n_regions x n_years x n_seas x n_sexes x n_fish_fleets]`, or
  `NULL` to sum them from `ObsFishAgeComps_discard_pop`.

- ObsFishLenComps_discard_pop:

  Observed population-specific discard length compositions
  `[n_pop x n_regions x n_years x n_seas x n_lens x n_sexes x n_fish_fleets]`
  (required).

- UseFishLenComps_discard_pop:

  Indicator for whether to fit each population-specific discard length
  composition `[n_pop x n_regions x n_years x n_seas x n_fish_fleets]`
  (required).

- ISS_FishLenComps_discard_pop:

  Input sample sizes for the population-specific discard length
  compositions
  `[n_pop x n_regions x n_years x n_seas x n_sexes x n_fish_fleets]`, or
  `NULL` to sum them from `ObsFishLenComps_discard_pop`.

- FishAgeComps_discard_pop_LikeType:

  Likelihood for the population-specific discard age compositions, with
  the same options as `FishAgeComps_LikeType` in
  [`Setup_Mod_FishIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md)
  (required).

- FishLenComps_discard_pop_LikeType:

  Likelihood for the population-specific discard length compositions,
  with the same options as `FishAgeComps_LikeType` in
  [`Setup_Mod_FishIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md)
  (required).

- FishAgeComps_discard_pop_Type:

  Population-specific discard age composition type, in the same form as
  `FishAgeComps_Type` in
  [`Setup_Mod_FishIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md)
  (required).

- FishLenComps_discard_pop_Type:

  Population-specific discard length composition type, in the same form
  as `FishAgeComps_Type` in
  [`Setup_Mod_FishIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md)
  (required).

- FishAgeComps_discard_bins:

  Age bins each fleet's discard age compositions are fit over, as a list
  with one element per fleet (bin indices, or `NULL` for all bins) or an
  array `[n_obs_ages x n_fish_fleets]` of 0/1 weights (default = `NULL`,
  all bins). Bins are the observed ages, after any ageing error.

- FishLenComps_discard_bins:

  Length bins each fleet's discard length compositions are fit over, as
  in `FishAgeComps_discard_bins` (default = `NULL`, all bins).

- FishAgeComps_discard_pop_bins:

  Age bins each fleet's population-specific discard age compositions are
  fit over, as in `FishAgeComps_discard_bins` (default = `NULL`, all
  bins).

- FishLenComps_discard_pop_bins:

  Length bins each fleet's population-specific discard length
  compositions are fit over, as in `FishAgeComps_discard_bins` (default
  = `NULL`, all bins).

- ...:

  Starting values for the overdispersion and correlation parameters.

## Value

Updated `input_list` with discard composition data, parameters and
mapping.

## See also

Other Model Setup:
[`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md),
[`Setup_Mod_Catch_and_F()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md),
[`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md),
[`Setup_Mod_FishIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md),
[`Setup_Mod_Fishsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md),
[`Setup_Mod_Movement()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md),
[`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md),
[`Setup_Mod_Retsel()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Retsel.md),
[`Setup_Mod_SrvIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md),
[`Setup_Mod_Srvsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md),
[`Setup_Mod_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md),
[`Setup_Mod_Weighting()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
