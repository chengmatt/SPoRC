# Set up a conditional age-at-length data source

Helper function used by
[`Setup_Mod_FishIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md)
and
[`Setup_Mod_SrvIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md)
to check the CAAL arrays, convert the likelihood and composition types,
and set up the Dirichlet-multinomial overdispersion parameters and their
mapping. Only the multinomial and Dirichlet-multinomial are available,
since a CAAL row is generally a small sample with many zeros. Supplying
any CAAL data turns on `do_caal`, and the CAAL weights are set in
[`Setup_Mod_Weighting`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md).

## Usage

``` r
setup_caal_source(
  input_list,
  ObsCAAL,
  UseCAAL,
  ISS_CAAL,
  CAAL_LikeType,
  CAAL_Type,
  fleet_type
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- ObsCAAL:

  Observed CAAL
  `[n_regions x n_years x n_seas x n_caal_lens x n_obs_ages x n_sexes x n_fleets]`,
  or `NULL` for none. The length rows are the model length bins, or the
  columns of `CAAL_LenBinMap`.

- UseCAAL:

  Indicator for whether to fit each length bin
  `[n_regions x n_years x n_seas x n_caal_lens x n_fleets]`, or `NULL`
  for none.

- ISS_CAAL:

  Input sample sizes, the number aged in each length bin
  `[n_regions x n_years x n_seas x n_caal_lens x n_sexes x n_fleets]`.
  When `NULL`, it is summed from `ObsCAAL`.

- CAAL_LikeType:

  Likelihood for each fleet, length `n_fleets`: `"none"`,
  `"Multinomial"` or `"Dirichlet-Multinomial"`.

- CAAL_Type:

  Composition type specifications, in the same
  `"CompType_Year_x-y_Fleet_z"` form as the age and length compositions.

- fleet_type:

  Fleet type, `"Fish"` or `"Srv"`.

## Value

Updated `input_list` with CAAL data, parameters and mapping.
