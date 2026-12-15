# Turn off data in some years

Sets the `Use` indicators of the chosen data sources to `0` in the given
years, and removes conventional tag cohorts released in those years.
This is used in a retrospective analysis and in closed loop simulations
to leave data out of the estimation model without changing the
observations.

## Usage

``` r
set_data_indicator_unused(
  data,
  unused_years,
  what = c("Catch", "Catch_pop", "Discard", "Discard_pop", "FishIdx", "FishIdx_pop",
    "FishAgeComps", "FishAgeComps_pop", "FishLenComps", "FishLenComps_pop",
    "FishAgeComps_discard", "FishAgeComps_discard_pop", "FishLenComps_discard",
    "FishLenComps_discard_pop", "SrvIdx", "SrvIdx_pop", "SrvAgeComps", "SrvAgeComps_pop",
    "SrvLenComps", "SrvLenComps_pop", "conv_tagging")
)
```

## Arguments

- data:

  List of data from the `Setup_Mod_*` functions.

- unused_years:

  Year indices to turn off (required). Indices outside
  `1:length(data$years)` are ignored.

- what:

  Data sources to turn off (default = all of them). Options:

  - `"Catch"`, `"Catch_pop"`: `UseCatch`, `UseCatch_pop`

  - `"Discard"`, `"Discard_pop"`: `UseDiscard`, `UseDiscard_pop`

  - `"FishIdx"`, `"FishIdx_pop"`: `UseFishIdx`, `UseFishIdx_pop`

  - `"FishAgeComps"`, `"FishAgeComps_pop"`, `"FishLenComps"`,
    `"FishLenComps_pop"`: The matching fishery composition indicators

  - `"FishAgeComps_discard"`, `"FishAgeComps_discard_pop"`,
    `"FishLenComps_discard"`, `"FishLenComps_discard_pop"`: The matching
    discard composition indicators

  - `"SrvIdx"`, `"SrvIdx_pop"`: `UseSrvIdx`, `UseSrvIdx_pop`

  - `"SrvAgeComps"`, `"SrvAgeComps_pop"`, `"SrvLenComps"`,
    `"SrvLenComps_pop"`: The matching survey composition indicators

  - `"conv_tagging"`: Tag cohorts released in `unused_years` are removed
    from `conv_tagged_fish`, `obs_conv_tag_fish_recap` and
    `conv_tag_release_indicator`, and `n_conv_tag_cohorts` is updated.
    Only used when any `use_conv_fish_tagging = 1`

## Value

Updated `data` with the chosen indicators set to `0` in `unused_years`,
and tag cohorts from those years removed.

## See also

Other Utility:
[`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md),
[`get_logistN_Sigma()`](https://chengmatt.github.io/SPoRC/dev/reference/get_logistN_Sigma.md),
[`get_par_est_info()`](https://chengmatt.github.io/SPoRC/dev/reference/get_par_est_info.md),
[`label_dims()`](https://chengmatt.github.io/SPoRC/dev/reference/label_dims.md),
[`post_optim_sanity_checks()`](https://chengmatt.github.io/SPoRC/dev/reference/post_optim_sanity_checks.md),
[`rho_trans()`](https://chengmatt.github.io/SPoRC/dev/reference/rho_trans.md),
[`sporc_fit`](https://chengmatt.github.io/SPoRC/dev/reference/sporc_fit.md)
