# Set up dimensions for the estimation model

Creates the `input_list` used by the other model setup functions, with
model dimensions in `$data` and empty `$par` and `$map` lists. This is
the first function called when setting up a model, followed by
[`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md).

## Usage

``` r
Setup_Mod_Dim(
  years,
  ages,
  lens,
  n_pop = 1,
  natal_region = NULL,
  n_seas = 1,
  seasdur = if (n_seas == 1) 1 else rep(1/n_seas, n_seas),
  n_regions,
  n_sexes,
  n_fish_fleets,
  n_srv_fleets,
  n_proj_yrs_devs = 0,
  do_internal_comp_osa = FALSE,
  do_internal_conv_tag_osa = FALSE,
  bias_correct_pe = "rec",
  bias_correct_oe = 0,
  prior_jacobian = 0,
  verbose = FALSE,
  store_config = FALSE
)
```

## Arguments

- years:

  Model years (required), e.g., `1960:2024`.

- ages:

  Modeled ages (required), e.g., `2:31`. The last age is a plus group.

- lens:

  Length bins (required). `NULL` when lengths are not modeled.

- n_pop:

  Number of populations (default = `1`). Populations can have their own
  stock-recruitment relationship and natal region.

- natal_region:

  Natal region of each population, a vector of length `n_pop` (default =
  `NULL`). When `NULL`:

  - `n_regions = 1`: All populations are in region 1

  - `n_pop = n_regions`: One population per region (`1:n_pop`)

  - `n_pop = 1`: The population is in region 1

  Must be supplied when `n_pop > 1`, `n_regions > 1` and
  `n_pop != n_regions`.

- n_seas:

  Number of seasons in a year (default = `1`).

- seasdur:

  Duration of each season as a fraction of a year, a vector of length
  `n_seas` summing to one (default = `1` for one season, otherwise equal
  seasons).

- n_regions:

  Number of regions (required).

- n_sexes:

  Number of sexes, `1` or `2` (required).

- n_fish_fleets:

  Number of fishery fleets (required).

- n_srv_fleets:

  Number of survey fleets (required).

- n_proj_yrs_devs:

  Number of projection years for which deviations (e.g., `ln_RecDevs`,
  `move_devs`, `ln_fishsel_devs`, `ln_srvsel_devs`) are estimated
  (default = `0`). They do not change the fitted years, unless the
  standard deviation of a penalized deviation is also estimated, which
  they would pull down (treat the deviations as random effects in that
  case), or `dont_est_recdev_last` is above `0` in
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md),
  which is then set to `0` with a warning.

- do_internal_comp_osa:

  Whether OSA residuals can be computed for composition data (default =
  `FALSE`).

- do_internal_conv_tag_osa:

  Whether OSA residuals can be computed for conventional tagging data
  (default = `FALSE`).

- bias_correct_pe:

  Which log-scale process deviations are bias corrected, by centering
  them on minus half their variance (default = `"rec"`). Options:

  - `"none"` (`0`): None

  - `"rec"` (`1`): Recruitment and initial age deviations

  - `"all"` (`2`): Recruitment, initial age and numbers at age
    deviations

  The recruitment bias ramp (`do_rec_bias_ramp` in
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md))
  still applies to recruitment.

- bias_correct_oe:

  Whether lognormal observations are predicted at their mean (`1`) or
  median (`0`), by subtracting \\\sigma^2/2\\ from the log prediction
  (default = `0`).

- prior_jacobian:

  Whether a prior on the natural scale of a parameter estimated on the
  log or logit scale adds the log-Jacobian of that transformation
  (default = `0`). Options:

  - `0`: No, for penalized likelihood fits

  - `1`: Yes, for MCMC

  This applies to the `"par_normal"` selectivity prior, the beta priors
  on steepness, stray rate and tag reporting rate, and the Dirichlet
  priors on recruitment apportionment and unstructured movement.

- verbose:

  Whether setup messages are printed (default = `FALSE`).

- store_config:

  Whether the setup options are stored in `input_list$config` (default =
  `FALSE`).

## Value

An `input_list` containing:

- `$data`:

  Model dimensions (`years`, `ages`, `lens`, `n_pop`, `n_regions`,
  `natal_region`, `n_seas`, `seasdur`, `n_sexes`, `n_fish_fleets`,
  `n_srv_fleets`, `n_proj_yrs_devs`) and the bias correction and prior
  Jacobian settings.

- `$par`:

  Empty list for parameter starting values.

- `$map`:

  Empty list for parameter mapping.

`$verbose` and `$store_config` are also stored.

## See also

Other Model Setup:
[`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md),
[`Setup_Mod_Catch_and_F()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md),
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
