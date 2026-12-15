# Evaluate an at-age data source

Computes the at-age negative log-likelihood for every fleet in one data
source, from observations already transformed by
[`prep_at_age_obs`](https://chengmatt.github.io/SPoRC/dev/reference/prep_at_age_obs.md)
and registered with
[`OBS`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html). The dimensions
summed over, the error structure, the use of reported standard errors
and the density (lognormal or normal) can all differ by fleet. Ages
within a cell can be independent, AR(1) across ages, or have an
unstructured correlation, and a fleet can instead use a separable AR(1)
over age and year, which needs a complete block of ages by years.

## Usage

``` r
get_at_age_source_nLL(
  obs_t,
  use,
  ln_sigma,
  source,
  pop,
  arrays,
  obs_se = NULL,
  sd_form = 0,
  like_type = 0,
  const = 0,
  corr_type = 0,
  trans_rho = 0,
  trans_rho_year = 0,
  us_pars = NULL,
  aa_type = 1,
  seas_agg = 0,
  ageing_error = NULL,
  bias_correct_oe = 0
)
```

## Arguments

- obs_t:

  Registered observations, one per cell fit in `use`, in
  [`which()`](https://rdrr.io/r/base/which.html) order, on the scale of
  each fleet's likelihood.

- use:

  Whether each cell is fit (`0` or `1`)
  `[n_regions x n_yrs x n_seas x n_obs_ages x n_sexes x n_fleets]`, with
  a leading `n_pop` dimension when `pop = TRUE`.

- ln_sigma:

  Log observation error `[n_obs_ages x n_sexes x n_fleets]`, with a
  leading `n_pop` dimension when `pop = TRUE`.

- source:

  Data source, passed to
  [`get_at_age_prediction`](https://chengmatt.github.io/SPoRC/dev/reference/get_at_age_prediction.md).

- pop:

  Whether this is the population-specific data source, whose arrays have
  a leading population dimension and whose observations are never summed
  over populations.

- arrays:

  Model arrays, passed to
  [`get_at_age_prediction`](https://chengmatt.github.io/SPoRC/dev/reference/get_at_age_prediction.md).

- obs_se:

  Reported standard errors, with the same dimensions as `use` (default =
  `NULL`). Only used by fleets whose `sd_form` uses them.

- sd_form:

  How reported and estimated errors are combined, by fleet (default =
  `0`). See
  [`at_age_obs_sd`](https://chengmatt.github.io/SPoRC/dev/reference/at_age_obs_sd.md).

- like_type:

  Likelihood by fleet: `0` = lognormal, `1` = normal (default = `0`).

- const:

  Small constant added inside the log for lognormal cells, as for the
  aggregated data (default = `0`).

- corr_type:

  Correlation by fleet (default = `0`): `0` = `"iid"`, `1` = `"1dar1"`,
  `2` = `"us"`, `3` = `"2dar1"`.

- trans_rho:

  Correlation across ages on the unconstrained scale
  `[n_regions x n_sexes x n_fleets]`, with a leading `n_pop` dimension
  when `pop = TRUE` (default = `0`).

- trans_rho_year:

  Correlation across years on the unconstrained scale, with the same
  dimensions as `trans_rho` (default = `0`). Only used under `"2dar1"`.

- us_pars:

  Unstructured correlation parameters on the unconstrained scale, by
  pair and the dimensions of `trans_rho` (default = `NULL`). Only used
  under `"us"`.

- aa_type:

  Aggregation type codes, as a matrix `[n_yrs x n_fleets]` or one per
  fleet for every year (default = `1`). See
  [`at_age_split`](https://chengmatt.github.io/SPoRC/dev/reference/at_age_split.md).

- seas_agg:

  Whether each fleet's observations are compared to the sum over every
  season of the year (`1`) or to the season they are in (`0`) (default =
  `0`).

- ageing_error:

  Fishery or survey ageing error from model ages to observed ages
  `[n_years x n_ages x n_obs_ages x n_fleets]` (default = `NULL`, the
  observed ages are the model ages). Its observed ages must match the
  age dimension of `use`.

- bias_correct_oe:

  Whether lognormal predictions are bias corrected, by subtracting
  \\\sigma^2 / 2\\ from the log prediction (default = `0`). Only used by
  lognormal fleets.

## Value

A list with `nLL` and `pred`, both with the same dimensions as `use` and
zero wherever nothing is fit.
