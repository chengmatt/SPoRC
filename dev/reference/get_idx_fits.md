# Extract index fits

Gets the observed and predicted fishery and survey indices from a fitted
model, with their standard errors, 95% confidence intervals, log-scale
residuals and catchability blocks. Population-specific indices are
included when they are used. Note that `resid` is the plain log-scale
residual, not a one-step-ahead residual (see
[`get_osa`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md)
with `index_source` for those). The output can be plotted with
[`get_idx_fits_plot`](https://chengmatt.github.io/SPoRC/dev/reference/get_idx_fits_plot.md).

## Usage

``` r
get_idx_fits(data, rep, year_labs)
```

## Arguments

- data:

  Data list used to fit the model, with the observed indices, their
  standard errors, weights, `Use*` indicators and catchability blocks.

- rep:

  Report list from the fitted model, with `PredSrvIdx` and `PredFishIdx`
  `[n_pop x n_regions x n_years x n_seas x n_fleets]`. Pooled indices
  are summed across populations. When `SrvIdx_SD` or `FishIdx_SD` are
  reported (e.g., extra index sigma is estimated), these are used in
  place of the input standard errors.

- year_labs:

  Vector of year labels for the year dimension of the index arrays.

## Value

A data frame with columns `Region`, `Year`, `Seas`, `Fleet`, `Type`
(`"Survey"`, `"Fishery"`, `"Pop Survey"` or `"Pop Fishery"`), `obs`,
`value` (predicted), `se` (standard error divided by the square root of
the index weight), `lci` and `uci` (95% lognormal interval), `q_block`,
`resid` (log observed minus log predicted) and `Category` (type,
population, fleet, season and q block).

## See also

Other Model Diagnostics:
[`do_jitter()`](https://chengmatt.github.io/SPoRC/dev/reference/do_jitter.md),
[`do_likelihood_profile()`](https://chengmatt.github.io/SPoRC/dev/reference/do_likelihood_profile.md),
[`do_retrospective()`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md),
[`do_runs_test()`](https://chengmatt.github.io/SPoRC/dev/reference/do_runs_test.md),
[`get_caal_fits()`](https://chengmatt.github.io/SPoRC/dev/reference/get_caal_fits.md),
[`get_catch_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_catch_fits_plot.md),
[`get_comp_prop()`](https://chengmatt.github.io/SPoRC/dev/reference/get_comp_prop.md),
[`get_idx_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_idx_fits_plot.md),
[`get_model_rep_from_mcmc()`](https://chengmatt.github.io/SPoRC/dev/reference/get_model_rep_from_mcmc.md),
[`get_nLL_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_nLL_plot.md),
[`get_osa()`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md),
[`get_retrospective_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_plot.md),
[`get_retrospective_relative_difference()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_relative_difference.md),
[`plot_resids()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_resids.md)

## Examples

``` r
if (FALSE) { # \dontrun{
idx_fits <- get_idx_fits(
  data = data,
  rep = rep,
  year_labs = seq(1960, 2024, 1)
)
} # }
```
