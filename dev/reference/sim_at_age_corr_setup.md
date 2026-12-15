# Set up the at-age residual correlation in the operating model

Helper function that stores the correlation form and the unconstrained
correlations of one at-age data source under the names the estimation
model uses, so the values from a fit pass straight through.

## Usage

``` r
sim_at_age_corr_setup(
  sim_list,
  tag,
  corr,
  rho,
  rho_year,
  us_pars,
  n_fleets,
  pop = FALSE
)
```

## Arguments

- sim_list:

  Simulation list with `n_regions`, `n_sexes` and `n_obs_ages`.

- tag:

  Data source, `"catch"`, `"discard"` or `"srv_idx"`.

- corr:

  Correlation form of each fleet, `"iid"`, `"1dar1"`, `"us"` or
  `"2dar1"` (or codes `0` to `3`), where `NULL` is `"iid"`.

- rho:

  Unconstrained correlation across ages
  `[n_regions x n_sexes x n_fleets]`, or `NULL` for zero.

- rho_year:

  Unconstrained correlation across years
  `[n_regions x n_sexes x n_fleets]`, or `NULL` for zero.

- us_pars:

  Unconstrained parameters of the unstructured correlation, by pair,
  region, sex and fleet, or `NULL` for zero.

- n_fleets:

  Number of fleets.

- pop:

  Whether the data source is population-specific, with a leading
  population dimension (default = `FALSE`).

## Value

Updated `sim_list` with `AgeObsCorr_<tag>`, `trans_rho_<tag>`,
`trans_rho_<tag>_year` and `trans_rho_<tag>_us`.
