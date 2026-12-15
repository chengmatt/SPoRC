# Process error penalty on one series of deviations

Penalty on one series of recruitment or catchability deviations, as iid
about a mean, a random walk, or an AR(1). The random walk and AR(1)
always step from the previous year, whether or not that year's deviation
is estimated, while a year whose own deviation is fixed contributes
nothing. The first year of a random walk has a diffuse prior, and the
first year of an AR(1) uses its stationary sd \\\sigma / \sqrt{1 -
\rho^2}\\.

## Usage

``` r
get_dev_pe_nLL(devs, is_est, sigma, dev_mu, PE_model, rho = 0, init_sd = 5)
```

## Arguments

- devs:

  Deviations of one series, by year.

- is_est:

  Whether each deviation is estimated (`1`) or fixed (`0`).

- sigma:

  Standard deviation of each year (so early and late periods can
  differ).

- dev_mu:

  Mean of each year. Not used by the random walk.

- PE_model:

  Process error structure: `1` iid, `2` random walk, `3` AR(1).

- rho:

  AR(1) correlation, natural scale (default = `0`). Only used when
  `PE_model = 3`.

- init_sd:

  Standard deviation of the first year of a random walk (default = `5`,
  effectively unconstrained). `NA` starts the walk at zero with its own
  sigma.

## Value

Negative log likelihood of each year, zero where the deviation is fixed.
