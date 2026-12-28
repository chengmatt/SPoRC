# The fit's numbers at age innovations, for the operating model

The innovation of a state cell is the fitted state over its prediction
on the log scale, \\\ln N - \ln \hat{N}\\. Only the years, seasons and
ages the fit applies the state to are read, and every other cell is
zero.

## Usage

``` r
naa_eta_from_fit(ln_NAA, NAA_pred, data, n_yrs)
```

## Arguments

- ln_NAA:

  Fitted `ln_NAA`
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`.

- NAA_pred:

  Reported prediction of the numbers at age, dimensioned as `ln_NAA`.

- data:

  Data list from the fitted model, read for `naa_re_yrs`, `naa_re_seas`,
  `naa_re_ages` and `naa_re_where`.

- n_yrs:

  Number of leading years to read.

## Value

Array of innovations
`[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`.
