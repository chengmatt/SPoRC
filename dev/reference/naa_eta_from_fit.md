# Read a fit's numbers-at-age innovations for the operating model

The innovation of a state cell is the fitted state over its prediction
on the log scale, \\\ln N - \ln \hat{N}\\. Only the years, seasons and
ages the fit applies the state to are read. Every other cell is zero,
since `ln_NAA` holds its starting value there and the estimation model
leaves those numbers on their prediction.

## Usage

``` r
naa_eta_from_fit(ln_NAA, NAA_pred, data, n_yrs)
```

## Arguments

- ln_NAA:

  Fitted `ln_NAA`, `[pop, region, year, season, age, sex]`.

- NAA_pred:

  Reported prediction of the numbers at age, same shape.

- data:

  Data list of the fit, read for `naa_re_yrs`, `naa_re_seas` and
  `naa_re_ages`.

- n_yrs:

  Number of leading years to read.

## Value

Array `[pop, region, n_yrs, season, age, sex]` of innovations.
