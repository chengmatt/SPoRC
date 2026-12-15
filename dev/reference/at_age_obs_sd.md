# Standard deviation for one at-age observation

An at-age observation can use its own reported standard error, an
estimated value, or both, as for the aggregated indices.

## Usage

``` r
at_age_obs_sd(se, extra, form)
```

## Arguments

- se:

  Reported standard errors for the ages in one cell.

- extra:

  Estimated standard deviation for the same ages, on the natural scale.

- form:

  How the two are combined: `0` = the estimated value alone (the
  default, used when no errors are reported), `1` = the reported errors
  alone, `2` = added, `3` = added in quadrature.

## Value

Standard deviations, the length of `extra`.
