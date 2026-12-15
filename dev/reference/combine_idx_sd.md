# Combine reported index standard errors with an estimated component

Returns the total standard deviation used in the index likelihood.

## Usage

``` r
combine_idx_sd(se, extra, form)
```

## Arguments

- se:

  Reported standard errors.

- extra:

  Estimated component, natural scale, conformable with `se`.

- form:

  How the two are combined. Options:

  - `0`: `se` unchanged

  - `1`: Additive, `se + extra`

  - `2`: Quadrature, `sqrt(se^2 + extra^2)`

  - `3`: Replacement, `extra` replaces `se`

## Value

Total standard deviation, the same dimensions as `se`.
