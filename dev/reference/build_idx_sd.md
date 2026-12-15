# Build the total index standard deviation by fleet

Applies
[`combine_idx_sd`](https://chengmatt.github.io/SPoRC/dev/reference/combine_idx_sd.md)
to each fleet (the last dimension of `se`), for the aggregated arrays
`[n_regions x n_years x n_seasons x n_fleets]` and the
population-specific arrays, which have a leading population dimension.

## Usage

``` r
build_idx_sd(se, ln_sigma, form)
```

## Arguments

- se:

  Reported standard errors, with fleet as the last dimension.

- ln_sigma:

  Estimated component for each fleet, log scale.

- form:

  How the two are combined, see
  [`combine_idx_sd`](https://chengmatt.github.io/SPoRC/dev/reference/combine_idx_sd.md).

## Value

An array with the same dimensions as `se`.
