# Expand a natural mortality array over seasons

Helper function that repeats an annual natural mortality rate into every
season, giving
`[n_pop x n_regions x n_years x n_seas x n_ages x n_sexes]` by default.
An array that already has seasons is returned as given.

## Usage

``` r
expand_natmort_seasons(x, n_seas, seas_dim = 4, n_dim = 6)
```

## Arguments

- x:

  Natural mortality array, with or without seasons, or `NULL`.

- n_seas:

  Number of seasons.

- seas_dim:

  Position of the season dimension (default = `4`). The recruitment
  functions use a smaller array with seasons third.

- n_dim:

  Number of dimensions with seasons (default = `6`).

## Value

Array with `n_dim` dimensions and seasons in `seas_dim`.
