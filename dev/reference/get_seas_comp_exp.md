# Expected composition numbers for the seasons an observation is fit to

A composition fit as `"aggSeas"` is compared to numbers summed over all
seasons of the year before they are made into proportions, while one fit
as `"spltSeas"` uses its own season.

## Usage

``` r
get_seas_comp_exp(ExpArr, y, seas, f, seas_agg, p = NULL)
```

## Arguments

- ExpArr:

  Predicted numbers
  `[n_pop x n_regions x n_yrs x n_seas x n_bins x n_sexes x n_fleets]`.

- y:

  Year index of the observation.

- seas:

  Season index of the observation.

- f:

  Fleet index of the observation.

- seas_agg:

  Whether the observation is a total over seasons (`1`) or not (`0`).

- p:

  Population index (default = `NULL`, summed over populations for a
  regional data source).

## Value

Predicted numbers `[n_regions x n_bins x n_sexes]`.
