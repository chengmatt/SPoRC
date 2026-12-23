# Whether at-age observations form a complete age by year grid

Checks that every combination of the observed years and ages of a fleet
is used, within each population, region, season and sex.

## Usage

``` r
at_age_block_complete(use_arr, f, n_dims, i_y, i_a)
```

## Arguments

- use_arr:

  Use array of the data.

- f:

  Fleet index.

- n_dims:

  Number of dimensions of `use_arr`.

- i_y:

  Position of the year dimension.

- i_a:

  Position of the age dimension.

## Value

`TRUE` when the grid is complete.
