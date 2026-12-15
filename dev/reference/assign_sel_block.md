# Assign a value to the cells of one selectivity block

Helper function that sets every region and year cell of one fleet in a
given selectivity block. It indexes with a logical matrix, since
[`which()`](https://rdrr.io/r/base/which.html) on a region by year
matrix gives positions rather than years, which writes the wrong years
in a spatial model.

## Usage

``` r
assign_sel_block(arr, blocks_arr, fleet, block, value)
```

## Arguments

- arr:

  Array `[n_regions x n_years x n_fleets]` to write into.

- blocks_arr:

  Selectivity blocks `[n_regions x n_years x n_fleets]`.

- fleet:

  Index of the fleet.

- block:

  Selectivity block to match.

- value:

  Number to assign.

## Value

Updated `arr`.
