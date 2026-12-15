# Extend an array along its year dimension

Helper function that adds years to the end of an array, such as the
biological, selectivity and sample size arrays in closed loop
simulations.

## Usage

``` r
extend_years(arr, n_years, yr_dim, fill = "zeros")
```

## Arguments

- arr:

  Array to extend.

- n_years:

  Number of years to add.

- yr_dim:

  Index of the year dimension.

- fill:

  How the added years are filled (default = `"zeros"`). Options:

  - `"zeros"`: Zeros

  - `"last"`: The last year with any value that is not `NA`, or `NA`
    when there is none

  - `"mean"`: The mean across years of each element, leaving out zeros
    and `NA` (zero when nothing is left)

  - `"F_pattern"`: Zeros, which tells
    [`predict_sim_fish_iss_fmort`](https://chengmatt.github.io/SPoRC/dev/reference/predict_sim_fish_iss_fmort.md)
    to update the sample sizes from projected fishing mortality

  - A number or array: That value, recycled

## Value

Array with `n_years` more years in `yr_dim`. Dimension labels are kept,
and the added years get blank labels.
