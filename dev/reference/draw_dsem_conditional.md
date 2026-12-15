# Draw unknown cells from their conditional distribution

Draw unknown cells from their conditional distribution

## Usage

``` r
draw_dsem_conditional(dsem_cond, n_sims)
```

## Arguments

- dsem_cond:

  Output of
  [`get_dsem_conditional`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_conditional.md).

- n_sims:

  Number of draws.

## Value

Matrix `[n_unknown_cells x n_sims]`.
