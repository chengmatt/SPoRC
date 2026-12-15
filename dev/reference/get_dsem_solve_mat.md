# Get the matrix that solves the cells with no innovation

A series with an sd of zero has no innovation, so its cells \\u\\ are
set by the other cells \\o\\ through \\x_u - \mu_u = -(I -
B)\_{uu}^{-1}(I - B)\_{uo}(x_o - \mu_o)\\. This returns \\(I -
B)\_{uu}^{-1}(I - B)\_{uo}\\, kept sparse.

## Usage

``` r
get_dsem_solve_mat(IminusB, dsem_cells)
```

## Arguments

- IminusB:

  Sparse \\I - B\\, from
  [`get_dsem_matrices`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_matrices.md).

- dsem_cells:

  Output of
  [`get_dsem_cells`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_cells.md).

## Value

A sparse matrix with one row per solved cell and one column per cell
with an innovation, or `NULL` when no cells are solved.
