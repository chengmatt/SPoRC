# Set the solved dsem cells from the cells with an innovation

Set the solved dsem cells from the cells with an innovation

## Usage

``` r
set_dsem_solved_cells(x_grid, mu_grid, solve_mat, dsem_cells)
```

## Arguments

- x_grid:

  Grid values `[year x series]`.

- mu_grid:

  Series means `[year x series]`.

- solve_mat:

  Output of
  [`get_dsem_solve_mat`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_solve_mat.md).

- dsem_cells:

  Output of
  [`get_dsem_cells`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_cells.md).

## Value

`x_grid` with every solved cell set.
