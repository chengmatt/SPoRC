# Get the precision matrix of the dsem cells with an innovation

With no solved cells this is \\(I - B)^{T} V^{-1} (I - B)\\. When a
series has an sd of zero, the solved cells are substituted into the
other rows, giving \\S^{T} V\_{oo}^{-1} S\\ with \\S = (I - B)\_{oo} -
(I - B)\_{ou}(I - B)\_{uu}^{-1}(I - B)\_{uo}\\.

## Usage

``` r
get_dsem_Q_oo(IminusB, parts, solve_mat, dsem_cells)
```

## Arguments

- IminusB:

  Sparse \\I - B\\, from
  [`get_dsem_matrices`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_matrices.md).

- parts:

  The rest of the output of
  [`get_dsem_matrices`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_matrices.md)
  (\\V^{-1}\\, \\V\\ or the sds).

- solve_mat:

  Output of
  [`get_dsem_solve_mat`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_solve_mat.md).

- dsem_cells:

  Output of
  [`get_dsem_cells`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_cells.md).

## Value

A sparse precision matrix over the cells with an innovation.
