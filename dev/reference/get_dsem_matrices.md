# Get the dsem path and innovation matrices

Fills \\I - B\\, where each path arrow puts its coefficient in \\B\\,
and the innovation covariance \\V = \Gamma^{T}\Gamma\\, where sd lines
fill the diagonal of \\\Gamma\\ and covariance lines fill the
off-diagonal. The cells are found once in
[`get_dsem_cells`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_cells.md),
so this function only writes the values. A moderated arrow takes its
coefficient in each year from the moderating series in `x_grid`. The
matrices are those of Thorson et al. (2024), as built by `make_matrices`
in the `dsem` package.

## Usage

``` r
get_dsem_matrices(
  dsem_beta,
  ln_dsem_sd,
  dsem_model,
  dsem_cells,
  x_grid = NULL,
  need_Vinv = TRUE,
  need_V = FALSE
)
```

## Arguments

- dsem_beta:

  Estimated path and covariance coefficients, one per line.

- ln_dsem_sd:

  Estimated sds, one per sd line, log scale.

- dsem_model:

  Output of
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md).

- dsem_cells:

  Output of
  [`get_dsem_cells`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_cells.md).

- x_grid:

  Grid values `[year x series]`, needed when an arrow is moderated
  (default = `NULL`).

- need_Vinv:

  Whether to form \\V^{-1}\\ (default = `TRUE`). Should be `FALSE` when
  a series has an sd of zero, since \\V\\ is then singular.

- need_V:

  Whether to return \\V\\ (default = `FALSE`).

## Value

A list with `IminusB` (sparse \\I - B\\), `Vinv` (sparse \\V^{-1}\\, or
`NULL` when not asked for), `V` (sparse, only when asked for and a
covariance line is present) and `sd_cell` (the innovation sd of each
cell, or `NULL` when a covariance line is present).

## References

Thorson, J. T., Andrews, A. G., Essington, T. E., and Large, S. I. 2024.
Dynamic structural equation models synthesize ecosystem dynamics
constrained by ecological mechanisms. Methods in Ecology and Evolution,
15: 744-755.
[doi:10.1111/2041-210X.14289](https://doi.org/10.1111/2041-210X.14289)

Thorson, J. T. dsem: Dynamic structural equation models. R package.
<https://james-thorson-noaa.github.io/dsem/>
