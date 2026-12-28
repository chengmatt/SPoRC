# Plot a dsem as a graph of its arrows

Draws one node per series and one edge per arrow, with a further node
`lag(series, k)` for a series that enters `k` years back. Paths are
solid edges (blue when the estimate is positive and red when negative),
sd lines are gray loops, and covariances are gray dashed lines with no
head. Requires the `igraph` package.

## Usage

``` r
plot_dsem_dag(
  x,
  sd_rep = NULL,
  edge_label = c("value_and_stars", "value", "name"),
  digits = 2,
  ...
)
```

## Arguments

- x:

  Output of
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md),
  or a model fitted with a dsem
  ([`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)
  then
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md)).

- sd_rep:

  `RTMB::sdreport` of the fitted model, used for the p values (default =
  `NULL`). Taken from `x$sd_rep` when the fit has one.

- edge_label:

  What to write on each edge (default = `"value_and_stars"`). Options:

  - `"value_and_stars"`: Estimate with stars for its p value (`***`
    below 0.001, `**` below 0.01, `*` below 0.05)

  - `"value"`: Estimate only

  - `"name"`: Parameter name

  Fixed arrows always show their value, and arrows from
  `read_dsem_arrows` that have not been fitted are labeled with names.

- digits:

  Number of digits shown for an estimate (default = `2`).

- ...:

  Further arguments passed to
  [`igraph::plot.igraph`](https://r.igraph.org/reference/plot.igraph.html),
  such as `vertex.size`.

## Value

The `igraph` object, invisibly. Its edge attributes hold each arrow's
lag, estimate, standard error and p value.

## References

Thorson, J. T., Andrews, A. G., Essington, T. E., and Large, S. I. 2024.
Dynamic structural equation models synthesize ecosystem dynamics
constrained by ecological mechanisms. Methods in Ecology and Evolution,
15: 744-755.
[doi:10.1111/2041-210X.14289](https://doi.org/10.1111/2041-210X.14289)

## See also

[`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md),
[`dsem_total_effect`](https://chengmatt.github.io/SPoRC/dev/reference/dsem_total_effect.md)
