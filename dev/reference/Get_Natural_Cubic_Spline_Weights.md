# Build natural cubic spline interpolation weights

Returns a weight matrix \\W\\ such that `W %*% y_nodes` is the natural
cubic spline through `y_nodes` at `x_nodes`, evaluated at `x_out`. \\W\\
depends only on the node and query positions, so the spline selectivity
in
[`Get_Selex`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex.md)
(`Selex_Model == 8`) is a pair of matrix products with the node
parameters.

## Usage

``` r
Get_Natural_Cubic_Spline_Weights(x_nodes, x_out)
```

## Arguments

- x_nodes:

  Strictly increasing node positions (generally rescaled to \\\[0,
  1\]\\).

- x_out:

  Positions where the spline is evaluated. Values outside
  `range(x_nodes)` are set to the nearest end node (no extrapolation).

## Value

A weight matrix dimensioned by `length(x_out)` and `length(x_nodes)`.
With one node this is a column of ones, and with two nodes it gives
linear interpolation.

## Examples

``` r
if (FALSE) { # \dontrun{
x_nodes <- seq(0, 1, length.out = 4)
x_out <- seq(0, 1, length.out = 20)
W <- Get_Natural_Cubic_Spline_Weights(x_nodes, x_out)
y_nodes <- c(0.1, 0.8, 0.6, 0.3)
W %*% y_nodes # interpolated curve at x_out
} # }
```
