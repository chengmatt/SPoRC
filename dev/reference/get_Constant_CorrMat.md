# Build a constant correlation matrix

Returns an \\n \times n\\ correlation matrix with ones on the diagonal
and \\\rho\\ everywhere else. Used for the correlation across sexes in
the 2D logistic normal composition likelihood (`comp_like = 4`).

## Usage

``` r
get_Constant_CorrMat(n, rho)
```

## Arguments

- n:

  Matrix dimension (generally `n_sexes`).

- rho:

  Correlation between any two elements, in \\(-1, 1)\\.

## Value

An \\n \times n\\ correlation matrix.

## Examples

``` r
if (FALSE) { # \dontrun{
get_Constant_CorrMat(2, 0.5)
} # }
```
