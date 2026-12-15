# Build an AR(1) correlation matrix

Returns an \\n \times n\\ correlation matrix with element \\(i,j)\\
equal to \\\rho^{\|i-j\|}\\.

## Usage

``` r
get_AR1_CorrMat(n, rho)
```

## Arguments

- n:

  Matrix dimension (number of ages or length bins).

- rho:

  Correlation between neighboring bins, in \\(-1, 1)\\.

## Value

An \\n \times n\\ correlation matrix.

## Examples

``` r
if (FALSE) { # \dontrun{
get_AR1_CorrMat(10, 0.5)
} # }
```
