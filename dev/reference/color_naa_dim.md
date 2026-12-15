# Apply a correlation factor along one dimension of an array

Turns independent normals into normals correlated along one dimension,
the reverse of what the penalty does.

## Usage

``` r
color_naa_dim(x, L, dim_idx)
```

## Arguments

- x:

  Numeric array.

- L:

  Lower triangular factor of the dimension's correlation matrix.

- dim_idx:

  Dimension to apply it along.

## Value

An array dimensioned as `x`.
