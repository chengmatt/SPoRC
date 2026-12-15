# Flatten a reference point array into a named vector

Names each value by the prefix and its array indices (e.g.,
`b_ref_pt_1_2`).

## Usage

``` r
flatten_refpt(x, prefix)
```

## Arguments

- x:

  Reference point values, as a vector or array.

- prefix:

  Name stem, e.g., `"f_ref_pt"`.

## Value

Named numeric vector. A single value is named by the prefix alone.
