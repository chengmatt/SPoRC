# Extract a named element from a list, or zero

Helper function that returns a named element when it exists and is not
`NULL`, and `0` otherwise, so a missing report field adds nothing to a
likelihood sum.

## Usage

``` r
safe_extract(obj, name)
```

## Arguments

- obj:

  Named list, such as the report of a fitted model.

- name:

  Element name.

## Value

`obj[[name]]`, or `0`.
