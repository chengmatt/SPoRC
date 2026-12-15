# Prior rows that add a Jacobian

Under `prior_jacobian = 1`, only the first prior row on each estimated
parameter adds the log-Jacobian, and Dirichlet priors leave out
proportions that are fixed.

## Usage

``` r
get_prior_jacobian_rows(data, parameters, mapping)
```

## Arguments

- data:

  Model data list.

- parameters:

  Named list of parameters.

- mapping:

  Named list of parameter maps.

## Value

`NULL` unless `prior_jacobian = 1`. Otherwise a list with `0` or `1` for
each row of the `fish_selex`, `ret_selex`, `srv_selex`, `h`,
`stray_rate` and `tagrep` priors, and for each proportion of each row of
the `movement`, `rec_region_prop` and `rec_seas_prop` priors.
