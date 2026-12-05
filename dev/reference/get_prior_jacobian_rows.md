# Which prior rows add a Jacobian, read from the map

Under `prior_jacobian = 1` only the first row on each estimated
parameter adds the log-Jacobian, and a Dirichlet row leaves out the
proportions whose logits the map fixes.

## Usage

``` r
get_prior_jacobian_rows(data, parameters, mapping)
```

## Arguments

- data:

  Named list of model data.

- parameters:

  Named list of parameters, read for their dims.

- mapping:

  Named list of factor maps.

## Value

`NULL` unless `data$prior_jacobian` is `1`. Otherwise a list with a `0`
or `1` for each row of `fish_selex`, `ret_selex`, `srv_selex`, `h`,
`stray_rate` and `tagrep`, and for each row of `movement`,
`rec_region_prop` and `rec_seas_prop` a `0` or `1` for each proportion,
`1` where its logit adds to the Jacobian.
