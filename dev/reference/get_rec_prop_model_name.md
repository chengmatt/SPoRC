# Name of the process for yearly deviations of the recruitment proportions

Name of the process for yearly deviations of the recruitment proportions

## Usage

``` r
get_rec_prop_model_name(model)
```

## Arguments

- model:

  `rec_seas_prop_model` or `rec_pop_prop_model`, as a name or its code
  (1 = none, 2 = iid, 3 = rw, 4 = ar1). `NULL` is read as none.

## Value

`"none"`, `"iid"`, `"rw"` or `"ar1"`.
