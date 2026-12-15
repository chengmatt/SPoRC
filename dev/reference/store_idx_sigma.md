# Store the estimated part of an index sd in the operating model

Helper function that stores the index sd form and its estimated part, so
the operating model draws at the same combination of reported and
estimated error the estimation model uses, and the reported errors it
passes to a refit are the ones the fit read.

## Usage

``` r
store_idx_sigma(sim_list, data_name, form, ln_sigma, n_fleets)
```

## Arguments

- sim_list:

  Simulation list.

- data_name:

  Index, `"FishIdx"`, `"FishIdx_pop"`, `"SrvIdx"` or `"SrvIdx_pop"`.

- form:

  Sd form, code `0` to `3` (see
  [`combine_idx_sd`](https://chengmatt.github.io/SPoRC/dev/reference/combine_idx_sd.md)).

- ln_sigma:

  Estimated part of the sd for each fleet, log scale, or `NULL` under
  form `0`.

- n_fleets:

  Number of fleets.

## Value

Updated `sim_list` with `sigma<data_name>_form` and
`ln_sigma<data_name>`.
