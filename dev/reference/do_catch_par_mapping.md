# Map a catch or fishing mortality parameter

Builds the map for one parameter of
[`Setup_Mod_Catch_and_F`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md),
such as the observation error of catch and discards, the process error
of fishing and discard mortality, or the mean discard mortality rate.

## Usage

``` r
do_catch_par_mapping(input_list, par_name, spec, dims, use = NULL)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- par_name:

  Parameter to map, such as `"ln_sigmaC"`.

- spec:

  How the parameter is estimated. Options: `"est_all"` (one value for
  each element), `"fix"`, or `"est_shared_"` followed by the dimensions
  shared across, from `pop` (population), `r` (region), `y` (year),
  `seas` (season) and `f` (fleet) in that order and joined by
  underscores (e.g., `"est_shared_r_y"`). Only dimensions in `dims` can
  be shared across.

- dims:

  Dimensions of the parameter in order, from `"pop"`, `"region"`,
  `"year"`, `"season"` and `"fleet"`.

- use:

  Array with the dimensions of the parameter, non-zero where an
  observation is used (default = `NULL`). When given, there is an error
  if a parameter is informed by fewer than two observations, and a
  warning if fewer than five.

## Value

Updated `input_list` with the map for `par_name`.
