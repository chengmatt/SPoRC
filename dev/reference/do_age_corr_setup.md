# Set the correlation across ages for at-age data

Sets up the correlation of at-age observations and maps its parameters.

## Usage

``` r
do_age_corr_setup(
  input_list,
  corr,
  data_source,
  fleet_field,
  use_field,
  starting_values = list(),
  rho_spec = NULL,
  pop = FALSE
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- corr:

  Correlation across ages, given once or once per fleet. Options:
  `"iid"`, `"1dar1"` (AR1 by age distance), `"us"` (unstructured) or
  `"2dar1"` (AR1 over ages and years, which requires the observed ages
  and years of the fleet to form a complete grid).

- data_source:

  Name of the data: `"catch"`, `"discard"`, `"fish_idx"` or `"srv_idx"`.

- fleet_field:

  `"n_fish_fleets"` or `"n_srv_fleets"`.

- use_field:

  Name of the use array of the data.

- starting_values:

  Named list of starting values (default =
  [`list()`](https://rdrr.io/r/base/list.html)).

- rho_spec:

  How the correlation parameters are shared (default = `NULL`, which is
  `"est_shared_r_s"`, or `"est_shared_p_r_s"` when `pop = TRUE`).
  Options: `"est_all"`, `"fix"`, or `"est_shared_"` followed by `p`
  (population, when `pop = TRUE`), `r` (region), `s` (sex) and `f`
  (fleet), in that order and joined by underscores.

- pop:

  Whether the data are population-specific (default = `FALSE`).

## Value

Updated `input_list` with the correlation option, parameters and
mapping.
