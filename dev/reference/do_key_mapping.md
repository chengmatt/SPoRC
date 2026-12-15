# Map an at-age observation error from a key

Maps the observation error of at-age data (catch, discards and survey
indices, and their population-specific forms) from a key, where equal
values share a parameter and `NA` excludes a cell. Each parameter must
be informed by at least two observations.

## Usage

``` r
do_key_mapping(
  input_list,
  key,
  spec,
  par_name,
  fleet_field,
  use_field,
  starting_values = list(),
  pop = FALSE,
  default_shared = TRUE
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- key:

  Integer array `[n_obs_ages x n_sexes x n_fleets]`, with `n_pop` first
  when `pop = TRUE`, or `NULL` for the default set by `default_shared`.

- spec:

  `"est"` or `"fix"`.

- par_name:

  Parameter name, e.g., `"ln_sigmaCAA"`.

- fleet_field:

  `"n_fish_fleets"` or `"n_srv_fleets"`.

- use_field:

  Name of the use array, e.g., `"UseCatchAA"`. Ages a fleet never
  observes are excluded.

- starting_values:

  Named list of starting values (default =
  [`list()`](https://rdrr.io/r/base/list.html)).

- pop:

  Whether the data are population-specific (default = `FALSE`).

- default_shared:

  When `key` is `NULL`, whether there is one parameter per fleet
  (`TRUE`) or one per age and fleet (`FALSE`) (default = `TRUE`).

## Value

Updated `input_list` with the parameter and its mapping.
