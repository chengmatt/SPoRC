# Store at-age observations, use flags and standard errors

Used for catch, discards and indices at age and their
population-specific forms. Data that are not supplied are stored as
arrays of zeros.

## Usage

``` r
do_at_age_data_setup(
  input_list,
  obs,
  use,
  se,
  data_source,
  fleet_field,
  pop = FALSE
)
```

## Arguments

- input_list:

  Input list with `$data`.

- obs:

  Observations, or `NULL`.

- use:

  The use flags, or `NULL`.

- se:

  Standard errors, or `NULL`.

- data_source:

  Name of the data, e.g., `"CatchAA"`.

- fleet_field:

  `"n_fish_fleets"` or `"n_srv_fleets"`.

- pop:

  Whether the data are population-specific (default = `FALSE`).

## Value

Updated `input_list` with the observations, use flags and standard
errors.
