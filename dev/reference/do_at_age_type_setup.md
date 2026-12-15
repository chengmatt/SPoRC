# Set how at-age data are reported across regions and sexes

Stores the `_Type` code of at-age data by year and fleet. Aggregated
observations go in region 1 or sex 1, and use flags elsewhere on an
aggregated dimension give an error.

## Usage

``` r
do_at_age_type_setup(
  input_list,
  type,
  data_source,
  fleet_field,
  use_field,
  pop = FALSE
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- type:

  One of `"agg"`, `"spltRaggS"`, `"aggRspltS"` or `"spltRspltS"`, given
  once or once per fleet, or year and fleet specifications such as
  `"spltRaggS_Year_1-20_Fleet_1"` covering every year of every fleet.

- data_source:

  Name of the data, e.g., `"CatchAA"`.

- fleet_field:

  `"n_fish_fleets"` or `"n_srv_fleets"`.

- use_field:

  Name of the use array of the data.

- pop:

  Whether the data are population-specific (default = `FALSE`).

## Value

Updated `input_list` with `$data$<data_source>_Type`
`[n_years x n_fleets]`.
