# Dimensions of an at-age observation array

At-age observations are dimensioned by region, year, season, observed
age, sex and fleet, with population first for the population-specific
data.

## Usage

``` r
at_age_dims(input_list, fleet_field, pop = FALSE)
```

## Arguments

- input_list:

  Input list with `$data`.

- fleet_field:

  `"n_fish_fleets"` or `"n_srv_fleets"`.

- pop:

  Whether the data are population-specific (default = `FALSE`).

## Value

Integer vector of dimensions.
