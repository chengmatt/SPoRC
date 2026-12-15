# Expand an at-age aggregation setting to a year by fleet matrix

Takes either a bare value or `Value_Year_x-y_Fleet_f` specifications,
and returns a year by fleet matrix of codes in both cases.

## Usage

``` r
at_age_type_matrix(type, n_fleets, n_yrs, arg_name = "at-age Type")
```

## Arguments

- type:

  Aggregation, as one value for all fleets, one value per fleet,
  `Value_Year_x-y_Fleet_f` specifications, or the numeric codes.
  Options:

  - `"agg"` (`0`): Aggregated by region and sex

  - `"spltRaggS"` (`1`): Split by region, aggregated by sex

  - `"aggRspltS"` (`2`): Aggregated by region, split by sex

  - `"spltRspltS"` (`3`): Split by region and sex

- n_fleets:

  Number of fleets.

- n_yrs:

  Number of years.

- arg_name:

  Name of the argument being set, used in error messages (default =
  `"at-age Type"`).

## Value

Numeric matrix `[n_yrs x n_fleets]` of codes.
