# Parse a year by fleet specification into a matrix

Reads strings of the form `Value_Year_x-y_Fleet_f`, where `x` and `y`
are year indices (not calendar years) and `y` may be `"terminal"`. Every
year of every fleet must be covered, and later entries overwrite earlier
ones where they overlap.

## Usage

``` r
parse_year_fleet_spec(spec, arg_name, n_fleets, n_yrs, codes, check = NULL)
```

## Arguments

- spec:

  Character vector of specifications.

- arg_name:

  Name of the argument being parsed, used in error messages.

- n_fleets:

  Number of fleets.

- n_yrs:

  Number of years.

- codes:

  Named numeric vector of the accepted values and the code each one
  gives.

- check:

  Optional function called as `check(value, fleet)` for each entry,
  which returns an error message or `NULL` (default = `NULL`).

## Value

Numeric matrix `[n_yrs x n_fleets]` of codes.
