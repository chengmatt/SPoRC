# Convert a CAAL composition type specification to a year by fleet matrix

Reads the same `"CompType_Year_x-y_Fleet_z"` strings used for the age
and length compositions, where `"terminal"` in place of the last year
runs the block to the last model year.

## Usage

``` r
parse_caal_type(CAAL_Type, n_yrs, n_fleets, what)
```

## Arguments

- CAAL_Type:

  Character vector of composition type specifications.

- n_yrs:

  Number of model years.

- n_fleets:

  Number of fleets.

- what:

  Name used in error messages.

## Value

Integer matrix `[n_yrs x n_fleets]` of composition type codes (`0`
aggregated, `1` split by region and sex, `2` joint by sex and split by
region, `999` none).
