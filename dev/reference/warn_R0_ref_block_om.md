# Warn when the estimation and operating models start from different R0

The operating model builds its initial age structure from the `R0` block
in force in year one, while the estimation model uses `R0_ref_block`. If
the two differ, the estimation model cannot reproduce the operating
model's initial numbers at age, and a self-test measures that gap rather
than the feature being tested. Not needed under `use_rinit = 1`.

## Usage

``` r
warn_R0_ref_block_om(data, where)
```

## Arguments

- data:

  Data list from the estimation model.

- where:

  Name of the calling function, for the message.

## Value

`NULL`, invisibly. Called for the warning.
