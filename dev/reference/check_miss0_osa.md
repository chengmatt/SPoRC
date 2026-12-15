# Stop when a logistic normal with zeros dropped is used with internal residuals

Dropping zeros leaves a different number of observations in each cell,
which cannot be used with the internal one-step-ahead composition
residuals (`do_internal_comp_osa = TRUE`).

## Usage

``` r
check_miss0_osa(input_list, like_vals, arg_name)
```

## Arguments

- input_list:

  Input list with `$data`.

- like_vals:

  Likelihood codes for this data source.

- arg_name:

  Name of the argument being checked, used in the error message.

## Value

`NULL`, invisibly. Called for its error.
