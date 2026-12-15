# Check that each observation error parameter is informed by data

An observation error standard deviation informed by one observation
cannot be estimated (the likelihood goes to negative infinity as it
shrinks to zero), even though the optimizer may report convergence. This
counts the observations behind each parameter.

## Usage

``` r
check_spec_map_identifiable(
  map,
  use,
  spec,
  dims,
  dim_abbrev,
  what = "parameter",
  min_obs = 2,
  warn_obs = 5
)
```

## Arguments

- map:

  Factor map from
  [`build_shared_spec_map`](https://chengmatt.github.io/SPoRC/dev/reference/build_shared_spec_map.md).

- use:

  Array with the dimensions of the parameter, non-zero where an
  observation is used.

- spec:

  The option given, used in messages.

- dims:

  Named integer vector of array dimensions.

- dim_abbrev:

  Named character vector of dimension abbreviations.

- what:

  Parameter name, used in messages (default = `"parameter"`).

- min_obs:

  Parameters informed by fewer observations give an error (default =
  `2`).

- warn_obs:

  Parameters informed by fewer observations give a warning (default =
  `5`).

## Value

`invisible(NULL)`. Called for its errors and warnings.
