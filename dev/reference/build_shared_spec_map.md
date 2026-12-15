# Build a parameter map from an "est_all", "fix" or "est_shared\_..." option

Checks `spec` against every allowed option and builds the map with
[`build_pe_map`](https://chengmatt.github.io/SPoRC/dev/reference/build_pe_map.md).
When `use` is supplied, also checks that each parameter is informed by
enough observations.

## Usage

``` r
build_shared_spec_map(
  dims,
  spec,
  dim_abbrev,
  use = NULL,
  what = "parameter",
  min_obs = 2,
  warn_obs = 5
)
```

## Arguments

- dims:

  Named integer vector of array dimensions.

- spec:

  `"est_all"`, `"fix"`, or `"est_shared_"` followed by abbreviations of
  the dimensions shared across, in the order of `dim_abbrev` and joined
  by underscores.

- dim_abbrev:

  Named character vector of dimension abbreviations and names, in order,
  e.g., `c(r = "region", y = "year", seas = "season", f = "fleet")`.

- use:

  Array with the dimensions of `dims`, non-zero where an observation is
  used (default = `NULL`, no check). See
  [`check_spec_map_identifiable`](https://chengmatt.github.io/SPoRC/dev/reference/check_spec_map_identifiable.md).

- what:

  Parameter name, used in messages (default = `"parameter"`).

- min_obs:

  Parameters informed by fewer observations give an error (default =
  `2`).

- warn_obs:

  Parameters informed by fewer observations give a warning (default =
  `5`).

## Value

Factor map of length `prod(dims)`.
