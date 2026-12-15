# Parse a per-fleet seasonal aggregation specification

Under `"spltSeas"` an observation is fit in its own season. Under
`"aggSeas"` the prediction is summed over the seasons of the year and
fit to one observation, which sits in the one season turned on in the
matching `Use` array.

## Usage

``` r
parse_seas_agg_spec(spec, arg_name, n_fleets)
```

## Arguments

- spec:

  Seasonal aggregation, one value per fleet or one value for all fleets
  (`NULL` gives `"spltSeas"` for every fleet). Options:

  - `"spltSeas"` (`0`): Fit in the season of the observation

  - `"aggSeas"` (`1`): Prediction summed over seasons and fit to one
    observation per year

- arg_name:

  Name of the argument being parsed, used in error messages.

- n_fleets:

  Number of fleets.

## Value

Integer vector of codes, length `n_fleets`.
