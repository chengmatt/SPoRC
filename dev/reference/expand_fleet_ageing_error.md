# Expand a fleet-specific ageing error matrix to its full array

Helper function used for `AgeingError_fish` and `AgeingError_srv`, which
let each fleet have its own ageing error, with the shared `AgeingError`
as the default. Every fleet must have the same observed ages.

## Usage

``` r
expand_fleet_ageing_error(x, shared, n_fleets, what)
```

## Arguments

- x:

  Ageing error `[n_ages x n_obs_ages x n_fleets]` (constant over time)
  or `[n_years x n_ages x n_obs_ages x n_fleets]` (time-varying), or
  `NULL` for the shared matrix.

- shared:

  The shared ageing error `[n_years x n_ages x n_obs_ages]`.

- n_fleets:

  Number of fleets.

- what:

  Argument name used in messages.

## Value

Array `[n_years x n_ages x n_obs_ages x n_fleets]`.
