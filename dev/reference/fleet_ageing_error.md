# Read the fleet-specific ageing error of a fitted model

Helper function used by the diagnostics to read the same ageing error
the objective read. A model fit before `AgeingError_fish` and
`AgeingError_srv` existed has only the shared matrix, which is repeated
across fleets.

## Usage

``` r
fleet_ageing_error(data, shared, which)
```

## Arguments

- data:

  List of data from the fitted model.

- shared:

  The shared ageing error `[n_years x n_ages x n_obs_ages]`.

- which:

  Fleet type, `"fish"` or `"srv"`.

## Value

Array `[n_years x n_ages x n_obs_ages x n_fleets]`.
