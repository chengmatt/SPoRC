# Get the data list names for a composition data source

Helper function that returns the names of the `data` elements for a
composition data source (e.g., `ObsFishAgeComps`, `ISS_FishAgeComps`,
`FishAgeComps_Type`).

## Usage

``` r
comp_osa_field_map(comp_source, pop = FALSE, discard = FALSE)
```

## Arguments

- comp_source:

  Composition data source, one of `"FishAge"`, `"FishLen"`, `"SrvAge"`
  or `"SrvLen"`.

- pop:

  Whether the data source is population-specific (default = `FALSE`).

- discard:

  Whether the data source is discards (default = `FALSE`). Only valid
  for `"FishAge"` and `"FishLen"`.

## Value

A named list of names: `Obs`, `ISS`, `Wt`, `Use`, `Type`, `LikeType`,
`Bins` and `n_fleets_field`.
