# Whether a fleet's selectivity is informed by data

Checks both the aggregated use array and the at-age use array, since a
fleet fit to catch or an index at age has no aggregated observations.

## Usage

``` r
sel_has_data(data, use_field, r, f)
```

## Arguments

- data:

  Model data list.

- use_field:

  `"Catch"`, `"Discard"`, `"FishIdx"` or `"SrvIdx"`.

- r:

  Region index.

- f:

  Fleet index.

## Value

`TRUE` when any data for that region and fleet are fit.
