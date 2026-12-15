# Collapse a seasonal natural mortality array to an annual rate

Helper function that sums the rates over seasons, weighted by season
duration, for anything that steps a whole year at once (equilibrium and
the plus group).

## Usage

``` r
collapse_natmort_annual(natmort, seasdur, seas_dim = 4)
```

## Arguments

- natmort:

  Natural mortality array with a season dimension.

- seasdur:

  Season durations, summing to one.

- seas_dim:

  Position of the season dimension (default = `4`).

## Value

`natmort` with seasons summed out.
