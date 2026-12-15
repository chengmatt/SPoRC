# Get the data list names for an index or catch data source

Helper function that returns the names of the observed and `Use`
elements of `data` for an index or catch data source (e.g., `ObsFishIdx`
and `UseFishIdx`).

## Usage

``` r
index_osa_field_map(index_source, pop = FALSE)
```

## Arguments

- index_source:

  Index or catch data source, one of `"Catch"`, `"Discard"`,
  `"FishIdx"`, `"SrvIdx"`, or the at-age forms `"CatchAA"`,
  `"DiscardAA"` and `"SrvIdxAA"`.

- pop:

  Whether the data source is population-specific (default = `FALSE`).

## Value

A named list with `Obs` and `Use`.
