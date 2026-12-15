# Turn off empty compositions again after new observations are simulated

Helper function used in self tests and closed loop simulations, where
the observations are replaced but the `Use` indicators from setup are
kept. Under a bin restriction, a simulated composition can be empty in
the fitted bins, so
[`drop_empty_fitted_blocks`](https://chengmatt.github.io/SPoRC/dev/reference/drop_empty_fitted_blocks.md)
is run again on each composition data source. Nothing changes when no
data source is restricted.

## Usage

``` r
resync_fitted_blocks(data)
```

## Arguments

- data:

  List of data whose observation arrays have just been replaced.

## Value

Updated `data`.
