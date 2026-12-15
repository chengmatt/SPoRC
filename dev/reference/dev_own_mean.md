# Weighted mean of a deviation series

Used as the center of a penalty when the level of the series is left to
the rest of the model, so only the spread of the deviations is
penalized.

## Usage

``` r
dev_own_mean(devs, wt)
```

## Arguments

- devs:

  Deviations, log scale.

- wt:

  Weight of each deviation, zero where it is not penalized.

## Value

The weighted mean, or `0` when the weights sum to less than two.
