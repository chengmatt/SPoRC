# Turn off compositions a bin restriction leaves empty

Helper function that sets the `Use` indicator to `0` where a region,
year and season has no observations in the bins being fit. The
likelihood already skips such a composition, so the fit is unchanged,
but the one-step-ahead residuals would otherwise fit a flat composition
there. Anything turned off is reported in the setup messages.

## Usage

``` r
drop_empty_fitted_blocks(obs, use, bins_arr, bin_dim, what)
```

## Arguments

- obs:

  Observed composition array.

- use:

  `Use` indicator array, with the dimensions of `obs` without its bin
  and sex dimensions.

- bins_arr:

  Bin selection array `[n_obs_bins x n_fleets]`.

- bin_dim:

  Position of the bin dimension in `obs`, where sex is the next
  dimension and fleet the last.

- what:

  Data source name used in the message.

## Value

Updated `use`.
