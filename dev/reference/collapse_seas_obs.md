# Collapse a year's seasonal observations into one annual observation

A data source set to `"aggSeas"` is reported once a year, so the true
values are summed over seasons and the observation error is applied once
to the total. The total is written into the season in `slot`, and the
other seasons are set to zero.

## Usage

``` r
collapse_seas_obs(
  true_arr,
  obs_arr,
  se_arr,
  seas_agg,
  like_type,
  y,
  sim,
  n_seas,
  n_regions,
  n_fleets,
  pop = FALSE,
  bias_correct_oe = 0,
  slot = rep(1, n_fleets),
  seas_wt = NULL
)
```

## Arguments

- true_arr:

  True values `[n_regions x n_yrs x n_seas x n_fleets x n_sims]`, or
  with a leading `n_pop` dimension.

- obs_arr:

  Observed values, dimensioned as `true_arr`.

- se_arr:

  Observation error sd, dimensioned as `true_arr` without replicates,
  read in the season the total is drawn into.

- seas_agg:

  Whether each fleet's observation is a year total `[n_fleets]`.

- like_type:

  Index likelihood for each fleet `[n_fleets]`, passed to
  [`draw_index_obs`](https://chengmatt.github.io/SPoRC/dev/reference/draw_index_obs.md).

- y, sim:

  Year and replicate indices.

- n_seas, n_regions, n_fleets:

  Model dimensions.

- pop:

  Whether the arrays have a leading `n_pop` dimension (default =
  `FALSE`).

- bias_correct_oe:

  Whether lognormal draws are at their mean (default = `0`).

- slot:

  Season each fleet's total is drawn into, from
  [`seas_agg_season`](https://chengmatt.github.io/SPoRC/dev/reference/seas_agg_season.md)
  (default = season 1 for all).

- seas_wt:

  Weights each season is multiplied by before summing
  `[n_regions x n_seas x n_fleets]` (default = `NULL`, unweighted). A
  fishery index uses
  [`get_fish_idx_seas_wt`](https://chengmatt.github.io/SPoRC/dev/reference/get_fish_idx_seas_wt.md),
  as in the estimation model.

## Value

List with the updated `true` and `obs` arrays.
