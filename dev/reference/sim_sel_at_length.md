# Write one replicate's redrawn selectivity at length into the operating model

Writes the curve into the length compositions selected at length and,
when growth is rebuilt, into what
[`take_sim_growth_years`](https://chengmatt.github.io/SPoRC/dev/reference/take_sim_growth_years.md)
reads through each replicate's own size-age transition matrix. Without a
growth rebuild, selectivity at age is formed here from the operating
model's size-age transition matrix, as in the estimation model. So is
the weight at age of a fleet that weighs the fish it selects
(`fish_waa_selected` or `srv_waa_selected`). When selectivity and
retention are both at length, redrawing either one also changes the
share of the catch retained
([`get_ret_at_age`](https://chengmatt.github.io/SPoRC/dev/reference/get_ret_at_age.md))
and the weights of the landed and discarded fish.

## Usage

``` r
sim_sel_at_length(sim_env, type, sel_l, yrs, sim)
```

## Arguments

- sim_env:

  Simulation environment. With selectivity and retention both at length
  it needs `fish_sel_l` and `ret_sel_l`, set in
  [`Setup_Sim_Fishing`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fishing.md).

- type:

  `"fish"`, `"ret"` or `"srv"`.

- sel_l:

  Selectivity at length
  `[n_regions x n_yrs x n_lens x n_sexes x n_fleets]`.

- yrs:

  Fitted years to write.

- sim:

  Replicate index.

## Value

`invisible(NULL)`. `sim_env` is modified in place.
