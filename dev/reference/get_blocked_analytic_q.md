# Solve catchability analytically within each time block

Solves catchability from the observed and predicted index rather than
estimating it, separately within each catchability time block (a single
block, the default, gives one value for the whole series). The two forms
follow `q_type`:

- Arithmetic (`1`): \\\hat q_b = \sum\_{i \in b} o_i / \sum\_{i \in b}
  p_i\\, the ratio of the block's mean observed to mean predicted value

- Geometric (`2`): \\\log \hat q_b = \sum\_{i \in b}(\log o_i - \log
  p_i) / n_b\\, the block's mean log ratio, which is the lognormal
  maximum likelihood estimate

A block with no observations takes the value pooled over every
observation.

## Usage

``` r
get_blocked_analytic_q(q_type, obs_vec, pred_vec, yr_obs, blk_yr, n_blk)
```

## Arguments

- q_type:

  Scaling, `1` = arithmetic, `2` = geometric.

- obs_vec:

  Observed index values.

- pred_vec:

  Predicted index values before scaling, the same length as `obs_vec`.

- yr_obs:

  Year index of each observation.

- blk_yr:

  Block of each year `[n_yrs]`.

- n_blk:

  Number of blocks for this fleet and region.

## Value

Solved catchability by year `[n_yrs]`.
