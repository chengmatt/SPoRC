# Draw dsem series for every replicate

Draws the year by series grid for all replicates up front, which gives
the same draws across management procedures since the series do not
depend on the harvest. When `bias_correct_pe` is on, a linked
recruitment cell is drawn about minus half its variance given the known
cells
([`get_dsem_margvar`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_margvar.md)).
Fills `dsem_x_sim` `[n_yrs x n_series x n_sims]`, every linked array
(with `dsem_drawn` marking the cells) and `dsem_cov_obs_sim`
`[n_yrs x n_covariates x n_sims]` (`NA` where not observed), then
rebuilds growth and movement.

## Usage

``` r
draw_dsem_sim(sim_env)
```

## Arguments

- sim_env:

  Simulation environment from
  [`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
  built from a list set up by
  [`Setup_Sim_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_DSEM.md).

## Value

`invisible(NULL)`. `sim_env` is modified in place.
