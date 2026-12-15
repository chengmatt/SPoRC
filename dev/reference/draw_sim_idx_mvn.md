# Draw each multivariate normal index fleet's errors over its covariance

The cells a fleet's covariance covers are drawn together for each
replicate, as `t(chol(Cov)) %*% z`, so the draws have the covariance the
estimation model uses. Cells outside it (projection years) use the
common-factor approximation from
[`cov_to_factor`](https://chengmatt.github.io/SPoRC/dev/reference/cov_to_factor.md).

## Usage

``` r
draw_sim_idx_mvn(sim_env)
```

## Arguments

- sim_env:

  Simulation environment with `fish_idx_mvn` or `srv_idx_mvn` from
  [`build_idx_factor`](https://chengmatt.github.io/SPoRC/dev/reference/build_idx_factor.md).

## Value

`invisible(NULL)`. `sim_env` gains `fish_idx_mvn_eps` and
`srv_idx_mvn_eps`, one matrix `[n_rows x n_sims]` per multivariate
normal fleet, `NULL` for the others.
