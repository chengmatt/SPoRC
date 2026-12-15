# Data and parameter lists for a dsem written from scratch

Stands in for a fit when the operating model sets its own dsem. The
arrows are read against the operating model's arrays, with every cell
estimated, and the values given become the parameters. Only recruitment,
numbers at age and catchability can be named.

## Usage

``` r
scratch_dsem_fit(
  sim_list,
  dsem_arrows,
  dsem_values,
  dsem_processes,
  dsem_cov_mu,
  dsem_cov_obs_sd,
  mod_var_logscale,
  dsem_variance = "conditional",
  dsem_cov_family = NULL,
  dsem_cov_tweedie_p = NULL,
  dsem_cov_link = NULL
)
```

## Arguments

- sim_list:

  Simulation list with the dimensions and arrays.

- dsem_arrows, dsem_values, dsem_processes, dsem_cov_mu,
  dsem_cov_obs_sd, mod_var_logscale, dsem_variance, dsem_cov_family,
  dsem_cov_tweedie_p, dsem_cov_link:

  As in
  [`Setup_Sim_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_DSEM.md).

## Value

List with `data` and `pars` holding the dsem fields
[`Setup_Sim_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_DSEM.md)
reads from a fit.
