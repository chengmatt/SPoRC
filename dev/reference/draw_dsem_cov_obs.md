# Draw covariate observations from their family and link

One draw per cell, with the state through the link as the mean, as
[`get_dsem_obs_nLL`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_obs_nLL.md)
evaluates it. The `"fixed"` family returns the state.

## Usage

``` r
draw_dsem_cov_obs(state, family, link, obs_sd, tweedie_p, fixed_sd = NULL)
```

## Arguments

- state:

  Link-scale cells `[n_yrs x 1 x n_sims]`.

- family:

  Family code, as in
  [`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md).

- link:

  Link code.

- obs_sd:

  Observation error on the family's scale.

- tweedie_p:

  Tweedie power between 1 and 2.

- fixed_sd:

  Known sd for each year under `"gaussian_fixed_sd"` (default = `NULL`).

## Value

Array dimensioned as `state`.
