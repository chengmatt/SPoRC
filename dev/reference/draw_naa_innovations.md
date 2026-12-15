# Draw state-space numbers at age innovations

Draws \\\eta\\ for a whole replicate at once, since a separable AR1 or a
three-dimensional field correlates the whole span of years. Correlation
is applied one dimension at a time with each dimension's Cholesky
factor, except under the three-dimensional forms, where age and year are
drawn together from the sparse precision.

## Usage

``` r
draw_naa_innovations(sim_env, sim = NULL)
```

## Arguments

- sim_env:

  Simulation environment with the settings from
  [`Setup_Sim_NAA_state`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_NAA_state.md).

- sim:

  Replicate whose standard normals (`naa_z[,,,,,,sim]` from
  [`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md))
  are used (default = `NULL`). `NULL`, or an environment without
  `naa_z`, draws new ones.

## Value

Array of innovations
`[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`, zero outside
the ages, years and seasons the state covers.
