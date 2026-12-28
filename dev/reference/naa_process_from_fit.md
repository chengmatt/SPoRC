# The fit's numbers at age process, for the operating model

Gets the sd of each cell from the fit's sigma blocks, one correlation
per dimension of the age-year field (cell parameters averaged before
being transformed), and the unstructured correlations across
populations, regions, sexes and seasons in the order
[`draw_naa_innovations`](https://chengmatt.github.io/SPoRC/dev/reference/draw_naa_innovations.md)
reads them.
[`simulation_self_test`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md)
draws the years after `n_cond_yrs` from it, and
[`condition_closed_loop_simulations`](https://chengmatt.github.io/SPoRC/dev/reference/condition_closed_loop_simulations.md)
the projection years.

## Usage

``` r
naa_process_from_fit(data, pars)
```

## Arguments

- data:

  Data list from the fitted model.

- pars:

  Parameter list at the fitted values.

## Value

List with `sigmaNAA`
`[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]` over the
fitted years, `naa_rho`, `NAA_re_pop`, `NAA_re_region`, `NAA_re_sex`,
`NAA_re_season`, `naa_pop_corr`, `naa_region_corr`, `naa_sex_corr`,
`naa_season_corr` and `naa_re_where`.
