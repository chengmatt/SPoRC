# Standardized at-age residuals for fleets with correlated ages

Draws the standardized residuals of fleets with correlated ages for
every replicate before the first year, from the form the estimation
model uses
([`get_at_age_nLL`](https://chengmatt.github.io/SPoRC/dev/reference/get_at_age_nLL.md),
[`get_at_age_2dar1_nLL`](https://chengmatt.github.io/SPoRC/dev/reference/get_at_age_2dar1_nLL.md)).
Under `"1dar1"` and `"us"`, the ages a year observes are drawn together.
Under `"2dar1"`, each region, season and sex's observed years by
observed ages is one draw. The residuals do not depend on the
population, so drawing them first changes nothing else.

## Usage

``` r
draw_sim_at_age_corr(sim_env)
```

## Arguments

- sim_env:

  Simulation environment with the at-age use indicators and what
  [`sim_at_age_corr_setup`](https://chengmatt.github.io/SPoRC/dev/reference/sim_at_age_corr_setup.md)
  stored.

## Value

`invisible(NULL)`. `sim_env` gains `<data source>_std_resid`,
dimensioned as the use indicators with replicates last, for each data
source with a correlated fleet.
