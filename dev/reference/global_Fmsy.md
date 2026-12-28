# MSY reference point objective for a spatial model with one fishing mortality

Computes equilibrium yield across regions and seasons with movement,
using one trial fishing mortality shared across regions (scaled by each
region's fleet F fractions and selectivity) and equilibrium recruitment
under the fitted stock-recruitment curve, and returns the negative
yield. Used for single population models only. Yield is the landed catch
of every sex at fishery weights, from fleets with
`is_discard_fleet = 0`, while discard fleets still add to total
mortality.

## Usage

``` r
global_Fmsy(pars, data)
```

## Arguments

- pars:

  Parameter list with `log_Fmsy`, the trial fishing mortality on the log
  scale.

- data:

  Data list built by
  [`Get_Reference_Points`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md),
  with the inputs of
  [`global_SPR`](https://chengmatt.github.io/SPoRC/dev/reference/global_SPR.md)
  for one population (except `SPR_x` and the stray inputs), plus:

  - `h`: Steepness, averaged across regions

  - `R0`: Unfished recruitment

  - `curve_SB0`: Unfished spawning biomass of the fitted curve

  - `rec_model`: Stock-recruitment curve, `1` Beverton-Holt or `2`
    Ricker

  - `landings_inputs`: What the yield is made of, for
    `get_equilibrium_landings`

## Value

Negative total equilibrium yield.
