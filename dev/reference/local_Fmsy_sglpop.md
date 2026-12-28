# MSY reference point objective for a spatial model with region-specific fishing mortality (single population)

Computes total equilibrium yield across regions at trial region-specific
fishing mortality rates, and returns the negative yield, which is
minimized to find the \\F\_{MSY}\\ values that jointly maximize total
yield. Cohorts from each origin region are followed through movement,
and equilibrium recruitment by origin region is solved with Newton steps
under the fitted stock-recruitment curve. Yield is the landed catch of
every sex at fishery weights, from fleets with `is_discard_fleet = 0`,
while discard fleets still add to total mortality.

## Usage

``` r
local_Fmsy_sglpop(pars, data)
```

## Arguments

- pars:

  Parameter list with `log_Fmsy`, the trial fishing mortality for each
  region on the log scale `[n_regions]`.

- data:

  Data list built by
  [`Get_Reference_Points`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md),
  with the inputs of
  [`global_SPR`](https://chengmatt.github.io/SPoRC/dev/reference/global_SPR.md)
  for one population (except `SPR_x` and the stray inputs), plus:

  - `h`: Steepness `[n_regions]`

  - `R0`: Unfished recruitment

  - `curve_SB0`: Unfished spawning biomass of the fitted curve

  - `rec_model`: Stock-recruitment curve, `1` Beverton-Holt or `2`
    Ricker

  - `newton_steps`: Number of Newton steps for equilibrium recruitment

  - `landings_inputs`: What the yield is made of, for
    `get_equilibrium_landings`

## Value

Negative total equilibrium yield across regions.
