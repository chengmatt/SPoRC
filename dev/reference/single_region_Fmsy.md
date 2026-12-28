# MSY reference point objective for a single-region model

Computes equilibrium yield at a trial fishing mortality, from spawning
biomass per recruit and equilibrium recruitment under the fitted
stock-recruitment curve (Beverton-Holt or Ricker), and returns the
negative yield, which is minimized to find \\F\_{MSY}\\. Multiple
populations are linked through stray rates, but there is no movement.
Yield is the landed catch of every sex at fishery weights, from fleets
with `is_discard_fleet = 0`, while discard fleets still add to total
mortality.

## Usage

``` r
single_region_Fmsy(pars, data)
```

## Arguments

- pars:

  Parameter list with `log_Fmsy`, the trial fishing mortality on the log
  scale.

- data:

  Data list built by
  [`Get_Reference_Points`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md),
  with the inputs of
  [`single_region_SPR`](https://chengmatt.github.io/SPoRC/dev/reference/single_region_SPR.md)
  (except `SPR_x`), plus:

  - `h`: Steepness `[n_pop]`

  - `R0`: Unfished recruitment `[n_pop]`

  - `curve_SB0`: Unfished spawning biomass of the fitted curve

  - `rec_model`: Stock-recruitment curve, `1` Beverton-Holt or `2`
    Ricker

  - `landings_inputs`: What the yield is made of, for
    `get_equilibrium_landings`

## Value

Negative total equilibrium yield.
