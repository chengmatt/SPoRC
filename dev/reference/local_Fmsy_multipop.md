# MSY reference point objective for a spatial model with region-specific fishing mortality (multiple populations)

The multi-population form of
[`local_Fmsy_sglpop`](https://chengmatt.github.io/SPoRC/dev/reference/local_Fmsy_sglpop.md).
Computes total equilibrium yield at trial region-specific fishing
mortality rates when populations with different natal regions, movement
and stock-recruitment parameters share the same regions, and returns the
negative yield. The effective spawning biomass at each natal region
includes strays from the other populations, and equilibrium recruitment
by population is solved with Newton steps.

## Usage

``` r
local_Fmsy_multipop(pars, data)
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
  (except `SPR_x`), plus:

  - `h`: Steepness `[n_pop x n_regions]`, where the value at each
    population's natal region is used

  - `R0`: Unfished recruitment `[n_pop]`

  - `curve_SB0`: Unfished spawning biomass of the fitted curve

  - `rec_model`: Stock-recruitment curve, `1` Beverton-Holt or `2`
    Ricker

  - `newton_steps`: Number of Newton steps for equilibrium recruitment

  - `landings_inputs`: What the yield is made of, for
    `get_equilibrium_landings`

## Value

Negative total equilibrium yield across regions.
