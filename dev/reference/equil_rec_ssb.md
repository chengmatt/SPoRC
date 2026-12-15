# Equilibrium recruitment from spawning biomass

Evaluates the Beverton-Holt or Ricker stock-recruitment curve at a
spawning biomass, rather than per recruit, for the spatial solvers that
solve for recruitment directly.

## Usage

``` r
equil_rec_ssb(S, S0, R0, h, rec_model)
```

## Arguments

- S:

  Equilibrium spawning biomass.

- S0:

  Unfished spawning biomass.

- R0:

  Unfished recruitment.

- h:

  Steepness.

- rec_model:

  Stock-recruitment curve: `1` Beverton-Holt, `2` Ricker.

## Value

Recruitment at `S`.
