# Equilibrium recruitment from spawning biomass per recruit

Solves \\R = f(R \phi)\\ for \\R\\, where \\f\\ is the Beverton-Holt or
Ricker stock-recruitment curve. The two curves only agree at \\(S_0,
R_0)\\, so reference points should use the curve the model was fitted
with.

## Usage

``` r
equil_rec_phi(phi, phi0, R0, h, rec_model)
```

## Arguments

- phi:

  Spawning biomass per recruit under fishing.

- phi0:

  Unfished spawning biomass per recruit.

- R0:

  Unfished recruitment.

- h:

  Steepness.

- rec_model:

  Stock-recruitment curve: `1` Beverton-Holt, `2` Ricker.

## Value

Equilibrium recruitment.
