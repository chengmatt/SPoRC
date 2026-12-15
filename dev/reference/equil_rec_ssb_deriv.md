# Derivative of equilibrium recruitment with respect to spawning biomass

Derivative of
[`equil_rec_ssb`](https://chengmatt.github.io/SPoRC/dev/reference/equil_rec_ssb.md)
with respect to `S`, used in the Newton steps of the local MSY solvers.

## Usage

``` r
equil_rec_ssb_deriv(S, S0, R0, h, rec_model)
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

Derivative of recruitment with respect to `S`.
