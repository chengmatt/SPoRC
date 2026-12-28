# Equilibrium recruitment of regions or populations that share spawning biomass

Solves \\R_i = f_i(\sum_j S\_{ij} R_j)\\ for the recruitment \\R\\ of
every region or population, where \\f_i\\ is its Beverton-Holt or Ricker
curve and \\S\_{ij}\\ is the spawning biomass that one recruit of \\j\\
adds to \\i\\ (through movement or straying). Newton steps start at the
most recruits that the curve can give, and the first ones are shortened,
such that a stock that still has fish is not lost.

## Usage

``` r
solve_equil_rec(SB_per_rec, S0, R0, h, rec_model, newton_steps)
```

## Arguments

- SB_per_rec:

  Spawning biomass that one recruit of \\j\\ (columns) adds to \\i\\
  (rows).

- S0:

  Unfished spawning biomass.

- R0:

  Unfished recruitment. Recruitment stays at zero where this is zero.

- h:

  Steepness.

- rec_model:

  Stock-recruitment curve: `1` Beverton-Holt, `2` Ricker.

- newton_steps:

  Number of Newton steps, in addition to nine that are always taken.

## Value

List with equilibrium recruitment `Req`, and `iter_vec`, the difference
between `Req` and recruitment from the curve after the last step,
relative to `R0` (zero when converged).
