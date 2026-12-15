# Centering penalty on a set of selectivity parameters

Returns \\w (\log \overline{e^{\theta}})^2\\ for each set of selectivity
parameters, which pushes the mean selectivity of the set toward one. A
non-parametric selectivity curve is only identified up to a scalar when
catchability or fishing mortality is estimated, and this is a softer
constraint than fixing a bin. Only meant for parameters on the log scale
(not the logit scale).

## Usage

``` r
get_selex_fixed_penalty(selex_penalty, fixed_sel_pars)
```

## Arguments

- selex_penalty:

  Data frame with columns `region`, `fleet`, `block`, `sex`, `par` and
  `wt`, one row per set. `par` is a list column of the parameter indices
  in each set, and `wt` is the weight.

- fixed_sel_pars:

  Selectivity parameters
  `[n_regions x n_pars x n_blocks x n_sexes x n_fleets]`.

## Value

Negative log likelihood, summed over the rows of `selex_penalty`.
