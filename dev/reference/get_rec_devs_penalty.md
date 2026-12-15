# Recruitment deviation penalties

Penalties on `ln_RecDevs` by population and region. Under
`RecDevs_model = 1`, deviations are iid with an early and a late sigma
(before and after `sigmaR_switch`), with an added log sigma term when
the bias ramp is used, which makes sigma estimable. Under
`RecDevs_model` of `2` or `3`, each year is centered on the previous
year, so the bias ramp and own-mean centering are not used. Called from
[`get_recruitment_penalty`](https://chengmatt.github.io/SPoRC/dev/reference/get_recruitment_penalty.md).

## Usage

``` r
get_rec_devs_penalty(
  n_pop,
  n_regions,
  n_est_rec_devs,
  rec_region_prop_spec,
  rec_region_prop,
  ln_sigmaR,
  bias_ramp,
  sigmaR_switch,
  ln_RecDevs,
  sigmaR2_early,
  sigmaR2_late,
  do_rec_bias_ramp,
  map_ln_RecDevs = NULL,
  RecDevs_model = 1,
  RecDevs_rho = NULL,
  RecDevs_rw_init_sigma = 5,
  RecDevs_pen_center = 0
)
```

## Arguments

- n_pop, n_regions:

  Model dimensions.

- n_est_rec_devs:

  Number of estimated recruitment deviations.

- rec_region_prop_spec:

  When `1` and `n_pop > 1`, populations and regions with a fixed
  recruitment proportion of zero are not penalized.

- rec_region_prop:

  Regional apportionment of recruitment `[n_pop x n_regions]`.

- ln_sigmaR:

  Recruitment sigma `[2 x n_pop x n_regions]` (early and late), log
  scale.

- bias_ramp:

  Bias ramp by year, between 0 and 1.

- sigmaR_switch:

  Year index where the deviations switch from the early to the late
  sigma.

- ln_RecDevs:

  Recruitment deviations `[n_pop x n_regions x n_years]`.

- sigmaR2_early:

  Squared early sigma `[n_pop x n_regions]`, used for the bias-corrected
  mean.

- sigmaR2_late:

  Squared late sigma `[n_pop x n_regions]`, used for the bias-corrected
  mean.

- do_rec_bias_ramp:

  Whether the bias ramp log sigma term is added (`0` or `1`).

- map_ln_RecDevs:

  Map of `ln_RecDevs` (default = `NULL`, every cell penalized in full).
  `NA` cells are fixed and not penalized, and cells sharing a level
  split one penalty.

- RecDevs_model:

  Recruitment process error structure (default = `1`): `1` iid, `2`
  random walk, `3` AR(1).

- RecDevs_rho:

  AR(1) correlation `[n_pop x n_regions]`, unconstrained (default =
  `NULL`). Only used when `RecDevs_model = 3`.

- RecDevs_rw_init_sigma:

  Standard deviation of the first year of a random walk (default = `5`,
  effectively unconstrained). `NA` starts the walk at zero with its own
  sigma. Only used when `RecDevs_model = 2`.

- RecDevs_pen_center:

  Center of the iid penalty (default = `0`). `0` centers on the
  bias-corrected mean and `1` on the deviations' own weighted mean.

## Value

Negative log likelihood `[n_pop x n_regions x n_years]`, zero where
nothing is penalized.
