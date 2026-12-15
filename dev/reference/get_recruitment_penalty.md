# Recruitment and initial age deviation penalties

Combines the initial age deviation penalties from
[`get_init_devs_penalty`](https://chengmatt.github.io/SPoRC/dev/reference/get_init_devs_penalty.md)
and the recruitment deviation penalties from
[`get_rec_devs_penalty`](https://chengmatt.github.io/SPoRC/dev/reference/get_rec_devs_penalty.md)
for the objective.

## Usage

``` r
get_recruitment_penalty(
  n_pop,
  n_regions,
  n_ages,
  n_est_rec_devs,
  rec_region_prop_spec,
  rec_region_prop,
  equil_init_age_strc,
  ln_InitDevs,
  init_age_devs_shared,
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
  RecDevs_pen_center = 0,
  InitDevs_pen_center = 0,
  init_devs_pen_use = NULL,
  Use_init_sex_pen = 0,
  ln_sigma_init_sex = 0,
  init_bias_ramp = NULL,
  map_ln_InitDevs = NULL,
  init_sigmaR_dsem = NULL,
  init_sigmaR_dsem_use = NULL,
  Use_InitDevs_pen = 1
)
```

## Arguments

- n_pop, n_regions, n_ages:

  Model dimensions.

- n_est_rec_devs:

  Number of estimated recruitment deviations.

- rec_region_prop_spec:

  When `1` and `n_pop > 1`, populations and regions with a fixed
  recruitment proportion of zero are not penalized.

- rec_region_prop:

  Regional apportionment of recruitment `[n_pop x n_regions]`.

- equil_init_age_strc:

  Which initial age deviations are penalized. Options:

  - `0`: None

  - `1`: All but the plus group

  - `2`: All

  - `3`: The shared ages in `init_age_devs_shared`, each at its first
    age

  - `4`: None

- ln_InitDevs:

  Initial age deviations `[n_pop x n_regions x (n_ages - 1) x n_sexes]`.
  A 3D array without sex is treated as one curve shared by the sexes.

- init_age_devs_shared:

  Shared ages, one value per initial age with `NA` for a fixed age, used
  when `equil_init_age_strc = 3`.

- ln_sigmaR:

  Recruitment sigma `[2 x n_pop x n_regions]`, log scale. Initial ages
  use the early value (index 1).

- bias_ramp:

  Bias ramp by year.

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

  Recruitment process error structure (default = `1`). Under `3`
  (AR(1)), initial ages use the stationary sd \\\sigma_R / \sqrt{1 -
  \rho^2}\\.

- RecDevs_rho:

  AR(1) correlation of the recruitment deviations, unconstrained
  (default = `NULL`).

- RecDevs_rw_init_sigma:

  Standard deviation of the first year of a random walk (default = `5`,
  effectively unconstrained). `NA` starts the walk at zero with its own
  sigma. Only used when `RecDevs_model = 2`.

- RecDevs_pen_center:

  Center of the iid penalty (default = `0`). `0` centers on the
  bias-corrected mean and `1` on the deviations' own weighted mean.

- InitDevs_pen_center:

  Center of the penalty (default = `0`). `0` centers on the
  bias-corrected mean and `1` on the deviations' own weighted mean.

- init_devs_pen_use:

  Which cells are penalized (`0` or `1`), the same dimensions as
  `ln_InitDevs` (default = `NULL`, only the first sex). Sexes sharing a
  parameter flag only the first sex, so it is not penalized twice.

- Use_init_sex_pen:

  Whether each later sex's deviations are tied to the first sex's with a
  normal penalty on their difference (default = `0`). Only meaningful
  when sexes have their own deviations.

- ln_sigma_init_sex:

  Standard deviation of that tie, log scale (default = `0`).

- init_bias_ramp:

  Bias ramp in the year each initial age was born (deviation index
  `1 - age`), of length `n_ages - 1` (default = `NULL`, the first model
  year's value for every age).

- map_ln_InitDevs:

  Map of `ln_InitDevs`, `NA` where fixed (default = `NULL`, every cell
  penalized in full). Cells sharing a level split one penalty.

- init_sigmaR_dsem:

  Marginal sd of the recruitment series under the dsem
  `[n_pop x n_regions]` (default = `NULL`, no dsem).

- init_sigmaR_dsem_use:

  Where `init_sigmaR_dsem` is used in place of `ln_sigmaR` (`1`),
  `[n_pop x n_regions]` (default = `NULL`).

- Use_InitDevs_pen:

  Whether the initial deviations are penalized (default = `1`). `0`
  returns zeros, as `equil_init_age_strc` `0` and `4` do.

## Value

A list with `Init_Rec_nLL` and `Init_Sex_nLL`
`[n_pop x n_regions x (n_ages - 1) x n_sexes]`, and `Rec_nLL`
`[n_pop x n_regions x n_years]`, with zero where nothing is penalized.
