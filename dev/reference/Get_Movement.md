# Construct movement matrices for unstructured or CTMC movement

Computes movement under unstructured (multinomial logit) movement, a
continuous time Markov chain (CTMC), or a fixed matrix, and the movement
penalty. Fixed movement uses `Fixed_Movement` as given, unstructured
movement takes a softmax of `move_pars + move_devs`, and CTMC movement
builds a generator \\Q\\ from its diffusion and taxis parts and
exponentiates it with
[`mat_exp`](https://chengmatt.github.io/SPoRC/dev/reference/mat_exp.md).
Under CTMC movement, the covariates are taken from year `n_yrs` at most,
so movement stays at its last historical value through the projection
unless `ctmc_move_dat` has rows for the projection years.

## Usage

``` r
Get_Movement(
  move_type,
  do_recruits_move,
  n_pop,
  n_regions,
  n_yrs,
  n_proj_yrs_devs,
  n_ages,
  n_sexes,
  n_seas,
  move_pars,
  move_devs,
  use_fixed_movement,
  Fixed_Movement = NULL,
  ctmc_move_dat = NULL,
  preference_formula = NULL,
  diffusion_formula = NULL,
  log_move_diffusion_pars,
  move_preference_pars,
  area_r,
  adjacency_mat,
  ctmc_diffusion_bounds,
  ctmc_diffusion_eps = 0.1,
  seasdur = rep(1, n_seas),
  ctmc_scale_by_seasdur = 0,
  expm_nsub = 0,
  move_step_dat = NULL
)
```

## Arguments

- move_type:

  Movement type: `0` = unstructured, `1` = CTMC.

- do_recruits_move:

  Whether recruits (age 1) move: `0` = no, `1` = yes.

- n_pop, n_regions, n_ages, n_sexes, n_seas:

  Model dimensions.

- n_yrs:

  Number of historical years.

- n_proj_yrs_devs:

  Number of projected years, which extend the year dimension of the
  movement array past `n_yrs`.

- move_pars:

  Unstructured movement parameters
  `[n_pop x n_regions (from) x (n_regions - 1) x n_yrs x n_seas x n_ages x n_sexes]`,
  where the third dimension is the destinations other than the reference
  region. Not used under CTMC or fixed movement.

- move_devs:

  Movement deviations
  `[n_pop x n_regions x n_dest x n_yrs x n_seas x n_ages x n_sexes]`,
  indexed on the actual (possibly projected) year. Under unstructured
  movement, `n_dest` is the destinations other than the reference region
  and the deviations are added on the logit scale. Under CTMC movement,
  `n_dest` is one and the deviations are added to each region's
  preference.

- use_fixed_movement:

  Whether movement is estimated (`0`) or taken from `Fixed_Movement`
  (`1`).

- Fixed_Movement:

  Fixed movement
  `[n_pop x n_regions (from) x n_regions (to) x n_yrs x n_seas x n_ages x n_sexes]`
  (default = `NULL`). Used when `use_fixed_movement = 1`.

- ctmc_move_dat:

  Data frame of CTMC covariates, with columns `pop`, `regions`, `years`,
  `seas`, `ages`, `sexes` and any covariate in the formulas (default =
  `NULL`). Required under `move_type = 1`.

- preference_formula, diffusion_formula:

  Formulas for the preference (taxis) and diffusion covariates (default
  = `NULL`). Required under `move_type = 1`.

- log_move_diffusion_pars:

  Diffusion parameters on the log scale. Each row's diffusion is
  `exp(2 * X %*% log_move_diffusion_pars)`, with `X` the
  `diffusion_formula`'s design matrix (with `~ 1` or one factor, a row's
  `exp(2 * par)`). Required under `move_type = 1`.

- move_preference_pars:

  Preference (taxis) parameters (\\\gamma_k\\) on the natural scale.
  Required under `move_type = 1`.

- area_r:

  Region areas `[n_regions]`, which scale the diffusion rates. Required
  under `move_type = 1`.

- adjacency_mat:

  Adjacency matrix `[n_regions x n_regions]`, `1` for adjacent regions
  and `0` otherwise. Required under `move_type = 1`.

- ctmc_diffusion_bounds:

  How the off-diagonal generator entries are kept non-negative, with \\d
  = \gamma_i - \gamma_j\\ the preference gradient along the edge from
  \\j\\ to \\i\\ and \\\theta_j\\ the diffusion rate out of \\j\\.
  Options:

  - `"none"` (`0`): \\q = \theta_j + d\\, only valid where diffusion is
    larger than taxis everywhere

  - `"softplus"` (`1`): A softplus of \\\theta_j + d\\ with width
    `ctmc_diffusion_eps`. An edge where taxis cancels diffusion has a
    floor of `eps * log(2)`, so the width is also a minimum exchange
    rate

  - `"upwind"` (`2`): \\q = \theta_j + \max(d, 0)\\, which keeps all of
    the diffusion and adds only the downhill half of the taxis

  - `"sg"` (`3`): Scharfetter-Gummel, \\q = \theta_j B(-d / \theta_j)\\
    with \\B(x) = x / (e^x - 1)\\, which is positive and smooth
    everywhere, close to \\\theta_j + d / 2\\ when \\d / \theta_j\\ is
    small and to upwind when it is large

  Every form is only evaluated on adjacent regions, so non-adjacent
  entries stay zero.

- ctmc_diffusion_eps:

  Width of the softplus under `ctmc_diffusion_bounds = "softplus"`
  (default = `0.1`).

- seasdur:

  Season durations `[n_seas]`, summing to 1, used to scale the generator
  when `ctmc_scale_by_seasdur = 1` (default = `rep(1, n_seas)`).

- ctmc_scale_by_seasdur:

  Whether the generator is an annual rate scaled by `seasdur[s]` each
  season (`1`) or a rate per season (`0`) (default = `0`). Only matters
  under `move_type = 1` with `n_seas > 1`. Note that
  [`Setup_Mod_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md)
  sets `1` by default.

- expm_nsub:

  How the generator is exponentiated (default = `0`): `0` uses
  [`Matrix::expm`](https://rdrr.io/pkg/Matrix/man/expm-methods.html),
  and \\n \ge 1\\ uses the implicit backward Euler form \\(I -
  Q\Delta/n)^{-n}\\, which is cheaper to differentiate but first order.
  See
  [`mat_exp`](https://chengmatt.github.io/SPoRC/dev/reference/mat_exp.md).

- move_step_dat:

  Seasons split into steps, from
  [`make_move_steps`](https://chengmatt.github.io/SPoRC/dev/reference/make_move_steps.md)
  (default = `NULL`, none). `ctmc_move_dat` then holds a row for each
  step, and each step gets its own generator.

## Value

A list with

- `Movement`:

  Movement
  `[n_pop x n_regions (from) x n_regions (to) x n_yrs x n_seas x n_ages x n_sexes]`

- `Mrate`:

  The generator \\Q\\ with the same dimensions, only filled under
  estimated CTMC movement. It is not scaled by season duration, so
  `seasdur[seas]` is applied where it is combined with mortality (see
  `build_seas_operator`)

- `move_pen`:

  The movement penalty. Under CTMC movement this is \\\sum_k
  \gamma_k^2\\, a ridge penalty on the preference parameters, which
  fixes their otherwise unidentified level and spread. Zero otherwise

- `move_steps`:

  The steps' seasons (`seas`) and shares of their season (`len`), and
  each step's generator (`Mrate`,
  `[n_pop x n_regions (from) x n_regions (to) x n_yrs x n_steps x n_ages x n_sexes]`).
  Without `move_step_dat` each season is one step at `Mrate`; with it,
  `Movement` is the product of a season's steps in order, and `Mrate`
  their average over the season

## Details

Under CTMC movement, a deviation is added to its own region's
preference, \\h_r + \epsilon_r\\, before the gradient \\d = h_i - h_j\\
is taken along each edge. One deviation then changes every edge of that
region, raising the rates into it and lowering the rates out of it.
Since only differences enter the generator, adding a constant to every
region's deviation leaves movement unchanged, and the level is set only
by the process error penalty.
