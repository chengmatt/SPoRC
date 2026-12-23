# Set up movement among regions

Sets up unstructured Markov movement (`move_type = 0`) or continuous
time Markov chain (CTMC) movement (`move_type = 1`) among regions, with
optional random effects on movement, and builds the movement parameters
and their mapping. Call after
[`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md).

## Usage

``` r
Setup_Mod_Movement(
  input_list,
  move_type = 0,
  do_recruits_move = 0,
  use_fixed_movement = 0,
  Fixed_Movement = NULL,
  Use_Movement_Prior = 0,
  Movement_prior = NULL,
  Movement_popblk_spec = "constant",
  Movement_ageblk_spec = "constant",
  Movement_yearblk_spec = "constant",
  Movement_seasblk_spec = "constant",
  Movement_sexblk_spec = "constant",
  move_year_re = "none",
  move_age_re = "none",
  move_pop_re = "none",
  move_seas_re = "none",
  move_sex_re = "none",
  move_re_pops = NULL,
  move_re_years = NULL,
  move_re_seas = NULL,
  move_re_ages = NULL,
  move_re_sexes = NULL,
  move_pe_spec = "est_all",
  ctmc_move_dat = NULL,
  adjacency_mat = NULL,
  area_r = rep(1, input_list$data$n_regions),
  diffusion_formula = NULL,
  preference_formula = NULL,
  ctmc_diffusion_bounds = 0,
  ctmc_diffusion_eps = 0.1,
  move_timing = 0,
  ctmc_scale_by_seasdur = 1,
  move_expm_nsub = 0,
  move_steps = NULL,
  ...
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par`, `$map` and `$verbose`.

- move_type:

  Movement model (default = `0`). Options:

  - `"unstructured"` (`0`): Unstructured Markov movement, a multinomial
    logit for each region

  - `"ctmc"` (`1`): Continuous time Markov chain, with diffusion and
    preference from formulas

- do_recruits_move:

  Whether recruits move (default = `0`). Options:

  - `0`: Recruits do not move, and age 1 holds no movement deviations

  - `1`: Recruits move

- use_fixed_movement:

  Whether movement is estimated or fixed (default = `0`). Options:

  - `0`: Estimated

  - `1`: Fixed at `Fixed_Movement`, with every movement parameter mapped
    off

- Fixed_Movement:

  Fixed movement fractions
  `[n_pop x n_regions x n_regions x n_years x n_seas x n_ages x n_sexes]`,
  where each row (the fish leaving one region) sums to one (default =
  `NULL`, no movement). Required when `use_fixed_movement = 1`, where a
  matrix with only some values missing is refused.

- Use_Movement_Prior:

  Whether Dirichlet priors from `Movement_prior` are placed on the
  movement rows (default = `0`). Options:

  - `0`: Not used

  - `1`: Used

- Movement_prior:

  Data frame of Dirichlet priors with columns `pop`, `region_from`,
  `year`, `seas`, `age`, `sex` and `alpha` (default = `NULL`). `alpha`
  is a list column, each element a vector of `n_regions` concentrations
  for movement out of `region_from`, where values near 1 are
  uninformative and larger values concentrate toward equal movement.
  Read when `Use_Movement_Prior = 1`.

- Movement_popblk_spec:

  Population blocks for the movement parameters, `"constant"` or a list
  of population indices, such as `list(c(1, 2), 3)` (default =
  `"constant"`). Must be `"constant"` under `move_type = 1`.

- Movement_ageblk_spec:

  Age blocks for the movement parameters, `"constant"` or a list of age
  indices, such as `list(1:4, 5:10)` for a juvenile and an adult block
  (default = `"constant"`). Must be `"constant"` under `move_type = 1`,
  and cannot be used together with `move_age_re`.

- Movement_yearblk_spec:

  Year blocks for the movement parameters, `"constant"` or a list of
  year indices, such as `list(1:20, 21:40)` for a structural break
  (default = `"constant"`). Must be `"constant"` under `move_type = 1`,
  and cannot be used together with `move_year_re`.

- Movement_seasblk_spec:

  Season blocks for the movement parameters, `"constant"` or a list of
  season indices (default = `"constant"`). Must be `"constant"` under
  `move_type = 1`.

- Movement_sexblk_spec:

  Sex blocks for the movement parameters, `"constant"` or a list of sex
  indices, such as `list(1, 2)` for sex-specific movement (default =
  `"constant"`). Must be `"constant"` under `move_type = 1`.

- move_year_re:

  How the movement deviations vary across years (default = `"none"`).
  Options:

  - `"none"`: One deviation shared across years

  - `"iid"`: Independent across years

  - `"ar1"`: AR1 across years

  - `"dsem"`: The density comes from the arrows given to
    [`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md),
    with one series per cell, and `move_pe_pars` are not used

  Cannot be used with a `Movement_yearblk_spec` other than `"constant"`.
  When every switch is `"none"`, there are no deviations.

- move_age_re:

  How the movement deviations vary across ages (default = `"none"`).
  Options:

  - `"none"`: One deviation shared across ages

  - `"iid"`: Independent across ages

  - `"ar1"`: AR1 across ages

  Must be `"none"` under `move_year_re = "dsem"`, and cannot be used
  with a `Movement_ageblk_spec` other than `"constant"`.

- move_pop_re:

  How the movement deviations vary across populations (default =
  `"none"`). Options:

  - `"none"`: One deviation shared across populations

  - `"iid"`: Independent across populations

  - `"us"`: Unstructured correlation, with \\n(n-1)/2\\ parameters
    shared by every pair

  - A list of blocks, such as `list(1:2, 3)`: Populations in a block
    share one deviation, and blocks are independent

  Blocks must cover each active population once, and `"us"` needs at
  least two. Neither `"us"` nor a list can be used under
  `move_year_re = "dsem"`.

- move_seas_re:

  How the movement deviations vary across seasons, with the same options
  as `move_pop_re` (default = `"none"`).

- move_sex_re:

  How the movement deviations vary across sexes, with the same options
  as `move_pop_re` (default = `"none"`).

- move_re_pops:

  Populations the movement deviations are estimated for (default =
  `NULL`, all populations).

- move_re_years:

  Year indices the movement deviations are estimated for (default =
  `NULL`, all years). Projection years are always included.

- move_re_seas:

  Seasons the movement deviations are estimated for (default = `NULL`,
  all seasons).

- move_re_ages:

  Age indices the movement deviations are estimated for (default =
  `NULL`, all ages, or ages 2 and up when `do_recruits_move = 0`).

- move_re_sexes:

  Sexes the movement deviations are estimated for (default = `NULL`, all
  sexes).

- move_pe_spec:

  How the process error parameters (`move_pe_pars`) are shared across
  pairs (default = `"est_all"`). Options:

  - `"est_all"`: Each pair has its own log sd and AR1 correlations

  - `"est_shared"`: One set shared by every pair

  - `"fix"`: Log sd and AR1 correlations fixed at their starting values,
    while the deviations are still estimated

  - A list of blocks of rows of the pair table
    (`input_list$data$move_pairs`): One set per block

  The pair table lists origins and destinations with an edge in the
  adjacency matrix, in origin then destination order (one row per region
  under CTMC movement). The unstructured correlations are always shared
  by every pair.

- ctmc_move_dat:

  Data frame of CTMC covariates, one row per population, region, year,
  season, age and sex, with columns `pop`, `regions`, `years`, `seas`,
  `ages`, `sexes` and every covariate the formulas use (default =
  `NULL`). Required under `move_type = 1`. Years past the last model
  year are set to the last model year, so splines are not extrapolated.

- adjacency_mat:

  Adjacency matrix `[n_regions x n_regions]`, with `1` for regions that
  are connected and `0` otherwise (default = `NULL`). Required under
  `move_type = 1`, and built as fully connected under `move_type = 0`.
  The diagonal must be `0`, since staying in a region comes from the
  rate matrix, so a fully connected matrix is `1 - diag(n_regions)`.

- area_r:

  Region areas `[n_regions]`, used to scale the CTMC diffusion rates
  (default = `rep(1, n_regions)`). Only used under `move_type = 1`.

- diffusion_formula:

  Formula for the CTMC diffusion linear predictor, on the log scale
  (diffusion = `exp(2 * X %*% log_move_diffusion_pars)`), such as
  `~ bs(depth, df = 4)` or, with `move_steps`,
  `~ 0 + factor(regions) + factor(regions):(cospi(2 * doy) + sinpi(2 * doy))`
  for each region's speed over the year (default = `NULL`). Required
  under `move_type = 1`, and every variable must be in `ctmc_move_dat`.

- preference_formula:

  Formula for the CTMC preference (taxis) linear predictor (default =
  `NULL`). Required under `move_type = 1`. A formula with no terms gives
  pure diffusion.

- ctmc_diffusion_bounds:

  How the CTMC rate matrix is kept valid (no negative rates between
  regions) where preference outweighs diffusion (default = `0`).
  Options:

  - `"none"` (`0`): No bound

  - `"softplus"` (`1`): Softplus of diffusion plus the preference
    difference, with width `ctmc_diffusion_eps`

  - `"upwind"` (`2`): Diffusion kept whole, with only the down-gradient
    preference added, \\\theta + \max(d, 0)\\

  - `"sg"` (`3`): Scharfetter-Gummel flux, smooth and positive with no
    width to choose

  A bounded form is recommended whenever the preference formula has
  terms or the movement deviations are estimated.

- ctmc_diffusion_eps:

  Width of the softplus under `ctmc_diffusion_bounds = "softplus"`
  (default = `0.1`). An edge where preference cancels diffusion has a
  rate of `eps * log(2)`, so this is also a floor on movement.

- move_timing:

  Order of movement and mortality within a season (default = `0`).
  Options:

  - `"movement_first"` (`0`): Movement, then mortality

  - `"mortality_first"` (`1`): Mortality, then movement

  - `"simultaneous"` (`2`): Both together, through the matrix
    exponential of \\Q \Delta - \mathrm{diag}(Z)\\. Requires
    `move_type = 1` and `use_fixed_movement = 0`

- ctmc_scale_by_seasdur:

  Time units of the CTMC rate matrix (default = `1`). Options:

  - `0`: A rate per season, exponentiated once per season whatever its
    duration

  - `1`: An annual rate, scaled by the season duration (`seasdur`), so
    movement and mortality share time units

  Only matters under `move_type = 1` with `n_seas > 1`, and is set to
  `1` under `move_timing = 2`.

- move_expm_nsub:

  How the matrix exponential of the CTMC rate matrix is computed
  (default = `0`). `0` uses
  [`Matrix::expm`](https://rdrr.io/pkg/Matrix/man/expm-methods.html),
  while a power of two \\n\\ uses \\n\\ implicit backward Euler
  substeps, \\(I - A/n)^{-n}\\, which gives a faster gradient but is a
  first-order approximation. Only used under `move_type = 1` with
  `use_fixed_movement = 0`.

- move_steps:

  Splits seasons into steps, so movement rates can change within a
  season while catch, fishing and data stay by season (default = `NULL`,
  one set of rates per season). A vector of step lengths in time order
  from 1 January, where only the relative lengths matter: `rep(1, 12)`
  for equal months, `rep(1, 365)` for days. A step that spans two
  seasons is cut where the first one ends. Requires `move_type = 1`, and
  is meant for `move_timing = 2`. Under 0 and 1 only the season's
  movement matrix changes.

  Each row of `ctmc_move_dat` is repeated for every step in its season,
  with columns `step` and `doy` (the middle of the step, as a fraction
  of the year) that the formulas can use, for example
  `~ 0 + factor(regions) + factor(regions):(cospi(2 * doy) + sinpi(2 * doy))`
  for a yearly cycle in each region. To use covariates that change by
  step, supply `ctmc_move_dat` with its own `step` column.

  The report gives each step's rates in `Mrate_step` and their season
  averages in `Mrate`. Projections and simulations need `Mrate_step` and
  `move_step_dat` to move fish by step, and use the season average
  otherwise. More steps take longer to run.

- ...:

  Starting values by name:

  - `move_pars`:
    `[n_pop x n_regions x (n_regions - 1) x n_years x n_seas x n_ages x n_sexes]`
    (default = `0`)

  - `log_move_diffusion_pars`: One per diffusion design column (default
    = `log(0.1)`)

  - `move_preference_pars`: One per preference design column (default =
    `0`)

  - `move_devs`:
    `[n_pop x n_regions x (n_regions - 1) x (n_years + n_proj_yrs_devs) x n_seas x n_ages x n_sexes]`,
    with the third dimension `1` under `move_type = 1` (default = `0`)

  - `move_pe_pars`: `[n_regions x (n_regions - 1) x 3]`, with the second
    dimension `1` under `move_type = 1` (default = `0`)

  - `move_pop_corr_pars`, `move_seas_corr_pars`, `move_sex_corr_pars`:
    Unstructured correlations (default = `0`)

## Value

Updated `input_list` with movement data, parameters and mapping.

## Unstructured Markov movement (`move_type = 0`)

Movement out of each region is a multinomial logit with a reference
cell, so `move_pars` is
`[n_pop x n_regions x (n_regions - 1) x n_years x n_seas x n_ages x n_sexes]`.
The `Movement_*blk_spec` arguments share parameters within blocks, and a
fully connected adjacency matrix is built automatically. Here, a year
block gives a structural break, while `move_year_re` gives variation
from year to year.

## CTMC movement (`move_type = 1`)

The rate matrix \\Q\\ is built from diffusion and preference (taxis)
parts, with design matrices from `diffusion_formula` and
`preference_formula` evaluated on `ctmc_move_dat`, and the movement
matrix in each season is \\\exp(Q \Delta t)\\. Blocks are not used, so
every `Movement_*blk_spec` must be `"constant"`, and structure across
populations, ages, sexes or seasons goes into the formula covariates
instead.

## Movement random effects

Deviations are added to the movement logits under unstructured movement,
or to each region's preference under CTMC movement. Each origin and
destination pair has its own deviations
(`[n_regions x (n_regions - 1)]`), or each region under CTMC movement
(`[n_regions x 1]`), and five switches (`move_year_re`, `move_age_re`,
`move_pop_re`, `move_seas_re` and `move_sex_re`) set how they vary over
the other dimensions. The density is the Kronecker product of an AR1
over years, an AR1 over ages and an unstructured correlation over each
of the other dimensions, as for the numbers at age state, where
`move_pe_pars` holds the log conditional sd and the two AR1 correlations
of each process error block, and `move_pop_corr_pars`,
`move_seas_corr_pars` and `move_sex_corr_pars` hold the unstructured
correlations. Note that the marginal sd is larger than the conditional
sd by \\1 / \sqrt{1 - \rho^2}\\ for each `"ar1"` dimension. The
deviations are random effects with `random = "move_devs"` in
[`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md),
or penalized fixed effects without it.

The `move_re_*` arguments restrict the deviations to some populations,
years, seasons, ages and sexes, where every other cell stays at zero and
an AR1 or unstructured correlation runs over the active levels only.

Under CTMC movement, only differences in preference among regions affect
movement, so a constant added to every region's deviation leaves
movement unchanged, and only the process error penalty holds the level
of the deviations. A deviation larger than an edge's diffusion rate also
drives that rate negative, so use `ctmc_diffusion_bounds = "upwind"` or
`"softplus"` whenever the deviations are estimated.

## See also

Other Model Setup:
[`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md),
[`Setup_Mod_Catch_and_F()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md),
[`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md),
[`Setup_Mod_Discard_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Discard_Comps.md),
[`Setup_Mod_FishIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md),
[`Setup_Mod_Fishsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md),
[`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md),
[`Setup_Mod_Retsel()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Retsel.md),
[`Setup_Mod_SrvIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md),
[`Setup_Mod_Srvsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md),
[`Setup_Mod_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md),
[`Setup_Mod_Weighting()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
