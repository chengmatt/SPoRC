# Do population projections

Projects the population forward from the terminal assessment year under
a recruitment and a fishing mortality scenario. Each projection year
goes through recruitment, movement, mortality and ageing, and fishing
mortality for the following year is set from a harvest control rule, an
input F, or a catch target.

## Usage

``` r
Do_Population_Projection(
  n_proj_yrs = 2,
  n_pop,
  n_regions,
  n_ages,
  n_sexes,
  sexratio,
  n_fish_fleets,
  do_recruits_move = 0,
  recruitment,
  terminal_NAA,
  terminal_NAA0,
  terminal_F,
  dmr = array(0, dim = c(n_regions, n_seas, n_fish_fleets)),
  natmort,
  natal_region = NULL,
  WAA,
  WAA_fish,
  MatAA,
  fish_sel,
  ret_sel = array(1, dim = c(n_pop, n_regions, n_proj_yrs, n_seas, n_ages, n_sexes,
    n_fish_fleets)),
  Movement,
  sgl_seas_spawning_movement = NULL,
  use_spawning_movement = NULL,
  stray_rate = NULL,
  f_ref_pt = NULL,
  b_ref_pt = NULL,
  HCR_function = NULL,
  recruitment_opt = "inv_gauss",
  fmort_opt = "HCR",
  catch_input = NULL,
  catch_fallback_opt = if (fmort_opt == "Catch") "HCR" else fmort_opt,
  catch_terminal_yr = FALSE,
  catch_f_max = 5,
  catch_tol = 1e-06,
  catch_max_iter = 100,
  t_spawn,
  srr_opt = NULL,
  bh_rec_opt = NULL,
  n_seas = 1,
  seasdur = rep(1/n_seas, n_seas),
  spawn_seas = 1,
  rec_seas_prop = {
     rec_seas_prop = array(0, dim = c(n_pop, n_seas))
    
rec_seas_prop[] <- 1/n_seas
     rec_seas_prop
 },
  Mrate = NULL,
  move_timing = 0,
  expm_nsub = 0,
  rec_devs = NULL,
  naa_devs = NULL,
  F_constraint = NULL,
  move_steps = NULL,
  F_split = NULL,
  cohort_growth = NULL,
  rec_dd = srr_opt$rec_dd,
  rec_settle_frac = NULL
)
```

## Arguments

- n_proj_yrs:

  Number of projection years, where year 1 replays the terminal
  assessment year (default = `2`).

- n_pop:

  Number of populations, which can exceed `n_regions` under natal
  homing.

- n_regions:

  Number of regions.

- n_ages:

  Number of ages, including the plus group.

- n_sexes:

  Number of sexes.

- sexratio:

  Recruitment sex ratio `[n_pop x n_regions x n_proj_yrs x n_sexes]`.

- n_fish_fleets:

  Number of fishery fleets.

- do_recruits_move:

  Whether recruits move (default = `0`). Options:

  - `0`: Recruits do not move

  - `1`: Recruits move

- recruitment:

  Historical recruitment `[n_pop x n_regions x n_yrs]`, which future
  recruitment is drawn from or averaged over under
  `recruitment_opt = "inv_gauss"` or `"mean_rec"`.

- terminal_NAA:

  Numbers at age in the terminal assessment year
  `[n_pop x n_regions x n_seas x n_ages x n_sexes]`.

- terminal_NAA0:

  Unfished numbers at age in the terminal assessment year, dimensioned
  as `terminal_NAA`.

- terminal_F:

  Fishing mortality in the terminal assessment year
  `[n_regions x n_seas x n_fish_fleets]`. Sets F in projection year 1,
  and the split of F across seasons and fleets in later years unless
  `F_split` is given.

- dmr:

  Discard mortality rate `[n_regions x n_seas x n_fish_fleets]` (default
  = `0`, which with `ret_sel = 1` means no discarding).

- natmort:

  Natural mortality as an annual rate
  `[n_pop x n_regions x n_proj_yrs x n_seas x n_ages x n_sexes]`. An
  array without the season dimension is also accepted and is expanded
  across seasons. Scaled by `seasdur` within each season.

- natal_region:

  Natal region of each population `[n_pop]` (default = `NULL`). Only
  used when `n_pop > 1`.

- WAA:

  Weight at age
  `[n_pop x n_regions x n_proj_yrs x n_seas x n_ages x n_sexes]`, used
  for spawning biomass.

- WAA_fish:

  Fishery weight at age
  `[n_pop x n_regions x n_proj_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]`,
  used for catch biomass.

- MatAA:

  Maturity at age, dimensioned as `WAA`.

- fish_sel:

  Fishery selectivity at age
  `[n_pop x n_regions x n_proj_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]`.

- ret_sel:

  Retention selectivity at age, dimensioned as `fish_sel` (default =
  `1`, full retention).

- Movement:

  Seasonal movement matrices
  `[n_pop x n_regions x n_regions x n_proj_yrs x n_seas x n_ages x n_sexes]`.

- sgl_seas_spawning_movement:

  Spawning movement to natal regions before spawning biomass is computed
  `[n_pop x n_regions x n_regions x n_proj_yrs x n_ages x n_sexes]`
  (default = `NULL`). Only used when `n_pop > 1` and
  `use_spawning_movement` turns it on.

- use_spawning_movement:

  Whether `sgl_seas_spawning_movement` applies: `1` or `0`, as stored by
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md)
  (default = `NULL`, on only when `n_seas = 1`).

- stray_rate:

  Stray rate `[n_pop x n_proj_yrs]`, used for effective spawning biomass
  across populations (default = `NULL`). Only used when `n_pop > 1`.

- f_ref_pt:

  Fishing mortality reference point, or the input F under
  `fmort_opt = "Input"` `[n_regions x n_proj_yrs]` (default = `NULL`).
  Note that `f_ref_pt[r, y]` sets F in year `y + 1`.

- b_ref_pt:

  Biological reference point used in the harvest control rule
  `[n_pop x n_regions x n_proj_yrs]` (default = `NULL`).

- HCR_function:

  Function describing a harvest control rule (default = `NULL`). The
  function should always have the arguments `x` (spawning biomass),
  `frp` (fishing mortality reference point) and `brp` (biological
  reference point), and return F. Any additional arguments should have
  defaults. A rule that also has a `state` argument (or `...`) is given
  that year's population as a list with `y`, `r`, `NAA`, `SSB`,
  `Total_Biom` and `Catch`. See
  [`hcr_threshold`](https://chengmatt.github.io/SPoRC/dev/reference/hcr_threshold.md)
  for an example.

- recruitment_opt:

  How future recruitment is generated (default = `"inv_gauss"`).
  Options:

  - `"inv_gauss"`: Simulates recruitment from `recruitment` using an
    inverse Gaussian distribution

  - `"mean_rec"`: Mean of `recruitment` for each population and region

  - `"zero"`: No future recruitment

  - `"bh_rec"`: Beverton-Holt, from `srr_opt`

  - `"ricker_rec"`: Ricker, from `srr_opt`

- fmort_opt:

  How fishing mortality is set (default = `"HCR"`). Options:

  - `"HCR"`: Modifies `f_ref_pt` with `HCR_function`, using each
    region's spawning biomass and `b_ref_pt`

  - `"HCR_global"`: As `"HCR"`, but with spawning biomass and `b_ref_pt`
    summed across regions

  - `"Input"`: Uses `f_ref_pt` as given

  - `"Catch"`: Solves each year's F so that the retained catch matches
    `catch_input`

- catch_input:

  Catch targets in biomass under `fmort_opt = "Catch"` (default =
  `NULL`), either `[n_regions x n_proj_yrs]` for annual targets or
  `[n_regions x n_proj_yrs x n_seas]` for seasonal targets. Note that:

  - `catch_input[r, y]` is the catch taken in year `y` (indexed as
    `proj_Catch`), unlike `f_ref_pt`

  - Targets are totals over populations and fleets (and seasons, for
    annual targets). F is split across fleets (and seasons, for annual
    targets) as in `terminal_F` (or `F_split`), so fleet-specific
    targets are not supported, and a target in a region (or season, for
    seasonal targets) with no F there is an error

  - A year set to `NA` uses `catch_fallback_opt`, while a target of `0`
    sets F to 0. A year must be all targets or all `NA` across regions
    and seasons

  - Year 1 is only used when `catch_terminal_yr = TRUE`

- catch_fallback_opt:

  How F is set in years that `catch_input` leaves `NA` (default =
  `"HCR"` under `fmort_opt = "Catch"`, otherwise `fmort_opt`, where it
  is not used). Options are `"HCR"`, `"HCR_global"` and `"Input"`, as in
  `fmort_opt`.

- catch_terminal_yr:

  Whether projection year 1 (the terminal assessment year) is solved
  against its catch target instead of fished at `terminal_F` (default =
  `FALSE`). `TRUE` is useful when the terminal year is not yet complete,
  but it overrides the estimated F and so changes the numbers entering
  year 2. With `n_seas > 1`, only the last season's F affects year 2.

- catch_f_max:

  Upper bound on the F searched under `fmort_opt = "Catch"` and by
  `F_constraint` (default = `5`). A target that cannot be reached is
  fished at this bound, with a warning naming the regions.

- catch_tol:

  Relative catch tolerance for the F solver (default = `1e-6`).

- catch_max_iter:

  Maximum number of solver iterations per projection year (default =
  `100`).

- t_spawn:

  Fraction of the spawning season elapsed before spawning (required).

- srr_opt:

  Named list of inputs for stock-recruitment under
  `recruitment_opt = "bh_rec"` or `"ricker_rec"` (default = `NULL`),
  passed to
  [`Get_Det_Recruitment`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Det_Recruitment.md).
  It should hold:

  - `rec_dd`: Recruitment density dependence (`0` local, `1` global)

  - `rec_seas_prop`: Seasonal proportions behind unfished spawning
    biomass `[n_pop x n_seas]` (optional, the projection's own when not
    given)

  - `rec_lag`: `1` uses the prior year's spawning biomass, while `0`
    uses the same year's once `spawn_seas` is reached (so
    `rec_seas_prop` must be zero before `spawn_seas`)

  - `R0` `[n_pop]` and `h` `[n_pop x n_regions]`: Unfished recruitment
    and steepness

  - `rec_region_prop` `[n_pop x n_regions]`: Recruitment apportionment
    among regions

  - `SSB` `[n_pop x n_regions x n_yrs]`: Spawning biomass from the
    assessment, which projected spawning biomass is appended to

  - `WAA`, `MatAA` and `natmort`
    `[n_pop x n_regions x n_seas x n_ages]`: Biology for unfished
    spawning biomass per recruit (`natmort` can also be given without
    the season dimension)

  - `Movement` `[n_pop x n_regions x n_regions x n_seas x n_ages]`, and
    `Mrate` dimensioned the same under `move_timing` `1` or `2`

  - `move_steps`, when seasons are split into steps (see `move_steps`
    below)

  - `stray_rate` `[n_pop]` and `sex_ratio_f` `[n_pop x n_regions]`

  - `stray_rate_yrs` `[n_pop x n_yrs]`: Stray rate in the assessment's
    years, for recruits spawned before the projection (the first
    projection year's if left out)

  - `init_F` and `dmr` `[n_regions x n_seas x n_fish_fleets]`

  - `fish_sel` and `ret_sel`
    `[n_pop x n_regions x n_seas x n_ages x n_fish_fleets]`

  - `sgl_seas_spawning_movement`
    `[n_pop x n_regions x n_regions x n_ages]`, under natal homing

- bh_rec_opt:

  Former name of `srr_opt` (default = `NULL`). Supplying it gives a
  warning and it is used as `srr_opt`, while supplying both is an error.

- n_seas:

  Number of seasons (default = `1`).

- seasdur:

  Season durations as fractions of a year `[n_seas]` (default = equal
  durations).

- spawn_seas:

  Spawning season (default = `1`).

- rec_seas_prop:

  Proportion of annual recruitment entering in each season
  `[n_pop x n_seas]`, summing to 1 for each population (default = equal
  across seasons). Under a stock-recruitment curve, unfished spawning
  biomass uses `srr_opt$rec_seas_prop` instead when that is given.

- Mrate:

  Instantaneous movement rates, dimensioned as `Movement` (default =
  `NULL`). Only used when `move_timing` is `1` or `2`.

- move_timing:

  When movement happens relative to mortality within a season (default =
  `0`). Options:

  - `0`: Movement, then mortality

  - `1`: Mortality, then movement

  - `2`: Movement and mortality happen together, with catch from the
    spatial Baranov equation

  Should match the timing the reference points were derived under.

- expm_nsub:

  How the matrix exponential is computed under `move_timing = 2`
  (default = `0`). `0` uses
  [`Matrix::expm`](https://rdrr.io/pkg/Matrix/man/expm-methods.html),
  while `n >= 1` uses `n` implicit backward Euler substeps. See
  [`mat_exp`](https://chengmatt.github.io/SPoRC/dev/reference/mat_exp.md).

- rec_devs:

  Multiplicative recruitment deviations
  `[n_pop x n_regions x n_proj_yrs]` applied to the recruitment from
  `recruitment_opt` (default = `NULL`, none). These allow a
  deterministic option to be made stochastic, and the same deviations to
  be shared across management procedures. Year 1 has no recruitment, so
  its values are not used.

- naa_devs:

  Multiplicative deviations on numbers at age
  `[n_pop x n_regions x n_proj_yrs x n_seas x n_ages x n_sexes]`
  (default = `NULL`, none), applied where a state-space model applies
  its process error (and to unfished numbers as well). Year 1 values are
  not used. For a fit with `n_proj_yrs_devs`,
  `exp(ln_NAA[,, n_yrs + k,,,])` fills year `k + 1`, without the
  lognormal correction that
  [`Setup_Mod_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Projection.md)
  and
  [`get_key_quants`](https://chengmatt.github.io/SPoRC/dev/reference/get_key_quants.md)
  add under `bias_correct_pe = "all"`.

- F_constraint:

  Constraint on the F from the rule or input (default = `NULL`), given
  as a function `(F, state)` that returns the annual F by region, or a
  list of them applied in order.
  [`catch_cap`](https://chengmatt.github.io/SPoRC/dev/reference/catch_cap.md)
  and
  [`catch_stability`](https://chengmatt.github.io/SPoRC/dev/reference/catch_stability.md)
  build the usual ones. Applied from year 2 on, and not in years solved
  to a catch target. `state` holds:

  - `y`: Projection year

  - `F_rule`: F from the rule or input

  - `last_catch` `[n_regions]`: Retained catch in the previous year

  - `SSB` `[n_pop x n_regions]`: Spawning biomass in the previous year

  - `NAA` `[n_pop x n_regions x n_ages x n_sexes]`: Numbers at age at
    the start of this year

  - `catch_at_F(F)`: Retained catch by region this year at an annual F
    by region

  - `F_at_catch(target, F)`: F that takes `target` where it is given,
    and keeps `F` where `target` is `NA`

  Catch is in the units of `proj_Catch`, summed over populations,
  seasons and fleets. A user-written constraint should make its
  comparisons through
  [`ad_value`](https://chengmatt.github.io/SPoRC/dev/reference/ad_value.md).

- move_steps:

  Seasons split into steps under `move_timing = 2` (default = `NULL`,
  none), a list with each step's season and share of it (`seas`, `len`,
  as in a fit's `data$move_step_dat`, from
  [`make_move_steps`](https://chengmatt.github.io/SPoRC/dev/reference/make_move_steps.md))
  and its rates (`Mrate`, as in a fit's `rep$Mrate_step` over the
  projection years, laid out like `Mrate` with the steps in place of the
  seasons). Each season then moves through its steps in order, as in the
  fit; `Mrate` is still needed.

- F_split:

  Share of each region's F by season and fleet
  `[n_regions x n_seas x n_fish_fleets]`, summing to 1 in each region
  (default = `NULL`, the split in `terminal_F`). Needed to fish a region
  that was not fished in the terminal year.

- cohort_growth:

  Growth followed by cohort (default = `NULL`, none), which replaces
  `WAA` and `WAA_fish` (and selectivity by length) year by year, since
  the plus group's length depends on the projected numbers at age.
  Filled in by
  [`Setup_Mod_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Projection.md)
  and
  [`get_key_quants`](https://chengmatt.github.io/SPoRC/dev/reference/get_key_quants.md).

- rec_dd:

  Recruitment density dependence, as stored by
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md)
  (default = `srr_opt$rec_dd`). With `n_pop > 1`, `1` puts every
  population on one stock-recruitment curve, so effective spawning
  biomass is their total.

- rec_settle_frac:

  Fraction of each season elapsed when its recruits settle
  `[n_pop x n_seas]` (default = `NULL`, the start of the season), as in
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md).

## Value

A named list of projected quantities, where year 1 is the terminal
assessment year replayed, so catch advice for the year after the
terminal year is read from year 2. Arrays with `n_proj_yrs + 1` years
hold the year after the projection in the last position (left at 0 for
`proj_ZAA`, `proj_ret_FAA` and `proj_disc_FAA`).

- `proj_F`:

  `[n_regions x (n_proj_yrs + 1)]`. Annual F by region, summed over
  seasons and fleets. The last year is the F the rule or input gives for
  the year after the projection (0 under `fmort_opt = "Catch"`).

- `proj_F_rule`:

  Dimensioned as `proj_F`. F from the rule or input before
  `F_constraint`, and 0 in years solved to a catch target.

- `proj_ret_FAA`:

  `[n_pop x n_regions x (n_proj_yrs + 1) x n_seas x n_ages x n_sexes x n_fish_fleets]`.
  Retained fishing mortality at age.

- `proj_disc_FAA`:

  Dimensioned as `proj_ret_FAA`. Discard fishing mortality at age, from
  `ret_sel` and `dmr`.

- `proj_Catch`:

  `[n_pop x n_regions x n_proj_yrs x n_seas x n_fish_fleets]`. Retained
  catch in biomass.

- `proj_CAA`:

  `[n_pop x n_regions x n_proj_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]`.
  Retained catch at age in numbers.

- `proj_DAA`:

  Dimensioned as `proj_CAA`. Dead discards at age in numbers.

- `proj_SSB`:

  `[n_pop x n_regions x n_proj_yrs]`. Female spawning biomass (halved
  when `n_sexes = 1`).

- `proj_eff_SSB`:

  `[n_pop x n_proj_yrs]`. Effective spawning biomass in each
  population's natal region, with `stray_rate` applied. Equal to
  spawning biomass summed across regions when `n_pop = 1`.

- `proj_Total_Biom`:

  `[n_pop x n_regions x n_proj_yrs]`. Total biomass, defined as in the
  estimation model.

- `proj_Dynamic_SSB0`:

  `[n_pop x n_regions x n_proj_yrs]`. Spawning biomass with the same
  recruitment but no fishing, for dynamic depletion.

- `proj_NAA`:

  `[n_pop x n_regions x (n_proj_yrs + 1) x n_seas x n_ages x n_sexes]`.
  Numbers at age at the start of each season (after movement under
  `move_timing = 0`).

- `proj_NAA0`:

  Dimensioned as `proj_NAA`. Unfished numbers at age.

- `proj_ZAA`:

  Dimensioned as `proj_NAA`. Total mortality at age in each season.

- `proj_F_seas`:

  `[n_regions x (n_proj_yrs + 1) x n_seas]`. `proj_F` by season.

- `proj_catch_resid`:

  Dimensioned as `catch_input`. Relative difference between the realized
  and target catch, `(realized - target) / target`, and `NA` in years
  with no target. Should be at or below `catch_tol` where the solver
  converged.

## Details

Note that year 1 replays the terminal assessment year from
`terminal_NAA` and `terminal_F`, with no recruitment. Additionally:

- Under `fmort_opt = "Catch"`, each year is rerun at trial F values
  until the retained catch matches the target. Regions are solved
  together, since movement makes each region's catch depend on every
  other region's F. Given that the target is retained catch, a fleet
  that discards takes more total F than the target implies

- Under `F_constraint`, the F from the rule or input is checked at the
  start of each year from year 2 on, and each constraint can lower or
  raise F by solving for the catch it allows

- Spawning biomass is multiplied by 0.5 when `n_sexes = 1`, and movement
  is skipped when `n_regions = 1`

## Running the projection inside a model

The projection can be run inside `MakeADFun` (or
[`MakeTape`](https://rdrr.io/pkg/RTMB/man/Tape.html)), so that an F
schedule can be optimized with an exact gradient. Catch targets and
`F_constraint` also work there. Note that:

- `recruitment_opt = "inv_gauss"` is not allowed, since random draws
  have no derivative. Use `"mean_rec"`, `"bh_rec"` or `"ricker_rec"`
  instead

- A harvest control rule or constraint that compares spawning biomass or
  catch with `if` must read it through
  [`ad_value`](https://chengmatt.github.io/SPoRC/dev/reference/ad_value.md)
  (as
  [`hcr_threshold`](https://chengmatt.github.io/SPoRC/dev/reference/hcr_threshold.md)
  does). The outcome of the comparison is the one at the values the
  model was built at, so the model should be built again at the
  estimates before `sdreport` (as
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md)
  does)

## See also

Other Reference Points and Projections:
[`Get_Reference_Point_Uncertainty()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Point_Uncertainty.md),
[`Get_Reference_Points()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md),
[`Setup_Mod_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Projection.md),
[`catch_cap()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_cap.md),
[`catch_stability()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_stability.md),
[`get_key_quants()`](https://chengmatt.github.io/SPoRC/dev/reference/get_key_quants.md),
[`hcr_threshold()`](https://chengmatt.github.io/SPoRC/dev/reference/hcr_threshold.md)
