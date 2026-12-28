# Set up a projection inside the estimation model

Projects the population forward inside the model, so that `sdreport`
gives standard errors for projected spawning biomass, catch, fishing
mortality, numbers at age and stock status. The projection is the same
as
[`Do_Population_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md),
but uses the model's own estimates (terminal year numbers at age and F,
demographics averaged over the terminal years, and mean recruitment).
Note that projection year 1 is the terminal year run again, so year 2 is
the first year after the assessment and the year catch advice is read
from.

## Usage

``` r
Setup_Mod_Projection(
  input_list,
  n_proj_yrs = 0,
  f_opt = "terminal",
  f_input = NULL,
  catch_input = NULL,
  f_ref_pt = NULL,
  b_ref_pt = NULL,
  hcr_function = NULL,
  hcr_scope = "region",
  F_constraint = NULL,
  refpt_type = "single_region",
  refpt_what = "SPR",
  SPR_x = NULL,
  sex_ratio_f = NULL,
  is_discard_fleet = NULL,
  local_bh_msy_newton_steps = 6,
  refpt_newton_steps = 2,
  refpt_log_f_start = log(0.1),
  n_avg_yrs = 1,
  sel_opt = "average",
  move_opt = "average",
  growth_opt = "average",
  rec_opt = "propagate",
  recruitment_opt = NULL,
  naa_opt = "propagate",
  calc_rec_st_yr = 1,
  rec_age = 1,
  calc_rec_yrs = NULL
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map` from the previous setup
  functions.

- n_proj_yrs:

  Number of projection years, counting the terminal year, which is run
  again as projection year 1 (default = `0`, no projection).

- f_opt:

  How fishing mortality is set in the projection years (default =
  `"terminal"`). Options:

  - `"terminal"` (`1`): Terminal year F in every year

  - `"input"` (`2`): F given in `f_input`

  - `"hcr"` (`3`): Reference points given in `f_ref_pt` and `b_ref_pt`,
    treated as known values

  - `"refpt"` (`4`): Reference points solved inside the model, so their
    uncertainty is included in the projection's standard errors

  Under `"hcr"` and `"refpt"`, every year is fished at the F reference
  point unless `hcr_function` is given. F is split among seasons and
  fleets as in the terminal year, or in the last year a region was
  fished.

- f_input:

  F in each region and projection year `[n_regions x n_proj_yrs]`, used
  under `f_opt = "input"` (default = `NULL`). The first column is not
  used.

- catch_input:

  Retained catch in each region and projection year
  `[n_regions x n_proj_yrs]`, or `[n_regions x n_proj_yrs x n_seas]` for
  catch by season, in the units of `proj_Catch` (default = `NULL`, no
  catch given). The model solves for the F that takes this catch. Each
  year must be given in every region, or left `NA` in every region to be
  fished under `f_opt` (and `F_constraint` only applies in those years).
  The first column is not used.

- f_ref_pt:

  F reference point under `f_opt = "hcr"`, one value per region or
  `[n_regions x n_proj_yrs]` (default = `NULL`). When given by year,
  column `y` sets F in year `y + 1`, as in
  [`Do_Population_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md).
  Treated as a known value, so its uncertainty is not included (use
  `f_opt = "refpt"` to include it).

- b_ref_pt:

  Biomass reference point under `f_opt = "hcr"`, used by `hcr_function`
  and for stock status, one value per population and region or
  `[n_pop x n_regions x n_proj_yrs]` (default = `NULL`). Treated as a
  known value, as is `f_ref_pt`.

- hcr_function:

  Harvest control rule, a function of `x` (spawning biomass), `frp` (F
  reference point) and `brp` (biomass reference point) that returns F,
  used under `f_opt = "hcr"` or `"refpt"` (default = `NULL`, every year
  fished at the F reference point).
  [`hcr_threshold`](https://chengmatt.github.io/SPoRC/dev/reference/hcr_threshold.md)
  is the threshold rule (target F above `brp`, no fishing below
  `0.05 * brp`, and linear in between), and
  `function(x, frp, brp) hcr_threshold(x, frp, brp, alpha = 0.1)`
  changes the cutoff. In a user-supplied rule, compare `ad_value(x)`
  (not `x`) with `>` or `<`, and use `x` in the arithmetic, as
  `hcr_threshold` does.

- hcr_scope:

  Which spawning biomass the harvest control rule uses in each region
  (default = `"region"`). Options:

  - `"region"` (`1`): The region's own, against its own biomass
    reference point

  - `"global"` (`2`): The total across regions, against the reference
    points summed across regions, so all regions share one stock status

- F_constraint:

  Constraint on the catch from the rule's or input F, or a list of
  constraints applied in order (default = `NULL`, none).
  [`catch_cap`](https://chengmatt.github.io/SPoRC/dev/reference/catch_cap.md)
  lowers F where the catch would exceed a cap, and
  [`catch_stability`](https://chengmatt.github.io/SPoRC/dev/reference/catch_stability.md)
  keeps the catch within a band of the previous year's. Put the cap last
  if it should never be exceeded.

- refpt_type:

  Reference point type under `f_opt = "refpt"`, as in
  [`Get_Reference_Points`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md)
  (default = `"single_region"`). Options:

  - `"single_region"` (`1`): Single-region model, used with
    `refpt_what = "SPR"` or `"MSY"`

  - `"multi_region"` (`2`): Spatial model, used with the other
    `refpt_what` options

- refpt_what:

  Reference point solved under `f_opt = "refpt"`, as in
  [`Get_Reference_Points`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md)
  (default = `"SPR"`). Options:

  - `"SPR"` (`1`): Single-region \\F\_{SPR_x}\\

  - `"MSY"` (`2`): Single-region \\F\_{MSY}\\

  - `"independent_SPR"` (`3`): \\F\_{SPR_x}\\ for each region on its own

  - `"independent_MSY"` (`4`): \\F\_{MSY}\\ for each region on its own

  - `"global_SPR"` (`5`): One \\F\_{SPR_x}\\ shared across regions

  - `"global_MSY"` (`6`): One \\F\_{MSY}\\ shared across regions, with
    density dependence over all regions (single population models only)

  - `"local_MSY"` (`7`): Region-specific \\F\_{MSY}\\ values that
    jointly maximize total yield, with density dependence within each
    region

  The MSY options need a model fit with a stock-recruitment
  relationship. The independent options assume no movement, so fish that
  do move settle away from those reference points.

- SPR_x:

  Target spawning potential ratio for the SPR reference points, for
  example `0.4` for F40 and B40 (default = `NULL`). Required for the SPR
  options of `refpt_what`.

- sex_ratio_f:

  Female proportion of recruits used in the per-recruit calculations for
  the reference points `[n_pop x n_regions]` (default = `NULL`). When
  `NULL`, it is taken from the model, as the recruitment sex ratio
  averaged over the last `n_avg_yrs` years in a two-sex model, or 0.5 in
  a single-sex model.

- is_discard_fleet:

  Indicator for whether each fishery fleet's catch is discarded rather
  than landed, length `n_fish_fleets` (default = `NULL`, all `0`).
  Discard fleets are not counted as yield by the MSY options.

- local_bh_msy_newton_steps:

  Number of Newton steps used to solve equilibrium recruitment at each
  trial F under `refpt_what = "local_MSY"`, and under the other MSY
  options with several populations (default = `6`).

- refpt_newton_steps:

  Number of Newton steps used to refine the reference points inside the
  model, which gives them their standard errors (default = `2`). `0`
  leaves the reference points as fixed values with no standard error.

- refpt_log_f_start:

  Starting value of the numerical solve for a reference point, on the
  log scale (default = `log(0.1)`).

- n_avg_yrs:

  Number of terminal years that weight at age, maturity, natural
  mortality, sex ratio and stray rates are averaged over, for both the
  projection and the reference points (default = `1`). The first
  projection year is the terminal year, so it always uses that year's
  own values.

- sel_opt:

  Selectivity in the projection years (default = `"average"`). Options:

  - `"average"` (`1`): Average over the last `n_avg_yrs` years

  - `"propagate"` (`2`): Projected by the model, which requires
    `n_proj_yrs_devs` in
    [`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md)
    and time-varying selectivity

  Selectivity by length becomes selectivity at age through the size-age
  transition matrix the model has for the projected year, or the last
  fitted year's when the matrix is supplied.

- move_opt:

  Movement in the projection years, with the same options as `sel_opt`
  (default = `"average"`).

- growth_opt:

  Weight at age in the projection years (default = `"average"`).
  Options:

  - `"average"` (`1`): Average over the last `n_avg_yrs` years

  - `"propagate"` (`2`): Projected by the model, which requires weight
    at age from a growth model (`waa_model = "wt_len"` in
    [`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md)),
    time-varying growth, and `n_proj_yrs_devs` in
    [`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).
    With `growth_tv_type = "cohort"`, each projected year's lengths
    follow from the year before

- rec_opt:

  Recruitment in the projection years, relative to mean recruitment over
  `calc_rec_yrs` (default = `"propagate"`). Options:

  - `"propagate"` (`1`): Mean recruitment multiplied by the deviations
    estimated for the projection years, which requires `n_proj_yrs_devs`
    in
    [`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).
    Independent deviations project mean recruitment, an AR(1) goes from
    the terminal year's recruitment back to the mean, and a random walk
    stays at the terminal year's recruitment. The standard errors
    include the recruitment process error

  - `"mean"` (`2`): Mean recruitment, whose uncertainty is only that of
    the mean

  - `"terminal"` (`3`): The terminal year's recruitment in every
    projection year

  Note that under `"propagate"`, projected recruitment averaged over
  posterior draws is above mean recruitment, since each draw also varies
  around it on the log scale. When `recruitment_opt` is a
  stock-recruitment curve, these are relative to the curve instead of
  mean recruitment (`"terminal"` then keeps the terminal year's
  deviation).

- recruitment_opt:

  Recruitment that `rec_opt` is relative to, named as in
  [`Do_Population_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md)
  (default = `NULL`, the model's stock-recruitment curve with the MSY
  reference points and mean recruitment otherwise, which is what each
  reference point assumes). Options:

  - `"mean_rec"` (`0`): Mean recruitment over `calc_rec_yrs`

  - `"bh_rec"` (`1`): The model's Beverton-Holt curve at the projected
    spawning biomass

  - `"ricker_rec"` (`2`): The model's Ricker curve at the projected
    spawning biomass

  A curve can only be used if the model was fit with it (`rec_model` in
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md)).

- naa_opt:

  Numbers at age state in the projection years, for a state-space model
  (default = `"propagate"`). Options:

  - `"propagate"` (`1`): State innovations estimated for the projection
    years, which requires `n_proj_yrs_devs` in
    [`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).
    These sit at their forecast, but include the state process error in
    the standard errors

  - `"terminal"` (`2`): The terminal year state, projected with no
    further innovations

  Ignored when the state is turned off.

- calc_rec_st_yr:

  First year index of the window that mean recruitment is averaged over,
  `calc_rec_st_yr:(n_years - rec_age)`, as in
  [`Get_Reference_Points`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md)
  (default = `1`).

- rec_age:

  Number of recent years left out of the mean recruitment window
  (default = `1`).

- calc_rec_yrs:

  Year indices (not calendar years) to average recruitment over, used in
  place of the window (default = `NULL`, the window).

## Value

Updated `input_list` with the projection settings stored in `$data` as
`proj_*` fields.

## Details

[`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md)
fits the model with the projection turned off, and then rebuilds it at
the estimates with the projection turned on.

## See also

Other Reference Points and Projections:
[`Do_Population_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md),
[`Get_Reference_Point_Uncertainty()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Point_Uncertainty.md),
[`Get_Reference_Points()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md),
[`catch_cap()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_cap.md),
[`catch_stability()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_stability.md),
[`get_key_quants()`](https://chengmatt.github.io/SPoRC/dev/reference/get_key_quants.md),
[`hcr_threshold()`](https://chengmatt.github.io/SPoRC/dev/reference/hcr_threshold.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# six years under the threshold rule on post hoc F40 and B40, capped at 25 kt
input_list <- Setup_Mod_Projection(input_list, n_proj_yrs = 6, f_opt = "hcr",
                                   f_ref_pt = refpts$f_ref_pt, b_ref_pt = refpts$b_ref_pt,
                                   hcr_function = hcr_threshold, F_constraint = catch_cap(25))
# 20 kt taken in each of the next two years, then the same rule
catch <- array(NA, dim = c(1, 6))
catch[1, 2:3] <- 20
input_list <- Setup_Mod_Projection(input_list, n_proj_yrs = 6, f_opt = "hcr",
                                   f_ref_pt = refpts$f_ref_pt, b_ref_pt = refpts$b_ref_pt,
                                   hcr_function = hcr_threshold, catch_input = catch)
fit <- fit_model(input_list$data, input_list$par, input_list$map, do_sdrep = TRUE)
fit$sd_rep # log_proj_SSB, log_proj_Catch, log_proj_F, log_proj_Total_Biom
} # }
```
