# Get key quantities from a short projection

Computes reference points and runs a short deterministic projection for
each model, giving terminal spawning biomass, catch advice and stock
status by model and region, as a data frame and a table plot. Note that
these quantities are approximate and are not catch advice. Stochastic
projections should use
[`Do_Population_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md)
directly.

## Usage

``` r
get_key_quants(
  data,
  rep,
  reference_points_opt,
  proj_model_opt,
  model_names,
  pars = NULL
)
```

## Arguments

- data:

  List of length `n_models` of SPoRC data lists (`input_list$data`).

- rep:

  List of length `n_models` of SPoRC report lists (`obj$rep`).

- reference_points_opt:

  Named list of arguments passed to
  [`Get_Reference_Points`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md)
  (required). Must include `SPR_x` (which can be `NULL` for MSY
  reference points), `sex_ratio_f`, `calc_rec_st_yr`, `rec_age`, `type`
  and `what`, and can include `calc_rec_yrs`, `t_spawn` and
  `is_discard_fleet`. Mean recruitment in the projection uses the same
  recruitment years.

- proj_model_opt:

  Named list of projection settings (required). Must include:

  - `n_proj_yrs`: Number of projection years

  - `n_avg_yrs`: Number of terminal years that demographic inputs are
    averaged over, for the reference points and for the projection
    (which keeps them constant)

  - `HCR_function`: Harvest control rule, a function with arguments `x`,
    `frp` and `brp` (see
    [`Do_Population_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md))

  - `recruitment_opt`: `"mean_rec"`, `"bh_rec"`, `"ricker_rec"`,
    `"zero"` or `"inv_gauss"`. `"inv_gauss"` gives a warning, since only
    one projection is run

  - `fmort_opt`: `"HCR"` (control rule applied to SSB in each region),
    `"HCR_global"` (applied to SSB summed across regions, for global
    reference points) or `"Input"` (F reference point in every year,
    without the control rule)

  It can also include the options of
  [`Setup_Mod_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Projection.md),
  so that these quantities match a projection inside the model:

  - `rec_opt`: Recruitment in the projection (default = `"mean"`, no
    deviations). `"propagate"` uses the projected deviations of the fit,
    and `"terminal"` repeats the terminal year's recruitment (or its
    deviation from the curve under `"bh_rec"` and `"ricker_rec"`). Both
    require `pars`

  - `sel_opt`: Fishery and retention selectivity (default = `"average"`,
    the mean of the last `n_avg_yrs` years). `"propagate"` uses the
    projected selectivity of the fit (`n_proj_yrs_devs` in
    [`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md))

  - `move_opt`: Movement (default = `"average"`). `"propagate"` uses the
    projected movement of the fit

  - `growth_opt`: Weight-at-age (default = `"average"`). `"propagate"`
    uses the projected growth of the fit, and requires weight-at-age
    from a growth model (and `pars` under `growth_tv_type = "cohort"`)

  - `naa_opt`: Numbers at age under a state-space model (default =
    `"terminal"`, no process error in the projection). `"propagate"`
    uses the projected process errors of the fit, and requires `pars`

  - `F_constraint`: Catch cap or stability limit from
    [`catch_cap`](https://chengmatt.github.io/SPoRC/dev/reference/catch_cap.md)
    or
    [`catch_stability`](https://chengmatt.github.io/SPoRC/dev/reference/catch_stability.md),
    or a list of these applied in order (default = none)

- model_names:

  Character vector of length `n_models` with a name for each model.

- pars:

  List of length `n_models` of fitted parameter lists
  (`obj$env$parList()`) (default = `NULL`). Required when `rec_opt` is
  `"propagate"` or `"terminal"`, `naa_opt = "propagate"`, or
  `growth_opt = "propagate"` under `growth_tv_type = "cohort"`.

## Value

An unnamed list of two elements:

1.  A data frame with one row per model and region, and columns `Model`,
    `Region`, `Terminal_SSB`, `Terminal_SSB0` (dynamic unfished SSB),
    `Terminal_F`, `Catch_Advice` (catch in the second projection year),
    `B_Ref_Pt`, `F_Ref_Pt`, `B_over_B_Ref`, `B_over_DynB_Ref` and
    `F_over_F_Ref`

2.  A table (`ggdraw`) of the same values, or `NULL` when `gridExtra` or
    `cowplot` is not installed

## See also

[`Get_Reference_Points`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md),
[`Do_Population_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md)

Other Reference Points and Projections:
[`Do_Population_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md),
[`Get_Reference_Point_Uncertainty()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Point_Uncertainty.md),
[`Get_Reference_Points()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md),
[`Setup_Mod_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Projection.md),
[`catch_cap()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_cap.md),
[`catch_stability()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_stability.md),
[`hcr_threshold()`](https://chengmatt.github.io/SPoRC/dev/reference/hcr_threshold.md)

## Examples

``` r
if (FALSE) { # \dontrun{
  reference_points_opt <- list(
    SPR_x          = 0.4,
    sex_ratio_f    = array(0.5, dim = c(n_pop, n_regions)),
    calc_rec_st_yr = 20,
    rec_age        = 2,
    type           = "multi_region",
    what           = "global_SPR"
  )

  proj_model_opt <- list(
    n_proj_yrs      = 2,
    n_avg_yrs       = 1,
    HCR_function    = function(x, frp, brp, alpha = 0.05) {
      stock_status <- x / brp
      if (stock_status >= 1)                            frp
      else if (stock_status > alpha) frp * (stock_status - alpha) / (1 - alpha)
      else                                              0
    },
    recruitment_opt = "mean_rec",
    fmort_opt       = "HCR_global"
  )

  out <- get_key_quants(
    data                  = list(mlt_rg_sable_data),
    rep                   = list(mlt_rg_sable_rep),
    reference_points_opt  = reference_points_opt,
    proj_model_opt        = proj_model_opt,
    model_names           = "Model 1"
  )

  out[[1]]  # key quantities data frame
  out[[2]]  # table plot
} # }
```
