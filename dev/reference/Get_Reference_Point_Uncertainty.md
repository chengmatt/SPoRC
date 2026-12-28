# Confidence intervals for reference points

Computes standard errors and confidence intervals for the reference
points from
[`Get_Reference_Points`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md),
which only returns point estimates. Intervals use either the delta
method or draws from the joint covariance of the fitted model.

## Usage

``` r
Get_Reference_Point_Uncertainty(
  obj,
  SPR_x = NULL,
  t_spawn = NULL,
  sex_ratio_f = NULL,
  calc_rec_st_yr = 1,
  rec_age = 1,
  calc_rec_yrs = NULL,
  type,
  what,
  n_avg_yrs = 1,
  local_bh_msy_newton_steps = 6,
  is_discard_fleet = NULL,
  sd_rep = NULL,
  method = "delta",
  rel_step = 0.001,
  min_step = 1e-07,
  n_draw = 300,
  seed = NULL,
  level = 0.95,
  extra_quantities = NULL,
  par_subset = NULL
)
```

## Arguments

- obj:

  Fitted model from
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).

- SPR_x:

  Target spawning potential ratio (default = `NULL`). Required for the
  SPR methods.

- t_spawn:

  Fraction of the spawning season elapsed before spawning (default =
  `NULL`, which uses the value the model was fitted with).

- sex_ratio_f:

  Female sex ratio at recruitment `[n_pop x n_regions]` (default =
  `NULL`, which uses `0.5`).

- calc_rec_st_yr:

  First model year of the mean recruitment (default = `1`).

- rec_age:

  Age at recruitment, used as the number of most recent years left out
  of the mean recruitment (default = `1`).

- calc_rec_yrs:

  Model years to average recruitment over (default = `NULL`). Overrides
  `calc_rec_st_yr` and `rec_age` when supplied.

- type:

  Spatial structure, `"single_region"` or `"multi_region"` (required).

- what:

  Reference point method (required). See
  [`Get_Reference_Points`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md).

- n_avg_yrs:

  Number of terminal years that the demographic rates are averaged over
  (default = `1`).

- local_bh_msy_newton_steps:

  Number of Newton steps used to solve equilibrium recruitment, as in
  [`Get_Reference_Points`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md)
  (default = `6`).

- is_discard_fleet:

  Indicator for fleets left out of the yield `[n_fish_fleets]` (default
  = `NULL`, which uses `0` for all fleets).

- sd_rep:

  `sdreport` of the fitted model to reuse (default = `NULL`). When the
  model has random effects, it must be made with
  `getJointPrecision = TRUE`.

- method:

  Method for the intervals (default = `"delta"`). Options:

  - `"delta"`: Delta method

  - `"mvn"`: Draws parameter vectors from the joint covariance and
    solves the reference points for each draw

  - `"both"`: Both of the above

  `"mvn"` can be used to check the delta method, e.g., when a reference
  point is near \\F\_{crash}\\.

- rel_step:

  Step for the central differences, as a multiple of each parameter's
  standard error (default = `1e-3`). Users should check that `d` does
  not change when this is varied.

- min_step:

  Smallest absolute step for the central differences (default = `1e-7`).

- n_draw:

  Number of draws under `method = "mvn"` or `"both"` (default = `300`).

- seed:

  Random seed for the draws (default = `NULL`).

- level:

  Confidence level (default = `0.95`).

- extra_quantities:

  Function of `(rep, refpts)` returning a named vector of extra positive
  quantities to include, such as stock status (default = `NULL`).

- par_subset:

  Names of the parameters to perturb (default = `NULL`, which perturbs
  all). Can be used to speed up a large model, but every parameter left
  out is assumed to have no effect, so a subset should be checked
  against `method = "mvn"`, which perturbs every parameter.

## Value

A list containing:

- `refpts`:

  Data frame of delta method results, with `quantity`, `est`, `log_se`,
  `lwr`, `upr` and `cv` (`NULL` under `method = "mvn"`).

- `mvn`:

  Data frame of results from the draws, with `quantity`, `est`,
  `log_sd`, `lwr`, `upr` and `n_draw` (`NULL` under `method = "delta"`).

- `d`:

  Sensitivities of each log quantity to each parameter
  `[n_quantity x n_par]`.

- `log_cov`:

  Covariance of the log quantities `[n_quantity x n_quantity]`, used
  when combining two of them.

- `draws`:

  Log scale draws that solved `[n_draw x n_quantity]`, when requested.

- `n_par`:

  Number of parameters perturbed.

- `n_zero_par`:

  Number of parameters with no effect on any quantity (including any
  left out by `par_subset`).

- `step`:

  Absolute step used for each parameter.

## Details

The sensitivity of each log reference point to each parameter is taken
by central differences, and the delta method gives its variance from the
joint covariance of the fitted model. Intervals are built on the log
scale and exponentiated, so they are positive and asymmetric. Note that
only estimated quantities contribute. Anything that is fixed (e.g.,
maturity, natural mortality or steepness) or mapped off adds no
uncertainty, so an interval can look tight because what drives it was
fixed.

## References

Albertsen, C.M. and Trijoulet, V. (2020). Model-based estimates of
reference points in an age-based state-space stock assessment model.
Fisheries Research 230, 105618.

## See also

Other Reference Points and Projections:
[`Do_Population_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md),
[`Get_Reference_Points()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md),
[`Setup_Mod_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Projection.md),
[`catch_cap()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_cap.md),
[`catch_stability()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_stability.md),
[`get_key_quants()`](https://chengmatt.github.io/SPoRC/dev/reference/get_key_quants.md),
[`hcr_threshold()`](https://chengmatt.github.io/SPoRC/dev/reference/hcr_threshold.md)

## Examples

``` r
if (FALSE) { # \dontrun{
data("dusky_rtmb_model")

rp <- Get_Reference_Point_Uncertainty(obj = dusky_rtmb_model, SPR_x = 0.4,
                                      type = "single_region", what = "SPR")
rp$refpts

# have stock status through, so the correlation with the reference point is kept
status <- function(rep, refpts) {
  ssb <- rep$SSB[1, 1, dim(rep$SSB)[3]]
  c(SSB_terminal = ssb, status = ssb / as.numeric(refpts$b_ref_pt))
}

rp <- Get_Reference_Point_Uncertainty(obj = dusky_rtmb_model, SPR_x = 0.4,
                                      type = "single_region", what = "SPR",
                                      method = "both", extra_quantities = status)
} # }
```
