# Get reference points in a closed-loop simulation

Computes fishery and biological reference points from either the true
values in the operating model or the assessment's data and report, using
[`Get_Reference_Points`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md).
Supports single-region and multi-region reference points.

## Usage

``` r
get_closed_loop_reference_points(
  use_true_values,
  sim_env,
  asmt_data = NULL,
  asmt_rep = NULL,
  t_spawn = sim_env$t_spawn,
  y,
  sim,
  reference_points_opt = list(n_avg_yrs = 1, SPR_x = 0.4, calc_rec_st_yr = 1, rec_age =
    1, type = "single_region", what = "SPR", is_discard_fleet = NULL),
  n_proj_yrs
)
```

## Arguments

- use_true_values:

  Whether reference points are computed from the operating model in
  `sim_env` (`TRUE`) or from `asmt_data` and `asmt_rep` (`FALSE`)
  (required).

- sim_env:

  Simulation environment.

- asmt_data:

  Data list from the assessment (default = `NULL`). Required when
  `use_true_values = FALSE`.

- asmt_rep:

  Report list from the assessment (default = `NULL`). Required when
  `use_true_values = FALSE`.

- t_spawn:

  Fraction of the spawning season elapsed before spawning (default =
  `sim_env$t_spawn`, the operating model's value).

- y:

  Last year used in the calculations, usually the last year of the
  assessment or simulation (required).

- sim:

  Simulation replicate in `sim_env` (required).

- reference_points_opt:

  List of reference point options:

  `n_avg_yrs`

  :   Number of years to average demographic rates over (default = `1`).

  `SPR_x`

  :   Target SPR fraction (default = `0.4`).

  `calc_rec_st_yr`

  :   Year to start calculating mean recruitment (default = `1`).

  `rec_age`

  :   Age at recruitment (default = `1`).

  `calc_rec_yrs`

  :   Model years to average recruitment over, in place of
      `calc_rec_st_yr` and `rec_age`. These stay fixed as the loop adds
      years (default = `NULL`).

  `type`

  :   `"single_region"` or `"multi_region"` (default =
      `"single_region"`).

  `what`

  :   Reference point method: `"SPR"` or `"MSY"` for a single region,
      and `"independent_SPR"`, `"independent_MSY"`, `"global_SPR"`,
      `"global_MSY"` or `"local_MSY"` for multiple regions (default =
      `"SPR"`).

  `is_discard_fleet`

  :   Indicator for fleets whose catch is left out of the landed yield
      (`1`) or not (`0`) `[n_fish_fleets]`. These fleets still
      contribute to fishing mortality (default = `NULL`, all landing
      fleets).

- n_proj_yrs:

  Number of projection years (required).

## Value

A list with:

- `f_ref_pt`:

  Fishery reference points `[n_regions x n_proj_yrs]`.

- `b_ref_pt`:

  Biological reference points `[n_pop x n_regions x n_proj_yrs]`.

- `virgin_b_ref_pt`:

  Unfished biological reference points
  `[n_pop x n_regions x n_proj_yrs]`.

- `pop_b_ref_pt`:

  Population-level biological reference points
  `[n_pop x n_regions x n_proj_yrs]`.

- `virgin_pop_b_ref_pt`:

  Unfished population-level biological reference points
  `[n_pop x n_regions x n_proj_yrs]`.

- `F_split`:

  Share of each region's F by season and fleet, for the `F_split` of
  [`Do_Population_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md),
  which needs it after a year in which a region was closed
  `[n_regions x n_seas x n_fish_fleets]`.

## See also

Other Closed Loop Simulations:
[`catch_to_F_om()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_to_F_om.md),
[`condition_closed_loop_simulations()`](https://chengmatt.github.io/SPoRC/dev/reference/condition_closed_loop_simulations.md)
