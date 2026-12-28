# Get fishing and biological reference points

Computes fishing and biological reference points from a fitted model or
a simulation, for single-region and spatial models, using either SPR or
MSY. MSY reference points follow the stock-recruitment curve the model
was fitted with (Beverton-Holt or Ricker), and are not available for a
model fitted with mean recruitment.

## Usage

``` r
Get_Reference_Points(
  data,
  rep,
  SPR_x = NULL,
  t_spawn = NULL,
  sex_ratio_f = array(0.5, dim = c(data$n_pop, data$n_regions)),
  calc_rec_st_yr = 1,
  rec_age = 1,
  calc_rec_yrs = NULL,
  type,
  what,
  n_avg_yrs = 1,
  local_bh_msy_newton_steps = 6,
  is_discard_fleet = array(0, dim = data$n_fish_fleets)
)
```

## Arguments

- data:

  Data list from the fitted model or simulation.

- rep:

  Report list from the fitted model or simulation, with `Fmort`,
  `fish_sel`, `ret_sel`, `dmr`, `natmort`, `Rec`, `h_trans`, `R0`,
  `rec_region_prop`, `rec_seas_prop`, `Movement` and `stray_rate`.

- SPR_x:

  Target spawning potential ratio, e.g., `0.4` (default = `NULL`).
  Required when `what` is `"SPR"`, `"independent_SPR"` or
  `"global_SPR"`.

- t_spawn:

  Fraction of the spawning season elapsed before spawning (default =
  `NULL`, which uses `data$t_spawn`, or `0` if `data` has none).

- sex_ratio_f:

  Female sex ratio at recruitment `[n_pop x n_regions]` (default =
  `0.5`).

- calc_rec_st_yr:

  First model year (index) of the mean recruitment used to scale the SPR
  biomass reference points (default = `1`). The mean is taken over
  `calc_rec_st_yr:(n_years - rec_age)`.

- rec_age:

  Age at recruitment, used as the number of most recent years left out
  of the mean recruitment (default = `1`).

- calc_rec_yrs:

  Model years (indices, not calendar years) to average recruitment over
  (default = `NULL`). Overrides `calc_rec_st_yr` and `rec_age` when
  supplied, e.g., to include the terminal year or skip years.

- type:

  Spatial structure (required). Options:

  - `"single_region"`: Single-region model, used with `what = "SPR"` or
    `"MSY"`

  - `"multi_region"`: Spatial model, used with
    `what = "independent_SPR"`, `"independent_MSY"`, `"global_SPR"`,
    `"global_MSY"` or `"local_MSY"`

- what:

  Reference point method (required). Options:

  - `"SPR"`: Single-region \\F\_{SPR_x}\\

  - `"MSY"`: Single-region \\F\_{MSY}\\

  - `"independent_SPR"`: \\F\_{SPR_x}\\ for each region on its own, with
    no movement

  - `"independent_MSY"`: \\F\_{MSY}\\ for each region on its own, with
    no movement

  - `"global_SPR"`: One \\F\_{SPR_x}\\ shared across regions, with
    movement

  - `"global_MSY"`: One \\F\_{MSY}\\ shared across regions, with
    movement and density dependence over all regions (single population
    models only)

  - `"local_MSY"`: Region-specific \\F\_{MSY}\\ values that jointly
    maximize total yield, with movement and density dependence within
    each region

  The names `"BH_MSY"`, `"independent_BH_MSY"`, `"global_BH_MSY"` and
  `"local_BH_MSY"` are deprecated, but are accepted with a warning.

- n_avg_yrs:

  Number of terminal years that selectivity, natural mortality,
  weight-at-age, maturity, stray rates and movement are averaged over
  (default = `1`).

- local_bh_msy_newton_steps:

  Number of Newton steps used to solve equilibrium recruitment by origin
  region under `what = "local_MSY"`, and by population under `"MSY"` and
  `"independent_MSY"` (default = `6`). Increase this if a convergence
  warning is given.

- is_discard_fleet:

  Indicator for fleets whose catch is left out of the yield
  `[n_fish_fleets]` (default = `0` for all fleets). A discard fleet
  (`1`) still adds to fishing mortality. Only used by the MSY methods,
  and at least one fleet must be `0`.

## Value

A list containing:

- `f_ref_pt`:

  Fishing mortality reference point `[n_regions]`, the same value in
  every region under the global methods.

- `b_ref_pt`:

  Spawning biomass at the reference point `[n_pop x n_regions]`.

- `virgin_b_ref_pt`:

  Unfished spawning biomass `[n_pop x n_regions]`.

- `pop_b_ref_pt`:

  Spawning biomass at the reference point for each population, including
  strays from the other populations `[n_pop x n_regions]`.

- `virgin_pop_b_ref_pt`:

  Unfished counterpart of `pop_b_ref_pt`.

- `mean_rec`:

  Mean recruitment over the averaged years `[n_pop x n_regions]`.

- `F_split`:

  Share of each region's F by season and fleet in the last year the
  region was fished `[n_regions x n_seas x n_fish_fleets]`.

- `obj`:

  Optimized reference point model (see
  [`optim_ref_pts`](https://chengmatt.github.io/SPoRC/dev/reference/optim_ref_pts.md)),
  or a list of these by region under the independent methods.

Under the SPR methods, the biomass reference points are spawning biomass
per recruit multiplied by `mean_rec`, while under the MSY methods they
are multiplied by equilibrium recruitment on the fitted curve, fished or
unfished.

## Details

The curve keeps the unfished spawning biomass per recruit that steepness
and `R0` were estimated with, which is that of `SR_ref_yr` in
[`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md).
Weight, maturity, natural mortality and movement of the last `n_avg_yrs`
years only move the stock along the curve, fished or not (Miller and
Brooks 2021).

MSY is the landed catch of every sex, weighed with each fishery fleet's
weight-at-age (`WAA_fish`, or `WAA` where `data` has none). Spawning
biomass is that of females at spawning weights.

F is split among seasons and fleets as in the terminal year, or in the
last year a region was fished (as is discard mortality). A region that
was never fished is left unfished by `"global_SPR"` and `"global_MSY"`,
with an F reference point of zero, and stops the other methods. Where
yield still rises with F at `100`, or the SPR target is not reached by
then, F is set to `100` with a warning.

## References

Miller TJ, Brooks EN (2021). Steepness is a slippery slope. Fish and
Fisheries 22, 634-645.

## See also

Other Reference Points and Projections:
[`Do_Population_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md),
[`Get_Reference_Point_Uncertainty()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Point_Uncertainty.md),
[`Setup_Mod_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Projection.md),
[`catch_cap()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_cap.md),
[`catch_stability()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_stability.md),
[`get_key_quants()`](https://chengmatt.github.io/SPoRC/dev/reference/get_key_quants.md),
[`hcr_threshold()`](https://chengmatt.github.io/SPoRC/dev/reference/hcr_threshold.md)
