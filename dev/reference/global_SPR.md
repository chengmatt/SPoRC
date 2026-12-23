# SPR reference point objective for a spatial model

Computes spawning biomass per recruit across regions and seasons with
movement, using one trial fishing mortality \\F_x\\ shared across
regions (scaled by each region's fleet F fractions and selectivity), and
returns \\(SPR - SPR_x)^2\\. When `n_pop > 1`, the effective spawning
biomass at each natal region includes strays from the other populations.
The plus group is solved with
[`build_plus_group_T`](https://chengmatt.github.io/SPoRC/dev/reference/build_plus_group_T.md)
and
[`solve_plus_group`](https://chengmatt.github.io/SPoRC/dev/reference/solve_plus_group.md).

## Usage

``` r
global_SPR(pars, data)
```

## Arguments

- pars:

  Parameter list with `log_F_x`, the trial fishing mortality on the log
  scale.

- data:

  Data list built by
  [`Get_Reference_Points`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md),
  with the same inputs as
  [`single_region_SPR`](https://chengmatt.github.io/SPoRC/dev/reference/single_region_SPR.md)
  but by region, plus `Movement`, `Mrate`, `move_timing`, `expm_nsub`,
  `do_recruits_move`, `rec_region_prop` and
  `sgl_seas_spawning_movement`, applied when
  [`spawn_move_on`](https://chengmatt.github.io/SPoRC/dev/reference/spawn_move_on.md)
  is true for the list's `use_spawning_movement`.

## Value

\\(SPR - SPR_x)^2\\, which is zero at \\F = F\_{SPR_x}\\.
