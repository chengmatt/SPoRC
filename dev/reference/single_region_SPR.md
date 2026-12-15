# SPR reference point objective for a single-region model

Computes spawning biomass per recruit, unfished and fished at a trial
fishing mortality \\F_x\\, and returns \\(SPR - SPR_x)^2\\, which is
minimized to find \\F\_{SPR_x}\\. Multiple populations are linked
through stray rates, but there is no movement. Fishing mortality
includes the retained catch and the fraction `dmr` of discards that die.

## Usage

``` r
single_region_SPR(pars, data)
```

## Arguments

- pars:

  Parameter list with `log_F_x`, the trial fishing mortality on the log
  scale.

- data:

  Data list built by
  [`Get_Reference_Points`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md)
  for one region, with the dimensions, season timing (`seasdur`,
  `spawn_seas`, `t_spawn`), fleet F fractions (`F_fract_flt`), female
  selectivity and retention (`fish_sel`, `ret_sel`), discard mortality
  (`dmr`), `natmort`, `WAA`, `MatAA`, `sex_ratio_f`, `rec_seas_prop`,
  the stray inputs (`stray_rate`, `natal_region`, `n_pop_in_region`) and
  the target `SPR_x`.

## Value

\\(SPR - SPR_x)^2\\, which is zero at \\F = F\_{SPR_x}\\.

## See also

[`Get_Reference_Points`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md)
