# Initialize the age structure for a replicate

Draws (or reads) the initial age deviations and calls
[`Get_Init_NAA`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Init_NAA.md)
for the fished and unfished numbers at age in year 1, season 1. Called
once per replicate at `y = 1` by
[`run_annual_cycle`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md).

## Usage

``` r
generate_initial_age_structure(y, sim, sim_env)
```

## Arguments

- y:

  Year index, which must be `1`.

- sim:

  Replicate index.

- sim_env:

  Simulation environment from
  [`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
  modified in place (`ln_InitDevs`, `NAA` and `NAA0`).

## Value

`invisible(NULL)`. `sim_env` is modified in place.

## Details

Deviations are shared as in the estimation model, with one draw per
population when `n_pop > 1`, or one per region when `n_pop = 1` and
`init_dd = 0`. Across sexes, `InitDevs_sex_spec = "est_shared_s"`
(default) draws one curve for all sexes, while `"est_all"` draws one per
sex. Here, the draw scales `init_devs_z` from
[`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md).
Under `InitDevs_ages` in
[`Setup_Sim_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md),
an age left out is zero and a shared age takes the draw at its first
age. An `ln_InitDevs_input` is used as is, and populations with `R0 = 0`
get zero deviations.
