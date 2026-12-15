# Set up the simulation environment

Constructs a new environment holding every object in `sim_list`, along
with the SPoRC functions
[`run_annual_cycle`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md)
uses, so the annual cycle can update the simulation arrays in place.

## Usage

``` r
Setup_sim_env(sim_list)
```

## Arguments

- sim_list:

  Simulation list from the `Setup_Sim_*` functions.

## Value

A new environment with every element of `sim_list` and the simulation
functions. It also holds the standard normals each replicate's process
error is scaled from, drawn here unless `sim_list` supplies them:

- `rec_devs_z`:

  `[n_pop x n_regions x n_yrs x n_sims]`

- `init_devs_z`:

  `[n_pop x n_regions x (n_ages - 1) x n_sexes x n_sims]`, when no
  `ln_InitDevs_input` is supplied

- `naa_z`:

  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_sims]`,
  under state-space numbers at age

- `fish_q_z`, `srv_q_z`:

  Dimensioned as `fish_q` and `srv_q`, when a fleet has iid, random walk
  or AR1 catchability deviations

## See also

Other Simulation Setup:
[`Setup_Sim_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Biologicals.md),
[`Setup_Sim_Containers()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Containers.md),
[`Setup_Sim_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md),
[`Setup_Sim_Fishing()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fishing.md),
[`Setup_Sim_Fleet_Devs()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fleet_Devs.md),
[`Setup_Sim_NAA_state()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_NAA_state.md),
[`Setup_Sim_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md),
[`Setup_Sim_Survey()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Survey.md),
[`Setup_Sim_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Tagging.md),
[`Simulate_Pop_Static()`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md),
[`run_annual_cycle()`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md),
[`simulation_data_to_SPoRC()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_data_to_SPoRC.md),
[`simulation_self_test()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md)

## Examples

``` r
if (FALSE) { # \dontrun{
sim_env <- Setup_sim_env(sim_list)
} # }
```
