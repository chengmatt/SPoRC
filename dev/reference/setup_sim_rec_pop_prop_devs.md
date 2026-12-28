# Set up deviations of the population recruitment proportions in the operating model

Set up deviations of the population recruitment proportions in the
operating model

## Usage

``` r
setup_sim_rec_pop_prop_devs(
  sim_list,
  rec_pop_prop_model,
  sigma_rec_pop_prop,
  rec_pop_prop_rho,
  rec_pop_prop_devs_input
)
```

## Arguments

- sim_list:

  Simulation list, with `rec_dd` already set.

- rec_pop_prop_model, sigma_rec_pop_prop, rec_pop_prop_rho,
  rec_pop_prop_devs_input:

  As in
  [`Setup_Sim_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md).

## Value

Updated `sim_list`.
