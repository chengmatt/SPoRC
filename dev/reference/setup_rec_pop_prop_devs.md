# Set up deviations of the population recruitment proportions

Sets up the yearly deviations on the proportions of the recruits in each
population, their sigma and their correlation, for populations after the
first.

## Usage

``` r
setup_rec_pop_prop_devs(
  input_list,
  pool_pops,
  RecDevs_spec,
  rec_pop_prop_model,
  rec_pop_prop_dev_pops,
  rec_pop_prop_dev_yrs,
  sigma_rec_pop_prop_spec,
  rec_pop_prop_rho_spec,
  starting_values
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- pool_pops:

  Whether every population is on one stock-recruitment curve.

- RecDevs_spec, rec_pop_prop_model, rec_pop_prop_dev_pops,
  rec_pop_prop_dev_yrs, sigma_rec_pop_prop_spec, rec_pop_prop_rho_spec:

  As in
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md).

- starting_values:

  Named list of starting values.

## Value

Updated `input_list`.
