# Set up deviations of the seasonal recruitment proportions

Sets up the yearly deviations on the seasonal proportions of
recruitment, their sigma and their correlation, for seasons after the
first with recruits. Seasons without recruits have no deviations.

## Usage

``` r
setup_rec_seas_prop_devs(
  input_list,
  rec_seas_prop_model,
  rec_seas_prop_devs_spec,
  rec_seas_prop_dev_yrs,
  sigma_rec_seas_prop_spec,
  rec_seas_prop_rho_spec,
  starting_values
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- rec_seas_prop_model, rec_seas_prop_devs_spec, rec_seas_prop_dev_yrs,
  sigma_rec_seas_prop_spec, rec_seas_prop_rho_spec:

  As in
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md).

- starting_values:

  Named list of starting values.

## Value

Updated `input_list`.
