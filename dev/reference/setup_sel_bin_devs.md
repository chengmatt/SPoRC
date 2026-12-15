# Set up selectivity bin deviations for one selectivity type

Helper function that builds the bin deviation parameters, their map and
their process error parameters. A bin named here gets a freely estimated
selectivity value each year in place of the value from the fleet's
functional form.

## Usage

``` r
setup_sel_bin_devs(
  input_list,
  bin_dev_bins,
  pe_model,
  prefix,
  n_fleets,
  bins,
  starting_values = list()
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- bin_dev_bins:

  List with one element per fleet (bins to replace, or `NULL` for none),
  or `NULL` for none.

- pe_model:

  Process error of the bin deviations for each fleet, `"none"`, `"iid"`
  or `"rw"`.

- prefix:

  Selectivity type, `"fish"`, `"ret"` or `"srv"`.

- n_fleets:

  Number of fleets.

- bins:

  Number of age or length bins.

- starting_values:

  List of user starting values (default =
  [`list()`](https://rdrr.io/r/base/list.html)).

## Value

Updated `input_list` with the bin deviation parameters, map and data.
