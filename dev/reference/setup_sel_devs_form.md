# Flag the selectivity parameters whose deviations are additive

Helper function that reads whether each fleet's selectivity deviations
are multiplicative or additive. Additive deviations are only allowed for
iid or random walk deviations on the parameters of a parametric form.

## Usage

``` r
setup_sel_devs_form(x, cont_tv, sel_model, n_fleets, n_bins, what)
```

## Arguments

- x:

  Character vector or list with one element per fleet, each
  `"multiplicative"` or `"additive"` for every parameter, or one of
  those per parameter.

- cont_tv:

  Time variation code of each region and fleet `[n_regions x n_fleets]`.

- sel_model:

  Selectivity forms `[n_regions x n_years x n_fleets]`.

- n_fleets:

  Number of fleets.

- n_bins:

  Length of the deviation parameter dimension.

- what:

  Argument name used in messages.

## Value

Matrix `[n_bins x n_fleets]`, `1` where a parameter's deviation is
additive.
