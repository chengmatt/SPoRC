# Check that at-age observations can be predicted

Gives an error when an observation is used at an observed age whose
column of the ageing error matrix is all zero, since the prediction
there is always zero.

## Usage

``` r
check_at_age_read(input_list, use, fleet_field, what, pop = FALSE)
```

## Arguments

- input_list:

  Input list with `$data`, after
  [`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md).

- use:

  The use array of the data.

- fleet_field:

  `"n_fish_fleets"` or `"n_srv_fleets"`.

- what:

  Name used in the message.

- pop:

  Whether the data are population-specific (default = `FALSE`).

## Value

`invisible(NULL)`. Called for its error.
