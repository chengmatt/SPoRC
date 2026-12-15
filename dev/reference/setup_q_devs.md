# Set up catchability deviations for a fishery or survey

Helper function used by
[`Setup_Mod_Fishsel_and_Q`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md)
and
[`Setup_Mod_Srvsel_and_Q`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md)
to set up the catchability deviations, their sigma and their
correlation. Deviations cannot be used with analytical catchability or
with more than one catchability block.

## Usage

``` r
setup_q_devs(
  input_list,
  q_model,
  sigma_q_spec,
  q_rho_spec,
  q_rw_init_sigma,
  q_type,
  prefix,
  fleet_field,
  use_field,
  fleet_label,
  starting_values,
  q_re_years = NULL
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`. The catchability blocks
  and index use arrays must already be set.

- q_model:

  Deviation model for each fleet, length `n_fleets`: `"none"`, `"iid"`,
  `"rw"`, `"ar1"` or `"dsem"`. `NULL` gives `"none"` for every fleet.

- sigma_q_spec:

  How the deviation sigma is shared across regions and fleets, see
  [`do_q_devs_mapping`](https://chengmatt.github.io/SPoRC/dev/reference/do_q_devs_mapping.md).

- q_rho_spec:

  How the ar1 correlation is shared across regions and fleets.

- q_rw_init_sigma:

  Standard deviation of the first estimated year of a random walk. `NA`
  starts the random walk at zero, so the block catchability stays the
  level of the series.

- q_type:

  Catchability type for each fleet: `"est"`, `"arith"` or `"geo"`.
  Deviations need `"est"`.

- prefix:

  `"fish"` or `"srv"`.

- fleet_field:

  Name of the fleet count in `$data`.

- use_field:

  Name of the index use array in `$data`.

- fleet_label:

  Label used in messages.

- starting_values:

  Named list of starting values.

- q_re_years:

  Year indices where each fleet's deviations are estimated (default =
  `NULL`, all years), see
  [`do_q_devs_mapping`](https://chengmatt.github.io/SPoRC/dev/reference/do_q_devs_mapping.md).

## Value

Updated `input_list` with the deviation parameters, their mapping and
`<prefix>_q_model` in `$data`.
