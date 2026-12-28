# Map catchability deviations, their sigma and their correlation

Deviations are estimated for fleets with a catchability deviation model,
in regions with index observations. Sigma and rho are shared following
their specifications, and are fixed wherever no deviations are
estimated.

## Usage

``` r
do_q_devs_mapping(
  input_list,
  q_model,
  sigma_q_spec,
  q_rho_spec,
  prefix,
  fleet_field,
  use_field,
  q_re_years = NULL
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- q_model:

  Integer vector of deviation model codes, length `n_fleets`.

- sigma_q_spec:

  How the deviation sigma is shared across regions and fleets:
  `"est_all"`, `"est_shared_r"`, `"est_shared_f"`, `"est_shared_r_f"` or
  `"fix"`.

- q_rho_spec:

  How the ar1 correlation is shared, with the same options as
  `sigma_q_spec`.

- prefix:

  `"fish"` or `"srv"`.

- fleet_field:

  Name of the fleet count in `$data`.

- use_field:

  Name of the index use array in `$data`.

- q_re_years:

  List with one element per fleet, giving the year indices where that
  fleet's deviations are estimated, or `NULL` for all years (default =
  `NULL`). Projection years are always estimated. Deviations in years
  left out are fixed at their starting values (zero by default), see
  [`Get_annual_dev_PE_nLL`](https://chengmatt.github.io/SPoRC/dev/reference/Get_annual_dev_PE_nLL.md).

## Value

Updated `input_list` with the deviation, sigma and rho mapping.
