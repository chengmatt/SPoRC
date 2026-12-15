# Set the likelihood and observation error of at-age data

Stores the likelihood and the source of the observation error for each
fleet.

## Usage

``` r
do_at_age_like_setup(
  input_list,
  like_type,
  sigma_form,
  data_source,
  fleet_field,
  pop = FALSE
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- like_type:

  `"lognormal"` or `"normal"`, given once or once per fleet.

- sigma_form:

  `"none"` (estimated parameter only), `"data"` (standard errors only),
  `"est_additive"` or `"est_quadrature"` (both), given once or once per
  fleet.

- data_source:

  Name of the data, e.g., `"CatchAA"`.

- fleet_field:

  `"n_fish_fleets"` or `"n_srv_fleets"`.

- pop:

  Whether the data are population-specific (default = `FALSE`).

## Value

Updated `input_list` with `$data$<data_source>_LikeType` and
`$data$<data_source>_sigma_form`.
