# Penalty on catchability deviations

Penalty on the annual deviations from each fleet's block catchability,
as iid, a random walk or an AR(1) (see
[`get_dev_pe_nLL`](https://chengmatt.github.io/SPoRC/dev/reference/get_dev_pe_nLL.md)).
Fleets whose deviations are taken over by a dsem are not penalized here.
The first estimated year of each region and fleet (set by
`map_ln_q_devs`, e.g., under `q_re_years`) uses `q_rw_init_sigma` for a
random walk or the stationary sd for an AR(1), while a later fixed year
is passed through at its fixed value.

## Usage

``` r
Get_q_dev_penalty(
  ln_q_devs,
  ln_sigma_q,
  q_rho,
  q_model,
  map_ln_q_devs = NULL,
  q_rw_init_sigma = NULL
)
```

## Arguments

- ln_q_devs:

  Catchability deviations `[n_regions x n_yrs_total x n_fleets]`, log
  scale (required).

- ln_sigma_q:

  Deviation sd `[n_regions x n_fleets]`, log scale (required).

- q_rho:

  AR(1) correlation `[n_regions x n_fleets]`, unconstrained (required).
  Only used for AR(1) fleets.

- q_model:

  Deviation structure of each fleet, of length `n_fleets` (required).
  Options:

  - `1`: None

  - `2`: iid

  - `3`: Random walk

  - `4`: AR(1)

  - `5`: dsem (penalized by the dsem, not here)

- map_ln_q_devs:

  Map of `ln_q_devs`, `NA` where a cell is not penalized (default =
  `NULL`).

- q_rw_init_sigma:

  Standard deviation of the first estimated year of a random walk
  (default = `NULL`, which starts the walk at zero with its own sigma).

## Value

Negative log likelihood, summed over regions, years and fleets.
