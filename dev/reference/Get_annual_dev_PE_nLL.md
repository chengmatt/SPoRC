# Penalty on annual deviations

Penalty on annual deviations as iid, a random walk or an AR(1) (see
[`get_dev_pe_nLL`](https://chengmatt.github.io/SPoRC/dev/reference/get_dev_pe_nLL.md)).
Used for the deviations from each fleet's block catchability, and for
those of the seasonal and population recruitment proportions. Deviations
taken over by a dsem are not penalized here. The first estimated year of
each region and fleet (set by `map_devs`, e.g., under `q_re_years`) uses
`rw_init_sigma` for a random walk or the stationary sd for an AR(1),
while a later fixed year is passed through at its fixed value.

## Usage

``` r
Get_annual_dev_PE_nLL(
  devs,
  ln_sigma,
  dev_rho,
  dev_model,
  map_devs = NULL,
  rw_init_sigma = NULL
)
```

## Arguments

- devs:

  Deviations `[n_regions x n_yrs x n_fleets]` (required). Processes
  without regions or fleets use those dimensions for their own (e.g.,
  populations and seasons for the seasonal recruitment proportions).

- ln_sigma:

  Deviation sd `[n_regions x n_fleets]`, log scale (required).

- dev_rho:

  AR(1) correlation `[n_regions x n_fleets]`, unconstrained (required).
  Only used for AR(1) fleets.

- dev_model:

  Deviation structure of each fleet, of length `n_fleets` (required).
  Options:

  - `1`: None

  - `2`: iid

  - `3`: Random walk

  - `4`: AR(1)

  - `5`: dsem (penalized by the dsem, not here)

- map_devs:

  Map of `devs`, `NA` where a cell is not penalized (default = `NULL`).

- rw_init_sigma:

  Standard deviation of the first estimated year of a random walk
  (default = `NULL`, which starts the walk at zero with its own sigma).

## Value

Negative log likelihood, summed over regions, years and fleets.
