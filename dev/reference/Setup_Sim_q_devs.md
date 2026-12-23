# Set up catchability deviations for the operating model

Sets up process error in annual catchability for each fleet, following
`fish_q_model` and `srv_q_model` in the estimation model. Catchability
in replicate \\i\\ is \\q\_{r,y,f} \exp(\epsilon\_{r,y,f,i})\\, where
\\q\\ is the mean from
[`Setup_Sim_Fishing`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fishing.md)
and
[`Setup_Sim_Survey`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Survey.md).
Conditioning years use the fit's deviations, so a random walk or AR1 in
the projection continues from the fit's last deviation.

## Usage

``` r
Setup_Sim_q_devs(
  sim_list,
  fish_q_model = NULL,
  srv_q_model = NULL,
  sigma_fish_q = 0,
  sigma_srv_q = 0,
  fish_q_rho = 0,
  srv_q_rho = 0,
  fish_q_rw_init_sigma = NULL,
  srv_q_rw_init_sigma = NULL
)
```

## Arguments

- sim_list:

  Simulation list, with `fish_q` and `srv_q` already set.

- fish_q_model:

  Catchability deviation model for each fishery fleet `[n_fish_fleets]`
  (default = `NULL`, `"none"` for all). Options:

  - `"none"`: No deviations

  - `"iid"`: Independent deviations

  - `"rw"`: Random walk

  - `"ar1"`: AR1

  - `"dsem"`: Nothing is drawn here, and the series comes from
    [`Setup_Sim_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_DSEM.md)

- srv_q_model:

  Catchability deviation model for each survey fleet `[n_srv_fleets]`,
  with the options of `fish_q_model` (default = `NULL`, `"none"` for
  all).

- sigma_fish_q:

  Sd of the fishery catchability deviations, log scale
  `[n_regions x n_fish_fleets]` or
  `[n_regions x n_fish_fleets x n_sims]`, or one value for all (default
  = `0`).

- sigma_srv_q:

  Sd of the survey catchability deviations, log scale
  `[n_regions x n_srv_fleets]` or `[n_regions x n_srv_fleets x n_sims]`,
  or one value for all (default = `0`).

- fish_q_rho:

  AR1 correlation of the fishery catchability deviations, natural scale,
  dimensioned as `sigma_fish_q` (default = `0`). Only read under
  `"ar1"`.

- srv_q_rho:

  AR1 correlation of the survey catchability deviations, natural scale,
  dimensioned as `sigma_srv_q` (default = `0`). Only read under `"ar1"`.

- fish_q_rw_init_sigma:

  Sd the estimation model gives the first estimated year of a fishery
  random walk (`fish_q_rw_init_sigma` there) (default = `NULL`). When
  supplied, that year keeps each replicate's own deviation. Under
  `NULL`, it is drawn from zero at the random walk sd.

- srv_q_rw_init_sigma:

  Sd the estimation model gives the first estimated year of a survey
  random walk, as `fish_q_rw_init_sigma` (default = `NULL`).

## Value

Updated `sim_list` with the catchability deviation settings.
