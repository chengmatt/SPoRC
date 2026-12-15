# Get observed and predicted conditional age-at-length proportions

Helper function used within
[`get_caal_fits`](https://chengmatt.github.io/SPoRC/dev/reference/get_caal_fits.md)
and
[`do_francis_reweighting`](https://chengmatt.github.io/SPoRC/dev/reference/do_francis_reweighting.md).
Each year, season and length bin is normalized with
[`Restrc_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Restrc_Comps.md),
with predicted values summed across populations and ageing error
applied, so these are the proportions the likelihood fits.

## Usage

``` r
get_caal_prop(data, rep)
```

## Arguments

- data:

  Data list from the fitted model.

- rep:

  Report list from the fitted model.

## Value

A list with `Obs_Fish_caal`, `Pred_Fish_caal`, `Obs_Srv_caal` and
`Pred_Srv_caal`, each
`[n_regions x n_years x n_seas x n_lens x n_obs_ages x n_sexes x n_fleets]`,
or `NULL` when that fleet type has no conditional age-at-length data.
