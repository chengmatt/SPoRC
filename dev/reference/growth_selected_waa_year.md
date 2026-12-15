# Selectivity-weighted weight at age for one year

A length-selective gear does not catch fish evenly within an age, so the
mean weight of its catch is the weight averaged over the fleet's key
weighted by selectivity, rather than the population mean weight. Applied
to fishery and survey fleets with `waa_selected = 1`.

## Usage

``` r
growth_selected_waa_year(
  WAA_fleet,
  SizeAgeTrans_fleet,
  sel_l,
  wt_len_pars,
  len_mid,
  waa_selected,
  y,
  n_pop,
  n_regions,
  n_seas,
  n_sexes
)
```

## Arguments

- WAA_fleet:

  Weight at age of the fleet type
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fleets]`.

- SizeAgeTrans_fleet:

  Age-length key of each fleet
  `[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x n_fleets]`.

- sel_l:

  Selectivity at length
  `[n_regions x n_yrs x n_lens x n_sexes x n_fleets]`.

- wt_len_pars:

  Weight-length parameters `[n_pop x n_regions x n_sexes x 2]`.

- len_mid:

  Length bin midpoints, where the weight-length relationship is
  evaluated.

- waa_selected:

  Whether each fleet uses selectivity-weighted weight at age (`0` or
  `1`), of length `n_fleets`.

- y:

  Year index.

- n_pop, n_regions, n_seas, n_sexes:

  Model dimensions.

## Value

`WAA_fleet` with year `y` updated for fleets with `waa_selected = 1`.
