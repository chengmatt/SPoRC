# Pack observed CAAL data into one vector for OSA residuals

Builds the vector of observations that
[`RTMB::oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
needs for conditional age-at-length data. This follows
[`pack_comp_osa`](https://chengmatt.github.io/SPoRC/dev/reference/pack_comp_osa.md),
with a loop over length bins inside the season loop, so each length bin
is its own group of age bins. Only the multinomial and
Dirichlet-multinomial are handled, since these are the only ones the
CAAL likelihood supports. Counts are formed as for the marginal
compositions:

- Multinomial (`0`): counts = round(prop x ISS x Wt)

- Dirichlet-multinomial (`1`): counts = round(prop x ISS)

The order is year, fleet, season, length bin, then region fastest within
the group, which is the order
[`eval_caal_osa`](https://chengmatt.github.io/SPoRC/dev/reference/eval_caal_osa.md)
reads the vector in.

## Usage

``` r
pack_caal_osa(
  ObsArr,
  ISSArr,
  WtArr,
  UseArr,
  TypeMat,
  LikeTypeVec,
  n_yrs,
  n_seas,
  n_lens,
  n_fleets,
  n_sexes,
  addtocomp,
  return_labels = FALSE,
  BinsArr = NULL
)
```

## Arguments

- ObsArr:

  Observed CAAL
  `[n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x n_fleets]`.

- ISSArr:

  Input sample sizes
  `[n_regions x n_yrs x n_seas x n_lens x n_sexes x n_fleets]`.

- WtArr:

  Multinomial weights, the same dimensions as `ISSArr`.

- UseArr:

  Whether each observation is used
  `[n_regions x n_yrs x n_seas x n_lens x n_fleets]`.

- TypeMat:

  Composition structure `[n_yrs x n_fleets]`.

- LikeTypeVec:

  Likelihood type by fleet.

- n_yrs:

  Number of years.

- n_seas:

  Number of seasons.

- n_lens:

  Number of length bins.

- n_fleets:

  Number of fleets.

- n_sexes:

  Number of sexes.

- addtocomp:

  Small constant added to the proportions before normalizing.

- return_labels:

  Whether a data frame labeling each element (in the same order) is also
  returned, for labeling
  [`TMB::oneStepPredict()`](https://rdrr.io/pkg/TMB/man/oneStepPredict.html)
  residuals afterwards (default = `FALSE`).

- BinsArr:

  Observed age bins each fleet is fit over, as 0 or 1
  `[n_obs_bins x n_fleets]` (default = `NULL`, all bins).

## Value

The vector of observations, or `NULL` when no fleet has CAAL data. Under
`return_labels = TRUE`, a list with `vec` and `labels`.
