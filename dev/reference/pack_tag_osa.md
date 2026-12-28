# Pack conventional tag observations for OSA residuals

Packs the tag observations of one likelihood family into one vector for
one-step-ahead residuals:

- `"count"`: Each event gives one count per fleet (with tagging data),
  population pool, region, age pool and sex pool, in `(f, p, r, a, s)`
  order. This matches
  [`get_conv_tag_likelihoods`](https://chengmatt.github.io/SPoRC/dev/reference/get_conv_tag_likelihoods.md),
  which fits each pool separately

- `"comp"`: Each event gives one composition. The release-conditioned
  forms (`2` and `4`) take the recapture cells in `(f, p, a, s, r)`
  order plus a not-recaptured cell, with counts
  `round(prop * n_tags_released)`, and the recapture-conditioned forms
  (`3` and `5`) take the recapture cells alone, with counts
  `round(prop * n_tags_recap)`

Events are in
[`tag_grid`](https://chengmatt.github.io/SPoRC/dev/reference/tag_grid.md)
order.

## Usage

``` r
pack_tag_osa(
  family,
  like_type,
  obs_recap,
  pred_recap,
  tagged_fish,
  conv_tag_release_indicator,
  conv_tag_max_liberty,
  n_conv_tag_cohorts,
  n_yrs,
  n_seas,
  n_regions,
  n_fish_fleets,
  n_pop_pool,
  n_age_pool,
  n_sex_pool,
  pop_pool,
  age_pool,
  sex_pool,
  use_fish_tagging,
  conv_tag_mixing_period,
  addtotag,
  return_labels = FALSE
)
```

## Arguments

- family:

  Likelihood family, `"count"` or `"comp"`.

- like_type:

  Tag likelihood code (`0` to `5`, see
  [`get_conv_tag_likelihoods`](https://chengmatt.github.io/SPoRC/dev/reference/get_conv_tag_likelihoods.md)).

- obs_recap, pred_recap:

  Observed and predicted recaptures (together they say which cells are
  packed).

- tagged_fish:

  Numbers of tagged fish released.

- conv_tag_release_indicator:

  Release region, year and season of each cohort.

- conv_tag_max_liberty:

  Maximum years at liberty evaluated.

- n_conv_tag_cohorts, n_yrs, n_seas, n_regions, n_fish_fleets:

  Model dimensions.

- n_pop_pool, n_age_pool, n_sex_pool:

  Number of population, age and sex pools.

- pop_pool, age_pool, sex_pool:

  Lists of the populations, ages and sexes in each pool.

- use_fish_tagging:

  Whether each fleet has tagging data (`0` or `1`).

- conv_tag_mixing_period:

  Number of seasons at liberty before tags are fit.

- addtotag:

  Small constant added to the recaptures and to the tags released before
  the counts are rounded. Can be `0`.

- return_labels:

  Whether a data frame labeling each element (family, likelihood,
  release and recovery time, fleet, region, pools, `is_tail` and
  `last_in_group`) is also returned, for labeling
  [`TMB::oneStepPredict()`](https://rdrr.io/pkg/TMB/man/oneStepPredict.html)
  residuals afterwards (see
  [`get_osa`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md))
  (default = `FALSE`).

## Value

A list with `vec` (the observations, or `NULL` when there are no
events), `grp_end` (the last index of each composition, empty for
`"count"`), `lengths` (the length of each group) and `labels` (`NULL`
unless `return_labels = TRUE`).

## Details

A cell with no recaptures where the predicted recaptures are exactly
zero is not packed (e.g., an age a tag cohort cannot be yet, or a fleet
that does not fish in a region). Its count is zero for certain, so it
has no residual. A recapture where the predicted recaptures are exactly
zero is packed, and stops with an error when `addtotag` is `0`, as in
[`get_conv_tag_likelihoods`](https://chengmatt.github.io/SPoRC/dev/reference/get_conv_tag_likelihoods.md).
Note that which cells are predicted as zero is read at the values the
model was built at.
