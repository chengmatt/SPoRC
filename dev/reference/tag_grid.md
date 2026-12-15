# List the conventional tag recovery events that are fit

Lists every `(tc, ry, rseas)` recovery event that the likelihood fits,
skipping the same events as the fitting loop (the release season and the
mixing period).

## Usage

``` r
tag_grid(
  n_conv_tag_cohorts,
  conv_tag_release_indicator,
  conv_tag_max_liberty,
  n_yrs,
  n_seas,
  conv_tag_mixing_period
)
```

## Arguments

- n_conv_tag_cohorts:

  Number of conventional tag cohorts.

- conv_tag_release_indicator:

  Release region, year and season of each cohort.

- conv_tag_max_liberty:

  Maximum years at liberty evaluated.

- n_yrs:

  Number of years.

- n_seas:

  Number of seasons.

- conv_tag_mixing_period:

  Number of seasons at liberty before tags are fit.

## Value

A `data.frame` with columns `tc`, `ry`, `rseas`, `tr`, `ty` and `tseas`,
one row per event in the order the fitting loop visits them (empty if
there are none).
