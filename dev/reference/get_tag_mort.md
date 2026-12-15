# Mortality of tagged fish in one year and season

Returns the fishing and natural mortality at age a tag cohort
experiences in one season. These do not depend on the cohort, so
[`get_tagging_observation_model`](https://chengmatt.github.io/SPoRC/dev/reference/get_tagging_observation_model.md)
and the simulation compute them once per year and season. Only fleets
with tagging data (`use_conv_fish_tagging = 1`) are filled, and the rest
are zero. Tag shedding is not included in `Z_before_shed`, since it
depends on the release cohort.

## Usage

``` r
get_tag_mort(
  y,
  rseas,
  n_pop,
  n_regions,
  n_ages,
  n_sexes,
  n_fish_fleets,
  use_conv_fish_tagging,
  Fmort,
  fish_sel,
  ret_sel,
  dmr,
  natmort,
  seasdur
)
```

## Arguments

- y:

  Year index.

- rseas:

  Season index.

- n_pop, n_regions, n_ages, n_sexes, n_fish_fleets:

  Model dimensions.

- use_conv_fish_tagging:

  Whether each fishery fleet has tagging data (`0` or `1`), of length
  `n_fish_fleets`.

- Fmort:

  Fishing mortality `[n_regions x n_yrs x n_seas x n_fish_fleets]`.

- fish_sel:

  Fishery selectivity
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]`.

- ret_sel:

  Retention, the same dimensions as `fish_sel`.

- dmr:

  Discard mortality rate `[n_regions x n_yrs x n_seas x n_fish_fleets]`.

- natmort:

  Natural mortality at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`.

- seasdur:

  Season durations, as fractions of a year.

## Value

A list with `FAA`, `ret_FAA` and `disc_DAA` (total, retained and dead
discard fishing mortality)
`[n_pop x n_regions x 1 x n_ages x n_sexes x n_fish_fleets]`, and
`Z_before_shed` (total mortality without shedding)
`[n_pop x n_regions x 1 x n_ages x n_sexes]`.
