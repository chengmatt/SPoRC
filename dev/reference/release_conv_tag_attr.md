# Apportion tag releases to population, age and sex

Tag releases recorded at less than full resolution are spread to
`[n_pop x n_ages x n_sexes]` with weights from the release platform,
which are numbers at age under `"population"`, or numbers at age times
fishery or survey selectivity, all at the release region, year and
season. The weights are normalized within the recorded dimensions, so
the totals of `tagged_fish` along each recorded dimension are kept. For
example, with only age recorded, the totals by age are kept and tags are
spread over population and sex. `tagged_fish` is returned unchanged when
all dimensions are recorded (`tag_attr = "p_a_s"`).

## Usage

``` r
release_conv_tag_attr(
  tagged_fish,
  tag_attr,
  tag_release_platform,
  srv_sel,
  fish_sel,
  NAA,
  ty,
  tseas,
  tr,
  n_pop,
  n_ages,
  n_sexes
)
```

## Arguments

- tagged_fish:

  Tag releases of one cohort, with dimensions that are not recorded
  collapsed to index 1.

- tag_attr:

  Which dimensions are recorded at release, built from `"p"`
  (population), `"a"` (age) and `"s"` (sex) joined by underscores, or
  `"none"`. See
  [`Setup_Mod_Tagging`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md).

- tag_release_platform:

  Release platform and fleet, a character vector of length 2. The
  platform is `"population"`, `"fishery"` or `"survey"`, and the fleet
  index is a string (`NA` under `"population"`).

- srv_sel:

  Survey selectivity
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_srv_fleets]`,
  used under `"survey"`.

- fish_sel:

  Fishery selectivity
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]`,
  used under `"fishery"`.

- NAA:

  Numbers at age before movement
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`.

- ty, tseas, tr:

  Release year, season and region indices of the cohort.

- n_pop, n_ages, n_sexes:

  Model dimensions.

## Value

Tag releases `[n_pop x n_ages x n_sexes]`.
