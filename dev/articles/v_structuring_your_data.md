# Structuring Your Data for SPoRC

[`vignette("a_model_dimensions")`](https://chengmatt.github.io/SPoRC/dev/articles/a_model_dimensions.md)
lists every element of `input_list$data`, along with its dimensions and
what it means. However, turning raw observations into arrays with those
exact dimensions (and in that exact order) is generally where most of
the practical difficulty lies. In this vignette, we will demonstrate how
these arrays can be built from raw data with a worked example.

## The core convention

Every array supplied to the `Setup_Mod_` functions is built from the
same set of dimensions, always in the same relative order, where only
the dimensions relevant to that quantity are included:

    population < region < year < season < age or length < sex < fleet

For example, a fishery abundance/biomass index is dimensioned by
`[region, year, season, fleet]`, with no population, age, or sex
dimension, while a fishery age composition is dimensioned by
`[region, year, season, age, sex, fleet]`, and a population-specific
weight-at-age by `[population, region, year, season, age, sex]`. The
exact dimensions for a given argument are documented in the help page of
each `Setup_Mod_` function and in
[`vignette("a_model_dimensions")`](https://chengmatt.github.io/SPoRC/dev/articles/a_model_dimensions.md)
but the relative pattern does not really change. Some potential issues
that might arise include:

1.  Array positions are indices, not literal values. Index `i` along the
    age dimension refers to `ages[i]` from your
    [`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md)
    call, not age `i` (e.g., if `ages <- 2:20`, the first index along
    that dimension is age 2). The same applies to `years` and `lens`.
2.  Sex order is fixed. When `n_sexes == 2`, index 1 is always female
    and index 2 is always male.
3.  Every `Obs` array has a paired `Use` indicator array, which takes
    values of 0 (don’t fit) or 1 (fit) for each region, year, season,
    and fleet partition. A partition with `Obs == 0` because there are
    no data there still needs `Use == 0`, or the model will interpret it
    as an observed zero.

## Worked example: fishery catch and age composition

Suppose there are two raw data files: a time series of annual catch, and
a table of fishery age composition counts. First, let us define the
model dimensions (normally the output of
[`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md),
shown here as plain vectors for clarity):

``` r

years <- 2016:2020
ages  <- 2:6
n_regions <- 1
n_seas <- 1
n_sexes <- 1
n_fish_fleets <- 1
```

### Catch

``` r

raw_catch <- data.frame(
  year = 2016:2020,
  fleet = 1,
  catch_mt = c(120, 135, 98, 150, 142)
)
raw_catch
```

`ObsCatch` is dimensioned by
`[n_regions, n_years, n_seas, n_fish_fleets]`. Here, we build an empty
array of that shape, and then place each raw observation using
[`match()`](https://rdrr.io/r/base/match.html) against the dimension
vectors rather than the raw year value itself:

``` r

ObsCatch <- array(0, dim = c(n_regions, length(years), n_seas, n_fish_fleets))

for (i in seq_len(nrow(raw_catch))) {
  yr_idx <- match(raw_catch$year[i], years)
  ObsCatch[1, yr_idx, 1, raw_catch$fleet[i]] <- raw_catch$catch_mt[i]
}

ObsCatch[1, , 1, 1]
```

`UseCatch` has the same dimensions as `ObsCatch`, and indicates which
partitions have data:

``` r

UseCatch <- array(0, dim = dim(ObsCatch))
UseCatch[ObsCatch > 0] <- 1
```

### Age composition

Composition data have an additional age dimension, so the array is now
dimensioned by
`[n_regions, n_years, n_seas, n_ages, n_sexes, n_fish_fleets]`:

``` r

raw_agecomp <- expand.grid(year = years, age = ages)
set.seed(1)
raw_agecomp$count <- rpois(nrow(raw_agecomp), lambda = 20)
head(raw_agecomp)
```

``` r

ObsFishAgeComps <- array(
  0,
  dim = c(n_regions, length(years), n_seas, length(ages), n_sexes, n_fish_fleets)
)

for (i in seq_len(nrow(raw_agecomp))) {
  yr_idx  <- match(raw_agecomp$year[i], years)
  age_idx <- match(raw_agecomp$age[i], ages)
  ObsFishAgeComps[1, yr_idx, 1, age_idx, 1, 1] <- raw_agecomp$count[i]
}

ObsFishAgeComps[1, 1, 1, , 1, 1] # full age vector for the first modeled year
```

Note that `UseFishAgeComps` is only dimensioned by
`[n_regions, n_years, n_seas, n_fish_fleets]`, since it indicates
whether a whole region, year, season, and fleet partition is fit to,
rather than individual ages:

``` r

UseFishAgeComps <- array(0, dim = c(n_regions, length(years), n_seas, n_fish_fleets))
UseFishAgeComps[1, , 1, 1] <- 1
```

## Age-disaggregated observations

Catch, discards, or an index can also be fit to at age, instead of as an
aggregate quantity with an accompanying composition. These arrays have
an age and a sex dimension before the fleet dimension, as shown in the
table below. Here, the ages are the observed ages (the columns of the
ageing error matrix), which are the model ages unless `AgeingError` maps
them onto fewer ages. The sex dimension is always included, regardless
of whether the fleet reports by sex, and a data source summed across
sexes has its observation in sex index 1.

| Array | Dimensions |
|----|----|
| `ObsCatchAA`, `UseCatchAA` | `n_regions × n_years × n_seas × n_obs_ages × n_sexes × n_fish_fleets` |
| `ObsDiscardAA`, `UseDiscardAA` | same |
| `ObsSrvIdxAA`, `UseSrvIdxAA` | `n_regions × n_years × n_seas × n_obs_ages × n_sexes × n_srv_fleets` |
| any of the above with `_pop` | as above, with `n_pop` in front |

Filling these arrays follows the same
[`match()`](https://rdrr.io/r/base/match.html) approach as the
aggregated arrays, with an additional index for age:

``` r

raw_caa <- expand.grid(year = years, age = ages)
raw_caa$fleet <- 1
raw_caa$catch <- rpois(nrow(raw_caa), lambda = 8)

ObsCatchAA <- array(0, dim = c(n_regions, length(years), n_seas, length(ages), n_sexes, n_fish_fleets))
UseCatchAA <- array(0, dim = dim(ObsCatchAA))

for(i in seq_len(nrow(raw_caa))) {
  y <- match(raw_caa$year[i], years)
  a <- match(raw_caa$age[i], ages)
  ObsCatchAA[1, y, 1, a, 1, raw_caa$fleet[i]] <- raw_caa$catch[i] # summed over sexes, so sex slot one
  UseCatchAA[1, y, 1, a, 1, raw_caa$fleet[i]] <- 1
} # end i loop
```

Note that a fleet fits to either the aggregated data source or the
at-age data source, but never both, and supplying both results in an
error (since they represent the same information). Additionally, an age
that a fleet never observes should be left at `UseCatchAA == 0` rather
than given an observation of zero, since a structurally absent age is
not a zero catch.

## Structuring tagging data

Conventional tagging data are the most involved input in `SPoRC`.
Releases are organized into cohorts, recaptures are tracked by time at
liberty rather than by calendar year, and whether the population, age,
or sex of a release is known depends on how the tagging program was run.
However, the same approach from above still applies, just across more
dimensions.

### Release cohorts

Each release event (cohort) is a row of `conv_tag_release_indicator`,
which is an integer matrix with columns for region, year, and season. As
with the arrays above, region and year are indices rather than literal
values (i.e., the first year is entered as `1`, which refers to
`years[1]`, rather than as the calendar year 2016).

``` r

n_pop <- 1
n_regions <- 2 # the tagging example needs a second region for a tag to move into

conv_tag_release_indicator <- matrix(
  c(1, 1, 1,   # region 1, year index 1, season 1
    2, 2, 1),  # region 2, year index 2, season 1
  ncol = 3, byrow = TRUE,
  dimnames = list(NULL, c("region", "year", "season"))
)
n_conv_tag_cohorts <- nrow(conv_tag_release_indicator)
```

The number of fish released in each cohort is supplied in
`conv_tagged_fish`, which is dimensioned by
`[n_conv_tag_cohorts, n_pop, n_ages, n_sexes]`. Whether the population,
age, and sex dimensions are used depends on `conv_fish_tag_attr`, which
specifies which of these attributes were recorded at the time of
tagging. If a tagging program does not record age or sex at release
(`conv_fish_tag_attr = "none"`), all fish released in a cohort are
pooled into index 1 of the population, age, and sex dimensions, and the
remaining indices are left at zero:

``` r

conv_tagged_fish <- array(0, dim = c(n_conv_tag_cohorts, n_pop, length(ages), n_sexes))
conv_tagged_fish[1, 1, 1, 1] <- 50 # 50 fish released in cohort 1
conv_tagged_fish[2, 1, 1, 1] <- 30 # 30 fish released in cohort 2
```

If age and sex are recorded at release, `conv_fish_tag_attr` should
include `"a"` and/or `"s"`, and each cohort’s releases are filled into
their age and sex indices directly instead of being pooled into index 1.
Note that region and fleet are always retained regardless of
`conv_fish_tag_attr` (only population, age, and sex are optional).

### Recaptures

Recaptures are supplied in `obs_conv_tag_fish_recap`, which is
dimensioned by
`[conv_tag_max_liberty, n_seas, n_conv_tag_cohorts, n_pop, n_regions, n_ages, n_sexes, n_fish_fleets]`.
The first dimension is time at liberty (periods since release), where a
fish recaptured one period after release goes in index 1, two periods
after release in index 2, and so on, up to `conv_tag_max_liberty`.
Recaptures beyond that horizon are ignored / not included in the array.

Given raw recapture records (cohort, periods at liberty, recapture
region, and number of fish):

``` r

conv_tag_max_liberty <- 3

raw_recaps <- data.frame(
  cohort       = c(1, 1, 1, 2, 2),
  liberty      = c(1, 2, 3, 1, 2),
  recap_region = c(1, 1, 2, 2, 2),
  count        = c(5, 3, 1, 4, 2)
)
```

the array is built in the same way, indexing directly by cohort and
liberty (both are already indices) and by recapture region, while age,
sex, and fleet are pooled into index 1, since
`conv_fish_tag_attr = "none"` and there is only one fishery fleet in
this example:

``` r

obs_conv_tag_fish_recap <- array(
  0,
  dim = c(conv_tag_max_liberty, n_seas, n_conv_tag_cohorts, n_pop, n_regions, length(ages), n_sexes, n_fish_fleets)
)

for (i in seq_len(nrow(raw_recaps))) {
  obs_conv_tag_fish_recap[
    raw_recaps$liberty[i], 1, raw_recaps$cohort[i], 1,
    raw_recaps$recap_region[i], 1, 1, 1
  ] <- raw_recaps$count[i]
}
```

Note that a cohort released in one region can be recaptured in a
different region, and the movement between release and recapture regions
is the information that tagging data provide for estimating movement.
Thus, if tagging data are primarily used to inform movement, the
recapture region dimension should be checked carefully.

## Common pitfalls

- Wrong dimension order. Swapping the year and age dimensions, for
  example, does not throw an error on its own, since R will assign
  values into a differently shaped array as long as the total number of
  elements is compatible, which silently produces incorrect inputs.
  Thus, [`dim()`](https://rdrr.io/r/base/dim.html) should be checked
  against the documented order after building each array.
- Indexing by value instead of position, which is the most common way to
  build an incompatible array. `ObsFishAgeComps[1, 2020, ...]` will
  either throw an error (if `2020` is out of range for that dimension)
  or silently write to the wrong index. We would recommend using
  `match(2020, years)` instead.
- `Use` not matching `Obs`. Building `Use` from `Obs > 0` (as above) is
  only reasonable when a true zero observation cannot occur in your
  data. Otherwise, `Use` should be set explicitly from the partitions
  that were actually sampled.
- Sex order reversed. A reversed sex dimension does not throw an error,
  but results in a model where sex-specific parameters are swapped.
- `ages`, `lens`, or `years` not sorted or not matching
  [`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md)
  exactly. Every index is defined relative to these vectors, so they
  need to be the same vectors (order and values) supplied to
  [`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).
- Recaptures placed past `conv_tag_max_liberty`. These are silently
  dropped from the likelihood, so `conv_tag_max_liberty` should be set
  generously relative to your tag return data rather than trimmed to a
  typical case.
- `conv_fish_tag_attr` inconsistent with how the array is filled. If
  `conv_fish_tag_attr = "none"` for a given dimension but counts are
  still spread across more than index 1 of that dimension, `SPoRC` has
  no way to know those extra indices are meaningful, so releases should
  be pooled into index 1 for any dimension that is not recorded.

## Validating before you fit

Each `Setup_Mod_` function checks the dimensions of the arrays it is
supplied, and stops with a specific message (e.g., “ObsFishAgeComps is
not the correct dimension. Should be n_regions, n_years, n_seas, …”)
rather than letting an incorrectly shaped array lead to a cryptic RTMB
error.

## See also

- [`vignette("a_model_dimensions")`](https://chengmatt.github.io/SPoRC/dev/articles/a_model_dimensions.md):
  the full reference for every `input_list$data` element.
- [`vignette("o_get_started")`](https://chengmatt.github.io/SPoRC/dev/articles/o_get_started.md):
  an example that passes already-structured data through each of the
  `Setup_Mod_` functions.
- [`vignette("j_starting_mapping")`](https://chengmatt.github.io/SPoRC/dev/articles/j_starting_mapping.md):
  the `"fix"`/`"est_shared"`/`"est_all"` specifications used for tagging
  mortality, shedding, and reporting rate parameters, among others.
- [`vignette("architecture")`](https://chengmatt.github.io/SPoRC/dev/articles/architecture.md):
  how the `Setup_Mod_` functions are organized, for anyone extending
  them to a new data source.
