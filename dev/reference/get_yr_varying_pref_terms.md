# Find preference terms that vary over years

Helper function used by
[`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md).
A dsem on the movement deviations describes the year to year variation
in preference, so a preference covariate that also varies over years
describes that variation a second time, and the formula's part is not
penalized.

## Usage

``` r
get_yr_varying_pref_terms(input_list)
```

## Arguments

- input_list:

  Input list with `$data`, after
  [`Setup_Mod_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md).

## Value

Character vector of the preference design columns that change across
years within a population, region, season, age and sex. Empty when
movement is not CTMC, when the preference formula has no terms, or when
none of its terms vary over years.
