# Season weights for a fishery index reported once a year

A yearly fishery CPUE is the year's catch over the year's effort. With
fishing mortality proportional to effort, this is each season's index
weighted by its fully selected fishing mortality, \\\sum\_\tau F\_\tau
I\_\tau / \sum\_\tau F\_\tau\\. A year with no fishing weights seasons
equally.

## Usage

``` r
get_fish_idx_seas_wt(F_seas)
```

## Arguments

- F_seas:

  Fully selected fishing mortality of one fleet in one region and year,
  one value per season.

## Value

Season weights, summing to one.
