# Get Francis weights

Computes Francis weights for the fishery and survey age and length
compositions (pooled and population-specific, including discards), and
for conditional age-at-length compositions when `data$do_caal = 1`. Used
inside
[`run_francis`](https://chengmatt.github.io/SPoRC/dev/reference/run_francis.md),
or can be called by users within their own reweighting loop (see
example).

## Usage

``` r
do_francis_reweighting(data, rep, age_labels, len_labels, year_labels)
```

## Arguments

- data:

  Data list from the fitted model, with the observed compositions,
  `Use*` indicators, input sample sizes, weights and composition types.

- rep:

  Report list from the fitted model (e.g.,
  `obj$report(obj$env$last.par.best)`), with the predicted compositions.

- age_labels:

  Vector of age bins, used to compute mean ages. Its length should match
  the age dimension of `data$ObsFishAgeComps`.

- len_labels:

  Vector of length bins, used to compute mean lengths.

- year_labels:

  Vector of model years.

## Value

A named list containing:

- `new_fish_age_wts`, `new_fish_len_wts`, `new_fish_age_discard_wts`,
  `new_fish_len_discard_wts`, `new_srv_age_wts`, `new_srv_len_wts`:

  Francis weights for the pooled compositions, dimensioned the same as
  the matching `Wt_*` arrays in `data`.

- `new_fish_age_pop_wts`, `new_fish_len_pop_wts`,
  `new_fish_age_discard_pop_wts`, `new_fish_len_discard_pop_wts`,
  `new_srv_age_pop_wts`, `new_srv_len_pop_wts`:

  Francis weights for the population-specific compositions, dimensioned
  the same as the matching `Wt_*_pop` arrays. These are `NA` when that
  data source is not used.

- `new_fish_caal_wts`, `new_srv_caal_wts`:

  Francis weights for the conditional age-at-length compositions,
  returned unchanged from `data` when `do_caal` is off.

- `mean_francis`:

  Data frame of observed and expected mean ages and lengths, with
  columns `Region`, `Comp_Year`, `Comp_Seas`, `Sex`, `obs`, `pred`,
  `Fleet`, `Type` and `Pop` (`NA` for pooled compositions).

- `mean_francis_caal`:

  Data frame of observed and expected mean ages for each length bin of
  the conditional age-at-length compositions.

## See also

Other Francis Reweighting:
[`run_francis()`](https://chengmatt.github.io/SPoRC/dev/reference/run_francis.md)

## Examples

``` r
if (FALSE) { # \dontrun{
for(j in 1:5) {
  if(j == 1) {
    data$Wt_FishAgeComps[] <- 1; data$Wt_FishLenComps[] <- 1
    data$Wt_SrvAgeComps[]  <- 1; data$Wt_SrvLenComps[]  <- 1
    data$Wt_FishAgeComps_pop[] <- 0; data$Wt_FishLenComps_pop[] <- 0
    data$Wt_SrvAgeComps_pop[]  <- 0; data$Wt_SrvLenComps_pop[]  <- 0
  } else {
    data$Wt_FishAgeComps[] <- wts$new_fish_age_wts
    data$Wt_FishLenComps[] <- wts$new_fish_len_wts
    data$Wt_SrvAgeComps[]  <- wts$new_srv_age_wts
    data$Wt_SrvLenComps[]  <- wts$new_srv_len_wts
    if(any(data$UseFishAgeComps_pop == 1)) data$Wt_FishAgeComps_pop[] <- wts$new_fish_age_pop_wts
    if(any(data$UseFishLenComps_pop == 1)) data$Wt_FishLenComps_pop[] <- wts$new_fish_len_pop_wts
    if(any(data$UseSrvAgeComps_pop  == 1)) data$Wt_SrvAgeComps_pop[]  <- wts$new_srv_age_pop_wts
    if(any(data$UseSrvLenComps_pop  == 1)) data$Wt_SrvLenComps_pop[]  <- wts$new_srv_len_pop_wts
  }
  obj <- fit_model(data, parameters, mapping, random = NULL,
                   newton_loops = 3, silent = TRUE)
  rep <- obj$report(obj$env$last.par.best)
  wts <- do_francis_reweighting(data = data, rep = rep, age_labels = 2:31,
                                len_labels = seq(41, 99, 2), year_labels = 1960:2024)
}
} # }
```
