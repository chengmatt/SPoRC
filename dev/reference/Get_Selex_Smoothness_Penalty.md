# Selectivity smoothness and shape penalty

Penalty on the realized selectivity at bin and year rather than on the
deviations of any one parameterization, so it can be used with any
selectivity form and fleet. All terms are on log selectivity. Each `wt_`
argument is one value for all years or one value per year (years with a
weight of zero are skipped), so a per-year weight of `1 / (2 * sigma^2)`
with `normalize = FALSE` gives a random walk with a year-specific
standard deviation.

## Usage

``` r
Get_Selex_Smoothness_Penalty(
  sel_vals,
  wt_bin_curve = 0,
  wt_bin_diff = 0,
  wt_yr_diff = 0,
  wt_yr_curve = 0,
  wt_dome = 0,
  wt_mean_center = 0,
  normalize = TRUE,
  bin_range = NULL,
  yr_diff_ref = NULL
)
```

## Arguments

- sel_vals:

  Selectivity `[1 x n_yrs x n_bins x n_sexes x 1]`.

- wt_bin_curve:

  Weight on the squared second differences across bins within each year,
  which penalizes jagged curves (default = `0`, off). Needs at least 3
  bins.

- wt_bin_diff:

  Weight on the squared first differences across bins within each year,
  for both increases and decreases (default = `0`, off). Needs at least
  2 bins.

- wt_yr_diff:

  Weight on the squared first differences across years within each bin,
  which penalizes jumps between years (default = `0`, off). Needs at
  least 2 years.

- wt_yr_curve:

  Weight on the squared second differences across years within each bin
  (default = `0`, off). Needs at least 3 years.

- wt_dome:

  Weight on decreases from one bin to the next within each year, which
  discourages (but does not forbid) dome shapes (default = `0`, off).

- wt_mean_center:

  Weight on the squared mean of log selectivity across bins in each
  year, a sum-to-zero constraint (default = `0`, off), for example
  `10000`.

- normalize:

  Whether the bin terms (`wt_bin_curve`, `wt_bin_diff`) are divided by
  the number of bins and the year terms (`wt_yr_diff`, `wt_yr_curve`) by
  the number of years (default = `TRUE`). Either one setting for all
  terms or a named list by term (`"smooth_bin_curve"`,
  `"smooth_bin_diff"`, `"smooth_yr_diff"`, `"smooth_yr_curve"`).

- bin_range:

  First and last bin the penalties act over (default = `NULL`, all
  bins). Either one setting for all terms or a named list by term (as in
  `normalize`, plus `"smooth_dome"` and `"smooth_mean_center"`). For
  example, a shape penalty can be kept to the older ages without
  constraining the ascending limb.

- yr_diff_ref:

  Reference log selectivity for each bin (recycled to `n_bins`) that the
  first year penalized by `wt_yr_diff` is pulled toward (default =
  `NULL`, where the first year is not penalized).

## Value

Log likelihood of the penalty terms (positive scale, negated by the
caller).
