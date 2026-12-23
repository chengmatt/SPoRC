# One replicate's recruitment deviations, drawn from the fit's penalty

Deviations over the first `n_cond_yrs` years are the fit's. After them,
every deviation the fit penalizes is drawn from the penalty in
[`get_rec_devs_penalty`](https://chengmatt.github.io/SPoRC/dev/reference/get_rec_devs_penalty.md),
which are iid deviations about the bias-corrected mean (or the fit's own
mean under `RecDevs_pen_center = 1`), a random walk from the previous
year, or an AR1 about its bias-corrected mean. Each sd is divided by
\\\sqrt{w}\\, where \\w\\ is the cell's `Wt_Rec`.

## Usage

``` r
rec_devs_past_fit(data, pars, rep, n_cond_yrs, n_yrs, map_RecDevs = NULL)
```

## Arguments

- data:

  Data list from the fitted model, or one replicate's version of it.

- pars:

  Parameter list from the fitted model, or one replicate's version of
  it.

- rep:

  Report list from the fitted model, or one replicate's version of it.

- n_cond_yrs:

  Number of years whose deviations stay at the fit's.

- n_yrs:

  Number of years in the operating model.

- map_RecDevs:

  The fit's map for `ln_RecDevs`, with `NA` for fixed cells (default =
  `NULL`, every cell estimated).

## Value

Log recruitment deviations `[n_pop x n_regions x n_yrs]`.

## Details

Deviations the fit does not penalize keep the fit's value, including
those mapped off, the first years under `dont_pen_recdev_first`, a
random walk's first year under its diffuse start, a zero weight, or a
region with no recruits. Cells sharing a level get one draw, and years
past the fit's deviations are zero, as in the estimation model.
