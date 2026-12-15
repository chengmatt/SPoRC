# Penalty on the recruitment series

Normal penalty on log recruitment, separate from any stock-recruitment
penalty. Under a stock-recruitment relationship, the deviations are
residuals about the curve, so this penalizes the recruitment series
itself. Centering on the series' own mean penalizes only its variability
and leaves its level to the rest of the model.

## Usage

``` r
get_rec_level_penalty(Rec, sigma, center = 1, yrs = NULL)
```

## Arguments

- Rec:

  Recruitment `[n_pop x n_regions x n_years]`.

- sigma:

  Standard deviation of the penalty.

- center:

  Center of the penalty (default = `1`). `1` centers on the mean of log
  recruitment and `0` on zero.

- yrs:

  Years penalized (default = `NULL`, all years).

## Value

Negative log likelihood `[n_pop x n_regions x n_years]`, zero outside
`yrs`.
