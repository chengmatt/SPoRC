# Stock-recruitment penalty under mean recruitment

Under `rec_model = "mean_rec"`, recruitment is \\R_y = \exp(\mu +
\varepsilon_y)\\, and a stock-recruitment curve enters only as a normal
penalty on the log residual \\\log R_y - \log \widehat{R}\_y\\. The
residual is a derived quantity and the recruitment deviations remain
free, so a weakly determined stock-recruitment relationship informs the
recruitment series rather than dictating it (as in several AFSC models).

## Usage

``` r
get_sr_penalty(Rec, SR_pred, sigma, yrs = NULL, rec_dev_id = NULL)
```

## Arguments

- Rec:

  Recruitment `[n_pop x n_regions x n_years]`.

- SR_pred:

  Recruitment predicted by the stock-recruitment curve
  `[n_pop x n_regions x n_years]`.

- sigma:

  Standard deviation of the residual.

- yrs:

  Years penalized (default = `NULL`, all years).

- rec_dev_id:

  Which recruitment deviation each population, region and year has (see
  `rec_dev_year_weights`), so a shared deviation is penalized once
  (default = `NULL`, none are shared).

## Value

Negative log likelihood `[n_pop x n_regions x n_years]`, zero outside
`yrs`.
