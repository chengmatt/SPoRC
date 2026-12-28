# Seasonal proportions of recruitment averaged over some years

Seasonal proportions of recruitment averaged over some years

## Usage

``` r
avg_rec_seas_prop(rec_seas_prop, yrs)
```

## Arguments

- rec_seas_prop:

  Seasonal proportions `[n_pop x n_yrs x n_seas]`, or `[n_pop x n_seas]`
  when they are the same in every year.

- yrs:

  Years to average over.

## Value

Seasonal proportions `[n_pop x n_seas]`.
