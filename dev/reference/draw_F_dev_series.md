# Draw an F deviation series from the estimation model's process

The reverse of
[`Get_Fdev_PE_loglik`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Fdev_PE_loglik.md)
for one region, season and fleet. Only estimated years are drawn, and a
gap between them is bridged over the years elapsed. A random walk's
first year keeps the replicate's own value, since the estimation model
gives it a diffuse \\N(0, 5)\\, while an AR1 starts at its stationary
sd.

## Usage

``` r
draw_F_dev_series(devs, is_est, PE_model, sigma, rho, n_cond)
```

## Arguments

- devs:

  The fit's deviations over years.

- is_est:

  Whether each year's deviation is estimated.

- PE_model:

  Process: `1` iid, `2` random walk, `3` AR1.

- sigma:

  Process sd.

- rho:

  AR1 correlation, natural scale.

- n_cond:

  Number of leading years that keep the fit's deviations.

## Value

`devs` with the estimated years after `n_cond` drawn.
