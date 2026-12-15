# Recruitment bias ramp by year

Returns the bias correction factor \\b_t\\ for each estimated
recruitment deviation, where the penalty is centered on \\-b_t
\sigma_R^2 / 2\\. With no ramp, \\b_t = 1\\ in every year.

## Usage

``` r
get_rec_bias_ramp(
  do_rec_bias_ramp,
  bias_year,
  n_est_rec_devs,
  max_bias_ramp_fct = 1
)
```

## Arguments

- do_rec_bias_ramp:

  Whether the ramp is used, `0` (no) or `1` (yes).

- bias_year:

  The four breakpoints of the ramp, as indices of the recruitment
  deviations.

- n_est_rec_devs:

  Number of estimated recruitment deviations.

- max_bias_ramp_fct:

  Maximum bias correction, reached between the second and third
  breakpoints (default = `1`).

## Value

Numeric vector of length `n_est_rec_devs`.
