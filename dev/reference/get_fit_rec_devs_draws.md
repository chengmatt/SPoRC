# How a fit shares and centers its recruitment deviations

A closed loop draws recruitment deviations past the fit with
[`draw_sim_rec_devs`](https://chengmatt.github.io/SPoRC/dev/reference/draw_sim_rec_devs.md).
These are the regions and populations that take the same deviation in
the fit, and the mean its penalty is centered on under
`RecDevs_pen_center = "own_mean"`.

## Usage

``` r
get_fit_rec_devs_draws(data, pars, rep)
```

## Arguments

- data, pars, rep:

  Data, parameter and report lists from the fit.

## Value

A list with `cell` `[n_pop x n_regions]`, which is the same number for
populations and regions that share a deviation, and `center`
`[n_pop x n_regions]`, the mean of the deviations, or `NULL` when the
penalty is centered on the bias-corrected mean.
