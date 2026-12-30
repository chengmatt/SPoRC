# How a fit shares its recruitment deviations

A closed loop draws recruitment deviations past the fit with
[`draw_sim_rec_devs`](https://chengmatt.github.io/SPoRC/dev/reference/draw_sim_rec_devs.md).
These are the regions and populations that take the same deviation in
the fit.

## Usage

``` r
get_fit_rec_devs_draws(data, pars, rep)
```

## Arguments

- data, pars, rep:

  Data, parameter and report lists from the fit.

## Value

Array `[n_pop x n_regions]`, with the same number for populations and
regions that share a deviation.
