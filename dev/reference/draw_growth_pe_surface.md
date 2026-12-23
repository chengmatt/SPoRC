# Draw a deviation surface from the estimation model's process

The reverse of
[`Get_PE_loglik`](https://chengmatt.github.io/SPoRC/dev/reference/Get_PE_loglik.md).
A shared level is drawn once, at the sd the penalty reads it at. Under
iid, every level is drawn independently, and under a random walk, each
level steps from the year before. The 3D GMRF and separable AR1 draw
each population, region and sex's surface over years and `bins` from the
precision, conditional on the fixed cells. The first `n_cond` years keep
the fit's deviations, and later years are drawn given them.

## Usage

``` r
draw_growth_pe_surface(
  PE_model,
  map,
  pe_pars,
  bins,
  fit_devs = NULL,
  n_cond = 0,
  rw_init_sigma = NULL
)
```

## Arguments

- PE_model:

  Process error code, as in
  [`Get_PE_loglik`](https://chengmatt.github.io/SPoRC/dev/reference/Get_PE_loglik.md).

- map:

  Deviation levels `[n_pop x n_regions x n_yrs x n_bins x n_sexes]`,
  `NA` where fixed.

- pe_pars:

  Process error parameters `[n_pop x n_regions x n_pars x n_sexes]`, the
  half of `growth_pe_pars` the form reads.

- bins:

  Bins the correlated forms run over.

- fit_devs:

  The fit's deviations, dimensioned as `map`, only read in the first
  `n_cond` years (default = `NULL`).

- n_cond:

  Number of leading years that keep the fit's deviations (default = `0`,
  every year drawn).

- rw_init_sigma:

  Sd the estimation model gives a random walk's first year (default =
  `NULL`, the random walk's own sd). When supplied, that year keeps the
  replicate's own value.

## Value

Array dimensioned as `map`. Fixed cells keep the fit's value, or zero
when no fit is given.
