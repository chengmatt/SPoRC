# Draw one fleet type's selectivity deviations

Each region and fleet's surface is drawn by
[`draw_growth_pe_surface`](https://chengmatt.github.io/SPoRC/dev/reference/draw_growth_pe_surface.md)
under that cell's process, with region in place of population. A level
shared over regions, sexes, bins or fleets then takes the value drawn at
its first cell, where the penalty reads its sd.

## Usage

``` r
draw_sel_dev_surface(
  PE_codes,
  map,
  pe_pars,
  fit_devs,
  bins,
  n_cond,
  pe_wt = NULL,
  rw_init_sigma = NULL
)
```

## Arguments

- PE_codes:

  Process codes `[n_regions x n_fleets]`, or `[n_fleets]` shared by
  every region.

- map:

  Deviation levels `[n_regions x n_yrs x n_bins x n_sexes x n_fleets]`,
  `NA` where fixed.

- pe_pars:

  Process error parameters `[n_regions x n_pars x n_sexes x n_fleets]`.

- fit_devs:

  The fit's deviations, dimensioned as `map`.

- bins:

  Bins the correlated forms run over.

- n_cond:

  Number of leading years that keep the fit's deviations.

- pe_wt:

  Penalty weight for each fleet (default = `NULL`). A fleet at zero has
  no penalty and keeps the fit's deviations.

- rw_init_sigma:

  Sd the estimation model gives a random walk's first year, by fleet, or
  `NA` for the random walk's own sd (default = `NULL`, `NA` for all).

## Value

Array dimensioned as `map`.
