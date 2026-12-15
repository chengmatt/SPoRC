# One replicate's initial age deviations, drawn from the fit's penalty

Each initial age deviation the fit penalizes is drawn from the penalty
in
[`get_init_devs_penalty`](https://chengmatt.github.io/SPoRC/dev/reference/get_init_devs_penalty.md):
about the bias-corrected mean at the year the age was born (no
correction under a random walk), or the fit's own mean under
`InitDevs_pen_center = 1`. The sd is the early recruitment sd (its
stationary value under an AR1) divided by \\\sqrt{w}\\, where \\w\\ is
the cell's `Wt_Init_Rec`. Under `Use_init_sex_pen`, a later sex is drawn
from both penalties, given the first sex's draw.

## Usage

``` r
init_devs_past_fit(data, pars, rep, map_InitDevs = NULL)
```

## Arguments

- data:

  Data list from the fitted model, or one replicate's version of it.

- pars:

  Parameter list from the fitted model, or one replicate's version of
  it.

- rep:

  Report list from the fitted model, or one replicate's version of it.

- map_InitDevs:

  The fit's map for `ln_InitDevs`, with `NA` for fixed cells (default =
  `NULL`, every cell estimated).

## Value

Initial age deviations `[n_pop x n_regions x (n_ages - 1) x n_sexes]`.

## Details

Deviations the fit does not penalize keep the fit's value, which is all
of them under `equil_init_age_strc` `0` or `4` or
`Use_InitDevs_pen = 0`, and cells sharing a level get one draw.
