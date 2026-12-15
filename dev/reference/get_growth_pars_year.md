# Growth parameters in one year

Applies the time-varying deviations to the base growth parameters of one
population, region and sex. Under the log link, a parameter in year
\\y\\ is \\P \exp(\delta_y)\\, while under the logit link it is kept
within its bounds: \$\$P_y = lo + (hi -
lo)\\\mathrm{logit}^{-1}\left(\log\frac{P - lo}{hi - P} +
\delta_y\right)\$\$ Random walk deviations are stored as the position of
the walk, so iid and random walk deviations are applied the same way
here (they differ only in their penalty).

## Usage

``` r
get_growth_pars_year(ln_pars, ln_devs, tv_model, tv_link, bounds, y)
```

## Arguments

- ln_pars:

  Base growth parameters, log scale, of length `n_growth_pars` (five for
  von Bertalanffy, six with the Richards coefficient last).

- ln_devs:

  Deviations `[n_yrs x n_growth_pars]`.

- tv_model:

  Time variation of each parameter, of length `n_growth_pars`. Options:

  - `0`: Constant

  - `1`: iid deviations

  - `2`: Random walk

- tv_link:

  Link for the deviations. `0` is the log link, and `1` is the logit
  link within `bounds`.

- bounds:

  Lower and upper bounds `[n_growth_pars x 2]`. Only used under the
  logit link.

- y:

  Year index.

## Value

Growth parameters for the year, natural scale, of length six (`rho = 1`
is added when the base has five parameters).
