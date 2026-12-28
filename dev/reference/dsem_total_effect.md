# Get the total effect of each dsem series on the others

Gives the change in every series of a fitted dsem, year by year, after
one series is raised by one unit. The total effect includes the indirect
paths through other series and the autoregressive paths, so it shows how
large a response is and when it arrives. This is the same calculation as
`total_effect` in the `dsem` package (Thorson et al. 2024), with
standard errors added.

## Usage

``` r
dsem_total_effect(x, n_lags = 4, type = "pulse", sd_rep = NULL)
```

## Arguments

- x:

  Model fitted with a dsem
  ([`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)
  then
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md))
  (required).

- n_lags:

  Number of years to follow the change for, where the first is the year
  of the change (default = `4`, lags 0 to 3).

- type:

  Kind of change (default = `"pulse"`). Options:

  - `"pulse"`: One unit is added in the first year only

  - `"press"`: One unit is added in the first year and every year after.
    A series with an autoregressive path builds up past one unit, toward
    \\1 / (1 - \rho)\\

  The long-term effect of a press is its value at a large `n_lags`, once
  it has stopped changing. A random walk never settles.

- sd_rep:

  `RTMB::sdreport` of the fitted model, used for the standard errors
  (default = `NULL`). Taken from `x$sd_rep` when the fit has one.

## Value

Data frame with one row per lag and pair of series:

- `lag`:

  Years since the change started

- `to`, `from`:

  Series that responds, and the series that was changed

- `total_effect`:

  Change in `to` through every path

- `direct_effect`:

  Change in `to` through the arrow from `from` alone

- `total_effect_se`:

  Standard error of the total effect, `NA` without an `sdreport`

## Details

With the path coefficients at lag \\L\\ in the matrix \\B_L\\ (rows are
the series an arrow points to), and \\d_l\\ the matrix of units added at
lag \\l\\, the total effects are \$\$T_l = (I - B_0)^{-1} \left(d_l +
\sum\_{L \ge 1} B_L T\_{l-L}\right)\$\$ Standard errors use the delta
method on the covariance of `dsem_beta`.

Effects are on the scale of the dsem grid. A recruitment, growth or
catchability series is a deviation on the log scale, and a covariate
with a log or logit link is on its link scale. A covariate that was not
standardized gives the effect of one of its own units.

## References

Thorson, J. T., Andrews, A. G., Essington, T. E., and Large, S. I. 2024.
Dynamic structural equation models synthesize ecosystem dynamics
constrained by ecological mechanisms. Methods in Ecology and Evolution,
15: 744-755.
[doi:10.1111/2041-210X.14289](https://doi.org/10.1111/2041-210X.14289)

Thorson, J. T. dsem: Dynamic structural equation models. R package.
<https://james-thorson-noaa.github.io/dsem/>

Champagnat, J., Monnahan, C. C., Sullivan, J. Y., Thorson, J. T.,
Shotwell, S. K., Rogers, L., and Punt, A. E. 2026. Causal models as a
scientific framework for next-generation ecosystem and climate-linked
stock assessments. Fish and Fisheries, 27: 942-959.

## See also

[`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md),
[`plot_dsem_dag`](https://chengmatt.github.io/SPoRC/dev/reference/plot_dsem_dag.md)

## Examples

``` r
if (FALSE) { # \dontrun{
  # change in recruitment over ten years after a one year change in the covariate
  pulse <- dsem_total_effect(fit, n_lags = 10, type = "pulse")
  pulse[pulse$from == "env" & pulse$to == "rec", ]
} # }
```
