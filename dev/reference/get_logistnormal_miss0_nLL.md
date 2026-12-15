# Logistic normal negative log likelihood with zeros dropped

Drops the empty bins, renormalizes the observed proportions over the
remaining bins, and evaluates the logistic normal on the composition
(Jacobian of the log ratio included). The variance is \\\sigma^2 /
ISS\\, so years with a larger input sample size are fit more tightly. A
cell with fewer than two positive bins contributes nothing.

## Usage

``` r
get_logistnormal_miss0_nLL(
  obs,
  pred,
  ln_sigma,
  ISS,
  corr_type = 0,
  trans_rho = 0,
  lag_bins = NULL,
  corr_mat = NULL
)
```

## Arguments

- obs:

  Observed proportions in one cell, zeros included.

- pred:

  Predicted proportions (or numbers on any common scale), matching
  `obs`.

- ln_sigma:

  Standard deviation before scaling by the input sample size, log scale.

- ISS:

  Input sample size of the cell.

- corr_type:

  Correlation across bins (default = `0`). Options:

  - `0`: Independent bins

  - `1`: AR(1) across bins

  - `2`: Correlation given by `corr_mat` (used for the bin by sex
    structure)

- trans_rho:

  AR(1) correlation, logit scale, so the correlation is between 0 and 1
  (default = `0`).

- lag_bins:

  Bin number of each element of `obs`, so the AR(1) is spaced by bin
  when a composition is fit over a subset of bins (default = `NULL`,
  spaced by position). Only used when `corr_type = 1`.

- corr_mat:

  Correlation matrix over all bins of `obs`, which is subset here to the
  positive bins (default = `NULL`). Required when `corr_type = 2`.

## Value

Negative log likelihood of the cell (scalar).
