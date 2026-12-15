# Compute external OSA residuals for one set of compositions

Helper function used within
[`get_osa`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md)
when observed and expected compositions are supplied directly. Computes
one-step-ahead residuals with the `compResidual` package, which must be
installed.

## Usage

``` r
run_external_comp_osa(
  obs,
  exp,
  N = NULL,
  DM_theta = NULL,
  LN_Sigma = NULL,
  fleet,
  index,
  years,
  index_label,
  comp_like
)
```

## Arguments

- obs:

  Observed compositions `[n_years x n_bins]`.

- exp:

  Expected compositions, dimensioned the same as `obs`.

- N:

  Input sample sizes, required for the multinomial and
  Dirichlet-multinomial (default = `NULL`).

- DM_theta:

  Dirichlet-multinomial overdispersion parameter, required for the
  Dirichlet-multinomial (default = `NULL`).

- LN_Sigma:

  Logistic-normal covariance matrix `[n_bins x n_bins]`, required for
  the logistic-normal (default = `NULL`).

- fleet:

  Fleet label.

- index:

  Vector of age or length bins. The last bin is dropped from the
  residuals.

- years:

  Vector of years, one for each row of `obs`.

- index_label:

  Label for the bins, e.g., `"Age"` or `"Length"`.

- comp_like:

  Composition likelihood. Options:

  - `0`: Multinomial

  - `1`: Dirichlet-multinomial

  - `2`, `3`, `4`: Logistic-normal

## Value

A list with `res`, a data frame of residuals with columns `fleet`,
`index_label`, `year`, `index` and `resid`.
