# Build the 3D precision matrix over ages, years and cohorts

Returns the sparse precision matrix \\Q = (I - B)^{T} \Omega^{-1} (I -
B)\\ of a Gaussian Markov random field over ages and years, where \\B\\
holds the partial correlations between neighboring ages, years and
cohorts, and \\\Omega\\ is a diagonal variance matrix.

## Usage

``` r
Get_3d_precision(
  n_ages,
  n_yrs,
  pcorr_age,
  pcorr_year,
  pcorr_cohort,
  ln_var_value,
  Var_Type
)
```

## Arguments

- n_ages:

  Number of ages (or bins).

- n_yrs:

  Number of years.

- pcorr_age:

  Partial correlation between neighboring ages in the same year.

- pcorr_year:

  Partial correlation between neighboring years at the same age.

- pcorr_cohort:

  Partial correlation along the cohort, between cells \\(a-1, y-1)\\ and
  \\(a, y)\\.

- ln_var_value:

  Variance, log scale.

- Var_Type:

  Variance parameterization. Options:

  - `0`: Marginal (stationary) variance, the same variance in every cell
    (slower)

  - `1`: Conditional (non-stationary) variance, where every diagonal
    element of \\\Omega\\ is the variance (faster)

## Value

A sparse precision matrix dimensioned by `n_ages * n_yrs`, used in
[`RTMB::dgmrf`](https://rdrr.io/pkg/RTMB/man/MVgauss.html).
