# Run convergence checks on a fitted SPoRC model

Checks that the joint negative log likelihood is finite, that the
largest absolute gradient is below `gradient_tol`, that the Hessian is
positive definite, and that the standard errors and pairwise
correlations of the fixed effects are finite and below `se_tol` and
`corr_tol`. A message names the parameter (or parameter pair) behind
each failed check.

## Usage

``` r
post_optim_sanity_checks(
  sd_rep,
  rep,
  gradient_tol = 0.001,
  se_tol = 100,
  corr_tol = 0.99
)
```

## Arguments

- sd_rep:

  Output of `RTMB::sdreport` for the fitted model.

- rep:

  Report list from the fitted model, which must contain `$jnLL`.

- gradient_tol:

  Largest absolute gradient allowed for any fixed effect (default =
  `1e-3`).

- se_tol:

  Largest standard error allowed for any fixed effect (default = `100`).

- corr_tol:

  Largest absolute correlation allowed between any two fixed effects
  (default = `0.99`).

## Value

`TRUE` if every check passes and `FALSE` otherwise, with a message for
each failed check.

## See also

Other Utility:
[`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md),
[`get_logistN_Sigma()`](https://chengmatt.github.io/SPoRC/dev/reference/get_logistN_Sigma.md),
[`get_par_est_info()`](https://chengmatt.github.io/SPoRC/dev/reference/get_par_est_info.md),
[`label_dims()`](https://chengmatt.github.io/SPoRC/dev/reference/label_dims.md),
[`rho_trans()`](https://chengmatt.github.io/SPoRC/dev/reference/rho_trans.md),
[`set_data_indicator_unused()`](https://chengmatt.github.io/SPoRC/dev/reference/set_data_indicator_unused.md),
[`sporc_fit`](https://chengmatt.github.io/SPoRC/dev/reference/sporc_fit.md)
