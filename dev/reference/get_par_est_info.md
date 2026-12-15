# Tabulate parameter estimates from a fitted SPoRC model

Joins the parameter list, the mapping list and the `sdreport` into one
table of estimated parameters and one of parameters that were not
estimated (mapped off with `NA`).

## Usage

``` r
get_par_est_info(parameters, mapping, sd_rep)
```

## Arguments

- parameters:

  Parameter list used to build the model.

- mapping:

  The mapping list used to build the model. Parameters not in `mapping`
  are treated as estimated.

- sd_rep:

  Output of `RTMB::sdreport` for the fitted model.

## Value

A list containing:

- `est_pars`:

  Data frame of estimated parameters, with `Par` (parameter name),
  `Est_Val` (estimate, on the estimation scale), `SE_Val` (standard
  error), `Abs_Grad_Val` (absolute gradient, `NA` for random effects),
  `Init_Val` (starting value) and `Dim1`, `Dim2`, ... (array indices of
  each value).

- `non_est_pars`:

  Data frame of parameters that were not estimated, with the same
  `Init_Val` and dimension columns and `map = "NE"`.

## See also

Other Utility:
[`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md),
[`get_logistN_Sigma()`](https://chengmatt.github.io/SPoRC/dev/reference/get_logistN_Sigma.md),
[`label_dims()`](https://chengmatt.github.io/SPoRC/dev/reference/label_dims.md),
[`post_optim_sanity_checks()`](https://chengmatt.github.io/SPoRC/dev/reference/post_optim_sanity_checks.md),
[`rho_trans()`](https://chengmatt.github.io/SPoRC/dev/reference/rho_trans.md),
[`set_data_indicator_unused()`](https://chengmatt.github.io/SPoRC/dev/reference/set_data_indicator_unused.md),
[`sporc_fit`](https://chengmatt.github.io/SPoRC/dev/reference/sporc_fit.md)
