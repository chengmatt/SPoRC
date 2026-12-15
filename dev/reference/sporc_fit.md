# Print, summarize, compare and plot a fitted SPoRC model

[`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md)
returns a list of class `sporc_fit`. Typing its name prints a short
description of the fit (whether `nlminb` converged, the largest absolute
gradient and, for a fit run with `do_sdrep = TRUE`, the Hessian check),
and [`logLik()`](https://rdrr.io/r/stats/logLik.html) returns the
maximized log likelihood, so `AIC(fit_1, fit_2)` can be used to compare
fits. Note that the fit is still a list, so `fit$rep`, `fit$sd_rep` and
`unclass(fit)` work as before.

## Usage

``` r
# S3 method for class 'sporc_fit'
print(x, digits = 6, ...)

# S3 method for class 'sporc_fit'
summary(object, ...)

# S3 method for class 'sporc_fit'
logLik(object, ...)

# S3 method for class 'sporc_fit'
coef(object, random = FALSE, ...)

# S3 method for class 'sporc_fit'
vcov(object, ...)

# S3 method for class 'sporc_fit'
confint(object, parm, level = 0.95, ...)

# S3 method for class 'sporc_fit'
as.data.frame(
  x,
  row.names = NULL,
  optional = FALSE,
  what,
  labels = list(),
  ...
)

# S3 method for class 'sporc_fit'
plot(x, type = "ts", model_name = "Model 1", ...)
```

## Arguments

- x:

  A fit from
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).

- digits:

  Number of significant digits printed for the objective and the largest
  absolute gradient (default = `6`).

- ...:

  For `plot`, further arguments passed to the plotting function, such as
  `do_ci`, `Selex_Type`, `year_indx` or `data_source` (only used for
  `type = "ts"`, `"selex"` and `"at_age_fits"`). Not used by the other
  methods.

- object:

  A fit from
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).

- random:

  For `coef`, whether to also return the random effects, in the order
  RTMB stores them (default = `FALSE`).

- parm:

  For `confint`, which estimates to return, as parameter names (e.g.,
  `"ln_RecDevs"`, which returns every estimated value of that parameter)
  or positions in `coef(object)` (default = every fixed effect).

- level:

  Confidence level for `confint` (default = `0.95`).

- row.names:

  Not used.

- optional:

  Not used.

- what:

  For `as.data.frame`, name of the quantity in `x$rep` to return, e.g.,
  `"SSB"` or `"NAA"` (required).

- labels:

  For `as.data.frame`, named list of labels for populations, regions,
  seasons, sexes and fleets, as in
  [`label_dims`](https://chengmatt.github.io/SPoRC/dev/reference/label_dims.md)
  (default = [`list()`](https://rdrr.io/r/base/list.html)).

- type:

  Which plot to draw (default = `"ts"`). Options:

  - `"ts"`:
    [`get_ts_plot`](https://chengmatt.github.io/SPoRC/dev/reference/get_ts_plot.md),
    which requires `do_sdrep = TRUE`

  - `"selex"`:
    [`get_selex_plot`](https://chengmatt.github.io/SPoRC/dev/reference/get_selex_plot.md)

  - `"biological"`:
    [`get_biological_plot`](https://chengmatt.github.io/SPoRC/dev/reference/get_biological_plot.md)

  - `"data_fitted"`:
    [`get_data_fitted_plot`](https://chengmatt.github.io/SPoRC/dev/reference/get_data_fitted_plot.md)

  - `"nLL"`:
    [`get_nLL_plot`](https://chengmatt.github.io/SPoRC/dev/reference/get_nLL_plot.md)

  - `"idx_fits"`:
    [`get_idx_fits_plot`](https://chengmatt.github.io/SPoRC/dev/reference/get_idx_fits_plot.md)

  - `"catch_fits"`:
    [`get_catch_fits_plot`](https://chengmatt.github.io/SPoRC/dev/reference/get_catch_fits_plot.md)

  - `"at_age_fits"`:
    [`get_at_age_fits_plot`](https://chengmatt.github.io/SPoRC/dev/reference/get_at_age_fits_plot.md)

  To compare several fits in one plot, call the plotting function itself
  with a list of fits.

- model_name:

  Name of the fit in the plot legend (default = `"Model 1"`).

## Value

Depends on the method:

- `print`: The fit, invisibly.

- `summary`: A data frame with one row per parameter name, with columns
  `Par`, `Type` (`"fixed"` or `"random"`), `N` (number of estimated
  values), `Est_Min` and `Est_Max` (range of the estimates, on the
  estimation scale), `SE_Max` (largest standard error) and
  `Abs_Grad_Max` (largest absolute gradient, `NA` for random effects).
  See
  [`get_par_est_info`](https://chengmatt.github.io/SPoRC/dev/reference/get_par_est_info.md)
  for one row per estimated value.

- `logLik`: Minus the minimized objective, with `df` the number of
  estimated fixed effects. The objective includes every penalty and
  prior, and is the marginal when there are random effects. No number of
  observations is set, so [`BIC()`](https://rdrr.io/r/stats/AIC.html) is
  not available.

- `coef`: Fixed effect estimates on the estimation scale (mostly log),
  named by parameter, so a name repeats once per estimated value.

- `vcov`: Covariance matrix of the fixed effects, from the sdreport.

- `confint`: Matrix of lower and upper limits on the estimation scale
  (the estimate plus and minus a normal quantile times its standard
  error).

- `as.data.frame`: One row per value of the quantity, with a column for
  each dimension (`Region`, `Year`, `Age`, ...) and the value in
  `value`.

- `plot`: What the plotting function returns, a `ggplot` or a list of
  them.

`vcov` and `confint` require `do_sdrep = TRUE` and leave out random
effects (their standard errors are in `fit$sd_rep`). `summary`,
`logLik`, `coef` and `confint` stop on a fit run with
`do_optim = FALSE`.

## See also

Other Utility:
[`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md),
[`get_logistN_Sigma()`](https://chengmatt.github.io/SPoRC/dev/reference/get_logistN_Sigma.md),
[`get_par_est_info()`](https://chengmatt.github.io/SPoRC/dev/reference/get_par_est_info.md),
[`label_dims()`](https://chengmatt.github.io/SPoRC/dev/reference/label_dims.md),
[`post_optim_sanity_checks()`](https://chengmatt.github.io/SPoRC/dev/reference/post_optim_sanity_checks.md),
[`rho_trans()`](https://chengmatt.github.io/SPoRC/dev/reference/rho_trans.md),
[`set_data_indicator_unused()`](https://chengmatt.github.io/SPoRC/dev/reference/set_data_indicator_unused.md)

## Examples

``` r
if (FALSE) { # \dontrun{
fit <- fit_model(data, parameters, mapping, do_sdrep = TRUE)
fit
summary(fit)
AIC(fit)
coef(fit)
confint(fit, parm = "ln_global_R0")
ssb_df <- as.data.frame(fit, what = "SSB") # columns Pop, Region, Year, value
plot(fit, type = "selex")
} # }
```
