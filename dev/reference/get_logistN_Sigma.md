# Build the logistic normal covariance matrix

Returns the covariance matrix \\\Sigma\\ of a logistic normal
composition likelihood, for the correlation structure given by
`comp_like`.

## Usage

``` r
get_logistN_Sigma(
  comp_like,
  n_bins,
  n_sexes,
  theta,
  corr_b = NULL,
  corr_s = NULL
)
```

## Arguments

- comp_like:

  Covariance structure (required). Options:

  - `2`: iid, \\\theta^2 I\\

  - `3`: AR(1) across bins, \\\theta^2 C\_{AR1}\\

  - `4`: Constant correlation across sexes and AR(1) across bins,
    \\\theta^2 (C\_{sex} \otimes C\_{AR1})\\

- n_bins:

  Number of composition bins, ages or lengths (required).

- n_sexes:

  Number of sexes (required). Only used when `comp_like = 4`.

- theta:

  Marginal standard deviation, \\\theta \> 0\\ (required).

- corr_b:

  AR(1) correlation across bins, in \\(-1, 1)\\ (default = `NULL`). Used
  when `comp_like` is `3` or `4`.

- corr_s:

  Constant correlation across sexes, in \\(-1, 1)\\ (default = `NULL`).
  Used when `comp_like = 4`.

## Value

Covariance matrix dimensioned `[n_bins x n_bins]` (`comp_like` of `2` or
`3`) or `[(n_bins * n_sexes) x (n_bins * n_sexes)]` (`comp_like = 4`).

## See also

Other Utility:
[`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md),
[`get_par_est_info()`](https://chengmatt.github.io/SPoRC/dev/reference/get_par_est_info.md),
[`label_dims()`](https://chengmatt.github.io/SPoRC/dev/reference/label_dims.md),
[`post_optim_sanity_checks()`](https://chengmatt.github.io/SPoRC/dev/reference/post_optim_sanity_checks.md),
[`rho_trans()`](https://chengmatt.github.io/SPoRC/dev/reference/rho_trans.md),
[`set_data_indicator_unused()`](https://chengmatt.github.io/SPoRC/dev/reference/set_data_indicator_unused.md),
[`sporc_fit`](https://chengmatt.github.io/SPoRC/dev/reference/sporc_fit.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# iid
get_logistN_Sigma(comp_like = 2, n_bins = 5, n_sexes = NULL, theta = 0.5)

# AR(1) across bins
get_logistN_Sigma(comp_like = 3, n_bins = 5, n_sexes = NULL,
                  theta = 0.5, corr_b = 0.3)

# AR(1) across bins x constant across sexes
get_logistN_Sigma(comp_like = 4, n_bins = 5, n_sexes = 2,
                  theta = 0.5, corr_b = 0.3, corr_s = 0.2)
} # }
```
