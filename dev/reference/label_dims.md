# Label the dimensions of a report, parameter list or data list

Returns a copy of `x` where the dimensions of every array are named
(e.g., `Pop`, `Region`, `Year`, `Seas`, `Age`, `Len`, `Sex`, `Fleet`)
and labeled with calendar years, model ages and length bins, so that
[`reshape2::melt()`](https://rdrr.io/pkg/reshape2/man/melt.html) returns
these as named columns. Note that package functions read these arrays by
position, so users should pass them the unlabeled lists.

## Usage

``` r
label_dims(x, data = x, labels = list())
```

## Arguments

- x:

  Report (`obj$rep`), parameter list (`input_list$par` or
  `obj$env$parList()`) or data list (`input_list$data`) from a SPoRC
  model.

- data:

  Model data list (`input_list$data`), which gives the years, ages and
  length bins (default = `x`, for labeling the data list itself).

- labels:

  Named list of labels for `Pop`, `Region`, `Seas`, `Sex`, `Fish_Fleet`
  or `Srv_Fleet`, with one label per population, region, etc. (default =
  [`list()`](https://rdrr.io/r/base/list.html)), e.g.,
  `list(Sex = c("Female", "Male"))`. Dimensions that are not labeled are
  numbered from one.

## Value

`x`, with `dimnames` on its arrays and `names` on its vectors (values
are unchanged). Scalars, lists and arrays of a shape this function does
not recognize are returned as they were. Dimensions with no label set
(e.g., blocks, parameters and selectivity bins) keep any names they had
and are otherwise numbered from one, as are dimensions whose length
differs from their labels (e.g., observed ages pooled differently from
the model ages). Year dimensions past the last model year continue the
calendar years, so `NAA` ends at the terminal year plus one.

## See also

Other Utility:
[`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md),
[`get_logistN_Sigma()`](https://chengmatt.github.io/SPoRC/dev/reference/get_logistN_Sigma.md),
[`get_par_est_info()`](https://chengmatt.github.io/SPoRC/dev/reference/get_par_est_info.md),
[`post_optim_sanity_checks()`](https://chengmatt.github.io/SPoRC/dev/reference/post_optim_sanity_checks.md),
[`rho_trans()`](https://chengmatt.github.io/SPoRC/dev/reference/rho_trans.md),
[`set_data_indicator_unused()`](https://chengmatt.github.io/SPoRC/dev/reference/set_data_indicator_unused.md),
[`sporc_fit`](https://chengmatt.github.io/SPoRC/dev/reference/sporc_fit.md)

## Examples

``` r
if (FALSE) { # \dontrun{
labels <- list(Sex = c("Female", "Male"))
rep <- label_dims(obj$rep, input_list$data, labels)
par <- label_dims(input_list$par, input_list$data, labels)
dat <- label_dims(input_list$data, labels = labels)
rep$SSB[1, , "2020"]
ssb_df <- reshape2::melt(rep$SSB) # columns Pop, Region, Year, value
} # }
```
