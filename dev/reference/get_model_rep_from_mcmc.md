# Get report quantities from MCMC posterior draws

Drops the warmup iterations, pools the chains, and evaluates the model
report at each posterior draw in parallel.

## Usage

``` r
get_model_rep_from_mcmc(rtmb_obj, mcmc_obj, what, n_cores)
```

## Arguments

- rtmb_obj:

  RTMB object of the model (from `RTMB::MakeADFun`), with a `$report()`
  function.

- mcmc_obj:

  Posterior from `adnuts` or `SparseNUTS`, with `$samples`
  `[n_iter x n_chain x n_param]` and `$warmup` (number of warmup
  iterations).

- what:

  Character vector of report quantities to extract, e.g.,
  `c("SSB", "Rec")` (required).

- n_cores:

  Number of cores to use (required).

## Value

A named list of data frames, one per element of `what`. Each is the
melted report quantity for every post-warmup draw, with a
`posterior_sample` column giving the draw (`1` to `n_iter x n_chain`).

## See also

Other Model Diagnostics:
[`do_jitter()`](https://chengmatt.github.io/SPoRC/dev/reference/do_jitter.md),
[`do_likelihood_profile()`](https://chengmatt.github.io/SPoRC/dev/reference/do_likelihood_profile.md),
[`do_retrospective()`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md),
[`do_runs_test()`](https://chengmatt.github.io/SPoRC/dev/reference/do_runs_test.md),
[`get_caal_fits()`](https://chengmatt.github.io/SPoRC/dev/reference/get_caal_fits.md),
[`get_catch_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_catch_fits_plot.md),
[`get_comp_prop()`](https://chengmatt.github.io/SPoRC/dev/reference/get_comp_prop.md),
[`get_idx_fits()`](https://chengmatt.github.io/SPoRC/dev/reference/get_idx_fits.md),
[`get_idx_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_idx_fits_plot.md),
[`get_nLL_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_nLL_plot.md),
[`get_osa()`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md),
[`get_retrospective_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_plot.md),
[`get_retrospective_relative_difference()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_relative_difference.md),
[`plot_resids()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_resids.md)

## Examples

``` r
if (FALSE) { # \dontrun{
model_reports <- get_model_rep_from_mcmc(
  rtmb_obj, mcmc_obj,
  what = c("SSB", "Rec"),
  n_cores = 4
)
} # }
```
