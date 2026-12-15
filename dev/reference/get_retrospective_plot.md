# Plot a retrospective analysis

Plots the relative difference of each peel from the full-data model
(with Mohn's rho), the SSB and recruitment estimates of each peel, and a
squid plot of recruitment by cohort. Calling
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) on the output
of
[`do_retrospective`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md)
gives the same plots.

## Usage

``` r
get_retrospective_plot(retro_output, Rec_Age)

# S3 method for class 'sporc_retro'
plot(x, Rec_Age, ...)
```

## Arguments

- retro_output:

  Data frame from
  [`do_retrospective`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md),
  with columns `Year`, `value`, `peel`, `Type` (`"SSB"` or
  `"Recruitment"`), `Pop` and `Region`. `peel = 0` is the full-data
  model, and rows with `value = 0` are left out.

- Rec_Age:

  Age at recruitment (required), used to get the cohort of each
  recruitment estimate (`Year - Rec_Age`) for the squid plot.

- x:

  Retrospective results from
  [`do_retrospective`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md)
  (the data frame, or `$retro_df` when `return_models = TRUE`).
  `plot(x, Rec_Age)` draws the same three plots.

- ...:

  Not used.

## Value

An unnamed list of three `ggplot` objects:

1.  Relative difference of each peel from the full-data model (from
    [`get_retrospective_relative_difference`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_relative_difference.md)),
    with the terminal year of each peel shown as a point and Mohn's rho
    (the mean relative difference in those terminal years) written on
    each panel

2.  SSB and recruitment of each peel, with the full-data model as a
    dashed black line

3.  Squid plot of recruitment for the 10 most recent cohorts, against
    the years since each cohort was last estimated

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
[`get_model_rep_from_mcmc()`](https://chengmatt.github.io/SPoRC/dev/reference/get_model_rep_from_mcmc.md),
[`get_nLL_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_nLL_plot.md),
[`get_osa()`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md),
[`get_retrospective_relative_difference()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_relative_difference.md),
[`plot_resids()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_resids.md)

## Examples

``` r
if (FALSE) { # \dontrun{
  retro <- do_retrospective(
    n_retro        = 7,
    data           = data,
    parameters     = parameters,
    mapping        = mapping,
    random         = NULL,
    do_par         = TRUE,
    n_cores        = 7,
    do_francis     = FALSE,
    n_francis_iter = NULL
  )
  plots <- get_retrospective_plot(retro, Rec_Age = 2)
  plots[[1]]  # relative difference + Mohn's rho
  plots[[2]]  # absolute trajectories
  plots[[3]]  # squid plot
} # }
```
