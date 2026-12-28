# Get a table of dsem arrow estimates

Lists every arrow of a fitted dsem with its estimate, standard error, z
value and p value, similar to `summary` of a fit from the `dsem` package
(Thorson et al. 2024). A list of fits gives one table with the fits
stacked, so the estimates can be compared across models or across the
peels of a retrospective.

## Usage

``` r
dsem_estimates(x)
```

## Arguments

- x:

  Model fitted with a dsem
  ([`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)
  then
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md)),
  or a list of them, such as `retro_models` from
  [`do_retrospective`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md)
  with `return_models = TRUE` (required). Standard errors are given for
  the fits that have an `sd_rep`.

## Value

Data frame with one row per arrow:

- `model`:

  Name of the fit in the list, or its position without names (only when
  `x` is a list of fits)

- `arrow`, `type`, `lag`, `name`:

  Arrow as written, whether it is a `"path"`, `"sd"` or `"cov"`, its lag
  in years and its parameter name (`NA` when fixed)

- `estimate`, `se`:

  Estimate and standard error, with an sd on the natural scale. The
  estimate is `NA` for an arrow named after a series, which changes by
  year

- `z_value`, `p_value`:

  Two sided test against zero, `NA` for an sd

## References

Thorson, J. T., Andrews, A. G., Essington, T. E., and Large, S. I. 2024.
Dynamic structural equation models synthesize ecosystem dynamics
constrained by ecological mechanisms. Methods in Ecology and Evolution,
15: 744-755.
[doi:10.1111/2041-210X.14289](https://doi.org/10.1111/2041-210X.14289)

## See also

[`dsem_total_effect`](https://chengmatt.github.io/SPoRC/dev/reference/dsem_total_effect.md),
[`plot_dsem_dag`](https://chengmatt.github.io/SPoRC/dev/reference/plot_dsem_dag.md)

## Examples

``` r
if (FALSE) { # \dontrun{
  dsem_estimates(fit)

  # how the paths change as years are removed
  retro <- do_retrospective(n_retro = 5, data = fit$data, parameters = fit$parameters,
                            mapping = fit$mapping, random = "ln_RecDevs", do_par = FALSE,
                            n_cores = 1, do_sdrep = TRUE, return_models = TRUE)
  dsem_estimates(retro$retro_models)
} # }
```
