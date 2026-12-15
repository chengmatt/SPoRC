# Get observed and predicted composition proportions

Gets the observed and predicted fishery (retained and discarded) and
survey age and length compositions from a fitted model, for both pooled
and population-specific data. Compositions are normalized by composition
type with ageing error applied, as the likelihood fits them, and only
years and fleets that are used are filled in.

## Usage

``` r
get_comp_prop(data, rep, age_labels, len_labels, year_labels)
```

## Arguments

- data:

  Data list used to fit the model, with the observed compositions,
  `Use*` indicators, composition types and ageing error.

- rep:

  Report list from the fitted model, with the predicted compositions
  (`CAA`, `CAL`, `DAA`, `DAL`, `SrvIAA`, `SrvIAL`). Pooled compositions
  are summed across populations.

- age_labels:

  Vector of age bins. Its length should match the age dimension of the
  observed age compositions.

- len_labels:

  Vector of length bins.

- year_labels:

  Vector of model years.

## Value

A named list containing:

- `Fishery_Ages`, `Fishery_Lens`, `Fishery_Discard_Ages`,
  `Fishery_Discard_Lens`, `Survey_Ages`, `Survey_Lens`:

  Data frames of the pooled compositions, with columns `Region`, `Year`,
  `Seas`, `Age` or `Len`, `Sex`, `Fleet`, `obs`, `pred`, `Type` and
  `Pop` (`NA`).

- `Pop_Fishery_Ages`, `Pop_Fishery_Lens`, `Pop_Fishery_Discard_Ages`,
  `Pop_Fishery_Discard_Lens`, `Pop_Survey_Ages`, `Pop_Survey_Lens`:

  The same for the population-specific compositions, with `Pop` filled
  in.

- `Obs_*_mat`, `Pred_*_mat`:

  Arrays of observed and predicted proportions
  `[n_regions x n_years x n_seas x n_bins x n_sexes x n_fleets]`, with a
  leading `n_pop` dimension for the `_pop_mat` arrays.

## See also

Other Model Diagnostics:
[`do_jitter()`](https://chengmatt.github.io/SPoRC/dev/reference/do_jitter.md),
[`do_likelihood_profile()`](https://chengmatt.github.io/SPoRC/dev/reference/do_likelihood_profile.md),
[`do_retrospective()`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md),
[`do_runs_test()`](https://chengmatt.github.io/SPoRC/dev/reference/do_runs_test.md),
[`get_caal_fits()`](https://chengmatt.github.io/SPoRC/dev/reference/get_caal_fits.md),
[`get_catch_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_catch_fits_plot.md),
[`get_idx_fits()`](https://chengmatt.github.io/SPoRC/dev/reference/get_idx_fits.md),
[`get_idx_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_idx_fits_plot.md),
[`get_model_rep_from_mcmc()`](https://chengmatt.github.io/SPoRC/dev/reference/get_model_rep_from_mcmc.md),
[`get_nLL_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_nLL_plot.md),
[`get_osa()`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md),
[`get_retrospective_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_plot.md),
[`get_retrospective_relative_difference()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_relative_difference.md),
[`plot_resids()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_resids.md)

## Examples

``` r
if (FALSE) { # \dontrun{
comp_props <- get_comp_prop(
  data = data,
  rep = rep,
  age_labels = 2:31,
  len_labels = seq(41, 99, 2),
  year_labels = 1960:2024
)
} # }
```
