# Compute one-step-ahead residuals

Computes one-step-ahead (OSA) residuals for composition, index, catch,
tagging and dsem covariate data. There are two ways to use this
function:

- External: users supply observed and expected compositions (`obs_mat`,
  `exp_mat` and the arguments up to `addtocomp`), and residuals are
  computed with the `compResidual` package, which must be installed.

- Internal: users supply a fitted `model` and its `data`, and residuals
  are computed with
  [`RTMB::oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
  on the data tracked inside the model. This requires
  `do_internal_comp_osa = TRUE` or `do_internal_conv_tag_osa = TRUE` in
  [`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).

## Usage

``` r
get_osa(
  obs_mat = NULL,
  exp_mat = NULL,
  N = NULL,
  DM_theta = NULL,
  LN_Sigma = NULL,
  years = NULL,
  seas = NULL,
  fleet = NULL,
  bins = NULL,
  comp_type = NULL,
  bin_label = NULL,
  comp_like = 0,
  addtocomp = 0,
  model = NULL,
  data = NULL,
  comp_source = NULL,
  index_source = NULL,
  family = "discrete",
  pop = FALSE,
  discard = FALSE,
  tag = FALSE,
  dsem = FALSE,
  osa_method = NULL,
  parallel = FALSE,
  seed = 123
)
```

## Arguments

- obs_mat:

  Observed compositions
  `[n_regions x n_years x n_seas x n_bins x n_sexes x n_fleets]`
  (default = `NULL`). External only.

- exp_mat:

  Expected compositions, dimensioned the same as `obs_mat` (default =
  `NULL`). External only.

- N:

  Input sample sizes, required for the multinomial and
  Dirichlet-multinomial (default = `NULL`). Dimensioned by all model
  years, since `years` selects from it. A vector of length `n_years`
  when `comp_type = 0`, `[n_regions x n_years x n_sexes]` when
  `comp_type = 1`, and `[n_regions x n_years]` when `comp_type = 2`.
  Usually taken from the `ISS_*Comps` array in the data list.

- DM_theta:

  Dirichlet-multinomial overdispersion parameter, required when
  `comp_like = 1` (default = `NULL`). A scalar when `comp_type = 0`,
  `[n_regions x n_sexes]` when `comp_type = 1`, and a vector of length
  `n_regions` when `comp_type = 2`.

- LN_Sigma:

  Logistic-normal covariance matrix, required when `comp_like` is `2`,
  `3` or `4` (default = `NULL`). `[n_bins x n_bins]` when
  `comp_type = 0`, `[n_regions x n_bins x n_bins x n_sexes]` when
  `comp_type = 1`, and
  `[n_regions x (n_bins * n_sexes) x (n_bins * n_sexes)]` when
  `comp_type = 2`. Can be built with
  [`get_logistN_Sigma`](https://chengmatt.github.io/SPoRC/dev/reference/get_logistN_Sigma.md).

- years:

  Year indices with composition data, also used to label the residuals
  (default = `NULL`). External only. Either a vector used for every
  region, or a list with one vector per region (a region with no years
  is skipped).

- seas:

  Season index (default = `NULL`). External only.

- fleet:

  Fleet index (default = `NULL`). External only.

- bins:

  Vector of age or length bins used to label the residuals (default =
  `NULL`). In internal mode, these are filled in from `data` when not
  supplied, and must cover every observed bin, not only those fit under
  a `*_bins` restriction.

- comp_type:

  Composition type (default = `NULL`, required in external mode).
  Options:

  - `0`: Aggregated across regions and sexes

  - `1`: Split by region and sex

  - `2`: Split by region, joint by sex

- bin_label:

  Label for the bins, `"Age"` or `"Length"` (default = `NULL`). Filled
  in from `data` in internal mode when not supplied.

- comp_like:

  Composition likelihood (default = `0`). External only. Options:

  - `0`: Multinomial

  - `1`: Dirichlet-multinomial

  - `2`: iid logistic-normal

  - `3`: 1d logistic-normal

  - `4`: 2d logistic-normal

- addtocomp:

  Constant added to the observed and expected compositions before they
  are normalized (default = `0`). External only.

- model:

  Fitted model from
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md)
  (default = `NULL`). Supplying it switches to internal mode, where
  `obs_mat` through `addtocomp` are not used.

- data:

  Data list used to build `model` (default = `NULL`, required in
  internal mode).

- comp_source:

  Composition data source for internal residuals (default = `NULL`).
  Options:

  - `"FishAge"`, `"FishLen"`: Fishery age or length compositions

  - `"SrvAge"`, `"SrvLen"`: Survey age or length compositions

  - `"Fish_caal"`, `"Srv_caal"`: Fishery or survey conditional
    age-at-length, which adds a `len` column and ignores `family`

- index_source:

  Index or catch data source for internal residuals (default = `NULL`).
  One of `"Catch"`, `"Discard"`, `"FishIdx"`, `"SrvIdx"`, or the at-age
  forms `"CatchAA"`, `"DiscardAA"` and `"SrvIdxAA"`. Only one data
  source is returned per call, and `index_source` is read first, then
  `dsem`, `tag` and `comp_source`. Regional index fleets fit with a
  multivariate normal have no residuals and are left out with a warning.

- family:

  Which observations to compute internal residuals for (default =
  `"discrete"`). For `comp_source`, `"discrete"` (multinomial and
  Dirichlet-multinomial) or `"continuous"` (logistic-normal). When
  `dsem = TRUE`, `"continuous"` (the default there), `"bernoulli"`,
  `"poisson"` or `"tweedie"`.

- pop:

  Whether the data source is population-specific (default = `FALSE`).
  For external residuals on population-specific compositions, see
  Details.

- discard:

  Whether the data source is discard compositions (default = `FALSE`).
  Only valid for `"FishAge"` and `"FishLen"`.

- tag:

  Whether to compute internal residuals for conventional tag recoveries
  (default = `FALSE`).

- dsem:

  Whether to compute internal residuals for the covariates a dsem
  observes with error (default = `FALSE`). Covariates with the `"fixed"`
  family have no residuals.

- osa_method:

  [`RTMB::oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
  method in internal mode (default = `NULL`). Options are
  `"oneStepGeneric"` (default for discrete data and tags in a model with
  random effects), `"oneStepGaussianOffMode"` (default for continuous
  data) and `"oneStepGaussian"`. Discrete compositions in a model
  without random effects use the `"cdf"` method by default, which cannot
  be chosen here. Discrete data should use `"oneStepGeneric"` when a
  method is given. Must be `NULL` when `dsem = TRUE`.

- parallel:

  Whether to compute internal residuals in parallel (default = `FALSE`).

- seed:

  Seed for the uniform draws used for discrete residuals (default =
  `123`). Should be varied across simulation replicates, otherwise every
  replicate uses the same draws.

## Value

A list (class `"sporc_osa"`) with `res`, a data frame of residuals,
which can be plotted with
[`plot_resids`](https://chengmatt.github.io/SPoRC/dev/reference/plot_resids.md)
or [`plot()`](https://rdrr.io/r/graphics/plot.default.html). Columns
depend on the data source:

- Compositions: `fleet`, `index_label`, `year`, `index`, `resid`,
  `region`, `sex`, `seas`, `comp_type`, and `pop` in internal mode

- Tags: `fleet`, `region`, the pooled population, age and sex, `cohort`,
  release and recovery year, region and season, `years_at_liberty`,
  `resid` and `comp_type` (`"Tag"`)

- Index or catch: `fleet`, `region`, `year`, `season`, `pop`, `age`,
  `sex`, `resid` and `idx_type`

- dsem covariates: `covariate`, `year`, `family`, `resid` and `idx_type`
  (`"DsemCov"`)

## Details

For external residuals on population-specific compositions, users should
first take one population from the arrays returned by
[`get_comp_prop`](https://chengmatt.github.io/SPoRC/dev/reference/get_comp_prop.md):


    get_osa(obs_mat = Obs_FishAge_pop_mat[p,,,,,,],
            exp_mat = Pred_FishAge_pop_mat[p,,,,,,],
            ...)

Internal residuals can be computed as follows:


    get_osa(model = fitted_obj, data = input_list$data, comp_source = "FishAge",
            family = "discrete", bins = input_list$data$ages, bin_label = "Age")
    get_osa(model = fitted_obj, data = input_list$data, tag = TRUE)
    get_osa(model = fitted_obj, data = input_list$data, index_source = "SrvIdx")
    get_osa(model = fitted_obj, data = input_list$data, dsem = TRUE)

Internal residuals for discrete compositions (ages, lengths,
age-at-length and tag recovery compositions) use the `"cdf"` method when
the model has no random effects, which takes three model evaluations per
bin. With random effects they use `"oneStepGeneric"`, which evaluates
the model at every count from zero to the largest composition total and
finds the random effects again through the Laplace approximation each
time, so large samples take longer and `parallel = TRUE` helps.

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
[`get_retrospective_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_plot.md),
[`get_retrospective_relative_difference()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_relative_difference.md),
[`plot_resids()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_resids.md)
