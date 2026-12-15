# Run internal OSA residuals for dsem covariate observations

Helper function used within
[`get_osa`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md)
when `dsem = TRUE`. Computes one-step-ahead residuals for the covariates
a dsem observes with error. Covariates with the `"fixed"` family have no
observation error, and so no residuals.

## Usage

``` r
run_internal_dsem_osa(
  model,
  data,
  family = "continuous",
  parallel = FALSE,
  seed = 123
)
```

## Arguments

- model:

  Fitted model from
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).

- data:

  Data list used to build `model`.

- family:

  Covariate family to compute residuals for (default = `"continuous"`).
  Options:

  - `"continuous"`: Normal, fixed sd normal, lognormal and gamma
    covariates

  - `"bernoulli"`: Bernoulli covariates

  - `"poisson"`: Poisson covariates

  - `"tweedie"`: Tweedie covariates

- parallel:

  Whether to compute OSA residuals in parallel (default = `FALSE`).

- seed:

  Seed for the uniform draws used for discrete residuals (default =
  `123`).

## Value

A list (class `"sporc_osa"`) with `res`, a data frame with columns
`covariate`, `year`, `family`, `resid` and `idx_type` (`"DsemCov"`), or
`NULL` (with a warning) when the model has no dsem or no covariate of
that family.
