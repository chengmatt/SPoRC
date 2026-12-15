# Negative log likelihood of an at-age observation

Normal likelihood used by all at-age data sources (retained and discard
catch at age, and the survey index at age, aggregated or by population).
Ages within a cell can be independent, AR(1) across ages, or follow an
unstructured correlation. For a correlated cell, the whole density is
returned in the first age present and the other ages are zero.

## Usage

``` r
get_at_age_nLL(
  obs_t,
  pred_t,
  sigma,
  corr_type = 0,
  rho = 0,
  ages = NULL,
  corr_mat = NULL
)
```

## Arguments

- obs_t:

  Observations for the ages present in one cell, on the scale the
  fleet's likelihood is fit.

- pred_t:

  Predictions, matching `obs_t`.

- sigma:

  Standard deviations, matching `obs_t`.

- corr_type:

  Correlation across ages (default = `0`). Options:

  - `0`: `"iid"`, independent ages

  - `1`: `"1dar1"`, AR(1) across ages

  - `2`: `"us"`, unstructured correlation

- rho:

  AR(1) correlation, natural scale (default = `0`). Only used when
  `corr_type = 1`.

- ages:

  Ages present, used to space the AR(1) when ages are not consecutive
  (default = `NULL`, spaced by position).

- corr_mat:

  Correlation matrix, already subset to the ages present (default =
  `NULL`). Only used when `corr_type = 2`.

## Value

Negative log likelihood of each age, the same length as `obs_t`.
