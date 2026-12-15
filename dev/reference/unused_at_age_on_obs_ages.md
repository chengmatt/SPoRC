# Move an unused at-age input onto the observed ages

Helper function for fits made before the at-age data sources were on the
observed ages, which hold their unused inputs on the model ages. An
unused input is replaced by a placeholder on the observed ages, while a
data source the fit uses is returned as given.

## Usage

``` r
unused_at_age_on_obs_ages(x, used, age_dim, n_obs_ages, fill = 0)
```

## Arguments

- x:

  The array, or `NULL`.

- used:

  Whether the fitted model uses this data source.

- age_dim:

  Position of the age dimension in `x`.

- n_obs_ages:

  Number of observed ages.

- fill:

  Value of the placeholder (default = `0`).

## Value

`x`, or an array of `fill` shaped like `x` on `n_obs_ages` ages.
