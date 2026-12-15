# Check whether a fleet's ageing error is the identity in every year

A fleet whose ageing error is the identity reads every age as itself, so
it is predicted on the model ages without applying the matrix.

## Usage

``` r
is_identity_ageing_error(ageing_error)
```

## Arguments

- ageing_error:

  Ageing error `[n_years x n_ages x n_obs_ages]` for one fleet.

## Value

`TRUE` when every year is the identity matrix.
