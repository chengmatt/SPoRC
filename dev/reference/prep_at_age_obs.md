# Transform at-age observations to the scale of their likelihood

Puts each observed cell on the log scale (lognormal fleets) or the
natural scale (normal fleets) before it is registered with
[`OBS`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html). The caller
registers the result under the name `getAll` supplied, since a vector
registered under a local name is not linked to the data, and the
objective would then differ from the reported likelihood.

## Usage

``` r
prep_at_age_obs(obs, use, like_type, const = 0)
```

## Arguments

- obs:

  Observations, with the same dimensions as `use`.

- use:

  Whether each cell is fit (`0` or `1`).

- like_type:

  Likelihood by fleet: `0` = lognormal, `1` = normal.

- const:

  Small constant added inside the log for lognormal cells (default =
  `0`).

## Value

One value per fit cell, in
[`which()`](https://rdrr.io/r/base/which.html) order, on the scale of
its fleet's likelihood.
