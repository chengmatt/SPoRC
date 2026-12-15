# Normal prior on log catchability

Lognormal prior on catchability, used for both fishery and survey
catchability.

## Usage

``` r
get_q_prior(q_prior, ln_q)
```

## Arguments

- q_prior:

  Data frame with columns `region`, `block`, `fleet`, `mu` (prior mean,
  natural scale) and `sd` (prior sd, log scale), one row per parameter.

- ln_q:

  Catchability `[n_regions x n_blocks x n_fleets]`, log scale.

## Value

Negative log likelihood, summed over the rows of `q_prior`.
