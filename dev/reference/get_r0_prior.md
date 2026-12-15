# Normal prior on log R0

Lognormal prior on global R0 by population. It is added to the joint
negative log likelihood with the other priors (not weighted by
`Wt_Rec`), and is not part of `Rec_nLL`.

## Usage

``` r
get_r0_prior(r0_prior, ln_global_R0)
```

## Arguments

- r0_prior:

  Data frame with columns `pop`, `mu` (prior mean of R0, natural scale)
  and `sd` (prior sd, log scale), one row per population.

- ln_global_R0:

  Mean recruitment (R0) of each population, log scale.

## Value

Negative log likelihood, summed over the rows of `r0_prior`.
