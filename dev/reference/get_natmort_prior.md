# Normal prior on log natural mortality

Lognormal prior on natural mortality, with one row of `M_prior` per
block combination.

## Usage

``` r
get_natmort_prior(M_prior, ln_M, M_blocks)
```

## Arguments

- M_prior:

  Data frame with columns `popblk`, `regionblk`, `yearblk`, `ageblk`,
  `sexblk` (block numbers), `mu` (prior mean, natural scale) and `sd`
  (prior sd, log scale), one row per parameter. An optional `seasblk`
  column gives the season block (otherwise, the block of the first
  season is used).

- ln_M:

  Natural mortality by block, log scale, indexed as
  `[popblk, regionblk, yearblk, seasblk, ageblk, sexblk]`. A 5D array
  without seasons is read as one season block.

- M_blocks:

  Not used (the prior reads `ln_M` by block number).

## Value

Negative log likelihood, summed over the rows of `M_prior`.
