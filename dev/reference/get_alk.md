# Build an age-length key

Returns \\P(l \mid a)\\, the probability of each length bin given age,
from a normal (or lognormal) distribution of length at age. Lengths
below the first bin and above the last are added to the first and last
bins, so every column sums to one.

## Usage

``` r
get_alk(len_lower, mu, sd, dist = 0)
```

## Arguments

- len_lower:

  Lower edges of the length bins.

- mu:

  Mean length at age.

- sd:

  Standard deviation of length at age.

- dist:

  Distribution of length at age (default = `0`). `0` is normal, while
  `1` is lognormal (`sd` on the log scale, with the mean bias-corrected
  so the arithmetic mean is `mu`).

## Value

Age-length key `[n_lens x n_ages]`.
