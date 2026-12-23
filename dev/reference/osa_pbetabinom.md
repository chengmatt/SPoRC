# Beta-binomial CDF by summation

Sums beta-binomial probabilities over \\0, \ldots, x\\ and divides by
their sum over \\0, \ldots, N\\, so the CDF is exactly 1 at \\N\\ and
very small lower tail probabilities stay accurate.

## Usage

``` r
osa_pbetabinom(x, N, alpha, beta)
```

## Arguments

- x:

  Count (the upper limit of the sum, from the observed values).

- N:

  Number of trials.

- alpha:

  First beta-binomial shape.

- beta:

  Second beta-binomial shape.

## Value

Lower-tail CDF value.
