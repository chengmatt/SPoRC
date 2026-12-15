# Beta-binomial CDF by summation

Sums beta-binomial probabilities over \\0, \ldots, x\\, as in
`pbetabinom` of Trijoulet et al. (2023). The result is capped at 1 for
rounding error.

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
