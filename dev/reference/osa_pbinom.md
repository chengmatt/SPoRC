# Binomial CDF from the regularized incomplete beta

\\P(X \le x) = 1 - I_p(x + 1, n - x)\\, as in `dists::pbinom` of
Trijoulet et al. (2023), computed with `RTMB::pbeta`. Since
`oneStepPredict` evaluates `x` above `n`, where the CDF is one, the
number of trials left is kept just above zero so `pbeta` gives one
there.

## Usage

``` r
osa_pbinom(x, n, prob)
```

## Arguments

- x:

  Count.

- n:

  Number of trials.

- prob:

  Probability of success.

## Value

Lower-tail CDF value.
