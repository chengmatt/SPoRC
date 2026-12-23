# Binomial CDF from the regularized incomplete beta

\\P(X \le x) = I\_{1-p}(n - x, x + 1)\\ and \\P(X \> x) = I_p(x + 1, n -
x)\\, computed with `RTMB::pbeta`. The upper tail is computed directly,
because one minus the lower tail rounds to zero for probabilities below
about `1e-16`. Very large residuals then match between the `"cdf"` and
`"oneStepGeneric"` methods of
[`oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html). If
`x` is above `n`, `n - x` is set just above zero, which gives a CDF of
one.

## Usage

``` r
osa_pbinom(x, n, prob, lower_tail = TRUE)
```

## Arguments

- x:

  Count.

- n:

  Number of trials.

- prob:

  Probability of success.

- lower_tail:

  Whether \\P(X \le x)\\ is returned (default = `TRUE`) or \\P(X \>
  x)\\.

## Value

Lower- or upper-tail probability.
