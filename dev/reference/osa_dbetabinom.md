# Beta-binomial log-density

A Dirichlet-multinomial with two categories. The number of trials is its
own argument, so it stays the same while
[`oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
tries different values of `x`. A value of `x` above `size` is
impossible, so 1000 is taken off the log-density for each extra count,
as in
[`dmultinom_osa`](https://chengmatt.github.io/SPoRC/dev/reference/dmultinom_osa.md).

## Usage

``` r
osa_dbetabinom(x, size, shape1, shape2)
```

## Arguments

- x:

  Count in the first category.

- size:

  Number of trials.

- shape1, shape2:

  Concentration of the first category and of the rest.

## Value

The log-density.
