# Beta-binomial log-density

A two-category Dirichlet-multinomial, written in terms of the number of
trials so that the trials stay fixed while
[`oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
evaluates `x` over its range. A value of `x` above `size` has no
probability, which the `-lgamma(rest + 1)` term gives, so the shape term
is kept at zero there rather than returning `NaN`.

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
