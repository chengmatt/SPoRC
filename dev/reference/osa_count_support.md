# Get the counts a discrete composition observation can take

Helper function that gives the `discreteSupport` for internal OSA
residuals of multinomial and Dirichlet-multinomial data. The first bin
of a composition can hold any count up to the composition's total, so
the range runs to the largest total rather than the largest observed
count. A shorter range drops the upper tail of the predicted
distribution, which shifts the residuals.

## Usage

``` r
osa_count_support(obs, group)
```

## Arguments

- obs:

  Observation vector tracked for OSA residuals.

- group:

  Composition each element of `obs` belongs to, in the same order. The
  elements of one composition need not be next to each other.

## Value

Integer vector from 0 to the largest composition total.
