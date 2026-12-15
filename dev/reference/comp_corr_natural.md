# Put a composition correlation parameter on its natural scale

The logistic-normal forms that keep every bin take a correlation between
-1 and 1, while the forms that drop empty bins take a positive one, so
the operating model draws on the same scale the estimation model fits
on.

## Usage

``` r
comp_corr_natural(pars, comp_like)
```

## Arguments

- pars:

  Correlation parameters, unconstrained.

- comp_like:

  Composition likelihood code for the fleet.

## Value

The correlations on the natural scale.
