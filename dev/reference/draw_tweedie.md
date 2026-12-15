# Draw from a tweedie distribution

A tweedie with power between 1 and 2 is drawn as a poisson number of
gamma jumps, with mean \\\mu\\ and variance \\\phi \mu^p\\. No jumps
gives a zero.

## Usage

``` r
draw_tweedie(mu, phi, p)
```

## Arguments

- mu:

  Means, one per draw.

- phi:

  Dispersion.

- p:

  Power between 1 and 2.

## Value

Numeric vector with one draw per mean.
