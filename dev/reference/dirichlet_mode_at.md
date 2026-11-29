# A Dirichlet moved so its mode sits at given fractions

The concentration (the sum of `alpha`) is kept, so the prior keeps its
strength and loses its pull at `frac`. A Dirichlet whose concentration
is at or below its number of cells has no interior mode and is returned
as given.

## Usage

``` r
dirichlet_mode_at(alpha, frac, prior_jacobian = 0)
```

## Arguments

- alpha:

  Concentration vector.

- frac:

  Fractions summing to one, the same length.

- prior_jacobian:

  Integer. `1` when the fit adds the multinomial logit's Jacobian to the
  prior, which puts its peak on the logit scale at the mean, so the mean
  is put at `frac`. `0` (default) puts the mode there.

## Value

The moved `alpha`.
