# Move a Dirichlet prior so its mode is at given fractions

The concentration (`sum(alpha)`) is kept. A Dirichlet with no interior
mode (concentration at or below the number of cells) is returned as
given.

## Usage

``` r
dirichlet_mode_at(alpha, frac, prior_jacobian = 0)
```

## Arguments

- alpha:

  Concentration vector.

- frac:

  Fractions summing to one, the same length as `alpha`.

- prior_jacobian:

  Whether the fit adds the Jacobian of the multinomial logit to the
  prior (default = `0`). Under `1`, the mean rather than the mode is
  moved to `frac`.

## Value

The moved `alpha`.
