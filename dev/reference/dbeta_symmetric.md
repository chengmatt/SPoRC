# Symmetric beta log density

Returns a symmetric beta log density on `[p_lb, p_ub]`, centered on the
midpoint. Used as a prior on tag reporting rates to keep them away from
the bounds.

## Usage

``` r
dbeta_symmetric(p_val, p_ub, p_lb, p_prsd, log = TRUE)
```

## Arguments

- p_val:

  Parameter value, inside `(p_lb, p_ub)`.

- p_ub:

  Upper bound.

- p_lb:

  Lower bound.

- p_prsd:

  Concentration of the prior. Larger values give a stronger penalty
  toward the midpoint, while smaller values give a more diffuse prior.

- log:

  Whether to return the log density (default = `TRUE`).

## Value

The log density (or the density when `log = FALSE`).
