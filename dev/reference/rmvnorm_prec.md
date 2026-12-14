# Simulate from a precision matrix

Draws from a multivariate normal given its mean and precision. The
precision can be a base matrix or a Matrix object, dense or sparse, and
is factored as a sparse matrix either way.

## Usage

``` r
rmvnorm_prec(mu, prec, n_sims)
```

## Arguments

- mu:

  Vector of mean parameters

- prec:

  Precision matrix, dense or sparse

- n_sims:

  Number of simulations

## Value

A matrix dimensioned by n_pars x n_sims
