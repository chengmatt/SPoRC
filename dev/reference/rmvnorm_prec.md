# Simulate from a multivariate normal given its precision matrix

Draws from a multivariate normal with mean `mu` and precision `prec`.
The precision can be dense or sparse, and is converted to a sparse
matrix before it is factored.

## Usage

``` r
rmvnorm_prec(mu, prec, n_sims)
```

## Arguments

- mu:

  Mean vector, of length `n_pars` (required).

- prec:

  Precision matrix `[n_pars x n_pars]`, dense or sparse (required).

- n_sims:

  Number of draws (required).

## Value

A matrix of draws dimensioned by `n_pars` and `n_sims`.
