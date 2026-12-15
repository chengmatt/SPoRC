# Dirichlet log density

Returns \\\log \Gamma(\sum \alpha) - \sum \log \Gamma(\alpha_k) + \sum
(\alpha_k - 1) \log x_k\\. Used as a prior on movement rates and on the
regional and seasonal apportionment of recruitment.

## Usage

``` r
ddirichlet(x, alpha, log = TRUE)
```

## Arguments

- x:

  Proportions summing to one, all strictly positive.

- alpha:

  Concentration parameters, the same length as `x`.

- log:

  Whether to return the log density (default = `TRUE`).

## Value

The log density (or the density when `log = FALSE`).
