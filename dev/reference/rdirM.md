# Draw from a Dirichlet-multinomial distribution

Each draw samples proportions from a Dirichlet (through gamma variates),
then counts from a multinomial with those proportions. In SPoRC, `alpha`
is generally \\\theta N \hat{p}\\, so \\\theta\\ is the overdispersion.

## Usage

``` r
rdirM(n, N, alpha)
```

## Arguments

- n:

  Number of draws.

- N:

  Sample size of each draw. Zero (a year with no sample) returns zeros.

- alpha:

  Dirichlet concentration parameters, none negative. A bin at zero is
  never drawn, and all zeros returns zeros.

## Value

Matrix of counts `[n_bins x n]`, each column summing to `N`.
