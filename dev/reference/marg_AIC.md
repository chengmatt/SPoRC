# Compute marginal AIC

Computes \\\mathrm{AIC} = p k + 2 \ell + 2k(k+1)/(n-k-1)\\, where \\k\\
is the number of estimated parameters, \\\ell\\ is the negative log
likelihood at the optimum, \\p\\ is the penalty per parameter, and \\n\\
is the sample size. With `n = Inf`, the last term is zero and this is
the usual marginal AIC.

## Usage

``` r
marg_AIC(opt, p = 2, n = Inf)
```

## Arguments

- opt:

  Output of `nlminb` (with `$par` and `$objective`) or `optim` (with
  `$par` and `$value`).

- p:

  Penalty per estimated parameter (default = `2`).

- n:

  Sample size for the small sample correction (default = `Inf`, no
  correction).

## Value

The AIC value (AICc when `n` is finite).
