# Squeeze a probability onto the open unit interval

Maps values in \\\[0, 1\]\\ onto the open interval, so the conditional
composition likelihoods never evaluate `log(0)` or divide by zero. This
is the same as TMB's `squeeze()` (with `eps` equal to machine epsilon),
so the results match WHAM's OSA composition likelihoods.

## Usage

``` r
osa_squeeze(u)
```

## Arguments

- u:

  Probabilities in \\\[0, 1\]\\.

## Value

The input mapped into \\(eps, 1 - eps)\\.
