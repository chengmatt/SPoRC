# Dirichlet-multinomial log likelihood

Dirichlet-multinomial following the parameterization of Thorson et al.
(2017), with concentration \\\alpha_k = \theta N \hat{p}\_k\\ and
\\\theta = \exp(\ln\theta)\\. The effective sample size is \\(1 + \theta
N) / (1 + \theta)\\, which approaches \\N\\ as \\\theta\\ gets large.
Non-integer counts are allowed.

## Usage

``` r
ddirmult(obs, pred, Ntotal, ln_theta, give_log = TRUE)
```

## Arguments

- obs:

  Observed proportions, length \\K\\.

- pred:

  Predicted proportions, length \\K\\, summing to one.

- Ntotal:

  Input sample size \\N\\.

- ln_theta:

  Overdispersion parameter, log scale.

- give_log:

  Whether to return the log likelihood (default = `TRUE`).

## Value

The log likelihood (or the likelihood when `give_log = FALSE`).
