# Set the priors for self-test refits

Prior means are not redrawn with the observations, so a prior the fit
sits away from pulls every replicate back toward it. This sets the refit
priors following `prior_means`:

- `"assessment"`: Priors as given in the assessment

- `"truth"`: The mean of each catchability, natural mortality,
  steepness, R0 and selectivity prior is moved to the replicate's true
  value, with its sd kept. The mode of each Dirichlet (movement,
  recruitment apportionment) and mean and sd beta (stray rate, tag
  reporting rate) is moved there, with its concentration kept (see
  [`dirichlet_mode_at`](https://chengmatt.github.io/SPoRC/dev/reference/dirichlet_mode_at.md)
  and
  [`beta_mode_at`](https://chengmatt.github.io/SPoRC/dev/reference/beta_mode_at.md))

- `"off"`: All priors turned off, which leaves a parameter that only a
  prior identifies unidentified

A Dirichlet or beta with no interior mode is left as given, as is the
symmetric beta on the tag reporting rate. Under `prior_jacobian = 1`,
the prior together with its Jacobian has no gradient at the true value.

## Usage

``` r
self_test_priors(data, prior_means, pars, rep)
```

## Arguments

- data:

  Data list from the fitted model.

- prior_means:

  `"assessment"`, `"truth"` or `"off"`.

- pars:

  Parameter list the replicate was simulated from.

- rep:

  Report list the replicate was simulated from.

## Value

`data` with its priors set.
