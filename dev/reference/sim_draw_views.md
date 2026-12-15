# Parameters each replicate's operating model is run with

Under `"conditional"`, every replicate uses the fitted parameters, so
only the data change. Under `"joint"`, each replicate's parameters are
drawn from the joint precision at the fitted parameter vector, so each
replicate has its own truth. A fit with no random effects uses the
inverse of the fixed effect covariance instead.

## Usage

``` r
sim_draw_views(
  sim_type,
  n_sims,
  fit_rep,
  parameters,
  mapping,
  sd_rep,
  random,
  obj
)
```

## Arguments

- sim_type:

  `"conditional"` or `"joint"`.

- n_sims:

  Number of replicates.

- fit_rep:

  Report list from the fitted model.

- parameters:

  Parameter list the model was built with.

- mapping:

  Mapping list the model was built with.

- sd_rep:

  `sdreport` object from the fitted model.

- random:

  Character vector of random effects.

- obj:

  Fitted model object, only needed under `"joint"`.

## Value

List with `reps` and `pars` (one per replicate) and `fit_pars` (the
fitted parameters).
