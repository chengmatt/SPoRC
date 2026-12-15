# Process error log likelihood of a deviation surface

Log likelihood of deviations by year and a second dimension (bins for
selectivity, ages for semi-parametric growth, or a single column for a
time-varying growth parameter) under iid, random walk, 3D GMRF or
separable 2D AR(1) process error. Returned on the positive scale and
negated by the caller.

## Usage

``` r
Get_PE_loglik(
  PE_model,
  PE_pars,
  ln_devs,
  map_sel_devs,
  map_sel_devs_full,
  min_sel_devs_shared_bins,
  rw_init_sigma = 5
)
```

## Arguments

- PE_model:

  Process error structure. Options:

  - `1`: iid

  - `2`: Random walk

  - `3`: 3D GMRF, marginal variance

  - `4`: 3D GMRF, conditional variance

  - `5`: Separable 2D AR(1) over bins and years

- PE_pars:

  Process error parameters `[1 x n_pars x n_sexes x 1]`. Models `1` and
  `2` use a log standard deviation for each bin. Models `3` and `4` use
  the partial correlations by bin, year and cohort (indices 1 to 3, used
  untransformed) and a log variance (index 4). Model `5` uses the bin
  and year correlations (indices 1 and 2, back-transformed with
  [`rho_trans`](https://chengmatt.github.io/SPoRC/dev/reference/rho_trans.md))
  and a log standard deviation (index 4).

- ln_devs:

  Deviations `[1 x n_yrs x n_bins x n_sexes x 1]`, log scale.

- map_sel_devs:

  Map of the deviations of this unit, by year, bin and sex. Shared
  deviations have the same value, and `NA` deviations are fixed and not
  penalized.

- map_sel_devs_full:

  The same map over every unit this penalty is evaluated for (regions
  for selectivity, populations by region for growth), with unit as the
  first dimension. A deviation shared over `n` units has its penalty
  divided by `n`, so it is only penalized once.

- min_sel_devs_shared_bins:

  Reference bin of each shared deviation group, used by models `3` to
  `5` (`1:n_bins` when bins are not shared).

- rw_init_sigma:

  Standard deviation of the first year of a random walk (default = `5`,
  effectively unconstrained). `NA` starts the walk at zero with its own
  sigma.

## Value

Log likelihood (positive scale).
