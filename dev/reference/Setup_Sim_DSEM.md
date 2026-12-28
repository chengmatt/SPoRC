# Set up dsem series in the operating model

Sets up dynamic structural equation model (dsem) series in a simulation
list, either from a fit or from scratch. From a fit, users supply `data`
and `pars`, and the operating model draws from the fitted arrows at
their estimates, either for every year or with the fitted years kept at
their estimates (`condition_on_fit = TRUE`). From scratch, users supply
`dsem_arrows` and `dsem_values`, and the operating model draws from
those arrows at those values, which is how a self-test sets its truth.

## Usage

``` r
Setup_Sim_DSEM(
  sim_list,
  data = NULL,
  pars = NULL,
  rep = NULL,
  dsem_cov_use = NULL,
  condition_on_fit = FALSE,
  dsem_arrows = NULL,
  dsem_values = NULL,
  pars_by_sim = NULL,
  rep_by_sim = NULL,
  dsem_processes = "rec",
  dsem_cov_mu = NULL,
  dsem_cov_obs_sd = NULL,
  dsem_cov_family = NULL,
  dsem_cov_tweedie_p = NULL,
  dsem_cov_link = NULL,
  mod_var_logscale = FALSE,
  dsem_variance = "conditional"
)
```

## Arguments

- sim_list:

  Simulation list from the `Setup_Sim_*` functions or
  [`condition_closed_loop_simulations`](https://chengmatt.github.io/SPoRC/dev/reference/condition_closed_loop_simulations.md).

- data:

  Data list from the fitted model, set up with
  [`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)
  (default = `NULL`, from scratch).

- pars:

  Parameter list at the fitted values, from
  [`get_optim_param_list`](https://chengmatt.github.io/SPoRC/dev/reference/get_optim_param_list.md)
  or `obj$env$parList()` (default = `NULL`, from scratch).

- rep:

  Report list from the fitted model (default = `NULL`). Required for a
  numbers at age series, whose innovations are taken from `NAA_pred`,
  and for a growth series under selectivity at length.

- dsem_cov_use:

  Indicator for the years each covariate is observed in the simulation
  `[n_yrs x n_covariates]` (default = `NULL`). By default, fitted years
  follow the fitted pattern and later years are all observed, or every
  year is observed from scratch.

- condition_on_fit:

  Whether fitted years are kept at their estimates and only later years
  are drawn (`TRUE`), or every year is drawn (`FALSE`) (default =
  `FALSE`).

- dsem_arrows:

  From scratch, the arrow lines naming covariates and deviation series,
  one per element or one per line of a string (default = `NULL`).

- dsem_values:

  From scratch, a named vector with the value of every arrow parameter,
  sds on the natural scale, e.g.,
  `c(b_env = 0.5, rho_env = 0.6, sd_env = 1, sd_rec = 0.8)` (default =
  `NULL`).

- pars_by_sim:

  List of parameter lists, one per replicate, so the fitted years use
  each replicate's own draw (default = `NULL`, `pars` for all).

- rep_by_sim:

  List of report lists, one per replicate, used with `pars_by_sim`
  (default = `NULL`, `rep` for all).

- dsem_processes:

  From scratch, the processes the arrows can name, in any combination
  (default = `"rec"`). Options:

  - `"rec"`: Recruitment deviations

  - `"NAA"`: Numbers at age

  - `"fish_q"`: Fishery catchability

  - `"srv_q"`: Survey catchability

- dsem_cov_mu:

  From scratch, a named vector of covariate means, one per covariate
  (default = `NULL`, zero).

- dsem_cov_obs_sd:

  From scratch, a named vector of each covariate's observation error on
  its family's scale, which is the sd for `"normal"`, the CV for
  `"gamma"`, the log-scale sd for `"lognormal"` and the dispersion for
  `"tweedie"` (default = `NULL`, `NA`, observed without error).

- dsem_cov_family:

  From scratch, a named vector of the family each covariate's
  observations are drawn from, as `dsem_family` in
  [`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)
  (default = `NULL`, `"normal"` where `dsem_cov_obs_sd` is given and
  `"fixed"` otherwise). Options:

  - `"fixed"`: Observed without error

  - `"normal"`: Normal

  - `"bernoulli"`: 0/1 observations

  - `"poisson"`: Counts

  - `"gamma"`: Positive values

  - `"lognormal"`: Positive values

  - `"tweedie"`: Non-negative values with zeros

  - `"gaussian_fixed_sd"`: Normal, with one known sd from
    `dsem_cov_obs_sd` for every year

  Under a link other than the identity, `dsem_cov_mu` and the arrows are
  on the link scale.

- dsem_cov_tweedie_p:

  From scratch, a named vector of tweedie powers between 1 and 2
  (default = `NULL`, `1.5`).

- dsem_cov_link:

  From scratch, a named vector of links, `"identity"`, `"log"`,
  `"logit"` or `"cloglog"`, as `dsem_link` in
  [`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)
  (default = `NULL`, each family's own).

- mod_var_logscale:

  From scratch, whether a moderated sd is the exponential of its series,
  passed to
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md)
  (default = `FALSE`).

- dsem_variance:

  From scratch, what an sd line means, passed to
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md)
  as `variance` (default = `"conditional"`). Options:

  - `"conditional"`: The innovation sd

  - `"diagonal"`, `"marginal"`: The series' marginal sd

  From a fit, the data list's setting is used.

## Value

Updated `sim_list` with the dsem arrows, values and observation pattern,
and the deviation arrays and growth or movement arguments the operating
model needs.

## Details

Each linked series is written into the array the operating model reads:

- Recruitment into `ln_RecDevs`. Linking recruitment also replaces
  `ln_sigmaR` with the series' marginal sd under the arrows, so the
  initial age deviations are drawn at the same sd the fit assumes. A
  moderated variance arrow on recruitment leaves `ln_sigmaR` as given

- Catchability into `ln_fish_q_devs` or `ln_srv_q_devs`, which scale the
  block mean catchability in
  [`draw_sim_q_devs`](https://chengmatt.github.io/SPoRC/dev/reference/draw_sim_q_devs.md)

- Numbers at age into `naa_eta_all`, as the log state minus its
  deterministic prediction

- Growth and movement into arrays built here (fitted years at their
  estimates and later years at zero), after which the fit's `Get_Growth`
  or `Get_Movement` is rerun for each replicate. Cohort growth
  (`growth_tv_type = 1`) is advanced one year at a time in
  [`run_annual_cycle`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md)

From scratch, only recruitment, numbers at age and catchability can be
linked. A numbers at age series needs
[`Setup_Sim_NAA_state`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_NAA_state.md)
called first, and a catchability series needs its fleet set to `"dsem"`
in
[`Setup_Sim_q_devs`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_q_devs.md).

## References

Thorson, J. T., Andrews, A. G., Essington, T. E., and Large, S. I. 2024.
Dynamic structural equation models synthesize ecosystem dynamics
constrained by ecological mechanisms. Methods in Ecology and Evolution,
15: 744-755.
[doi:10.1111/2041-210X.14289](https://doi.org/10.1111/2041-210X.14289)

Thorson, J. T. dsem: Dynamic structural equation models. R package.
<https://james-thorson-noaa.github.io/dsem/>

## See also

[`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)
