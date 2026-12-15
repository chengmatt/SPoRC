# Fit a SPoRC RTMB model

Builds the RTMB model with `RTMB::MakeADFun`, optimizes it with
[`stats::nlminb`](https://rdrr.io/r/stats/nlminb.html), and then takes
Newton steps to bring the gradients down. The model report is evaluated
at the best parameter vector (`obj$env$last.par.best`) and attached to
the returned object.

## Usage

``` r
fit_model(
  data,
  parameters,
  mapping,
  random = NULL,
  newton_loops = 3,
  newton_hessian = "exact",
  silent = FALSE,
  do_optim = TRUE,
  nlminb_control = list(iter.max = 1e+05, eval.max = 1e+05, rel.tol = 1e-12),
  lower = NULL,
  upper = NULL,
  model = SPoRC_rtmb,
  do_sdrep = FALSE,
  post_optim_sanity_checks_control = list(gradient_tol = 0.001, se_tol = 100, corr_tol =
    0.99),
  tape_config = NULL,
  tmb_config = NULL,
  ...
)
```

## Arguments

- data:

  Data list from the `Setup_Mod_*` functions (`input_list$data`).

- parameters:

  Parameter list of starting values (`input_list$par`).

- mapping:

  Mapping list of the parameters that are fixed or shared
  (`input_list$map`).

- random:

  Names of the parameters integrated out as random effects (default =
  `NULL`, a fixed effects model).

- newton_loops:

  Number of Newton steps taken after `nlminb` to bring the gradients
  down (default = `3`). A step that would raise the largest absolute
  gradient is not taken and the steps stop there. If a step fails, or
  the Hessian is not finite (generally in a model that has not
  converged), the steps also stop without a message, and the solution
  before that step is kept.

- newton_hessian:

  How the Hessian for each Newton step is computed (default =
  `"exact"`). Options:

  - `"exact"`: The exact Hessian (`obj$he`) for a fixed effects model,
    or [`optimHess`](https://rdrr.io/r/stats/optim.html) on the gradient
    when `random` is set

  - `"diff"`: [`optimHess`](https://rdrr.io/r/stats/optim.html) on the
    gradient, for models whose exact Hessian is too large to build. In
    place of a Newton step, `nlminb` is rerun with the parameters
    rescaled by the Cholesky factor of the inverse Hessian

  The last Hessian is returned as `$hessian`, which can be passed to
  `RTMB::sdreport(obj, hessian.fixed = obj$hessian)`.

- silent:

  Whether RTMB and optimizer output is suppressed (default = `FALSE`).

- do_optim:

  Whether the model is optimized (default = `TRUE`). If `FALSE`, the
  model is built and returned at the starting values without `nlminb` or
  Newton steps.

- nlminb_control:

  List of controls passed to
  [`stats::nlminb`](https://rdrr.io/r/stats/nlminb.html) (default =
  `list(iter.max = 1e5, eval.max = 1e5, rel.tol = 1e-12)`).

- lower:

  Lower bounds for the estimated parameters (`obj$par`, after mapping
  and without the random effects), passed to `nlminb` and used to bound
  each Newton step (default = `NULL`, no lower bounds).

- upper:

  Upper bounds for the estimated parameters, passed to `nlminb` and used
  to bound each Newton step (default = `NULL`, no upper bounds).

- model:

  Model function of the form `function(pars, data)` (default =
  [`SPoRC_rtmb`](https://chengmatt.github.io/SPoRC/dev/reference/SPoRC_rtmb.md)).
  Other RTMB models can be fit with the same optimization and Newton
  steps. A `data` list without the dimensions from
  [`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md)
  (`years`, `n_regions`, `ages`, `lens`, `n_sexes`, `n_fish_fleets` and
  `n_srv_fleets`) is taken as such a model, and the SPoRC setup steps
  (filling in movement and tagging when they are not set up, and
  updating the copies of the mapping kept in `data`) are skipped.

- do_sdrep:

  Whether `RTMB::sdreport` is run at the estimates and checked with
  [`post_optim_sanity_checks`](https://chengmatt.github.io/SPoRC/dev/reference/post_optim_sanity_checks.md)
  (default = `FALSE`). Note that `sdreport` differences the gradient for
  its Hessian, so on a poorly conditioned fit it can report a Hessian
  that is not positive definite. Rerunning it as
  `RTMB::sdreport(obj, hessian.fixed = obj$he())` shows whether this is
  a real failure.

- post_optim_sanity_checks_control:

  List of tolerances passed to
  [`post_optim_sanity_checks`](https://chengmatt.github.io/SPoRC/dev/reference/post_optim_sanity_checks.md)
  when `do_sdrep = TRUE` (default =
  `list(gradient_tol = 1e-3, se_tol = 100, corr_tol = 0.99)`):

  - `gradient_tol`: Largest absolute gradient

  - `se_tol`: Largest standard error

  - `corr_tol`: Largest absolute correlation between two parameters

  Tolerances left out take their defaults, and any other name stops with
  an error. The checks print their messages whatever `silent` is set to.

- tape_config:

  List of settings for how RTMB records the model, passed to
  [`RTMB::TapeConfig()`](https://rdrr.io/pkg/RTMB/man/Tape.html) before
  it is built (default = `NULL`, the session's settings are left as they
  are). Each element is a single string, and `"NA"` leaves it as set:

  - `vectorize`: `"enable"` records arithmetic, math functions, sums and
    sparse matrix products once per vector rather than once per element.
    `"disable"` is RTMB's default

  - `atomic`: `"enable"` records each matrix product as one operation.
    `"disable"` records matrix products and multivariate normal
    densities element by element (RTMB's default does this for the
    products only)

  - `comparison`: What happens when the model compares two quantities it
    is differentiating. `"forbid"` (RTMB's default) stops with an error,
    `"tape"` records the comparison, and `"allow"` (for testing only)
    decides it once at the starting values

  Each setting gives the same objective and gradient. With `random` set,
  `vectorize = "enable"` (and `atomic = "enable"` when one product spans
  many random effects) makes the random effects Hessian dense and each
  Laplace gradient several times slower, so a fit should be timed both
  ways before keeping either.

- tmb_config:

  List of TMB settings passed to `TMB::config(..., DLL = "RTMB")` before
  the model is built (default = `NULL`, the settings are left as they
  are). Any name returned by `TMB::config(DLL = "RTMB")` is allowed,
  each a single 0 or 1 (or a count for `nthreads`). The ones that change
  a fit:

  - `tmbad.sparse_hessian_compress` (default `0`): `1` compresses the
    sparse random effects Hessian, which uses less memory but can be
    slower. Only used when `random` is set

  - `tmbad.atomic_sparse_log_determinant` (default `1`): `0` computes
    the Laplace log determinant from the plain factorization, which has
    second derivatives.
    [`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)
    sets `0` itself when a moderated arrow needs it, and setting `1`
    then gives NaN

  - `optimize.instantly` (default `1`): `0` keeps every recorded
    operation in order, which is slower but lets each be traced to the
    line that recorded it

  Both `tape_config` and `tmb_config` apply to the model builds, Newton
  steps and `sdreport` within `fit_model`, and the previous settings are
  restored on exit. Note that
  [`do_retrospective`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md),
  [`do_jitter`](https://chengmatt.github.io/SPoRC/dev/reference/do_jitter.md)
  and
  [`do_likelihood_profile`](https://chengmatt.github.io/SPoRC/dev/reference/do_likelihood_profile.md)
  do not reuse these settings when they refit the model.

- ...:

  Additional arguments passed to `RTMB::MakeADFun`.

## Value

The RTMB `MakeADFun` object, of class `sporc_fit` (with `print`,
`summary` and `plot` methods, see
[`sporc_fit`](https://chengmatt.github.io/SPoRC/dev/reference/sporc_fit.md)),
with these elements added:

- `optim`:

  The `nlminb` output, with the bounds used (`lower`, `upper`) and the
  gradient at the estimates (`gradient`)

- `rep`:

  The model report at `obj$env$last.par.best`. With `random` set, `jnLL`
  is at the random effects mode, and `marginal_nLL` (the marginal
  negative log likelihood the fit minimized) and `laplace_nLL`
  (`marginal_nLL` minus `jnLL`) are added

- `data`, `parameters`, `mapping`, `random`:

  The inputs used to build the model

- `provenance`:

  Package version and commit that built the fit, see
  [`fit_provenance`](https://chengmatt.github.io/SPoRC/dev/reference/fit_provenance.md)

- `hessian`:

  Hessian from the last Newton step (`NULL` if none was taken)

- `sd_rep`:

  The `sdreport` (only under `do_sdrep = TRUE`)

- `post_optim_sanity_checks`:

  `TRUE` if every check passed and `FALSE` otherwise (only under
  `do_sdrep = TRUE`)

## Details

When a projection is set up with
[`Setup_Mod_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Projection.md),
the model is first fit with the projection turned off, since the
projection adds nothing to the likelihood, and is then rebuilt at the
estimates with the projection turned on. This way, any harvest control
rule or catch cap in the projection is evaluated at the estimated stock
rather than the starting values, and `do_sdrep = TRUE` also gives
standard errors for the projected quantities.

## See also

Other Utility:
[`get_logistN_Sigma()`](https://chengmatt.github.io/SPoRC/dev/reference/get_logistN_Sigma.md),
[`get_par_est_info()`](https://chengmatt.github.io/SPoRC/dev/reference/get_par_est_info.md),
[`label_dims()`](https://chengmatt.github.io/SPoRC/dev/reference/label_dims.md),
[`post_optim_sanity_checks()`](https://chengmatt.github.io/SPoRC/dev/reference/post_optim_sanity_checks.md),
[`rho_trans()`](https://chengmatt.github.io/SPoRC/dev/reference/rho_trans.md),
[`set_data_indicator_unused()`](https://chengmatt.github.io/SPoRC/dev/reference/set_data_indicator_unused.md),
[`sporc_fit`](https://chengmatt.github.io/SPoRC/dev/reference/sporc_fit.md)

## Examples

``` r
if (FALSE) { # \dontrun{
obj <- fit_model(data, parameters, mapping, random = NULL, newton_loops = 3)
obj$rep$SSB
} # }
```
