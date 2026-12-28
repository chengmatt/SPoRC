# Set up a dynamic structural equation model on deviation processes

Links deviation processes (recruitment, numbers at age, growth, movement
and catchability) and covariate time series through a dynamic structural
equation model (dsem) written as arrow and lag lines. The deviations and
covariates become the columns of one year by series grid, and a linked
series takes its penalty from the dsem density instead of its own. Fit
with `random = c(<linked arrays>, "dsem_x")` in
[`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).
The model and its notation were developed by Thorson et al. (2024) in
the `dsem` package, which should be cited when this function is used.

## Usage

``` r
Setup_Mod_DSEM(
  input_list,
  dsem_arrows,
  dsem_data,
  dsem_processes = NULL,
  dsem_family = NULL,
  dsem_link = NULL,
  dsem_fixed_sd = NULL,
  dsem_mu_spec = "zero",
  covs = NULL,
  dsem_delta0_spec = "none",
  mod_var_logscale = FALSE,
  dsem_variance = "conditional"
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- dsem_arrows:

  Arrow lines in the form read by
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md),
  as a character vector with one arrow per element or a string with one
  arrow per line (required). Deviation series are named for their
  process and every index dimension, such as `rec`, `rec_Pop_1_Region_2`
  or `NAA_Pop_1_Region_1_Seas_1_Age_3_Sex_1` (see
  [`dsem_series`](https://chengmatt.github.io/SPoRC/dev/reference/dsem_series.md)),
  and covariates by the columns of `dsem_data`. A name of `NA` with a
  value in the fourth field fixes an arrow (an sd on the natural scale),
  so a parameter shared by several arrows is fixed by writing the value
  on each of them.

- dsem_data:

  Covariate data frame with a `year` column and one column per
  covariate, `NA` where a covariate is not observed (required). Use
  `NULL` for a dsem among deviation series alone.

- dsem_processes:

  Processes whose series the arrows may name (default = `NULL`, the
  processes whose setup function declared `"dsem"`, or `"rec"` when none
  did). Options:

  - `"rec"`: `RecDevs_model` in
    [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md)

  - `"NAA"`: `NAA_re` in
    [`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md)

  - `"growth"`: `growth_tv_model` in
    [`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md)

  - `"growth_semipar"`: `growth_semipar` in
    [`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md)

  - `"move"`: `move_year_re` in
    [`Setup_Mod_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md)

  - `"fish_q"`: `fish_q_model` in
    [`Setup_Mod_Fishsel_and_Q`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md)

  - `"srv_q"`: `srv_q_model` in
    [`Setup_Mod_Srvsel_and_Q`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md)

  A declared process needs every series with an estimated cell in the
  arrows, since its own penalty is turned off, while a process linked
  without a declaration keeps its penalty on the cells left out. A cell
  mapped off inside a linked series is read at its fixed starting value
  (refused for recruitment), and under CTMC movement a
  `preference_formula` term that varies over years is refused once a
  movement series is linked.

- dsem_family:

  Distribution of each covariate's observations given its grid cells, as
  a named character vector with one entry per covariate (default =
  `NULL`, `"fixed"` for every covariate). Options:

  - `"fixed"`: An observed year is the cell itself, and a missing year
    is latent

  - `"normal"` or `"gaussian"`: Normal about the cell with sd
    `exp(ln_dsem_obs_sd)`, with every year latent

  - `"bernoulli"` or `"binomial"`: 0/1 observations, with the cell the
    logit of the probability

  - `"poisson"`: Counts, with the cell the log mean

  - `"gamma"`: Positive values, with the cell the log mean and
    `exp(ln_dsem_obs_sd)` the CV

  - `"gaussian_fixed_sd"`: Normal about the cell, with a known sd for
    each observed year from `dsem_fixed_sd`

  - `"lognormal"`: Positive values, with the cell the log median and
    `exp(ln_dsem_obs_sd)` the log-scale sd

  - `"tweedie"`: Non-negative values including zeros, with the cell the
    log mean, `exp(ln_dsem_obs_sd)` the dispersion, and a power between
    1 and 2 from `logit_dsem_tweedie_p` (starting at 1.5)

  Under a link other than the identity, the arrows, the means and the
  grid are all on the link scale, and every latent cell starts at the
  series mean.

- dsem_link:

  Link from each covariate's cell to the mean of its observations, as a
  named character vector with one entry per covariate (default = `NULL`,
  identity for `"fixed"`, `"normal"` and `"gaussian_fixed_sd"`, logit
  for `"bernoulli"`, and log for the rest). Options are `"identity"`,
  `"log"`, `"logit"` and `"cloglog"`. A link applies whatever the
  family, so a Poisson under the identity link can have a negative mean.

- dsem_fixed_sd:

  Known observation sd of each `"gaussian_fixed_sd"` covariate, as a
  data frame with a `year` column and one column per such covariate
  (default = `NULL`). Needed on every observed year of those covariates.

- dsem_mu_spec:

  How the covariate means are set (default = `"zero"`). Options:

  - `"zero"`: Identity-link covariates fixed at zero, and the others
    fixed at their observed means

  - `"fix"`: Every mean fixed at its observed mean

  - `"est"`: Every mean estimated

  - A character vector of covariate names: Only those means estimated

  - A named numeric vector: Those means fixed at the values given, and
    the rest at their observed means

  A linked series' mean is always zero. Under `"zero"`, an identity-link
  covariate should be centered first (or use `"fix"`), and a warning is
  given when its observed mean is further from zero than its spread.

- covs:

  Groups of series whose innovations may covary, passed to
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md)
  (default = `NULL`).

- dsem_delta0_spec:

  Series whose first-year offset is estimated (default = `"none"`).
  Options are `"none"`, `"est"` (every series), or a character vector of
  series names.

- mod_var_logscale:

  Whether a moderated sd is the exponential of its moderating series,
  passed to
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md)
  (default = `FALSE`).

- dsem_variance:

  What each sd line means, passed to
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md)
  as `variance` (default = `"conditional"`). Options:

  - `"conditional"`: The innovation sd

  - `"diagonal"`: The marginal sd of the series, solved as if the
    innovations were independent

  - `"marginal"`: The marginal sd of the series, keeping the innovation
    correlations from the covariance lines

  The two marginal forms only differ with covariance lines, and cannot
  be used with a random walk, since its paths alone push a cell past any
  fixed spread after the first year.

## Value

Updated `input_list` with dsem data, parameters (`dsem_beta`,
`ln_dsem_sd`, `dsem_mu`, `dsem_x`, `ln_dsem_obs_sd`,
`logit_dsem_tweedie_p` and `dsem_delta0`) and mapping.

## Details

Note that a linked recruitment deviation is a random effect, and takes
the full lognormal correction whenever its own penalty would, where its
mean drops by half its variance under the arrows
([`get_dsem_margvar`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_margvar.md)).
A bias ramp of zero means no correction, and a nonzero ramp on a linked
year is refused.

## References

Thorson, J. T., Andrews, A. G., Essington, T. E., and Large, S. I. 2024.
Dynamic structural equation models synthesize ecosystem dynamics
constrained by ecological mechanisms. Methods in Ecology and Evolution,
15: 744-755.
[doi:10.1111/2041-210X.14289](https://doi.org/10.1111/2041-210X.14289)

Thorson, J. T., and Kristensen, K. 2026. Ecological examples of
nonstationarity, nonlinearity and statistical interactions in dynamic
structural equation models. Methods in Ecology and Evolution, 17:
2510-2523.
[doi:10.1111/2041-210x.70334](https://doi.org/10.1111/2041-210x.70334)

Thorson, J. T. dsem: Dynamic structural equation models. R package.
<https://james-thorson-noaa.github.io/dsem/>

## See also

[`dsem_estimates`](https://chengmatt.github.io/SPoRC/dev/reference/dsem_estimates.md),
[`dsem_total_effect`](https://chengmatt.github.io/SPoRC/dev/reference/dsem_total_effect.md),
[`plot_dsem_dag`](https://chengmatt.github.io/SPoRC/dev/reference/plot_dsem_dag.md)
