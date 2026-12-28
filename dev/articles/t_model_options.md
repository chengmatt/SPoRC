# Overview of Model Options

SPoRC models are assembled through a pipeline of `Setup_Mod_*` functions
(for the estimation model) and `Setup_Sim_*` functions (for the
operating model / simulation). Each function appends to an `input_list`
(or `sim_list`) that accumulates data, parameter starting values, and
RTMB factor maps. This vignette catalogs every user-facing option across
that pipeline. Where both an integer code and a string alias exist,
either is accepted. Strings are generally preferred for readability.
When `n_sexes > 1`, the first sex index is always female. When
`n_pop > 1`, populations follow the order in which they are defined.
Throughout this document, the notation `[p × r × y × τ × a × s]` is
shorthand for array dimensions: population, region, year, seasons, age,
sex.

## Parameter sharing conventions

Many hyperparameters (process error standard deviations, catchability,
natural mortality, tag reporting rates, …) are controlled by a `_spec`
string that says whether a parameter is estimated for every level of a
dimension, shared across some dimensions, or fixed. For a hyperparameter
varying across region (`r`), season (`seas`) and fleet (`f`), the
accepted strings are:

| String | Meaning |
|----|----|
| `"est_all"` | Independent parameter for every combination of dimensions |
| `"est_shared_r"` | Shared across regions; independent per remaining dimension |
| `"est_shared_seas"` | Shared across seasons |
| `"est_shared_f"` | Shared across fleets |
| `"est_shared_r_seas"`, `"est_shared_r_f"`, `"est_shared_seas_f"` | Shared across the named pair of dimensions |
| `"est_shared_r_seas_f"` | A single parameter shared across everything |
| `"fix"` | Kept at its starting value (not estimated) |

Which dimensions are available depends on the parameter
(e.g. `sigmaC_spec` also has a `y` (year) dimension). `sigmaF_spec`,
`sigmaC_spec`, `sigmaR_spec`, and `Fdev_rho_spec` all follow this
convention. Selectivity’s `fish_fixed_sel_pars_spec`,
`fishsel_pe_pars_spec` and `fish_sel_devs_spec` (and their retention and
survey versions) also accept `"est_shared_f_<n>"`, which copies the
sharing structure of fleet `<n>`.

------------------------------------------------------------------------

## How arguments are named

Most argument names are built from a handful of stems, so a name can
usually be worked out rather than looked up.

#### A data source’s three arrays

Every observed data source is supplied as three arrays, which differ
only in the prefix.

| Prefix | Has                                                    |
|--------|--------------------------------------------------------|
| `Obs`  | The observations                                       |
| `Use`  | A 0/1 flag per cell, saying which observations are fit |
| `ISS_` | Input sample size, for composition data sources        |

For example, the fishery age compositions are `ObsFishAgeComps`,
`UseFishAgeComps` and `ISS_FishAgeComps`, and the survey versions swap
`Fish` for `Srv`. An `_SE` suffix holds observation error where a data
source reports its own (`ObsSrvIdx_SE`). Setting the `Use` flags to zero
turns a data source off without removing it from the model.

#### How a data source is configured

Four suffixes appear on nearly every data source.

| Suffix | Chooses |
|----|----|
| `_Type` | How the observation is split across regions and sexes: `"agg"`, `"spltRaggS"`, `"aggRspltS"`, `"spltRspltS"` for at-age data sources; `"agg"`, `"spltRspltS"`, `"spltRjntS"`, `"none"` for compositions |
| `_LikeType` | The likelihood: `"lognormal"`/`"normal"` for indices, or the composition families |
| `_sigma_form` | Where observation error comes from: `"none"`, `"data"`, `"est_additive"`, `"est_quadrature"` |
| `_spec` | How a parameter is shared or fixed across dimensions, following the sharing conventions above |

A `_Type` that changes part way through a series is given with a year
and fleet specification (`"agg_Year_1-terminal_Fleet_1"`), where the
years are indices of the year vector rather than calendar years and the
last may be `"terminal"`. Every year of every fleet needs an entry, and
later entries overwrite earlier ones where they overlap. Composition and
CAAL `_Type` strings must always include the range, while at-age `_Type`
strings also accept a bare setting (one for every fleet, or one per
fleet).

#### Age-disaggregated observations

`AA` marks an age-disaggregated data source, fit age by age rather than
as a total (`ObsCatch` against `ObsCatchAA`, with `CatchAA_Type`,
`CatchAA_LikeType`, `CatchAA_sigma_form` and `sigmaCAA_spec`). A fleet
fits one or the other, not both. `_pop` marks the population-specific
version of a data source (`ObsSrvIdx` and `ObsSrvIdx_pop`, `Wt_SrvIdx`
and `Wt_SrvIdx_pop`, `rho_srv_idx_spec` and `rho_srv_idx_pop_spec`),
which has no effect in a single-population model. The two can be
combined, as in `ObsCatchAA_pop_SE`.

#### Example: survey age compositions

| Name | Role |
|----|----|
| `ObsSrvAgeComps`, `UseSrvAgeComps`, `ISS_SrvAgeComps` | The data |
| `SrvAgeComps_Type`, `SrvAgeComps_LikeType` | Structure and likelihood |
| `Wt_SrvAgeComps` | Weight |
| `ObsSrvAgeComps_pop`, `UseSrvAgeComps_pop`, `ISS_SrvAgeComps_pop` | Population-specific data |
| `SrvAgeComps_pop_Type`, `SrvAgeComps_pop_LikeType`, `Wt_SrvAgeComps_pop` | Its configuration and weight |

The remaining stems follow the same pattern: `_key` supplies a mapping
matrix, `_blocks` a time-blocking string, `rho_*_spec` and
`AgeObsCorr_*` the correlation across ages, and `Wt_*` the likelihood
weight. Where a setting has a fixed set of values, passing an invalid
string returns an error that lists them.

------------------------------------------------------------------------

## Spatial and Demographic Structure

Everything starts with
[`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md)
(estimation model) or
[`Setup_Sim_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md)
(operating model; simulation). These functions define the skeleton that
every subsequent setup call validates against.

Core dimensions

| Argument | Type | Description |
|----|----|----|
| `years` | integer vector | Calendar years included in the assessment (length determines $`n_y`$) |
| `ages` | integer vector | Modeled age classes; the final element is the plus group |
| `lens` | numeric vector or `NULL` | Length-bin midpoints; `NULL` disables length-based features |
| `n_regions` | integer | Spatial regions |
| `n_sexes` | integer | `1` (aggregated) or `2` (sex-structured) |
| `n_fish_fleets` | integer | Fishery fleets |
| `n_srv_fleets` | integer | Survey fleets |

Multi-population structure

SPoRC decouples biological populations from spatial regions. Populations
have their own stock-recruit dynamics and natal assignment; regions
define the arena through which all populations move.

| Argument | Type | Description |
|----|----|----|
| `n_pop` | integer | Number of biological populations (default `1`) |
| `natal_region` | integer vector (length `n_pop`) | Maps each population to its home region. Inferred when `n_pop == n_regions` (one-to-one) or `n_regions == 1`, and must be supplied otherwise |

When `n_pop > n_regions`, multiple populations share a natal region, a
contingent-population or mixed-stock structure. When
`n_pop < n_regions`, the model represents a single population spread
across more regions than there are spawning origins.

Seasonal sub-stepping

| Argument | Type | Description |
|----|----|----|
| `n_seas` | integer | Seasons per year (default `1`) |
| `seasdur` | numeric vector (length `n_seas`) | Duration of each season as a fraction of the year (must sum to 1). Defaults to equal-length seasons |

Within each year, processes execute in sequence: recruitment → movement
→ mortality (with age advancement at the end of the final season).

Other dimension controls (EM only)

| Argument | Description |
|----|----|
| `n_proj_yrs_devs` | Number of projection years to allocate for deviation parameters (recruitment, movement, selectivity, catchability, growth, and the numbers at age state). Default `0` |
| `store_config` | If `TRUE`, archives all `Setup_Mod_*` arguments inside `input_list$config` for reproducibility |

Additional simulation dimensions (OM only)

| Argument | Description |
|----|----|
| `n_sims` | Number of Monte Carlo replicates |
| `n_yrs` | Projection horizon (years) |
| `n_obs_ages` | Number of observed age bins (can differ from `n_ages` when compositions pool ages differently) |
| `run_feedback` | `TRUE` for closed-loop MSE; `FALSE` (default) for open-loop simulation |
| `feedback_start_yr` | First year of feedback when `run_feedback = TRUE` |

------------------------------------------------------------------------

## Population Initialization

Controlled via
[`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md)
and
[`Setup_Sim_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md).
In the estimation model, the initial abundance is set by four questions,
each with its own argument:

| Question | Argument | Options |
|----|----|----|
| How is the equilibrium solved? | `init_age_strc` | `"iterative"`, `"scalar_no_move"`, `"matrix"` (default), `"scalar_plus_only"` |
| How is the initial abundance estimated? | `InitDevs_type` | `"equil"`, `"devs"` (default), `"free"` |
| Which ages have a deviation? | `InitDevs_ages` | `"no_plus"`, `"all"`, or shared ages |
| Are the deviations penalized? | `Use_InitDevs_pen` | `0` or `1` |

Sharing across populations and regions is set by `InitDevs_spec`, and
across sexes by `InitDevs_sex_spec` (see [Recruitment and Initial age
deviations](#recruitment-and-initial-age-deviations)).

SPoRC offers four methods for deriving equilibrium numbers-at-age. The
equilibrium methods project a constant recruitment ($`R_0`$, or
`ln_rinit` when `use_rinit = 1`) through seasonal mortality, fishing,
and (optionally) movement until the age structure stabilizes. After the
equilibrium is computed, multiplicative log-scale initial deviations
(`ln_InitDevs`) are applied to ages $`2, \ldots, A`$. When
`use_rinit = 1`, `ln_rinit` is treated as median recruitment and
bias-corrected,
$`\zeta_{p,r}\,\text{rinit}_p\exp(-\sigma_{\text{Rec,early}}^2/2)`$, as
is done in the operating model.

#### Equilibrium solution method (`init_age_strc`)

| Value | String | How the equilibrium is solved |
|----|----|----|
| 0 | `"iterative"` | Iterates the full seasonal cycle $`n_\text{ages} \times 10`$ times |
| 1 | `"scalar_no_move"` | Closed-form geometric series assuming no movement at any age. Plus group: $`N_{A^+} = N_{A-1} e^{-Z_{A-1}} / (1 - e^{-Z_{A^+}})`$ |
| 2 | `"matrix"` | Builds seasonal transition matrices $`\mathbf{T}_a = \prod_\tau \mathbf{M}_{a,\tau} \mathbf{S}_{a,\tau}`$ that combine movement and survival, then solves $`\mathbf{N}_{A^+} = (\mathbf{I} - \mathbf{T}_{A^+})^{-1} \mathbf{T}_{A-1} \mathbf{N}_{A-1}`$. Default |
| 3 | `"scalar_plus_only"` | The matrix approach below the plus group and the scalar geometric series for the plus group |

For spatial models we would generally use the default `"matrix"` (2),
while `"scalar_no_move"` (1) is adequate, and marginally cheaper, for
single-region models.

#### Initial abundance (`InitDevs_type`, `InitDevs_ages`, `Use_InitDevs_pen`)

| Value | String | How the initial abundance is estimated |
|----|----|----|
| 0 | `"equil"` | Not estimated, strict equilibrium |
| 1 | `"devs"` | As log deviations (`ln_InitDevs`) from the equilibrium. Default |
| 2 | `"free"` | As free parameters, with no equilibrium: `ln_InitDevs` are the initial log numbers-at-age (ages 2+), with age 1 from recruitment |

| `InitDevs_ages` | Which ages receive initial deviations |
|----|----|
| `"no_plus"` | All ages except the plus group, which follows the equilibrium. Default under `"devs"`, not allowed under `"free"` |
| `"all"` | All ages including the plus group. Default under `"free"` |
| Integer vector | Shared ages, of length `n_ages - 1`: ages with the same value share one parameter, and `NA` fixes an age at zero (e.g. `c(1:42, rep(42, 9))`) |

`Use_InitDevs_pen` sets whether the deviations are penalized, as normal
deviations with the early $`\sigma_R`$, and a shared age is penalized
once, at its first age. It is `1` by default under `"devs"` and `0`
under `"free"`. `"free"` is for assessments where initial numbers-at-age
are freely estimated, and since a penalty on the deviations then acts as
a prior on initial abundance, we would leave it off for no prior at all,
or pair `Use_InitDevs_pen = 1` with `InitDevs_pen_center = "own_mean"`:

``` r

input_list <- Setup_Mod_Rec(input_list, ..., InitDevs_type = "free")
```

Older scripts set the same options with `equil_init_age_strc`,
`init_age_devs_shared` and `init_age_strc = "free"`, which are still
read when none of the three arguments above are given:

| `equil_init_age_strc`     | Same as                                         |
|---------------------------|-------------------------------------------------|
| `"equil"` (0)             | `InitDevs_type = "equil"`                       |
| `"stoch_no_plus"` (1)     | `InitDevs_ages = "no_plus"`. Default            |
| `"stoch_all"` (2)         | `InitDevs_ages = "all"`                         |
| `"stoch_shared_ages"` (3) | `InitDevs_ages = init_age_devs_shared`          |
| `"stoch_all_no_pen"` (4)  | `InitDevs_ages = "all"`, `Use_InitDevs_pen = 0` |

With `init_age_strc = "free"`, each of these becomes
`InitDevs_type = "free"` with the same ages and penalty. Note that
`equil_init_age_strc = "equil"` under `"free"` keeps the deviations at
zero, which is one fish at every initial age, and the model still fits
(`"stoch_no_plus"` does the same to the plus group).

In the operating model,
[`Setup_Sim_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md)
takes `InitDevs_type` and `InitDevs_ages` with the same options. There
is no penalty in the operating model, so there is no `Use_InitDevs_pen`.
Under `"devs"` the deviations are drawn from the early $`\sigma_R`$
unless `ln_InitDevs_input` is given, and `"free"` requires
`ln_InitDevs_input`, which are then the initial log numbers-at-age. Note
that `InitDevs_ages` defaults to `"all"` in the operating model, which
is what it has always drawn, so we would set `InitDevs_ages = "no_plus"`
for an operating model that should match an estimation model left at its
default:

``` r

sim_list <- Setup_Sim_Rec(sim_list, ..., InitDevs_type = "devs", InitDevs_ages = "no_plus")
```

`init_F_par` (array `[n_regions × n_seas × n_fish_fleets]`) optionally
introduces fishing mortality into the equilibrium calculation, producing
a fished initial condition. `init_F_form` sets its scale, either a
proportion of the mean fishing mortality (`"prop"`) or an absolute rate
independent of mean F (`"abs"`), and `init_F_spec` sets whether it is
estimated. We would prefer `"abs"` when historical fishing mortality
differs from the mean F of the modeled period.

------------------------------------------------------------------------

## Recruitment

Controlled via
[`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md)
(EM) or
[`Setup_Sim_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md)
(OM).

#### Stock-recruit function (`rec_model`)

| String | Description |
|----|----|
| `"mean_rec"` | Estimate mean $`\ln R_0`$ with annual deviations; no SSB feedback |
| `"bh_rec"` | Beverton-Holt: $`R = 4hR_0 \cdot \text{SSB} / \left[(1-h)S_0 + (5h-1)\text{SSB}\right]`$, with $`S_0`$ from projecting a single recruit through all ages and seasons with movement |
| `"ricker_rec"` | Ricker in depletion form: $`R = R_0 (S/S_0)\exp(\alpha(1 - S/S_0))`$ with $`\alpha = \log(4h/(1-h))`$. Steepness values (and priors) are not interchangeable between `"bh_rec"` and `"ricker_rec"` |

`SR_ref_yr` sets the year index whose biological inputs (weight,
maturity, natural mortality, movement, stray rate, sex ratio and initial
F) are used for unfished spawning biomass per recruit, and hence $`S_0`$
(default `1`; `length(years)` uses the terminal year). $`R_0`$ always
comes from its own year, so when `R0_blocks` is used with a
stock-recruit curve, the whole curve, along with $`S_0`$ and any
reference points, steps at the block boundary.

#### Density dependence (`rec_dd`)

| String | When to use |
|----|----|
| `"local"` | SSB and $`S_0`$ computed per population and/or per region. With `n_pop > 1`, each population has its own curve |
| `"global"` | SSB summed across all regions before entering the SRR. With `n_pop > 1`, every population is on one curve, so SSB is summed across populations as well, and `rec_pop_prop` splits the recruits among them |

Putting several populations on one curve is useful when the populations
are groups of the same stock (e.g., recruits that settle in different
months and grow from then on). `ln_global_R0` is then the total over
populations, steepness is shared, and there is no straying.
`rec_pop_prop` gives each population’s proportion, which is fixed or
estimated (`rec_pop_prop_spec = "est"`), with an optional Dirichlet
prior (`use_rec_pop_prop_prior` and `rec_pop_prop_prior`).

These proportions can also change by year, with deviations that have
their own penalty (`rec_pop_prop_model`). There are two ways to do this:

| Setting | What is penalized |
|----|----|
| `RecDevs_spec = "est_shared_r"` | The recruitment deviations of each population. The split between populations follows from them, and nothing holds it steady |
| `RecDevs_spec = "est_shared_pop_r"` and `rec_pop_prop_model = "iid"`, `"rw"` or `"ar1"` | One recruitment deviation for the total, and deviations on the split |

The two cannot be used together, since both change the split. The first
population has no deviation, because the others are relative to it. Use
`rec_pop_prop_dev_pops` and `rec_pop_prop_dev_yrs` to choose the
populations and years with deviations, and `sigma_rec_pop_prop_spec` and
`rec_pop_prop_rho_spec` for their standard deviation and correlation.
The standard deviation is hard to estimate unless the data separate the
populations (e.g., a survey of recruits in each season), and can be
fixed otherwise. The curve, unfished spawning biomass and the initial
age structure use `rec_pop_prop`, whereas projections and MSY reference
points split recruits by the mean of the recent years.

#### Spawning timing

| Argument | Description |
|----|----|
| `spawn_seas` | Season index in which spawning occurs |
| `t_spawn` | Fraction of the spawning season elapsed before spawning occurs (0 = start, 0.5 = midpoint) |
| `rec_lag` | Delay in seasons between spawning and recruitment. `1` (default) uses SSB from `rec_lag` seasons prior. `0` gives age-0 recruitment from the same year’s SSB, so recruits can only enter in `spawn_seas` or later, and the recruit age must be immature |

#### Recruitment allocation

| Argument | Description |
|----|----|
| `rec_region_prop_spec` | How regional recruitment proportions are estimated/fixed |
| `rec_seas_prop_spec` | How seasonal recruitment proportions are estimated. Default `"fix"` (all recruitment enters in season 1) |
| `fixed_rec_seas_prop` | Fixed seasonal proportions, `[n_pop × n_seas]`, or `[n_pop × n_years × n_seas]` to give them by year |
| `rec_seas_prop_model` | Yearly deviations on the seasonal proportions: `"none"` (default), `"iid"`, `"rw"` or `"ar1"`. Their sharing, years, standard deviation and correlation are set with `rec_seas_prop_devs_spec`, `rec_seas_prop_dev_yrs`, `sigma_rec_seas_prop_spec` and `rec_seas_prop_rho_spec` |
| `rec_settle_frac` | Fraction of each season elapsed when its recruits settle, `[n_pop × n_seas]`. Default `NULL` (the start of every season) |
| `sexratio_spec` | Sex ratio at recruitment estimation. Default `"fix"` (equal or user-supplied) |
| `sexratio_blocks` | Time blocks for sex-ratio parameters, specified as `"none_Pop_<p>_Region_<r>"` or `"Block_<b>_Year_<s>-<e>_Pop_<p>_Region_<r>"` |

#### Recruitment and Initial age deviations

| Argument | Description |
|----|----|
| `RecDevs_spec` | Estimation structure for annual $`\ln(\text{RecDevs})`$ |
| `InitDevs_spec` | Sharing of the initial age deviations across populations and regions: `NULL` (default, each estimated), `"est_shared_r"`, `"est_shared_pop_r"`, or `"fix"` |
| `InitDevs_sex_spec` | `"est_shared_s"` (default): one initial age curve for all sexes. `"est_all"`: one curve per sex. Requires `n_sexes > 1` |
| `sigmaR_spec` | Recruitment variability: `"est_all"`, `"est_shared_r"`, `"fix_early_est_late"`, `"est_shared_all"`, `"fix"` |
| `sigmaR_switch` | Year index separating the early and late $`\sigma_R`$ periods |
| `do_rec_bias_ramp` | Methot & Taylor bias adjustment (0 = off, 1 = on) |
| `bias_year`, `max_bias_ramp_fct` | Bias ramp breakpoints and maximum correction factor |
| `dont_est_recdev_last` | Number of terminal-year recruitment deviations to fix at zero |
| `InitDevs_type`, `InitDevs_ages`, `Use_InitDevs_pen` | How the initial abundance is estimated, which ages have a deviation, and whether they are penalized (see [Population Initialization](#population-initialization)) |
| `equil_init_age_strc` | Older form of `InitDevs_type`, `InitDevs_ages` and `Use_InitDevs_pen` (see [Population Initialization](#population-initialization)) |
| `dont_pen_recdev_first` | Number of leading recruitment deviations that are estimated but not penalized. Default `0` |
| `RecDevs_model` | Process error on the recruitment deviations: `"iid"` (default), `"rw"`, or `"ar1"`. See [Recruitment process error (`RecDevs_model`)](#recruitment-process-error-recdevs_model) |
| `RecDevs_rho_spec` | Sharing of the AR1 correlation `RecDevs_rho`; only used under `RecDevs_model = "ar1"` |
| `RecDevs_rw_init_sigma` | Standard deviation on the first deviation of a random walk (default 5). `NA` starts the walk at zero |
| `ln_global_R0_spec` | `"est"` (default) or `"fix"`. `"fix"` makes the recruitment deviations log recruitment outright |
| `init_age_devs_shared` | Older form of shared ages in `InitDevs_ages`. Required when `equil_init_age_strc = 3` |
| `use_rinit` | 0 = population initialized using `ln_global_R0` (default); 1 = separate `ln_rinit` used for initialization, with `ln_global_R0` governing only the recruitment relationship |
| `R0_blocks` | Time blocks for R0, one entry per population: `"none_Pop_<p>"` (default) or `"Block_<b>_Year_<a>-<e>_Pop_<p>"`. A productivity regime under `"mean_rec"`, a time-varying curve scale otherwise |
| `R0_ref_block` | Block that supplies R0 where a single value is needed (initial age structure, regional apportionment, R0 prior, `ln_rinit` penalty, and the curve of MSY reference points and projections). Default 1 |
| `Use_rinit_pen`, `rinit_pen_sd` | 0/1 and a standard deviation. `1` places a normal penalty on $`\log(\text{rinit}/R_0)`$, reported as `rinit_nLL`. A reasonable choice is $`\sigma_R/(1/M - 0.5)`$ |

R0 and the recruitment deviations are partly confounded under mean
recruitment, so we would only place R0 blocks on years where there is an
external reason to expect a regime shift. Under the bias ramp, the
initial age deviations read the ramp at each age’s birth year, so
`bias_year` can be negative.

#### Recruitment process error (`RecDevs_model`)

`ln_RecDevs` can follow the same three process-error structures as
`ln_F_devs` can, specified via `RecDevs_model`:

| String | Description |
|----|----|
| `"iid"` | Independent annual deviations about the mean (default) |
| `"rw"` | Random walk: each deviation is centered on the previous year’s |
| `"ar1"` | First-order autoregressive, reverting toward zero at rate `RecDevs_rho` |
| `"dsem"` | Density from the arrows given to [`Setup_Mod_DSEM()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md) (see the DSEM vignette). Every recruitment series needs an arrow and `sigmaR` is read from the arrows. A bias ramp or `dont_est_recdev_last > 0` is not allowed |

Independent deviations pull recruitment back to $`R_0`$ where the data
are sparse, while a random walk or AR1 keeps it near the last year the
data informed. Under `"rw"` and `"ar1"`, neither `do_rec_bias_ramp = 1`
nor `RecDevs_pen_center = "own_mean"` is allowed. The level of a random
walk is set by `RecDevs_rw_init_sigma` on the first year, or left free
with `dont_pen_recdev_first = 1` (which under `"mean_rec"` needs
`ln_global_R0_spec = "fix"`).

Note that `dont_pen_recdev_first = 1` keeps the first deviation
estimated without a penalty (which is how WHAM treats first-year
recruitment), while mapping it off through `RecDevs_spec` fixes it. In a
joint self test (`sim_type = "joint"`), the operating model draws the
recruitment and initial age deviations from this same penalty; see
[`vignette("l_simulation_testing")`](https://chengmatt.github.io/SPoRC/dev/articles/l_simulation_testing.md).

#### Deviation penalty centering (`RecDevs_pen_center`, `InitDevs_pen_center`, `Fdev_pen_center`)

The recruitment, initial age, and (iid) fishing mortality deviation
penalties can each be centered in one of two ways:

| String | Penalty mean | What it constrains |
|----|----|----|
| `"fixed"` | Zero, or $`-\sigma_R^2/2`$ for recruitment under the bias ramp. Default | Both the level and the spread of the deviations |
| `"own_mean"` | The mean of the estimated deviations | Only their spread (as in assessments whose deviations sum to zero) |

We would use `"fixed"` when $`\sigma_R`$ is estimated or the deviations
are random effects, and it is required by the bias ramp. `"own_mean"` is
mainly for bridging assessments where the mean parameter
(`ln_global_R0`, `ln_F_mean`) sets the level and the deviations only the
shape, and the level then has to be set elsewhere (an $`R_0`$ prior, a
fixed deviation or informative data).

#### Recruitment level penalty

An optional penalty on the log recruitment series itself, separate from
the deviation penalty:

| Argument | Description |
|----|----|
| `Use_rec_level_pen` | 0 (default) / 1 toggle |
| `rec_level_pen_sigma` | Standard deviation of the penalty. A sum of squares with weight $`w`$ corresponds to $`\sigma = 1/\sqrt{2w}`$. Default 1 |
| `rec_level_pen_center` | `"own_mean"` (default; penalizes only the series’ variability) or `"fixed"` (centers on zero) |
| `rec_level_pen_yrs` | Calendar years the penalty applies over; `NULL` (default) = all years |

This reproduces the recruitment regularity penalties used in several
assessments. We would leave it off unless recruitment in data-poor years
is poorly behaved, since it will shrink real recruitment variability if
over-weighted.

#### Initial age deviations, tie between sexes

When the sexes have their own initial age curves
(`InitDevs_sex_spec = "est_all"`), a penalty can also be placed on how
far apart the curves are:

``` math
-\ln L^{\text{InitSex}} = \sum_{s > 1}\sum_{i} -\ln \phi\left(\epsilon_{p,r,i,s}^{\text{Init}} - \epsilon_{p,r,i,1}^{\text{Init}};\ 0,\ \sigma_{\text{InitSex}}\right)
```

where $`\epsilon_{p,r,i,s}^{\text{Init}}`$ is initial age deviation
$`i`$ of sex $`s`$ in population $`p`$ and region $`r`$.

| Argument | Description |
|----|----|
| `Use_init_sex_pen` | 0 (default) / 1 toggle. Requires `n_sexes > 1` and `InitDevs_sex_spec = "est_all"` |
| `init_sex_pen_sigma` | $`\sigma_{\text{InitSex}}`$. A sum of squares with weight $`w`$ corresponds to $`\sigma = 1/\sqrt{2w}`$. Default 1 |

It is reported as `Init_Sex_nLL`, and is mainly used to keep male and
female initial numbers together when only the first few years of
compositions inform them.

#### Stock-recruit curve as a penalty

Under `rec_model = "mean_rec"`, a stock-recruit curve can be fit as a
penalty on the log residual
$`\xi^{\text{SR}}_y = \ln R_y - \ln \hat{R}_y`$, while recruitment stays
a mean with deviations, $`R_y = R_0^{\text{mean}}\exp(\varepsilon_y)`$:

``` math
-\ln L^{\text{SR}} = \sum_{y \in \mathcal{Y}_{\text{SR}}} -\ln \phi\left(\xi^{\text{SR}}_y;\ 0,\ \sigma_{\text{SR}}\right)
```

| Argument | Description |
|----|----|
| `sr_penalty` | `"none"` (default), `"bh"`, or `"ricker"`, the curve $`\hat{R}_y`$ follows. Only allowed with `rec_model = "mean_rec"` |
| `sr_pen_sigma` | $`\sigma_{\text{SR}}`$, the standard deviation of the residual (not estimated). Default 1 |
| `sr_pen_yrs` | Calendar years $`\mathcal{Y}_{\text{SR}}`$ the penalty covers; `NULL` (default) is every year with a lagged spawning biomass |
| `sr_R0_spec` | Where the curve’s scale $`R_0^{\text{SR}}`$ comes from (see below) |

| String | The curve’s scale $`R_0^{\text{SR}}`$ |
|----|----|
| `"shared"` | `ln_global_R0`, the mean recruitment level. Default |
| `"est"` | Its own estimated `ln_sr_R0`, not tied to mean recruitment |
| `"rinit"` | `ln_rinit`, so one parameter sets both the unfished age structure and the curve. Requires `use_rinit = 1` |

`h_spec`, `Use_h_prior`, and `h_prior` act on the penalty curve as they
do on a curve that generates recruitment. The penalty does not enter the
population dynamics or the operating model. Its prediction is reported
as `SR_pred` and its penalty as `SR_pen_nLL` (see
[`vignette("d_model_report")`](https://chengmatt.github.io/SPoRC/dev/articles/d_model_report.md)),
and
[`Get_Reference_Points()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md)
only allows SPR-based reference points for such a fit.

#### Recruitment penalty weighting (`Setup_Mod_Weighting()`)

| Argument | Description |
|----|----|
| `Wt_Rec` | Weight on the recruitment deviation penalty. Scalar (default 1) or `[n_pop × n_regions × n_est_rec_devs]`, following `ln_RecDevs` rather than the number of years |
| `Wt_Init_Rec` | Weight on the initial age deviation penalty, scalar or `[n_pop × n_regions × (n_ages - 1)]`. `NULL` (default) uses a scalar `Wt_Rec` |

A per-deviation weight of zero keeps a deviation estimated but removes
it from the penalty, which is how a stock-recruit relationship can be
fit over a chosen window of years (preferably with $`\sigma_R`$ fixed).
This differs from `dont_est_recdev_last`, which removes the deviations,
and from mapping a deviation off (see [Which deviations are
penalized](#which-deviations-are-penalized)).

#### Composition and index zero-guards (`Setup_Mod_Weighting()`)

| Argument | Description |
|----|----|
| `addtocomp` | Small constant guarding $`\log(0)`$ in composition likelihoods (default `1e-3`). `0` gives the multinomial itself |
| `comp_const_obs` | 0/1. `1` (default) also adds `addtocomp` to the observed proportions; `0` adds it only inside the logarithms, as several assessments do. Use `0` with the Dirichlet-multinomial on compositions with many empty bins (e.g. conditional age-at-length) |
| `addtofishidx`, `addtosrvidx` | Small constants guarding $`\log(0)`$ in the fishery/survey index likelihoods (default `1e-4` each) |
| `addtotag` | Small constant guarding zero tag releases/recoveries (default `1e-10`, can be `0`) |

#### Steepness priors

When a stock-recruit curve is present (`rec_model = "bh_rec"` or
`"ricker_rec"`, or `sr_penalty`), steepness ($`h`$) can be penalized
with a Beta distribution scaled to \[0.2, 1\] by default:

| Argument | Description |
|----|----|
| `Use_h_prior` | 0 = no prior, 1 = apply prior |
| `h_prior` | Data frame with columns `pop`, `region`, `mu`, `sd`, and optional `lb`, `ub` for the support (default 0.2 and 1) |
| `h_spec` | Estimation structure for steepness parameters |

When bridging an assessment, its prior’s support should be matched
through `lb`/`ub`, since a beta on $`(0,1)`$ and one on $`(0.2,1)`$ are
different priors.

#### R0 priors

A lognormal prior on $`R_0`$ can be applied per population:

| Argument | Description |
|----|----|
| `use_r0_prior` | 0 = no prior (default), 1 = apply lognormal prior on $`\ln R_0`$ |
| `r0_prior` | Data frame with columns `pop`, `mu` (natural scale), and `sd` (log scale). Required when `use_r0_prior = 1` |

#### Population straying

When `n_pop > 1`, a fraction of recruits produced by population $`p`$
can “stray” and recruit into regions associated with other populations.

| Argument | Description |
|----|----|
| `stray_rate_spec` | `"fix"` (default), `"est_all"`, etc. |
| `stray_rate_blocks` | Time blocks: `"none_Pop_<p>"` or `"Block_<b>_Year_<s>-<e>_Pop_<p>"` |
| `use_stray_rate_prior` | 0/1 toggle for Beta priors on stray rates |
| `stray_rate_prior` | Data frame with columns `pop`, `block`, `mu` (in (0,1)), `sd` |

#### Spawning movement (multi-population)

When `n_pop > 1`, a spawning-movement matrix
(`sgl_seas_spawning_movement`) can route each population’s fish to its
natal region before spawning biomass is counted, for the SRR
calculation. The fish are only counted there, so they stay exposed to
the fleets in the region they occupy. If the matrix is not supplied,
SPoRC uses 100% natal homing.

| Argument | Description |
|----|----|
| `sgl_seas_spawning_movement` | `n_pop × n_regions × n_regions × n_years × n_ages × n_sexes`, each row summing to one; `NULL` (default) for 100% natal homing |
| `use_spawning_movement` | `NULL` (default): on when `n_seas == 1`, off in a seasonal model; `1`: on, applied in `spawn_seas`; `0`: off |

With one season, individuals cannot physically move to their natal
region within the seasonal cycle, so the spawning movement is on by
default. In a seasonal model fish reach their natal region through the
movement matrices, and the spawning movement stays off unless
`use_spawning_movement = 1`. Turning it on suits a seasonal model
without movement where a stock spawns in more than one region, or where
only part of the fish in a region spawn. With movement estimated,
spawning biomass then no longer follows where the movement matrices
place fish in the spawning season. Under `move_timing = 0`, fish are
counted in the spawning region before the mortality up to `t_spawn`,
which then takes that region’s rates. In the operating model,
[`Setup_Sim_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md)
takes `use_spawning_movement` with the same options and the matrix as
`sgl_seas_spawning_movement_input`, with a simulation dim last; left
`NULL`, the operating model uses 100% natal homing.

------------------------------------------------------------------------

## Selectivity

Selectivity configuration is shared across fishery fleets
([`Setup_Mod_Fishsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md)),
survey fleets
([`Setup_Mod_Srvsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md)),
and retention curves (`ret_sel_model` within
[`Setup_Mod_Fishsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md)).
All three accept the same functional forms and time-varying structures.

#### Functional forms

Specified as character strings following the pattern
`"<form>_Fleet_<f>"` (constant across all time blocks) or
`"<form>_Fleet_<f>_Block_<b>"` (block-specific). The available forms
are:

| String | Functional form | Free parameters |
|----|----|----|
| `"logist1"` | Ascending logistic: $`1 / (1 + \exp(-k(\text{bin} - a_{50})))`$ | 2 ($`\ln a_{50}`$, $`\ln k`$) |
| `"logist2"` | Ascending logistic using $`a_{50}`$ and $`a_{95}`$: $`1 / (1 + 19^{(a_{50} - \text{bin})/a_{95}})`$ | 2 ($`\ln a_{50}`$, $`\ln a_{95}`$) |
| `"gamma"` | Dome-shaped gamma: $`(b/a_\text{max})^{a_\text{max}/p} \exp((a_\text{max} - b)/p)`$ | 2 ($`\ln a_\text{max}`$, $`\ln \delta`$) |
| `"exponential"` | Descending power: $`1/\text{bin}^\beta`$ | 1 ($`\ln \beta`$) |
| `"dbnrml"` | Double-normal with ascending and descending widths, plateau, and endpoint control | 6 |
| `"nonpar"` | Non-parametric: one logit-scale parameter per bin, transformed via $`\text{logit}^{-1}`$ | $`n_\text{bins}`$ |
| `"nonparlog"` | Non-parametric on the log scale, standardized so each year averages to 1 over a window of bins (see [Normalization and length-based selectivity](#normalization-and-length-based-selectivity)) | $`n_\text{bins}`$ |
| `"nonparfree"` | Non-parametric on the log scale with no standardization, $`\exp(\theta_\text{bin})`$ | $`n_\text{bins}`$ |
| `"asymplogist1"` | Logistic with asymptote $`\alpha \in (0,1)`$: $`\alpha / (1 + \exp(-k(\text{bin} - a_{50})))`$ | 3 ($`\text{logit}(\alpha)`$, $`\ln a_{50}`$, $`\ln k`$) |
| `"asymplogist2"` | Logistic with asymptote, $`a_{50}/a_{95}`$ parameterization | 3 ($`\text{logit}(\alpha)`$, $`\ln a_{50}`$, $`\ln a_{95}`$) |
| `"desclogist1"` | Descending logistic: $`1 / (1 + \exp(k(\text{bin} - a_{50})))`$ | 2 ($`\ln a_{50}`$, $`\ln k`$) |
| `"dbllogist1"` | Double logistic, an ascending logistic times a descending one (not rescaled to peak at one) | 4 ($`\ln a_{50}`$, $`\ln k`$ of the ascending limb, then of the descending limb) |
| `"bicubic"` | Bicubic natural-cubic-spline surface over a bin-node $`\times`$ year-node grid | $`n_\text{bin\_nodes} \times n_\text{yr\_nodes}`$ (see below) |

The three non-parametric forms differ in how they are standardized.
Writing $`\theta_{a,b}`$ for the estimated parameter at bin $`a`$ in
block $`b`$, $`b(y)`$ for the block year $`y`$ falls in, and $`s_{y,a}`$
for the selectivity the model uses:

``` math
\texttt{"nonpar"}: \quad
s_{y,a} = \frac{\operatorname{logit}^{-1}\!\left(\theta_{a,b(y)}\right)}
               {\dfrac{1}{n_\text{yrs} n_\text{bins}}\sum_{y'}\sum_{a'} \operatorname{logit}^{-1}\!\left(\theta_{a',b(y')}\right)}
```

``` math
\texttt{"nonparlog"}: \quad
s_{y,a} = \frac{\exp\!\left(\theta_{a,b(y)}\right)}
               {\dfrac{1}{|B|}\sum_{a' \in B} \exp\!\left(\theta_{a',b(y)}\right)}
```

``` math
\texttt{"nonparfree"}: \quad
s_{y,a} = \exp\!\left(\theta_{a,b(y)}\right)
```

where $`B`$ is the set of bins named by `*_sel_norm_bins` (every bin by
default).

`"nonpar"` fixes the mean of the whole surface at one, `"nonparlog"`
fixes each year’s mean at one, and `"nonparfree"` is not standardized,
so it holds the level of selectivity as well as its shape. `"nonpar"` is
preferable where selectivity should read as a proportion. Under
`"nonparlog"` the level is absorbed by catchability or fishing
mortality, so we would pair it with the selectivity parameter centering
penalty below, or fix a bin through `*_sel_nonpar_est_bins`.
`"nonparfree"` is meant for an index fit age by age, where selectivity
takes the place of a catchability at age, and the catchability or
fishing mortality mean it multiplies should then be fixed.

#### Bicubic spline selectivity (`"bicubic"`)

`"bicubic"` selectivity has its own syntax:

    "bicubic_Bin_<n_bin_nodes>_Yr_<n_yr_nodes>_Fleet_<f>[_Block_<b>][_SelStyr_<year>][_NSelBins_<n>]"

The surface is built from
$`n_\text{bin\_nodes} \times n_\text{yr\_nodes}`$ log-scale node values
(`fish_fixed_sel_pars` / `srv_fixed_sel_pars`), interpolated with
natural cubic splines across bins and then across years, and
exponentiated. Setting `n_yr_nodes = 1` gives a spline over bins that is
constant over time, which can be combined with
`fish_sel_blocks`/`srv_sel_blocks` to fit a separate spline in each
block. Two optional suffixes restrict the fitted part of the surface:

- `_SelStyr_<year>`: only years from `SelStyr` to the end of the block
  are fit, and earlier years in the block take the `SelStyr` year’s
  curve.
- `_NSelBins_<n>`: only the first `n` bins are fit, and later bins take
  the value of bin `n`.

Neither suffix changes the number of estimated node parameters.

#### Temporal variation

SPoRC provides two mutually exclusive mechanisms for time-varying
selectivity within a fleet. You can use discrete blocks or continuous
deviations, but not both on the same fleet.

Discrete blocks (`fish_sel_blocks` / `srv_sel_blocks` /
`ret_sel_blocks`): defined as `"Block_<b>_Year_<s>-<e>_Fleet_<f>"` or
`"Block_<b>_Year_<s>-terminal_Fleet_<f>"`. Blocks must be
non-overlapping and collectively span all model years. Each block gets
its own set of fixed-effect selectivity parameters (and can even use a
different functional form).

Continuous deviations (`cont_tv_fish_sel` / `cont_tv_srv_sel` /
`cont_tv_ret_sel`): specified as `"<type>_Fleet_<f>"`. For parametric
forms (`"logist1"`, `"gamma"`, etc.), IID and random-walk deviations act
multiplicatively on the transformed base parameters. For semi-parametric
forms (`"3dmarg"`, `"3dcond"`, `"2dar1"`), deviations act
multiplicatively on the selectivity curve at the bin level.

| String | Description |
|----|----|
| `"none"` | Time-invariant (default) |
| `"iid"` | Independent annual deviations on selectivity parameters |
| `"rw"` | Random walk on selectivity parameters |
| `"3dmarg"` | 3D Gaussian Markov random field, marginal variance parameterization |
| `"3dcond"` | 3D GMRF, conditional variance parameterization |
| `"2dar1"` | Separable 2D AR(1) over bin × year |

Ancillary controls for continuous time-variation include
`fishsel_pe_pars_spec` (hyperparameter estimation), `fish_sel_devs_spec`
(deviation estimation structure), `fishsel_devs_shared_bins` (bin
grouping for shared deviations), and `corr_opt_semipar` (which
correlation components to suppress in semi-parametric forms).
Bin-sharing specs (`"est_shared_b"`) need deviations indexed by bin (a
GMRF or AR1 form, or `"iid"`/`"rw"` on a non-parametric fleet).

`fish_sel_devs_pars` / `srv_sel_devs_pars` name which parameters of a
parametric form get `"iid"` or `"rw"` deviations (e.g. `list(1:2, NULL)`
lets only the ascending limb of a `"dbllogist1"` fleet vary by year).
`fish_sel_devs_form` / `srv_sel_devs_form` set whether those deviations
enter multiplicatively, $`\theta_y = \theta\exp(\epsilon_y)`$ (default),
or additively, $`\theta_y = \theta + \epsilon_y`$, per fleet or per
parameter (e.g. `list(c("additive", "multiplicative"))`).

Semi-parametric selectivity is divided by its mean over all fitted years
and bins by default (projected years are divided by the same mean). This
makes selectivity easier to interpret, but it also links every year,
which is slow when the deviations are random effects (see
[`vignette("an_random_effects_sparsity")`](https://chengmatt.github.io/SPoRC/dev/articles/an_random_effects_sparsity.md)).
Setting `fish_sel_mean_std` / `ret_sel_mean_std` / `srv_sel_mean_std` to
`"none"` (or `0`) for a fleet turns this off, where the default is
`"all_years"` (or `1`). The mean is then absorbed by fishing mortality
or catchability, so we would only do this when these are estimated (and
without an informative prior on catchability). Note that this is not the
same as changing the units of selectivity, since the process error now
also applies to the level of selectivity, and estimates will differ
slightly. It is not available for `"iid"` or `"rw"` deviations, or for
the `"nonpar"` form.

Three further controls tune the process-error penalty itself:

| Argument | Description |
|----|----|
| `fishsel_pe_wt` / `retsel_pe_wt` / `srvsel_pe_wt` | Per-fleet multiplier on the selectivity process-error likelihood (default 1). `0` removes the penalty while the deviations stay estimated in the fitted years |
| `fishsel_rw_init_sigma` / `retsel_rw_init_sigma` / `srvsel_rw_init_sigma` | Standard deviation on the first year of an `"rw"` series. Default 5 (first year effectively free); `NA` starts the walk at zero |
| `*_sel_bin_dev_bins`, `cont_tv_*sel_bin_devs` | Bin-override deviations; see below |

`fishsel_dont_est_dev_first` (and the `retsel_` and `srvsel_` versions)
starts a selectivity random walk in year two, so the base parameters set
year one, which matters for the non-parametric forms (default `0`).

In a joint self test, the operating model draws selectivity deviations
(including bin overrides) from the same penalty at the fitted
parameters, and
[`Setup_Sim_Fleet_Devs()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fleet_Devs.md)
can do the same for an operating model built by hand.

#### Bin-override selectivity deviations

Bins a gear does not select at all can be named in `fish_sel_zero_bins`
/ `srv_sel_zero_bins` (a list with one element per fleet, `NULL` for
none), which sets their selectivity to zero in every year after the
functional form is applied. When selectivity is by length those bins are
length bins, so ages are named in `fish_sel_zero_ages` /
`srv_sel_zero_ages` instead, given the same way. For example,
`srv_sel_zero_ages = list(1)` is a survey that does not see the first
age, whatever its length. These fish are then left out of the catch,
index, and compositions, while `fish_idx_ages` / `srv_idx_ages` only
leave ages out of an index. Bins named in `fish_sel_bin_dev_bins` /
`ret_sel_bin_dev_bins` / `srv_sel_bin_dev_bins` instead take a freely
estimated annual value $`\exp(\epsilon_{y,b})`$ in place of the
functional form, applied after standardization, while the rest of the
curve keeps its parametric shape.

| Argument | Description |
|----|----|
| `fish_sel_bin_dev_bins` etc. | Which bins each fleet overrides (e.g., `list(1, NULL)` frees bin 1 of fleet 1 only) |
| `cont_tv_fishsel_bin_devs` etc. | Process error on the override deviations, per fleet: `"none"`, `"iid"`, or `"rw"` (with `*sel_bin_devs_rw_init_sigma` for the first year) |

This is meant for a bin governed by availability rather than by the
gear, such as age-1 availability to a trawl survey that varies with
year-class strength. We would generally give the override `"rw"` process
error, since under `"none"` each year’s value is informed only by that
year’s compositions.

#### Selectivity parameter centering penalty

| Argument | Description |
|----|----|
| `Use_fish_selex_penalty` / `Use_ret_selex_penalty` / `Use_srv_selex_penalty` | 0 (default) / 1 toggle |
| `fish_selex_penalty` etc. | Data frame with columns `region`, `fleet`, `block`, `sex`, `par` (an index, or a list-column naming a set), `wt`. Each row penalizes $`w\,[\log(\overline{\exp(\theta)})]^2`$ over the named set |

This pushes the average selectivity of a parameter set toward one, which
sets the level of a `"nonparlog"` curve (weights of 10 to 100 are
typical starting points). It is only meaningful for log-scale
parameters, so it should not be applied to `"nonpar"` or to logit-scale
asymptote parameters.

#### Parameter sharing and fixing

The `fish_fixed_sel_pars_spec` / `srv_fixed_sel_pars_spec` argument
controls how base selectivity parameters are estimated:

| String             | Meaning                                 |
|--------------------|-----------------------------------------|
| `"est_all"`        | Fully region-, sex-, and fleet-specific |
| `"est_shared_r"`   | Shared across regions                   |
| `"est_shared_s"`   | Shared across sexes                     |
| `"est_shared_r_s"` | Shared across both regions and sexes    |
| `"fix"`            | Fixed at starting values                |

#### Selectivity plateau (`_NSelBins_<n>`)

Any functional form accepts an `_NSelBins_<n>` suffix
(e.g. `"logist1_Fleet_1_NSelBins_17"`, in either order with
`_Block_<b>`), which keeps selectivity beyond bin `n` at bin `n`’s
value. Note that this changes the model whenever the curve has not
leveled off by bin `n`.

#### Sex offsets (`fish_sel_sex_offset` / `ret_sel_sex_offset` / `srv_sel_sex_offset`)

Sex offsets link the sexes, so that one sex’s curve is the other’s
shifted or scaled by a few estimated offsets (requires `n_sexes > 1`):

| String | Meaning |
|----|----|
| `"none"` | Each sex’s stored parameters are its own. Default |
| `"par"` | Parameters of every sex beyond the first are additive offsets on the first sex’s transformed-scale parameters, $`\theta_s = \theta_1 + \delta_s`$ (e.g. $`k_M = k_F e^{\delta_k}`$ for a log-scale parameter) |
| `"scale"` | Each sex keeps its own parameters, and the curve of every sex beyond the first is multiplied by $`e^{\gamma_s}`$ (`ln_fishsel_sex_scale` / `ln_retsel_sex_scale` / `ln_srvsel_sex_scale`). The scaled curve may exceed one |
| `"par_scale"` | A par offset and a scale offset |
| `"apical"` | Double normal only. The limbs of every sex beyond the first are built up to $`A_s = e^{\gamma_s}`$ rather than to one, leaving the selectivity at the first and last bins unchanged |
| `"par_apical"` | A par offset and an apical offset |

An offset fixed at zero under `"par"` reproduces `"est_shared_s"`, and
`"scale"` is not allowed for `"nonpar"`, `"nonparlog"` or the
semi-parametric time-varying forms (unless `*_sel_mean_std = "none"`). A
scale offset moves the selectivity at the first and last bins along with
the rest of the curve, while an apical offset leaves them unchanged, so
we would use `"apical"` where the offset is meant as the sex’s maximum
selectivity.

Two further options control the double normal.
`fish_sel_dbnrml_startbin` / `srv_sel_dbnrml_startbin` anchor the
ascending limb at the first bin with data rather than the first model
bin, which we would set whenever the compositions start above the
population’s first bin. `fish_sel_dbnrml_raw` / `srv_sel_dbnrml_raw`
leave a limb as a raw Gaussian rather than rescaling it to its end-bin
parameter, for when the data cannot inform selectivity at the end bin.

Time-varying deviations are not affected by any of these options and
still apply per sex.

#### Normalization and length-based selectivity

Selectivity can be normalized relative to a specific bin, to the
maximum, or to the mean across a bin range. When `fit_lengths = 1`,
selectivity operates on length bins and is mapped to age-space via a
user-supplied size-age transition matrix (`SizeAgeTrans`).

The `"nonparlog"` form divides each year’s curve by the mean of
$`\exp(\theta)`$ over a window of bins $`\mathcal{B}`$:

``` math
\text{sel}_b = \exp(\theta_b) \Big/ \frac{1}{|\mathcal{B}|}\sum_{b' \in \mathcal{B}} \exp(\theta_{b'})
```

| Argument | Description |
|----|----|
| `fish_sel_norm_bins` / `srv_sel_norm_bins` | The bins $`\mathcal{B}`$ each fleet standardizes over: a list with one element per fleet, or `NULL` (default) for every bin. Only read by `"nonparlog"` fleets |

With a free, unpenalized $`q`$ the window makes no difference to the
fit. Under an informative prior on $`q`$ it does, so the window should
follow the convention the $`q`$ prior was stated under (see
[`vignette("ab_bsai_atka_mackerel_case_study")`](https://chengmatt.github.io/SPoRC/dev/articles/ab_bsai_atka_mackerel_case_study.md)).

#### Selectivity priors

Lognormal priors on selectivity parameters are toggled via
`Use_fish_selex_prior` / `Use_srv_selex_prior`, with hyperparameters
supplied in a data frame (`fish_selex_prior` / `srv_selex_prior`)
containing `region`, `fleet`, `block`, `sex`, `par`, `mu`, and `sd`. An
optional `type` column sets what each row constrains: `"par"` (default)
is the lognormal prior, `"par_normal"` a normal prior on the parameter’s
natural scale, and `"value"` a normal prior on the selectivity at the
bin named in `par`.

#### Selectivity smoothness penalty weights

Selectivity smoothness penalties are set in
[`Setup_Mod_Weighting()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
through `fish_sel_pen_wts`, `ret_sel_pen_wts`, and `srv_sel_pen_wts`,
each a named list where any term not supplied is `0` (off). They act on
the realized selectivity surface, so they apply to any functional form.

| Name | Description |
|----|----|
| `smooth_dome` | Hinge penalty discouraging decreases across adjacent bins (dome-shape control) |
| `smooth_bin_curve` | Second-difference penalty across bins, normalized by the number of fitted bins |
| `smooth_bin_diff` | First-difference penalty across bins (increases and decreases), normalized by the number of fitted bins |
| `smooth_yr_diff` | First-difference penalty across years, normalized by the number of fitted years |
| `smooth_yr_curve` | Second-difference penalty across years, normalized by the number of fitted years |
| `smooth_mean_center` | Penalizes the per-year mean of log-selectivity away from zero, which sets the scale of a bicubic surface |

One named list applies to every fleet, or an unnamed list with one entry
per fleet ([`list()`](https://rdrr.io/r/base/list.html) or `NULL` for
none) gives fleets their own. Each weight can also be a vector with one
value per model year (`0` skips that year), and a specification may also
have:

| Name | Description |
|----|----|
| `bin_range` | `c(first, last)` restricting the bins the penalties act over, or a named list with a range per term |
| `normalize` | `TRUE` (default) divides bin-wise weights by the number of penalized bins and year-wise weights by the number of years; settable per term |
| `yr_diff_ref` | Reference log-selectivity for the first year of `smooth_yr_diff`, which otherwise has no previous year |

With `normalize = FALSE`, a per-year `smooth_yr_diff` weight of
$`1/(2\sigma_y^2)`$ is a random walk on log-selectivity with standard
deviation $`\sigma_y`$. We would prefer the process-error forms
(`cont_tv_*`) where an estimated sigma is wanted, and these penalties
when bridging assessments that use them or when regularizing a
`"bicubic"` or `"nonparlog"` surface, starting with weights between 1
and 10.

------------------------------------------------------------------------

## Catchability

Configured alongside selectivity in
[`Setup_Mod_Fishsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md)
/
[`Setup_Mod_Srvsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md).

#### Estimation structure (`fish_q_spec` / `srv_q_spec`)

| String           | Description                                        |
|------------------|----------------------------------------------------|
| `"est_all"`      | Free parameter for each region × fleet combination |
| `"est_shared_r"` | One parameter shared across regions (per fleet)    |
| `"fix"`          | Kept at user-supplied value                        |

#### Time blocks (`fish_q_blocks` / `srv_q_blocks`)

Same syntax as selectivity blocks: `"none_Fleet_<f>"` for a single
block, or `"Block_<b>_Year_<s>-<e>_Fleet_<f>"` for structured change
points.

#### Analytic catchability (`srv_q_type` / `fish_q_type`)

Per fleet, catchability can be solved analytically rather than
estimated, through `srv_q_type`
([`Setup_Mod_Srvsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md))
and `fish_q_type`
([`Setup_Mod_Fishsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md)):

| String | Description |
|----|----|
| `"est"` | Estimate `ln_srv_q` / `ln_fish_q` (default) |
| `"arith"` | Ratio of mean observed to mean predicted index |
| `"geo"` | Solved on the log scale, $`\hat{q} = \exp(\overline{\log \text{obs} - \log \text{pred}})`$ |

The analytic forms use only years with observations, fix that fleet’s
catchability parameter, and cannot be combined with priors or
catchability deviations. The solve is done within each catchability time
block, writing $`w_b(i)`$ for the weight block $`b`$ has on observation
$`i`$ (one in the block and zero elsewhere):

``` math
\hat q_b^{\,\text{arith}}=\frac{\sum_i w_b(i)\,o_i}{\sum_i w_b(i)\,p_i}, \qquad \log \hat q_b^{\,\text{geo}}=\frac{\sum_i w_b(i)\left(\log o_i-\log p_i\right)}{\sum_i w_b(i)}
```

A block with no observations takes the value pooled over the whole
series. We would use `"geo"` with a lognormal index, where it is the
exact maximum likelihood solution, and stay with `"est"` when a $`q`$
prior or time-varying catchability is needed.

#### Time-varying catchability (`fish_q_model` / `srv_q_model`)

Annual deviations about the block catchability, one series per region
and fleet:

``` math
q_{r,y,f} = \exp\!\left(\ln q_{r,b,f} + \epsilon_{r,y,f}\right)
```

where $`\ln q_{r,b,f}`$ is the mean parameter, $`b`$ the block year
$`y`$ falls in, and $`\epsilon_{r,y,f}`$ the deviation. Set per fleet in
[`Setup_Mod_Fishsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md)
and
[`Setup_Mod_Srvsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md):

| String | Description |
|----|----|
| `"none"` | No deviations (default). Catchability is the block value |
| `"iid"` | Independent annual deviations, $`\epsilon_y \sim \text{Normal}(0, \sigma_q)`$ |
| `"rw"` | Random walk, $`\epsilon_y \sim \text{Normal}(\epsilon_{y-1}, \sigma_q)`$ |
| `"ar1"` | First-order autoregressive, $`\epsilon_y \sim \text{Normal}(\rho\,\epsilon_{y-1}, \sigma_q)`$ |
| `"dsem"` | Structure and any covariate effects come from the arrows given to [`Setup_Mod_DSEM()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md) |

where $`\sigma_q`$ is the deviation standard deviation on the log scale
and $`\rho`$ the correlation, constrained to $`(-1, 1)`$.

The deviations should be passed to
[`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md)
in `random`, and cannot be combined with catchability blocks or an
analytic `q_type` on the same fleet. `sigma_fish_q_spec` /
`sigma_srv_q_spec` set the sharing of $`\sigma_q`$, and
`fish_q_rho_spec` / `srv_q_rho_spec` the sharing of $`\rho`$ (only read
under `"ar1"`):

| String             | Description                                  |
|--------------------|----------------------------------------------|
| `"est_all"`        | One parameter per region and fleet (default) |
| `"est_shared_r"`   | Shared across regions, one per fleet         |
| `"est_shared_f"`   | Shared across fleets, one per region         |
| `"est_shared_r_f"` | One parameter for everything                 |
| `"fix"`            | Fixed at the starting value                  |

`fish_q_rw_init_sigma` / `srv_q_rw_init_sigma` set the standard
deviation of a random walk’s first year. `NULL` (default) starts the
walk at zero, so the block parameter stays the level of the series.

#### Environmental effects on catchability

A covariate effect on catchability is written as a dsem arrow into the
catchability series. With the series’ own sd set to zero, the effect is
a fixed-effect regression with no random effects:

    env -> srv_q_Region_1_Fleet_1, 0, b_env
    env <-> env, 0, sd_env
    srv_q_Region_1_Fleet_1 <-> srv_q_Region_1_Fleet_1, 0, NA, 0

with `srv_q_model = "dsem"` and the covariate declared `"fixed"`. The
deviations become $`\epsilon_y = b_{env}(X_y - \bar{X})`$, so $`\ln q`$
is catchability at the mean covariate (or at zero when the covariate’s
mean is set to zero through `dsem_mu_spec`).

#### Priors

| Argument | Description |
|----|----|
| `Use_fish_q_prior` / `Use_srv_q_prior` | 0/1 toggle |
| `fish_q_prior` / `srv_q_prior` | Data frame with `region`, `fleet`, `block`, `mu` (natural scale), `sd` (log scale). Penalty: $`\text{Normal}(\ln(\mu), \sigma)`$ |

------------------------------------------------------------------------

## Natural Mortality

Controlled via
[`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md).

#### Estimation vs. fixing (`M_spec`)

| String | Description |
|----|----|
| `"est_ln_M"` | Estimate $`\ln M`$ across the defined block structure |
| `"fix"` | Fix at values supplied via `Fixed_natmort` (array `[p × r × y × a × s]`, or `[p × r × y × seas × a × s]` when the rate differs between seasons) |

#### What the value means

$`M`$ is an annual rate, and mortality within a season is that rate
times the season’s duration. Seasonal rates are therefore not shares of
the annual rate: two half-year seasons at $`0.2`$ and $`0.4`$ give an
annual $`M`$ of $`0.3`$.

#### Block structure

Natural mortality parameters can be shared or made specific along any
combination of six axes. Each argument takes either `'constant'` (all
levels pooled) or a list of integer vectors defining blocks:

| Argument | Axis | Example |
|----|----|----|
| `M_popblk_spec` | Population | `list(c(1,2), 3)` → pops 1-2 share $`M`$, pop 3 is separate |
| `M_regionblk_spec` | Region | `list(1:3, 4:5)` |
| `M_yearblk_spec` | Year | `list(1:20, 21:40)` |
| `M_seasblk_spec` | Season | `list(1, 2)` → a separate rate in each of two seasons |
| `M_ageblk_spec` | Age | `list(1:5, 6:30)` → young vs. old |
| `M_sexblk_spec` | Sex | `list(1, 2)` → sex-specific $`M`$ |

All block specifications are crossed to produce unique $`M`$ parameters.
For instance, two age blocks × two sex blocks = four estimated $`\ln M`$
values (assuming everything else is `'constant'`).

#### Priors

Lognormal priors on $`M`$ are activated via `Use_M_prior = 1`, supplying
a data frame with columns `popblk`, `regionblk`, `yearblk`, `ageblk`,
`sexblk`, `mu`, and `sd`.

------------------------------------------------------------------------

## State-Space Numbers at Age

Set in
[`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md).
By default (`NAA_re = "none"`) only recruitment and the initial age
structure are stochastic. Turning the state on makes the log numbers at
age two and older parameters, with the deterministic step as their
prediction (see the model equations vignette).

#### Turning it on

| Argument | Description |
|----|----|
| `NAA_re` | `"none"` (default), `"iid"`, `"1dar1_a"` (AR1 over ages), `"1dar1_y"` (AR1 over years), `"2dar1"` (separable over both), `"3dcond"` and `"3dmarg"` (age, year and cohort, conditional or marginal variance), or `"dsem"` (density from the arrows given to [`Setup_Mod_DSEM()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)) |
| `NAA_re_ages`, `NAA_re_years` | Ages and calendar years the state covers, each a contiguous run. `NULL` (default) uses everything from the second onward |
| `NAA_re_where` | Population by region matrix, `1` where the state runs and `0` where a population never occurs. `NULL` (default) gives every cell a state |
| `NAA_re_seasons` | `"annual"` (default, a state in season one only), `"all"`, or a vector of seasons |
| `NAA_sigma_spec` | `"est"` (default) or `"fix"`, whether the process error standard deviations are estimated |

#### A population that never reaches a region

Under natal homing a population may never occur in a region, and a
lognormal state on a cell with zero numbers is undefined. `NAA_re_where`
drops such cells from the map and from the penalty:

``` r

# two populations, two regions, the second homing to region two and never leaving it
NAA_re_where = matrix(c(1, 0,
                        1, 1), nrow = 2, byrow = TRUE)
```

This is not allowed when the state is correlated across regions or
populations.

A cell of the state is log numbers at the start of its season, so
`"annual"` is a special case of the seasonal state. Since seasons are
only separated by the data assigned to them, we would put states only in
seasons that have observations. The correlations in `NAA_pe_pars` are
shared across seasons, and only the standard deviation varies by season
(through `NAA_sigma_seasblk_spec`).

With `n_proj_yrs_devs` set in
[`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md),
a state that reaches the terminal year also runs over the projection
years, where it holds the forecast innovation. These can be passed to
[`Do_Population_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md)
as `naa_devs`:

``` r

n_yrs <- length(input_list$data$years)
n_proj_devs <- input_list$data$n_proj_yrs_devs
ln_NAA <- fit$env$parList()$ln_NAA
naa_devs <- array(1, dim = c(dim(ln_NAA)[1:2], n_proj_devs + 1, dim(ln_NAA)[4:6]))
naa_devs[,, 1 + seq_len(n_proj_devs),,,] <- exp(ln_NAA[,, n_yrs + seq_len(n_proj_devs),,,, drop = FALSE])
```

Year one of a projection replays the terminal year, so its values are
never read. The state is not extended when `NAA_re_years` stops before
the terminal year. Under `NAA_re = "dsem"`, the projected innovations
are in `dsem_x` rather than `ln_NAA`.
[`Setup_Mod_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Projection.md)
and
[`get_key_quants()`](https://chengmatt.github.io/SPoRC/dev/reference/get_key_quants.md)
use either one through `naa_opt = "propagate"`, which also adds back
half the variance under `bias_correct_pe = "all"` (this has to be done
by hand above), such that numbers are projected at their mean.

#### Correlation across populations, regions, seasons and sexes

| Argument | Description |
|----|----|
| `NAA_re_pop`, `NAA_re_region`, `NAA_re_sex`, `NAA_re_season` | `"iid"` (default) or `"us"`, an unstructured correlation over that dimension ($`n(n-1)/2`$ parameters). The season correlation needs more than one active season |
| `NAA_re_region_spec`, `NAA_re_season_spec` | How the region and season correlations are shared: `"est_all"` (default), `"est_shared_p"`, `"est_shared_s"`, `"est_shared_p_s"`, `"fix"` |
| `NAA_pe_spec` | How the `NAA_re` correlations are shared across populations, regions and sexes: `"est_all"` (default), `"est_shared_p"`, `"est_shared_r"`, `"est_shared_s"`, `"est_shared_p_r"`, `"est_shared_p_s"`, `"est_shared_r_s"`, `"est_shared_p_r_s"`, `"fix"` |

Unstructured is the only correlated option here, since regions,
populations, seasons and sexes have no ordering. Note that `NAA_pe_spec`
shares the correlation parameters across a dimension
(e.g. `"est_shared_r"` gives every region the same $`\rho`$, with
independent shocks), while `NAA_re_region = "us"` correlates the shocks
themselves.

#### Standard deviations

| Argument | Description |
|----|----|
| `NAA_sigma_popblk_spec`, `NAA_sigma_regionblk_spec`, `NAA_sigma_yearblk_spec`, `NAA_sigma_seasblk_spec`, `NAA_sigma_ageblk_spec`, `NAA_sigma_sexblk_spec` | `"constant"` (default) or a list of integer vectors assigning indices to blocks, as for the `M_*blk_spec` arguments |

Blocking shares a standard deviation and never removes a cell from the
state. Only `NAA_re = "iid"` allows year or age blocks, while season
blocks work under every `NAA_re` except with `NAA_re_season = "us"`.

## Movement

Configured via
[`Setup_Mod_Movement()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md)
(EM) or
[`Setup_Sim_Movement()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Movement.md)
(OM).

SPoRC implements two movement parameterizations, plus a fixed-matrix
escape hatch.

#### Movement type (`move_type`)

| Value | Description |
|----|----|
| `0` / `"unstructured"` | Unstructured Markov. Transition probabilities estimated via multinomial logit, with region 1 as the reference category. Supports blocking by population, age, year, season, and sex |
| `1` / `"ctmc"` | CTMC. An instantaneous rate matrix $`Q = D + Z`$ is built from diffusion ($`D`$, scaled by region area) and taxis ($`Z`$, directional preference), and transition probabilities are $`\mathbf{P} = \exp(Q)`$ |

#### Fixed movement (`use_fixed_movement = 1`)

This option bypasses estimation entirely, and `Fixed_Movement` is
supplied as an array
`[p × r_\text{from} × r_\text{to} × y × \tau × a × s]`.

#### Unstructured Markov block structure (`move_type = 0`)

Each dimension can be pooled (`'constant'`) or blocked:

| Argument | Description |
|----|----|
| `Movement_popblk_spec` | Population blocks |
| `Movement_ageblk_spec` | Age blocks (e.g., `list(1:5, 6:30)` for age-dependent movement) |
| `Movement_yearblk_spec` | Year blocks |
| `Movement_seasblk_spec` | Season blocks |
| `Movement_sexblk_spec` | Sex blocks |

#### CTMC configuration (`move_type = 1`)

| Argument | Description |
|----|----|
| `ctmc_move_dat` | Data frame of covariates with columns `pop`, `regions`, `years`, `seas`, `ages`, `sexes`, plus any variables in the formulas |
| `diffusion_formula` | R formula for diffusion (e.g., `~ 1`, `~ bs(years, df = 4)`) |
| `preference_formula` | R formula for taxis/preference |
| `adjacency_mat` | Square `[n_regions × n_regions]` 0/1 connectivity matrix with a zero diagonal (fully connected is `1 - diag(n_regions)`) |
| `area_r` | Numeric vector of region areas (scales diffusion rates) |
| `ctmc_diffusion_bounds` | How the off-diagonal generator entries are kept non-negative: `"none"` (0), `"softplus"` (1, smoothed with width `ctmc_diffusion_eps`), or `"upwind"` (2, diffusion plus the positive part of taxis) |
| `ctmc_diffusion_eps` | Softplus width (default `0.1`), only read under `"softplus"`. Also acts as a minimum exchange rate on each edge |
| `ctmc_scale_by_seasdur` | 0/1 (default `1`). `1` treats the generator as an annual rate and uses `Q * seasdur[s]` each season |
| `move_expm_nsub` | How matrix exponentials are evaluated: `0` (default) is exact, and a power of two `n` uses `n` backward Euler substeps. See below |

#### Movement and mortality sequencing (`move_timing`)

Controls the order of movement and mortality within a season. The
options are the same when total mortality is equal across regions, when
it is zero, or when there is no movement, so single-region models are
not affected.

| Value | Sequencing |
|----|----|
| `0` / `"movement_first"` (default) | Movement then mortality |
| `1` / `"mortality_first"` | Mortality then movement |
| `2` / `"simultaneous"` | Movement and mortality act simultaneously, via `expm(Q * seasdur - diag(Z))` |

`move_timing = 2` requires an estimated CTMC generator (`move_type = 1`
with `use_fixed_movement = 0`). Quantities observed within a season
follow the same setting:

| Quantity | `0` | `1` | `2` |
|----|----|----|----|
| Spawning biomass | Post-movement location | Pre-movement location | Partially redistributed, `expm(A * t_spawn)` |
| Catch, discards | Baranov, post-movement | Baranov, pre-movement | Season-integrated abundance (spatial Baranov) |
| Fishery index | Post-movement `N` | Pre-movement `N` | Season-integrated abundance |
| Survey index | `N * exp(-t_srv * Z)` | `N * exp(-t_srv * Z)` | Snapshot, `expm(A * t_srv) N` |
| Tag recaptures | Baranov on tag cohort | Baranov on tag cohort | Season-integrated tag abundance |

where `A = t(Q) * seasdur - diag(Z)`. Equilibrium initialization,
per-recruit reference points and projections use the same seasonal
operator. Full equations are in the *Description of Model Equations*
vignette.

#### Evaluating the matrix exponential (`move_expm_nsub`)

`move_expm_nsub` sets how the exponential of the generator is evaluated,
both for the `Movement` array and for the `move_timing = 2` seasonal
operator.

| Value                    | Scheme                                    |
|--------------------------|-------------------------------------------|
| `0` (default)            | Exact, `Matrix::expm(A)`                  |
| `n >= 1`, a power of two | Implicit (backward Euler), `(I - A/n)^-n` |

Larger `n` applies the step over `n` substeps by repeated squaring,
which is why `n` must be a power of two. The implicit scheme gives a
cheaper gradient, which helps most with many regions and strata, but it
is first order in `1/n` and so less accurate. On a six-region example
with `Z` between 0.25 and 0.42:

| `n`  | max abs error in the operator | error in survival |
|------|-------------------------------|-------------------|
| 1    | 1.3e-1                        | 4.6e-2            |
| 8    | 2.1e-2                        | 7.0e-3            |
| 64   | 2.8e-3                        | 9.0e-4            |
| 1024 | 1.8e-4                        | 5.6e-5            |

At `n = 1` survival is `1 / (1 + Z)` rather than `exp(-Z)`, so we would
use `n` in the hundreds if the intent is to approximate the exponential.
Movement fractions stay non-negative and sum to one at any `n`.

#### Movement random effects (`move_year_re`, `move_age_re`, `move_pop_re`, `move_seas_re`, `move_sex_re`)

Deviations are added to a region’s habitat preference (CTMC, one per
region) or to the logit of an origin-destination pair (unstructured, one
per pair). Five switches set how they vary over the other dimensions,
combined as a Kronecker product of the correlations as in the numbers at
age state:

| Switch | Values | Correlation over the dimension |
|----|----|----|
| `move_year_re` | `"none"`, `"iid"`, `"ar1"`, `"dsem"` | AR1 under `"ar1"` |
| `move_age_re` | `"none"`, `"iid"`, `"ar1"` | AR1 under `"ar1"` |
| `move_pop_re`, `move_seas_re`, `move_sex_re` | `"none"`, `"iid"`, `"us"`, or a block list such as `list(1:2, 3)` | Unstructured under `"us"`, $`n(n-1)/2`$ parameters shared by every pair |

`"none"` gives no deviations, `"iid"` one per level, and a block list
shares deviations within each block. Years and ages do not take block
lists (`Movement_yearblk_spec` and `Movement_ageblk_spec` on the mean
are used instead). `move_re_pops`, `move_re_years`, `move_re_seas`,
`move_re_ages` and `move_re_sexes` restrict the deviations to those
levels.

`move_pe_pars` holds the log standard deviation and any AR1
correlations, shared through `move_pe_spec` (`"est_all"`, default, one
set per pair; `"est_shared"`, one set for every pair; or a block list
over `input_list$data$move_pairs`). The deviations are random effects
with `random = "move_devs"` in
[`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md),
and penalized fixed effects otherwise. `"dsem"` on the year switch gives
every cell to
[`Setup_Mod_DSEM()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)
as its own series, as do the `"dsem"` options for the numbers at age
state, growth parameters and semi-parametric growth.

#### Additional movement controls

| Argument | Description |
|----|----|
| `do_recruits_move` | 0 = age-1 fish do not move; 1 = recruits follow the movement matrix |
| `Use_Movement_Prior` | 0/1 toggle for Dirichlet movement priors (unstructured) |
| `Movement_prior` | Data frame with `pop`, `region_from`, `year`, `seas`, `age`, `sex`, `alpha` (Dirichlet concentration vector of length `n_regions`) |

------------------------------------------------------------------------

## Catch, Fishing Mortality, and Discards

Configured via
[`Setup_Mod_Catch_and_F()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md).

#### Catch conditioning

| Argument | Description |
|----|----|
| `ObsCatch` | Observed aggregate catch `[r × y × τ × f]` |
| `ObsCatch_pop` | Population-specific catch `[p × r × y × τ × f]` |
| `catch_units` | Per-fleet: 0 = abundance, 1 = biomass |
| `Use_F_pen` | 0/1 toggle for the fishing mortality deviation penalty (`Fmort_nLL`); see [Which deviations are penalized](#which-deviations-are-penalized) |
| `sigmaC_spec` / `sigmaC_pop_spec` | Catch observation-error estimation |

#### Fishing mortality process error

`ln_F_devs` (annual log-scale deviations about `ln_F_mean`) can follow
one of three process-error structures, set via `Fdev_model`:

| String  | Description                             |
|---------|-----------------------------------------|
| `"iid"` | Independent annual deviations (default) |
| `"rw"`  | Random walk                             |
| `"ar1"` | First-order autoregressive              |

`Fdev_pen_center` (`"fixed"`, default, or `"own_mean"`) sets where the
iid penalty is centered (see the deviation penalty centering in
Recruitment). `"own_mean"` leaves `ln_F_mean` unidentified unless it is
fixed with `ln_F_mean_spec = "fix"`. Note that the default iid penalty
acts as a hidden “biomass tracks catch” prior when catch trends
strongly, which `Fdev_model = "rw"` generally fixes better than
re-centering.

`ln_F_mean_spec = "fix"` maps `ln_F_mean` off, so the deviations are
annual log F outright ($`F = \exp(\epsilon)`$). It must be paired with
`Fdev_pen_center = "own_mean"`, `Fdev_model = "rw"`, or `Use_F_pen = 0`.

`sigmaF_spec` and `Fdev_rho_spec` set the sharing of `ln_sigmaF` and
`Fdev_rho` following the [Parameter sharing
conventions](#parameter-sharing-conventions) (`Fdev_rho` is only read
under `"ar1"`). Under `"rw"` and `"ar1"`, catch years need not be
contiguous, and across a closure the transition is taken over the whole
gap (see
[`vignette("c_model_equations")`](https://chengmatt.github.io/SPoRC/dev/articles/c_model_equations.md)).

#### Discard and retention framework

SPoRC decomposes total fishing mortality at age into retained and
dead-discard components:

``` math
F_{p,r,\tau,a,s} = \sum_f F_{r,\tau,f} \left[\underbrace{\text{sel}_{a,f} \cdot \text{ret}_{a,f}}_{\text{retained}} + \underbrace{\text{sel}_{a,f} \cdot (1 - \text{ret}_{a,f}) \cdot \text{dmr}_f}_{\text{dead discards}}\right]
```

| Argument | Description |
|----|----|
| `ret_sel_model` | Retention selectivity functional form (same options as `fish_sel_model`) |
| `ret_sel_blocks` | Retention selectivity time blocks |
| `cont_tv_ret_sel` | Continuous time-varying retention selectivity |
| `ret_selex_type` | `"age"` (default) or `"length"`. When selectivity is also by length, $`\text{ret}_{a,f}`$ is averaged over the fish the fleet selects at each age, not over every fish of that age. Use `fish_waa_selected = 1` as well when discards are in biomass, so that discarded fish weigh less than landed ones |
| `dmr_mean_spec` | Estimation structure for dead discard mortality rate means |
| `dmr_dev_spec` | Estimation structure for DMR deviations: `"fix"` (default) or `"est_all"` |
| `Use_dmr_pen` | 0/1 toggle for the DMR deviation penalty (`dmr_nLL`); must be `1` when `dmr_dev_spec = "est_all"` |
| `discard_units` | Per-fleet: 0 = abundance, 1 = biomass, 2 = abundance fraction, 3 = biomass fraction |
| `ObsDiscard` / `ObsDiscard_pop` | Observed aggregate and population-specific discards |
| `sigmaD_spec` / `sigmaD_pop_spec` | Discard observation-error estimation |

#### Estimating discard mortality rates

`dmr_dev_spec = "est_all"` estimates a deviation in every fished region,
year, season and fleet, not only where there are discard observations,
since `dmr` enters $`Z`$ and so affects predicted retained catch,
indices and compositions:

``` math
C_{a} = \frac{F^{\text{ret}}_{a}}{Z_{a}} N_{a} \left(1 - e^{-Z_{a}}\right)
```

where $`F^{\text{ret}}_{a}`$ is retained fishing mortality at age $`a`$,
$`Z_{a}`$ total mortality and $`N_{a}`$ numbers at age. Only true
closures (no catch fit, and a recorded zero catch rather than `NA`) are
left out. Note that a fleet with full retention (the default) has no
dead discards, so `dmr` drops out of the model entirely; see
[`vignette("s_discard_retention")`](https://chengmatt.github.io/SPoRC/dev/articles/s_discard_retention.md).

#### Which deviations are penalized

The `ln_F_devs`, `logit_dmr_devs` and `ln_RecDevs` penalties apply only
to the deviations that are estimated, read from the map when
[`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md)
builds the model, so a deviation mapped off by hand after setup is
neither estimated nor penalized:

``` r

# drop dmr deviations for a stretch of years, penalty included
mp <- array(input_list$map$logit_dmr_devs, dim = dim(input_list$par$logit_dmr_devs))
mp[, 10:20, , ] <- NA
input_list$map$logit_dmr_devs <- factor(mp)
```

A deviation mapped off is fixed at its value in `$par` (zero by
default), and under `Fdev_model = "rw"` or `"ar1"` it is dropped from
the sequence, widening the gap between its neighbors. For `ln_RecDevs`
this matters most when `ln_sigmaR` is estimated, since fixed deviations
would otherwise pull $`\sigma_R`$ low.

------------------------------------------------------------------------

## Biological Inputs

Supplied via
[`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md)
(EM) or
[`Setup_Sim_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Biologicals.md)
(OM).

| Input | Dimensions | Description |
|----|----|----|
| `WAA` | `[p × r × y × τ × a × s]` | Spawning weight-at-age (used for SSB) |
| `WAA_fish` | `[p × r × y × τ × a × s × f]` | Fishery-specific weight-at-age. Defaults to `WAA` if `NULL` |
| `WAA_srv` | `[p × r × y × τ × a × s × f]` | Survey-specific weight-at-age. Defaults to `WAA` if `NULL` |
| `MatAA` | `[p × r × y × τ × a × s]` | Maturity-at-age. Only the product of `WAA` and `MatAA` enters SSB, so fecundity can be supplied as `MatAA = fecundity / WAA` (exact only under `waa_model = "data"`) |
| `SizeAgeTrans` | `[p × r × y × τ × l × a × s]` | Size-age transition matrix, shared by every fleet. Required when `fit_lengths = 1` |
| `SizeAgeTrans_fish`, `SizeAgeTrans_srv` | `NULL` or `[p × r × y × τ × l × a × s × f]` | Optional per-fleet size-age keys. `NULL` (default) uses `SizeAgeTrans`. Only under `growth_model = "none"` |
| `fit_lengths` | 0/1 | Toggle for fitting length compositions |
| `do_caal` | 0/1 | Reports the joint arrays at length and age (`Fish_caal`, `Fish_caal_discard`, `Srv_caal`). Requires `fit_lengths = 1`, and is turned on when conditional age-at-length data are supplied. These arrays are large, so leave off unless needed |
| `growth_model` | `"none"` / `"vb_schnute"` / `"richards"` | `"vb_schnute"` builds each fleet’s size-age key from von Bertalanffy parameters in Schnute’s form (`L1` at `growth_A1`, `L2` at `growth_A2`, `K`, `CV1`, `CV2`). `"richards"` adds a sixth parameter `rho`. Requires `fit_lengths = 1` |
| `ln_growth_pars` (via `...`) | `[p × r × s × n]` | Starting values for `L1, L2, K, CV1, CV2` (then `rho`), log scale. The defaults are placeholders, so supply your own |
| `growth_spec` | `"est_all"` / `"est_shared_r"` / `"est_shared_s"` / `"est_shared_r_s"` / `"fix"`, or with `pop` (e.g., `"est_shared_pop_r"`) | How the growth parameters are shared across populations, regions and sexes. `growth_fix` fixes individual parameters |
| `growth_pop_group` | `[p]` | Groups of populations, for a `growth_spec` or `growth_tv_spec` that shares across populations (`"est_shared_pop"` and its combinations). Default is one group |
| `growth_settle_time` | `[p]` | Years from the start of the year to when each population starts growing, so a population that settles in July starts its curve then. Default is 0 for all |
| `growth_A1`, `growth_A2` | scalars | Reference ages for `L1` and `L2`; `growth_A2 = "Linf"` makes `L2` the asymptote |
| `growth_len_lower` | `[l]` | Lower edges of the length bins (`lens` are midpoints) |
| `growth_cv_type`, `growth_sd_type`, `growth_dist` | `"len"` / `"age"`; `"cv"` / `"sd"`; `"normal"` / `"lognormal"` | Whether the CV is interpolated on length or age; whether `CV1`, `CV2` are CVs or standard deviations; the distribution of length at age |
| `growth_plus_group` | `"mixture"` / `"curve"` | `"mixture"` (default) uses the survivorship-weighted mean length of the ages in the plus group; `"curve"` reads the curve at the plus-group age |
| `growth_tv_model` | `NULL` or per parameter | Time variation of each growth parameter: `"none"`, `"iid"`, `"rw"` or `"dsem"`, in parameter order or named (`L1`, `L2`, `K`, `CV1`, `CV2`, `rho`). Realized values are reported as `growth_pars_y` |
| `growth_tv_years` | `NULL`, a vector, or a list | Calendar years each parameter’s deviations are active (`NULL` = every year) |
| `growth_tv_link` | `"log"` / `"logit"` | Scale of the deviations; `"logit"` keeps the parameter inside `growth_par_bounds` |
| `growth_par_bounds` | `[n × 2]` | Lower and upper bounds per growth parameter, natural scale; required under the logit link |
| `growth_tv_sigma_spec` | `"fix"` / `"est"` | Whether the deviation standard deviations are estimated (starting values in `growth_pe_pars`). `growth_rw_init_sigma` sets the first year of a random walk |
| `growth_tv_spec` | `"est_all"` / `"est_shared_r"` / `"est_shared_s"` / `"est_shared_r_s"` | How the deviation series are shared across regions and sexes |
| `growth_tv_type` | `"curve"` / `"cohort"` | `"curve"` (default) reads each year’s sizes off that year’s curve. `"cohort"` grows each cohort from the size it has already reached, by the increment the current year’s parameters give |
| `growth_semipar` | `"none"` / `"iid"` / `"rw"` / `"2dar1"` / `"3dmarg"` / `"3dcond"` / `"dsem"` | Semi-parametric growth: a year-by-age surface of deviations on the parametric mean length at age, using the same process errors as the semi-parametric selectivity forms |
| `growth_semipar_spec` | `"fix"` / `"est"` | Whether the surface’s process error parameters are estimated (starting values in `growth_pe_pars`) |
| `growth_semipar_ages`, `growth_semipar_years` | `NULL` or vectors | Ages and calendar years the surface covers; deviations are zero elsewhere. Projected years (`n_proj_yrs_devs`) are always covered |
| `LenBinMap` | `NULL` or `[l × l_\text{obs}]` | Maps model length bins onto the bins the compositions are recorded on (rows sum to one), applied inside the likelihood and in the operating model |
| `CAAL_LenBinMap` | `NULL` or 0/1 `[l × l_\text{caal}]` | Which model length bins each row of the conditional age-at-length data covers. Rows need not sum to one |
| `AgeingError` | `NULL`, `[a × a_\text{obs}]` or `[y × a × a_\text{obs}]` | Maps model ages onto observed ages, for misclassification, coarser observed bins, or both. Rows sum to one (or zero to drop a model age) |
| `AgeingError_fish`, `AgeingError_srv` | `NULL`, `[a × a_\text{obs} × n_f]` or `[y × a × a_\text{obs} × n_f]` | Per-fleet ageing error. `NULL` (default) uses `AgeingError`. Every fleet must use the same observed age bins |
| `waa_model`, `wt_len_pars` | `"data"` / `"wt_len"`; 2 values or `[p × r × s × 2]` | `"data"` (default) reads weight at age from the `WAA*` arguments. `"wt_len"` derives `WAA`, `WAA_fish` and `WAA_srv` from each key and $`W = aL^b`$. Under `"wt_len"`, `Get_Reference_Points` needs `rep` from a fitted model |

Growth is not seasonal: the curve depends only on elapsed time, so
splitting the year into seasons does not change size at age, and each
fleet reads the curve at its own timing. In the operating model, growth
deviations are kept at the fit’s values in a conditional self test and
drawn in a joint self test and in closed-loop projections (or with
[`Setup_Sim_Growth_RE()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Growth_RE.md)
for an operating model built by hand).

------------------------------------------------------------------------

## Observation Model: Indices and Compositions

Indices and compositions are configured together for fishery fleets
([`Setup_Mod_FishIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md))
and survey fleets
([`Setup_Mod_SrvIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md)).

#### Indices of abundance

| Argument | Description |
|----|----|
| `ObsFishIdx` / `ObsSrvIdx` | Observed index values |
| `ObsFishIdx_SE` / `ObsSrvIdx_SE` | Log-scale standard errors |
| `fish_idx_type` / `srv_idx_type` | `"abd"` abundance, `"biom"` biomass, `"none"` |
| `ObsFishIdx_pop` / `ObsSrvIdx_pop` | Population-specific indices (separate likelihood contribution) |
| `ObsFishIdx_pop_SE` / `ObsSrvIdx_pop_SE` | Population-specific index SEs |

#### Reporting once a year in a seasonal model

A season is a step in the population dynamics, not necessarily a
reporting period, and every data source has a `_seas_Type` that says
which applies:

| Value | What it does |
|----|----|
| `"spltSeas"` | Fit the observation against the prediction for its own season. Default |
| `"aggSeas"` | Sum the prediction over every season of the year and fit it against one observation (a fishery index weights the seasons by fishing mortality instead) |

The annual observation sits in one season per region and year (only one
may be turned on in the `Use` array), and its likelihood is reported in
that season. The settings are per fleet:

| Function | Arguments |
|----|----|
| [`Setup_Mod_Catch_and_F()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md) | `Catch_seas_Type`, `Discard_seas_Type`, `CatchAA_seas_Type`, `DiscardAA_seas_Type`, and their `_pop` counterparts |
| [`Setup_Mod_FishIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md) | `FishIdx_seas_Type`, `FishAgeComps_seas_Type`, `FishLenComps_seas_Type`, the discard versions, and their `_pop` counterparts |
| [`Setup_Mod_SrvIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md) | `SrvIdx_seas_Type`, `SrvIdxAA_seas_Type`, `SrvAgeComps_seas_Type`, `SrvLenComps_seas_Type`, and their `_pop` counterparts |

A composition set to `"aggSeas"` is built from the numbers at age summed
over the year, so a season with more catch counts for more.

``` r

# a fleet that lands catch all year but reports one annual total and one annual
# age composition, both placed in season 1
input_list <- Setup_Mod_Catch_and_F(
  input_list,
  ObsCatch = ObsCatch,          # the year's total sitting in season 1, zero elsewhere
  UseCatch = UseCatch,          # 1 in season 1 only
  Catch_seas_Type = "aggSeas",
  ...
)
```

Note that fishing mortality is still estimated by season, so the F
deviations should be shared across seasons or the seasonal pattern
fixed. An index measured at a point in time belongs in its own season
with its own `t_srv`, while `"aggSeas"` is for data that accumulate over
the year. A fishery index under `"aggSeas"` weights each season by its
fully selected fishing mortality,
$`I_{y} = \sum_{\tau} F_{\tau} I_{\tau} / \sum_{\tau} F_{\tau}`$. The
operating model reports the same way through
[`Setup_Sim_Fishing()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fishing.md)
and
[`Setup_Sim_Survey()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Survey.md).

#### Age-disaggregated observations

`SPoRC` generally fits catch and indices as an aggregate with a
composition, while ICES assessments generally fit catch and index at age
directly, each age with its own catchability and variance. The two are
not interchangeable under a lognormal likelihood, and a fleet uses one
form or the other:

| Argument                        | Data source           |
|---------------------------------|-----------------------|
| `ObsCatchAA` / `UseCatchAA`     | Retained catch at age |
| `ObsDiscardAA` / `UseDiscardAA` | Discards at age       |
| `ObsSrvIdxAA` / `UseSrvIdxAA`   | Survey index at age   |

Each has a `_pop` counterpart with a leading population dimension.

##### How a data source is reported

Every at-age array is dimensioned
`[n_regions, n_years, n_seas, n_obs_ages, n_sexes, n_fleets]`, where the
ages are the observed ages of the fleet’s ageing error matrix. A `Type`
sets which of regions and sexes are reported separately:

| String         | Regions  | Sexes           |
|----------------|----------|-----------------|
| `"agg"`        | summed   | summed          |
| `"spltRaggS"`  | separate | summed. Default |
| `"aggRspltS"`  | summed   | separate        |
| `"spltRspltS"` | separate | separate        |

`CatchAA_Type`, `DiscardAA_Type` and `SrvIdxAA_Type` (and their `_pop`
versions) take one setting for every fleet, one per fleet, or the year
and fleet grammar, and a summed dimension has its observation in index
one. A change in reporting part way through a series is given as:

``` r

CatchAA_Type = c("spltRspltS_Year_1-20_Fleet_1",
                 "spltRaggS_Year_21-terminal_Fleet_1")
```

A fleet fit with `"2dar1"` cannot change its aggregation between years.
The sex dimension is required even for a fleet summed over sexes.

##### Ageing error

The prediction passes through the fleet’s ageing error matrix
(`AgeingError_fish` for catch and discards at age, `AgeingError_srv` for
the survey index at age, each defaulting to `AgeingError`), so the
prediction at observed age $`\tilde{a}`$ is

``` math
\hat{O}_{\tilde{a}} = \sum_{a} \hat{x}_{a} \, \Theta_{a,\tilde{a}}
```

where $`\hat{x}_{a}`$ is the model’s catch, discards or survey index at
model age $`a`$, with units and discard mortality already applied, and
$`\Theta_{a,\tilde{a}}`$ is the proportion of fish of model age $`a`$
read as observed age $`\tilde{a}`$ in that year by that fleet.

| Matrix | What the at-age data sources become |
|----|----|
| Identity (default) | Fit on the model’s ages, unchanged |
| Square, misreading only | Fit on the model’s ages, each prediction spread by the reading error |
| Fewer columns than rows | Fit on the observed ages, and the arrays, `sigma*AA_key` arrays and `"us"` correlations take the observed age count |

For example, a model with ages 1 to 6 whose catch at age is reported
with a 4+ group:

``` r

AgeingError <- cbind(diag(6)[, 1:3], rowSums(diag(6)[, 4:6])) # ages 4 to 6 read as 4+
# ObsCatchAA is then [n_regions, n_years, n_seas, 4, n_sexes, n_fish_fleets], and the
# prediction in the 4+ column is the catch at ages 4, 5 and 6 added together
```

Unlike compositions, the observations are absolute, so a row summing to
less than one removes catch from the prediction, and an observed age
that no model age maps to is not allowed.

##### Density and where the observation error comes from

An at-age data source has the same choices the aggregated index has, per
fleet:

| Argument | Options |
|----|----|
| `*AA_LikeType` | `"lognormal"` (default) or `"normal"` |
| `*AA_sigma_form` | `"none"` (default), `"data"`, `"est_additive"`, `"est_quadrature"` |
| `Obs*AA_SE` | Reported standard errors, shaped like the observations |

`"none"` uses the estimated parameter alone, `"data"` the reported
standard errors alone, and the other two combine them, added or in
quadrature.

##### Key matrices

Parameters are shared through integer key arrays
`[n_obs_ages, n_sexes, n_fleets]`, where equal entries share a parameter
and `NA` excludes one:

| Intent                | Key column for a fleet and sex |
|-----------------------|--------------------------------|
| One parameter per age | `1 2 3 4 5`                    |
| By age group          | `1 1 2 2 2`                    |
| One for the fleet     | `1 1 1 1 1`                    |
| Age not observed      | `NA`                           |

`sigmaCAA_key`, `sigmaDAA_key` and `sigmaSrvIdxAA_key` hold the
observation error. Catchability at age is not keyed; an index fit age by
age takes its age shape from `"nonparfree"` selectivity. A parameter
informed by fewer than two observations is not allowed, and fewer than
five gives a warning. A season that needs its own observation error
should be a separate fleet.

##### Correlation across ages

| Argument | Set in |
|----|----|
| `AgeObsCorr_catch`, `AgeObsCorr_discard` (and `_pop`) | [`Setup_Mod_Catch_and_F()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md) |
| `AgeObsCorr_srv_idx` (and `_pop`) | [`Setup_Mod_SrvIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md) |

| String | Meaning | Parameters per fleet |
|----|----|----|
| `"iid"` | Ages independent within a cell. Default | none |
| `"1dar1"` | AR(1) in age distance | 1 |
| `"us"` | Unstructured across ages | $`n_a(n_a-1)/2`$, over the observed ages |
| `"2dar1"` | Separable AR(1) over ages and years | 2 |

Each takes one setting for every fleet or one per fleet. `"1dar1"` is
defined on age distance, so gaps in the observed ages are allowed, while
`"2dar1"` needs a complete grid of observed ages and years (its year
correlation is `trans_rho_<data source>_year`). Sharing of the
correlations is set by `rho_catch_spec`, `rho_discard_spec` and
`rho_srv_idx_spec` (each with a `_pop` version), over region, sex and
fleet, and population for the `_pop` data sources:

| `rho_*_spec` | Meaning |
|----|----|
| `NULL` | `"est_shared_r_s"`, or `"est_shared_p_r_s"` for a `_pop` data source. Default |
| `"est_shared_r_s"` | One per fleet |
| `"est_shared_s"` | One per region and fleet |
| `"est_shared_r"` | One per sex and fleet |
| `"est_shared_r_s_f"` | A single correlation |
| `"est_all"` | One per region, sex and fleet |
| `"fix"` | Kept at their starting values |

One spec covers the age correlation, the year correlation and the
unstructured matrix together. A correlation on a fleet observing only
two or three ages is poorly identified and will tend to sit on its
bound.

##### Units

`catch_units` and `discard_units` apply as they do for the aggregated
data sources. For a lognormal likelihood with weight at age supplied as
data, `"abd"` and `"biom"` give the same likelihood, and they only
differ under `*AA_LikeType = "normal"` or when weight at age comes from
estimated growth.

##### Discards at age

Discards at age are total discards (the prediction is
$`D_{a}/\text{dmr}`$), so they need `discard_units` of `"abd"` or
`"biom"`.

##### Identifiability

An estimated observation error needs fishing mortality to be more
constrained than the data (e.g. through effort, blocks or a penalty),
since free annual F can reproduce every catch at age and drive the
estimated standard deviation toward zero.

#### Estimated index observation error (`sigmaFishIdx_spec` / `sigmaSrvIdx_spec`)

By default the reported index standard errors are used as they are
(`"fix"`), but an extra component can be estimated per fleet
(`ln_sigmaFishIdx`, `ln_sigmaSrvIdx`), with `sigmaFishIdx_pop_spec` and
`sigmaSrvIdx_pop_spec` for the population-specific indices:

| String | Total standard deviation |
|----|----|
| `"fix"` | The reported standard error, unchanged. Default |
| `"est_additive"` | Reported standard error plus the estimated component |
| `"est_quadrature"` | Reported standard error and estimated component added in quadrature |
| `"est_replace"` | The estimated standard deviation alone, as in several ICES assessments |

`sigmaFishIdx_map` and `sigmaSrvIdx_map` (with `_pop` variants) group
fleets, where fleets with the same value share a parameter and `NA`
fixes a fleet at its starting value. An estimated component is
confounded with a likelihood weight
([`Setup_Mod_Weighting()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
warns when both are used), and is not allowed with an `"mvn"` index.

#### Index error structure (`FishIdx_LikeType` / `SrvIdx_LikeType`)

| String | Description |
|----|----|
| `"lognormal"` | Default. SEs are log-scale standard deviations |
| `"normal"` | Normal on the arithmetic scale; SEs are arithmetic standard deviations |
| `"mvn"` | Multivariate normal on the arithmetic scale with a fixed covariance supplied via `FishIdx_Cov` / `SrvIdx_Cov` (one square matrix per `"mvn"` fleet, one row per fitted observation in array order) |

A population-specific index follows the same choice, but stays lognormal
under `"mvn"`. The operating model draws index observations under the
same structures. We would recommend `"lognormal"` for almost all
abundance indices, `"mvn"` for a model-based index that comes with a
covariance across years (e.g. from VAST or sdmTMB), and `"normal"` only
for series that can approach zero or when bridging an assessment that
fits on the arithmetic scale.

#### Index timing and age restriction

A fishery index is formed from the mean numbers available over the
season, $`N(1 - e^{-Z})/Z`$, while a survey index is a snapshot at its
`t_srv`.

| Argument | Description |
|----|----|
| `fish_idx_ages` / `srv_idx_ages` | Which ages enter each fleet’s index total: a list (one vector of ages per fleet, `NULL` = all) or an `[n_ages × n_fleets]` 0/1 array. Selectivity and compositions are unchanged (e.g., for an age-1 recruitment index) |

#### Selecting fish at length rather than at age

These options set whether a length-based selectivity is applied at age
(averaging over the lengths within an age) or at length. All require
length-based selectivity, and the weight options also require
`waa_model = "wt_len"` (and, for a survey, `srv_idx_type = "biom"`). If
selectivity is flat over the lengths an age covers, they make no
difference.

| Argument | Description |
|----|----|
| `FishLenComps_sel` / `SrvLenComps_sel` | `"age"` (default) or `"length"`, per fleet. `"age"` selects at age and spreads over lengths afterwards. `"length"` spreads each age over the fleet’s key first and selects by length, $`C_{l} = s(l)\sum_{a}P(l \mid a)\,N_{a}\!\left( 1 - e^{-Z_{a}} \right)F/Z_{a}`$. Use `"length"` when selectivity is length based and informed by the length compositions |
| `fish_waa_selected` / `srv_waa_selected` | 0/1 per fleet. `1` uses the mean weight of the fish the fleet takes at each age, $`\sum_{l}P(l \mid a)s(l)w(l)/\sum_{l}P(l \mid a)s(l)`$, instead of the population mean weight at age. The change in catch biomass is generally small. When retention is also by length, landed and discarded fish are weighed separately, and the change in discard biomass can be large |

#### Composition bin restriction (`*_bins`)

`*_bins` sets which observed bins a fleet’s compositions are fit over
(observed and expected compositions are both subset and renormalized),
which we would use for gears that never sample part of the range, such
as a fishery that never catches the youngest ages. Each takes a list
with one element per fleet (bin indices, or `NULL` for all bins) or an
`[n_obs_bins x n_fleets]` 0/1 array, on the observed bins.

| Data source | Fishery | Survey |
|----|----|----|
| Marginal age comps | `FishAgeComps_bins` | `SrvAgeComps_bins` |
| Marginal length comps | `FishLenComps_bins` | `SrvLenComps_bins` |
| Conditional age-at-length | `Fish_caal_bins` | `Srv_caal_bins` |
| Population-specific age comps | `FishAgeComps_pop_bins` | `SrvAgeComps_pop_bins` |
| Population-specific length comps | `FishLenComps_pop_bins` | `SrvLenComps_pop_bins` |
| Discard age comps | `FishAgeComps_discard_bins` |  |
| Discard length comps | `FishLenComps_discard_bins` |  |
| Population-specific discard age comps | `FishAgeComps_discard_pop_bins` |  |
| Population-specific discard length comps | `FishLenComps_discard_pop_bins` |  |

``` r

# the acoustic survey resolves ages 2-15 only; every other fleet fits all ages
SrvAgeComps_bins = list(NULL, 2:15, NULL, NULL)
```

Every fleet must keep at least two bins. For sex-joint compositions
(`spltRjntS`) the bins are dropped within each sex, and one-step-ahead
residuals use the same restricted bins.

#### Restricting bins versus remapping them

|  | What it does | When you need it |
|----|----|----|
| `AgeingError` / `LenBinMap` | Remaps. The expected composition is multiplied through an `[n_model_bins x n_obs_bins]` matrix, so it lands on the bins the data were recorded on | The data are on different bins from the model (e.g. 1 cm model bins and 5 cm length compositions, or ageing error) |
| `*_bins` | Drops. A subset of observed bins is fit and renormalized, and the rest are left out of the likelihood | The data are on the model’s bins, but part of the range is not informative |

They are applied in that order (remap, then restrict), and neither can
replace the other. For six model bins with expected proportions
`0.05, 0.10, 0.25, 0.30, 0.20, 0.10`:

|  | Result | Bins | What happened to the first two bins’ mass |
|----|----|----|----|
| `LenBinMap` collapsing pairs | `0.15, 0.55, 0.30` | 6 → 3 | Summed into the first observed bin |
| `*_bins = 3:6` | `0.29, 0.35, 0.24, 0.12` | 6 → 4 | Discarded, and the remaining four renormalized |

If bins 1 and 2 are fish the survey catches but records in a coarser
bin, the map is needed; if the survey never sees them, the restriction
is. Setup prints each restriction:

    SrvAgeComps_bins for fleet 2 is fitted over observed bins: 2, 3, 4, ..., 15

#### Composition likelihood families

Age and length compositions each accept one of eight likelihood
families:

| Value | Name | Likelihood |
|----|----|----|
| 0 | `"Multinomial"` | Multinomial |
| 1 | `"Dirichlet-Multinomial"` | Dirichlet-multinomial (overdispersion parameter $`\theta`$ estimated per fleet) |
| 2 | `"iid-Logistic-Normal"` | Logistic-normal, independent bins |
| 3 | `"1d-Logistic-Normal"` | Logistic-normal with AR(1) correlation across bins |
| 4 | `"2d-Logistic-Normal"` | Logistic-normal with AR(1) bin correlation and constant cross-sex correlation |
| 5 | `"iid-Logistic-Normal-miss0"` | Logistic-normal on the bins that were seen, independent |
| 6 | `"1d-Logistic-Normal-miss0"` | The same, correlated across bins |
| 7 | `"2d-Logistic-Normal-miss0"` | The same, correlated across bins and sexes |

These are set per data source via `comp_fishage_like`,
`comp_fishlen_like`, `comp_srvage_like`, `comp_srvlen_like`, and their
`_pop` and `_discard` variants.

##### Two ways to handle an empty bin

Forms 2 to 4 add `addtocomp` to every bin, while forms 5 to 7 drop the
empty bins and renormalize over the bins that remain. This is WHAM’s
`logistic-normal-miss0`, and is the one to use when bridging an
assessment written that way. Compared with forms 2 to 4, forms 5 to 7:

1.  scale the variance by the input sample size,
    $`\sigma^2_{y} = \exp(2\theta) / N_{y}`$,
2.  include the change of variables, so their likelihood values (and
    AIC) cannot be compared with forms 2 to 4, and
3.  constrain the bin correlation to be positive (forms 6 and 7).

Form 7, like form 4, needs a composition joint across sexes
(`"spltRjntS"`). A cell with fewer than two bins seen contributes
nothing, and one-step-ahead residuals are not available for forms 5 to
7.

#### Composition structure types

Each composition data source sets how its observations are aggregated
through a `_Type`, given as a year and fleet specification:

| Value | Structure |
|----|----|
| `"agg"` | Aggregated across sexes and regions |
| `"spltRspltS"` | Split by sex and region, with no implicit sex-ratio information |
| `"spltRjntS"` | Joint across sexes, split by region, preserving sex-ratio information |
| `"none"` | No data for this fleet and year |

A fishery that began sexing its samples in the eighth year of the series
reads:

``` r

FishAgeComps_Type = c("agg_Year_1-7_Fleet_1",
                      "spltRjntS_Year_8-terminal_Fleet_1")
```

`"agg"` is not allowed with the 2d logistic normal.

#### Data sources

SPoRC supports a full matrix of composition data sources, each
independently configurable:

| Category | Aggregate | Population-specific |
|----|----|----|
| Fishery age | `comp_fishage_like` | `comp_fishage_pop_like` |
| Fishery length | `comp_fishlen_like` | `comp_fishlen_pop_like` |
| Fishery discard age | `comp_fishage_discard_like` | `comp_fishage_discard_pop_like` |
| Fishery discard length | `comp_fishlen_discard_like` | `comp_fishlen_discard_pop_like` |
| Survey age | `comp_srvage_like` | `comp_srvage_pop_like` |
| Survey length | `comp_srvlen_like` | `comp_srvlen_pop_like` |

Each data source has its own ISS arrays, $`\theta`$ parameters
(log-scale overdispersion), and correlation parameters.

#### Conditional age-at-length

Conditional age-at-length data are supplied to
[`Setup_Mod_FishIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md)
(`ObsFish_caal`, `UseFish_caal`, `ISS_Fish_caal`, `Fish_caal_LikeType`,
`Fish_caal_Type`) and
[`Setup_Mod_SrvIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md)
(the `Srv_` versions), with weights `Wt_Fish_caal` and `Wt_Srv_caal` in
[`Setup_Mod_Weighting()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md).
Each observation is the age composition of fish aged from one length bin
(or one row of `CAAL_LenBinMap`), so the arrays are
`[r × y × τ × l × a × s × f]` and the input sample size is the number
aged from the bin.

| Argument | Options |
|----|----|
| `Fish_caal_LikeType`, `Srv_caal_LikeType` | `"none"`, `"Multinomial"`, `"Dirichlet-Multinomial"` |
| `Fish_caal_Type`, `Srv_caal_Type` | The same `"CompType_Year_x-y_Fleet_z"` strings as the marginal compositions; `spltRspltS` when each row holds one sex’s otoliths |
| `ln_Fish_caal_theta`, `ln_Srv_caal_theta` | Dirichlet-multinomial overdispersion, one per region and sex shared across length bins |

CAAL should be fit with the marginal length compositions and without the
marginal age compositions of the same fleet, which would count the same
fish twice. We would use `comp_const_obs = 0` with the
Dirichlet-multinomial. One-step-ahead residuals come from
`get_osa(comp_source = "Fish_caal")` or `"Srv_caal"`.

------------------------------------------------------------------------

## Likelihood Weights

Set on
[`Setup_Mod_Weighting()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md).
Each weight multiplies its likelihood component, so `0` drops a data
source from the fit without removing it from the model. Scalar weights
apply to a whole component, while composition weights are arrays
`[n_regions × n_years × n_seas × n_sexes × n_fleets]` (a scalar is
recycled).

#### Scalar weights

| Argument | Component |
|----|----|
| `Wt_Catch` | Aggregated catch |
| `Wt_Discard` | Aggregated discards |
| `Wt_FishIdx` | Fishery indices |
| `Wt_SrvIdx` | Survey indices |
| `Wt_F` | Fishing mortality deviation penalty |
| `Wt_D` | Discard mortality rate deviation penalty |
| `Wt_Rec` | Recruitment deviation penalty (see Recruitment; may also be an array) |
| `Wt_Init_Rec` | Initial age deviation penalty |
| `Wt_Tagging` | Tag recapture likelihood |

#### Composition weights

| Argument | Component |
|----|----|
| `Wt_FishAgeComps`, `Wt_FishLenComps` | Fishery age and length compositions |
| `Wt_SrvAgeComps`, `Wt_SrvLenComps` | Survey age and length compositions |
| `Wt_FishAgeComps_discard`, `Wt_FishLenComps_discard` | Discard compositions |
| `Wt_Fish_caal`, `Wt_Srv_caal` | Conditional age-at-length |

#### Population-specific weights

Every population-specific data source has its own weight
(`Wt_Catch_pop`, `Wt_Discard_pop`, `Wt_FishIdx_pop`, `Wt_SrvIdx_pop`,
`Wt_FishAgeComps_pop`, `Wt_FishLenComps_pop`, `Wt_SrvAgeComps_pop`,
`Wt_SrvLenComps_pop`, `Wt_FishAgeComps_discard_pop` and
`Wt_FishLenComps_discard_pop`), which has no effect in a
single-population model.

We would use the weights to turn a data source off or to reproduce
another assessment’s weighting rather than to tune the fit, and estimate
any down-weighting of compositions with the Dirichlet-multinomial or
Francis reweighting
([`run_francis()`](https://chengmatt.github.io/SPoRC/dev/reference/run_francis.md)).
The at-age data sources take the same weight as their aggregated
counterpart.

------------------------------------------------------------------------

## Tagging

Configured via
[`Setup_Mod_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md)
(EM) or
[`Setup_Sim_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Tagging.md)
(OM).

SPoRC implements a conventional mark-recapture framework (Brownie-type
likelihood) where tagged individuals follow the full seasonal population
dynamics, movement, mortality, and fishing after release. Tags are
tracked as release cohorts and recaptured by fishery fleets.

#### Switching tagging on

`use_conv_fish_tagging` is a 0/1 vector of length `n_fish_fleets`, with
`1` for fleets that recapture and report tags. All zeros (default) turns
tagging off.

#### Defining release cohorts

| Argument | Description |
|----|----|
| `conv_tag_release_indicator` | Data frame of release cohorts, one row each, with columns `regions`, `tag_years`, `tag_seas`. Every other tagging array is dimensioned by its row count |
| `conv_tag_release_platform` | Character matrix `[n_cohorts × 2]`, columns `platform` and `fleet`. `"population"` releases into the population directly (`fleet` is `NA`); `"fishery"` or `"survey"` releases through that fleet’s selectivity |
| `conv_tag_max_liberty` | Years at liberty tracked per cohort, which largely sets model size. Default `n_ages / 2` |

A cohort is a release event, not a release group, so splitting the same
tags across more rows makes the model larger.

#### Observations

| Argument | Description |
|----|----|
| `conv_tagged_fish` | Numbers released per cohort |
| `obs_conv_tag_fish_recap` | Observed recaptures, by cohort, year at liberty, and recapture cell |

#### What a tag has (`conv_fish_tag_attr`)

`conv_fish_tag_attr` sets which dimensions are recorded at release and
kept at recapture, built from `"p"` (population), `"a"` (age) and `"s"`
(sex): `"p_a_s"` (default), `"a_s"`, `"p_a"`, `"p_s"`, `"a"`, `"s"`,
`"p"`, `"none"`. Region and fleet are always kept, and a vector of
length `n_cohorts` lets release events differ. The pooling arguments
must agree with the attribution:

| Argument | Default | Use when |
|----|----|----|
| `conv_tag_pop_pool` | `as.list(1:n_pop)` | `list(1:n_pop)` when `"p"` is not recorded |
| `conv_tag_age_pool` | `as.list(1:n_ages)` | `list(1:n_ages)` when `"a"` is not recorded; custom groups such as `list(1:5, 6:10)` are allowed when it is |
| `conv_tag_sex_pool` | `as.list(1:n_sexes)` | `list(1:n_sexes)` when `"s"` is not recorded |

A pooling structure that does not match the attribution is overridden to
a single group with a warning.

#### Timing

| Argument | Description |
|----|----|
| `conv_tag_mixing_period` | Years (or seasons in a seasonal model) after release before recaptures enter the likelihood. Default `1` |
| `conv_tag_t_tagging` | Fraction of the season remaining at release: `1` at the start, `0.5` mid-season, `0` at the end. Scalar or one value per cohort. Default `1` |

#### Recapture likelihood (`conv_fish_tag_like`)

| String | Description |
|----|----|
| `"Poisson"` | Poisson on recapture counts (default) |
| `"NegBin"` | Negative binomial, overdispersion from `ln_conv_fish_tag_theta` |
| `"Multinomial_Release"` | Multinomial conditioned on the release cohort |
| `"Multinomial_Recapture"` | Multinomial conditioned on the recapture cell |
| `"Dirichlet-Multinomial_Release"` | Dirichlet-multinomial on the release conditioning |
| `"Dirichlet-Multinomial_Recapture"` | Dirichlet-multinomial on the recapture conditioning |

`ln_conv_fish_tag_theta` is only read by the negative binomial and
Dirichlet-multinomial forms.

#### Tag-loss parameters

Both are on the log scale, scalar or one value per release event, and
default to `-1000` (effectively zero).

| Parameter               | Spec argument             | Sharing options         |
|-------------------------|---------------------------|-------------------------|
| `ln_init_conv_tag_mort` | `init_conv_tag_mort_spec` | `"fix"`, `"est_shared"` |
| `ln_conv_tag_shed`      | `conv_tag_shed_spec`      | `"fix"`, `"est_shared"` |

Leaving a spec at `NULL` keeps the parameter fixed at its starting
value.

#### Reporting rates

| Argument | Description |
|----|----|
| `conv_tagrep_spec` | Sharing across region, fleet and block: `"est_all"`, `"est_shared_r"`, `"est_shared_f"`, `"est_shared_r_f"`, `"fix"`. Default `"fix"` |
| `conv_tag_fish_reporting_blocks` | Time blocking for reporting, same syntax as the selectivity and catchability blocks |
| `use_conv_tag_fishrep_prior` | `0`/`1`, whether reporting priors apply. Default `0` |
| `conv_tag_fishrep_prior` | Data frame with columns `region`, `block`, `fleet`, `mu`, `sd`, `type` |

`"est_shared_r"` requires the same block structure across regions within
a fleet, and `"est_shared_f"` the same across fleets within a region.
Reporting rate, tag loss and fishing mortality trade off against each
other, so we would fix reporting from a tag-seeding study (or place a
prior on it), estimate shedding only with double-tagging data, and keep
`conv_tag_max_liberty` no longer than the recoveries inform.

#### Weight

`Wt_Tagging` on
[`Setup_Mod_Weighting()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md).

------------------------------------------------------------------------

## Reference Points

Computed post-estimation via
[`Get_Reference_Points()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md).

The function accepts a `type` argument for spatial structure and a
`what` argument for the reference-point method. All methods project a
single recruit through the full age, season, and spatial structure to
compute SBPR and YPR.

#### Available methods

| `type` | `what` | Description | Multi-pop? |
|----|----|----|----|
| `"single_region"` | `"SPR"` | $`F_{\text{SPR}_x}`$, no movement |  |
| `"single_region"` | `"BH_MSY"` | Beverton-Holt $`F_\text{MSY}`$, no movement |  |
| `"multi_region"` | `"independent_SPR"` | Per-region $`F_{\text{SPR}_x}`$ ignoring movement | ✓ |
| `"multi_region"` | `"independent_BH_MSY"` | Per-region $`F_\text{MSY}`$ ignoring movement | ✓ |
| `"multi_region"` | `"global_SPR"` | Single $`F_{\text{SPR}_x}`$ applied uniformly across regions, with movement | ✓ |
| `"multi_region"` | `"global_BH_MSY"` | Single $`F_\text{MSY}`$ with movement (single-pop only) |  |
| `"multi_region"` | `"local_BH_MSY"` | Region-specific $`F_\text{MSY}`$ values jointly maximizing total yield under movement, solving equilibrium recruitment by origin with Newton-Raphson | ✓ |

#### Controls

| Argument | Description |
|----|----|
| `SPR_x` | Target SPR fraction (e.g., 0.4 for $`B_{40\%}`$) |
| `n_avg_yrs` | Terminal years to average demographic rates (selectivity, $`M`$, WAA, maturity, movement) |
| `calc_rec_st_yr` | First year for computing mean historical recruitment |
| `rec_age` | Recruitment lag used to exclude most-recent years from the mean |
| `calc_rec_yrs` | Model years to average recruitment over (e.g., `1:n_years`), overriding `calc_rec_st_yr` and `rec_age`. Returned as `mean_rec` |
| `is_discard_fleet` | Integer vector (per fleet) flagging discard-only fleets to exclude from landed yield in MSY calculations |
| `local_bh_msy_newton_steps` | Newton steps for equilibrium recruitment under `"local_MSY"`, and under the other MSY methods with several populations (default 6) |

------------------------------------------------------------------------

## Simulation and Closed-Loop MSE

The operating-model side uses a parallel set of `Setup_Sim_*` functions
that mirror the estimation-model pipeline but populate a `sim_list`
rather than `input_list`. Key simulation-specific functions:

| Function | Purpose |
|----|----|
| [`Simulate_Pop_Static()`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md) | Forward-project the OM without feedback (open-loop) |
| [`condition_closed_loop_simulations()`](https://chengmatt.github.io/SPoRC/dev/reference/condition_closed_loop_simulations.md) | Closed-loop MSE: periodically re-fits the EM, applies an HCR, and updates $`F`$ |
| [`simulation_data_to_SPoRC()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_data_to_SPoRC.md) | Converts OM output (with observation error) to `input_list` format for the EM |
| [`simulation_self_test()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md) | Simulation-estimation test: fits the EM back to OM-generated data |
| [`get_closed_loop_reference_points()`](https://chengmatt.github.io/SPoRC/dev/reference/get_closed_loop_reference_points.md) | Computes reference points inside the MSE feedback loop |

Key closed-loop arguments in
[`condition_closed_loop_simulations()`](https://chengmatt.github.io/SPoRC/dev/reference/condition_closed_loop_simulations.md):

| Argument | Description |
|----|----|
| `closed_loop_yrs` | Year range over which feedback is active |
| `assessment_period` | Frequency of EM re-fitting (e.g., every 2 years) |
| `use_true_values` | If `TRUE`, the HCR uses OM-truth instead of EM estimates (perfect-information benchmark) |

------------------------------------------------------------------------

## Estimation and Optimization

[`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md)
constructs the RTMB automatic-differentiation function, optimizes via
`nlminb`, and refines with Newton steps.

| Argument | Default | Description |
|----|----|----|
| `data` | required | `input_list$data` |
| `parameters` | required | `input_list$par` |
| `mapping` | required | `input_list$map` |
| `random` | `NULL` | Parameter names to marginalize as random effects (Laplace approximation) |
| `newton_loops` | `3` | Post-convergence Newton steps ($`\Delta\theta = -H^{-1}g`$) to reduce residual gradients |
| `do_optim` | `TRUE` | `FALSE` returns the un-optimized `MakeADFun` object for debugging |
| `nlminb_control` | `list(iter.max = 1e5, eval.max = 1e5, rel.tol = 1e-15)` | Passed to [`stats::nlminb`](https://rdrr.io/r/stats/nlminb.html) |
| `do_sdrep` | `FALSE` | `TRUE` runs `RTMB::sdreport()` (returned as `$sd_rep`) and the checks of [`post_optim_sanity_checks()`](https://chengmatt.github.io/SPoRC/dev/reference/post_optim_sanity_checks.md) (returned as `$post_optim_sanity_checks`) |
| `post_optim_sanity_checks_control` | `list(gradient_tol = 1e-3, se_tol = 100, corr_tol = 0.99)` | Largest absolute gradient, standard error and absolute correlation the checks accept |
| `tape_config` | `NULL` | Settings passed to [`RTMB::TapeConfig()`](https://rdrr.io/pkg/RTMB/man/Tape.html) (`vectorize`, `atomic`, `comparison`). `NULL` leaves the session’s settings alone |
| `tmb_config` | `NULL` | Settings passed to `TMB::config(..., DLL = "RTMB")`, such as `list(tmbad.sparse_hessian_compress = 1)`. `NULL` leaves them alone |

Note that `sdreport()` computes its Hessian by differencing the
gradient, so if the checks report a Hessian that is not positive
definite, rerun `RTMB::sdreport(obj, hessian.fixed = obj$he())` before
treating it as non-convergence. `tape_config` and `tmb_config` change
speed and memory rather than the objective, so a fit should be timed
both ways before keeping a setting.

#### Lognormal bias corrections (`bias_correct_pe`, `bias_correct_oe`)

Both are set on
[`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md)
(and
[`Setup_Sim_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md)
for the operating model), so one value covers the whole model.

| Argument | Default | Description |
|----|----|----|
| `bias_correct_pe` | `"rec"` | Which process deviations are centered on minus half their marginal variance: `"none"`, `"rec"` (recruitment and the initial ages) or `"all"` (those plus the numbers at age state) |
| `bias_correct_oe` | `0` | Predicts a lognormally fit observation at its mean rather than its median |

Each deviation is corrected by the marginal variance of its own process
error form, so random walk recruitment deviations
(`RecDevs_model = "rw"`) are not corrected, and `NAA_re = "3dcond"` is
not allowed under `"all"`. A recruitment bias ramp still scales the
recruitment correction for iid deviations, but is not used by the
operating model. `bias_correct_oe` applies to every data source fit with
a lognormal likelihood, and the operating model draws to match. Neither
switch affects catchability, movement, selectivity or growth process
errors.

#### Prior Jacobians (`prior_jacobian`)

Set on
[`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).
Several priors are stated on the natural scale of a parameter estimated
on a log or logit scale, which needs the log-Jacobian of the
transformation when sampling the posterior (MCMC), but not in a
penalized likelihood fit.

| Argument | Default | Description |
|----|----|----|
| `prior_jacobian` | `0` | `1` adds the log-Jacobian of the transformation to each prior stated on the natural scale |

| Prior | Estimated on | Added to the log prior under `prior_jacobian = 1` |
|----|----|----|
| Catchability, natural mortality, R0, `"par"` selectivity rows | log | Nothing needed, the prior is a normal on the log parameter |
| `"par_normal"` selectivity rows | log | The log parameter |
| Steepness (beta) | scaled logit | $`\log(h - 0.2) + \log(1 - h) - \log(0.8)`$ |
| Stray rate, tag reporting rate (beta) | logit | $`\log(p) + \log(1 - p)`$ |
| Recruitment apportionment, unstructured movement (Dirichlet) | multinomial logit | $`\sum_{k \in E} \log(p_k) + \log\left(\sum_{k \notin E} p_k\right)`$, with $`E`$ the proportions whose logits are estimated |
| `"value"` selectivity rows, CTMC movement (Dirichlet) |  | Nothing, there is no closed form |

We would leave it at `0` for a penalized likelihood fit, where it moves
the estimates, and turn it on before sampling with `tmbstan` or
`SparseNUTS`, neither of which adds the Jacobian. The term is added once
per estimated parameter, as read from the map.

------------------------------------------------------------------------

## Diagnostics

| Function | What it does |
|----|----|
| [`do_retrospective()`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md) | Sequentially peels terminal years and re-fits; reports Mohn’s $`\rho`$ per quantity |
| [`do_jitter()`](https://chengmatt.github.io/SPoRC/dev/reference/do_jitter.md) | Refits from perturbed starting values to test convergence stability |
| [`do_likelihood_profile()`](https://chengmatt.github.io/SPoRC/dev/reference/do_likelihood_profile.md) | Profiles the likelihood surface over user-specified parameters |
| [`do_francis_reweighting()`](https://chengmatt.github.io/SPoRC/dev/reference/do_francis_reweighting.md) | Computes Francis TA1.8 weights for composition data |
| [`run_francis()`](https://chengmatt.github.io/SPoRC/dev/reference/run_francis.md) | Iterative Francis reweighting loop (re-fits after each adjustment) |
| [`get_osa()`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md) | One-step-ahead residuals for compositions, conventional tagging, catch, discard and index data, and dsem covariates observed with error. See [`vignette("u_osa_residuals")`](https://chengmatt.github.io/SPoRC/dev/articles/u_osa_residuals.md) |
| [`do_runs_test()`](https://chengmatt.github.io/SPoRC/dev/reference/do_runs_test.md) | Runs test for serial correlation in residuals |
| [`dsem_estimates()`](https://chengmatt.github.io/SPoRC/dev/reference/dsem_estimates.md) | Estimate, standard error and p value of each dsem arrow, for one fit or stacked over several, such as retrospective peels |
| [`dsem_total_effect()`](https://chengmatt.github.io/SPoRC/dev/reference/dsem_total_effect.md) | Total effect of each dsem series on the others by lag, for a one year (`"pulse"`) or lasting (`"press"`) change, after [`dsem::total_effect()`](https://james-thorson-NOAA.github.io/dsem/reference/total_effect.html) (Thorson et al. 2024). See [`vignette("ag_dsem")`](https://chengmatt.github.io/SPoRC/dev/articles/ag_dsem.md) |
| [`get_model_rep_from_mcmc()`](https://chengmatt.github.io/SPoRC/dev/reference/get_model_rep_from_mcmc.md) | Extracts model report quantities across MCMC posterior draws (compatible with `adnuts` / `tmbstan`) |
| [`marg_AIC()`](https://chengmatt.github.io/SPoRC/dev/reference/marg_AIC.md) | Marginal AIC for models with random effects |

------------------------------------------------------------------------

## Plotting

| Function | Output |
|----|----|
| [`plot_all_basic()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_all_basic.md) | Multi-panel diagnostic overview |
| [`get_ts_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_ts_plot.md) | Time series: SSB, recruitment, $`F`$, catch, depletion |
| [`get_idx_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_idx_fits_plot.md) | Index fits (observed vs. predicted) |
| [`get_catch_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_catch_fits_plot.md) | Catch fits |
| [`get_comp_prop()`](https://chengmatt.github.io/SPoRC/dev/reference/get_comp_prop.md) | Composition fits (bubble plots / proportion plots) |
| [`get_selex_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_selex_plot.md) | Selectivity-at-age or selectivity-at-length |
| [`get_biological_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_biological_plot.md) | WAA, maturity, natural mortality |
| [`get_nLL_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_nLL_plot.md) | Likelihood component breakdown |
| [`get_retrospective_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_plot.md) | Retrospective trajectories |
| [`get_data_fitted_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_data_fitted_plot.md) | Data-availability timeline |
| [`plot_resids()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_resids.md) | Residual diagnostics |
| [`get_retrospective_relative_difference()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_relative_difference.md) | Relative difference plots for a retrospective analysis |

All plotting functions accept either a single fitted model or a list of
models for side-by-side comparison.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the same
figures for one object at a time: `plot(fit, type = "selex")` on a fit
from
[`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md),
`plot(retro, Rec_Age = 4)` on the results of
[`do_retrospective()`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md),
and `plot(osa)` on the residuals from
[`get_osa()`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md).
