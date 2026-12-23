# Case Study: EBS Pacific Cod

## Overview

*Disclaimer: this case study is a demonstration of how an existing
assessment can be set up in `SPoRC`. It is not an official stock
assessment and should not be used for management advice. Please refer to
the assessment document for official results.*

In this vignette, we will demonstrate how Model 24.1 of the 2024 eastern
Bering Sea Pacific cod assessment (Barbeaux et al. 2024), run in Stock
Synthesis 3, can be set up in `SPoRC`, and compare outputs from `SPoRC`
to the assessment. The assessment is a single-region, single season
model with 1 sex, a single fishery and a single bottom trawl survey, and
everything is fit at length:

| Source | Years | Observations | Likelihood |
|----|----|----|----|
| Catch | 1977–2024 | 48 | Lognormal |
| Survey abundance, in numbers | 1982–2024 | 42 | Lognormal, estimated extra SD |
| Fishery length compositions | 1977–2024 | 48 | Multinomial |
| Survey length compositions | 1982–1999, 2024 | 19 | Multinomial |
| Survey age compositions | 2000–2023 | 23 | Multinomial |

Ages run from $`a = 0`$ to $`a_{+} = 20`$, observed from 0 to 12 (12
accumulating). Fish are grown on 121 one centimeter population length
bins, and the compositions are recorded on 24 bins of 5 cm from 4.5.
Years run from $`y_{1} = 1977`$ to $`y_{\text{end}} = 2024`$.

First, let us load in any necessary packages and data.

``` r

library(SPoRC)
library(dplyr)
library(ggplot2)
data("sgl_rg_ebs_pcod_data")

dat <- sgl_rg_ebs_pcod_data
yrs <- dat$years
n_yrs <- length(yrs)
ages <- dat$ages
n_ages <- length(ages)
n_reg <- 1
n_sex <- 1
n_fish <- 1
n_srv <- 1
sigmaR <- dat$rec$sigmaR
```

The data object holds the model inputs, the assessment’s maximum
likelihood estimate (`dat$mle`), and its reported quantities
(`dat$ss3`), which we compare against.

## Model dimensions

We first set up the model dimensions with `Setup_Mod_Dim`. The region,
sex and season subscripts in
[`vignette("c_model_equations")`](https://chengmatt.github.io/SPoRC/dev/articles/c_model_equations.md)
all collapse to one. Note that the lengths here are the population bins,
not the coarser composition bins.

``` r

input_list <- Setup_Mod_Dim(
  years = yrs, ages = ages, lens = dat$lens,
  n_regions = n_reg, n_sexes = n_sex, n_fish_fleets = n_fish, n_srv_fleets = n_srv,
  n_seas = 1, n_pop = 1, natal_region = 1, verbose = FALSE
)
```

## Recruitment

Following the initialization of `input_list`, we can pass it into
`Setup_Mod_Rec` to parameterize recruitment dynamics. In the case of
eastern Bering Sea Pacific cod, recruitment is parameterized as such:

1.  Mean recruitment at age 0 at the start of the year, with annual
    deviations ($`\sigma_{R} = 0.6908`$) and no stock recruitment
    relationship,
2.  The first year’s ages 1 to 20 are set by twenty early deviations,
    all estimated and penalized as in the assessment, including the plus
    group (`equil_init_age_strc = "stoch_all"`; `"stoch_no_plus"` would
    keep the plus group deviation at zero and leave it out of the
    penalty),
3.  A separate initial equilibrium recruitment is penalized towards
    $`R_{0}`$ with the assessment’s standard deviation, $`\sigma_{R}`$
    over the average age, and
4.  Initial fishing mortality is kept at the assessment’s value, since
    `SPoRC` has no equilibrium catch to fit it to.

``` r

ave_age <- 1 / dat$growth$M - 0.5

input_list <- Setup_Mod_Rec(
  input_list = input_list,
  rec_model = "mean_rec", rec_dd = "global", rec_lag = 0, SR_ref_yr = 1, t_spawn = 0,
  sigmaR_spec = "fix", ln_sigmaR = array(log(sigmaR), dim = c(2, 1, n_reg)), sigmaR_switch = 1,
  do_rec_bias_ramp = 1,
  bias_year = dat$rec$bias_years - yrs[1] + 1,
  max_bias_ramp_fct = dat$rec$max_bias_adj,
  RecDevs_spec = "est_shared_pop_r", RecDevs_pen_center = "fixed", dont_est_recdev_last = 0,
  init_age_strc = 2, equil_init_age_strc = 2,
  InitDevs_spec = "est_shared_pop_r", InitDevs_pen_center = "fixed",
  rec_region_prop_spec = NULL,
  use_rinit = 1, Use_rinit_pen = 1, rinit_pen_sd = sigmaR / ave_age,
  init_F_form = "abs", init_F_spec = "fix",
  init_F_par = array(log(dat$mle$init_F), dim = c(n_reg, 1, n_fish)),
  ln_global_R0 = dat$mle$ln_R0, ln_rinit = dat$mle$ln_R0 + dat$mle$regime
)
```

The bias ramp years are given as indices of the recruitment deviations
(1 is the first model year), and each early deviation uses the ramp at
its own birth year.

Note that the assessment estimates initial fishing mortality (0.087) by
fitting it to an equilibrium catch of 42,500 t a year before 1977, with
a standard error of 0.01, so that catch informs it as closely as the
annual catches inform each year’s fishing mortality. `SPoRC` does not
have a likelihood for an equilibrium catch, so initial fishing mortality
could only be informed by the first year’s age structure. However, each
of the first year’s ages 1 to 20 has its own estimated deviation, and
any change in initial fishing mortality can be absorbed by those
deviations. Its estimate would then be determined by the penalty on the
deviations rather than by any data. Thus, initial fishing mortality is
kept at the assessment’s estimate (`init_F_spec = "fix"`), which is one
fewer parameter in the comparison below.

## Biological dynamics

Next, we parameterize the biological dynamics with
`Setup_Mod_Biologicals`. Natural mortality is fixed at 0.3866. Growth
follows the Richards curve (von Bertalanffy with a sixth parameter that
raises the lengths to a power), and weight-at-age is calculated from it
through the weight-length relationship. Maturity-at-age is taken from
the assessment, where maturity is length based and fixed, and
`LenBinMap` maps the population bins onto the composition bins.
Time-varying growth is specified as such:

1.  `growth_tv_model = c(L1 = "iid", K = "iid")` sets which parameters
    vary and how, with `growth_tv_years` giving each its own years,
2.  `growth_tv_link = "logit"` makes each deviation an offset inside the
    parameter’s bounds, and
3.  `growth_tv_type = "cohort"` advances size at age cohort by cohort,
    so each cohort grows from the size it has already reached.

The standard deviations of the growth deviations are in the time-varying
half of `growth_pe_pars`, one value per growth parameter (`L1`, `L2`,
`K`, `CV1`, `CV2`, `rho`), with a placeholder for the four that do not
vary.

``` r

g <- dat$growth
pe_start <- array(log(0.05), dim = c(1, n_reg, max(4, n_ages, 6), n_sex, 2))
pe_start[1, 1, 1:6, 1, 1] <- log(c(g$dev_sd[["L1"]], 1, g$dev_sd[["K"]], 1, 1, 1))
MatAA <- array(0, dim = c(1, n_reg, n_yrs, 1, n_ages, n_sex))
MatAA[1, 1, , 1, , 1] <- dat$MatAA

input_list <- Setup_Mod_Biologicals(
  input_list = input_list,
  WAA = NULL, MatAA = MatAA,
  fit_lengths = 1, SizeAgeTrans = NULL,
  AgeingError = dat$AgeingError,
  M_spec = "fix", Fixed_natmort = array(g$M, dim = c(1, n_reg, n_yrs, n_ages, n_sex)),
  addtocomp = dat$comp$addtocomp_len, comp_const_obs = 1, addtosrvidx = 0, addtofishidx = 0,
  growth_model = "richards",
  ln_growth_pars = array(log(dat$mle$growth[c("L1", "L2", "K", "CV1", "CV2", "rho")]), dim = c(1, n_reg, n_sex, 6)),
  growth_spec = "est_all", growth_fix = !g$est[c("L1", "L2", "K", "CV1", "CV2", "rho")],
  growth_A1 = g$A1,
  growth_A2 = if(g$A2 == 999) "Linf" else g$A2,
  growth_len_lower = dat$lens_lower, growth_L0 = dat$lens_lower[1],
  growth_plus_group = "mixture",
  growth_tv_model = c(L1 = "iid", K = "iid"), growth_tv_years = g$dev_years,
  growth_tv_link = "logit",
  growth_par_bounds = g$bounds[c("L1", "L2", "K", "CV1", "CV2", "rho"), ],
  growth_pe_pars = pe_start,
  growth_tv_sigma_spec = "fix",
  growth_tv_type = "cohort",
  waa_model = "wt_len", wt_len_pars = dat$wtlen,
  LenBinMap = dat$LenBinMap
)
```

The control file records a second reference age of 999 to mean that
$`L_{2}`$ is the asymptote itself, which the conditional on `growth_A2`
translates. Two ageing error definitions are supplied in `AgeingError`,
a biased reader through 2007 and an unbiased one after.

## Movement and tagging

Given that this is a single-region model, nothing moves and nothing is
tagged.

``` r

input_list <- Setup_Mod_Movement(input_list = input_list, use_fixed_movement = 1,
                                 Fixed_Movement = NULL, do_recruits_move = 0)
input_list <- Setup_Mod_Tagging(input_list = input_list, use_conv_fish_tagging = 0)
```

## Catch and fishing mortality

Fishery dynamics are then set up with `Setup_Mod_Catch_and_F`. The
assessment solves fishing mortality from the catch (the hybrid method),
while `SPoRC` estimates an unpenalized deviation in each year against
the assessment’s catch error, so both fit the catch almost exactly.

``` r

input_list <- Setup_Mod_Catch_and_F(
  input_list = input_list,
  ObsCatch = dat$ObsCatch, UseCatch = dat$UseCatch,
  Use_F_pen = 0, ln_F_mean_spec = "fix",
  sigmaC_spec = "fix", ln_sigmaC = array(log(dat$catch_se), dim = c(n_reg, n_yrs, 1, n_fish))
)
```

## Fishery compositions

The fishery is fit to lengths only. `FishLenComps_sel = "length"`
applies selectivity at length and sums over ages (instead of converting
it to age first), and `fish_waa_selected = 1` calculates the catch in
biomass from the selection weighted weight-at-age. The fishery’s
age-length key, selected weight-at-age and compositions are all
calculated at mid season, whatever month the data file records.

``` r

joint <- function(n) paste0("spltRjntS_Year_1-terminal_Fleet_", seq_len(n))
none <- function(n) paste0("none_Year_1-terminal_Fleet_", seq_len(n))

input_list <- Setup_Mod_FishIdx_and_Comps(
  input_list = input_list,
  FishLenComps_sel = "length", fish_waa_selected = 1,
  ObsFishIdx = array(NA_real_, dim = c(n_reg, n_yrs, 1, n_fish)),
  ObsFishIdx_SE = array(NA_real_, dim = c(n_reg, n_yrs, 1, n_fish)),
  UseFishIdx = array(0, dim = c(n_reg, n_yrs, 1, n_fish)),
  fish_idx_type = rep("none", n_fish), FishIdx_LikeType = rep("lognormal", n_fish),
  ObsFishAgeComps = array(NA_real_, dim = c(n_reg, n_yrs, 1, length(dat$obs_ages), n_sex, n_fish)),
  UseFishAgeComps = array(0, dim = c(n_reg, n_yrs, 1, n_fish)),
  ObsFishLenComps = dat$ObsFishLenComps, UseFishLenComps = dat$UseFishLenComps,
  ISS_FishLenComps = dat$ISS_FishLenComps,
  FishAgeComps_LikeType = rep("none", n_fish),
  FishLenComps_LikeType = rep("Multinomial", n_fish),
  FishAgeComps_Type = none(n_fish), FishLenComps_Type = joint(n_fish)
)
```

## Survey index and compositions

The survey index is in numbers, so weight-at-age does not enter it. The
extra standard deviation the assessment estimates is added to the
observed standard errors (`sigmaSrvIdx_spec = "est_additive"`), starting
at the assessment’s estimate. Survey ages are fit through the ageing
error definitions and lengths on the composition bins, all at mid year.

``` r

t_srv <- array(dat$t_srv, dim = c(n_reg, 1, n_srv))

input_list <- Setup_Mod_SrvIdx_and_Comps(
  input_list = input_list,
  ObsSrvIdx = dat$ObsSrvIdx, ObsSrvIdx_SE = dat$ObsSrvIdx_SE,
  UseSrvIdx = dat$UseSrvIdx,
  sigmaSrvIdx_spec = "est_additive",
  ln_sigmaSrvIdx = log(dat$mle$extra_sd),
  srv_idx_type = rep("abd", n_srv), SrvIdx_LikeType = rep("lognormal", n_srv),
  ObsSrvAgeComps = dat$ObsSrvAgeComps, UseSrvAgeComps = dat$UseSrvAgeComps,
  ISS_SrvAgeComps = dat$ISS_SrvAgeComps,
  ObsSrvLenComps = dat$ObsSrvLenComps, UseSrvLenComps = dat$UseSrvLenComps,
  ISS_SrvLenComps = dat$ISS_SrvLenComps,
  SrvAgeComps_LikeType = rep("Multinomial", n_srv),
  SrvLenComps_LikeType = rep("Multinomial", n_srv),
  SrvAgeComps_Type = joint(n_srv), SrvLenComps_Type = joint(n_srv),
  SrvLenComps_sel = "length"
)
```

## Fishery selectivity

Fishery selectivity is a double normal at length on the population bins,
in two blocks. The 1977 to 1989 block replaces the peak and the
ascending width of the base block, so two of the six parameters are
estimated in each block. `fish_sel_dbnrml_raw` leaves the ascending limb
as a raw Gaussian rather than rescaling it, and
`fish_sel_dbnrml_startbin` starts the limb at the first composition bin
rather than the first population bin, with bins below taking
$`(b / b_{\text{start}})^{2}`$ times the selectivity there.

``` r

input_list <- Setup_Mod_Fishsel_and_Q(
  input_list = input_list,
  fish_selex_type = "length",
  fish_sel_model = c("dbnrml_Fleet_1_Block_1", "dbnrml_Fleet_1_Block_2"),
  cont_tv_fish_sel = paste0("none_Fleet_", seq_len(n_fish)),
  fish_sel_blocks = c(paste0("Block_1_Year_1-", dat$sel$blocks[[4]][2] - yrs[1] + 1, "_Fleet_1"),
                      paste0("Block_2_Year_", dat$sel$blocks[[4]][2] - yrs[1] + 2, "-terminal_Fleet_1")),
  fish_q_blocks = paste0("none_Fleet_", seq_len(n_fish)),
  fish_fixed_sel_pars_spec = rep("est_all", n_fish),
  fish_sel_dbnrml_raw = matrix(c(1, 0), n_fish, 2, byrow = TRUE),
  fish_sel_dbnrml_startbin = rep(dat$startbin, n_fish),
  fish_q_spec = rep("fix", n_fish)
)
```

Block years are given as year indices, where 1 is the first model year.

## Survey selectivity

Survey selectivity is the same double normal, with independent annual
deviations on the ascending width from 1982 (`cont_tv_srv_sel = "iid"`),
and with the deviation standard deviation kept at the assessment’s
value. Catchability is estimated.

``` r

input_list <- Setup_Mod_Srvsel_and_Q(
  input_list = input_list,
  srv_selex_type = "length",
  srv_sel_model = paste0("dbnrml_Fleet_", seq_len(n_srv)),
  cont_tv_srv_sel = paste0("iid_Fleet_", seq_len(n_srv)),
  srv_sel_blocks = paste0("none_Fleet_", seq_len(n_srv)),
  srv_q_blocks = paste0("none_Fleet_", seq_len(n_srv)),
  srv_fixed_sel_pars_spec = rep("est_all", n_srv),
  srv_sel_devs_spec = rep("est_all", n_srv),
  srvsel_pe_pars_spec = rep("fix", n_srv),
  srv_sel_dbnrml_startbin = rep(dat$startbin, n_srv),
  srv_q_spec = rep("est_all", n_srv),
  t_srv = t_srv
)
```

## Weighting

The last helper function is `Setup_Mod_Weighting`, with one Francis
weight for each composition type. Stock Synthesis adds a constant to
every observed and expected proportion and then renormalizes, so each
composition likelihood is the `SPoRC` value scaled by
$`1 + n_{\text{bins}} \times c`$, and the weight is divided by that
factor.

``` r

va <- dat$var_adj
w_len_fish <- va$value[va$factor == 4 & va$fleet == dat$fish_fleets[1]]
w_len_srv  <- va$value[va$factor == 4 & va$fleet == dat$srv_fleets[1]]
w_age_srv  <- va$value[va$factor == 5 & va$fleet == dat$srv_fleets[1]]
n_obs_lens <- ncol(dat$LenBinMap)
n_obs_ages <- length(dat$obs_ages)

per_fleet <- function(w, n_fl) {
  arr <- array(1, dim = c(n_reg, n_yrs, 1, n_sex, n_fl))
  for(f in seq_len(n_fl)) arr[, , , , f] <- w
  arr
}

input_list <- Setup_Mod_Weighting(
  input_list = input_list,
  Wt_Catch = 1, Wt_FishIdx = 0, Wt_SrvIdx = 1, Wt_Rec = 1, Wt_F = 1, Wt_Tagging = 0,
  Wt_FishAgeComps = per_fleet(0, n_fish),
  Wt_FishLenComps = per_fleet(w_len_fish / (1 + n_obs_lens * dat$comp$addtocomp_len), n_fish),
  Wt_SrvAgeComps = per_fleet(w_age_srv / (1 + n_obs_ages * dat$comp$addtocomp_age), n_srv),
  Wt_SrvLenComps = per_fleet(w_len_srv / (1 + n_obs_lens * dat$comp$addtocomp_len), n_srv)
)
```

## Starting at the assessment’s estimate

Before fitting, we set every parameter to the assessment’s estimate and
evaluate the model there without optimizing, so the setup can be checked
one piece at a time. The bridge helper sets the recruitment ratio, the
early deviations (less their bias corrections), log fishing mortality as
a fixed mean plus deviations, the growth and selectivity deviations
(rescaled from the assessment’s unit normal form), and catchability.

``` r

source(system.file("tests", "testthat", "helper-bridge_ebs_pcod.R", package = "SPoRC"))

input_list <- seed_ebs_pcod_mle(build_ebs_pcod_input(dat), dat)
seed <- fit_model(input_list$data, input_list$par, input_list$map,
                  do_optim = FALSE, silent = TRUE)
```

The following provides a comparison prior to optimization, against a
report file with six significant digits:

    numbers at age                      1.0e-03 %
    spawning biomass                    4.7e-04 %
    recruitment                         7.1e-05 %
    total biomass                       4.8e-04 %
    predicted catch                     4.9e-04 %
    survey index                        3.7e-04 %
    weight at age, three definitions    5.0e-04 %
    growth parameters by year           4.2e-04 %
    selectivity at length, both fleets  5.0e-07  (absolute)
    expected length compositions        4.5e-06  (absolute)

Weight-at-age is checked against the assessment’s start of year,
mid-year and selection weighted weights, which separate the growth curve
from the age-length key, and the key from selectivity. Mean length at
age is checked across the time-varying period, where under cohort growth
a late year only matches if every earlier year did.

`SPoRC` writes each likelihood component as a proper density where the
assessment drops normalizing constants, so the comparison subtracts
exactly what it omits:

| Component                     | `SPoRC` less constants | Assessment |
|-------------------------------|------------------------|------------|
| Survey index                  | -59.065728             | -59.0658   |
| Fishery lengths               | 119.364878             | 119.365    |
| Survey lengths                | 103.268624             | 103.269    |
| Survey ages                   | 57.440030              | 57.4390    |
| Recruitment, main and early   | 5.065827               | 5.06581    |
| Initial equilibrium offset    | 1.907037               | 1.90704    |
| Growth deviations             | 10.415703              | 10.41565   |
| Survey selectivity deviations | 8.432246               | 8.43225    |

against the assessment’s reported total of 246.832. The catch is fit
almost exactly in both, since the assessment conditions fishing
mortality on it.

![](figures/ae_ebs_pcod_growth_comparison.png)![](figures/ae_ebs_pcod_growth_tv.png)![](figures/ae_ebs_pcod_sel_comparison.png)![](figures/ae_ebs_pcod_comp_comparison.png)

## Fitting and comparison

We are finally done with the setup, and can now fit the model.

``` r

est <- fit_model(input_list$data, input_list$par, input_list$map,
                 do_optim = TRUE, newton_loops = 3, silent = TRUE)
est$sdrep <- RTMB::sdreport(est, hessian.fixed = est$he(est$env$last.par.best))
```

`SPoRC` estimates 221 parameters against the assessment’s 174: 48 annual
fishing mortality deviations where the hybrid method estimates none,
less the initial fishing mortality, which the assessment estimates and
`SPoRC` keeps fixed, so $`174 + 48 - 1 = 221`$. Every other set of
parameters is the same, including the 50 growth deviations, the 43
survey selectivity deviations and the 20 initial age deviations. The
objective function falls 0.73 from the assessment’s estimate, with a
maximum gradient of $`1.3\times10^{-9}`$ and a positive definite
Hessian.

|                  | Median  | Maximum |
|------------------|---------|---------|
| Spawning biomass | +0.57 % | +3.2 %  |
| Recruitment      | +0.19 % | -10.1 % |

Every growth parameter is close to the assessment’s, which is the main
check for this case study:

|                          | `SPoRC`   | Assessment |
|--------------------------|-----------|------------|
| $`L_{1}`$ at age 1.5     | 13.83646  | 13.85056   |
| $`L_{2}`$, the asymptote | 112.22302 | 112.26005  |
| $`K`$                    | 0.11431   | 0.11453    |
| Richards $`\rho`$        | 1.48812   | 1.48560    |

![](figures/ae_ebs_pcod_ts_comparison.png)![](figures/ae_ebs_pcod_ts_refit.png)

## Why the two differ

The population dynamics, growth, observation model, selectivity and
every likelihood component agree at the report’s own print precision.
The difference after refitting is in how recruitment deviations are
handled. The assessment declares its deviations a `devvector`, which
ADMB constrains to sum to zero, so $`R_{0}`$ is the geometric mean
recruitment of the deviation years (the assessment’s main deviations sum
to $`-5\times10^{-14}`$). `SPoRC` estimates its deviations freely under
the penalty, so $`R_{0}`$ and their mean can change together: after
refitting, the mean deviation is $`-0.105`$ and $`\ln R_{0}`$ falls by
about the same amount, leaving their product almost unchanged.

The survey’s extra standard deviation is added to the observed standard
errors and estimated, as in the assessment. This roughly doubles the
observed standard errors (0.093, against 0.044 to 0.094), and the index
likelihood does not match without it. After refitting, it moves only
from 0.0933 to 0.0934.

The gradient at the assessment’s estimate is a bit larger on the growth
parameters, the recruitment deviations and the fishing mortality
deviations even though every reported quantity matches. This is again
due to the hybrid method, since `SPoRC`’s gradients do not include the
implicit $`\mathrm{d}F/\mathrm{d}\theta`$, and its catch likelihood
stands in for the exact solution.
