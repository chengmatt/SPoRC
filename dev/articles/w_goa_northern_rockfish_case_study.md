# Case Study: Gulf of Alaska Northern Rockfish

## Overview

*Disclaimer: this case study is a demonstration of how an existing
assessment can be set up in `SPoRC`. It is not an official stock
assessment and should not be used for management advice. Please refer to
the assessment document for official results.*

In this vignette, we will demonstrate how the 2024 Gulf of Alaska
northern rockfish stock assessment can be set up in `SPoRC`, and compare
model outputs from `SPoRC` to the existing ADMB model. All model options
follow the assessment rather than the `SPoRC` defaults, and the bridge
is exact at the assessment’s maximum likelihood estimate. The assessment
is a single-region model with 1 sex, 1 season, 1 fishery fleet, and 1
survey fleet, and is fit to the following data:

| Source                      | Years     | Observations | Likelihood          |
|-----------------------------|-----------|--------------|---------------------|
| Catch                       | 1961-2024 | 64           | Lognormal, weighted |
| Bottom trawl survey biomass | 1990-2023 | 16           | Lognormal           |
| Fishery age compositions    | 1998-2022 | 16           | Multinomial         |
| Fishery length compositions | 1991-2023 | 17           | Multinomial         |
| Survey age compositions     | 1990-2023 | 16           | Multinomial         |

Ages are modeled from 2 to 51 (with a plus group), while the observed
ages run from 2 to 45, and lengths are modeled from 15 to 45 cm.

First, let us load in any necessary packages and data.

``` r

library(SPoRC)
library(dplyr)
library(ggplot2)
data("sgl_rg_goa_nork_data")

dat <- sgl_rg_goa_nork_data
yrs <- dat$years
n_yrs <- length(yrs)
n_ages <- length(dat$ages)
```

The data object contains the model inputs (`ObsCatch`, `WAA`, and so
on), the ADMB maximum likelihood estimate (`dat$mle`), which is used as
a starting point and to check the objective function, and the ADMB
output (`dat$admb`), which we compare `SPoRC` to.

``` r

names(dat$mle)
names(dat$admb)
```

## Model dimensions

We first set up the model dimensions with `Setup_Mod_Dim`. Given that
this is a single-region, single-sex model, the population, region,
season, and sex indices in the model equations all equal 1, and are
dropped from the equations below.

``` r

input_list <- Setup_Mod_Dim(
  n_pop = dat$n_pop,
  years = yrs,
  ages = dat$ages,
  lens = dat$lens,
  n_regions = dat$n_regions,
  n_sexes = dat$n_sexes,
  n_fish_fleets = dat$n_fish_fleets,
  n_srv_fleets = dat$n_srv_fleets,
  n_seas = dat$n_seas,
  verbose = FALSE
)
```

## Recruitment

Following the initialization of `input_list`, we can pass it into
`Setup_Mod_Rec` to parameterize recruitment dynamics. Here, no stock
recruitment relationship is assumed, and recruitment is estimated as a
mean with annual deviations:

``` math
\text{Rec}_{y} = R_{0}\exp\left(\epsilon_{y}^{\text{Rec}}\right),\qquad \ell^{\text{Rec}} = \sum_{y}\dfrac{\left(\epsilon_{y}^{\text{Rec}} + \sigma_{R}^{2}/2\right)^{2}}{2\sigma_{R}^{2}}
```

Additionally, recruitment is parameterized as such:

1.  `sigmaR` is fixed at 1.5,
2.  The full lognormal bias correction is applied in every year
    (`do_rec_bias_ramp = 0`), so the penalty is centered on
    $`-\sigma_{R}^{2}/2`$, as in the ADMB template,
3.  Recruitment deviations are estimated for every year, including the
    terminal year,
4.  The initial age structure is an unfished equilibrium with its own
    deviations (`init_age_strc = 1`), and
5.  Spawning occurs at the start of the year.

``` r

input_list <- Setup_Mod_Rec(
  input_list = input_list,
  rec_model = "mean_rec",
  do_rec_bias_ramp = 0,
  sigmaR_switch = 1,
  ln_sigmaR = array(log(dat$sigmaR), dim = c(2, dat$n_pop, dat$n_regions)),
  dont_est_recdev_last = 0,
  sigmaR_spec = "fix",
  init_age_strc = 1,
  t_spawn = 0
)
```

## Biological dynamics

Next, natural mortality is estimated in `Setup_Mod_Biologicals` with a
lognormal prior centered on 0.06 with a coefficient of variation of
0.05:

``` math
\ell^{M} = \dfrac{\left(\log M - \log \mu_{M}\right)^{2}}{2\,\text{CV}_{M}^{2}}
```

Length compositions are fit to through a size-age transition matrix, and
age compositions through an ageing error matrix, so both are supplied
here rather than when setting up the composition data.

``` r

input_list <- Setup_Mod_Biologicals(
  input_list = input_list,
  WAA = dat$WAA,
  MatAA = dat$MatAA,
  fit_lengths = 1,
  SizeAgeTrans = dat$SizeAgeTrans,
  AgeingError = dat$AgeingError,
  M_spec = "est_ln_M",
  Use_M_prior = 1,
  M_prior = data.frame(popblk = 1, regionblk = 1, yearblk = 1, ageblk = 1, sexblk = 1,
                       mu = dat$mean_M, sd = dat$cv_M),
  addtosrvidx = 0.00001,
  addtocomp = 0.00001
)
```

## Movement and tagging

Given that this is a single-region model, movement is an identity matrix
and no tagging data are used, although both still need to be specified.

``` r

input_list <- Setup_Mod_Movement(input_list = input_list, use_fixed_movement = 1,
                                 Fixed_Movement = NULL, do_recruits_move = 0)

input_list <- Setup_Mod_Tagging(input_list = input_list, use_conv_fish_tagging = 0)
```

## Catch and fishing mortality

The assessment fits catch and penalizes the F deviations with weighted
sums of squares, which are equivalent to a normal likelihood with a
fixed standard deviation (up to a constant), where
$`\sigma = 1/\sqrt{2w}`$. Thus, the weights are supplied through
`ln_sigmaC` and `ln_sigmaF`, rather than as a separate weight:

``` math
\ell^{\text{Catch}} = \sum_{y} w_{y}^{\text{Catch}}\left(\log C_{y}^{\text{obs}} - \log C_{y}^{\text{pred}}\right)^{2},\qquad \sigma_{y}^{C} = \sqrt{1/(2w_{y}^{\text{Catch}})}
```

Catches before 1978 are reconstructed and less certain, and are given a
weight of 5, while catches from the observer era are given a weight of
50. The F deviations have a standard deviation of $`1/\sqrt{2}`$, and
the F penalty weight of 0.1 is applied in `Setup_Mod_Weighting`.

``` r

ln_sigmaC <- array(NA_real_, dim = c(dat$n_regions, n_yrs, dat$n_seas, dat$n_fish_fleets))
ln_sigmaC[1, , 1, 1] <- log(sqrt(1 / (2 * dat$catch_wt)))

suppressWarnings(
  input_list <- Setup_Mod_Catch_and_F(
    input_list = input_list,
    ObsCatch = dat$ObsCatch,
    UseCatch = dat$UseCatch,
    Use_F_pen = 1,
    sigmaC_spec = "fix",
    ln_sigmaC = ln_sigmaC,
    ln_sigmaF = array(log(sqrt(1 / 2)),
                      dim = c(dat$n_regions, dat$n_seas, dat$n_fish_fleets))
  )
)
```

## Fishery compositions

There is no fishery index in this assessment, so
`fish_idx_type = "none"` and the fishery index arrays are input as `NA`.
Fishery age and length compositions are both aggregated and fit to with
a multinomial likelihood.

``` r

input_list <- Setup_Mod_FishIdx_and_Comps(
  input_list = input_list,
  ObsFishIdx = array(NA, dim = c(dat$n_regions, n_yrs, dat$n_seas, dat$n_fish_fleets)),
  ObsFishIdx_SE = array(NA, dim = c(dat$n_regions, n_yrs, dat$n_seas, dat$n_fish_fleets)),
  UseFishIdx = array(0, dim = c(dat$n_regions, n_yrs, dat$n_seas, dat$n_fish_fleets)),
  ObsFishAgeComps = dat$ObsFishAgeComps,
  UseFishAgeComps = dat$UseFishAgeComps,
  ISS_FishAgeComps = dat$ISS_FishAgeComps,
  ObsFishLenComps = dat$ObsFishLenComps,
  UseFishLenComps = dat$UseFishLenComps,
  ISS_FishLenComps = dat$ISS_FishLenComps,
  fish_idx_type = "none",
  FishAgeComps_LikeType = "Multinomial",
  FishLenComps_LikeType = "Multinomial",
  FishAgeComps_Type = "agg_Year_1-terminal_Fleet_1",
  FishLenComps_Type = "agg_Year_1-terminal_Fleet_1"
)
```

## Survey index and compositions

The bottom trawl survey provides a biomass index and age compositions.
The index is lognormal with year-specific standard errors, and the
survey occurs at the start of the year (`t_srv = 0` in
`Setup_Mod_Srvsel_and_Q`).

``` r

input_list <- Setup_Mod_SrvIdx_and_Comps(
  input_list = input_list,
  ObsSrvIdx = dat$ObsSrvIdx,
  ObsSrvIdx_SE = dat$ObsSrvIdx_SE,
  UseSrvIdx = dat$UseSrvIdx,
  ObsSrvAgeComps = dat$ObsSrvAgeComps,
  ISS_SrvAgeComps = dat$ISS_SrvAgeComps,
  UseSrvAgeComps = dat$UseSrvAgeComps,
  ObsSrvLenComps = dat$ObsSrvLenComps,
  UseSrvLenComps = dat$UseSrvLenComps,
  ISS_SrvLenComps = dat$ISS_SrvLenComps,
  srv_idx_type = "biom",
  SrvAgeComps_LikeType = "Multinomial",
  SrvLenComps_LikeType = "Multinomial",
  SrvAgeComps_Type = "agg_Year_1-terminal_Fleet_1",
  SrvLenComps_Type = "agg_Year_1-terminal_Fleet_1"
)
```

## Fishery selectivity and catchability

Fishery and survey selectivity are both logistic, parameterized with
$`a_{50}`$ and $`a_{95}`$ (`logist2`):

``` math
\text{Sel}_{a} = \dfrac{1}{1 + 19^{\left(a_{50} - a\right)/a_{95}}}
```

Selectivity is constant through time, so there are no deviations or
process error. Fishery catchability is fixed, since there is no fishery
index.

``` r

input_list <- Setup_Mod_Fishsel_and_Q(
  input_list = input_list,
  cont_tv_fish_sel = "none_Fleet_1",
  fish_sel_blocks = "none_Fleet_1",
  fish_sel_model = "logist2_Fleet_1",
  fish_q_blocks = "none_Fleet_1",
  fish_fixed_sel_pars_spec = "est_all",
  fish_q_spec = "fix"
)
```

## Survey selectivity and catchability

Survey catchability is estimated with a lognormal prior centered on 1
with a coefficient of variation of 0.45, which is only weakly
informative:

``` math
\ell^{q} = \dfrac{\left(\log q - \log \mu_{q}\right)^{2}}{2\,\text{CV}_{q}^{2}}
```

``` r

input_list <- Setup_Mod_Srvsel_and_Q(
  input_list = input_list,
  cont_tv_srv_sel = "none_Fleet_1",
  srv_sel_blocks = "none_Fleet_1",
  srv_sel_model = "logist2_Fleet_1",
  srv_q_blocks = "none_Fleet_1",
  srv_fixed_sel_pars_spec = "est_all",
  srv_q_spec = "est_all",
  Use_srv_q_prior = 1,
  srv_q_prior = data.frame(region = 1, block = 1, fleet = 1,
                           mu = dat$mean_q, sd = dat$cv_q),
  t_srv = array(0, dim = c(dat$n_regions, dat$n_seas, dat$n_srv_fleets))
)
```

## Weighting

Lastly, the survey index is given a weight of 0.25 and the F penalty a
weight of 0.1, while the composition data use the assessment’s own
weights, which are stored in the data object.

``` r

input_list <- Setup_Mod_Weighting(
  input_list = input_list,
  Wt_Catch = 1, Wt_FishIdx = 1, Wt_SrvIdx = dat$srv_wt,
  Wt_Rec = 1, Wt_F = dat$fmort_wt, Wt_Tagging = 0,
  Wt_FishAgeComps = dat$Wt_FishAgeComps,
  Wt_FishLenComps = dat$Wt_FishLenComps,
  Wt_SrvAgeComps = dat$Wt_SrvAgeComps,
  Wt_SrvLenComps = dat$Wt_SrvLenComps
)
```

## Starting at the ADMB estimate

We are finally done with the setup! Before fitting the model, we check
that `SPoRC` reproduces the ADMB model when every parameter is set to
the assessment’s maximum likelihood estimate. This separates differences
in the model specification from differences in optimization, since if
the population dynamics and likelihoods agree there, the two models are
the same.

Every parameter can be passed in directly, since recruitment is a mean
with deviations. The initial age deviations were derived from the ADMB
numbers at age when the data object was built, and so reproduce the ADMB
initial age structure exactly.

``` r

mle <- dat$mle

input_list$par$ln_global_R0[] <- mle$log_mean_R
input_list$par$ln_RecDevs[1, 1, ] <- mle$log_Rt
input_list$par$ln_InitDevs[1, 1, , ] <- mle$init_devs
input_list$par$ln_M[] <- log(mle$M)
input_list$par$ln_F_mean[] <- mle$log_mean_F
input_list$par$ln_F_devs[1, , 1, 1] <- mle$log_Ft
input_list$par$fish_fixed_sel_pars[] <- log(c(mle$a50C, mle$deltaC))
input_list$par$srv_fixed_sel_pars[] <- log(c(mle$a50S, mle$deltaS))
input_list$par$ln_srv_q[] <- log(mle$q)

obj <- fit_model(input_list$data, input_list$par, input_list$map,
                 do_optim = FALSE, silent = TRUE)
r <- obj$rep
```

At the ADMB estimate, all reported quantities agree to numerical
precision:

    fishery selectivity max pct diff: 5.5e-08
    survey selectivity  max pct diff: 2.7e-08
    numbers at age      max pct diff: 1.5e-08
    spawning biomass    max pct diff: 7.5e-09
    recruitment         max pct diff: 4.7e-14

The likelihood components are compared in the same way. `SPoRC` includes
the normalizing constants of each likelihood, while the assessment
leaves these out, so these constants are subtracted from the `SPoRC`
values below. For catch, this is
$`\tfrac{1}{2}\log 2\pi + \log\sigma^{C}`$ for each observation, the
survey index keeps its $`\log\sigma`$ term but leaves out
$`\sqrt{2\pi}`$, and the recruitment penalty (over both the recruitment
and initial age deviations) has no constants.

| Component                   | `SPoRC`    | Assessment |
|-----------------------------|------------|------------|
| Catch sum of squares        | 0.0994676  | 0.0994676  |
| Survey index                | -0.6442737 | -0.6442737 |
| Fishery age compositions    | 46.3671    | 46.3700    |
| Fishery length compositions | 63.1396164 | 63.1396164 |
| Survey age compositions     | 84.3318    | 84.3389    |
| Recruitment                 | 9.9131179  | 9.9131179  |
| F regularity                | 5.7786429  | 5.7786429  |
| $`M`$ prior                 | 0.0406345  | 0.0406345  |
| $`q`$ prior                 | 0.1734080  | 0.1734080  |

The age composition components differ slightly because the two models
add different small constants inside the multinomial likelihood.

## Fitting and comparison

Now, we can fit the model with `fit_model`. Given that the model starts
close to its optimum, the estimates change very little.

``` r

est <- fit_model(input_list$data, input_list$par, input_list$map,
                 random = NULL, newton_loops = 3, silent = TRUE)
est$sdrep <- RTMB::sdreport(est)
```

    free parameters: 184
    final jnLL: 293.9339   max |gradient|: 1.4e-12
    pdHess: TRUE

Spawning biomass and recruitment from the two models are compared below,
with the percent difference in a separate panel since the two series
overlap.

| Quantity         | Median difference | Maximum difference |
|------------------|-------------------|--------------------|
| Spawning biomass | 0.0019 %          | 0.0032 %           |
| Recruitment      | 0.0060 %          | 0.150 %            |

![](figures/w_goa_nork_ts_comparison.png)

Given that selectivity is constant through time, a single curve is shown
for each fleet.

![](figures/w_goa_nork_sel_comparison.png)
