# Case Study: Bering Sea and Aleutian Islands Blackspotted and Rougheye Rockfish

## Overview

*Disclaimer: this case study is a demonstration of how an existing
assessment can be set up in `SPoRC`. It is not an official stock
assessment and should not be used for management advice. Please refer to
the assessment document for official results.*

In this vignette, we will demonstrate how the 2024 Bering Sea and
Aleutian Islands blackspotted and rougheye rockfish stock assessment can
be set up in `SPoRC`, and compare model outputs from `SPoRC` to the
existing ADMB model. All model options follow the assessment rather than
the `SPoRC` defaults. The assessment is a single-region model with 1
sex, 1 season, 1 fishery fleet, and 1 survey fleet, and is fit to the
following data:

| Source                          | Years     | Observations | Likelihood          |
|---------------------------------|-----------|--------------|---------------------|
| Catch                           | 1977-2024 | 48           | Lognormal, weighted |
| Aleutian Islands survey biomass | 1991-2024 | 14           | Lognormal           |
| Fishery age compositions        | 2004-2023 | 13           | Multinomial         |
| Fishery length compositions     | 1979-2022 | 11           | Multinomial         |
| Survey age compositions         | 1991-2022 | 13           | Multinomial         |
| Survey length compositions      | 2024      | 1            | Multinomial         |

Ages are modeled from 3 to 54 (with a plus group), while the observed
ages run from 3 to 45 (where the last age pools model ages 45 to 54),
and lengths are modeled from 12 to 50 cm.

First, let us load in any necessary packages and data.

``` r

library(SPoRC)
library(dplyr)
library(ggplot2)
data("sgl_rg_rebs_data")

dat <- sgl_rg_rebs_data
yrs <- dat$years
n_yrs <- length(yrs)
n_ages <- length(dat$ages)
n_obs_ages <- length(dat$obs_ages)
```

## Model dimensions

We first set up the model dimensions with `Setup_Mod_Dim`. Given that
this is a single-region, single-sex model, the population, region,
season, and sex indices in the model equations all equal 1, and are
dropped from the equations below. We also turn off the lognormal bias
correction of the recruitment and initial age deviations
(`bias_correct_pe = "none"`), since the assessment applies neither.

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
  bias_correct_pe = "none", # the assessment corrects neither recruitment nor the initial ages
  verbose = FALSE
)
```

## Recruitment and the initial age structure

Following the initialization of `input_list`, we can pass it into
`Setup_Mod_Rec` to parameterize recruitment dynamics. Here, no stock
recruitment relationship is assumed, and recruitment is estimated as a
mean with annual deviations, where the last three years are set at the
mean:

``` math
\text{Rec}_{y} = R_{0}\exp\left(\epsilon_{y}^{\text{Rec}}\right),\qquad \epsilon_{y}^{\text{Rec}} \equiv 0 \text{ for the last three years}
```

The initial age structure (`fyear_ac_option 3` in the assessment) is
where this assessment differs the most from the `SPoRC` defaults:

``` math
N_{1,a} = \exp\left(\log R^{\text{init}} - M(a-1) + \phi_{a}\right)
```

Thus, recruitment is parameterized as such:

1.  `sigmaR` is fixed at 0.75,
2.  Recruitment deviations are estimated for all years except the last
    three (`dont_est_recdev_last = 3`),
3.  The initial age structure has its own recruitment, separate from
    mean recruitment (`use_rinit = 1`), and
4.  Ages beyond the observed range (which runs to age 45) share the last
    initial age deviation (`equil_init_age_strc = "stoch_shared_ages"`,
    with the sharing given by `init_age_devs_shared`).

Note that `SPoRC` specifies the initial numbers at age as multiplicative
deviations from an equilibrium age structure, which are converted when
setting the starting values below.

``` r

input_list <- Setup_Mod_Rec(
  input_list = input_list,
  rec_model = "mean_rec",
  sigmaR_switch = 1,
  ln_sigmaR = array(log(dat$sigmaR), dim = c(2, dat$n_pop, dat$n_regions)),
  equil_init_age_strc = "stoch_shared_ages",
  init_age_devs_shared = c(1:42, rep(42, 9)),
  dont_est_recdev_last = 3,
  sigmaR_spec = "fix",
  init_age_strc = 1,
  t_spawn = (3 - 1) / 12,
  use_rinit = 1
)
```

## Biological dynamics

Next, natural mortality is estimated in `Setup_Mod_Biologicals` with a
lognormal prior. The assessment specifies this prior with a mean of
0.045 on the natural scale, so the median supplied to `SPoRC` is
multiplied by $`\exp(-\text{CV}^{2}/2)`$, such that the prior mean
matches the assessment:

``` math
\ell^{M} = \dfrac{\left(\log M - \log\left[\mu_{M}e^{-\text{CV}_{M}^{2}/2}\right]\right)^{2}}{2\,\text{CV}_{M}^{2}}
```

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
                       mu = dat$mean_M * exp(-dat$cv_M^2 / 2), sd = dat$cv_M),
  addtosrvidx = 1e-13,
  addtocomp = 1e-13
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
$`\sigma = 1/\sqrt{2w}`$. Thus, both weights are supplied through
`ln_sigmaC` and `ln_sigmaF`, rather than as separate weights.

``` r

suppressWarnings(
  input_list <- Setup_Mod_Catch_and_F(
    input_list = input_list,
    ObsCatch = dat$ObsCatch,
    UseCatch = dat$UseCatch,
    Use_F_pen = 1,
    sigmaC_spec = "fix",
    ln_sigmaC = array(log(sqrt(1 / (2 * 50))),
                      dim = c(dat$n_regions, n_yrs, dat$n_seas, dat$n_fish_fleets)),
    ln_sigmaF = array(log(sqrt(1 / (2 * 0.1))),
                      dim = c(dat$n_regions, dat$n_seas, dat$n_fish_fleets))
  )
)
```

## Fishery compositions

There is no fishery index in this assessment, so
`fish_idx_type = "none"` and the fishery index arrays are input as `NA`.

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

The Aleutian Islands bottom trawl survey provides a biomass index, age
compositions, and a single year of length compositions. The index is
lognormal with year-specific standard errors, and the survey occurs in
the middle of the year (`t_srv = 0.5` in `Setup_Mod_Srvsel_and_Q`).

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
$`a_{50}`$ and a slope (`logist1`):

``` math
\text{Sel}_{a} = \dfrac{1}{1 + \exp\left[-k\left(a - a_{50}\right)\right]}
```

Selectivity is constant through time, so there are no deviations or
process error. Fishery catchability is fixed, since there is no fishery
index.

``` r

input_list <- Setup_Mod_Fishsel_and_Q(
  input_list = input_list,
  cont_tv_fish_sel = "none_Fleet_1",
  fish_sel_blocks = "none_Fleet_1",
  fish_sel_model = "logist1_Fleet_1",
  fish_q_blocks = "none_Fleet_1",
  fish_fixed_sel_pars_spec = "est_all",
  fish_q_spec = "fix"
)
```

## Survey selectivity and catchability

Survey catchability is estimated with a lognormal prior centered on 1
with a coefficient of variation of 0.05, where the median is again
multiplied by $`\exp(-\text{CV}^{2}/2)`$, such that the prior mean
matches the assessment.

``` r

input_list <- Setup_Mod_Srvsel_and_Q(
  input_list = input_list,
  cont_tv_srv_sel = "none_Fleet_1",
  srv_sel_blocks = "none_Fleet_1",
  srv_sel_model = "logist1_Fleet_1",
  srv_q_blocks = "none_Fleet_1",
  srv_fixed_sel_pars_spec = "est_all",
  srv_q_spec = "est_all",
  Use_srv_q_prior = 1,
  srv_q_prior = data.frame(region = 1, block = 1, fleet = 1,
                           mu = dat$mean_q * exp(-dat$cv_q^2 / 2), sd = dat$cv_q),
  t_srv = array(0.5, dim = c(dat$n_regions, dat$n_seas, dat$n_srv_fleets))
)
```

## Weighting

Lastly, given that the catch and F weights are already included in their
standard deviations, the only weights needed are for the composition
data, which use the assessment’s stage 2 weights and are stored in the
data object.

``` r

input_list <- Setup_Mod_Weighting(
  input_list = input_list,
  Wt_Catch = 1, Wt_FishIdx = 1, Wt_SrvIdx = 1,
  Wt_Rec = 1, Wt_F = 1, Wt_Tagging = 0,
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

Here, most parameters can be passed in directly. The recruitment
deviations are only set for the years the assessment estimates them, and
the initial age structure needs to be converted, since the assessment
specifies the initial numbers at age directly, while `SPoRC` uses
multiplicative deviations from an equilibrium age structure. Thus, the
initial age deviations are the log ratio of the two.

``` r

mle <- dat$mle

input_list$par$ln_global_R0[] <- mle$mean_log_rec
input_list$par$ln_rinit <- mle$log_rinit
input_list$par$ln_M[] <- log(mle$M)
input_list$par$ln_srv_q[] <- log(mle$q_srv)
input_list$par$ln_F_mean[] <- mle$log_avg_fmort
input_list$par$ln_F_devs[1, , 1, 1] <- mle$fmort_dev
input_list$par$fish_fixed_sel_pars[] <- log(c(mle$sel_a50_fish, mle$sel_aslope_fish))
input_list$par$srv_fixed_sel_pars[] <- log(c(mle$sel_a50_srv, mle$sel_aslope_srv))
input_list$par$ln_RecDevs[1, 1, seq_along(mle$rec_dev)] <- mle$rec_dev

# The assessment's initial numbers at age against SPoRC's equilibrium reference.
NAA_equil <- exp(mle$log_rinit) * exp(-(0:(n_ages - 1)) * mle$M)
NAA_equil[n_ages] <- NAA_equil[n_ages - 1] * exp(-mle$M) / (1 - exp(-mle$M))
NAA_styr <- NAA_equil
for(j in 2:n_obs_ages) {
  NAA_styr[j] <- exp(mle$log_rinit - mle$M * (j - 1) + mle$fydev[j - 1])
} # end j loop
for(j in (n_obs_ages + 1):n_ages) {
  NAA_styr[j] <- exp(mle$log_rinit - mle$M * (j - 1) + mle$fydev[length(mle$fydev)])
} # end j loop
NAA_styr[n_ages] <- exp(mle$log_rinit - mle$M * (n_ages - 1) +
                          mle$fydev[length(mle$fydev)]) / (1 - exp(-mle$M))
input_list$par$ln_InitDevs[1, 1, , ] <- (log(NAA_styr) - log(NAA_equil))[-1]

obj <- fit_model(input_list$data, input_list$par, input_list$map,
                 do_optim = FALSE, silent = TRUE)
r <- obj$rep
```

At the ADMB estimate, all reported quantities agree closely:

    fishery selectivity max pct diff: 4.3e-04
    survey selectivity  max pct diff: 4.2e-04
    numbers at age, 4+  max pct diff: 4.9e-04
    spawning biomass    max pct diff: 7.7e-03
    fishing mortality   max pct diff: 3.7e-04
    jnLL at the assessment MLE: 297.5081
    max |gradient| there      : 0.0864

Note that the gradient at the ADMB estimate is small but not zero, which
is expected given that the ADMB estimates are reported to six
significant figures.

For recruitment, the two models agree in the years where the assessment
estimates recruitment deviations. In the last three years, the
assessment multiplies mean recruitment by $`\exp(\sigma_{R}^{2}/2)`$,
while recruitment in the estimated years is not bias corrected, so
recruitment in `SPoRC` is lower by exactly that factor (the observed
ratio is 0.754839, against $`\exp(-\sigma_{R}^{2}/2) = 0.7548396`$).
This is a difference in convention rather than an error, and only
changes terminal spawning biomass by $`8\times10^{-5}`$ percent, since
maturity at age 3 is 0.003.

## Fitting and comparison

Now, we can fit the model with `fit_model`.

``` r

est <- fit_model(input_list$data, input_list$par, input_list$map,
                 random = NULL, newton_loops = 3, silent = TRUE)
est$sdrep <- RTMB::sdreport(est)
```

    free parameters: 144
    final jnLL: 297.508   max |gradient|: 9.1e-13
    pdHess: TRUE

The objective function value after optimizing is the same as at the ADMB
estimate (to four decimal places), so the assessment’s maximum
likelihood estimate is also the optimum in `SPoRC`.

| Quantity                     | Median difference | Maximum difference |
|------------------------------|-------------------|--------------------|
| Spawning biomass             | 0.034 %           | 0.051 %            |
| Recruitment, estimated years | 0.043 %           | 0.263 %            |
| Recruitment, terminal three  | 24.5 %            | 24.5 %             |

The difference in the last three years is due to the bias correction
convention described above, and is exactly
$`1 - \exp(-\sigma_{R}^{2}/2)`$. The dashed line in the figure below
marks the last year of estimated recruitment deviations.

![](figures/z_rebs_ts_comparison.png)

Given that selectivity is constant through time, a single curve is shown
for each fleet.

![](figures/z_rebs_sel_comparison.png)
