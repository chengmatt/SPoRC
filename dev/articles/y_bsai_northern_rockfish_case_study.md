# Case Study: Bering Sea and Aleutian Islands Northern Rockfish

## Overview

*Disclaimer: this case study is a demonstration of how an existing
assessment can be set up in `SPoRC`. It is not an official stock
assessment and should not be used for management advice. Please refer to
the assessment document for official results.*

In this vignette, we will demonstrate how the 2023 Bering Sea and
Aleutian Islands northern rockfish stock assessment can be set up in
`SPoRC`, and compare model outputs from `SPoRC` to the existing ADMB
model. All model options follow the assessment rather than the `SPoRC`
defaults. The assessment is a single-region model with 1 sex, 1 season,
1 fishery fleet, and 1 survey fleet, and is fit to the following data:

| Source                          | Years     | Observations | Likelihood          |
|---------------------------------|-----------|--------------|---------------------|
| Catch                           | 1977-2023 | 47           | Lognormal, weighted |
| Aleutian Islands survey biomass | 1991-2022 | 13           | Lognormal           |
| Fishery age compositions        | 2000-2021 | 17           | Multinomial         |
| Fishery length compositions     | 1977-2022 | 11           | Multinomial         |
| Survey age compositions         | 1991-2022 | 13           | Multinomial         |

Ages are modeled from 3 to 45 (with a plus group), while the observed
ages run from 3 to 40 (where the last age is a 40 plus group), and
lengths are modeled from 15 to 38 cm.

First, let us load in any necessary packages and data.

``` r

library(SPoRC)
library(dplyr)
library(ggplot2)
data("sgl_rg_bsai_nork_data")

dat <- sgl_rg_bsai_nork_data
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
(`bias_correct_pe = "none"`), so the recruitment penalty is centered on
zero.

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
4.  Ages beyond the observed range share the last initial age deviation
    (`equil_init_age_strc = "stoch_shared_ages"`, with the sharing given
    by `init_age_devs_shared`).

Note that `SPoRC` specifies the initial numbers at age as multiplicative
deviations from an equilibrium age structure, and that the assessment’s
$`\sigma_{R}^{2}/2`$ bias correction is moved into the starting values.
Both are dealt with when setting the starting values below.

``` r

input_list <- Setup_Mod_Rec(
  input_list = input_list,
  rec_model = "mean_rec",
  sigmaR_switch = 1,
  ln_sigmaR = array(log(dat$sigmaR), dim = c(2, dat$n_pop, dat$n_regions)),
  equil_init_age_strc = "stoch_shared_ages",
  init_age_devs_shared = c(1:(n_obs_ages - 1), rep(n_obs_ages - 1, n_ages - n_obs_ages)),
  dont_est_recdev_last = 3,
  sigmaR_spec = "fix",
  init_age_strc = 1,
  t_spawn = (dat$spawn_mo - 1) / 12,
  use_rinit = 1
)
```

## Biological dynamics

Next, natural mortality is estimated in `Setup_Mod_Biologicals` with a
lognormal prior. The assessment specifies this prior with a mean of 0.06
on the natural scale, so the median supplied to `SPoRC` is multiplied by
$`\exp(-\text{CV}^{2}/2)`$, such that the prior mean matches the
assessment:

``` math
\ell^{M} = \dfrac{\left(\log M - \log\left[\mu_{M}e^{-\text{CV}_{M}^{2}/2}\right]\right)^{2}}{2\,\text{CV}_{M}^{2}}
```

Weight at age varies by year, and the fishery has its own weight at age
(`WAA_fish`), which is used for the catch, while `WAA` is used for
spawning biomass and the survey.

``` r

input_list <- Setup_Mod_Biologicals(
  input_list = input_list,
  WAA = dat$WAA,
  WAA_fish = dat$WAA_fish,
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
sums of squares (with weights of 200 and 0.1), which are equivalent to a
normal likelihood with a fixed standard deviation (up to a constant),
where $`\sigma = 1/\sqrt{2w}`$. Thus, both weights are supplied through
`ln_sigmaC` and `ln_sigmaF`, rather than as separate weights.

``` r

suppressWarnings(
  input_list <- Setup_Mod_Catch_and_F(
    input_list = input_list,
    ObsCatch = dat$ObsCatch,
    UseCatch = dat$UseCatch,
    Use_F_pen = 1,
    sigmaC_spec = "fix",
    ln_sigmaC = array(log(sqrt(1 / (2 * dat$catch_wt))),
                      dim = c(dat$n_regions, n_yrs, dat$n_seas, dat$n_fish_fleets)),
    ln_sigmaF = array(log(sqrt(1 / (2 * dat$fmort_wt))),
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

The Aleutian Islands bottom trawl survey provides a biomass index and
age compositions. The index is lognormal with year-specific standard
errors, and the survey occurs in the middle of the year (`t_srv = 0.5`
in `Setup_Mod_Srvsel_and_Q`).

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

Two constraints are placed on the survey. First, survey catchability is
estimated with a lognormal prior with a coefficient of variation of
0.001, which essentially fixes $`q`$ at 1 as intended in the assessment,
and is why the $`q`$ prior contributes almost nothing to the likelihood.
Second, the assessment penalizes the selectivity value at age 30 towards
1, rather than placing a prior on the selectivity parameters:

``` math
\ell^{\text{Sel}} = \dfrac{\left(\text{Sel}_{30} - 1\right)^{2}}{2\times0.003^{2}}
```

This is specified with `type = "value"` in `srv_selex_prior`. Note that
this penalty is needed, since without it, the survey age compositions
cannot inform the selectivity asymptote.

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
  t_srv = array(0.5, dim = c(dat$n_regions, dat$n_seas, dat$n_srv_fleets)),
  Use_srv_selex_prior = 1,
  srv_selex_prior = data.frame(region = 1, fleet = 1, block = 1, sex = 1,
                               par = which(dat$ages == 30),
                               mu = 1.0, sd = 0.003, type = "value")
)
```

## Weighting

Lastly, given that the catch and F weights are already included in their
standard deviations, the only weights needed are for the composition
data, which use the assessment’s McAllister-Ianelli weights and are
stored in the data object.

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

Here, two conversions are needed. First, the assessment calculates
recruitment in the last three years (which have no deviations) as
$`\exp(\overline{\log R} + \sigma_{R}^{2}/2)`$, while recruitment in the
estimated years is not bias corrected, and its recruitment deviations
are constrained to sum to zero (a `dev_vector`). Thus, adding the bias
correction to `ln_global_R0` and subtracting it from every deviation
reproduces both the recruitment time series and the recruitment penalty
exactly. Second, the assessment specifies the initial numbers at age
directly, while `SPoRC` uses multiplicative deviations from an
equilibrium age structure, so the initial age deviations are the log
ratio of the two.

``` r

mle <- dat$mle
s2 <- dat$sigmaR^2 / 2

input_list$par$ln_global_R0[] <- mle$mean_log_rec + s2
input_list$par$ln_RecDevs[1, 1, ] <- mle$rec_dev - s2
input_list$par$ln_rinit <- mle$log_rinit
input_list$par$ln_M[] <- log(mle$M)
input_list$par$ln_srv_q[] <- log(mle$q_srv)
input_list$par$ln_F_mean[] <- mle$log_avg_fmort
input_list$par$ln_F_devs[1, , 1, 1] <- mle$fmort_dev
input_list$par$fish_fixed_sel_pars[] <- log(c(mle$sel_a50_fish, mle$sel_aslope_fish))
input_list$par$srv_fixed_sel_pars[] <- log(c(mle$sel_a50_srv, mle$sel_aslope_srv))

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
```

Note that the assessment evaluates both logistic curves over ages 3 to
30 only, and keeps them at their age 30 value beyond that (`nselages`),
which is not part of the setup above. Thus, when evaluating the model at
the ADMB estimate, the survey selectivity curve is supplied as a fixed
input with this plateau, so that the likelihoods can be compared without
differences in selectivity. When the model is fit below, the logistic
curve is estimated without the plateau, which is the only difference in
the model specification between the two.

``` r

bridge_list <- input_list

# the survey curve as the assessment evaluates it: logistic out to age 30, held flat beyond
srv_sel <- 1 / (1 + exp(-mle$sel_aslope_srv * (dat$ages - mle$sel_a50_srv)))
srv_sel[dat$ages > 30] <- srv_sel[dat$ages == 30]

srv_sel_input <- array(0, dim = c(dat$n_pop, dat$n_regions, n_yrs, dat$n_seas,
                                  n_ages, dat$n_sexes, dat$n_srv_fleets))
for(y in seq_len(n_yrs)) srv_sel_input[1, 1, y, 1, , 1, 1] <- srv_sel

bridge_list$data$use_fixed_srv_sel <- 1
bridge_list$data$srv_sel_input <- srv_sel_input

obj <- fit_model(bridge_list$data, bridge_list$par, bridge_list$map,
                 do_optim = FALSE, silent = TRUE)
r <- obj$rep
```

At the ADMB estimate, all reported quantities agree closely:

    fishery selectivity max pct diff: 1.3e-04
    survey selectivity  max pct diff: 3.3e-04
    numbers at age      max pct diff: 5.0e-04
    spawning biomass    max pct diff: 3.9e-04
    recruitment         max pct diff: 2.5e-04
    fishing mortality   max pct diff: 4.4e-04

The likelihood components are compared in the same way. `SPoRC` includes
the normalizing constants of each likelihood, while the assessment
leaves these out, so these constants are subtracted from the `SPoRC`
values below. The survey index keeps its $`\log\sigma`$ term but leaves
out $`\sqrt{2\pi}`$, and given that its standard errors vary by year,
the constants are summed over each observation. The recruitment penalty
keeps its $`\log\sigma_{R}`$ terms over both the recruitment and initial
age deviations, which is why it is negative, given that $`\sigma_{R}`$
is less than 1.

| Component                   | `SPoRC`     | Assessment   |
|-----------------------------|-------------|--------------|
| Catch sum of squares        | 0.00417     | 0.0000209    |
| Survey index                | 8.78014     | 8.78103      |
| Fishery age compositions    | 257.649     | 257.649      |
| Fishery length compositions | 84.2464     | 84.2464      |
| Survey age compositions     | 198.736     | 198.736      |
| Recruitment                 | -1.73126    | -1.73126     |
| F regularity                | 5.98039     | 5.98039      |
| Survey selectivity prior    | 1.56319     | 1.56319      |
| $`M`$ prior                 | 0.253029    | 0.253029     |
| $`q`$ prior                 | 0.00000349  | 0.00000349   |
| **Like for like total**     | **555.481** | **555.4816** |

All components agree except for catch, where both values are essentially
zero relative to the total, and the difference only reflects how closely
catch is fit, rather than a difference in the likelihood. Note that the
assessment estimates maturity within the model, while `SPoRC` fixes it,
so the maturity likelihood is removed from the assessment’s total.

## Fitting and comparison

Now, we can fit the model with `fit_model`.

``` r

est <- fit_model(input_list$data, input_list$par, input_list$map,
                 random = NULL, newton_loops = 3, silent = TRUE)
est$sdrep <- RTMB::sdreport(est)
```

    free parameters: 137
    final jnLL: 591.667   max |gradient|: 2.4e-12
    pdHess: TRUE

The fitted model differs more from the assessment than in the other
rockfish case studies, which is due to the selectivity form rather than
the likelihoods. Here, the logistic curve is estimated without a
plateau, while the assessment keeps its curve constant beyond age 30, so
the two models fit slightly different selectivity curves over the oldest
ages, which the survey age compositions inform.

| Quantity                     | Median difference | Maximum difference |
|------------------------------|-------------------|--------------------|
| Spawning biomass             | 0.60 %            | 1.25 %             |
| Recruitment, estimated years | 0.82 %            | 1.69 %             |

![](figures/y_bsai_nork_ts_comparison.png)

The dashed line marks the last year of estimated recruitment deviations.
In the last three years, the assessment calculates recruitment as the
mean of the lognormal, while `SPoRC` uses the median, so a ratio of
$`\exp(\sigma_{R}^{2}/2) = 1.3248`$ is expected. The observed ratio is
1.3573, where the remaining difference is due to the change in estimated
mean recruitment between the two fits.

![](figures/y_bsai_nork_sel_comparison.png)

As described above, the survey selectivity curves differ the most
between the two models.
