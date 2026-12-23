# Case Study: Gulf of Alaska Dusky Rockfish

## Overview

*Disclaimer: this case study is a demonstration of how an existing
assessment can be set up in `SPoRC`. It is not an official stock
assessment and should not be used for management advice. Please refer to
the assessment document for official results.*

In this vignette, we will demonstrate how the 2024 Gulf of Alaska dusky
rockfish stock assessment can be set up in `SPoRC`, and compare model
outputs from `SPoRC` to the existing ADMB model. All model options
follow the assessment rather than the `SPoRC` defaults, and the two
models give nearly identical estimates. The assessment is a
single-region model with 1 sex, 1 season, 1 fishery fleet, and 1 survey
fleet, and is fit to the following data:

| Source                      | Years     | Observations | Likelihood          |
|-----------------------------|-----------|--------------|---------------------|
| Catch                       | 1977-2024 | 48           | Lognormal, weighted |
| Bottom trawl survey biomass | 1990-2023 | 16           | Lognormal           |
| Fishery age compositions    | 2000-2022 | 15           | Multinomial         |
| Fishery length compositions | 1991-2023 | 18           | Multinomial         |
| Survey age compositions     | 1990-2023 | 16           | Multinomial         |

Ages are modeled from 4 to 33 (with a plus group), and lengths from 21
to 52 cm.

First, let us load in any necessary packages and data.

``` r

library(SPoRC)
library(dplyr)
library(ggplot2)
data("sgl_rg_dusky_data")

dat <- sgl_rg_dusky_data
yrs <- dat$years
n_yrs <- length(yrs)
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
  natal_region = dat$natal_region,
  years = dat$years,
  ages = dat$mod_ages,
  lens = dat$lens,
  n_regions = dat$n_regions,
  n_sexes = dat$n_sexes,
  n_fish_fleets = dat$n_fish_fleets,
  n_srv_fleets = dat$n_srv_fleets,
  n_seas = dat$n_seas,
  bias_correct_pe = "none", # the assessment corrects neither recruitment nor the initial ages
  verbose = FALSE,
  store_config = TRUE
)
```

## Recruitment

Following the initialization of `input_list`, we can pass it into
`Setup_Mod_Rec` to parameterize recruitment dynamics. Here, no stock
recruitment relationship is assumed, and recruitment is estimated as a
mean with annual deviations:

``` math
\text{Rec}_{y} = R_{0}\exp\left(\epsilon_{y}^{\text{Rec}}\right),\qquad \ell^{\text{Rec}} = \sum_{y}\dfrac{\left(\epsilon_{y}^{\text{Rec}}\right)^{2}}{2\sigma_{R}^{2}}
```

Additionally, `sigmaR` is fixed at roughly 0.899, and the initial age
structure is derived by assuming a geometric series
(`init_age_strc = 1`).

``` r

input_list <- Setup_Mod_Rec(
  input_list = input_list,
  sigmaR_switch = 1,
  ln_sigmaR = array(-0.1068576, dim = c(2, input_list$data$n_pop, input_list$data$n_regions)),
  rec_model = "mean_rec",
  sigmaR_spec = "fix",
  init_age_strc = 1,
  ln_global_R0 = log(2.7),
  t_spawn = dat$spwn_month
)
```

## Biological dynamics

Next, natural mortality is fixed at 0.07 for all ages and years in
`Setup_Mod_Biologicals`, so no prior is needed. Length compositions are
fit to through a size-age transition matrix, and age compositions
through an ageing error matrix, so both are supplied here.

``` r

input_list <- Setup_Mod_Biologicals(
  input_list = input_list,
  WAA = dat$waa_arr,
  MatAA = dat$mataa_arr,
  fit_lengths = 1,
  SizeAgeTrans = dat$sizeage,
  AgeingError = dat$age_error_matrix,
  M_spec = "fix",
  Fixed_natmort = dat$fix_natmort,
  addtocomp = 0.00001
)
```

## Movement and tagging

Given that this is a single-region model, movement is an identity matrix
and no tagging data are used, although both still need to be specified.

``` r

input_list <- Setup_Mod_Movement(
  input_list = input_list,
  use_fixed_movement = 1,
  Fixed_Movement = NULL,
  do_recruits_move = 0
)

input_list <- Setup_Mod_Tagging(input_list = input_list, use_conv_fish_tagging = 0)
```

## Catch and fishing mortality

The assessment fits catch and penalizes the F deviations with weighted
sums of squares, which are equivalent to a normal likelihood with a
fixed standard deviation (up to a constant), where
$`\sigma = 1/\sqrt{2w}`$. Here, the standard deviations for catch and
the F deviations are both fixed at $`1/\sqrt{2}`$, which gives an
unweighted sum of squares, and the year-specific catch weights are
applied through `Wt_Catch` in `Setup_Mod_Weighting`:

``` math
\ell^{\text{Catch}} = \sum_{y} w_{y}^{\text{Catch}}\left(\log C_{y}^{\text{obs}} - \log C_{y}^{\text{pred}}\right)^{2}
```

``` r

suppressWarnings(
  input_list <- Setup_Mod_Catch_and_F(
    input_list = input_list,
    ObsCatch = dat$ObsCatch,
    UseCatch = dat$UseCatch,
    Use_F_pen = 1,
    sigmaC_spec = "fix",
    ln_sigmaC = array(log(sqrt(1 / 2)), dim = c(input_list$data$n_regions,
                                                length(input_list$data$years),
                                                input_list$data$n_seas,
                                                input_list$data$n_fish_fleets)),
    ln_sigmaF = array(log(sqrt(1 / 2)), dim = c(input_list$data$n_regions,
                                                input_list$data$n_seas,
                                                input_list$data$n_fish_fleets))
  )
)
```

## Fishery compositions

There is no fishery index in this assessment, so
`fish_idx_type = "none"`. Fishery age and length compositions are both
aggregated and fit to with a multinomial likelihood.

``` r

input_list <- Setup_Mod_FishIdx_and_Comps(
  input_list = input_list,
  ObsFishIdx = dat$ObsFishIdx,
  ObsFishIdx_SE = dat$ObsFishIdx_SE,
  UseFishIdx = dat$UseFishIdx,
  ObsFishAgeComps = dat$ObsFishAgeComps,
  UseFishAgeComps = dat$UseFishAgeComps,
  ISS_FishAgeComps = dat$ISS_FishAgeComps,
  ObsFishLenComps = dat$ObsFishLenComps,
  UseFishLenComps = dat$UseFishLenComps,
  ISS_FishLenComps = dat$ISS_FishLenComps,
  fish_idx_type = c("none"),
  FishAgeComps_LikeType = c("Multinomial"),
  FishLenComps_LikeType = c("Multinomial"),
  FishAgeComps_Type = c("agg_Year_1-terminal_Fleet_1"),
  FishLenComps_Type = c("agg_Year_1-terminal_Fleet_1")
)
```

## Survey index and compositions

The bottom trawl survey provides a biomass index and age compositions.
Given that the index is lognormal, its standard error needs to be on the
log scale. The assessment reports an arithmetic standard error, so we
divide it by the index to get the coefficient of variation, which is
approximately the log-scale standard deviation of a lognormal. This is
the only transformation applied to the survey data.

``` r

input_list <- Setup_Mod_SrvIdx_and_Comps(
  input_list = input_list,
  ObsSrvIdx = dat$ObsSrvIdx,
  # the assessment reports an arithmetic SE, so it is divided by the index
  ObsSrvIdx_SE = dat$ObsSrvIdx_SE / dat$ObsSrvIdx,
  UseSrvIdx = dat$UseSrvIdx,
  ObsSrvAgeComps = dat$ObsSrvAgeComps,
  ISS_SrvAgeComps = dat$ISS_SrvAgeComps,
  UseSrvAgeComps = dat$UseSrvAgeComps,
  ObsSrvLenComps = dat$ObsSrvLenComps,
  UseSrvLenComps = dat$UseSrvLenComps,
  ISS_SrvLenComps = dat$ISS_SrvLenComps,
  srv_idx_type = c("biom"),
  SrvAgeComps_LikeType = c("Multinomial"),
  SrvLenComps_LikeType = c("Multinomial"),
  SrvAgeComps_Type = c("agg_Year_1-terminal_Fleet_1"),
  SrvLenComps_Type = c("agg_Year_1-terminal_Fleet_1")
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
  cont_tv_fish_sel = c("none_Fleet_1"),
  fish_sel_blocks = c("none_Fleet_1"),
  fish_sel_model = c("logist2_Fleet_1"),
  fish_q_blocks = c("none_Fleet_1"),
  fish_fixed_sel_pars_spec = c("est_all"),
  fish_q_spec = c("fix")
)
```

## Survey selectivity and catchability

Survey catchability is estimated with a lognormal prior centered on 1
with a standard deviation of $`1/\sqrt{5}`$:

``` math
\ell^{q} = \dfrac{\left(\log q - \log \mu_{q}\right)^{2}}{2\sigma_{q}^{2}}
```

``` r

srv_q_prior <- data.frame(
  region = 1,
  block = 1,
  fleet = 1,
  mu = 1,
  sd = 0.447213595
)

input_list <- Setup_Mod_Srvsel_and_Q(
  input_list = input_list,
  cont_tv_srv_sel = c("none_Fleet_1"),
  srv_sel_blocks = c("none_Fleet_1"),
  srv_sel_model = c("logist2_Fleet_1"),
  srv_q_blocks = c("none_Fleet_1"),
  srv_fixed_sel_pars_spec = c("est_all"),
  srv_q_spec = c("est_all"),
  Use_srv_q_prior = 1,
  srv_q_prior = srv_q_prior,
  t_srv = array(0, dim = c(input_list$data$n_regions,
                           input_list$data$n_seas,
                           input_list$data$n_srv_fleets))
)
```

## Weighting

Lastly, catches through 1991, which were reconstructed, are given a
lower weight than catches from the observer era, and the survey index
and F penalty are weighted as in the assessment. Survey length
compositions are in the data object but are given a weight of zero,
since they are not fit to in the assessment.

``` r

Wt_Catch <- array(0, dim = c(dat$n_regions, length(dat$years), dat$n_seas, dat$n_fish_fleets))
Wt_Catch[, which(dat$years %in% 1977:1991), 1, ] <- 2
Wt_Catch[, -which(dat$years %in% 1977:1991), 1, ] <- 50

comp_dim <- c(input_list$data$n_regions,
              length(input_list$data$years),
              input_list$data$n_seas,
              input_list$data$n_sexes,
              input_list$data$n_fish_fleets)

srv_comp_dim <- c(input_list$data$n_regions,
                  length(input_list$data$years),
                  input_list$data$n_seas,
                  input_list$data$n_sexes,
                  input_list$data$n_srv_fleets)

input_list <- Setup_Mod_Weighting(
  input_list = input_list,
  Wt_Catch = Wt_Catch,
  Wt_FishIdx = 1,
  Wt_SrvIdx = 1.66,
  Wt_Rec = 1,
  Wt_F = 2,
  Wt_Tagging = 0,
  Wt_FishAgeComps = array(1, dim = comp_dim),
  Wt_FishLenComps = array(1, dim = comp_dim),
  Wt_SrvAgeComps = array(1, dim = srv_comp_dim),
  Wt_SrvLenComps = array(0, dim = srv_comp_dim)
)
```

## Fitting and comparison

We are finally done with the setup! Now, we can fit the model with
`fit_model`.

``` r

est <- fit_model(input_list$data, input_list$par, input_list$map,
                 random = NULL, newton_loops = 3, silent = TRUE)
est$sdrep <- RTMB::sdreport(est)
```

    free parameters: 131
    final jnLL: 1425.732   max |gradient|: 5.8e-13
    pdHess: TRUE

The ADMB quantities are read by their labels from the assessment’s
report file (in the figure script), where we use spawning biomass,
numbers at age, fully selected F, and the fishery and survey selectivity
curves. All five quantities compared agree closely between the two
models:

| Quantity            | Median difference | Maximum difference |
|---------------------|-------------------|--------------------|
| Spawning biomass    | 0.0063 %          | 0.0071 %           |
| Recruitment         | 0.0046 %          | 0.0107 %           |
| Fishing mortality   | 0.0083 %          | 0.0099 %           |
| Fishery selectivity | 0.00002 %         | 0.0119 %           |
| Survey selectivity  | 0.0002 %          | 0.0135 %           |

![](figures/x_goa_dusky_ts_comparison.png)

Given that selectivity is constant through time, a single curve is shown
for each fleet.

![](figures/x_goa_dusky_sel_comparison.png)
