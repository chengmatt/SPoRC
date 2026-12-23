# Case Study: Bering Sea and Aleutian Islands Pacific Ocean Perch

## Overview

*Disclaimer: this case study is a demonstration of how an existing
assessment can be set up in `SPoRC`. It is not an official stock
assessment and should not be used for management advice. Please refer to
the assessment document for official results.*

In this vignette, we will demonstrate how the 2024 Bering Sea and
Aleutian Islands (BSAI) Pacific ocean perch assessment can be set up in
`SPoRC`. Note that every structural choice below follows the assessment
rather than the `SPoRC` defaults. Of the five rockfish case studies,
this model is the most involved, given that it has two survey fleets, an
initial age structure in equilibrium under a fixed historical fishing
mortality rate, and fishery selectivity that is a bicubic spline over
year and age.

| Source | Years | Observations | Likelihood |
|----|----|----|----|
| Catch | 1960-2024 | 65 | Lognormal, weighted |
| Aleutian Islands survey biomass | 1991-2024 | 14 | Lognormal |
| Eastern Bering Sea slope survey biomass | 2002-2016 | 6 | Lognormal |
| Fishery age compositions | 1981-2023 | 22 | Multinomial |
| Fishery length compositions | 1964-2022 | 32 | Multinomial |
| Aleutian Islands survey age compositions | 1991-2022 | 13 | Multinomial |
| Eastern Bering Sea survey age compositions | 2002-2016 | 6 | Multinomial |
| Aleutian Islands survey length compositions | 2024 | 1 | Multinomial |

The model includes ages 3 to 46 (plus group), while the assessment
reports observed ages 3 to 40, where the last age is an age 40 plus
group. Lengths range from 15 to 39 cm. First, let us load in any
necessary packages and data.

``` r

library(SPoRC)
library(dplyr)
library(ggplot2)
data("sgl_rg_bsai_pop_data")

dat <- sgl_rg_bsai_pop_data
yrs <- dat$years
n_yrs <- length(yrs)
n_obs_ages <- length(dat$obs_ages)
nsel <- dat$nselages
```

## Model dimensions

To initially set the model up, we use `Setup_Mod_Dim`. Given that this
is a single-region and single-sex model, the population, region, season,
and sex subscripts in the model equations are dropped from the notation
below.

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

## Recruitment and the initial age structure

In the case of BSAI Pacific ocean perch, recruitment is parameterized as
such:

1.  Mean recruitment, with no stock recruitment relationship assumed,
2.  Recruitment deviations are estimated for all years, except for the
    last three years, which are fixed at mean recruitment, and
3.  Initial age structure is assumed to be in equilibrium in the first
    year, under a fixed historical fishing mortality rate of 0.01:

``` math
N_{1,a} = R_{0}\exp\left(-\sum_{a' < a}\left[M + F^{\text{init}}\text{Sel}_{a'}\right]\right)
```

The assessment keeps this historical rate independent of the estimated
mean fishing mortality rate, which is specified with
`init_F_form = "abs"`. Under the `"prop"` form, the initial fishing
mortality rate would be a multiple of $`\exp(\mu^{\text{Fsh}})`$, so
increasing the estimated mean would also deplete the initial age
structure, which is not what the assessment does.

Note that the breakpoints in `bias_year` are indices of the recruitment
deviations, not calendar years, so `c(1, 1, n_yrs + 1, n_yrs + 1)`
applies full bias correction to the whole time series. This centers the
recruitment penalty on $`-\sigma_{R}^{2}/2`$, which is needed for the
shifted deviations used in the starting values below.

``` r

init_F_par <- array(log(1e-10), dim = c(dat$n_regions, dat$n_seas, dat$n_fish_fleets))
init_F_par[1, 1, 1] <- log(dat$mle$historic_F)

input_list <- Setup_Mod_Rec(
  input_list = input_list,
  rec_model = "mean_rec",
  do_rec_bias_ramp = 1,
  bias_year = c(1, 1, n_yrs + 1, n_yrs + 1),
  sigmaR_switch = 1,
  ln_sigmaR = array(log(c(dat$sigmaR, dat$sigmaR)), dim = c(2, dat$n_pop, dat$n_regions)),
  dont_est_recdev_last = dat$fixedrec,
  equil_init_age_strc = "equil",
  sigmaR_spec = "fix",
  init_age_strc = 1,
  init_F_form = "abs",
  init_F_spec = "fix",
  init_F_par = init_F_par,
  t_spawn = (dat$spawn_mo - 1) / 12,
  use_rinit = 1
)
```

## Biological dynamics

Natural mortality is estimated with a lognormal prior. Given that the
assessment specifies its prior as a mean of 0.05 on the natural scale,
the median supplied to `SPoRC` is multiplied by
$`\exp(-\text{CV}^{2}/2)`$, so that the prior mean matches the
assessment.

Maturity is estimated within the assessment, but is not available in its
report file. Thus, the fitted logistic curve was rebuilt when the data
object was constructed, and maturity is fixed here. This is also why the
maturity likelihood is removed from the assessment’s objective in the
likelihood comparison below.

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

Given that this is a single-region model, no movement dynamics or
tagging data are used, but both still need to be specified.

``` r

input_list <- Setup_Mod_Movement(input_list = input_list, use_fixed_movement = 1,
                                 Fixed_Movement = NULL, do_recruits_move = 0)

input_list <- Setup_Mod_Tagging(input_list = input_list, use_conv_fish_tagging = 0)
```

## Catch and fishing mortality

The assessment computes the catch likelihood and the fishing mortality
penalty as weighted sums of squares, with weights of 500 and 0.1. A
weighted sum of squares is the same as a normal likelihood with a fixed
standard deviation (up to a constant), where $`\sigma = 1/\sqrt{2w}`$.
Thus, both weights are included in the fixed standard deviations, rather
than as $`\lambda`$ weights.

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

No fishery index is used in this assessment, so `fish_idx_type` is
specified as `"none"` and the index arrays are left empty.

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

## Survey indices and compositions

Two survey fleets are specified (the Aleutian Islands bottom trawl
survey and the eastern Bering Sea slope survey), which are both
biomass-based and fit with lognormal likelihoods, so every argument is a
vector over the two fleets.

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
  srv_idx_type = rep("biom", dat$n_srv_fleets),
  SrvAgeComps_LikeType = rep("Multinomial", dat$n_srv_fleets),
  SrvLenComps_LikeType = rep("Multinomial", dat$n_srv_fleets),
  SrvAgeComps_Type = paste0("agg_Year_1-terminal_Fleet_", 1:dat$n_srv_fleets),
  SrvLenComps_Type = paste0("agg_Year_1-terminal_Fleet_", 1:dat$n_srv_fleets)
)
```

## Fishery selectivity and catchability

Fishery selectivity is a bicubic spline over a grid of five year nodes
and five age nodes, which is exponentiated with no normalization:

``` math
\log \text{Sel}_{y,a}^{\text{Fsh}} = \left(\mathbf{W}^{\text{yr}}\,\Theta\,\mathbf{W}^{\text{bin}\top}\right)_{y,a}
```

where $`\Theta`$ is the $`5\times5`$ matrix of node values, and the two
$`\mathbf{W}`$ matrices are the spline bases over years and ages. Note
that `SelStyr` and `NSelBins` in the `fish_sel_model` string set the
year range and the number of bins used to normalize the smoothness
penalties. These also keep selectivity flat before 1964 and beyond age
40, following the assessment, so both the selectivity surface and the
penalty change if either is specified incorrectly.

``` r

fish_sel_spec <- paste0("bicubic_Bin_", dat$fsh_age_nodes,
                        "_Yr_", dat$fsh_yr_nodes,
                        "_Fleet_1",
                        "_SelStyr_", dat$fsh_sel_styr,
                        "_NSelBins_", dat$nselages)

input_list <- Setup_Mod_Fishsel_and_Q(
  input_list = input_list,
  cont_tv_fish_sel = "none_Fleet_1",
  fish_sel_blocks = "none_Fleet_1",
  fish_sel_model = fish_sel_spec,
  fish_q_blocks = "none_Fleet_1",
  fish_fixed_sel_pars_spec = "est_all",
  fish_q_spec = "fix",
  use_fixed_fish_sel = 0
)
```

## Survey selectivity and catchability

Survey selectivity is logistic for both fleets, which is parameterized
with $`a_{50}`$ and a slope:

``` math
\text{Sel}_{a} = \dfrac{1}{1 + \exp\left[-k\left(a - a_{50}\right)\right]}
```

Only the Aleutian Islands survey has a catchability prior, which is
specified by supplying a single row for fleet 1 in `srv_q_prior`, while
catchability for the eastern Bering Sea survey is estimated freely.

``` r

input_list <- Setup_Mod_Srvsel_and_Q(
  input_list = input_list,
  cont_tv_srv_sel = paste0("none_Fleet_", 1:dat$n_srv_fleets),
  srv_sel_blocks = paste0("none_Fleet_", 1:dat$n_srv_fleets),
  srv_sel_model = paste0("logist1_Fleet_", 1:dat$n_srv_fleets),
  srv_q_blocks = paste0("none_Fleet_", 1:dat$n_srv_fleets),
  srv_fixed_sel_pars_spec = rep("est_all", dat$n_srv_fleets),
  srv_q_spec = rep("est_all", dat$n_srv_fleets),
  Use_srv_q_prior = 1,
  srv_q_prior = data.frame(region = 1, block = 1, fleet = 1,
                           mu = dat$mean_q[1] * exp(-dat$cv_q[1]^2 / 2), sd = dat$cv_q[1]),
  t_srv = array(0.5, dim = c(dat$n_regions, dat$n_seas, dat$n_srv_fleets))
)
```

## Weighting and selectivity penalties

In addition to the data weights, the assessment includes smoothness
penalties on the bicubic selectivity surface (its lambdas 3 to 6), as
well as a mean centering term that is hard coded in the assessment.
These five terms are provided in the data object as `sel_pen_wts` and
are passed directly into `fish_sel_pen_wts`. Survey selectivity is
logistic with no deviations, so no smoothness penalty is used
(`srv_sel_pen_wts = NULL`).

``` r

input_list <- Setup_Mod_Weighting(
  input_list = input_list,
  Wt_Catch = 1, Wt_FishIdx = 1, Wt_SrvIdx = 1,
  Wt_Rec = dat$lam_rec, Wt_F = 1, Wt_Tagging = 0,
  Wt_FishAgeComps = dat$Wt_FishAgeComps,
  Wt_FishLenComps = dat$Wt_FishLenComps,
  Wt_SrvAgeComps = dat$Wt_SrvAgeComps,
  Wt_SrvLenComps = dat$Wt_SrvLenComps,
  fish_sel_pen_wts = dat$sel_pen_wts,
  srv_sel_pen_wts = NULL
)
```

## Starting at the ADMB estimate

Before optimizing, we first check that the model reproduces the
assessment when every parameter is set to the assessment’s maximum
likelihood estimates. This separates a specification error from an
optimization difference, since the two models are the same if the
population dynamics and likelihoods agree at the ADMB estimates.

Two conversions are needed. First, the assessment computes the three
terminal recruitments (which have no deviations) as
$`\exp(\overline{\log R} + \sigma_{R}^{2}/2)`$, while leaving the
estimated years uncorrected, and it starts the initial equilibrium age
structure from the mean of the lognormal rather than from
$`\exp(\log R^{\text{init}})`$. Including both corrections in
`ln_global_R0` and `ln_rinit`, and shifting every starting deviation
down by the same amount, reproduces the recruitment time series, the
initial age structure, and the recruitment penalty.

Second, the assessment specifies its bicubic grid with year nodes as the
outer dimension and writes the parameter file by row, so the five rows
in the file are age nodes. `SPoRC` expects a
$`[\text{year node} \times \text{age node}]`$ matrix flattened by
column, so the matrix is transposed.

``` r

mle <- dat$mle
s2 <- dat$sigmaR^2 / 2

input_list$par$ln_global_R0[] <- mle$mean_log_rec + s2
input_list$par$ln_rinit <- mle$log_rinit + s2
input_list$par$ln_RecDevs[1, 1, ] <- mle$rec_dev - s2
input_list$par$ln_M[] <- log(mle$M)
input_list$par$ln_F_mean[] <- mle$log_avg_fmort
input_list$par$ln_F_devs[1, , 1, 1] <- mle$fmort_dev
input_list$par$ln_srv_q[1, 1, 1] <- log(mle$q_srv[1])
input_list$par$ln_srv_q[1, 1, 2] <- log(mle$q_srv[2])

for(sf in 1:dat$n_srv_fleets) {
  input_list$par$srv_fixed_sel_pars[1, , 1, 1, sf] <-
    c(log(mle$sel_a50_srv[sf]), log(mle$sel_aslope_srv[sf]))
} # end sf loop

node_admb <- matrix(mle$fsh_sel_par, nrow = dat$fsh_age_nodes,
                    ncol = dat$fsh_yr_nodes, byrow = TRUE)
input_list$par$fish_fixed_sel_pars[1, , 1, 1, 1] <- as.vector(t(node_admb))

obj <- fit_model(input_list$data, input_list$par, input_list$map,
                 do_optim = FALSE, silent = TRUE)
r <- obj$rep
```

Note that the assessment reports selectivity divided by its maximum in
each year (and fishing mortality multiplied by the same factor, so their
product is unchanged), while the selectivity used within the assessment
is the exponentiated surface. Thus, selectivity from `SPoRC` is also
scaled by its maximum in each year before comparing, which checks the
node orientation, and that selectivity is flat before 1964 and beyond
age 40, across all $`65\times38`$ cells.

``` r

normalize <- function(m) m / apply(m, 1, max)
sel_bridge <- normalize(r$fish_sel[1, 1, 1:n_yrs, 1, 1:nsel, 1, 1])
```

    fishery selectivity surface max pct diff: 4.5e-04
    numbers at age              max pct diff: 3.4e-04
    spawning biomass            max pct diff: 4.1e-04
    recruitment                 max pct diff: 3.1e-04
    total biomass               max pct diff: 2.5e-04

Note that `Total_Biom` in `SPoRC` is total biomass at the time of
spawning (including $`\exp(-Z t^{\text{spawn}})`$), whereas the
assessment reports total biomass on January 1. Thus, total biomass is
computed from numbers-at-age for the comparison above, since comparing
the two reported quantities directly gives a 6% difference that is
unrelated to the model.

Likelihoods can be compared in a similar way. However, `SPoRC` computes
each likelihood component as a full density, while the assessment drops
the normalizing constants. Thus, the constants that the assessment omits
are subtracted from the `SPoRC` likelihoods for the comparison.

| Component                                   | `SPoRC`      | Assessment   |
|---------------------------------------------|--------------|--------------|
| Catch sum of squares                        | 0.0572       | 0.000114     |
| Aleutian Islands survey index               | 8.10752      | 8.10061      |
| Eastern Bering Sea survey index             | 1.99709      | 1.99677      |
| Fishery age compositions                    | 295.378      | 295.378      |
| Fishery length compositions                 | 195.915      | 195.915      |
| Aleutian Islands survey age compositions    | 176.202      | 176.208      |
| Eastern Bering Sea survey age compositions  | 74.1169      | 74.1183      |
| Aleutian Islands survey length compositions | 7.6463       | 7.4970       |
| Recruitment                                 | 11.2427      | 11.2427      |
| F regularity                                | 7.27706      | 7.27706      |
| Selectivity penalty                         | 111.454      | 111.454      |
| $`M`$ prior                                 | 0.341077     | 0.341077     |
| Aleutian Islands $`q`$ prior                | 0.289064     | 0.289064     |
| **Like for like total**                     | **890.0234** | **889.8747** |

Two components do not match exactly. The catch likelihood is effectively
zero in both models relative to a total objective of 890, where the
assessment fits catch to $`10^{-4}`$ and `SPoRC` fits catch to
$`6\times10^{-2}`$. This is a difference in how closely catch is fit,
rather than a difference in the likelihood. The Aleutian Islands survey
has a single year of length compositions, and its difference is 0.15 on
a component of 7.5, which corresponds to a 0.07% difference in the
predicted proportions with an applied sample size of 224. This is
consistent with how the multinomial offset is computed, rather than with
the size-age transition, and is 0.017% of the objective.

## Fitting and comparison

We are finally done with the setup! The model is then fit with three
Newton steps.

``` r

est <- fit_model(input_list$data, input_list$par, input_list$map,
                 random = NULL, newton_loops = 3, silent = TRUE)
est$sdrep <- RTMB::sdreport(est)
```

    free parameters: 162
    final jnLL: 886.9266   max |gradient|: 1.7e-11
    pdHess: TRUE

| Quantity                     | Median difference | Maximum difference |
|------------------------------|-------------------|--------------------|
| Spawning biomass             | 0.025 %           | 0.173 %            |
| Recruitment, estimated years | 0.084 %           | 1.08 %             |

![](figures/aa_bsai_pop_ts_comparison.png)

The dashed line marks where the estimated recruitment deviations end.
Over the three terminal years, the two models differ by a constant
factor of 1.068452, and the difference in the estimated mean recruitment
between the two models accounts for 1.068451 of it. Given that these
terminal recruitments have no deviations, they only reflect mean
recruitment, which the sum to zero `dev_vector` in the assessment cannot
change, while the unconstrained deviations in `SPoRC` can.

Given that fishery selectivity is kept flat before 1964 and beyond the
last selectivity node, the whole change in shape occurs over a few
years. Four years are shown here, while the bridge test checks the full
$`65\times38`$ surface. Survey selectivity is logistic and constant over
time for both surveys.

![](figures/aa_bsai_pop_sel_comparison.png)
