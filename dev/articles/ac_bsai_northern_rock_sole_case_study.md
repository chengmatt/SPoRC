# Case Study: Bering Sea and Aleutian Islands Northern Rock Sole

## Overview

*Disclaimer: this case study is a demonstration of how an existing
assessment can be set up in `SPoRC`. It is not an official stock
assessment and should not be used for management advice. Please refer to
the assessment document for official results.*

In this vignette, we will demonstrate how the 2024 Bering Sea and
Aleutian Islands northern rock sole assessment (Model 24.2) can be set
up in `SPoRC`, and compare outputs from `SPoRC` to the assessment, which
runs on the flatfish model `fm.tpl`. The assessment is a single-region,
single season model with 2 sexes (females and males), 1 fishery fleet
and 1 bottom trawl survey, and is fit to the following data:

| Source | Years | Observations | Likelihood |
|----|----|----|----|
| Catch | 1975–2024 | 50 | Lognormal, weight 300 |
| Bottom trawl survey biomass | 1982–2024 | 42 | Lognormal |
| Fishery age compositions | 1979–2023 | 42 | Multinomial, joint across sexes |
| Survey age compositions | 1979–2023 | 44 | Multinomial, joint across sexes |

Ages run from $`a = 1`$ to the plus group $`a_{+} = 20`$, and years run
from $`y_{1} = 1975`$ to $`y_{\text{end}} = 2024`$. There is no survey
in 2020, so both the index and the compositions skip that year.

Compared to the other single-region case studies, the main difference
here is the two sexes, which enter in natural mortality, the initial
numbers at age, and fishery and survey selectivity.

First, let us load in any necessary packages and data.

``` r

library(SPoRC)
data(sgl_rg_bsai_nrs_data)
dat <- sgl_rg_bsai_nrs_data
yrs <- dat$years
n_yrs <- length(yrs)
n_ages <- length(dat$ages)
n_sexes <- dat$n_sexes
n_srv <- dat$n_srv_fleets
mle <- dat$mle
i_srv <- match(dat$yrs_srv, yrs)
```

## Model dimensions

We first set up the model dimensions with `Setup_Mod_Dim`. The model is
single region, single season and single population, so only the sex
subscript is kept in the notation below. Note that the survey is
specified as two fleets, since the assessment reads its survey index in
July but its compositions on January 1, from one selectivity curve
(which is inconsistent in the flatfish model). Thus, fleet 1 holds the
index at $`t^{\text{srv}} = (7 - 1)/12`$, and fleet 2 holds the
compositions at $`t^{\text{srv}} =
0`$.

``` r

input_list <- Setup_Mod_Dim(
  years = yrs,
  ages = dat$ages,
  lens = NA,
  n_regions = dat$n_regions,
  n_sexes = dat$n_sexes,
  n_fish_fleets = dat$n_fish_fleets,
  n_srv_fleets = dat$n_srv_fleets,
  n_seas = dat$n_seas,
  n_pop = dat$n_pop,
  natal_region = dat$natal_region,
  bias_correct_pe = "none", # the assessment corrects neither recruitment nor the initial ages
  verbose = FALSE
)
```

## Recruitment and the initial age structure

Following the initialization of `input_list`, we can pass it into
`Setup_Mod_Rec` to parameterize recruitment dynamics. In the case of
northern rock sole, recruitment is parameterized as such:

1.  A Ricker curve that generates recruitment
    (`rec_model = "ricker_rec"`), with annual deviations about the curve
    and steepness fixed at the assessment’s estimate (`h_spec = "fix"`),
2.  No bias correction of recruitment or the initial ages
    (`bias_correct_pe = "none"` in `Setup_Mod_Dim`), so the recruitment
    deviation penalty is a sum of squares about zero rather than
    centered on $`-\sigma_{R}^{2}/2`$, and
3.  Initial numbers at age are free parameters for each sex (described
    below).

The assessment writes its Ricker curve as $`R = A S e^{-BS}`$, while
`SPoRC` uses the depletion form,
$`R = R_{0}(S/S_{0})\exp\left(\alpha\left(1 - S/S_{0}\right)\right)`$
with $`\alpha = \log(4h/(1-h))`$. The two are the same curve at
$`\alpha = \log(A\phi_{0})`$ and $`R_{0} = \alpha/(B\phi_{0})`$, where
$`\phi_{0}`$ is unfished female spawning biomass per recruit at the
reference year. The conversion below gives the value steepness is fixed
at (about 0.69), and the starting value of $`R_{0}`$.

Note that recruitment is specified differently from the assessment,
where recruitment is a mean with annual deviations and the Ricker curve
is only a penalty on $`\log R_{y} - \log \widehat{R}_{y}`$ over 1978 to
2018. Here, the deviations are those residuals, and are penalized in
every year with the standard deviation of the assessment’s penalty
(`dat$sr_pen_sigma`, 0.6).

``` r

inv_steepness <- function(s) qlogis((s - 0.2) / 0.8)

# The Ricker conversion, evaluated at the assessment's own M and terminal
# biologicals
Nspr <- numeric(n_ages)
Nspr[1] <- 0.5
for(a in 2:n_ages) Nspr[a] <- Nspr[a - 1] * exp(-mle$M_f)
Nspr[n_ages] <- Nspr[n_ages] / (1 - exp(-mle$M_f))
phi0 <- sum(Nspr * exp(-dat$t_spawn * mle$M_f) * dat$WAA[1,1,n_yrs,1,,1] * dat$MatAA[1,1,n_yrs,1,,1])
a_sr <- log(exp(mle$R_logalpha) * phi0)
h_sr <- exp(a_sr) / (4 + exp(a_sr))
sr_R0 <- a_sr / (exp(mle$R_logbeta) * phi0)

input_list <- Setup_Mod_Rec(
  input_list = input_list,
  rec_model = "ricker_rec",
  rec_lag = 1,
  SR_ref_yr = n_yrs,
  steepness_h = array(inv_steepness(h_sr), dim = c(1, 1)),
  h_spec = "fix",
  sigmaR_switch = 1,
  sigmaR_spec = "fix",
  ln_sigmaR = array(log(c(dat$sigmaR, dat$sr_pen_sigma)), dim = c(2, 1, 1)), # initial ages, then recruitment
  dont_est_recdev_last = 0,
  init_age_strc = 4,
  equil_init_age_strc = 2,
  InitDevs_spec = NULL,
  InitDevs_sex_spec = "est_all",
  InitDevs_pen_center = "own_mean",
  Use_init_sex_pen = 1,
  init_sex_pen_sigma = dat$sigmaR,
  ln_global_R0 = log(sr_R0),
  t_spawn = dat$t_spawn,
  use_rinit = 0
)
```

In the assessment, initial numbers at age are written as

``` math
N_{y_{1},a,s} = \tfrac{1}{2}\exp\left(\overline{\log N^{\text{init}}} + \epsilon^{\text{init}}_{a,s}\right)
\qquad a = 2, \ldots, a_{+}
```

where one level $`\overline{\log N^{\text{init}}}`$ is shared and each
sex has its own deviations $`\epsilon^{\text{init}}_{a,s}`$, penalized
about zero. With `init_age_strc = 4`, the deviations are the initial log
numbers themselves rather than multipliers on an equilibrium, so the
penalty is a prior on log abundance. `InitDevs_sex_spec = "est_all"`
gives each sex its own deviations, and
`InitDevs_pen_center = "own_mean"` pools the center of the penalty over
both sexes, which is stationary at the same point as the assessment’s
shared level.

`Use_init_sex_pen` adds the likelihood penalty between the sexes. A sum
of squares with weight one corresponds to $`\sigma = 1/\sqrt{2}`$, which
is `dat$sigmaR` here. This penalty sets how far apart the two sexes’
initial age structures can be, not how variable each is, since with
sex-specific selectivity and mortality the two sexes need not deviate
from equilibrium by the same amount.

## Biological dynamics

Next, we parameterize the biological dynamics with
`Setup_Mod_Biologicals`. Weight-at-age and maturity-at-age are
year-specific empirical inputs, and spawning biomass is female only, so
male maturity is never used. Natural mortality is estimated for each sex
(`M_sexblk_spec = list(1, 2)`, one block per sex, with every other block
a single group), with a lognormal prior on female natural mortality
only.

``` r

input_list <- Setup_Mod_Biologicals(
  input_list = input_list,
  WAA = dat$WAA,
  WAA_fish = dat$WAA_fish,
  WAA_srv = dat$WAA_srv,
  MatAA = dat$MatAA,
  AgeingError = dat$AgeingError,
  fit_lengths = 0,
  M_spec = "est_ln_M",
  M_popblk_spec = list(1),
  M_regionblk_spec = list(1),
  M_yearblk_spec = list(1:n_yrs),
  M_ageblk_spec = list(1:n_ages),
  M_sexblk_spec = list(1, 2),
  Use_M_prior = 1,
  M_prior = data.frame(popblk = 1, regionblk = 1, yearblk = 1, ageblk = 1, sexblk = 1,
                       mu = dat$m_prior$mu, sd = dat$m_prior$sd),
  addtocomp = 1e-3,
  comp_const_obs = 1,
  addtosrvidx = 0,
  addtofishidx = 0
)
```

`comp_const_obs = 1` puts the 0.001 constant on both sides of the
multinomial likelihood (i.e., on the observed and predicted
compositions).

## Movement and tagging

Given that this is a single-region model, neither movement nor tagging
is used.

``` r

input_list <- Setup_Mod_Movement(input_list = input_list, use_fixed_movement = 1,
                                 Fixed_Movement = NULL, do_recruits_move = 0)

input_list <- Setup_Mod_Tagging(input_list = input_list, use_conv_fish_tagging = 0)
```

## Catch and fishing mortality

Fishery dynamics are then set up with `Setup_Mod_Catch_and_F`. The
assessment weights its catch likelihood by 300, which is a lognormal
with $`\sigma = 1/\sqrt{600}`$.

``` r

input_list <- Setup_Mod_Catch_and_F(
  input_list = input_list,
  ObsCatch = dat$ObsCatch,
  UseCatch = dat$UseCatch,
  Use_F_pen = 0,
  ln_F_mean_spec = "fix",
  sigmaC_spec = "fix",
  ln_sigmaC = array(log(dat$sigmaC), dim = c(1, n_yrs, 1, 1))
)
```

The assessment has two weak penalties on fishing mortality, one pulling
annual $`F`$ toward 0.2 and one forcing the mean deviation to zero.
`ln_F_mean_spec = "fix"` does the same thing by fixing the mean, so the
deviations have all of $`\log F`$. However, the first has no counterpart
in `SPoRC` and is left out.

## Fishery compositions

Fishery compositions are set up with `Setup_Mod_FishIdx_and_Comps`.
There is no fishery index, so `fish_idx_type = "none"` with `UseFishIdx`
set to 0 (`FishIdx_LikeType` still needs a value, but is never
evaluated). Fishery age compositions are joint across sexes
(`spltRjntS`), one multinomial over females then males, so each year’s
observation holds the sex ratio as well as the age structure. Since the
joint composition is one observation rather than two, the input sample
size is supplied for the first sex only.

``` r

input_list <- Setup_Mod_FishIdx_and_Comps(
  input_list = input_list,
  ObsFishIdx = array(NA, dim = c(1, n_yrs, 1, 1)),
  ObsFishIdx_SE = array(NA, dim = c(1, n_yrs, 1, 1)),
  UseFishIdx = array(0, dim = c(1, n_yrs, 1, 1)),
  ObsFishAgeComps = dat$ObsFishAgeComps,
  UseFishAgeComps = dat$UseFishAgeComps,
  ISS_FishAgeComps = dat$ISS_FishAgeComps,
  ObsFishLenComps = array(NA, dim = c(1, n_yrs, 1, length(input_list$data$lens), n_sexes, 1)),
  UseFishLenComps = array(0, dim = c(1, n_yrs, 1, 1)),
  ISS_FishLenComps = array(0, dim = c(1, n_yrs, 1, n_sexes, 1)),
  fish_idx_type = "none",
  FishIdx_LikeType = "lognormal",
  FishAgeComps_LikeType = "Multinomial",
  FishLenComps_LikeType = "none",
  FishAgeComps_Type = "spltRjntS_Year_1-terminal_Fleet_1",
  FishLenComps_Type = "none_Year_1-terminal_Fleet_1"
)
```

## Survey index and compositions

The same arguments are expected for survey indices and compositions
(`Setup_Mod_SrvIdx_and_Comps`). The biomass index is on fleet 1 and the
joint-sex age compositions on fleet 2. The observed index standard
errors are supplied on the log scale, converted from the assessment’s
coefficients of variation with
$`\sigma = \sqrt{\log(\text{CV}^{2} + 1)}`$.

``` r

input_list <- Setup_Mod_SrvIdx_and_Comps(
  input_list = input_list,
  ObsSrvIdx = dat$ObsSrvIdx,
  ObsSrvIdx_SE = dat$ObsSrvIdx_SE,
  UseSrvIdx = dat$UseSrvIdx,
  ObsSrvAgeComps = dat$ObsSrvAgeComps,
  UseSrvAgeComps = dat$UseSrvAgeComps,
  ISS_SrvAgeComps = dat$ISS_SrvAgeComps,
  ObsSrvLenComps = array(NA, dim = c(1, n_yrs, 1, length(input_list$data$lens), n_sexes, n_srv)),
  UseSrvLenComps = array(0, dim = c(1, n_yrs, 1, n_srv)),
  ISS_SrvLenComps = array(0, dim = c(1, n_yrs, 1, n_sexes, n_srv)),
  srv_idx_type = c("biom", "none"),
  SrvIdx_LikeType = rep("lognormal", n_srv),
  SrvAgeComps_LikeType = c("none", "Multinomial"),
  SrvLenComps_LikeType = rep("none", n_srv),
  SrvAgeComps_Type = c("none_Year_1-terminal_Fleet_1", "spltRjntS_Year_1-terminal_Fleet_2"),
  SrvLenComps_Type = paste0("none_Year_1-terminal_Fleet_", 1:n_srv),
  t_srv = array(dat$t_srv, dim = c(1, 1, n_srv))
)
```

## Fishery selectivity and catchability

Next, fishery selectivity is specified with `Setup_Mod_Fishsel_and_Q`.
In the assessment, it is written as:

``` math
\text{Sel}^{\text{Fsh}}_{y,a,f} = \frac{1}{1 + \exp\left[-k_{f}e^{\delta^{k}_{y,f}}\left(a - a^{50}_{f}e^{\delta^{50}_{y,f}}\right)\right]}
\qquad \text{Sel}^{\text{Fsh}}_{y,a,m} = \frac{e^{\gamma}}{1 + \exp\left[-k_{m}e^{\delta^{k}_{y,m}}\left(a - a^{50}_{m}e^{\delta^{50}_{y,m}}\right)\right]}
```

In the case of northern rock sole, fishery selectivity is parameterized
as such:

1.  Logistic, with ages beyond 17 kept at the age-17 value
    (`_NSelBins_17`, the assessment’s `nselages`),
2.  Annual deviations on both parameters, independent across years, with
    their standard deviations fixed at the assessment’s values for both
    sexes (`fishsel_pe_pars_spec = "fix"`), 0.35 on $`a^{50}`$ and 0.2
    on the slope, and
3.  Each sex has its own $`a^{50}`$ and $`k`$, and the male curve is
    multiplied by an estimated constant $`e^{\gamma}`$
    (`fish_sel_sex_offset = "scale"`).

``` r

input_list <- Setup_Mod_Fishsel_and_Q(
  input_list = input_list,
  fish_sel_model = paste0("logist1_Fleet_1_NSelBins_", dat$nselages),
  cont_tv_fish_sel = "iid_Fleet_1",
  fish_sel_blocks = "none_Fleet_1",
  fish_q_blocks = "none_Fleet_1",
  fish_fixed_sel_pars_spec = "est_all",
  fish_sel_devs_spec = "est_all",
  fish_sel_sex_offset = "scale",
  fishsel_pe_pars_spec = "fix",
  fish_q_spec = "fix"
)
```

The plateau matters, since in years with a shallow slope the curve has
not saturated by age 17, and evaluating it smoothly changes total
biomass by about two percent. The scaled male curve may go above one,
although here it tops out below one.

## Survey selectivity and catchability

Survey selectivity (`Setup_Mod_Srvsel_and_Q`) is logistic and
time-invariant, with the same plateau. The male parameters are offsets
on the female’s (`srv_sel_sex_offset = "par"`),
$`a^{50}_{m} = a^{50}_{f}e^{\delta_{50}}`$ and
$`k_{m} = k_{f}e^{\delta_{k}}`$, as in the assessment. Catchability is
estimated for fleet 1 with a lognormal prior, and fixed for fleet 2,
which has no index.

``` r

input_list <- Setup_Mod_Srvsel_and_Q(
  input_list = input_list,
  srv_sel_model = paste0("logist1_Fleet_", 1:n_srv, "_NSelBins_", dat$nselages),
  cont_tv_srv_sel = paste0("none_Fleet_", 1:n_srv),
  srv_sel_blocks = paste0("none_Fleet_", 1:n_srv),
  srv_q_blocks = paste0("none_Fleet_", 1:n_srv),
  srv_fixed_sel_pars_spec = c("est_all", "est_shared_f_1"),
  srv_sel_sex_offset = rep("par", n_srv),
  srv_q_spec = c("est_all", "fix"),
  Use_srv_q_prior = 1,
  srv_q_prior = data.frame(region = 1, fleet = 1, block = 1,
                           mu = dat$q_prior$mu, sd = dat$q_prior$sd),
  t_srv = array(dat$t_srv, dim = c(1, 1, n_srv))
)
```

`est_shared_f_1` on fleet 2 makes the two survey fleets share one curve.
This is needed given the inconsistency with the survey timing with
respect to when it observes the index and composition information
(should be identical between the two data sources, but is not).

The assessment penalizes $`\log q`$ against $`\log 1.5`$ at
$`\sigma = 0.2`$, but it writes the penalty over a vector of $`q`$ with
one element per survey year, so the same prior is accidentally counted
42 times. Thus, `dat$q_prior$sd` is $`0.2/\sqrt{42}`$, which holds the
same information for one parameter.

## Weighting

The last helper function is `Setup_Mod_Weighting`. Every weight is one,
since the assessment’s catch weight of 300 is already in $`\sigma_{C}`$,
and its composition weights of one are in the input sample sizes.

``` r

input_list <- Setup_Mod_Weighting(
  input_list = input_list,
  Wt_Catch = 1, Wt_FishIdx = 0, Wt_SrvIdx = 1,
  Wt_Rec = 1, Wt_Init_Rec = 1, Wt_F = 1, Wt_Tagging = 0,
  Wt_FishAgeComps = array(1, dim = c(1, n_yrs, 1, n_sexes, 1)),
  Wt_FishLenComps = array(1, dim = c(1, n_yrs, 1, n_sexes, 1)),
  Wt_SrvAgeComps = array(1, dim = c(1, n_yrs, 1, n_sexes, n_srv)),
  Wt_SrvLenComps = array(1, dim = c(1, n_yrs, 1, n_sexes, n_srv))
)

data <- input_list$data
parameters <- input_list$par
mapping <- input_list$map
```

## Starting at the assessment’s estimate

Before fitting, we set every parameter to the assessment’s maximum
likelihood estimate and evaluate the objective function there without
optimizing.

``` r

parameters$ln_F_mean[1,1,1] <- mle$log_avg_fmort
parameters$ln_F_devs[1,,1,1] <- mle$fmort_dev

# free numbers at age absorb the assessment's shared mean_log_init
parameters$ln_InitDevs[1,1,,1] <- mle$mean_log_init + mle$init_dev_f
parameters$ln_InitDevs[1,1,,2] <- mle$mean_log_init + mle$init_dev_m

parameters$ln_M[1] <- log(mle$M_f)
parameters$ln_M[2] <- log(mle$M_m)
parameters$ln_srv_q[1,1,1] <- mle$ln_q

parameters$fish_fixed_sel_pars[1,1,1,1,1] <- log(mle$sel50_fsh_f)
parameters$fish_fixed_sel_pars[1,2,1,1,1] <- log(mle$sel_slope_fsh_f)
parameters$fish_fixed_sel_pars[1,1,1,2,1] <- log(mle$sel50_fsh_m)
parameters$fish_fixed_sel_pars[1,2,1,2,1] <- log(mle$sel_slope_fsh_m)
parameters$ln_fishsel_devs[1,,1,1,1] <- mle$sel50_devs_f
parameters$ln_fishsel_devs[1,,2,1,1] <- mle$slope_devs_f
parameters$ln_fishsel_devs[1,,1,2,1] <- mle$sel50_devs_m
parameters$ln_fishsel_devs[1,,2,2,1] <- mle$slope_devs_m
parameters$ln_fishsel_sex_scale[1,1,2,1] <- mle$male_sel_offset
parameters$fishsel_pe_pars[1,1,,1] <- log(dat$a50_sigma)
parameters$fishsel_pe_pars[1,2,,1] <- log(dat$slp_sigma)

# The two survey fleets share these through the map, and a collapsed parameter
# starts at the mean of its cells, so both fleets hold the value.
for(sf in 1:n_srv) {
  parameters$srv_fixed_sel_pars[1,1,1,1,sf] <- log(mle$sel50_srv)
  parameters$srv_fixed_sel_pars[1,2,1,1,sf] <- log(mle$sel_slope_srv)
  parameters$srv_fixed_sel_pars[1,1,1,2,sf] <- mle$sel50_srv_m
  parameters$srv_fixed_sel_pars[1,2,1,2,sf] <- mle$sel_slope_srv_m
} # end sf loop

# The deviations are residuals about the curve, and each year's curve reads the
# previous year's spawning biomass, so they are solved forward until recruitment
# is the assessment's.
ln_rec <- mle$mean_log_rec + mle$rec_dev
pass1 <- fit_model(data, parameters, mapping, do_optim = FALSE, silent = TRUE)
par <- pass1$par
i_rec <- which(names(par) == "ln_RecDevs")
for(it in 1:n_yrs) {
  par[i_rec] <- par[i_rec] + ln_rec - log(as.vector(pass1$report(par)$Rec[1,1,1:n_yrs]))
} # end it loop
parameters$ln_RecDevs[1,1,] <- par[i_rec]

seed <- fit_model(data, parameters, mapping, do_optim = FALSE, silent = TRUE)
```

The following provides a comparison of the difference prior to
optimization:

    spawning biomass                 0.0044 %
    recruitment                      0.0035 %
    total biomass (January 1)        0.0037 %
    predicted catch                  0.0004 %
    fishery selectivity, both sexes  6.1e-16
    survey selectivity, both sexes   4.4e-16

The assessment’s reported values are printed to six significant digits,
which is the precision of this comparison. `SPoRC` writes each
likelihood component as a proper density while the assessment drops
normalizing constants, so the comparison subtracts exactly the constants
the assessment omits:

| Component | `SPoRC` less constants | Assessment | Difference |
|----|----|----|----|
| Survey index | 39.5985376517 | 39.598500 | $`3.8\times10^{-5}`$ |
| Catch | 0.6064001814 | 0.606399 | $`1.2\times10^{-6}`$ |
| Fishery age compositions | 1311.1426871787 | 1311.140000 | $`2.7\times10^{-3}`$ |
| Survey age compositions | 105.4014222156 | 105.401000 | $`4.2\times10^{-4}`$ |
| Initial age deviations | 69.6462663837 | 69.646300 | $`3.4\times10^{-5}`$ |
| Initial age sex penalty | 3.8347157423 | 3.834720 | $`4.3\times10^{-6}`$ |
| Residuals about the Ricker curve, 1978 to 2018 | 45.8810127892 | 45.881000 | $`1.3\times10^{-5}`$ |
| Selectivity deviations | 89.0529773910 | 89.052900 | $`7.7\times10^{-5}`$ |
| Catchability prior | 3.7852767335 | 3.785280 | $`3.3\times10^{-6}`$ |
| Natural mortality prior | 0.7504986404 | 0.750499 | $`3.6\times10^{-7}`$ |

Every difference is within the assessment’s own print precision. The
assessment also penalizes the recruitment deviations about mean
recruitment, which has no counterpart here.

## Fitting and comparison

We are finally done with the setup, and can now fit the model.

``` r

est <- fit_model(data, parameters, mapping, do_optim = TRUE, newton_loops = 3, silent = TRUE)
est$sdrep <- RTMB::sdreport(est, hessian.fixed = est$he(est$optim$par))
```

`SPoRC` estimates 351 parameters against the assessment’s 405, where
most of the difference is the projection block the assessment estimates
alongside the model. The objective function falls from 1462.797 at the
assessment’s estimate to 1461.195, with a maximum gradient of
$`5.6\times10^{-11}`$.

|                  | Median | Maximum        |
|------------------|--------|----------------|
| Spawning biomass | 0.22 % | 2.68 % (2023)  |
| Recruitment      | 0.82 % | 45.56 % (2024) |

| Quantity                       | `SPoRC` | Assessment |
|--------------------------------|---------|------------|
| $`M`$ female                   | 0.19221 | 0.19165    |
| $`M`$ male                     | 0.22641 | 0.22571    |
| Survey catchability            | 1.6341  | 1.6329     |
| Male fishery selectivity scale | 0.89795 | 0.89542    |

![](figures/ac_bsai_nrs_ts_comparison.png)![](figures/ac_bsai_nrs_sel_comparison.png)

## Why the two differ

The two models agree at the assessment’s estimate, so the differences
after fitting come from how recruitment is penalized:

1.  Recruitment deviations are penalized once, about the Ricker curve,
    whereas the assessment penalizes them about both mean recruitment
    and the curve,
2.  The curve applies in every year, whereas the assessment’s penalty
    stops in 2018, and
3.  Steepness is fixed at the assessment’s estimate rather than
    estimated.

Recruitment only differs by much from 2021 onwards. These cohorts are
barely observed, so the assessment estimates them close to mean
recruitment, while `SPoRC` estimates them close to the Ricker curve,
which is about 45 percent above the mean at recent spawning biomass.
Spawning biomass is slightly lower in recent years because recruitment
is penalized once rather than twice, so the weak cohorts of 2008 to 2014
are pulled up less.

One other penalty in the assessment is left out of `SPoRC`,
$`0.01\sum_{y}(F_{y} - 0.2)^{2}`$, which pulls every year’s fishing
mortality toward 0.2. Its weight of 0.01 is $`\sigma \approx 7`$ on the
$`F`$ scale, a numerical stabilizer left over from the early estimation
phases rather than a statement about fishing mortality, and is worth
about 0.1 percent of spawning biomass.

Two other constants remain, although neither matters: the assessment
adds $`10^{-6}`$ inside its catch logarithms and $`10^{-3}`$ to its
Ricker prediction, which are worth $`10^{-7}`$ and $`4\times10^{-6}`$
objective function units.
