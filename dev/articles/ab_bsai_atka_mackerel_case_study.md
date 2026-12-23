# Case Study: Bering Sea and Aleutian Islands Atka Mackerel

## Overview

*Disclaimer: this case study is a demonstration of how an existing
assessment can be set up in `SPoRC`. It is not an official stock
assessment and should not be used for management advice. Please refer to
the assessment document for official results.*

In this vignette, we will demonstrate how the 2024 Bering Sea and
Aleutian Islands (BSAI) Atka mackerel assessment (Model 16.0b) can be
set up in `SPoRC`. The assessment is a single-region, single-sex, and
single-season model, with one fishery fleet and one survey:

| Source                           | Years     | Observations | Likelihood         |
|----------------------------------|-----------|--------------|--------------------|
| Catch                            | 1977–2024 | 48           | Lognormal, CV 0.05 |
| NMFS bottom trawl survey biomass | 1991–2024 | 14           | Lognormal          |
| Fishery age compositions         | 1977–2023 | 46           | Multinomial        |
| Survey age compositions          | 1991–2022 | 13           | Multinomial        |

Ages range from $`a = 1`$ to $`a_{+} = 11`$ (plus group), and model
years range from $`y_{1} = 1967`$ to $`y_{\text{end}} = 2024`$, while
the assessment reports from $`y_{0} = 1977`$.

The assessment model (AMAK) initializes its age structure by starting
from an equilibrium in $`y_{1}`$ and projecting forward ten years with
no fishing, while adding a recruitment deviation in each year. Two
recruitment parameters are used, which are not interchangeable. The
first is $`\log R_{0}`$ (`log_Rzero`), which sets the equilibrium age
structure, and through it $`B_{0}`$ and the scale of the stock
recruitment curve that the recruitment residual is measured against. The
second is $`\overline{\log R}`$ (`mean_log_rec`), which sets the level
that recruitment is generated from. Here, $`R_{0} = 474.0`$ and
$`e^{\overline{\log R}} = 447.0`$, and `sr_R0_spec` (below) determines
which of the two the curve uses. Writing $`S_{a} = e^{-M_{a}}`$, the
equilibrium is:

``` math
N_{y_{1},1} = R_{0} = e^{\log R_{0}}
\qquad N_{y_{1},a} = N_{y_{1},a-1}S_{a-1}
\qquad N_{y_{1},a_{+}} \leftarrow \frac{N_{y_{1},a_{+}}}{1 - S_{a_{+}}}
```

and the ten years are:

``` math
N_{y,1} = e^{\overline{\log R}\,+\,\varepsilon_{y}}
\qquad N_{y+1,a} = N_{y,a-1}S_{a-1}
\qquad N_{y+1,a_{+}} \mathrel{+}= N_{y,a_{+}}S_{a_{+}}
\qquad y_{1} \le y < y_{0}
```

where $`\varepsilon_{y}`$ (`rec_dev`) is estimated from $`y_{1}`$ to
$`y_{\text{end}}`$, rather than from $`y_{0}`$ to $`y_{\text{end}}`$.
AMAK penalizes $`\varepsilon_{y}`$ about zero, so
$`e^{\overline{\log R}}`$ is median recruitment. Penalizing about
$`-\tfrac{1}{2}\sigma_{R}^{2}`$ instead makes it mean recruitment, which
is the `SPoRC` default and is turned off in the recruitment section
below.

In `SPoRC`, these ten years are included as model years with
$`F_{y,a} = 0`$, so that $`Z_{y,a} = M`$ and the recursion above follows
the usual population dynamics. The initial age structure in `SPoRC`
could also be used, but this places one deviation on each age rather
than one on each year. The two are the same below the plus group, since
each age is a single cohort. However, the plus group combines the
$`y_{1}`$ recruitment with the equilibrium age structure projected
forward, and only responds to $`\varepsilon_{y_{1}}`$ in proportion to
the share of the plus group that recruitment supplies (23.7%).

Thus, the model spans $`y_{1}`$ to $`y_{\text{end}}`$, while `dat`
covers $`y_{0}`$ to $`y_{\text{end}}`$, so each input indexed by year is
extended back to $`y_{1}`$. Biological arrays repeat the values in
$`y_{0}`$, while catch, compositions, and the index are filled with
zeros or `NA`, and are not fit to. First, let us load in any necessary
packages and data.

``` r

library(SPoRC)
library(dplyr)
library(ggplot2)
data("sgl_rg_bsai_atka_data")

dat <- sgl_rg_bsai_atka_data
n_pre <- 10                                     # 1967 to 1976
yrs <- (min(dat$years) - n_pre):max(dat$years)
n_yrs <- length(yrs)
n_ages <- length(dat$ages)
n_obs <- length(dat$years)
i_amak <- which(yrs %in% dat$years)             # the years the assessment reports
i_srv <- which(yrs %in% dat$yrs_srv)            # the years the survey was run
```

``` r

# The assessment's arrays run 1977 to 2024. Put ten years in front of whichever
# dim holds the years, so they run 1967 to 2024.
pad <- function(x, fill = NULL) {
  m <- which(dim(x) == n_obs)
  pre <- if(is.null(fill)) abind::asub(x, rep(1, n_pre), m, drop = FALSE)
         else array(fill, dim = replace(dim(x), m, n_pre))
  unname(abind::abind(pre, x, along = m))
}
```

## Model dimensions

Given that this is a single-region, single-sex, and single-season model,
the population, region, season, and sex subscripts are dropped
throughout.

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

## Recruitment and the stock-recruit penalty

Following the initialization of `input_list`, we can pass the created
object into `Setup_Mod_Rec` to parameterize recruitment dynamics. In
AMAK, the stock recruitment curve never generates recruitment, and only
enters the objective through the residual
$`\chi_{y} = \log R_{y} - \log \widehat{R}_{y}`$. This is specified with
`rec_model = "mean_rec"` and `sr_penalty = "bh"`, where recruitment is a
mean with annual deviations, and the Beverton-Holt curve is a penalty on
the residual rather than driving the dynamics.

``` r

inv_steepness <- function(s) qlogis((s - 0.2) / 0.8)

input_list <- Setup_Mod_Rec(
  input_list = input_list,
  rec_model = "mean_rec",
  rec_lag = 1,
  SR_ref_yr = 1,
  sr_penalty = "bh",
  sr_pen_sigma = dat$sigmaR / sqrt(1 + 1 / (2 * dat$nrecs_est)),
  sr_pen_yrs = dat$styr_rec_est:dat$endyr_rec_est,
  sr_R0_spec = "rinit",
  steepness_h = array(inv_steepness(dat$steepness), dim = c(1, 1)),
  h_spec = "fix",
  sigmaR_switch = 1,
  sigmaR_spec = "fix",
  ln_sigmaR = array(rep(log(dat$sigmaR), 2), dim = c(2, 1, 1)),
  InitDevs_spec = "fix",
  init_age_strc = 1,
  equil_init_age_strc = 2,
  ln_global_R0 = dat$mle$mean_log_rec,
  ln_rinit = dat$mle$log_Rzero,
  use_rinit = 1,
  t_spawn = dat$t_spawn,
  dont_est_recdev_last = 0,
  Use_rec_level_pen = 0
)
```

The `sr_R0_spec` argument specifies where the scale of the stock
recruitment curve comes from. Options include:

1.  `"shared"`, which uses `ln_global_R0` (mean recruitment),
2.  `"est"`, which estimates a separate parameter for the curve, and
3.  `"rinit"`, which uses `ln_rinit` (the recruitment used to build the
    initial age structure).

Given that `log_Rzero` in AMAK both builds the initial age structure and
sets the scale of the curve, `"rinit"` is used here. The `"shared"`
option would put the curve on mean recruitment, while `"est"` would add
a parameter that the assessment does not have.

Starting the model in 1967 rather than 1977 avoids issues with the
initial age structure. If the model started in 1977, the first year
would need to account for ten years of deviations (where the plus group
accumulates several deviations rather than one), and matching the
assessment’s numbers-at-age would come at the cost of the penalty on
these deviations. By starting where AMAK starts, those ten years are
model years with recruitment deviations, so the initial age structure is
left in equilibrium with no deviations (`InitDevs_spec = "fix"`). This
also provides the 1976 spawning biomass needed for the 1977 stock
recruitment residual in AMAK, so `sr_pen_yrs` covers the full assessment
window rather than dropping its first year.

Steepness is fixed at 0.8 and is kept on a logit scale bounded between
0.2 and 1, so the fixed value is supplied on the transformed scale. Note
that passing `h = 0.8` is read as a starting value rather than as
steepness, and leaves the default of 0.6.

`ln_sigmaR` is set to the assessment’s $`\sigma_{R}`$ (0.477) for both
values, which is used together with `Wt_Rec` (set in the weighting
section below) to reproduce the recruitment penalties in AMAK.

The recruitment penalty is centered on zero rather than on
$`-\sigma_{R}^{2}/2`$ with `bias_correct_pe = "none"` in
`Setup_Mod_Dim`, which also applies to the initial age deviations.
Alternatively, the bias ramp could be turned on with every breakpoint
past the last year, so that it is zero throughout, which gives the same
objective, although `bias_correct_pe` is used here since it is more
direct. Lastly, `dont_est_recdev_last = 0`, since AMAK estimates every
recruitment deviation and only restricts the years covered by its stock
recruitment penalty.

## Biological dynamics

Weight-at-age and maturity-at-age are constant over time in the
assessment, but are still extended back to $`y_{1}`$, since `SPoRC`
dimensions them by year. Natural mortality is fixed at 0.3.

``` r

input_list <- Setup_Mod_Biologicals(
  input_list = input_list,
  WAA = pad(dat$WAA),
  WAA_fish = pad(dat$WAA_fish),
  WAA_srv = pad(dat$WAA_srv),
  MatAA = pad(dat$MatAA),
  AgeingError = dat$AgeingError,
  fit_lengths = 0,
  M_spec = "fix",
  Fixed_natmort = pad(dat$Fixed_natmort),
  addtocomp = 1e-3,
  comp_const_obs = 1,
  addtosrvidx = 0,
  addtofishidx = 0
)
```

## Movement and tagging

Neither movement nor tagging data are used.

``` r

input_list <- Setup_Mod_Movement(input_list = input_list, use_fixed_movement = 1,
                                 Fixed_Movement = NULL, do_recruits_move = 0)

input_list <- Setup_Mod_Tagging(input_list = input_list, use_conv_fish_tagging = 0)
```

## Catch and fishing mortality

AMAK does not have a mean fishing mortality parameter, and estimates the
annual fishing mortality rate (`fmort`) directly. Thus, the mean of log
fishing mortality is fixed at zero (`ln_F_mean_spec = "fix"`), so that
the deviations are the log fishing mortality in each year.

``` r

input_list <- Setup_Mod_Catch_and_F(
  input_list = input_list,
  ObsCatch = pad(dat$ObsCatch, 0),
  UseCatch = pad(dat$UseCatch, 0),
  ln_F_mean_spec = "fix",
  Use_F_pen = 0,
  sigmaC_spec = "fix",
  ln_sigmaC = array(log(dat$sigmaC), dim = c(1, n_yrs, 1, 1))
)
```

Note that `ObsCatch = 0` with `UseCatch = 0` over the initialization
years sets fishing mortality to zero and removes the deviation from the
parameter vector, so that those years only have natural mortality. If
`NA` were used instead, the catch would be treated as missing, and
fishing mortality would still be estimated.

The fishing mortality penalty is turned off (`Use_F_pen = 0`), since
AMAK only penalizes fishing mortality at age toward 0.2, which is not
available in `SPoRC` (every fishing mortality penalty in `SPoRC` is a
normal density on the log deviations, without selectivity).

## Fishery compositions

There is no fishery index, so the index arrays are supplied but not
used.

``` r

input_list <- Setup_Mod_FishIdx_and_Comps(
  input_list = input_list,
  ObsFishIdx = array(NA_real_, dim = c(1, n_yrs, 1, 1)),
  ObsFishIdx_SE = array(NA_real_, dim = c(1, n_yrs, 1, 1)),
  UseFishIdx = array(0, dim = c(1, n_yrs, 1, 1)),
  ObsFishAgeComps = pad(dat$ObsFishAgeComps, 0),
  UseFishAgeComps = pad(dat$UseFishAgeComps, 0),
  ISS_FishAgeComps = pad(dat$ISS_FishAgeComps, 0),
  ObsFishLenComps = array(NA_real_, dim = c(1, n_yrs, 1, length(input_list$data$lens), 1, 1)),
  UseFishLenComps = array(0, dim = c(1, n_yrs, 1, 1)),
  ISS_FishLenComps = array(0, dim = c(1, n_yrs, 1, 1, 1)),
  fish_idx_type = c("biom"),
  FishIdx_LikeType = c("lognormal"),
  FishAgeComps_LikeType = c("Multinomial"),
  FishLenComps_LikeType = c("none"),
  FishAgeComps_Type = c("agg_Year_1-terminal_Fleet_1"),
  FishLenComps_Type = c("none_Year_1-terminal_Fleet_1")
)
```

Note that `FishIdx_LikeType` does not have a `"none"` option, so a
placeholder value is used, and `UseFishIdx = 0` keeps the index out of
the objective. Additionally, `comp_const_obs = 1` (set in
`Setup_Mod_Biologicals` above) adds the composition constant
(`addtocomp`) to both the observed and expected compositions, following
the multinomial in AMAK.

## Survey index and compositions

The survey is a biomass index that occurs at
$`t^{\text{srv}} = 6.5/12`$.

``` r

input_list <- Setup_Mod_SrvIdx_and_Comps(
  input_list = input_list,
  ObsSrvIdx = pad(dat$ObsSrvIdx, NA_real_),
  ObsSrvIdx_SE = pad(dat$ObsSrvIdx_SE, NA_real_),
  UseSrvIdx = pad(dat$UseSrvIdx, 0),
  ObsSrvAgeComps = pad(dat$ObsSrvAgeComps, 0),
  UseSrvAgeComps = pad(dat$UseSrvAgeComps, 0),
  ISS_SrvAgeComps = pad(dat$ISS_SrvAgeComps, 0),
  ObsSrvLenComps = array(NA_real_, dim = c(1, n_yrs, 1, length(input_list$data$lens), 1, 1)),
  UseSrvLenComps = array(0, dim = c(1, n_yrs, 1, 1)),
  ISS_SrvLenComps = array(0, dim = c(1, n_yrs, 1, 1, 1)),
  srv_idx_type = c("biom"),
  SrvIdx_LikeType = c("lognormal"),
  SrvAgeComps_LikeType = c("Multinomial"),
  SrvLenComps_LikeType = c("none"),
  SrvAgeComps_Type = c("agg_Year_1-terminal_Fleet_1"),
  SrvLenComps_Type = c("none_Year_1-terminal_Fleet_1"),
  t_srv = array(dat$t_srv, dim = c(1, 1, 1))
)
```

## Fishery selectivity and catchability

Fishery selectivity is non-parametric on the log scale, which is
exponentiated and scaled so that it averages 1 across all ages (the
default) in each year. The oldest estimated coefficient is kept flat to
the plus group before scaling, which is a bin grouping rather than a
separate parameter.

The assessment lists 46 years where selectivity changes, and the first
model year is added to these, so there are 47 blocks, where the terminal
year shares the block before it. The initialization years use the first
block, which does not affect the population dynamics since fishing
mortality is zero in those years.

``` r

bin_groups <- function(nsel) c(as.list(seq_len(nsel - 1)), list(nsel:n_ages))

blk <- c(paste0("Block_1_Year_1-", n_pre + 1, "_Fleet_1"),
         paste0("Block_", 2:(dat$n_blk_fsh - 1), "_Year_", (n_pre + 2):(n_yrs - 2), "-",
                (n_pre + 2):(n_yrs - 2), "_Fleet_1"),
         paste0("Block_", dat$n_blk_fsh, "_Year_", n_yrs - 1, "-terminal_Fleet_1"))

input_list <- Setup_Mod_Fishsel_and_Q(
  input_list = input_list,
  cont_tv_fish_sel = c("none_Fleet_1"),
  fish_sel_blocks = blk,
  fish_sel_model = c("nonparlog_Fleet_1"),
  fish_sel_nonpar_est_bins = list(rep(list(bin_groups(dat$nselages_fsh)), dat$n_blk_fsh)),
  fish_fixed_sel_pars_spec = c("est_all"),
  fish_q_blocks = c("none_Fleet_1"),
  fish_q_spec = c("fix"),
  use_fixed_fish_sel = 0,
  Use_fish_selex_penalty = 1,
  fish_selex_penalty = dat$fish_selex_penalty
)
```

## Survey selectivity and catchability

Survey selectivity is set up in a similar way, but is scaled over ages 4
to 10 (the ages catchability is defined for), rather than over every
age.

``` r

input_list <- Setup_Mod_Srvsel_and_Q(
  input_list = input_list,
  cont_tv_srv_sel = c("none_Fleet_1"),
  srv_sel_blocks = c("none_Fleet_1"),
  srv_sel_model = c("nonparlog_Fleet_1"),
  srv_sel_nonpar_est_bins = list(list(bin_groups(dat$nselages_srv))),
  srv_sel_norm_bins = list(dat$q_age_min:dat$q_age_max),
  srv_fixed_sel_pars_spec = c("est_all"),
  srv_q_blocks = c("none_Fleet_1"),
  srv_q_spec = c("est_all"),
  srv_q_type = c("est"),
  use_fixed_srv_sel = 0,
  Use_srv_selex_penalty = 1,
  srv_selex_penalty = dat$srv_selex_penalty,
  Use_srv_q_prior = 1,
  srv_q_prior = dat$srv_q_prior,
  t_srv = array(dat$t_srv, dim = c(1, 1, 1))
)
```

## Weighting

Note that the selectivity smoothness penalty weights are set here rather
than in the selectivity functions, where they would be read as starting
values and every smoothness penalty would be zero. Three penalties are
applied to the selectivity surface, so they can be used with any
selectivity form. Over bins $`b`$ and years $`y`$, where
$`\ell_{y,b} = \log \text{Sel}_{y,b}`$, these are:

``` math
\text{curvature}\quad w^{\text{curve}}_{y}\sum_{b}\big(\ell_{y,b+1} - 2\ell_{y,b} + \ell_{y,b-1}\big)^{2}
```

``` math
\text{year difference}\quad w^{\Delta}_{y}\sum_{b}\big(\ell_{y,b} - \ell_{y-1,b}\big)^{2}
```

``` math
\text{dome}\quad w^{\text{dome}}_{y}\sum_{b}\max\big(\ell_{y,b} - \ell_{y,b+1},\,0\big)^{2}
```

`fish_sel_pen_wts` and `srv_sel_pen_wts` expect a named list for each
fleet, or a single named list that is applied to every fleet. The six
penalty names are `smooth_bin_curve`, `smooth_bin_diff`,
`smooth_yr_diff`, `smooth_yr_curve`, `smooth_dome`, and
`smooth_mean_center`, where any penalty not supplied is set to zero.
Each is either a single value used in every year, or a vector with one
value for each model year. Additional settings include:

1.  `bin_range`, a vector of length two giving the first and last bin
    the penalties are applied over (all bins by default),
2.  `normalize`, which divides a penalty by the number of bins or years
    in its sum, so that the weight represents a mean rather than a total
    (`TRUE` by default), and
3.  `yr_diff_ref`, a reference value that the first penalized year of
    the random walk is penalized against.

Here, `bin_range` is ages 4 to 10 and `normalize` is `FALSE`, since AMAK
sums the penalties rather than averaging them. If left at the default,
the curvature weight would be divided by the seven bins and the year
difference by the 58 years, while the dome penalty is not normalized in
either case.

Every penalty used here is a vector by year, which allows a penalty to
only apply in the years where a block changes. Penalties are set to zero
in the years before $`y_{0}`$, since the first block would otherwise be
penalized for its curvature and dome eleven times. The year difference
penalty is also set to zero in $`y_{0}`$ to match AMAK, where the random
walk starts in $`y_{0}`$ (although this penalty would be zero
regardless, since $`y_{0}`$ and $`y_{0}-1`$ share the first block and so
share coefficients).

``` r

fw <- dat$fish_sel_pen_wts
for(term_name in c("smooth_bin_curve", "smooth_yr_diff", "smooth_dome")) {
  fw[[1]][[term_name]] <- c(rep(0, n_pre), dat$fish_sel_pen_wts[[1]][[term_name]])
} # end term_name loop
fw[[1]]$smooth_yr_diff[n_pre + 1] <- 0

sw <- dat$srv_sel_pen_wts
for(term_name in c("smooth_bin_curve", "smooth_yr_diff", "smooth_dome")) {
  if(length(sw[[1]][[term_name]]) == n_obs) sw[[1]][[term_name]] <- c(rep(0, n_pre), dat$srv_sel_pen_wts[[1]][[term_name]])
} # end term_name loop
```

Recruitment deviations in `SPoRC` are penalized by
$`w_{y}\,\varepsilon_{y}^{2}/(2\sigma^{2})`$, where $`w_{y}`$ is
`Wt_Rec` in that year and $`\sigma`$ is `ln_sigmaR` exponentiated. AMAK
penalizes $`\varepsilon_{y}^{2}`$ in every year as a sum of squares with
no $`\sigma`$, and then adds $`0.5/\sigma_{R}^{2}`$ over the first and
last part of the time series. With $`\sigma = \sigma_{R}`$, $`w_{y}`$ is
set to cancel out the $`1/(2\sigma_{R}^{2})`$:

``` math
w_{y}\frac{\varepsilon_{y}^{2}}{2\sigma_{R}^{2}} = \varepsilon_{y}^{2}
\;\Longrightarrow\; w_{y} = 2\sigma_{R}^{2} = 0.455
```

``` math
w_{y}\frac{\varepsilon_{y}^{2}}{2\sigma_{R}^{2}}
 = \Big(1+\tfrac{0.5}{\sigma_{R}^{2}}\Big)\varepsilon_{y}^{2}
\;\Longrightarrow\; w_{y} = 2\sigma_{R}^{2}+1 = 1.455
```

Note that $`\sigma_{R}^{2}`$ cancels out in the second case, so the
added weight is always 1, regardless of $`\sigma_{R}`$.

``` r

tail_yrs <- c(dat$styr_rec:dat$styr_rec_est, dat$endyr_rec_est:max(yrs))
Wt_Rec <- array(2 * dat$sigmaR^2, dim = c(1, 1, n_yrs))
Wt_Rec[1, 1, which(yrs %in% tail_yrs)] <- 2 * dat$sigmaR^2 + 1

input_list <- Setup_Mod_Weighting(
  input_list = input_list,
  Wt_Catch = 1, Wt_FishIdx = 1, Wt_SrvIdx = 1,
  Wt_Rec = Wt_Rec, Wt_Init_Rec = 1, Wt_F = 1, Wt_Tagging = 0,
  Wt_FishAgeComps = array(1, dim = c(1, n_yrs, 1, 1, 1)),
  Wt_FishLenComps = array(1, dim = c(1, n_yrs, 1, 1, 1)),
  Wt_SrvAgeComps = array(1, dim = c(1, n_yrs, 1, 1, 1)),
  Wt_SrvLenComps = array(1, dim = c(1, n_yrs, 1, 1, 1)),
  fish_sel_pen_wts = fw,
  srv_sel_pen_wts = sw
)

data <- input_list$data
parameters <- input_list$par
mapping <- input_list$map
```

## Starting at the AMAK estimate

Before optimizing, every parameter is set to the assessment’s maximum
likelihood estimates, and the objective is evaluated at these values.

``` r

parameters$ln_F_devs[1, n_pre + seq_len(n_obs), 1, 1] <- log(dat$mle$fmort)
for(b in seq_len(dat$n_blk_fsh)) {
  parameters$fish_fixed_sel_pars[1, , b, 1, 1] <-
    c(dat$mle$log_selcoffs_fsh[b, ], dat$mle$log_selcoffs_fsh[b, dat$nselages_fsh])
} # end b loop
parameters$srv_fixed_sel_pars[1, , 1, 1, 1] <-
  c(dat$mle$log_selcoffs_ind, dat$mle$log_selcoffs_ind[dat$nselages_srv])
parameters$ln_RecDevs[1, 1, ] <- dat$amak$rec_dev[as.character(yrs)]

# Catchability absorbs the selectivity standardization, so it is added to the
# current value rather than set to the assessment's.
pass1 <- fit_model(data, parameters, mapping, do_optim = FALSE, silent = TRUE)
parameters$ln_srv_q[1, 1, 1] <- parameters$ln_srv_q[1, 1, 1] +
  log(mean(dat$amak$pred_ind / pass1$rep$PredSrvIdx[1, 1, i_srv, 1, 1]))

seed <- fit_model(data, parameters, mapping, do_optim = FALSE, silent = TRUE)
```

The percent differences between the two models before optimizing are as
follows:

    numbers at age                   9.5e-14 %
    fishing mortality at age         7.1e-14 %
    catch at age                     1.3e-13 %
    spawning biomass                 5.6e-14 %
    recruitment                      5.8e-14 %
    predicted catch                  4.1e-14 %
    predicted survey index           3.8e-14 %
    fishery selectivity              4.7e-14 %
    survey selectivity               4.8e-14 %
    recruitment deviations           0

`SPoRC` computes each likelihood component as a full density, while AMAK
drops the normalizing constants, so the constants that AMAK omits are
subtracted from the `SPoRC` likelihoods for the comparison:

| Component | `SPoRC` less constants | AMAK | Difference |
|----|----|----|----|
| Catch | 0.0618957043 | 0.0618957040 | $`2.5\times10^{-10}`$ |
| Fishery age compositions | 147.5587066215 | 147.5587066215 | $`2.0\times10^{-12}`$ |
| Survey index | 12.4723703086 | 12.4723703086 | $`3.6\times10^{-15}`$ |
| Survey age compositions | 30.9399388260 | 29.6027421985 | $`+1.337`$ |
| Selectivity penalties | 111.2203965047 | 111.2203965047 | $`7.1\times10^{-14}`$ |
| Catchability prior | 3.9508772733 | 3.9508772733 | $`8.9\times10^{-16}`$ |

## Fitting and comparison

We are finally done with the setup! The model is then fit with three
Newton steps.

``` r

est <- fit_model(data, parameters, mapping, do_optim = TRUE, newton_loops = 3, silent = TRUE)
est$sdrep <- RTMB::sdreport(est, hessian.fixed = est$he())
```

The model has 589 parameters, which matches the number of parameters in
AMAK. The objective decreases from 265.046 at the assessment’s estimates
to 265.034.

|                  | Median | Maximum |
|------------------|--------|---------|
| Spawning biomass | 0.67 % | 0.84 %  |
| Recruitment      | 0.41 % | 0.61 %  |

![](figures/ab_bsai_atka_ts_comparison.png)![](figures/ab_bsai_atka_sel_comparison.png)

## Why the two differ

The population dynamics and observation model agree to $`10^{-13}`$
percent, and five of the six likelihood components agree to
$`10^{-12}`$. The remaining difference comes from how the compositions
are computed in AMAK. AMAK renormalizes the expected fishery
compositions after applying ageing error, but does not renormalize the
expected survey compositions. Given that the rows of the ageing error
matrix sum to between 0.972 and 1.013, the expected survey compositions
do not sum to 1. This is the $`+1.337`$ difference in the table above,
and is an inconsistency between the two fleets in AMAK rather than a
modeling choice, so `SPoRC` does not reproduce it.
