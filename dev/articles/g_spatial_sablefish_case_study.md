# Case Study: Alaska Sablefish (Spatial)

## Overview

In this vignette, we will demonstrate how a spatial stock assessment
model might be set up for Alaska sablefish. Unlike the [single region
case
study](https://chengmatt.github.io/SPoRC/dev/articles/e_single_region_sablefish_case_study.md),
which follows an existing assessment, this model is only a
demonstration, so we focus on the equations that only appear in a
spatial model ($`n_{r} > 1`$) and on the resulting regional
trajectories. The model has 5 regions: the Bering Sea (BS), Aleutian
Islands (AI), and Western, Central, and Eastern Gulf of Alaska (WGOA,
CGOA, and EGOA):

| Dimension      | Value                                                |
|----------------|------------------------------------------------------|
| Regions        | 5 (BS, AI, WGOA, CGOA, EGOA)                         |
| Years          | 1960–2021                                            |
| Ages           | 2–31 (30 age classes)                                |
| Sexes          | 2 (female, male)                                     |
| Fishery fleets | 2 (fixed gear, trawl), operating in all regions      |
| Survey fleets  | 2 (domestic longline, cooperative Japanese longline) |
| Tagging        | Longline survey releases, fixed-gear recoveries      |

Compared to the panmictic model, this model differs in three ways: 1)
fish move between regions, 2) recruitment is apportioned among regions
from a single global parameter, and 3) tag releases and recoveries are
used to inform movement rates, which the age and length compositions
alone cannot. The domestic longline survey operates annually in the Gulf
of Alaska, and biennially in the BS and AI regions. Let us first load in
the necessary packages and data files (`mlt_rg_sable_data`).

``` r

library(SPoRC)
library(RTMB)
library(ggplot2)
library(dplyr)
data(mlt_rg_sable_data)

dat <- mlt_rg_sable_data
n_yrs <- length(dat$years)
n_ages <- length(dat$ages)
n_regions <- dat$n_regions
```

## Model dimensions

``` r

input_list <- Setup_Mod_Dim(
  years = seq_along(dat$years),
  ages = seq_along(dat$ages),
  lens = dat$lens,
  n_regions = dat$n_regions,
  n_sexes = dat$n_sexes,
  n_fish_fleets = dat$n_fish_fleets,
  n_srv_fleets = dat$n_srv_fleets,
  n_pop = dat$n_pop,
  verbose = TRUE
)
```

## Spatial population dynamics

In a spatial model, numbers-at-age are projected forward in each season
by combining movement and survival. In this case, there is a single
season and movement occurs before mortality (`move_timing = 0`, the
default), so that:

``` math
\mathbf{\Phi}_{y,\tau,a,s} = \mathbf{M}_{y,\tau,a,s}\,\text{diag}\left(\exp\left(-\mathbf{Z}_{y,\tau,a,s}\right)\right)
```

and the population is projected forward as:

``` math
\left(\mathbf{N}_{y+1,a+1,s}\right)^{\!\top} = \left(\mathbf{N}_{y,a,s}\right)^{\!\top}\mathbf{\Phi}_{y,\tau,a,s}
```

where $`\mathbf{N}_{y,a,s}`$ is a vector of numbers-at-age across
regions (of length $`n_{r}`$), and $`\mathbf{M}`$ is the movement
matrix, where each row sums to 1. Given that movement occurs before
mortality, fish are caught in the region they move to rather than the
region they started in, and the Baranov catch equation in each region is
applied to the numbers after movement. Total mortality is
region-specific, since fishing mortality is estimated separately in each
region:

``` math
Z_{r,y,\tau,a,s} = M^{\text{nat}}_{r,y,a,s} + \sum_{f} \text{Sel}^{\text{Fsh}}_{y,a,s,f}\,F_{r,y,\tau,f}
```

Thus, the order of movement and mortality matters and must be specified.
If $`\mathbf{Z}`$ is constant across regions, the three `move_timing`
options give the same result.

## Recruitment and regional apportionment

Following the initialization of `input_list`, we can pass the created
object into `Setup_Mod_Rec` to parameterize recruitment dynamics. In the
case of the spatial model for Alaska sablefish, no stock recruitment
relationship is assumed, and mean recruitment is a single global
parameter, which is apportioned among regions:

``` math
N_{r,y,a=1,s} = \mu^{\text{Rec}}\,\zeta_{r}\exp\left(\epsilon^{\text{Rec}}_{r,y} - \dfrac{\sigma^{2}_{\text{Rec},y}}{2}b_{y}\right)\psi_{s}
```

where the apportionment vector $`\boldsymbol{\zeta}`$ is estimated with
a multinomial logit (so that it sums to 1), with the first region as the
reference:

``` math
\zeta_{r} = \dfrac{\exp\left(\varsigma_{r}\right)}{\sum_{k}\exp\left(\varsigma_{k}\right)},\qquad \varsigma_{1} \equiv 0
```

Apportionment parameters are weakly identified, because regional
recruitment, regional fishing mortality, and movement can trade off
against one another to produce nearly the same regional abundances.
Thus, a Dirichlet prior is used to regularize them:

``` math
P\left(\boldsymbol{\zeta}\right) = \dfrac{\Gamma\left(\sum_{r}\alpha_{r}\right)}{\prod_{r}\Gamma\left(\alpha_{r}\right)}\prod_{r=1}^{n_{r}}\zeta_{r}^{\alpha_{r}-1}
```

where $`\alpha_{r} = 3`$ in every region. Note that a symmetric
$`\boldsymbol{\alpha}`$ with $`\alpha > 1`$ has its mode at $`1/n_{r}`$,
so this prior is centered on equal recruitment across regions and is
informative rather than vague. The concentration
$`\kappa = \sum_{r}\alpha_{r} - n_{r} = 10`$ acts as the number of prior
pseudo-observations, which can be adjusted if the prior conflicts with
the data. Setting $`\boldsymbol{\alpha} = \mathbf{1}`$ would instead
give a uniform prior, which contributes nothing to the objective.

Initial age deviations are shared across regions
(`InitDevs_spec = "est_shared_r"`), while recruitment deviations are
region-specific, since there are no data before the first model year to
separate a regional difference in the initial age structure from a
regional difference in early recruitment (and estimating both freely
leaves the initial conditions poorly determined).

``` r

input_list <- Setup_Mod_Rec(
  input_list = input_list,
  rec_model = "mean_rec",
  do_rec_bias_ramp = 0,
  sigmaR_switch = 16,
  dont_est_recdev_last = 1,
  sigmaR_spec = "fix",
  # initial deviations shared across regions; recruitment deviations are not
  InitDevs_spec = "est_shared_r",
  ln_sigmaR = array(log(c(0.4, 1.2)), dim = c(2, input_list$data$n_pop, input_list$data$n_regions)),
  ln_global_R0 = log(20),
  # Dirichlet prior on the apportionment vector; alpha = 3 everywhere puts the
  # mode at equal recruitment with a concentration of 10 pseudo-observations
  use_rec_region_prop_prior = 1,
  rec_region_prop_prior = data.frame(pop = 1, alpha = I(list(rep(3, input_list$data$n_regions)))),
  rec_region_prop_pars = array(c(0.2, 0.2, 0.2, 0.2), dim = c(input_list$data$n_pop, input_list$data$n_regions - 1))
)
```

## Biological dynamics

Passing on the updated `input_list`, we can then parameterize the
biological dynamics of the model. Given that spatial models are heavily
parameterized and natural mortality is poorly estimated when movement is
also estimated (since both remove fish from a region), natural mortality
is fixed (`M_spec = "fix"`) at a single value for both sexes.

``` r

input_list <- Setup_Mod_Biologicals(
  input_list = input_list,
  WAA = dat$WAA,
  MatAA = dat$MatAA,
  AgeingError = dat$AgeingError,
  fit_lengths = 1,
  SizeAgeTrans = dat$SizeAgeTrans,
  M_spec = "fix",
  Fixed_natmort = array(0.104884, dim = c(dat$n_pop, dat$n_regions, n_yrs, n_ages, dat$n_sexes))
)
```

## Movement

Movement is estimated as a discrete-time Markov process, where the
fraction of fish moving from region $`r`$ to region $`k`$ is estimated
on a multinomial logit scale, so that each row of $`\mathbf{M}`$ is
non-negative and sums to 1:

``` math
M_{r,k,y,\tau,a,s} = \dfrac{\exp\left(\omega_{r,k,y,\tau,a,s}\right)}{\sum_{j}\exp\left(\omega_{r,j,y,\tau,a,s}\right)},\qquad \omega_{r,k=1,y,\tau,a,s} \equiv 0
```

This gives $`n_{r}\times(n_{r}-1)`$ parameters for every combination of
year, season, age, and sex (20 parameters with five regions), so
blocking is generally needed. In this case, 3 age blocks are estimated,
where each element of the list supplied to `Movement_ageblk_spec` gives
the ages in a block:

``` math
\text{age blocks} = \left\{1\text{--}6,\ 7\text{--}15,\ 16\text{--}30\right\}
```

which gives 60 movement parameters in total. The blocks separate
juveniles, maturing fish, and adults, given that sablefish disperse
eastward as juveniles and become more resident with age. Movement is
constant across years and sexes (`Movement_yearblk_spec` and
`Movement_sexblk_spec` are set at `"constant"`), and recruits are not
allowed to move (`do_recruits_move = 0`), given that recruitment
apportionment and first-year movement are severely confounded (both
determine where age-1 fish are found).

A Dirichlet prior is placed on each row of the movement matrix
(`Use_Movement_Prior = 1`):

``` math
P\left(\mathbf{M}_{r,\cdot}\right) = \dfrac{\Gamma\left(\sum_{k}c_{r,k}\right)}{\prod_{k}\Gamma\left(c_{r,k}\right)}\prod_{k=1}^{n_{r}}M_{r,k}^{c_{r,k}-1}
```

where $`c_{r,k} = 3`$ for all regions. Similar to the recruitment
apportionment prior, a symmetric $`c > 1`$ is centered on equal movement
to every region, which is a strong assumption for a stock that is mostly
resident. Here, the prior is used to keep estimates away from the
extremes (i.e., away from 0s and 1s), where the multinomial logit
becomes numerically difficult. If users wish to center the prior on a
particular movement vector at a chosen strength,
$`c_{k} = 1 + \kappa\,\text{mode}_{k}`$ can be used instead. The prior
is expanded over every combination of origin region, age (one
representative age per age block), and sex, and the $`\alpha`$ list is
wrapped in [`I()`](https://rdrr.io/r/base/AsIs.html) so that
`expand.grid` does not split it across rows.

``` r

Movement_prior <- expand.grid(
  pop = 1,
  region_from = 1:5,
  year = 1,       # single block, so the first year stands for all
  seas = 1,
  age = c(6, 7, 16),  # one representative age per age block
  sex = 1,
  alpha = I(list(rep(3, 5)))
)

input_list <- Setup_Mod_Movement(
  input_list = input_list,
  # ages 1-6, 7-15, 16-30
  Movement_ageblk_spec = list(c(1:6), c(7:15), c(16:30)),
  Movement_yearblk_spec = "constant",
  Movement_sexblk_spec = "constant",
  # recruits moving is confounded with recruitment apportionment
  do_recruits_move = 0,
  use_fixed_movement = 0,
  Use_Movement_Prior = 1,
  Movement_prior = Movement_prior
)
```

## Tagging

Specification of tagging dynamics can be a bit cumbersome given the
myriad of options available. Here, tag cohorts are indexed by the
combination of release region, release year, and release season, and
follow a Brownie attrition framework. Immediately after release, a
cohort is reduced by initial tagging mortality:

``` math
T^{k}_{r,y,\tau,a,s} \leftarrow T^{k}_{r,y,\tau,a,s}\exp\left(-\eta^{\text{mort}}\right)
```

and is then projected forward in the same way as the population, but
with a tag-specific total mortality:

``` math
Z^{\text{Tag}}_{r,y,\tau,a,s} = \omega^{k}_{\tau}\left(\kappa + M^{\text{nat}}_{r,y,a,s} + \sum_{f \in \mathcal{F}^{\text{Tag}}}\text{Sel}^{\text{Fsh}}_{y,a,s,f}F_{r,y,\tau,f}\right)
```

Three terms here do not appear in the population’s $`Z`$, which include:

1.  $`\kappa`$, the chronic tag shedding rate,
2.  $`\omega^{k}_{\tau}`$, the fraction of the season the cohort was at
    liberty, which equals $`t^{\text{tag}}`$ in the release season and 1
    thereafter. This is applied to every mortality component rather than
    the total, so that $`F/Z^{\text{Tag}}`$ remains a fraction of
    deaths, and
3.  $`\mathcal{F}^{\text{Tag}}`$, the fleets that report tags (here,
    only the fixed-gear fleet). This keeps the trawl fleet from
    influencing reporting rates and movement through data it does not
    contribute to.

Recaptures follow a modified Baranov equation with a fleet-specific
reporting rate $`\beta`$:

``` math
\text{Recap}^{k}_{r,y,\tau,a,s,f} = \beta_{r,y,f}\dfrac{\text{Sel}^{\text{Fsh}}_{y,a,s,f}F_{r,y,\tau,f}}{Z^{\text{Tag}}_{r,y,\tau,a,s}}T^{k}_{r,y,\tau,a,s}\left[1 - \exp\left(-Z^{\text{Tag}}_{r,y,\tau,a,s}\right)\right]
```

Tag data are fit with a release-conditioned multinomial likelihood,
where both recaptured and non-recaptured fish are fit. Proportions are
relative to the number released in the cohort:

``` math
\text{PRecap}^{k}_{r,y,\tau,a,s,f} = \dfrac{\text{Recap}^{k}_{r,y,\tau,a,s,f}}{\text{InitTag}^{k}},\qquad \text{PNonRecap}^{k} = 1 - \sum \text{PRecap}^{k}
```

and the two are combined into a single vector before the multinomial
likelihood is evaluated. Including the non-recaptured fish allows the
tag data to inform total mortality, rather than only the relative
distribution of recoveries across regions. Several other settings are
specified, which include:

1.  A maximum tag liberty of 15 years, after which tag cohorts are no
    longer tracked. Given that tag cohorts are release events rather
    than release groups, this cutoff is the main driver of how long it
    takes to build the model,
2.  A tag mixing period of 2 years, which indicates to the model to not
    fit tag recapture data until the year after release, given that
    tagged individuals have not fully mixed (and would otherwise suggest
    extreme residency),
3.  A time at tagging of 0.5 ($`t^{\text{tag}} = 0.5`$), which indicates
    that tagging happens midway through the year, and movement does not
    occur in the tag release year,
4.  Initial tagging mortality and chronic tag shedding are fixed, since
    both are confounded with natural mortality, which is also fixed, and
5.  Tag reporting rates are shared across regions and estimated in two
    time blocks, with a symmetric beta prior ($`\sigma = 5`$) that
    penalizes the extremes of $`[0,1]`$ without assuming a central
    value.

``` r

tag_prior <- data.frame(
  region = 1,
  block = c(1, 2),
  fleet = 1,
  mu = NA,   # symmetric beta needs no mean
  sd = 5,    # larger values penalize the 0/1 extremes more
  type = 0
)

input_list <- Setup_Mod_Tagging(
  input_list = input_list,
  use_conv_fish_tagging = c(1, 0),   # fixed gear reports tags; trawl does not
  conv_tag_max_liberty = 15,

  conv_tag_release_indicator = dat$conv_tag_release_indicator,
  conv_tagged_fish = dat$conv_tagged_fish,
  obs_conv_tag_fish_recap = dat$obs_conv_tag_fish_recap,

  conv_fish_tag_like = "Multinomial_Release",
  conv_tag_mixing_period = 2,        # don't fit until release year + 1
  conv_tag_t_tagging = 0.5,
  use_conv_tag_fishrep_prior = 1,
  conv_tag_fishrep_prior = tag_prior,
  conv_tag_age_pool = as.list(1:30),
  conv_tag_sex_pool = list(c(1:2)),
  # confounded with natural mortality, which is itself fixed
  init_conv_tag_mort_spec = "fix",
  conv_tag_shed_spec = "fix",
  conv_tagrep_spec = "est_shared_r_f",
  conv_tag_fish_reporting_blocks = c(
    apply(expand.grid(1:input_list$data$n_regions, 1:input_list$data$n_fish_fleets), 1, function(x)
      paste0("Block_1_Year_1-35_Region_", x[1], "_Fleet_", x[2])),
    apply(expand.grid(1:input_list$data$n_regions, 1:input_list$data$n_fish_fleets), 1, function(x)
      paste0("Block_2_Year_36-terminal_Region_", x[1], "_Fleet_", x[2]))
  ),
  conv_fish_tag_attr = 'p_a_s',
  ln_init_conv_tag_mort = log(0.1),
  ln_conv_tag_shed = log(0.02),
  ln_conv_fish_tag_theta = log(0.5),
  conv_tag_fish_reporting_pars = array(log(0.2 / (1 - 0.2)),
                                       dim = c(input_list$data$n_regions, 2, input_list$data$n_fish_fleets))
)
```

## Catch and fishing mortality

Fishing mortality is estimated separately in each region, which makes
$`\mathbf{Z}`$ region-specific (and the order of movement and mortality
matters). Catch is fit with a lognormal likelihood and a small fixed
standard deviation, so that observed catch is fit closely and the
parameters are informed by the other data.

``` r

input_list <- Setup_Mod_Catch_and_F(
  input_list = input_list,
  ObsCatch = dat$ObsCatch,
  UseCatch = dat$UseCatch,
  Use_F_pen = 1,
  sigmaC_spec = 'fix',
  ln_sigmaC = array(log(0.05), dim = c(input_list$data$n_regions, n_yrs,
                                       input_list$data$n_seas,
                                       input_list$data$n_fish_fleets))
)

# ln_F_mean cannot be passed through ... because R partially matches the name to
# the ln_F_mean_spec formal, so the starting value is assigned post-hoc.
input_list$par$ln_F_mean[] <- -2
```

## Indices and compositions

Model options available are similar to those described in the [single
region case
study](https://chengmatt.github.io/SPoRC/dev/articles/e_single_region_sablefish_case_study.md).
In the case of fishery indices, `fish_idx_type` is specified at `none`
given that these are not used. Compositions are specified as
`spltRjntS`, which indicates that compositions sum to 1 jointly across
sexes, split by a given region:

``` math
\sum_{a}\sum_{s} p_{r,y,a,s} = 1 \quad \text{for each region } r
```

Thus, these data inform the sex ratio within a region, but not the
relative abundance between regions, which is left to the indices and the
tagging data. If compositions were normalized across regions instead,
they would also inform regional apportionment, which the tag data are
used to inform.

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
  fish_idx_type = c("none", "none"),
  FishAgeComps_LikeType = c("Multinomial", "none"),
  FishLenComps_LikeType = c("Multinomial", "Multinomial"),
  # split by region, joint across sexes
  FishAgeComps_Type = c("spltRjntS_Year_1-terminal_Fleet_1",
                        "none_Year_1-terminal_Fleet_2"),
  FishLenComps_Type = c("spltRjntS_Year_1-terminal_Fleet_1",
                        "spltRjntS_Year_1-terminal_Fleet_2")
)
```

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
  srv_idx_type = c("abd", "abd"),
  SrvAgeComps_LikeType = c("Multinomial", "Multinomial"),
  SrvLenComps_LikeType = c("none", "none"),
  SrvAgeComps_Type = c("spltRjntS_Year_1-terminal_Fleet_1",
                       "spltRjntS_Year_1-terminal_Fleet_2"),
  SrvLenComps_Type = c("none_Year_1-terminal_Fleet_1",
                       "none_Year_1-terminal_Fleet_2"),
  t_srv = array(0.5, dim = c(input_list$data$n_regions,
                             input_list$data$n_seas,
                             input_list$data$n_srv_fleets))
)
```

## Selectivity and catchability

In the spatial sablefish application, all fishery and survey selectivity
and catchability processes are assumed to be the same across regions
(`est_shared_r`). Thus, regional differences in the compositions are
attributed to differences in the underlying age structure (from movement
and recruitment apportionment), rather than to regional differences in
gear, since allowing both would leave them confounded. Similar to the
single region case, the fixed-gear fleet is logistic and the trawl fleet
is dome-shaped (`gamma`), but with a single time block rather than
three. Both survey fleets are logistic.

Lognormal priors are placed on the selectivity parameters to keep them
within a plausible range. Note that the prior rows must match the
parameter mapping, since a prior placed on a parameter that is not
estimated adds a constant to the objective and does nothing else. Thus,
the `filter` calls below remove rows for parameters that are shared
rather than estimated.

``` r

sex_par <- expand.grid(sex = 1:2, par = 1:2)
fleet_blocks <- data.frame(fleet = c(1, 2), block = 1)

# Rows must match the mapping below: drop priors for parameters that are shared
# rather than estimated. par 1 = a50 / bmax, par 2 = delta / gamma.
fish_selex_structure <- merge(fleet_blocks, sex_par) %>%
  dplyr::filter(!(fleet == 1 & block == 1 & sex == 2 & par == 2)) %>%
  dplyr::filter(!(fleet == 2 & block == 1 & sex == 2 & par == 1))

fish_selex_prior <- cbind(region = 1, fish_selex_structure, mu = 2, sd = 3)

input_list <- Setup_Mod_Fishsel_and_Q(
  input_list = input_list,
  cont_tv_fish_sel = c("none_Fleet_1", "none_Fleet_2"),
  fish_sel_blocks = c("none_Fleet_1", "none_Fleet_2"),
  fish_sel_model = c("logist1_Fleet_1", "gamma_Fleet_2"),
  fish_q_blocks = c("none_Fleet_1", "none_Fleet_2"),
  # spatially-invariant selectivity
  fish_fixed_sel_pars = c("est_shared_r", "est_shared_r"),
  fish_q_spec = c("fix", "fix"),
  Use_fish_selex_prior = 1,
  fish_selex_prior = fish_selex_prior
)

map_fish_fixed <- array(input_list$map$fish_fixed_sel_pars, dim = dim(input_list$par$fish_fixed_sel_pars))
map_fish_fixed[,2,1,2,1] <- map_fish_fixed[,2,1,1,1] # share fixed-gear delta across sexes
map_fish_fixed[,1,1,2,2] <- map_fish_fixed[,1,1,1,2] # share trawl bmax across sexes
input_list$map$fish_fixed_sel_pars <- factor(map_fish_fixed)
```

``` r

sex_par <- expand.grid(sex = 1:2, par = 1:2)
fleet_blocks <- data.frame(fleet = c(1, 2), block = c(1, 1))

srv_selex_prior <- cbind(region = 1, merge(fleet_blocks, sex_par), mu = 1, sd = 5) %>%
  dplyr::filter(!(fleet == 2 & par == 2 & sex == 2)) %>%
  dplyr::mutate(mu = ifelse(fleet == 2, 2, mu),
                sd = ifelse(fleet == 2, 3, sd))

input_list <- Setup_Mod_Srvsel_and_Q(
  input_list = input_list,
  cont_tv_srv_sel = c("none_Fleet_1", "none_Fleet_2"),
  srv_sel_blocks = c("none_Fleet_1", "none_Fleet_2"),
  srv_sel_model = c("logist1_Fleet_1", "logist1_Fleet_2"),
  srv_q_blocks = c("none_Fleet_1", "none_Fleet_2"),
  srv_fixed_sel_pars_spec = c("est_shared_r", "est_shared_r"),
  # spatially-invariant catchability
  srv_q_spec = c("est_shared_r", "est_shared_r"),
  Use_srv_selex_prior = 1,
  srv_selex_prior = srv_selex_prior
)

map_srv_fixed <- array(input_list$map$srv_fixed_sel_pars, dim = dim(input_list$par$srv_fixed_sel_pars))
map_srv_fixed[,2,1,2,2] <- map_srv_fixed[,2,1,1,2] # share JP longline delta across sexes
input_list$map$srv_fixed_sel_pars <- factor(map_srv_fixed)
```

## Weighting and input sample sizes

Finally, all weights are specified at 1, except for the tagging data,
which are down-weighted by half. This is because tagging data have a
very large number of individual cells, so their likelihood contribution
can dominate the objective relative to the information they contain.

Input sample sizes are specified so that each composition data source
sums to roughly 100 across all regions combined, rather than 100 for
each region. Splitting compositions by region multiplies the number of
cells by $`n_{r}`$ without adding any new samples, so using the input
sample sizes from the panmictic model in each region would overstate the
information in the composition data five times over.

``` r

comp_wt <- function(n_fleets) {
  array(1, dim = c(input_list$data$n_regions, n_yrs, input_list$data$n_seas,
                   input_list$data$n_sexes, n_fleets))
}

input_list <- Setup_Mod_Weighting(
  input_list = input_list,
  Wt_Catch = 1,
  Wt_FishIdx = 1,
  Wt_SrvIdx = 1,
  Wt_Rec = 1,
  Wt_F = 1,
  Wt_Tagging = 0.5,
  Wt_FishAgeComps = comp_wt(input_list$data$n_fish_fleets),
  Wt_FishLenComps = comp_wt(input_list$data$n_fish_fleets),
  Wt_SrvAgeComps = comp_wt(input_list$data$n_srv_fleets),
  Wt_SrvLenComps = comp_wt(input_list$data$n_srv_fleets)
)
```

``` r

# Sample sizes are set so each source totals ~100 ACROSS regions, not per region
input_list$data$ISS_SrvAgeComps[] <- 20

input_list$data$ISS_FishAgeComps[1,,,,] <- 25  # BS
input_list$data$ISS_FishAgeComps[2,,,,] <- 20  # AI
input_list$data$ISS_FishAgeComps[3,,,,] <- 14  # WGOA
input_list$data$ISS_FishAgeComps[4,,,,] <- 18  # CGOA
input_list$data$ISS_FishAgeComps[5,,,,] <- 18  # EGOA

# fixed gear lengths
input_list$data$ISS_FishLenComps[1,,,,1] <- 12  # BS
input_list$data$ISS_FishLenComps[2,,,,1] <- 12  # AI
input_list$data$ISS_FishLenComps[3,,,,1] <-  7  # WGOA
input_list$data$ISS_FishLenComps[4,,,,1] <-  7  # CGOA
input_list$data$ISS_FishLenComps[5,,,,1] <-  7  # EGOA

# trawl gear lengths
input_list$data$ISS_FishLenComps[1,,,,2] <- 24  # BS
input_list$data$ISS_FishLenComps[2,,,,2] <-  8  # AI
input_list$data$ISS_FishLenComps[3,,,,2] <-  4  # WGOA
input_list$data$ISS_FishLenComps[4,,,,2] <-  4  # CGOA
input_list$data$ISS_FishLenComps[5,,,,2] <-  4  # EGOA
```

## Fitting

We are done with the setup! Now, we can run our model with `fit_model`.
As a word of caution, this could take a while to run! Most of the run
time is spent building the model in `MakeADFun` rather than optimizing,
and this cost increases with the number of tag cohorts multiplied by the
maximum tag liberty.

``` r

data <- input_list$data
parameters <- input_list$par
mapping <- input_list$map

sabie_rtmb_model <- fit_model(data, parameters, mapping,
                              random = NULL, newton_loops = 5, silent = FALSE)

sabie_rtmb_model$sd_rep <- RTMB::sdreport(sabie_rtmb_model)
```

## Results

Spawning biomass and recruitment are dimensioned by `n_pop`,
`n_regions`, and `n_years`, so they are converted to a long format for
plotting, rather than to a vector (as in the single region case).

``` r

ts_df <- rbind(
  reshape2::melt(sabie_rtmb_model$rep$SSB) %>% dplyr::mutate(Par = "Spawning Biomass"),
  reshape2::melt(sabie_rtmb_model$rep$Rec) %>% dplyr::mutate(Par = "Recruitment")
) %>%
  dplyr::rename(Pop = Var1, Region = Var2, Year = Var3) %>%
  dplyr::mutate(
    Region = factor(c('BS', 'AI', 'WGOA', 'CGOA', 'EGOA')[Region],
                    levels = c("BS", "AI", "WGOA", "CGOA", "EGOA")),
    Year = Year + 1959
  )

ggplot(ts_df, aes(x = Year, y = value, color = Region)) +
  geom_line(linewidth = 1.3) +
  facet_grid(Par ~ Region, scales = "free_y") +
  ggthemes::scale_color_colorblind() +
  labs(y = "Value") +
  theme_bw(base_size = 13) +
  theme(legend.position = 'none')
```

![](figures/g_ts_comparison.png)

Inspecting results from our spatial model, it appears that the highest
spawning biomass occurs in the CGOA, followed by the EGOA, while the
three western regions generally demonstrate comparable and lower levels
of spawning biomass. By contrast, western regions (BS and AI) along with
the CGOA appear to exhibit the highest recruitment levels. This
difference between where fish recruit and where spawning biomass
accumulates likely reflects eastward movement, which is informed by the
age-blocked movement parameters and the tag recoveries.
