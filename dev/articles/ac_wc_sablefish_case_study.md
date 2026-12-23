# Case Study: West Coast Sablefish

## Overview

*Disclaimer: this case study is a demonstration of how an existing
assessment can be set up in `SPoRC`. It is not an official stock
assessment and should not be used for management advice. Please refer to
the assessment document for official results.*

In this vignette, we will demonstrate how the 2025 West Coast sablefish
assessment, run in Stock Synthesis 3, can be set up in `SPoRC`, and
compare outputs from `SPoRC` to the assessment. The assessment is a
single-region, single season model with 2 sexes, 6 catch fleets and 4
trawl surveys:

| Source | Years | Observations | Likelihood |
|----|----|----|----|
| Catch, three gears and their discard fleets | 1890–2024 | 620 | Lognormal, CV 0.01 |
| Triennial early and late, NWFSC slope, WCGBTS | 1980–2024 | 35 | Lognormal |
| Fishery age compositions, six fleets | 1983–2024 | 198 | Multinomial |
| Survey age compositions, four surveys | 1983–2024 | 52 | Multinomial |

The assessment also fits an index of the recruitment deviations over
2020–2024, which is left out here (see the section on it below). Ages
run from $`a = 0`$ to $`a_{+} = 70`$, with compositions binned from
$`0`$ to $`50`$, and years run from $`y_{1} = 1890`$ to
$`y_{\text{end}} = 2024`$. Recruitment is at age 0 from the same year’s
spawning biomass, on a Beverton-Holt curve with steepness fixed at 0.75
and $`\sigma_{R} = 1.4`$.

First, let us load in any necessary packages and data.

``` r

library(SPoRC)
library(dplyr)
library(ggplot2)
data("sgl_rg_wc_sablefish_data")

dat <- sgl_rg_wc_sablefish_data
yrs <- dat$years
n_yrs <- length(yrs)
n_ages <- length(dat$ages)
n_fish <- dat$n_fish_fleets
n_srv <- dat$n_srv_fleets
```

### What Stock Synthesis says differently

Five conventions hold the whole bridge, and each of them can easily be
forgotten if missed.

1.  Age 0 fish spawn in the equilibrium year only. Spawning biomass is
    female numbers times fecundity at age, calculated before the year’s
    recruits settle, so age 0 is empty in every model year, but the
    unfished equilibrium (and so $`SSB_{y_{1}}`$ and $`S_{0}`$) already
    holds $`R_{0}/2`$ at age 0. Dropping those fish changes $`S_{0}`$ by
    0.009 percent, which the Beverton-Holt then propagates into recent
    recruitment. Since `SPoRC` calculates the first year’s spawning
    biomass from the initial numbers and later years from the survivors,
    a maturity at age 0 equal to the fecundity ratio in $`y_{1}`$ and
    zero afterwards reproduces this exactly,
2.  `SPoRC`’s recruitment deviation is the assessment’s less the bias
    correction,
3.  Stock Synthesis solves fishing mortality from the catch (the hybrid
    method), while `SPoRC` estimates it against a lognormal catch
    likelihood at a CV of 0.01, so the two agree to six digits,
4.  The extra survey standard deviation is added to the input standard
    error, not combined in quadrature,
    $`\sigma_{y} = \sigma_{y}^{\text{input}} + \sigma^{\text{extra}}`$,
    and
5.  The trawl fishery and the West Coast groundfish bottom trawl survey
    each have sexed and unsexed compositions in the same years. `SPoRC`
    holds one composition type per fleet, so each gets a second fleet
    sharing the first’s selectivity: a fishery fleet companion with no
    catch observation, and a survey fleet companion with no index.

## Model dimensions

We first set up the model dimensions with `Setup_Mod_Dim`. The model is
single region and single season with two sexes, so the population,
region and season subscripts are dropped throughout.

``` r

input_list <- Setup_Mod_Dim(
  years = yrs,
  ages = dat$ages,
  lens = dat$lens,
  n_regions = dat$n_regions,
  n_sexes = dat$n_sexes,
  n_fish_fleets = n_fish,
  n_srv_fleets = n_srv,
  n_seas = dat$n_seas,
  n_pop = dat$n_pop,
  natal_region = dat$natal_region,
  verbose = FALSE
)
```

## Recruitment

Following the initialization of `input_list`, we can pass it into
`Setup_Mod_Rec` to parameterize recruitment dynamics. In the case of
West Coast sablefish, recruitment is parameterized as such:

1.  A Beverton-Holt curve at fixed steepness, with age 0 recruits from
    the same year’s spawning biomass (`rec_lag = 0`),
2.  A recruitment bias ramp (`do_rec_bias_ramp = 1`), and
3.  An unfished equilibrium start with no initial deviations and no
    initial fishing mortality (`InitDevs_spec = "fix"`), so the initial
    age structure is a geometric series.

``` r

input_list <- Setup_Mod_Rec(
  input_list = input_list,
  rec_model = "bh_rec",
  rec_lag = 0,
  SR_ref_yr = 1,
  t_spawn = dat$t_spawn,
  h_spec = "fix",
  steepness_h = array(qlogis((dat$steepness - 0.2) / 0.8), dim = c(1, 1)),
  sigmaR_spec = "fix",
  ln_sigmaR = array(log(dat$sigmaR), dim = c(2, 1, 1)),
  sigmaR_switch = 1,
  do_rec_bias_ramp = 1,
  bias_year = dat$bias_year,
  max_bias_ramp_fct = dat$max_bias_adj,
  RecDevs_pen_center = "fixed",
  dont_est_recdev_last = 0,
  init_age_strc = 2,
  equil_init_age_strc = 0,
  InitDevs_spec = "fix",
  ln_global_R0 = dat$mle$ln_R0
)
```

Stock Synthesis generates recruitment as

``` math
R_{y} = f(SSB_{y}) \cdot \exp\left(\varepsilon_{y} - \tfrac{1}{2}b_{y}\sigma_{R}^{2}\right)
```

where $`b_{y}`$ is the bias ramp, so `SPoRC`’s deviation is the
assessment’s less the bias term. Note that `bias_year` is easy to get
wrong. The four breakpoints (1974, 1979, 2023 and 2024) are supplied as
indices of the recruitment deviations, not as calendar years, and are
the `last_early_yr_nobias_adj`, `first_yr_fullbias_adj`,
`last_yr_fullbias_adj` and `first_recent_yr_nobias_adj` of the
assessment’s control file. The bridge stage below checks the resulting
ramp against the assessment’s `biasadjuster` column.

Steepness is bounded on a logit scale over $`(0.2, 1)`$, so the fixed
value is supplied transformed. `SR_ref_yr = 1` calculates unfished
spawning biomass per recruit from the first year’s weight and fecundity
at age, which is where the assessment calculates $`S_{0}`$.

## Biological dynamics

Next, we parameterize the biological dynamics with
`Setup_Mod_Biologicals`. Weight-at-age and fecundity-at-age are
empirical and year-specific, from the assessment’s `wtatage.ss`.
Maturity is the ratio of the two, so spawning biomass is numbers times
fecundity (see point 1 above for age 0).

``` r

input_list <- Setup_Mod_Biologicals(
  input_list = input_list,
  WAA = dat$WAA,
  WAA_fish = array(dat$WAA, dim = c(dim(dat$WAA), n_fish)),
  WAA_srv = array(dat$WAA, dim = c(dim(dat$WAA), n_srv)),
  MatAA = dat$MatAA,
  fit_lengths = 0,
  AgeingError = dat$AgeingError,
  M_spec = "est_ln_M",
  Use_M_prior = 1,
  M_prior = dat$M_prior,
  addtocomp = dat$addtocomp,
  comp_const_obs = 1,
  addtosrvidx = 0,
  addtofishidx = 0
)

# the age 0 fish are spawners in the equilibrium year only, and setup refuses a
# non-zero maturity at the recruit age under rec_lag = 0
input_list$data$MatAA[1, 1, 1, 1, 1, 1] <- dat$mat_age0_yr1
```

Natural mortality is one value for both sexes (the assessment sets the
male parameter equal to the female’s), with a lognormal prior. The
ageing error matrix maps the 71 model ages onto the 51 composition bins,
with the last bin accumulating. The assessment prints it with the
observed bins descending, so it is transposed.

## Movement and tagging

Given that this is a single-region model, neither movement nor tagging
is used.

``` r

input_list <- Setup_Mod_Movement(input_list = input_list, use_fixed_movement = 1,
                                 Fixed_Movement = NULL, do_recruits_move = 0)

input_list <- Setup_Mod_Tagging(input_list = input_list, use_conv_fish_tagging = 0)
```

## Catch and fishing mortality

Fishery dynamics are then set up with `Setup_Mod_Catch_and_F`.

``` r

input_list <- Setup_Mod_Catch_and_F(
  input_list = input_list,
  ObsCatch = dat$ObsCatch,
  UseCatch = dat$UseCatch,
  Use_F_pen = 0,
  ln_F_mean_spec = "fix",
  sigmaC_spec = "fix",
  ln_sigmaC = array(log(dat$sigmaC), dim = c(1, n_yrs, 1, n_fish))
)
```

The assessment has no fishing mortality penalty and no mean fishing
mortality parameter, so `Use_F_pen = 0` and `ln_F_mean_spec = "fix"`
leave the deviations with all of $`\log F`$ (with unpenalized
deviations, the mean and the average deviation are confounded, so the
mean needs to be fixed).

Years before a fleet’s first landing are true fishery closures, entered
as a zero catch with `UseCatch = 0`, which forces $`F`$ to zero and
drops the deviation. In contrast, the trawl fleet’s companion has no
catch observations at all (`NA`), so its fishing mortality is still
estimated. Started at $`10^{-12}`$, it removes no fish, so its catch at
age is the trawl fleet’s numbers at age scaled by the same selectivity,
which gives the expected compositions. This is needed because one fleet
can’t have two sets of composition data.

## Fishery compositions

Fishery compositions are set up with `Setup_Mod_FishIdx_and_Comps`, with
no fishery index for any fleet.

``` r

input_list <- Setup_Mod_FishIdx_and_Comps(
  input_list = input_list,
  ObsFishIdx = array(NA_real_, dim = c(1, n_yrs, 1, n_fish)),
  ObsFishIdx_SE = array(NA_real_, dim = c(1, n_yrs, 1, n_fish)),
  UseFishIdx = array(0, dim = c(1, n_yrs, 1, n_fish)),
  fish_idx_type = rep("none", n_fish),
  FishIdx_LikeType = rep("lognormal", n_fish),
  ObsFishAgeComps = dat$ObsFishAgeComps,
  UseFishAgeComps = dat$UseFishAgeComps,
  ISS_FishAgeComps = dat$ISS_FishAgeComps,
  ObsFishLenComps = array(NA_real_, dim = c(1, n_yrs, 1, 1, dat$n_sexes, n_fish)),
  UseFishLenComps = array(0, dim = c(1, n_yrs, 1, n_fish)),
  ISS_FishLenComps = array(0, dim = c(1, n_yrs, 1, dat$n_sexes, n_fish)),
  FishAgeComps_LikeType = rep("Multinomial", n_fish),
  FishLenComps_LikeType = rep("none", n_fish),
  FishAgeComps_Type = paste0(ifelse(dat$fish_sex == 3, "spltRjntS", "agg"),
                             "_Year_1-terminal_Fleet_", seq_len(n_fish)),
  FishLenComps_Type = paste0("none_Year_1-terminal_Fleet_", seq_len(n_fish))
)
```

The three gear fleets have sexed compositions (`spltRjntS`, females and
males in one vector normalized together), while the three discard fleets
and the trawl companion have compositions with the sexes pooled (`agg`).
The input sample sizes were calculated as

``` math
\text{ISS}_{y} = N_{y} \cdot \nu_{f} \big/ \left(1 + n_{\text{bins}} \cdot 0.001\right)
```

where $`\nu_{f}`$ is the assessment’s variance adjustment for that fleet
(0.005 to 0.97 here), and $`n_{\text{bins}}`$ is 102 for a sexed
composition and 51 for a pooled one.

## Survey indices and compositions

The same arguments are expected for survey indices and compositions
(`Setup_Mod_SrvIdx_and_Comps`).

``` r

t_srv <- array(dat$t_srv, dim = c(1, 1, n_srv))

# The assessment reports each survey's standard error with its estimated extra
# standard deviation already added. Subtracting it recovers what went in, which
# is what SPoRC wants, since the extra component is kept as a parameter.
input_se <- function(dat) {
  se <- dat$ObsSrvIdx_SE
  for(f in seq_along(dat$mle$extra_sd)) se[,,,f] <- se[,,,f] - dat$mle$extra_sd[f]
  se
}

input_list <- Setup_Mod_SrvIdx_and_Comps(
  input_list = input_list,
  ObsSrvIdx = dat$ObsSrvIdx,
  # The assessment reports its survey standard errors with an estimated extra
  # standard deviation already added, so subtracting it recovers the input errors
  # and the extra component is kept as a parameter instead. Fleets 1 and 4 sit
  # at the assessment's lower bound, which is it asking for none, so they are kept.
  ObsSrvIdx_SE = input_se(dat),
  sigmaSrvIdx_spec = "est_additive",
  sigmaSrvIdx_map = c(NA, 1, 2, NA, NA),
  ln_sigmaSrvIdx = log(pmax(c(dat$mle$extra_sd, 1e-8), 1e-8)),
  UseSrvIdx = dat$UseSrvIdx,
  # fleets 1-4 are the trawl surveys and 5 the unsexed compositions of the last
  # of them, which carries no index
  srv_idx_type = c(rep("biom", n_srv - 1), "none"),
  SrvIdx_LikeType = rep("lognormal", n_srv),
  ObsSrvAgeComps = dat$ObsSrvAgeComps,
  UseSrvAgeComps = dat$UseSrvAgeComps,
  ISS_SrvAgeComps = dat$ISS_SrvAgeComps,
  ObsSrvLenComps = array(NA_real_, dim = c(1, n_yrs, 1, 1, dat$n_sexes, n_srv)),
  UseSrvLenComps = array(0, dim = c(1, n_yrs, 1, n_srv)),
  ISS_SrvLenComps = array(0, dim = c(1, n_yrs, 1, dat$n_sexes, n_srv)),
  SrvAgeComps_LikeType = rep("Multinomial", n_srv),
  SrvLenComps_LikeType = rep("none", n_srv),
  SrvAgeComps_Type = paste0(ifelse(dat$srv_sex == 3, "spltRjntS", "agg"),
                            "_Year_1-terminal_Fleet_", seq_len(n_srv)),
  SrvLenComps_Type = paste0("none_Year_1-terminal_Fleet_", seq_len(n_srv)),
  t_srv = t_srv
)
```

All four surveys are in month 7, so `t_srv = 0.5`. The reported survey
standard errors already include the assessment’s extra standard
deviation, so it is subtracted and then estimated as an additive term
for fleets 2 and 3, while fleets 1 and 4 are kept at none (the
assessment’s lower bound).

## Selectivity

Every fleet uses the age-based double normal (`dbnrml`), with six
parameters for the start and end of the plateau, the ascending and
descending widths, and the selectivity at the first and last bins. In
the case of West Coast sablefish, selectivity is parameterized as such:

1.  Time blocks for the trawl and hook and line fleets, which change in
    2002, and the trawl and hook and line discard fleets, which change
    in 2011 and 2019,
2.  The pot fleet shares the hook and line fleet’s selectivity, and each
    companion shares its parent fleet’s selectivity (`est_shared_f_x`),
    and
3.  The hook and line male curve is an offset on the female’s, with a
    fifth male parameter scaling the whole curve
    (`fish_sel_sex_offset = "par_apical"`).

``` r

# selectivity blocks are named by the years the assessment's surfaces change
blk_string <- function(blocks, fleet) {
  st <- blocks[[fleet]]$blk_yr
  en <- c(st[-1] - 1, n_yrs)
  paste0("Block_", seq_along(st), "_Year_", st, "-",
         ifelse(en == n_yrs, "terminal", en), "_Fleet_", fleet)
}

input_list <- Setup_Mod_Fishsel_and_Q(
  input_list = input_list,
  fish_sel_model = paste0("dbnrml_Fleet_", seq_len(n_fish)),
  cont_tv_fish_sel = paste0("none_Fleet_", seq_len(n_fish)),
  fish_sel_blocks = unlist(lapply(seq_len(n_fish), function(f) blk_string(dat$fish_sel_blocks_ss3, f))),
  fish_q_blocks = paste0("none_Fleet_", seq_len(n_fish)),
  fish_fixed_sel_pars_spec = replace(rep("est_all", n_fish), c(3, n_fish),
                                     c("est_shared_f_2", "est_shared_f_1")),
  fish_sel_sex_offset = replace(rep("par", n_fish), c(2, 3), "par_apical"),
  fish_q_spec = rep("fix", n_fish)
)

input_list <- Setup_Mod_Srvsel_and_Q(
  input_list = input_list,
  srv_sel_model = paste0("dbnrml_Fleet_", seq_len(n_srv)),
  cont_tv_srv_sel = paste0("none_Fleet_", seq_len(n_srv)),
  srv_sel_blocks = unlist(lapply(seq_len(n_srv), function(sf) blk_string(dat$srv_sel_blocks_ss3, sf))),
  srv_q_blocks = paste0("none_Fleet_", seq_len(n_srv)),
  srv_fixed_sel_pars_spec = replace(rep("est_all", n_srv), n_srv,
                                    paste0("est_shared_f_", n_srv - 1)),
  srv_sel_sex_offset = rep("par", n_srv),
  srv_q_spec = c(rep("est_all", n_srv - 1), "fix"),
  t_srv = t_srv
)
```

Catchability is solved rather than estimated in the assessment, which
reaches the same optimum, and the survey companion has no index, so its
catchability is not estimated. The selectivity parameters are on the
same scale in both models, so the assessment’s values are used as
starting values, and both have 32.

Under `"par_apical"`, the `par` part makes the male parameters offsets
on the female’s, as the assessment writes the peak and the selectivity
at the last bin. The `apical` part is the assessment’s fifth male
parameter, the height the male limbs are built up to and the plateau
sits at, with the two ends left where their own parameters put them. A
`"scale"` offset instead multiplies the finished curve, ends included,
so the two agree on the curve at any one point but differ in how it
changes, and under a scale offset the fit moves away from the
assessment’s estimate. As in the assessment, the male ascending and
descending widths have no offset and the male selectivity at the first
bin uses the female’s parameter, so those three offsets are zero.

## Weighting

The last helper function is `Setup_Mod_Weighting`. The assessment’s
composition weights are already in the input sample sizes, so every
weight is one.

``` r

input_list <- Setup_Mod_Weighting(
  input_list = input_list,
  Wt_Catch = 1, Wt_FishIdx = 0, Wt_SrvIdx = 1, Wt_Rec = 1, Wt_F = 1, Wt_Tagging = 0,
  Wt_FishAgeComps = array(1, dim = c(1, n_yrs, 1, dat$n_sexes, n_fish)),
  Wt_FishLenComps = array(1, dim = c(1, n_yrs, 1, dat$n_sexes, n_fish)),
  Wt_SrvAgeComps = array(1, dim = c(1, n_yrs, 1, dat$n_sexes, n_srv)),
  Wt_SrvLenComps = array(1, dim = c(1, n_yrs, 1, dat$n_sexes, n_srv))
)

data <- input_list$data
parameters <- input_list$par
mapping <- input_list$map
```

## The recruitment index this bridge leaves out

The assessment has one more survey fleet (Stock Synthesis fleet 11),
with five observations over 2020–2024 in units 36, a normal likelihood
on the recruitment deviation $`\varepsilon_{y}`$ itself. Its prediction
would be $`q\left(\varepsilon_{y} - \mu_{y}\right)`$, where $`\mu_{y}`$
is the center of the recruitment penalty for that year. This is an
observation of a parameter rather than of the population, so the fleet
would use no numbers at age, selectivity, survey timing or
weight-at-age, and its likelihood would have to be normal, since a
deviation can be negative.

`SPoRC` has no index type for this. The assessment’s likelihood and
predicted index for it are in `dat$ss3`, and are subtracted in the
comparisons below. The same information can instead be included as a
covariate on recruitment in a `DSEM` (see
[`vignette("ag_dsem")`](https://chengmatt.github.io/SPoRC/dev/articles/ag_dsem.md)),
which describes the process rather than a survey of it.

## Starting at the assessment’s estimate

Before fitting, we set every parameter to the assessment’s maximum
likelihood estimate, read from `ss3.par` at twelve significant digits
rather than from the report file, which prints six. The bridge helper
sets the recruitment deviations (less their bias correction), log
fishing mortality as a fixed mean plus deviations, the four
catchabilities, natural mortality, and the selectivity parameters.

``` r

source(system.file("tests", "testthat", "helper-bridge_wc_sablefish.R", package = "SPoRC"))

input_list <- seed_wc_sablefish_mle(build_wc_sablefish_input(dat), dat)
seed <- fit_model(input_list$data, input_list$par, input_list$map,
                  do_optim = FALSE, silent = TRUE)
```

The following provides a comparison prior to optimization, against a
report file with six significant digits:

    numbers at age                     5.8e-04 %
    spawning biomass                   4.5e-04 %
    recruitment                        3.9e-04 %
    total biomass, January 1           4.9e-04 %
    predicted catch                    4.8e-04 %
    survey indices                     5.1e-04 %
    bias ramp                          0        (absolute)
    selectivity, all eleven fleets     5.0e-07  (absolute)
    expected age compositions          6.1e-07  (absolute)

`SPoRC` writes each likelihood component as a proper density where the
assessment drops normalizing constants, so the comparison subtracts
exactly the constants it omits:

| Component | `SPoRC` less constants | Assessment | Difference |
|----|----|----|----|
| Catch | 0.0000072 | 0.0000000 | $`7.2\times10^{-6}`$ |
| Triennial early index | -9.5934212 | -9.5934200 | $`-1.2\times10^{-6}`$ |
| Triennial late index | -4.8821916 | -4.8822100 | $`1.8\times10^{-5}`$ |
| NWFSC slope index | -4.6967965 | -4.6968000 | $`3.5\times10^{-6}`$ |
| WCGBTS index | -25.5881300 | -25.5880000 | $`-1.3\times10^{-4}`$ |
| Trawl ages | 262.1262400 | 262.1260000 | $`2.4\times10^{-4}`$ |
| Hook and line ages | 303.7876300 | 303.7880000 | $`-3.7\times10^{-4}`$ |
| Pot ages | 86.7638400 | 86.7638000 | $`4.0\times10^{-5}`$ |
| Trawl discard ages | 248.4356900 | 248.4360000 | $`-3.1\times10^{-4}`$ |
| Hook and line discard ages | 54.7879350 | 54.7879000 | $`3.5\times10^{-5}`$ |
| Pot discard ages | 65.7715190 | 65.7715000 | $`1.9\times10^{-5}`$ |
| Triennial early ages | 12.2708500 | 12.2709000 | $`-5.0\times10^{-5}`$ |
| Triennial late ages | 73.2284320 | 73.2284000 | $`3.2\times10^{-5}`$ |
| NWFSC slope ages | 35.3020090 | 35.3020000 | $`8.7\times10^{-6}`$ |
| WCGBTS ages | 199.0197000 | 199.0200000 | $`-3.0\times10^{-4}`$ |
| Recruitment deviations | 22.4041010 | 22.4041400 | $`-3.9\times10^{-5}`$ |
| Natural mortality prior | 0.2040659 | 0.2040690 | $`-3.1\times10^{-6}`$ |

The recruitment index adds a further 1.2484100 to the assessment’s
total, so the comparison is against the total less that value: 1334.5231
against 1334.5232, a difference of $`4.4\times10^{-5}`$, which is the
report file’s own print precision.

## Fitting and comparison

We are finally done with the setup, and can now fit the model.

``` r

est <- fit_model(input_list$data, input_list$par, input_list$map,
                 do_optim = TRUE, newton_loops = 3, silent = TRUE)
est$sdrep <- RTMB::sdreport(est, hessian.fixed = est$he(est$optim$par))
```

The model estimates 710 parameters, 32 of them selectivity. The
objective function falls by 0.0095 from the assessment’s estimate to
-880.6833, and the fitted selectivity stays within $`1.8\times10^{-4}`$
of the assessment’s on every fleet.

|                  | Median   | Maximum |
|------------------|----------|---------|
| Spawning biomass | -0.069 % | 0.100 % |
| Recruitment      | -0.133 % | 8.13 %  |

|                              | `SPoRC`   | Assessment |
|------------------------------|-----------|------------|
| $`\ln R_{0}`$                | 10.163776 | 10.165108  |
| Natural mortality            | 0.0877404 | 0.0877770  |
| Triennial early catchability | 1.023289  | 1.022873   |
| Triennial late catchability  | 2.770884  | 2.770076   |
| NWFSC slope catchability     | 0.509935  | 0.509779   |
| WCGBTS catchability          | 1.049972  | 1.049699   |

![](figures/ac_wc_sablefish_ts_comparison.png)![](figures/ac_wc_sablefish_sel_comparison.png)

## Why the two differ

The population dynamics, the observation model, the selectivity and
every likelihood component the two models share agree at the assessment
report’s own print precision. What differs is the fit, and two things
account for this.

The first is the recruitment index, which only informs five year
classes. No deviation before 2020 changes by more than 0.005 on the log
scale, and of the five years it observed, only 2024 changes noticeably.

| Year | Observation | SE    | `SPoRC` deviation | Assessment deviation | Recruitment |
|------|-------------|-------|-------------------|----------------------|-------------|
| 2020 | 0.300       | 1.192 | 1.4420            | 1.4410               | -0.01 %     |
| 2021 | 0.682       | 1.185 | 1.0900            | 1.0892               | -0.04 %     |
| 2022 | -0.912      | 1.216 | -1.4772           | -1.4968              | 1.86 %      |
| 2023 | 0.382       | 1.181 | 1.4953            | 1.4934               | 0.07 %      |
| 2024 | 0.680       | 1.187 | 0.4234            | 0.5070               | -8.13 %     |

Given that 2024 is the terminal year, the age compositions have not yet
observed this year class, so without the index the deviation is informed
by the recruitment penalty alone. This is the whole of the maximum
difference in recruitment above, and it changes spawning biomass only as
much as a single unfished year class does (about a tenth of a percent).

The same holds for uncertainty. The coefficient of variation on
recruitment matches the assessment’s to four significant figures in
every year except 2024, which widens (0.926 to 0.968), and 2022, the
year the index disagreed with, which is slightly tighter (0.397 against
0.403). The coefficient of variation on spawning biomass matches in
every year. Thus, five observations on a parameter, with a standard
error of about 1.2 on a series where $`\sigma_{R}`$ is 1.4, are worth
roughly four percent on the terminal year class and nothing else.

The rest of the recruitment series also changes, but as a level rather
than a shape. Without the index, $`\ln R_{0}`$ settles 0.0013 lower,
which lowers every year class from 1890 to 2021 by about 0.04 percent.
This uniform shift, not any single year, is what the medians in the two
tables above show.

The second is the fishing mortality convention (point 3 above), which is
shared with the other bridges: the two models only agree to the
precision the catch likelihood allows. This does not change the fit at
the assessment’s own estimate, where every likelihood component the two
share agrees to the report file’s print precision.
