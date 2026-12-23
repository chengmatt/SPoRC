# Case Study: Alaska Sablefish (Single Region)

## Overview

*Disclaimer: this case study is a demonstration of how an existing
assessment can be set up in `SPoRC`. It is not an official stock
assessment and should not be used for management advice. Please refer to
the assessment document for official results.*

In this vignette, we will demonstrate how the `SPoRC` helper functions
might be used to set up a single-region model for Alaska sablefish,
following the parameterization of the 2024 federal Alaska sablefish
stock assessment, and compare model outputs from `SPoRC` to the existing
ADMB model (`tem.tpl`). Similar to the [eastern Bering Sea pollock case
study](https://chengmatt.github.io/SPoRC/dev/articles/f_single_region_ebs_pollock_case_study.md),
the population dynamics and most likelihood components are the same in
both models, but some conventions in `tem.tpl` are not available in
`SPoRC` (see [Where the two models
differ](#where-the-two-models-differ)), so the two models are close but
not identical. The 2024 assessment is conducted on an Alaska-wide scale
as a panmictic single-region model:

| Dimension | Value |
|----|----|
| Regions | 1 (panmictic, Bering Sea through Eastern Gulf of Alaska) |
| Years | 1960-2024 |
| Ages | 2-31 (30 age classes, plus group at 31) |
| Sexes | 2 (female, male) |
| Fishery fleets | 2 (fixed gear, trawl) |
| Survey fleets | 3 (domestic longline, domestic trawl, cooperative Japanese longline) |

Given that this is a single-region and single-population model, the
$`p`$, $`r`$, and $`\tau`$ subscripts in the [model
equations](https://chengmatt.github.io/SPoRC/dev/articles/c_model_equations.md)
are dropped from the notation below, while the sex subscript $`s`$ is
kept.

First, let us load in any necessary packages. The data for this case
study are provided within the `SPoRC` package and are called
`sgl_rg_sable_data`.

``` r

library(SPoRC)
library(here)
library(RTMB)
library(ggplot2)
data("sgl_rg_sable_data")

dat <- sgl_rg_sable_data
n_yrs <- length(dat$years)
n_ages <- length(dat$ages)
```

## Model dimensions

To initially set the model up, an input list containing a data list,
parameter list, and a mapping list is constructed with `Setup_Mod_Dim`.
Note that years and ages are passed as indices rather than calendar
values here, so the year vector runs `1:65` rather than `1960:2024`.

``` r

input_list <- Setup_Mod_Dim(
  years = seq_along(dat$years),      # 1960-2024
  ages = seq_along(dat$ages),        # ages 2-31
  lens = seq(41, 99, 2),            # length bins
  n_regions = 1,
  n_sexes = dat$n_sexes,            # 1 = female, 2 = male
  n_fish_fleets = dat$n_fish_fleets, # 1 = fixed gear, 2 = trawl
  n_srv_fleets = dat$n_srv_fleets,
  n_pop = dat$n_pop,
  verbose = FALSE
)
```

## Recruitment

Following the initialization of `input_list`, we can pass it into
`Setup_Mod_Rec` to parameterize recruitment dynamics. In the case of
Alaska sablefish, no stock recruitment relationship is assumed, and
recruitment is estimated as a mean parameter $`\mu^{\text{Rec}}`$ with
lognormal annual deviations, which are split evenly between the sexes:

``` math
N_{y,a=1,s} = \mu^{\text{Rec}}\exp\left(\epsilon^{\text{Rec}}_{y} - \dfrac{\sigma^{2}_{\text{Rec},y}}{2}b_{y}\right)\psi_{s},\qquad \psi_{s} = 0.5
```

Two values of $`\sigma_{\text{Rec},y}`$ are used. The first represents
an early period and is fixed at 0.4, while the second represents a late
period beginning in 1976 and is freely estimated to follow the
assessment (although it is weakly informed and should generally be
fixed). This is specified with `sigmaR_switch` and
`sigmaR_spec = "fix_early_est_late"`:

``` math
\sigma_{\text{Rec},y} = \begin{cases} 0.4, & y < 1976\\ \sigma^{\text{late}}_{\text{Rec}}, & y \geq 1976\end{cases}
```

A recruitment bias ramp $`b_{y}`$ is also used, following the methods of
Methot and Taylor (2011). The ramp rises from zero over an early window,
is at its maximum through the data-rich period, and declines again in
recent years where cohorts are poorly observed:

``` math
b_{y} = \begin{cases}
0, & y < y^{\text{start}}\\
b^{\max}\dfrac{y - y^{\text{start}}}{y^{\text{full}} - y^{\text{start}}}, & y^{\text{start}} \leq y < y^{\text{full}}\\
b^{\max}, & y^{\text{full}} \leq y < y^{\text{last}}\\
b^{\max}\left(1 - \dfrac{y - y^{\text{last}}}{y^{\text{end}} - y^{\text{last}}}\right), & y \geq y^{\text{last}}
\end{cases}
```

The four breakpoints are supplied through `bias_year`. Note that these
are indices of the recruitment deviations, not calendar years. If
calendar years are supplied, every range is empty and $`b_{y} = 0`$
throughout, so no bias correction is applied (and no warning is given).

The initial age structure is derived by assuming a geometric series
(`init_age_strc = 1`), which is depleted by a historical fishing
mortality rate:

``` math
N^{'}_{a,s} = \mu^{\text{Rec}}\exp\left(-(a-1)Z^{'}_{a,s} + \epsilon^{\text{Init}}_{a} - \dfrac{\sigma_{\text{Rec}}^{2}}{2}b\right)\psi_{s},\qquad Z^{'}_{a,s} = M_{a,s} + F^{\text{Init}}\,\text{Sel}^{\text{Fsh}}_{a,s,f=1}
```

where the plus group is the sum of a geometric series. In the 2024
assessment, a 10% fraction of the fixed-gear mean fishing mortality rate
is assumed for initializing the age structure
(`hist_hal_prop * exp(log_avg_F_fish1)`), which is specified with
`init_F_form = "prop"` and `init_F_spec = "fix"`:

``` math
F^{\text{Init}} = \text{logit}^{-1}\left(\theta^{\text{Init}}\right)\exp\left(\mu^{\text{Fsh}}_{f=1}\right),\qquad \text{logit}^{-1}\left(\theta^{\text{Init}}\right) = 0.1
```

Note that under the `"prop"` form, $`F^{\text{Init}}`$ changes with
$`\mu^{\text{Fsh}}`$, so a single parameter both depletes the initial
age structure and scales the fishing mortality time series. This follows
the assessment, but the `"abs"` form should generally be used when the
historical fishing mortality rate is not related to the mean fishing
mortality rate of the modeled period.

``` r

input_list <- Setup_Mod_Rec(
  input_list = input_list,
  rec_model = "mean_rec",
  do_rec_bias_ramp = 1,
  # bias_year is in DEV-INDEX space, not calendar years. The four breakpoints
  # are the start of the ascending limb, the start of full correction, the start
  # of the descending limb, and the last estimated deviation.
  bias_year = c(length(1960:1979),
                length(1960:1989),
                (length(1960:2023) - 5),
                length(1960:2024) - 2) + 1,
  sigmaR_switch = as.integer(length(1960:1975)),
  ln_sigmaR = array(log(c(0.4, 1.2)), dim = c(2, input_list$data$n_pop, input_list$data$n_regions)),
  sigmaR_spec = "fix_early_est_late",
  dont_est_recdev_last = 1,
  init_age_strc = 1,
  # hist_hal_F is a fixed proportion of the fixed-gear mean F in tem.tpl
  init_F_form = "prop",
  init_F_spec = "fix",
  init_F_par = array(stats::qlogis(0.1), dim = c(input_list$data$n_regions,
                                                 input_list$data$n_seas,
                                                 input_list$data$n_fish_fleets))
)
```

## Biological dynamics

Passing on the updated `input_list`, we can then parameterize the
biological dynamics of the model. Given differences in the
parameterization of natural mortality (see [Where the two models
differ](#where-the-two-models-differ)), natural mortality is
sex-specific and fixed at the 2024 assessment estimates
(`M_spec = "fix"`):

``` math
M_{s} = \begin{cases} 0.1134156, & s = \text{female}\\ 0.1052175, & s = \text{male}\end{cases}
```

Spawning biomass is computed from females only, at the time of spawning
within the year:

``` math
\text{SSB}_{y} = \sum_{a} N_{y,a,s=1}\exp\left(-t^{\text{spawn}}Z_{y,a,s=1}\right)W_{y,a,s=1}\,\text{Mat}_{y,a}
```

Given that both ages and lengths are fit to (`fit_lengths = 1`), a
size-age transition matrix (`SizeAgeTrans`) converts numbers at age to
numbers at length, and an ageing error matrix (`AgeingError`) is applied
to the expected age compositions.

``` r

fixed_natmort <- array(0, dim = c(input_list$data$n_pop,
                                  input_list$data$n_regions,
                                  n_yrs, n_ages, input_list$data$n_sexes))
fixed_natmort[,,,,1] <- 0.1134156 # female M
fixed_natmort[,,,,2] <- 0.1052175 # male M

input_list <- Setup_Mod_Biologicals(
  input_list = input_list,
  WAA = dat$WAA,
  MatAA = dat$MatAA,
  AgeingError = as.matrix(dat$age_error),
  SizeAgeTrans = dat$SizeAgeTrans,
  Use_M_prior = 0,
  fit_lengths = 1,
  M_spec = "fix",
  Fixed_natmort = fixed_natmort
)
```

## Movement and tagging

Given that this is a single region model, no movement dynamics or
tagging data are used, but both still need to be specified.

``` r

input_list <- Setup_Mod_Movement(
  input_list = input_list,
  use_fixed_movement = 1,
  Fixed_Movement = NULL,
  do_recruits_move = 0
)

input_list <- Setup_Mod_Tagging(
  input_list = input_list,
  use_conv_fish_tagging = rep(0, input_list$data$n_fish_fleets)
)
```

## Catch and fishing mortality

Next, fishing mortality is estimated as a mean rate with penalized
annual deviations (`Use_F_pen = 1`), and catch is fit with a lognormal
likelihood:

``` math
\log F_{y,f} = \mu^{\text{Fsh}}_{f} + \epsilon^{F}_{y,f},\qquad \ell^{F} = \lambda^{F}\sum_{y}\sum_{f}\dfrac{\left(\epsilon^{F}_{y,f}\right)^{2}}{2\sigma_{F}^{2}}
```

The 2024 assessment computes both the catch likelihood and the fishing
mortality penalty as weighted sums of squares with no standard deviation
(`wt_ssqcatch * norm2(log(obs) - log(pred))` and
`wt_fmort_reg * norm2(log_F_devs)`). Thus, both standard deviations are
fixed at $`\sigma = 1/\sqrt{2}`$, which makes $`1/(2\sigma^{2}) = 1`$,
so the `SPoRC` likelihood reduces to the same sum of squares and the
assessment weights can be used directly (`Wt_Catch = 50` and
`Wt_F = 0.1`).

``` r

input_list <- Setup_Mod_Catch_and_F(
  input_list = input_list,
  ObsCatch = dat$ObsCatch,
  UseCatch = dat$UseCatch,
  Use_F_pen = 1,
  sigmaC_spec = 'fix',
  sigmaF_spec = "fix",
  # sigma = 1/sqrt(2) makes 1/(2 sigma^2) = 1, so the Gaussian reduces to the
  # assessment's unweighted norm2 and its lambdas transfer directly.
  ln_sigmaC = array(log(sqrt(1 / 2)), dim = c(input_list$data$n_regions, n_yrs,
                                            input_list$data$n_seas,
                                            input_list$data$n_fish_fleets)),
  ln_sigmaF = array(log(sqrt(1 / 2)), dim = c(input_list$data$n_regions,
                                            input_list$data$n_seas,
                                            input_list$data$n_fish_fleets))
)
```

## Fishery index and compositions

For Alaska sablefish, a fishery index is only available for the
fixed-gear fleet, which is biomass based and fit with a lognormal
likelihood. Note that the 2024 assessment divides by the coefficient of
variation rather than the standard error:

``` math
\ell^{\text{Idx}} = \lambda^{\text{Idx}}\sum_{y}\dfrac{\left(\log I^{\text{obs}}_{y} - \log I^{\text{pred}}_{y}\right)^{2}}{2\,\text{CV}_{y}^{2}},\qquad \text{CV}_{y} = \dfrac{\text{SE}_{y}}{I^{\text{obs}}_{y}}
```

Thus, the standard errors are passed in as `ObsFishIdx_SE / ObsFishIdx`.
If the raw standard errors were supplied instead, the index would be
weighted wrongly by a factor of $`I^{\text{obs}}`$ and effectively
removed from the fit.

Multinomial likelihoods are assumed for fishery compositions. Only the
fixed-gear fleet has age compositions, while both fleets have length
compositions. Although Alaska sablefish is a sex-structured model, age
compositions are not sex-specific, and are fit to as aggregated across
sexes (`agg`; i.e., the Multinomial expected proportions are summed
across sexes). Length compositions are sex-specific and are specified as
`spltRspltS`, which indicates that these data sum to 1 for each sex, so
no implicit sex ratio can be inferred from them.

``` r

input_list <- Setup_Mod_FishIdx_and_Comps(
  input_list = input_list,
  ObsFishIdx = dat$ObsFishIdx,
  # tem.tpl divides by the CV, not the SE
  ObsFishIdx_SE = dat$ObsFishIdx_SE / dat$ObsFishIdx,
  UseFishIdx = dat$UseFishIdx,
  ObsFishAgeComps = dat$ObsFishAgeComps,
  UseFishAgeComps = dat$UseFishAgeComps,
  ISS_FishAgeComps = dat$ISS_FishAgeComps,
  ObsFishLenComps = dat$ObsFishLenComps,
  UseFishLenComps = dat$UseFishLenComps,
  ISS_FishLenComps = dat$ISS_FishLenComps,
  fish_idx_type = c("biom", "none"),
  FishAgeComps_LikeType = c("Multinomial", "none"),
  FishLenComps_LikeType = c("Multinomial", "Multinomial"),
  # ages aggregate over sexes; lengths are split by sex
  FishAgeComps_Type = c("agg_Year_1-terminal_Fleet_1",
                        "none_Year_1-terminal_Fleet_2"),
  FishLenComps_Type = c("spltRspltS_Year_1-terminal_Fleet_1",
                        "spltRspltS_Year_1-terminal_Fleet_2")
)
```

## Survey indices and compositions

The same arguments are expected for survey indices and compositions.
Here, survey fleets 1 and 3 (domestic and cooperative Japanese longline)
are abundance based, and survey fleet 2 (domestic trawl) is biomass
based. Age compositions are aggregated by sex for survey fleets 1 and 3,
while length compositions are split by sex for all survey fleets.
Surveys occur halfway through the year, following the mid-year survival
$`S^{\text{mid}}`$ used for predicted indices in `tem.tpl`:

``` math
I^{\text{pred}}_{y,f} = q_{f}\sum_{a}\sum_{s} N_{y,a,s}\exp\left(-0.5\,Z_{y,a,s}\right)\text{Sel}^{\text{Srv}}_{a,s,f}\,W_{y,a,s}
```

``` r

input_list <- Setup_Mod_SrvIdx_and_Comps(
  input_list = input_list,
  ObsSrvIdx = dat$ObsSrvIdx,
  ObsSrvIdx_SE = dat$ObsSrvIdx_SE / dat$ObsSrvIdx,
  UseSrvIdx = dat$UseSrvIdx,
  ObsSrvAgeComps = dat$ObsSrvAgeComps,
  ISS_SrvAgeComps = dat$ISS_SrvAgeComps,
  UseSrvAgeComps = dat$UseSrvAgeComps,
  ObsSrvLenComps = dat$ObsSrvLenComps,
  UseSrvLenComps = dat$UseSrvLenComps,
  ISS_SrvLenComps = dat$ISS_SrvLenComps,
  srv_idx_type = c("abd", "biom", "abd"),
  SrvAgeComps_LikeType = c("Multinomial", "none", "Multinomial"),
  SrvLenComps_LikeType = c("Multinomial", "Multinomial", "Multinomial"),
  SrvAgeComps_Type = c("agg_Year_1-terminal_Fleet_1",
                       "none_Year_1-terminal_Fleet_2",
                       "agg_Year_1-terminal_Fleet_3"),
  SrvLenComps_Type = c("spltRspltS_Year_1-terminal_Fleet_1",
                       "spltRspltS_Year_1-terminal_Fleet_2",
                       "spltRspltS_Year_1-terminal_Fleet_3")
)
```

## Fishery selectivity and catchability

In the case of Alaska sablefish, the fixed-gear fleet has logistic
selectivity (`logist1`), parameterized by the age at 50% selection and a
slope:

``` math
\text{Sel}^{\text{Fsh}}_{a,s,f=1} = \dfrac{1}{1 + \exp\left[-k_{s}\left(a - a^{50}_{s}\right)\right]}
```

The fixed-gear fleet has three time blocks (1960-1994, 1995-2015, and
2016-2024), reflecting the shift from the pre-IFQ fishery through the
IFQ era, and catchability is blocked on the same years. The trawl fleet
has dome-shaped selectivity, using the reparameterized gamma form
(`gamma`), where $`a^{\max}`$ is the age at maximum selection and
$`\gamma`$ controls the steepness of the descending limb:

``` math
p = \tfrac{1}{2}\left[\sqrt{\left(a^{\max}\right)^{2} + 4\gamma^{2}} - a^{\max}\right],\qquad \text{Sel}^{\text{Fsh}}_{a,s,f=2} = \left(\dfrac{a}{a^{\max}}\right)^{a^{\max}/p}\exp\left(\dfrac{a^{\max} - a}{p}\right)
```

There is some more nuanced parameter sharing across sexes and time
blocks that is used for sablefish to help stabilize the model, which
cannot be specified with the `_spec` arguments. Thus, the `map` list is
modified by hand (last part of this code chunk), where the first
fixed-gear block shares its slope between sexes, and the trawl fleet,
which has a single block, shares $`\gamma`$ between sexes.

``` r

input_list <- Setup_Mod_Fishsel_and_Q(
  input_list = input_list,
  cont_tv_fish_sel = c("none_Fleet_1", "none_Fleet_2"),
  fish_sel_blocks = c("Block_1_Year_1-35_Fleet_1",
                      "Block_2_Year_36-56_Fleet_1",
                      "Block_3_Year_57-terminal_Fleet_1",
                      "none_Fleet_2"),
  fish_sel_model = c("logist1_Fleet_1", "gamma_Fleet_2"),
  fish_q_blocks = c("Block_1_Year_1-35_Fleet_1",
                    "Block_2_Year_36-56_Fleet_1",
                    "Block_3_Year_57-terminal_Fleet_1",
                    "none_Fleet_2"),
  fish_fixed_sel_pars_spec = c("est_all", "est_all"),
  fish_q_spec = c("est_all", "fix")
)

# share the slope across sexes in the early fixed-gear block
input_list$map$fish_fixed_sel_pars <- factor(c(1:7, 2, 8:11, rep(12:13, 3), rep(c(14, 13), 3)))
```

## Survey selectivity and catchability

Survey selectivity is set up in the same way. The domestic longline
survey is logistic with two time blocks (split at 2016), and the trawl
survey uses a power function, which is a single-parameter descending
form:

``` math
\text{Sel}^{\text{Srv}}_{a,s,f=2} = \dfrac{1}{a^{\phi_{s}}}
```

The cooperative Japanese longline survey is logistic, with its
parameters fixed at the 2024 assessment values, given that the survey
ended in 1994 and is only weakly informed by the remaining data. Its
slope parameters are shared with the domestic longline survey.

``` r

input_list <- Setup_Mod_Srvsel_and_Q(
  input_list = input_list,
  cont_tv_srv_sel = c("none_Fleet_1", "none_Fleet_2", "none_Fleet_3"),
  srv_sel_blocks = c("Block_1_Year_1-56_Fleet_1",
                     "Block_2_Year_57-terminal_Fleet_1",
                     "none_Fleet_2",
                     "none_Fleet_3"),
  srv_sel_model = c("logist1_Fleet_1", "exponential_Fleet_2", "logist1_Fleet_3"),
  srv_q_blocks = c("none_Fleet_1", "none_Fleet_2", "none_Fleet_3"),
  srv_fixed_sel_pars_spec = c("est_all", "est_all", "est_all"),
  srv_q_spec = c("est_all", "est_all", "est_all"),
  # tem.tpl predicts survey indices from mid-year survival
  t_srv = array(0.5, dim = c(input_list$data$n_regions,
                             input_list$data$n_seas,
                             input_list$data$n_srv_fleets))
)

# Longline survey slopes (indices 2 and 5) are shared across time blocks and
# with the cooperative Japanese survey, which estimates nothing of its own. The
# trawl survey's power function has a single parameter per sex (indices 7, 8).
input_list$map$srv_fixed_sel_pars <-
  factor(c(1:3, 2, 4:6, 5, rep(7, 4),
           rep(8, 4), rep(c(NA, 2), 2), rep(c(NA, 5), 2)))

# Cooperative Japanese survey logistic parameters, kept at the 2024 values
input_list$par$srv_fixed_sel_pars[1,,,1,3] <- c(0.980660760456, 0.9295241)
input_list$par$srv_fixed_sel_pars[1,,,2,3] <- c(1.22224502478, 0.8821623)
```

## Weighting

The last helper function is `Setup_Mod_Weighting`. Data sources are
weighted with a combination of $`\lambda`$ (which weights the entire
data source likelihood) and the observed standard errors and input
sample sizes supplied above. For composition data, these $`\lambda`$
values are determined using Francis reweighting (Francis 2011), and the
values below are the converged weights from the 2024 assessment.

``` r

dim_comps <- function(n_fleets) {
  array(NA, dim = c(input_list$data$n_regions, n_yrs, input_list$data$n_seas,
                    input_list$data$n_sexes, n_fleets))
}

Wt_FishAgeComps <- dim_comps(input_list$data$n_fish_fleets)
Wt_FishAgeComps[1,,,1,1] <- 0.826107286513784   # fixed gear ages

Wt_FishLenComps <- dim_comps(input_list$data$n_fish_fleets)
Wt_FishLenComps[1,,,1,1] <- 4.1837057381917     # fixed gear lengths, female
Wt_FishLenComps[1,,,2,1] <- 4.26969350917589    # fixed gear lengths, male
Wt_FishLenComps[1,,,1,2] <- 0.316485920691651   # trawl lengths, female
Wt_FishLenComps[1,,,2,2] <- 0.229396580680981   # trawl lengths, male

Wt_SrvAgeComps <- dim_comps(input_list$data$n_srv_fleets)
Wt_SrvAgeComps[1,,,1,1] <- 3.79224544725927     # domestic longline ages
Wt_SrvAgeComps[1,,,1,3] <- 1.31681114024037     # cooperative Japanese ages

Wt_SrvLenComps <- dim_comps(input_list$data$n_srv_fleets)
Wt_SrvLenComps[1,,,1,1] <- 1.43792019016567     # domestic longline, female
Wt_SrvLenComps[1,,,2,1] <- 1.07053763450712     # domestic longline, male
Wt_SrvLenComps[1,,,1,2] <- 0.670883273592302    # domestic trawl, female
Wt_SrvLenComps[1,,,2,2] <- 0.465207132450763    # domestic trawl, male
Wt_SrvLenComps[1,,,1,3] <- 1.27772810174693     # cooperative Japanese, female
Wt_SrvLenComps[1,,,2,3] <- 0.857519546948587    # cooperative Japanese, male

input_list <- Setup_Mod_Weighting(
  input_list = input_list,
  Wt_Catch = 50,
  Wt_FishIdx = 0.448,
  Wt_SrvIdx = 0.448,
  Wt_Rec = 1.5,
  Wt_F = 0.1,
  Wt_Tagging = 0,
  Wt_FishAgeComps = Wt_FishAgeComps,
  Wt_FishLenComps = Wt_FishLenComps,
  Wt_SrvAgeComps = Wt_SrvAgeComps,
  Wt_SrvLenComps = Wt_SrvLenComps
)
```

## Fitting

We are finally done with the setup! The model is fit with `fit_model`,
which uses `MakeADFun` internally. The `newton_loops` argument takes
additional Newton steps after the optimizer converges, using both the
Hessian and gradients, and serves as an additional check for model
convergence.

``` r

data <- input_list$data
parameters <- input_list$par
mapping <- input_list$map

sabie_rtmb_model <- fit_model(data, parameters, mapping,
                              random = NULL, newton_loops = 3, silent = TRUE)

sabie_rtmb_model$sd_rep <- RTMB::sdreport(sabie_rtmb_model)
```

## Comparison against the 2024 assessment

For brevity, we will only compare spawning biomass and recruitment to
the 2024 assessment. Given that this is a single-population and
single-region model, `SSB` and `Rec` can be converted directly to a
vector.

``` r

ts_df <- rbind(
  data.frame(Par = "Spawning Biomass", Year = 1960:2024,
             RTMB = as.vector(sabie_rtmb_model$rep$SSB),
             ADMB = dat$admb_spbiom),
  data.frame(Par = "Recruitment", Year = 1960:2024,
             RTMB = as.vector(sabie_rtmb_model$rep$Rec),
             ADMB = dat$admb_recr)
)

ts_df$pct_diff <- 100 * (ts_df$RTMB - ts_df$ADMB) / ts_df$ADMB
```

| Quantity         | Median difference | Maximum difference |
|------------------|-------------------|--------------------|
| Spawning biomass | $`0.28`$ %        | $`2.4`$ %          |
| Recruitment      | $`0.31`$ %        | $`10.4`$ %         |

The model converges with a joint negative log-likelihood of 4411.99 and
a maximum absolute gradient of $`6\times10^{-12}`$. The largest
differences in recruitment occur in individual strong year classes,
where a small shift in a deviation changes that single year but not the
overall trajectory, while spawning biomass (which integrates across
ages) is within 2.4% in all years.

![](figures/e_ts_comparison.png)

## Where the two models differ

The 2024 assessment estimates a single $`\log M`$ with a lognormal
prior, and adds a male offset $`\delta^{M}`$ (optionally with annual and
age deviations). Given that `SPoRC` parameterizes sex-specific natural
mortality directly rather than as an offset, an exact match to the prior
structure is not possible. Thus, both values are fixed at the assessment
estimates, which removes natural mortality as a source of difference
between the two models.

## References

Francis, R.I.C.C. 2011. Data weighting in statistical fisheries stock
assessment models. *Canadian Journal of Fisheries and Aquatic Sciences*
68: 1124-1138.

Methot, R.D., and Taylor, I.G. 2011. Adjusting for bias due to
variability of estimated recruitments in fishery assessment models.
*Canadian Journal of Fisheries and Aquatic Sciences* 68: 1744-1760.
