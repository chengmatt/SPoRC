# Gulf of Alaska Walleye Pollock (Rceattle bridge)

## Overview

*Disclaimer: this case study is a demonstration of how an existing
assessment can be set up in `SPoRC`. It is not an official stock
assessment and should not be used for management advice. Please refer to
the assessment document for official results.*

In this vignette, we will demonstrate how the two models proposed for
the 2026 Gulf of Alaska walleye pollock stock assessment (Monnahan et
al. 2026) can be set up in `SPoRC`, and compare model outputs from
`SPoRC` to the existing `Rceattle` models. `Rceattle` (Adams et
al. 2022) is an age-structured assessment framework written in TMB,
which the assessment moved to in 2026. Model 26a is a single-region,
single-sex model from 1970 to 2026, with ages 1 to 10 (with a plus
group), 1 fishery fleet, and 4 survey fleets, where the recruitment
deviations are random effects and their standard deviation is estimated.
Model 26b is the same model, but with recruitment linked to ten
ecosystem time series through a dynamic structural equation model (dsem;
Thorson et al. 2024), following Champagnat et al. (2026).

There are a few features of these models to note before we set them up.
First, fishery selectivity is double logistic, and its ascending limb
varies annually. Second, catchability varies annually for two of the
surveys, where Shelikof Strait survey catchability is informed by a
covariate. Lastly, in model 26b, the recruitment deviations follow the
arrows of a dsem, where several of the ecosystem time series are only
observed in a few years.

| Component | Years | Observations | Likelihood |
|----|----|----|----|
| Fishery catch | 1970 to 2026 | 57 | Lognormal, standard deviation 0.05 |
| Fishery age compositions | 1975 to 2025 | 51 years at ages 2 to 10 | Dirichlet-multinomial |
| Shelikof Strait acoustic survey (March) | 1992 to 2026 | 33 indices, 33 years of ages 3 to 10 | Lognormal, Dirichlet-multinomial |
| NMFS bottom trawl survey (July) | 1990 to 2025 | 17 indices, 17 years of ages 1 to 10 | Lognormal, Dirichlet-multinomial |
| ADF&G bottom trawl survey (July) | 1988 to 2026 | 39 indices, 13 years of ages 1 to 10 | Lognormal, Dirichlet-multinomial |
| Summer acoustic survey (June) | 2013 to 2023 | 6 indices, 6 years of ages 1 to 10 | Lognormal, Dirichlet-multinomial |
| Shelikof catchability covariate | 1983 to 2026 | 42 | Normal, standard deviation 0.02 |
| Ten ecosystem series (model 26b) | 1970 to 2026 | 7 to 42 years each | Considered known where observed |

Here, `Rceattle` is fit to the same input file, using the settings from
the assessment’s own script. The code below can set up either model by
specifying `model_name` as `"26a"` or `"26b"`, which is used in the two
places where the models differ (the recruitment setup and the dsem
arrows). First, let us load in any necessary packages and data.

``` r

library(SPoRC)

model_name <- "26a" # "26b" links recruitment to the ecosystem series
d <- sgl_rg_goa_pollock_data$inputs
rce <- sgl_rg_goa_pollock_data[[paste0("m", model_name)]] # Rceattle's estimates for that model
years <- d$years
ages <- d$ages
n_yrs <- d$n_yrs
n_ages <- d$n_ages
n_srv <- d$n_srv_fleets
```

## Model dimensions

We first set up the model dimensions with `Setup_Mod_Dim`. Given that
`Rceattle` does not apply a lognormal bias correction to the recruitment
deviations (such that mean recruitment is the median), we turn this off
(`bias_correct_pe = "none"`). However, `Rceattle` does predict the mean
rather than the median of catch and each index, by subtracting half the
observation variance from the log prediction, which we also do here
(`bias_correct_oe = 1`).

``` r

input_list <- Setup_Mod_Dim(
  n_pop = 1,
  years = years,
  ages = ages,
  lens = NA,
  n_regions = 1,
  n_sexes = 1,
  n_seas = 1,
  n_fish_fleets = 1,
  n_srv_fleets = n_srv,
  bias_correct_pe = "none", 
  bias_correct_oe = 1,
  verbose = FALSE
)
```

## Recruitment

Following the initialization of `input_list`, we can pass it into
`Setup_Mod_Rec` to parameterize recruitment dynamics. In the case of
Gulf of Alaska pollock, recruitment is parameterized as such:

1.  Mean recruitment at age 1, with no stock recruitment relationship
    assumed,
2.  In model 26a, recruitment deviations are independent
    (`RecDevs_model = "iid"`), with a single standard deviation that is
    estimated with the Laplace approximation,
3.  In model 26b, the distribution of the recruitment deviations is
    defined by the dsem arrows (`RecDevs_model = "dsem"`), which include
    the standard deviation of recruitment, so `sigmaR` is fixed here,
    and
4.  Spawning occurs in the middle of March.

The 1970 age structure is the one place where we do not reproduce
`Rceattle`. In both models, ages 2 to 10 in 1970 start from the unfished
equilibrium at mean recruitment, and are then scaled by a single value.
In `Rceattle`, this is the 1970 recruitment deviation, so one parameter
determines both the size of the 1970 year class and the abundance of
every older age in that year. To mimic this, ages 2 to 10 share a single
deviation of their own here, which is estimated without a penalty, so
the model has one more parameter than `Rceattle`.

``` r

rec_devs_model <- "iid"
sigmaR_spec <- "est_shared_all"
if(model_name == "26b") {
  rec_devs_model <- "dsem" # the arrows give the deviations their distribution
  sigmaR_spec <- "fix" # the standard deviation of recruitment is a line of the arrows
}

input_list <- Setup_Mod_Rec(
  input_list,
  rec_model = "mean_rec",
  RecDevs_model = rec_devs_model,
  sigmaR_spec = sigmaR_spec,
  sigmaR_switch = 1,
  do_rec_bias_ramp = 0,
  init_age_strc = "scalar_no_move",
  equil_init_age_strc = "stoch_shared_ages",
  init_age_devs_shared = c(1, 1, 1, 1, 1, 1, 1, 1, 1), # all init ages share 1 dev
  t_spawn = d$t_spawn
)
```

## Biological dynamics

Passing on the updated `input_list`, we can then parameterize the
biological dynamics of the model with `Setup_Mod_Biologicals`. Here,
weight at age (by year), maturity at age, and natural mortality at age
are all fixed inputs, where natural mortality declines with age but is
constant through time. The fishery and each survey also have their own
weight at age.

Note that `Rceattle` pools the youngest ages of two composition data
sets after ageing error has been applied, where age 1 of the fishery
compositions is added to age 2, and ages 1 and 2 of the Shelikof
compositions are added to age 3. Given that the pooling is applied to
the observed ages rather than the true ages, we give these two fleets
their own ageing error matrices (the assessment’s matrix with the pooled
columns added together), and supply the observed compositions pooled in
the same way. The other three surveys use the assessment’s ageing error
matrix as is.

``` r

input_list <- Setup_Mod_Biologicals(
  input_list,
  WAA = d$WAA,
  WAA_fish = d$WAA_fish,
  WAA_srv = d$WAA_srv,
  MatAA = d$MatAA,
  AgeingError = d$AgeingError,
  AgeingError_fish = d$AgeingError_fish,
  AgeingError_srv = d$AgeingError_srv,
  fit_lengths = 0,
  M_spec = "fix",
  Fixed_natmort = d$natmort
)
```

## Catch and fishing mortality

Catch is fit to with a lognormal likelihood and a small, fixed standard
deviation. Given that `Rceattle` estimates log fishing mortality for
each year without a penalty, we fix the log mean fishing mortality at
zero and estimate the annual deviations freely, such that the deviations
are the log fishing mortality in each year.

``` r

input_list <- Setup_Mod_Catch_and_F(
  input_list,
  ObsCatch = d$ObsCatch,
  UseCatch = d$UseCatch,
  Use_F_pen = 0,
  ln_F_mean_spec = "fix",
  sigmaC_spec = "fix",
  ln_sigmaC = array(log(d$catch_sd), dim = c(1, n_yrs, 1, 1))
)
```

## Fishery compositions

Fishery age compositions are fit to with a Dirichlet-multinomial
likelihood, with an estimated overdispersion parameter. Only ages 2 to
10 are fit to (`FishAgeComps_bins`), since age 1 is pooled into age 2.
There is no fishery index, and no length compositions are fit to.

``` r

input_list <- Setup_Mod_FishIdx_and_Comps(
  input_list,
  ObsFishIdx = array(NA, dim = c(1, n_yrs, 1, 1)),
  ObsFishIdx_SE = array(NA, dim = c(1, n_yrs, 1, 1)),
  UseFishIdx = array(0, dim = c(1, n_yrs, 1, 1)),
  ObsFishAgeComps = d$ObsFishAgeComps,
  UseFishAgeComps = d$UseFishAgeComps,
  ISS_FishAgeComps = d$ISS_FishAgeComps,
  ObsFishLenComps = array(NA, dim = c(1, n_yrs, 1, 1, 1, 1)),
  UseFishLenComps = array(0, dim = c(1, n_yrs, 1, 1)),
  ISS_FishLenComps = array(0, dim = c(1, n_yrs, 1, 1, 1)),
  fish_idx_type = "none",
  FishAgeComps_LikeType = "Dirichlet-Multinomial",
  FishLenComps_LikeType = "none",
  FishAgeComps_Type = "agg_Year_1-terminal_Fleet_1",
  FishLenComps_Type = "none_Year_1-terminal_Fleet_1",
  FishAgeComps_bins = list(2:10)
)
```

## Survey indices and compositions

In fleet order, the four surveys are the Shelikof Strait acoustic
survey, the NMFS bottom trawl survey, the ADF&G bottom trawl survey, and
the summer acoustic survey. Each survey has a biomass index with a
lognormal likelihood and year-specific standard deviations, and age
compositions with a Dirichlet-multinomial likelihood, each with its own
overdispersion parameter. The Shelikof compositions are fit to at ages 3
to 10, as described above, while the other three surveys are fit to at
all ages.

``` r

input_list <- Setup_Mod_SrvIdx_and_Comps(
  input_list,
  ObsSrvIdx = d$ObsSrvIdx,
  ObsSrvIdx_SE = d$ObsSrvIdx_SE,
  UseSrvIdx = d$UseSrvIdx,
  ObsSrvAgeComps = d$ObsSrvAgeComps,
  UseSrvAgeComps = d$UseSrvAgeComps,
  ISS_SrvAgeComps = d$ISS_SrvAgeComps,
  ObsSrvLenComps = array(NA, dim = c(1, n_yrs, 1, 1, 1, n_srv)),
  UseSrvLenComps = array(0, dim = c(1, n_yrs, 1, n_srv)),
  ISS_SrvLenComps = array(0, dim = c(1, n_yrs, 1, 1, n_srv)),
  srv_idx_type = c("biom", "biom", "biom", "biom"),
  SrvAgeComps_LikeType = c("Dirichlet-Multinomial", "Dirichlet-Multinomial", "Dirichlet-Multinomial", "Dirichlet-Multinomial"),
  SrvLenComps_LikeType = c("none", "none", "none", "none"),
  SrvAgeComps_Type = c("agg_Year_1-terminal_Fleet_1", "agg_Year_1-terminal_Fleet_2",
                       "agg_Year_1-terminal_Fleet_3", "agg_Year_1-terminal_Fleet_4"),
  SrvLenComps_Type = c("none_Year_1-terminal_Fleet_1", "none_Year_1-terminal_Fleet_2",
                       "none_Year_1-terminal_Fleet_3", "none_Year_1-terminal_Fleet_4"),
  SrvAgeComps_bins = list(3:10, NULL, NULL, NULL)
)
```

## Fishery selectivity

Fishery selectivity is double logistic (`dbllogist1`), which is the
product of an ascending and a descending logistic curve, each with an
age at 50% selectivity and a slope. The descending limb is constant
through time, while the ascending limb follows a random walk from 1971
onward, with 1970 as the base curve. For the ascending limb, the age at
50% selectivity changes by adding its deviation, so its step standard
deviation is in years of age, while the slope changes in proportion, so
its step standard deviation is on the log scale (`fish_sel_devs_pars`
and `fish_sel_devs_form`). Both standard deviations are fixed, and as in
`Rceattle`, the deviations are estimated as penalized fixed effects
rather than integrated out.

Each of the four selectivity parameters also has a prior. The two ages
at 50% selectivity have normal priors on their own scale
(`"par_normal"`), centered on a young age for the ascending limb and an
old age for the descending limb, while the two slopes have lognormal
priors. The means and standard deviations of all four are in the data
frame below.

``` r

fish_selex_prior <- data.frame(
  region = 1,
  fleet = 1,
  block = 1,
  sex = 1,
  par = c(1, 2, 3, 4), # ascending age at 50%, ascending slope, descending age at 50%, descending slope
  mu = c(0, exp(-1), 10, exp(-1)),
  sd = c(3, 1.5, 3, 1.5),
  type = c("par_normal", "par", "par_normal", "par")
)

input_list <- Setup_Mod_Fishsel_and_Q(
  input_list,
  fish_sel_model = "dbllogist1_Fleet_1",
  fish_sel_blocks = "none_Fleet_1",
  fish_q_blocks = "none_Fleet_1",
  fish_fixed_sel_pars_spec = "est_all",
  fish_q_spec = "fix",
  cont_tv_fish_sel = "rw_Fleet_1",
  fish_sel_devs_pars = list(1:2),
  fish_sel_devs_form = list(c("additive", "multiplicative", "multiplicative", "multiplicative")),
  fish_sel_devs_spec = "est_all",
  fishsel_pe_pars_spec = "fix",
  fishsel_dont_est_dev_first = 1,
  Use_fish_selex_prior = 1,
  fish_selex_prior = fish_selex_prior
)
```

## Survey selectivity and catchability

Given that the two acoustic surveys fully select young fish and older
fish progressively less, their selectivity is a descending logistic
curve, while the two bottom trawl surveys have an ascending logistic
curve. The Shelikof index does not include ages 1 and 2, so selectivity
at these ages is set to zero (`srv_sel_zero_bins`). Each curve has the
same priors as the corresponding limb of the fishery curve.

Note that the two models scale selectivity differently, which affects
catchability. `Rceattle` divides each selectivity curve by its value at
a reference age, while `SPoRC` does not, so catchability in `SPoRC` is
`Rceattle`’s catchability divided by the value of the curve at the
reference age (and similarly for fishing mortality and the fishery curve
at age 7). The predicted indices and catches are the same either way.
However, this does matter for the informative lognormal prior on NMFS
bottom trawl catchability, which `Rceattle` applies to catchability at
age 10. Thus, we divide the center of the prior by the value of the
curve at age 10 at `Rceattle`’s estimate, which is exact at that
estimate and a close approximation near it, given that the curve is
nearly 1 at age 10.

Catchability of the Shelikof and ADF&G surveys varies annually. Both are
specified as `"dsem"`, such that the annual deviations are defined by
the dsem arrows in the next section, and the standard deviation and
correlation in `Setup_Mod_Srvsel_and_Q` are fixed, since they are not
used. The ADF&G deviations are estimated from 1971 onward, with the 1970
deviation at zero, so that the catchability parameter is the 1970
catchability.

``` r

# figure out survey's curve at Rceattle's reference age
srv_limb <- c(1, -1, -1, 1) # 1 for a descending curve, -1 for an ascending one
srv_ref_value <- 1 / (1 + exp(srv_limb * exp(rce$srv_sel_pars[, "log_slope"]) * (d$srv_sel_ref_age - rce$srv_sel_pars[, "age50"])))

srv_q_prior <- data.frame(
  region = 1,
  block = 1,
  fleet = 2,
  mu = d$srv_q_prior_mean / srv_ref_value[2],
  sd = d$srv_q_prior_sd
)

srv_selex_prior <- data.frame(
  region = 1,
  block = 1,
  sex = 1,
  fleet = c(1, 1, 2, 2, 3, 3, 4, 4),
  par = c(1, 2, 1, 2, 1, 2, 1, 2), # age at 50% then slope
  mu = c(10, exp(-1), 0, exp(-1), 0, exp(-1), 10, exp(-1)),
  sd = c(3, 1.5, 3, 1.5, 3, 1.5, 3, 1.5),
  type = c("par_normal", "par", "par_normal", "par", "par_normal", "par", "par_normal", "par")
)

input_list <- Setup_Mod_Srvsel_and_Q(
  input_list,
  srv_sel_model = c("desclogist1_Fleet_1", "logist1_Fleet_2", "logist1_Fleet_3", "desclogist1_Fleet_4"),
  srv_sel_blocks = c("none_Fleet_1", "none_Fleet_2", "none_Fleet_3", "none_Fleet_4"),
  srv_q_blocks = c("none_Fleet_1", "none_Fleet_2", "none_Fleet_3", "none_Fleet_4"),
  srv_fixed_sel_pars_spec = c("est_all", "est_all", "est_all", "est_all"),
  srv_q_spec = c("est_all", "est_all", "est_all", "est_all"),
  cont_tv_srv_sel = c("none_Fleet_1", "none_Fleet_2", "none_Fleet_3", "none_Fleet_4"),
  srv_sel_zero_bins = list(1:2, NULL, NULL, NULL),
  srv_q_model = c("dsem", "none", "dsem", "none"),
  sigma_srv_q_spec = "fix",
  srv_q_rho_spec = "fix",
  srv_q_re_years = list(NULL, NULL, 2:n_yrs, NULL),
  Use_srv_q_prior = 1,
  srv_q_prior = srv_q_prior,
  Use_srv_selex_prior = 1,
  srv_selex_prior = srv_selex_prior,
  t_srv = d$t_srv
)
```

## Catchability and recruitment through a dsem

Shelikof survey catchability varies annually with a covariate (`Qcov`).
In `Rceattle`, this is its own term, outside of its dsem. In `SPoRC`,
covariates enter a process through `Setup_Mod_DSEM`, so we specify the
same model with four dsem arrows. The first two arrows specify that the
series measured by `Qcov` follows an AR1 process, and the third
specifies that the Shelikof deviation in log catchability is `beta_q`
times that series (such that a positive `beta_q` means catchability is
higher in years when `Qcov` is above its mean). The fourth arrow gives
the catchability deviation a standard deviation of zero, so that it is
exactly `beta_q` times the series. `Qcov` uses the `"gaussian_fixed_sd"`
family, where each observed value is treated as a measurement of the
series with a small, known error (supplied in `dsem_fixed_sd`).

The ADF&G catchability deviations follow a random walk with a fixed step
standard deviation, which are the last two arrows (a path of 1 from the
series to itself a year later, and its standard deviation).

``` r

dsem_arrows <- c(
  "Qcov -> Qcov, 1, rho_q", # the series Qcov measures, correlated from year to year
  "Qcov <-> Qcov, 0, sd_q", # and its innovation sd
  "Qcov -> srv_q_Region_1_Fleet_1, 0, beta_q", # Shelikof log q deviation is beta_q times that series
  "srv_q_Region_1_Fleet_1 <-> srv_q_Region_1_Fleet_1, 0, NA, 0", # exactly, with no noise of its own
  "srv_q_Region_1_Fleet_3 -> srv_q_Region_1_Fleet_3, 1, NA, 1", # ADF&G log q deviation, a random walk
  "srv_q_Region_1_Fleet_3 <-> srv_q_Region_1_Fleet_3, 0, NA, 0.05" # with a step sd fixed at 0.05
)
dsem_data <- data.frame(year = years, Qcov = d$Qcov)
dsem_family <- c(Qcov = "gaussian_fixed_sd") # Qcov measures its series with a known error
dsem_fixed_sd <- data.frame(year = years, Qcov = 0.02) # the sd of that error
dsem_mu_spec <- "zero" # mean stays at zero
```

Model 26b adds the ten ecosystem time series and recruitment. Each
series has a path to itself a year later, so that years without
observations are informed by the years around them, and the remaining
arrows are the causal paths from the assessment. Spring sea surface
temperature, the summer abundance of offshore young of the year, and
their condition each have a path to recruitment a year later, while the
other series either affect recruitment through those three or are not
linked to it. The arrow `rec <-> rec` is the standard deviation of
recruitment not explained by the paths, which replaces the recruitment
standard deviation in model 26a. Each series is treated as known in the
years it was observed and as a random effect in the years it was not,
and the mean of each series is estimated, as in `Rceattle`.

``` r

if(model_name == "26b") {

  dsem_arrows <- c(
    dsem_arrows,
    "Spr_SST -> Spr_SST, 1, AR_SST",
    "Wind_NS -> Wind_NS, 1, AR_Wind",
    "Sum_LCopepod_Shelikof -> Sum_LCopepod_Shelikof, 1, AR_Cope",
    "Sum_Euph_Kodiak -> Sum_Euph_Kodiak, 1, AR_Euph",
    "Spr_Larvae_Shelikof -> Spr_Larvae_Shelikof, 1, AR_larvae",
    "Sum_OffYOY_Cond_Shelikof -> Sum_OffYOY_Cond_Shelikof, 1, AR_CondOffYOY",
    "Sum_OffYOY_Shelikof -> Sum_OffYOY_Shelikof, 1, AR_OffYOY",
    "Sum_NearYOY_Kodiak -> Sum_NearYOY_Kodiak, 1, AR_NearYOY",
    "Sum_Juv_EuphDiet -> Sum_Juv_EuphDiet, 1, AR_JuvEuphDiet",
    "Fal_Adult_Cond_Fishery -> Fal_Adult_Cond_Fishery, 1, AR_CondAd",
    "rec <-> rec, 0, sigmaR, 1",
    "Sum_Euph_Kodiak -> Fal_Adult_Cond_Fishery, 0, Euph_to_CondAd",
    "Fal_Adult_Cond_Fishery -> Spr_Larvae_Shelikof, 1, CondAd_to_Larvae",
    "Wind_NS -> Spr_Larvae_Shelikof, 0, Wind_to_Larvae",
    "Spr_Larvae_Shelikof -> Sum_OffYOY_Shelikof, 0, Larvae_to_OffYOY",
    "Sum_OffYOY_Shelikof <-> Sum_NearYOY_Kodiak, 0, OffYOY_to_NearYOY",
    "Sum_OffYOY_Shelikof -> rec, 1, offYOY_to_R",
    "Spr_SST -> rec, 1, SST_to_R",
    "Spr_SST -> Sum_OffYOY_Cond_Shelikof, 0, SST_to_CondYOY",
    "Sum_OffYOY_Cond_Shelikof -> rec, 1, CondYOY_to_R"
  )
  dsem_data <- cbind(dsem_data, d$covariates[, -1])
  dsem_family[names(d$covariates)[-1]] <- "fixed" # the ten series are known in the years they were observed
  dsem_mu_spec <- names(d$covariates)[-1] # the ten series whose means are estimated

} # end if 26b

input_list <- Setup_Mod_DSEM(
  input_list,
  dsem_arrows = dsem_arrows,
  dsem_data = dsem_data,
  dsem_family = dsem_family,
  dsem_fixed_sd = dsem_fixed_sd,
  dsem_mu_spec = dsem_mu_spec
)
```

## Weighting

Lastly, all likelihood components are given a weight of 1, except for
the initial age deviation, which is given a weight of zero so that the
deviation shared by ages 2 to 10 in 1970 is not penalized. `Rceattle`
adds a small constant to both the observed and expected compositions,
and nothing to the indices, so we use the same constants here.

``` r

input_list <- Setup_Mod_Weighting(
  input_list,
  Wt_Catch = 1,
  Wt_FishIdx = 1,
  Wt_SrvIdx = 1,
  Wt_Rec = 1,
  Wt_Init_Rec = 0,
  Wt_F = 1,
  Wt_Tagging = 0,
  addtocomp = d$comp_offset,
  comp_const_obs = 1,
  addtosrvidx = 0,
  addtofishidx = 0
)
```

## Differences from Rceattle

Although the setup above follows `Rceattle`, there are a few minor
differences between the two models, which are listed below.

| Part of the model | In `Rceattle` | Here |
|----|----|----|
| 1970 age structure | Ages 2 to 10 are scaled by the 1970 recruitment deviation | Ages 2 to 10 share a deviation of their own, without a penalty, which is one more parameter |
| Priors on the Dirichlet-multinomial parameters | A normal prior with a mean of 0 and a standard deviation of 2 on the log of each fleet’s parameter | No prior |
| Prior on the NMFS bottom trawl catchability | On catchability at age 10, so that its center moves with the selectivity curve | The center is divided by the curve’s value at age 10 at `Rceattle`’s estimate, 0.989, and stays there |
| First year of the Shelikof catchability series | The stationary variance of the AR1 process | The innovation variance, which is smaller by about a factor of $`1 - \rho^2`$, about 0.84 |

## Starting at the Rceattle estimate

We are finally done with the setup! Before fitting the model, we set the
starting values at `Rceattle`’s estimate, which shortens the fit but
does not change where it ends up. Most values can be passed in directly,
and the shared 1970 deviation starts at the 1970 recruitment deviation
(which is the value `Rceattle` gives it). The selectivity deviations are
input on the scales described above, and the two fixed step standard
deviations are also set here.

``` r

input_list$par$ln_global_R0 <- rce$ln_R0
input_list$par$ln_sigmaR[] <- log(rce$sigmaR)
input_list$par$ln_RecDevs[1, 1, ] <- rce$rec_dev
input_list$par$ln_InitDevs[1, 1, , 1] <- rce$rec_dev[1]

# fishery curve, and the annual deviations of its ascending limb
fish_sel <- rce$fish_sel_pars
fish_walk <- rce$fish_sel_walk
input_list$par$fish_fixed_sel_pars[1, , 1, 1, 1] <- c(log(fish_sel["asc_age50"]), fish_sel["asc_log_slope"],
                                                      log(fish_sel["desc_age50"]), fish_sel["desc_log_slope"])
input_list$par$ln_fishsel_devs[1, , 1, 1, 1] <- fish_walk[, "age50"] # added to the age at 50%
input_list$par$ln_fishsel_devs[1, , 2, 1, 1] <- fish_walk[, "log_slope"] # added to the log slope
input_list$par$fishsel_pe_pars[1, 1, 1, 1] <- log(0.2) # step sd of the age at 50%, in years of age
input_list$par$fishsel_pe_pars[1, 2, 1, 1] <- log(0.05) # step sd of the log slope

ref_age <- d$fish_sel_ref_age
asc_ref <- 1 / (1 + exp(-exp(fish_sel["asc_log_slope"] + fish_walk[, "log_slope"]) * (ref_age - fish_sel["asc_age50"] - fish_walk[, "age50"])))
desc_ref <- 1 / (1 + exp(exp(fish_sel["desc_log_slope"]) * (ref_age - fish_sel["desc_age50"])))
input_list$par$ln_F_mean[] <- 0
input_list$par$ln_F_devs[1, , 1, 1] <- rce$log_F - log(asc_ref * desc_ref)

input_list$par$srv_fixed_sel_pars[1, 1, 1, 1, ] <- log(rce$srv_sel_pars[, "age50"])
input_list$par$srv_fixed_sel_pars[1, 2, 1, 1, ] <- rce$srv_sel_pars[, "log_slope"]
input_list$par$ln_srv_q[1, 1, ] <- rce$log_q - log(srv_ref_value)
input_list$par$ln_srv_q_devs[1, , ] <- rce$q_dev

input_list$par$ln_FishAge_theta_agg[] <- rce$log_theta_fish
input_list$par$ln_SrvAge_theta_agg[] <- rce$log_theta_srv
```

Starting values for the dsem parameters are set by name. `Rceattle`
reports the marginal standard deviation and correlation of the series
measured by `Qcov`, and the effect of that series on log catchability.
Thus, the innovation standard deviation of the series is the marginal
standard deviation times $`\sqrt{1 - \rho^2}`$, where $`\rho`$ is the
correlation, and the series itself starts at `Rceattle`’s estimate. Note
that `Rceattle` also allows the standard deviations in the dsem to be
negative (since only their square enters the model), so we take absolute
values before taking the log.

``` r

dsem_start <- c(rho_q = rce$q_rho,
                sd_q = rce$q_sigma * sqrt(1 - rce$q_rho^2),
                beta_q = rce$q_beta)
if(model_name == "26b") dsem_start <- c(dsem_start, rce$dsem_beta)

dsem_model <- input_list$data$dsem_model
input_list$par$dsem_beta[] <- dsem_start[dsem_model$beta_names]
input_list$par$ln_dsem_sd[] <- log(abs(dsem_start[dsem_model$ln_sd_names]))
input_list$par$dsem_x[, match("Qcov", dsem_model$variables)] <- rce$qcov_latent # the series Qcov measures

if(model_name == "26b") {
  cov_names <- names(d$covariates)[-1]
  input_list$par$dsem_mu[match(cov_names, dsem_model$variables)] <- rce$dsem_mu[cov_names]
}
```

## Fitting and comparison

Now, we can fit the model with `fit_model`, where the recruitment
deviations, the ADF&G catchability deviations, and the latent values of
the dsem (the series measured by `Qcov`, and the other ecosystem series
in years they were not observed) are integrated out.

``` r

re_names <- c("ln_RecDevs", "ln_srv_q_devs", "dsem_x")
fit <- fit_model(input_list$data, input_list$par, input_list$map, random = re_names,
                 do_optim = TRUE, newton_loops = 3, silent = TRUE)
sd_rep <- RTMB::sdreport(fit)
```

Both fits end with a negligible gradient and a positive definite
Hessian, and each has one more fixed effect than `Rceattle` (the shared
1970 deviation). The table below shows the number of parameters in each
fit and the largest differences from `Rceattle`.

| Quantity | Model 26a | Model 26b |
|----|----|----|
| Fixed effects, `SPoRC` and `Rceattle` | 196 and 195 | 235 and 234 |
| Random effects | 170 | 528 |
| Recruitment standard deviation, `SPoRC` and `Rceattle` | 1.006 and 1.004 | 0.651 and 0.651 |
| Spawning biomass, largest difference in any year | 1.06% (1971) | 5.68% (1971) |
| Spawning biomass, largest difference from 1980 | 0.12% | 0.57% |
| Spawning biomass, largest difference from 1997 | 0.07% | 0.14% |
| Recruitment, largest difference in any year | 4.45% (1970) | 11.60% (1970) |
| Recruitment, largest difference from 1980 | 0.30% | 0.34% |

![Spawning biomass and recruitment from SPoRC, with 95% intervals, and
from Rceattle for model 26a, left, and the percent difference,
right.](figures/al_goa_pollock_ts_26a.png)

Spawning biomass and recruitment from SPoRC, with 95% intervals, and
from Rceattle for model 26a, left, and the percent difference, right.

![Spawning biomass and recruitment from SPoRC, with 95% intervals, and
from Rceattle for model 26b, left, and the percent difference,
right.](figures/al_goa_pollock_ts_26b.png)

Spawning biomass and recruitment from SPoRC, with 95% intervals, and
from Rceattle for model 26b, left, and the percent difference, right.

Most of the differences are in the 1970s, and are due to the 1970 age
structure. In model 26a, the shared deviation for ages 2 to 10 and the
1970 recruitment deviation are estimated to be close to each other, and
close to the single value `Rceattle` estimates for both, so spawning
biomass only differs slightly in the first few years. In model 26b, the
two deviations are further apart, with the older ages lower and the 1970
year class higher than `Rceattle`’s single value, so the difference in
spawning biomass is larger at the start and declines as those cohorts
leave the population. As a check, we refit both models in a development
version of `SPoRC` with the 1970 ages tied to the 1970 recruitment
deviation, which brought spawning biomass and recruitment to within a
fraction of a percent of `Rceattle` in every year. The differences after
the 1970s are of a similar size, and likely reflect the other three
differences listed in the “Differences from Rceattle” table.

Catchability also agrees closely, where the correlation of the Shelikof
deviations and the effect of the covariate are the same in both models
to three decimal places. Note that catchability is shown at each
survey’s reference age, so that the two models are on the same scale.

![Catchability of the Shelikof Strait survey, left, and the ADF&G
survey, right, from SPoRC and Rceattle for model 26a, at each survey’s
reference age. Points are the Shelikof catchability implied by the
covariate in the years it was observed.](figures/al_goa_pollock_q.png)

Catchability of the Shelikof Strait survey, left, and the ADF&G survey,
right, from SPoRC and Rceattle for model 26a, at each survey’s reference
age. Points are the Shelikof catchability implied by the covariate in
the years it was observed.

For model 26b, all path coefficients and standard deviations of the dsem
are nearly identical to `Rceattle`’s estimates. Recruitment increases
with the offshore abundance of young of the year, and decreases with
spring sea surface temperature and the condition of young of the year,
each a year later. The intervals are wide (see the figures below), given
that most of the series are observed in only a few years, and of the
three paths into recruitment, only the path from offshore young of the
year is clearly different from zero.

![The dsem of model 26b as estimated by SPoRC. An arrow is a path with
its estimate beside it, blue when positive and red when negative, solid
for an effect in the same year and dashed for an effect a year later,
and the gray arrow is a covariance. Each box gives a series and its own
year to year path (AR), and for recruitment the standard deviation the
paths leave unexplained. YOY is young of the year and SST is sea surface
temperature.](figures/al_goa_pollock_dag_26b.png)

The dsem of model 26b as estimated by SPoRC. An arrow is a path with its
estimate beside it, blue when positive and red when negative, solid for
an effect in the same year and dashed for an effect a year later, and
the gray arrow is a covariance. Each box gives a series and its own year
to year path (AR), and for recruitment the standard deviation the paths
leave unexplained. YOY is young of the year and SST is sea surface
temperature.

![Each path of the dsem of model 26b from SPoRC, with its 95% interval,
and from Rceattle: the paths between series, top, and each series’ own
year to year path, bottom.](figures/al_goa_pollock_effects_26b.png)

Each path of the dsem of model 26b from SPoRC, with its 95% interval,
and from Rceattle: the paths between series, top, and each series’ own
year to year path, bottom.

## References

Adams, G. D., Holsman, K. K., Barbeaux, S. J., Dorn, M. W., Ianelli, J.
N., Spies, I., Stewart, I. J., Punt, A. E. 2022. An ensemble approach to
understand predation mortality for groundfish in the Gulf of Alaska.
Fisheries Research 251: 106303.

Champagnat, J., Monnahan, C. C., Sullivan, J. Y., Thorson, J. T.,
Shotwell, S. K., Rogers, L., Punt, A. E. 2026. Causal models as a
scientific framework for next-generation ecosystem and climate-linked
stock assessments. Fish and Fisheries 27: 942-959.

Monnahan, C., Adams, G., Lauffenberger, N. 2026. Gulf of Alaska pollock
model updates. Alaska Fisheries Science Center, September 2026.

Thorson, J. T., Andrews, A. G., Essington, T. E., Large, S. I. 2024.
Dynamic structural equation models synthesize ecosystem dynamics
constrained by ecological mechanisms. Methods in Ecology and Evolution
15: 744-755.
