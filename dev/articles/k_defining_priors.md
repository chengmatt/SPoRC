# Defining Priors

In some cases, prior information might be available for use to inform
model estimation. Priors can either serve as informative priors that
have a strong influence on model estimation (e.g., natural mortality,
catchability), but can also serve as regularizing priors that help
stabilize model estimation. These regularizing priors can be helpful
particularly for stabilizing tag reporting, movement, and selectivity
parameters because some parameters are not well informed by data (e.g.,
slope of selectivity when it approaches infinity) such that the gradient
is zero with respect to the likelihood surface.

In `SPoRC`, priors can be placed on several parameters. These include:

1.  Steepness,
2.  Natural Mortality,
3.  Catchability,
4.  Selectivity,
5.  Movement,
6.  Tag Reporting Rates,
7.  Recruitment Regional, Seasonal Proportions, and R0,
8.  Stray rates

Two penalties are also covered here (selectivity smoothness penalties
and a stock-recruitment curve fitted to the recruitment series), which
are specified without a `Use_*_prior` toggle or a dataframe of
hyperparameters.

In the following, we will demonstrate how priors can be specified for
each of these parameters. For further mathematical details on the
formulation of these priors, refer to the vignette describing model
equations.

Let us first load in any required packages, data we may use, and define
model dimensions.

``` r

library(SPoRC)
#> Loading required package: RTMB
data("sgl_rg_sable_data")

input_list <- Setup_Mod_Dim(years = seq_along(sgl_rg_sable_data$years),
                            ages = seq_along(sgl_rg_sable_data$ages),
                            lens = seq(41, 99, 2),
                            n_regions = 1,
                            n_sexes = sgl_rg_sable_data$n_sexes,
                            n_fish_fleets = sgl_rg_sable_data$n_fish_fleets,
                            n_srv_fleets = sgl_rg_sable_data$n_srv_fleets,
                            n_seas = 1,
                            n_pop = sgl_rg_sable_data$n_pop,
                            verbose = TRUE)
#> bias_correct_pe = 'rec': the recruitment and initial age deviations are centered on minus half their marginal variance; the numbers at age state is not. The bias ramp still scales the recruitment part.
#> Number of Years: 65
#> Number of Seasons: 1
#> Duration of season 1: 1
#> Number of Projection Years for Dev Pars: 0
#> Number of Regions: 1
#> Number of Populations: 1
#> Number of Age Bins: 30
#> Number of Length Bins: 30
#> Number of Sexes: 2
#> Number of Fishery Fleets: 2
#> Number of Survey Fleets: 3
```

## Steepness

To specify priors on the steepness of a Beverton-Holt stock-recruitment
relationship, we use the `Setup_Mod_Rec` function. First, we define a
dataframe that includes the population (`pop`), region, mean (`mu`), and
standard deviation (`sd`) of the steepness prior. These values are
specified in normal space but are internally transformed to a beta
distribution bounded between 0.2 and 1. To activate steepness priors,
set `Use_h_prior = 1` and provide the dataframe to the `h_prior`
argument:

``` r

steepness_prior <- data.frame(
  pop    = 1,   # population 1
  region = 1,   # region 1
  mu     = 0.6, # prior mean
  sd     = 0.2  # prior sd
)

input_list <- Setup_Mod_Rec(
  input_list = input_list,
  rec_model = "bh_rec",
  Use_h_prior = 1,
  h_prior = steepness_prior,
  h_spec = "est_shared_pop_r"
)
#> Initialization F is fixed as a proportion of the mean F (moves with ln_F_mean).
#> Recruitment is specified as: bh_rec
#> Recruitment Density Dependence is specified as: global
#> Recruitment and SSB lag is specified as: 1
#> Unfished spawning biomass per recruit uses biologicals from year 1.
#> Recruitment regional proportion priors are: Not Used
#> Recruitment seasonal proportion priors are: Not Used
#> Recruitment seasonal proportions is: fix
#> Stray rates for population 1 specified with 1 block(s).
#> Stray rate prior is: Not Used
#> Steepness priors are: Used
#> Sex Ratios specified with 1 block for population 1 and region 1
#> Recruitment Bias Ramp is: Off
#> Initial Age Structure is: Movement and Matrix Geometric Series
#> Recruitment deviations for every year are estimated
#> Spawning season occurs in season 1
#> RecDevs_model is specified as: iid
#> ln_global_R0 is specified as: est
#> Recruitment deviation penalty is centered on: fixed
#> Deviations of the recruitment seasonal proportions are: none
#> Recruitment Variability is specified as: est_all
#> Initial Age Deviations is stochastic for all ages, but the plus group follows equilibrium calculations.
#> Recruitment Deviations is estimated for all dimensions
#> RecDevs_rho is specified as: fix
#> Steepness is specified as: est_shared_pop_r
#> Sex ratio is specified as: fix
#> Stray rates fixed (n_pop == 1, straying not applicable).
```

In a spatial model where region-specific steepness priors are required,
the prior dataframe can include multiple entries. Each row corresponds
to a population-region combination along with its associated mean and
standard deviation:

``` r

steepness_prior <- data.frame(
  pop    = 1,
  region = c(1, 2, 3),
  mu     = c(0.6, 0.8, 0.3),
  sd     = c(0.2, 0.2, 0.2)
)

steepness_prior
#>   pop region  mu  sd
#> 1   1      1 0.6 0.2
#> 2   1      2 0.8 0.2
#> 3   1      3 0.3 0.2
```

## Natural Mortality

To define natural mortality priors, we use the `Setup_Mod_Biologicals`
function. Setting `Use_M_prior = 1` activates the prior, and a dataframe
of values is provided via the `M_prior` argument. Each row corresponds
to a specific combination of population, region, year, age, and sex
blocks, along with their associated mean and standard deviation.

``` r

M_prior <- data.frame(
  popblk    = 1,
  regionblk = 1,
  yearblk   = 1,
  ageblk    = 1,
  sexblk    = c(1, 2),
  mu        = 0.085,
  sd        = 0.1
)

input_list <- Setup_Mod_Biologicals(
  input_list = input_list,
  WAA          = sgl_rg_sable_data$WAA,
  MatAA        = sgl_rg_sable_data$MatAA,
  AgeingError  = as.matrix(sgl_rg_sable_data$age_error),
  SizeAgeTrans = sgl_rg_sable_data$SizeAgeTrans,
  Use_M_prior  = 1,
  M_prior      = M_prior,
  M_spec       = "est_ln_M",
  M_sexblk_spec = list(1, 2)
)
#> Length Composition data are: Not Used
#> Natural Mortality priors are: Used
#> WAA_fish was specified at NULL. Using the spawning WAA for WAA_fish
#> WAA_srv was specified at NULL. Using the spawning WAA for WAA_srv
#> Ageing Error is specified to be time-invariant
#> Natural Mortality specified as: est_ln_M
#> Natural Mortality Population Blocks is specified as: 1
#> Natural Mortality Region Blocks is specified as: 1
#> Natural Mortality Year Blocks is specified as: 1
#> Natural Mortality Season Blocks is specified as: 1
#> Natural Mortality Age Blocks is specified as: 1
#> Natural Mortality Sex Blocks is specified as: 2
```

## Catchability

Defining catchability priors for the fishery and survey follows the same
process. For demonstration purposes, the following section will
illustrate how catchability priors can be defined for the survey using
the `Setup_Mod_Srvsel_and_Q` function. A dataframe of catchability
priors is first defined that determines the region, fleet, and block to
which the prior is applied. The dataframe also includes columns defining
the mean (`mu`) and standard deviation (`sd`) of the catchability prior.
These priors are provided in normal space, but are internally
transformed to a lognormal density. Setting `Use_srv_q_prior = 1`
activates the prior.

``` r

srv_q_prior <- data.frame(
  region = 1,
  fleet  = c(1, 2, 3),
  block  = 1,
  mu     = c(6, 0.5, 4),
  sd     = c(0.1, 0.35, 0.1)
)

srv_q_prior
#>   region fleet block  mu   sd
#> 1      1     1     1 6.0 0.10
#> 2      1     2     1 0.5 0.35
#> 3      1     3     1 4.0 0.10

input_list <- Setup_Mod_Srvsel_and_Q(
  input_list = input_list,
  cont_tv_srv_sel        = c("none_Fleet_1", "none_Fleet_2", "none_Fleet_3"),
  srv_sel_blocks         = c("none_Fleet_1", "none_Fleet_2", "none_Fleet_3"),
  srv_sel_model          = c("logist1_Fleet_1", "exponential_Fleet_2", "logist1_Fleet_3"),
  srv_q_blocks           = c("none_Fleet_1", "none_Fleet_2", "none_Fleet_3"),
  srv_fixed_sel_pars_spec = c("est_all", "est_all", "est_all"),
  srv_q_spec             = c("est_all", "est_all", "est_all"),
  Use_srv_q_prior        = 1,
  srv_q_prior            = srv_q_prior
)
#> Survey Catchability priors are: Used
#> Survey Selectivity priors are: Not Used
#> Survey Selectivity is aged-based.
#> Continuous survey time-varying selectivity specified as: none for survey fleet 1
#> Continuous survey time-varying selectivity specified as: none for survey fleet 2
#> Continuous survey time-varying selectivity specified as: none for survey fleet 3
#> Survey Selectivity Time Blocks for survey 1 is specified at: 1
#> Survey Selectivity Time Blocks for survey 2 is specified at: 1
#> Survey Selectivity Time Blocks for survey 3 is specified at: 1
#> Survey selectivity functional form specified as:logist1 for survey fleet 1
#> Survey selectivity functional form specified as:exponential for survey fleet 2
#> Survey selectivity functional form specified as:logist1 for survey fleet 3
#> Survey Catchability Time Blocks for survey 1 is specified at: 1
#> Survey Catchability Time Blocks for survey 2 is specified at: 1
#> Survey Catchability Time Blocks for survey 3 is specified at: 1
#> Survey Catchability for survey fleet 1 is: estimated
#> Survey Catchability for survey fleet 2 is: estimated
#> Survey Catchability for survey fleet 3 is: estimated
#> srv_fixed_sel_pars_spec is specified as: est_all for survey fleet 1
#> srv_fixed_sel_pars_spec is specified as: est_all for survey fleet 2
#> srv_fixed_sel_pars_spec is specified as: est_all for survey fleet 3
#> srv_q_spec is specified as: est_all for survey fleet 1
#> srv_q_spec is specified as: est_all for survey fleet 2
#> srv_q_spec is specified as: est_all for survey fleet 3
#> Catchability deviations for survey fleet 1 are: none
#> Catchability deviations for survey fleet 2 are: none
#> Catchability deviations for survey fleet 3 are: none
```

## Selectivity

Defining selectivity priors for the fishery and survey follows the same
process. Here, we will focus on defining selectivity priors for the
survey for brevity, using the `Setup_Mod_Srvsel_and_Q` function. We
first define a dataframe with the following columns: `region`, `par`,
`block`, `sex`, `fleet`, `mu`, and `sd`, which defines the region,
parameter, time block, sex, and fleet combination to apply the prior to.
Given the complexity of the number of selectivity parameters that can be
estimated across model partitions (regions, sexes, blocks, and fleets),
users will need to be cautious about how the selectivity prior dataframe
is defined to ensure they are correctly applied.

In the following, we will apply priors to the logistic selectivity
parameters for both sexes in fleet 1, and priors to the power parameter
describing exponential selectivity in fleet 2.

``` r

srv_selex_prior <- data.frame(
  region = 1,
  par    = c(1, 2, 1, 2, 1, 1),
  sex    = c(1, 1, 2, 2, 1, 2),
  fleet  = c(1, 1, 1, 1, 2, 2),
  block  = 1,
  mu     = rep(0, 6),
  sd     = rep(5, 6)
)

srv_selex_prior
#>   region par sex fleet block mu sd
#> 1      1   1   1     1     1  0  5
#> 2      1   2   1     1     1  0  5
#> 3      1   1   2     1     1  0  5
#> 4      1   2   2     1     1  0  5
#> 5      1   1   1     2     1  0  5
#> 6      1   1   2     2     1  0  5
```

In the example provided above, the first row of the dataframe indicates
that a prior is applied to region 1, parameter 1, sex 1, fleet 1, and
block 1, which corresponds to the $`b_{50}`$ parameter for logistic
selectivity specified for the first survey fleet. The last row indicates
that a prior is applied to region 1, parameter 1, sex 2, fleet 2, and
block 1, which corresponds to the male $`\phi`$ power parameter for
exponential selectivity specified for the second survey fleet.

Next, we can activate selectivity priors by setting
`Use_srv_selex_prior = 1` and providing the associated selectivity prior
dataframe to `srv_selex_prior`.

``` r

input_list <- Setup_Mod_Srvsel_and_Q(
  input_list = input_list,
  cont_tv_srv_sel         = c("none_Fleet_1", "none_Fleet_2", "none_Fleet_3"),
  srv_sel_blocks          = c("none_Fleet_1", "none_Fleet_2", "none_Fleet_3"),
  srv_sel_model           = c("logist1_Fleet_1", "exponential_Fleet_2", "logist1_Fleet_3"),
  srv_q_blocks            = c("none_Fleet_1", "none_Fleet_2", "none_Fleet_3"),
  srv_fixed_sel_pars_spec = c("est_all", "est_all", "est_all"),
  srv_q_spec              = c("est_all", "est_all", "est_all"),
  Use_srv_selex_prior     = 1,
  srv_selex_prior         = srv_selex_prior
)
#> Survey Catchability priors are: Not Used
#> Survey Selectivity priors are: Used
#> Survey Selectivity is aged-based.
#> Continuous survey time-varying selectivity specified as: none for survey fleet 1
#> Continuous survey time-varying selectivity specified as: none for survey fleet 2
#> Continuous survey time-varying selectivity specified as: none for survey fleet 3
#> Survey Selectivity Time Blocks for survey 1 is specified at: 1
#> Survey Selectivity Time Blocks for survey 2 is specified at: 1
#> Survey Selectivity Time Blocks for survey 3 is specified at: 1
#> Survey selectivity functional form specified as:logist1 for survey fleet 1
#> Survey selectivity functional form specified as:exponential for survey fleet 2
#> Survey selectivity functional form specified as:logist1 for survey fleet 3
#> Survey Catchability Time Blocks for survey 1 is specified at: 1
#> Survey Catchability Time Blocks for survey 2 is specified at: 1
#> Survey Catchability Time Blocks for survey 3 is specified at: 1
#> Survey Catchability for survey fleet 1 is: estimated
#> Survey Catchability for survey fleet 2 is: estimated
#> Survey Catchability for survey fleet 3 is: estimated
#> srv_fixed_sel_pars_spec is specified as: est_all for survey fleet 1
#> srv_fixed_sel_pars_spec is specified as: est_all for survey fleet 2
#> srv_fixed_sel_pars_spec is specified as: est_all for survey fleet 3
#> srv_q_spec is specified as: est_all for survey fleet 1
#> srv_q_spec is specified as: est_all for survey fleet 2
#> srv_q_spec is specified as: est_all for survey fleet 3
#> Catchability deviations for survey fleet 1 are: none
#> Catchability deviations for survey fleet 2 are: none
#> Catchability deviations for survey fleet 3 are: none
```

### Selectivity smoothness penalties

In addition to priors on selectivity parameters, `SPoRC` can penalize
the shape of the realized selectivity curve. These penalties act on
$`\log(\text{Sel})`$ after all transformations, such that they apply to
any functional form. Note that these penalties are specified in
`Setup_Mod_Weighting`, and if passed to `Setup_Mod_Fishsel_and_Q` or
`Setup_Mod_Srvsel_and_Q` instead, they are read as starting values and
every penalty evaluates to zero.

Penalties for fishery, retention, and survey selectivity are specified
with `fish_sel_pen_wts`, `ret_sel_pen_wts`, and `srv_sel_pen_wts`, which
each take one named list per fleet, or a single named list shared across
all fleets. Six penalty terms are available, and any term that is not
specified is set to zero:

| Term | Penalizes |
|----|----|
| `smooth_bin_curve` | Second differences across bins (curvature) |
| `smooth_bin_diff` | First differences across bins (in both directions) |
| `smooth_yr_diff` | First differences between years (random walk) |
| `smooth_yr_curve` | Second differences between years |
| `smooth_dome` | Decreases across bins only (a flat or increasing curve is not penalized) |
| `smooth_mean_center` | Mean of log selectivity in each year, toward zero |

Each weight can either be a scalar applied to all years, or a vector
with one value per model year, which allows a penalty to only be applied
in years where selectivity is allowed to change (years with a weight of
zero are skipped). Three other settings can also be specified alongside
these terms. Here, `bin_range` is a vector of length two giving the
first and last bin the penalties are applied over (all bins by default),
while `yr_diff_ref` is a reference value that the first penalized year
of `smooth_yr_diff` is penalized against, which anchors an otherwise
free series before the data begin. Lastly, `normalize` (`TRUE` by
default) divides a penalty by the number of terms in its sum, such that
it becomes a mean squared difference rather than a total, where the two
bin-wise terms are divided by the number of bins in `bin_range` and the
two year-wise terms are divided by the number of model years.

Thus, when `normalize = TRUE`, a weight has the same meaning regardless
of the number of bins or years, whereas with `normalize = FALSE`, a
longer series is penalized proportionally more for the same weight.
`normalize` can be specified as a single value for all terms, or as a
list naming terms individually. Note that `smooth_dome` and
`smooth_mean_center` are never normalized, since the first only sums
across bins that decrease and the second is already a mean.

``` r

# curvature and dome on ages 4 to 10 for fleet 1, and a random walk that acts
# only in the years the curve is allowed to move. fleet 2 gets no penalty
n_yrs <- length(input_list$data$years)
block_change_years <- c(20, 40)

yr_wt <- rep(0, n_yrs)
yr_wt[block_change_years] <- 1 / (2 * 0.2^2)   # a walk with sigma = 0.2

input_list <- Setup_Mod_Weighting(
  input_list = input_list,
  fish_sel_pen_wts = list(
    list(
      smooth_bin_curve = 0.5,
      smooth_dome      = 3.1,
      smooth_yr_diff   = yr_wt,
      bin_range        = c(4, 10),
      normalize        = FALSE
    ),
    list()
  )
)
```

Note that with `normalize = FALSE`, a weight of $`1/(2\sigma_{y}^{2})`$
on `smooth_yr_diff` makes the year term equal to the negative log
density (up to a constant) of a random walk with standard deviation
$`\sigma_{y}`$, although applied to the realized selectivity curve
rather than to deviation parameters. For further details on the
equations for all six penalties, users can refer to
[`vignette("c_model_equations")`](https://chengmatt.github.io/SPoRC/dev/articles/c_model_equations.md).

## Movement

Defining priors for movement, tag reporting rates, and recruitment
proportions (see sections below) is best illustrated with a spatial
model. Here, we will load in data from the multi-region sablefish case
study.

``` r

data(mlt_rg_sable_data)

input_list <- Setup_Mod_Dim(years = seq_along(mlt_rg_sable_data$years),
                            ages = seq_along(mlt_rg_sable_data$ages),
                            lens = mlt_rg_sable_data$lens,
                            n_regions = mlt_rg_sable_data$n_regions,
                            n_sexes = mlt_rg_sable_data$n_sexes,
                            n_fish_fleets = mlt_rg_sable_data$n_fish_fleets,
                            n_srv_fleets = mlt_rg_sable_data$n_srv_fleets,
                            n_seas = 1,
                            n_pop = mlt_rg_sable_data$n_pop,
                            verbose = TRUE)
#> bias_correct_pe = 'rec': the recruitment and initial age deviations are centered on minus half their marginal variance; the numbers at age state is not. The bias ramp still scales the recruitment part.
#> Number of Years: 62
#> Number of Seasons: 1
#> Duration of season 1: 1
#> Number of Projection Years for Dev Pars: 0
#> Number of Regions: 5
#> Number of Populations: 1
#> Number of Age Bins: 30
#> Number of Length Bins: 30
#> Number of Sexes: 2
#> Number of Fishery Fleets: 2
#> Number of Survey Fleets: 2
```

Because movement parameters are correlated and must sum to 1, `SPoRC`
uses a Dirichlet prior to model movement probabilities. Movement priors
are enabled by setting `Use_Movement_Prior = 1`. The `Movement_prior`
argument must be provided as a dataframe where each row corresponds to a
combination of population, origin region, year, age, season, and sex
indices, and includes a list-column `alpha` specifying the Dirichlet
concentration parameters that define the prior over movement
probabilities to all destination regions.

``` r

prior <- expand.grid(
  pop         = 1,
  region_from = 1:input_list$data$n_regions,
  year        = 1,
  age         = 1,
  seas        = 1,
  sex         = 1,
  alpha       = I(list(rep(2, input_list$data$n_regions)))
)

input_list <- Setup_Mod_Movement(
  input_list           = input_list,
  Movement_ageblk_spec = "constant",
  Movement_yearblk_spec = "constant",
  Movement_sexblk_spec = "constant",
  Use_Movement_Prior   = 1,
  Movement_prior       = prior
)
#> Movement is: Estimated
#> Movement priors are: Used
#> Recruits are: Not Moving
#> Movement deviations vary over years: none, ages: none, populations: none, seasons: none, sexes: none; process error: est_all
#> Movement type is: Unstructured Markov
#> Movement timing is: Movement then mortality
#> Movement fixed effect blocks are population-invariant
#> Movement fixed effect blocks are season-invariant
#> Movement fixed effect blocks are sex-invariant
#> Movement fixed effect blocks are time-invariant
#> Movement fixed effect blocks are age-invariant
```

## Tag Reporting Rates

Defining priors for tag reporting rates is done by constructing a
dataframe and passing it to the `Setup_Mod_Tagging` function. The
dataframe must contain the following columns: `region`, `block`,
`fleet`, `mu`, `sd`, and `type`. These columns define the region and
time block the prior applies to, the mean and standard deviation of the
prior distribution, and the type of beta prior to use. Two prior types
are supported: a symmetric beta prior (`type = 0`), which penalizes
extreme values near 0 and 1, and a standard beta prior (`type = 1`),
which allows users to specify both the mean and standard deviation
directly.

In the example below, symmetric beta priors are applied to two time
blocks in region 1. Because the symmetric form does not require a mean,
the `mu` column is set to `NA`:

``` r

tag_prior <- data.frame(
  region = 1,
  block  = c(1, 2),
  fleet  = 1,
  mu     = NA,
  sd     = 5,
  type   = 0
)
tag_prior
#>   region block fleet mu sd type
#> 1      1     1     1 NA  5    0
#> 2      1     2     1 NA  5    0
```

The first row of the dataframe indicates that a symmetric beta prior is
applied to tag reporting rates in region 1 and block 1, with a standard
deviation of 5. The second row applies the same prior structure to block
2. Because `type = 0`, the prior is symmetric around 0.5 and discourages
extreme reporting rate estimates. If `type = 1` were used instead, the
`mu` column would need to be specified with the prior mean.

Tag reporting rate priors are activated by setting
`use_conv_tag_fishrep_prior = 1` and providing the dataframe to the
`conv_tag_fishrep_prior` argument.

``` r

input_list <- Setup_Mod_Tagging(
  input_list = input_list,
  use_conv_fish_tagging      = c(1, 0),
  conv_tag_max_liberty       = 15,

  # Data inputs
  conv_tag_release_indicator = mlt_rg_sable_data$conv_tag_release_indicator,
  conv_tagged_fish           = mlt_rg_sable_data$conv_tagged_fish,
  obs_conv_tag_fish_recap    = mlt_rg_sable_data$obs_conv_tag_fish_recap,

  # Model options
  conv_fish_tag_like           = "Poisson",
  use_conv_tag_fishrep_prior   = 1,
  conv_tag_fishrep_prior       = tag_prior,
  init_conv_tag_mort_spec      = "fix",
  conv_tag_shed_spec           = "fix",
  conv_tagrep_spec             = "est_shared_r_f",
  conv_tag_fish_reporting_blocks = c(
    apply(expand.grid(1:input_list$data$n_regions, 1:input_list$data$n_fish_fleets), 1, function(x)
      paste0("Block_1_Year_1-35_Region_", x[1], "_Fleet_", x[2])),
    apply(expand.grid(1:input_list$data$n_regions, 1:input_list$data$n_fish_fleets), 1, function(x)
      paste0("Block_2_Year_36-terminal_Region_", x[1], "_Fleet_", x[2]))
  ),

  # Starting / fixed values
  ln_init_conv_tag_mort = log(0.1),
  ln_conv_tag_shed      = log(0.02)
)
#> Tagging priors are used
#> Conventional Tag Likelihood specified as: Poisson
#> Conventional Tagging data are fit to 1 population groups
#> Conventional Tagging data are fit to 30 age groups
#> Conventional Tagging data are fit to 2 sex groups
#> Conventional Tag Reporting estimated with 2 blocks for region 1 and fleet 1
#> Conventional Tag Reporting estimated with 2 blocks for region 2 and fleet 1
#> Conventional Tag Reporting estimated with 2 blocks for region 3 and fleet 1
#> Conventional Tag Reporting estimated with 2 blocks for region 4 and fleet 1
#> Conventional Tag Reporting estimated with 2 blocks for region 5 and fleet 1
#> Conventional Tag Reporting estimated with 2 blocks for region 1 and fleet 2
#> Conventional Tag Reporting estimated with 2 blocks for region 2 and fleet 2
#> Conventional Tag Reporting estimated with 2 blocks for region 3 and fleet 2
#> Conventional Tag Reporting estimated with 2 blocks for region 4 and fleet 2
#> Conventional Tag Reporting estimated with 2 blocks for region 5 and fleet 2
#> Conventional Initial Tag Mortality is specified as: fix
#> Conventional Chronic Tag Shedding is specified as: fix
#> Conventional Tag Reporting is specified as: est_shared_r_f
```

## Recruitment Proportions and R0

### Recruitment Regional Apportionment

In the context of a spatial model, Dirichlet priors can also be placed
on recruitment proportions. This is done through the `Setup_Mod_Rec`
function by setting `use_rec_region_prop_prior = 1` and providing a
dataframe to `rec_region_prop_prior`. Each row of the dataframe
corresponds to a population and contains a list-column `alpha`
specifying the Dirichlet concentration parameters for movement among
destination regions. If a uniform Dirichlet prior is desired, all
concentration parameters can be set to the same value. Providing
different values for each region will apply a weighted Dirichlet prior.

``` r

input_list <- Setup_Mod_Rec(
  input_list = input_list,
  do_rec_bias_ramp = 0,
  rec_model = "mean_rec",
  use_rec_region_prop_prior = 1,
  rec_region_prop_prior = data.frame(
    pop   = 1,
    alpha = I(list(rep(5, mlt_rg_sable_data$n_regions)))
  )
)
#> Initialization F is fixed as a proportion of the mean F (moves with ln_F_mean).
#> Recruitment is specified as: mean_rec
#> Recruitment Density Dependence is specified as: global
#> Recruitment regional proportion priors are: Used
#> Recruitment seasonal proportion priors are: Not Used
#> Recruitment seasonal proportions is: fix
#> Stray rates for population 1 specified with 1 block(s).
#> Stray rate prior is: Not Used
#> Sex Ratios specified with 1 block for population 1 and region 1
#> Sex Ratios specified with 1 block for population 1 and region 2
#> Sex Ratios specified with 1 block for population 1 and region 3
#> Sex Ratios specified with 1 block for population 1 and region 4
#> Sex Ratios specified with 1 block for population 1 and region 5
#> Recruitment Bias Ramp is: Off
#> Initial Age Structure is: Movement and Matrix Geometric Series
#> Recruitment deviations for every year are estimated
#> Spawning season occurs in season 1
#> RecDevs_model is specified as: iid
#> ln_global_R0 is specified as: est
#> Recruitment deviation penalty is centered on: fixed
#> Deviations of the recruitment seasonal proportions are: none
#> Recruitment Variability is specified as: est_all
#> Initial Age Deviations is stochastic for all ages, but the plus group follows equilibrium calculations.
#> Recruitment Deviations is estimated for all dimensions
#> RecDevs_rho is specified as: fix
#> Sex ratio is specified as: fix
#> Stray rates fixed (n_pop == 1, straying not applicable).
```

### Recruitment Seasonal Apportionment

Likewise, priors on recruitment seasonal apportionment can be applied in
an analogous manner. This is done by setting
`use_rec_seas_prop_prior = 1` and providing a dataframe to
`rec_seas_prop_prior`. Note that seasonal recruitment proportion priors
are only relevant when `n_seas > 1` and `use_fixed_rec_seas_prop = 0`
(i.e., seasonal proportions are being estimated rather than fixed). Each
row of the dataframe corresponds to a population and contains a
list-column `alpha` specifying the Dirichlet concentration parameters
for the seasonal apportionment of recruitment.

### R0

Lognormal priors on $`R_0`$ can also be applied for each population by
setting `use_r0_prior = 1` and providing a dataframe to `r0_prior`. Each
row of the dataframe corresponds to a population, where `mu` specifies
the prior mean on the natural scale and `sd` specifies the standard
deviation on the log scale.

``` r

input_list <- Setup_Mod_Rec(
  input_list = input_list,
  use_r0_prior = 1,
  do_rec_bias_ramp = 0,
  rec_model = "mean_rec",
  r0_prior = data.frame(
    pop = 1,
    mu  = 1e6,
    sd  = 1
  )
)
#> Initialization F is fixed as a proportion of the mean F (moves with ln_F_mean).
#> Recruitment is specified as: mean_rec
#> Recruitment Density Dependence is specified as: global
#> Recruitment regional proportion priors are: Not Used
#> Recruitment seasonal proportion priors are: Not Used
#> Recruitment seasonal proportions is: fix
#> Stray rates for population 1 specified with 1 block(s).
#> Stray rate prior is: Not Used
#> Sex Ratios specified with 1 block for population 1 and region 1
#> Sex Ratios specified with 1 block for population 1 and region 2
#> Sex Ratios specified with 1 block for population 1 and region 3
#> Sex Ratios specified with 1 block for population 1 and region 4
#> Sex Ratios specified with 1 block for population 1 and region 5
#> Recruitment Bias Ramp is: Off
#> Initial Age Structure is: Movement and Matrix Geometric Series
#> Recruitment deviations for every year are estimated
#> Spawning season occurs in season 1
#> RecDevs_model is specified as: iid
#> ln_global_R0 is specified as: est
#> Recruitment deviation penalty is centered on: fixed
#> Deviations of the recruitment seasonal proportions are: none
#> Recruitment Variability is specified as: est_all
#> Initial Age Deviations is stochastic for all ages, but the plus group follows equilibrium calculations.
#> Recruitment Deviations is estimated for all dimensions
#> RecDevs_rho is specified as: fix
#> Sex ratio is specified as: fix
#> Stray rates fixed (n_pop == 1, straying not applicable).
```

### Stock-Recruit Residual

When `rec_model = "mean_rec"`, a stock-recruitment curve can also be
fitted as a penalty, rather than used to generate recruitment. This
penalty is a normal density placed on the log residual
$`\log R_y - \log \hat{R}_y`$ (a prior in the same sense as those
above), and is specified as such:

1.  `sr_penalty` defines the stock-recruitment curve,
2.  `sr_pen_sigma` defines the standard deviation of the log residual,
3.  `sr_pen_yrs` defines the years the penalty is summed over, and
4.  `sr_R0_spec` defines where the scale of the curve comes from.

Note that steepness of the curve is still a regular parameter, such that
`Use_h_prior` and `h_prior` (described above) can be applied in the same
way as for a curve that generates recruitment.

``` r

input_list <- Setup_Mod_Rec(
  input_list   = input_list,
  rec_model    = "mean_rec",       # the curve is fitted, not used to generate recruitment
  sr_penalty   = "bh",             # "none" (default), "bh", or "ricker"
  sr_pen_sigma = 0.5,              # standard deviation of the log residual
  sr_pen_yrs   = 1980:2015,        # years summed over; defaults to all with a lagged SSB
  sr_R0_spec   = "shared"          # "shared", "est", or "rinit"
)
#> Initialization F is fixed as a proportion of the mean F (moves with ln_F_mean).
#> Recruitment is specified as: mean_rec
#> Recruitment Density Dependence is specified as: global
#> Recruitment regional proportion priors are: Not Used
#> Recruitment seasonal proportion priors are: Not Used
#> Recruitment seasonal proportions is: fix
#> Stray rates for population 1 specified with 1 block(s).
#> Stray rate prior is: Not Used
#> Sex Ratios specified with 1 block for population 1 and region 1
#> Sex Ratios specified with 1 block for population 1 and region 2
#> Sex Ratios specified with 1 block for population 1 and region 3
#> Sex Ratios specified with 1 block for population 1 and region 4
#> Sex Ratios specified with 1 block for population 1 and region 5
#> Recruitment Bias Ramp is: Off
#> Initial Age Structure is: Movement and Matrix Geometric Series
#> Recruitment deviations for every year are estimated
#> Spawning season occurs in season 1
#> RecDevs_model is specified as: iid
#> ln_global_R0 is specified as: est
#> Recruitment is a mean with deviations; a bh curve is fitted as a penalty on the residual, with its scale shared
#> Recruitment deviation penalty is centered on: fixed
#> Deviations of the recruitment seasonal proportions are: none
#> Recruitment Variability is specified as: est_all
#> Initial Age Deviations is stochastic for all ages, but the plus group follows equilibrium calculations.
#> Recruitment Deviations is estimated for all dimensions
#> RecDevs_rho is specified as: fix
#> Steepness is estimated for all relavant dimensions
#> Sex ratio is specified as: fix
#> Stray rates fixed (n_pop == 1, straying not applicable).
```

Here, `sr_R0_spec` can be specified as:

1.  `"shared"`, which uses `ln_global_R0` (the mean recruitment level
    under `rec_model = "mean_rec"`),
2.  `"est"`, which estimates a separate `ln_sr_R0` for the curve, and
3.  `"rinit"`, which uses `ln_rinit`, such that one parameter sets both
    the unfished age structure and the curve (requires `use_rinit = 1`).

The estimated scale of the curve is reported as `sr_R0`, and the
predicted recruitment from the curve as `SR_pred`.

### Stray Rates

When stray rates are estimated (`stray_rate_spec` is not `"fix"`), a
beta prior should almost always be used to keep estimation stable.
Estimation of stray rates are only applicable when `n_pop > 1`. The
prior is specified via a dataframe passed to `stray_rate_prior`, with
columns `pop`, `block`, `mu`, and `sd`. The mean (`mu`) and standard
deviation (`sd`) are supplied in probability space and are internally
converted to beta shape parameters via method-of-moments. Note that `sd`
must satisfy $`\sigma < \sqrt{\mu(1-\mu)}`$ to ensure a valid (unimodal)
beta density.

In the example below, stray rates are estimated independently per
population using a single time block, with population 1 given a prior
centered at 0.1 and population 2 centered at 0.5:

``` r


input_list$data$n_pop <- 2 # modify to two populations for demo purposes

stray_prior <- data.frame(
  pop   = c(1, 2),
  block = c(1, 1),
  mu    = c(0.1, 0.5),
  sd    = c(0.1, 0.1)
)

input_list <- Setup_Mod_Rec(
  input_list       = input_list,
  do_rec_bias_ramp = 0,
  rec_model        = "bh_rec",
  rec_dd           = "local",
  stray_rate_blocks = c(
    "Block_1_Year_1-terminal_Pop_1",
    "Block_1_Year_1-terminal_Pop_2"
  ),
  stray_rate_spec      = "est_all",
  use_fixed_stray_rate = 0,
  use_stray_rate_prior = 1,
  stray_rate_prior     = stray_prior
)
#> Initialization F is fixed as a proportion of the mean F (moves with ln_F_mean).
#> Recruitment is specified as: bh_rec
#> Recruitment Density Dependence is specified as: local
#> Recruitment and SSB lag is specified as: 1
#> Unfished spawning biomass per recruit uses biologicals from year 1.
#> Recruitment regional proportion priors are: Not Used
#> Recruitment seasonal proportion priors are: Not Used
#> Recruitment seasonal proportions is: fix
#> Using 100% natal homing rate.
#> Stray rates for population 1 specified with 1 block(s).
#> Stray rates for population 2 specified with 1 block(s).
#> Stray rate prior is: Used
#> Steepness priors are: Not Used
#> Sex Ratios specified with 1 block for population 1 and region 1
#> Sex Ratios specified with 1 block for population 1 and region 2
#> Sex Ratios specified with 1 block for population 1 and region 3
#> Sex Ratios specified with 1 block for population 1 and region 4
#> Sex Ratios specified with 1 block for population 1 and region 5
#> Sex Ratios specified with 1 block for population 2 and region 1
#> Sex Ratios specified with 1 block for population 2 and region 2
#> Sex Ratios specified with 1 block for population 2 and region 3
#> Sex Ratios specified with 1 block for population 2 and region 4
#> Sex Ratios specified with 1 block for population 2 and region 5
#> Recruitment Bias Ramp is: Off
#> Initial Age Structure is: Movement and Matrix Geometric Series
#> Recruitment deviations for every year are estimated
#> Spawning season occurs in season 1
#> RecDevs_model is specified as: iid
#> ln_global_R0 is specified as: est
#> Recruitment deviation penalty is centered on: fixed
#> Deviations of the recruitment seasonal proportions are: none
#> Recruitment Variability is specified as: est_all
#> Initial Age Deviations is stochastic for all ages, but the plus group follows equilibrium calculations.
#> Recruitment Deviations is estimated for all dimensions
#> RecDevs_rho is specified as: fix
#> Steepness is estimated for all relavant dimensions
#> Sex ratio is specified as: fix
#> Stray rates specified as: est_all
```

Tighter values of `sd` produce a stronger regularizing effect and are
recommended when data contain little information about cross-population
spawning contributions. If `sd` is set too large relative to
`mu * (1 - mu)`, the beta density becomes U-shaped (mass near 0 and 1),
which can cause numerical instability during optimization; `SPoRC`
guards against this internally by squishing the logistic transform away
from the boundaries, but specifying a sensible `sd` is still good
practice.

### Time-varying stray rates

Stray rates can also be allowed to vary over time by defining multiple
blocks. The `stray_rate_blocks` argument follows the same blocking
syntax used elsewhere in `SPoRC`. For example, to allow stray rates to
differ between an early and late period for each population:

``` r

stray_prior_tv <- data.frame(
  pop   = c(1, 1, 2, 2),
  block = c(1, 2, 1, 2),
  mu    = c(0.1, 0.2, 0.4, 0.5),
  sd    = c(0.05, 0.05, 0.1, 0.1)
)

input_list <- Setup_Mod_Rec(
  input_list       = input_list,
  do_rec_bias_ramp = 0,
  rec_model        = "bh_rec",
  rec_dd           = "local",
  stray_rate_blocks = c(
    "Block_1_Year_1-20_Pop_1",
    "Block_2_Year_21-terminal_Pop_1",
    "Block_1_Year_1-20_Pop_2",
    "Block_2_Year_21-terminal_Pop_2"
  ),
  stray_rate_spec      = "est_all",
  use_fixed_stray_rate = 0,
  use_stray_rate_prior = 1,
  stray_rate_prior     = stray_prior_tv
)
#> Initialization F is fixed as a proportion of the mean F (moves with ln_F_mean).
#> Recruitment is specified as: bh_rec
#> Recruitment Density Dependence is specified as: local
#> Recruitment and SSB lag is specified as: 1
#> Unfished spawning biomass per recruit uses biologicals from year 1.
#> Recruitment regional proportion priors are: Not Used
#> Recruitment seasonal proportion priors are: Not Used
#> Recruitment seasonal proportions is: fix
#> Using 100% natal homing rate.
#> Stray rates for population 1 specified with 2 block(s).
#> Stray rates for population 2 specified with 2 block(s).
#> Stray rate prior is: Used
#> Steepness priors are: Not Used
#> Sex Ratios specified with 1 block for population 1 and region 1
#> Sex Ratios specified with 1 block for population 1 and region 2
#> Sex Ratios specified with 1 block for population 1 and region 3
#> Sex Ratios specified with 1 block for population 1 and region 4
#> Sex Ratios specified with 1 block for population 1 and region 5
#> Sex Ratios specified with 1 block for population 2 and region 1
#> Sex Ratios specified with 1 block for population 2 and region 2
#> Sex Ratios specified with 1 block for population 2 and region 3
#> Sex Ratios specified with 1 block for population 2 and region 4
#> Sex Ratios specified with 1 block for population 2 and region 5
#> Recruitment Bias Ramp is: Off
#> Initial Age Structure is: Movement and Matrix Geometric Series
#> Recruitment deviations for every year are estimated
#> Spawning season occurs in season 1
#> RecDevs_model is specified as: iid
#> ln_global_R0 is specified as: est
#> Recruitment deviation penalty is centered on: fixed
#> Deviations of the recruitment seasonal proportions are: none
#> Recruitment Variability is specified as: est_all
#> Initial Age Deviations is stochastic for all ages, but the plus group follows equilibrium calculations.
#> Recruitment Deviations is estimated for all dimensions
#> RecDevs_rho is specified as: fix
#> Steepness is estimated for all relavant dimensions
#> Sex ratio is specified as: fix
#> Stray rates specified as: est_all
```

Each unique block index in `stray_rate_blocks` requires a corresponding
row in `stray_rate_prior`, one per population × block combination.

## Priors when sampling the posterior

Several of the priors above are specified on the natural scale of a
parameter, while the parameter itself is estimated on the log or logit
scale. These include the `"par_normal"` selectivity prior, the beta
priors on steepness, stray rates, and tag reporting rates, and the
Dirichlet priors on movement and recruitment proportions. When the
posterior is sampled with MCMC, the sampler moves the log or logit
parameter, such that these priors require the log-Jacobian of that
transformation to be sampled as specified. The log-Jacobian is turned on
with `prior_jacobian = 1` in `Setup_Mod_Dim`:

``` r

input_list <- Setup_Mod_Dim(years = seq_along(sgl_rg_sable_data$years),
                            ages = seq_along(sgl_rg_sable_data$ages),
                            lens = seq(41, 99, 2),
                            n_regions = 1,
                            n_sexes = sgl_rg_sable_data$n_sexes,
                            n_fish_fleets = sgl_rg_sable_data$n_fish_fleets,
                            n_srv_fleets = sgl_rg_sable_data$n_srv_fleets,
                            n_seas = 1,
                            n_pop = sgl_rg_sable_data$n_pop,
                            prior_jacobian = 1)
```

Note that the lognormal priors (natural mortality, catchability, R0, and
the default selectivity prior) do not need this adjustment, since they
are specified as a normal density on the log of the parameter, which is
the parameter being estimated. Rather, the priors that need the
adjustment are those evaluated on a transformed value, such as a normal
prior on [`exp()`](https://rdrr.io/r/base/Log.html) of a log parameter
or a beta prior on the inverse logit of a logit parameter.

`prior_jacobian` is turned off by default, and should be left off for a
penalized likelihood fit, since it would change the estimates. For
further details on what is added to each prior, users can refer to the
model options vignette.
