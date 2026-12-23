# Alternative Approaches for Movement Parameterization

The `SPoRC` package offers multiple approaches for modeling fish
movement between regions, each with different complexity and flexibility
trade-offs. This vignette demonstrates how to configure movement
parameterization using the `Setup_Mod_Movement` function with various
structural options. In general, there are two primary movement model
types, which include:

1.  **Unstructured Markov**: Discrete movement matrices with optional
    blocking structures across population, age, year, season, and sex
    dimensions
2.  **Continuous-Time Markov Chain (CTMC)**: CTMC-based movement with
    diffusion and preference parameters estimated using formula-based
    approaches

The following demonstrations use the three region sablefish dataset as a
basis (`three_rg_sable_data`). The initial setup establishes the general
model dimensions. Note that `n_pop = 1` and `n_seas = 1` are specified
here, but movement can be configured for multi-population and
multi-season models in an analogous fashion.

``` r

# Load in packages
library(SPoRC)
data("three_rg_sable_data") # load in data

# setup model dimensions
input_list <- Setup_Mod_Dim(years = seq_along(three_rg_sable_data$years),
                            ages = seq_along(three_rg_sable_data$ages),
                            lens = seq(41,99,2),
                            n_regions = three_rg_sable_data$n_regions,
                            n_sexes = three_rg_sable_data$n_sexes,
                            n_fish_fleets = three_rg_sable_data$n_fish_fleets,
                            n_srv_fleets = three_rg_sable_data$n_srv_fleets,
                            n_seas = 1,
                            n_pop = 1,
                            verbose = TRUE
                            )
```

Like previous vignettes, the
[`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md)
function initializes the model structure with 62 years of data
(1960-2021), 30 age classes, 3 regions, 2 sexes, 2 fishery fleets (fixed
gear and trawl), and multiple survey fleets.

## Unstructured Markov

In the simplest case, movement can be parameterized as an unstructured
Markov model (`move_type = "unstructured"`), where movement parameters
are constant across model partitions and are estimated as discrete
transitions between regions. This results in
`n_regions × (n_regions - 1)` parameters estimated.

``` r

# Setup movement
input_list <- Setup_Mod_Movement(
  input_list = input_list,
  do_recruits_move = 0, # recruits don't move
  move_type = "unstructured" # unstructured Markov
)
length(unique(input_list$map$move_pars)) # number of parameters estimated
```

### Age Blocks

The unstructured Markov model can be extended to incorporate blocking
structures, with parameter sharing within blocks to reduce parameter
load. In the following, we specify an unstructured Markov model with 2
age blocks, but constant movement across years and sexes. This results
in `n_regions × (n_regions - 1) × 2` parameters estimated.

``` r

# define age blocks
age_blk <- list(c(1:15), c(16:30))
age_blk

# Setup movement
input_list <- Setup_Mod_Movement(
  input_list = input_list,
  do_recruits_move = 0,
  move_type = "unstructured",
  Movement_ageblk_spec = age_blk,
  Movement_yearblk_spec = "constant",
  Movement_sexblk_spec = "constant"
)

length(unique(input_list$map$move_pars)) # number of parameters estimated
```

### Year Blocks

Year blocks can be specified in a similar fashion. Here, 5 year blocks
are specified, resulting in `n_regions × (n_regions - 1) × 5` parameters
estimated.

``` r

# define year blocks
yr_blk <- list(c(1:15), c(16:30), c(31:45), c(46:60), c(61:62))
yr_blk

# Setup movement
input_list <- Setup_Mod_Movement(
  input_list = input_list,
  do_recruits_move = 0,
  move_type = "unstructured",
  Movement_ageblk_spec = "constant",
  Movement_yearblk_spec = yr_blk,
  Movement_sexblk_spec = "constant"
)

length(unique(input_list$map$move_pars)) # number of parameters estimated
```

### Sex Blocks

Sex blocks are specified similarly. The following example shows
sex-specific movement, resulting in
`n_regions × (n_regions - 1) × n_sexes` parameters estimated.

``` r

# define sex blocks
sx_blk <- as.list(1:2)
sx_blk

# Setup movement
input_list <- Setup_Mod_Movement(
  input_list = input_list,
  do_recruits_move = 0,
  move_type = "unstructured",
  Movement_ageblk_spec = "constant",
  Movement_yearblk_spec = "constant",
  Movement_sexblk_spec = sx_blk
)
```

### Blocks Across All Dimensions

Building on the principles described above, movement blocks can also be
defined simultaneously across ages, years, and sexes. The example below
specifies two age blocks, five year blocks, and sex-specific movement.
This configuration results in
`n_regions × (n_regions - 1) × 2 × 5 × n_sexes` movement parameters
being estimated. However, this parameterization is likely excessive and
may lead to an unstable model solution. Note that this model uses 1
population and 1 season, but population-specific and season-specific
movement rates can be specified in an analogous fashion using
`Movement_popblk_spec` and `Movement_seasblk_spec`.

``` r

# define blocks across all dimensions
age_blk <- list(c(1:15), c(16:30))
yr_blk  <- list(c(1:15), c(16:30), c(31:45), c(46:60), c(61:62))
sx_blk  <- as.list(1:2)

# Setup movement
input_list <- Setup_Mod_Movement(
  input_list = input_list,
  do_recruits_move = 0,
  move_type = "unstructured",
  Movement_ageblk_spec = age_blk,
  Movement_yearblk_spec = yr_blk,
  Movement_sexblk_spec = sx_blk
)
```

## Continuous-Time Markov Chain (CTMC)

One potential approach to reduce model parameterization is to represent
movement as a continuous-time Markov chain (CTMC) process, in which
transitions are governed by a mechanistic framework composed of
diffusion (random dispersal) and taxis (directed preference) components.
Unlike the unstructured Markov model, CTMC movement processes are
defined in continuous time and are converted to annual movement
fractions using the matrix exponential, thereby allowing for sequential
transitions among regions.

To implement a CTMC-based movement model, an adjacency matrix must first
be defined to specify which regions are connected. In the example below,
all regions are assumed to be connected, permitting individuals to move
among any spatial strata within a given period. An accompanying data
frame is then created to define the covariates associated with movement.
This data frame must include columns for `pop`, `regions`, `years`,
`seas`, `ages`, and `sexes`, plus any additional covariates to be used
in the diffusion or preference formulas. The `seas` column should
include all seasons being modeled; projection year covariate values can
also be appended to this data frame when `n_proj_yrs_devs > 0`.

``` r

# as.matrix, since Setup_Mod_Movement wants a plain numeric matrix and igraph
# hands back a sparse one
adjacency <- as.matrix(igraph::as_adjacency_matrix(
  igraph::make_graph(
    ~ 1 - 2,
    2 - 3,
    1 - 3
  )
))

# make ctmc data, must include pop, regions, years, seas, ages, sexes columns
ctmc_data <- expand.grid(
  pop     = 1,
  regions = 1:three_rg_sable_data$n_regions,
  years   = seq_along(three_rg_sable_data$years),
  seas    = 1,
  ages    = seq_along(three_rg_sable_data$ages),
  sexes   = 1:three_rg_sable_data$n_sexes
)
```

### Constant Movement

In the code chunk below, movement is defined as arising from a purely
diffusive process, which effectively represents constant movement across
regions. This formulation results in the estimation of `n_regions`
parameters, providing a more parsimonious alternative to the
unstructured Markov approach that estimates
`n_regions × (n_regions - 1)` parameters. Movement among adjacent areas
is determined by the defined adjacency matrix, and no directional
preference is specified in this case.

The argument `area_r = rep(1, 3)` specifies how diffusive processes
scale with area size. Here, all areas are assumed to be equal. However,
when areas differ in size, `area_r` should be defined as proportional to
area, such that smaller areas are associated with higher diffusion
rates.

Note that a region-varying `diffusion_formula` (e.g.,
`~0 + factor(regions)`) still redistributes abundance, even when
`preference_formula = ~0`. This is because the movement rate across a
boundary is determined by the diffusion rate of the region fish are
leaving, such that movement in the two directions differs when regions
differ in diffusion. At equilibrium, density is then proportional to
`1 / diffusion`, where abundance accumulates in regions where fish move
slowly. Thus, both the diffusion and preference terms act on the
equilibrium spatial distribution, and when both vary by region, they can
be difficult to separate from the spatial pattern alone (they differ in
how fast the pattern is re-established, but not in the pattern itself).

``` r

# constant diffusion, no preference
diffusion_formula  <- ~0 + factor(regions)
preference_formula <- ~0

# Setup movement
input_list <- Setup_Mod_Movement(
  input_list = input_list,
  do_recruits_move = 0,
  move_type = "ctmc",
  ctmc_move_dat = ctmc_data,
  adjacency_mat = adjacency,
  area_r = rep(1, 3),
  diffusion_formula = diffusion_formula,
  preference_formula = preference_formula
)

length(input_list$par$log_move_diffusion_pars)
length(input_list$par$move_preference_pars)
```

### Age-Varying

Movement can also be specified to vary across model partitions. The
examples below illustrate how age-varying movement can be represented
within the CTMC framework using both linear and spline-based
relationships.

#### Linear

In this example, diffusion is assumed constant across ages, while
preference varies linearly by age within each region. This specification
results in the estimation of a single diffusion parameter, along with
`n_regions` additional parameters describing age-specific movement
preferences.

``` r

# constant diffusion, linear age preference
diffusion_formula  <- ~1
preference_formula <- ~0 + factor(regions):ages

# Setup movement
input_list <- Setup_Mod_Movement(
  input_list = input_list,
  do_recruits_move = 0,
  move_type = "ctmc",
  ctmc_move_dat = ctmc_data,
  adjacency_mat = adjacency,
  area_r = rep(1, 3),
  diffusion_formula = diffusion_formula,
  preference_formula = preference_formula
)

length(input_list$par$log_move_diffusion_pars)
length(input_list$par$move_preference_pars)
```

#### Spline

In some cases, age-specific movement patterns may be more complex than a
simple linear relationship can represent. To capture nonlinear
variation, spline-based age-specific movement can be modeled using a
spline basis. In the example below, one diffusion parameter is
estimated, along with `n_regions × 4` parameters describing age-specific
movement preferences.

``` r

# constant diffusion, spline-based age preference
diffusion_formula  <- ~1
preference_formula <- ~0 + factor(regions):splines2::bSpline(ages, df = 4, intercept = TRUE)

# Setup movement
input_list <- Setup_Mod_Movement(
  input_list = input_list,
  do_recruits_move = 0,
  move_type = "ctmc",
  ctmc_move_dat = ctmc_data,
  adjacency_mat = adjacency,
  area_r = rep(1, 3),
  diffusion_formula = diffusion_formula,
  preference_formula = preference_formula
)

length(input_list$par$log_move_diffusion_pars)
length(input_list$par$move_preference_pars)
```

#### Movement Across All Dimensions

Movement can also be specified to vary continuously across all model
dimensions. In this example, movement is modeled as a function of
region, age, year, and sex. For multi-population models, `factor(pop)`
can be added to the formula in an analogous fashion. This specification
results in the estimation of `n_regions × 4 × 6 × n_sexes` preference
parameters.

``` r

# spline-based age and year preference, sex-specific
diffusion_formula  <- ~1
preference_formula <- ~0 + factor(regions):
  splines2::bSpline(ages, df = 4, intercept = TRUE):
  splines2::bSpline(years, df = 6, intercept = TRUE):
  factor(sexes)

# Setup movement
input_list <- Setup_Mod_Movement(
  input_list = input_list,
  do_recruits_move = 0,
  move_type = "ctmc",
  ctmc_move_dat = ctmc_data,
  adjacency_mat = adjacency,
  area_r = rep(1, 3),
  diffusion_formula = diffusion_formula,
  preference_formula = preference_formula
)

length(input_list$par$log_move_diffusion_pars)
length(input_list$par$move_preference_pars)
```

### Movement Within a Season

By default, movement rates are constant within a season. However, fish
may move at different rates over the course of a season (e.g., a feeding
and a spawning migration in a model with one season). The argument
`move_steps` splits each season into shorter steps, where each step has
its own movement rates and fish go through the steps in order. Catch,
fishing mortality, and data remain by season. Thus, changes in movement
within a season can be difficult to estimate unless the data inform them
(e.g., tags released and recaptured at different times of the year).

`move_steps` takes the length of each step in time order, starting from
January 1. Only the relative lengths matter, and a step is cut where a
season ends. Each row of `ctmc_data` is then repeated for every step,
and two columns are added that can be used in the formulas: `step` (the
step number) and `doy` (the middle of the step, as a proportion of the
year). To use covariates that change by step (e.g., monthly
temperature), a `step` column can be included in `ctmc_data` directly.

In the example below, the single season is split into calendar months,
and the preference for each region follows a smooth annual cycle. This
specification results in the estimation of a single diffusion parameter,
along with `n_regions × 3` preference parameters. Given that only
differences in preference affect movement, the terms of one region can
be fixed at zero (mapped off in `input_list$map`) without changing the
movement patterns that can be represented.

``` r

# length of each month in days
month_days <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)

# constant diffusion, preference that follows an annual cycle
diffusion_formula  <- ~1
preference_formula <- ~0 + factor(regions) + factor(regions):(cospi(2 * doy) + sinpi(2 * doy))

# Setup movement
input_list <- Setup_Mod_Movement(
  input_list = input_list,
  do_recruits_move = 0,
  move_type = "ctmc",
  move_timing = "simultaneous", # movement and mortality at the same time
  move_steps = month_days,
  ctmc_move_dat = ctmc_data,
  adjacency_mat = adjacency,
  area_r = rep(1, 3),
  diffusion_formula = diffusion_formula,
  preference_formula = preference_formula,
  ctmc_diffusion_bounds = "upwind"
)

input_list$data$move_step_dat # season, length, and day of year of each step
length(input_list$par$log_move_diffusion_pars)
length(input_list$par$move_preference_pars)
```

`move_steps` requires CTMC movement (`move_type = "ctmc"`) that is
estimated (`use_fixed_movement = 0`), and simultaneous movement and
mortality (`move_timing = "simultaneous"`) is recommended. Under the
other movement timings (`"movement_first"` and `"mortality_first"`), the
steps only change the movement matrix of each season. The estimated
rates by step are reported in `Mrate_step`, while `Mrate` is the average
over each season. Note that a matrix exponential is computed for every
step, such that shorter steps (e.g., days) are much slower than months.

## Process Error

Lastly, process error deviations can also be incorporated into movement
estimates. In the example below, movement is modeled using a CTMC
framework, although process error can similarly be applied to an
unstructured Markov model. Movement is specified to vary smoothly across
ages using a spline function, while allowing first order autoregressive
deviations across years for each region (`move_year_re = 'ar1'`) that
are shared across ages (`move_age_re = 'none'`). Here, the deviations
for each region are a single series (shared across sexes), with its own
standard deviation and year correlation in `move_pe_pars`. Additionally,
`move_pop_re`, `move_seas_re`, and `move_sex_re` define how deviations
vary across populations, seasons, and sexes, while `move_re_years`,
`move_re_ages`, and their counterparts restrict deviations to specific
levels. These options are described in the function documentation
([`?Setup_Mod_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md)),
and examples of sharing deviations are shown below.

Users can treat these deviations as random effects (integrated out with
the Laplace approximation) by including `move_devs` in `random` when
calling
[`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md),
or estimate them in a penalized likelihood framework by leaving them out
of `random`. The standard deviations and correlations are estimated
whenever deviations are specified. To fix them, `move_pe_pars` can be
mapped off in `input_list$map`, with values supplied through
`input_list$par$move_pe_pars`.

How deviations enter the model depends on the movement type. Under an
unstructured Markov model, a deviation is an offset on the logit of one
origin-destination pair, such that deviations are only estimated for
destination regions (i.e., `n_regions - 1`), with no deviation term for
the source region. Under CTMC movement, a deviation is added to the
habitat preference of a region, such that there is one deviation per
region (and the destination dimension of `move_devs` has a single
level). This deviation increases the movement rate into that region from
all neighboring regions and decreases the movement rate out of it (i.e.,
a year in which the region was more preferable). Given that only
differences in preference affect movement, adding the same deviation to
every region leaves movement unchanged, and the overall level of the
deviations is only constrained by the process error penalty.

Note that because preference enters the movement rates additively, a
deviation larger than the diffusion rate across a boundary can
potentially make that rate negative. With
`ctmc_diffusion_bounds = "none"`, the resulting movement fractions can
then fall outside of `[0, 1]` while still summing to one (so total
abundance is conserved, but numbers in a region can become negative).
Thus, it is recommended to use a bounded form (`"upwind"` or
`"softplus"`) whenever CTMC deviations are estimated.

``` r

# spline age preference with iid year deviations
diffusion_formula  <- ~1
preference_formula <- ~0 + factor(regions):splines2::bSpline(ages, df = 4, intercept = TRUE)

# Setup movement
input_list <- Setup_Mod_Movement(
  input_list = input_list,
  do_recruits_move = 0,
  move_type = "ctmc",
  ctmc_move_dat = ctmc_data,
  adjacency_mat = adjacency,
  area_r = rep(1, 3),
  diffusion_formula = diffusion_formula,
  preference_formula = preference_formula,
  move_year_re = 'ar1',
  move_age_re = 'none'
)

length(input_list$par$log_move_diffusion_pars)
length(input_list$par$move_preference_pars)
length(unique(input_list$map$move_devs))
```

### Sharing deviations and their process error

Every region (or origin-destination pair under the unstructured model)
has its own deviations. Here, `move_pop_re`, `move_seas_re`, and
`move_sex_re` can each be specified as:

1.  `"none"`, where all levels share one deviation (a single block of
    all levels),
2.  `"iid"`, where every level has its own independent deviation (one
    block per level),
3.  `"us"`, where every level has its own deviation, with an
    unstructured correlation across levels, or
4.  A list of blocks, where levels within a block share one deviation
    and blocks are independent.

Note that years and ages do not take a list of blocks, since blocks
across years and ages are specified on the mean movement
(`Movement_yearblk_spec`, `Movement_ageblk_spec`). `Setup_Mod_Movement`
will return an error if these blocks are specified when the matching
deviation option (`move_year_re` or `move_age_re`) is turned on.

Similarly, `move_pe_spec` defines how process error is shared across
regions (or pairs), and can be specified as:

1.  `"est_all"`, where every region (or pair) has its own standard
    deviation and AR1 correlations,
2.  `"est_shared"`, where one set is shared across all regions (or
    pairs), or
3.  A list of blocks over the pair table, with one set per block.

The pair table is stored in `input_list$data$move_pairs`, which lists
origins and destinations (ordered by origin, then destination) over the
edges of the adjacency matrix. Under CTMC movement, there is one row per
region.

Note that a list of blocks is applied to every region in the same way,
such that sharing across sexes cannot differ by region, although the
standard deviation can. In the three region model below, the first
example has sexes share one series per region, where regions 1 and 2
share a standard deviation and year correlation, while region 3 has its
own. The second example gives every region its own series for each sex,
with the two sexes correlated within a region, and one standard
deviation and correlation shared across all regions.

``` r

# the pair table under the ctmc: one row per region
input_list$data$move_pairs

# the sexes share one series per region; regions 1 and 2 share an sd and correlation, region 3 has its own
input_list <- Setup_Mod_Movement(
  input_list = input_list,
  do_recruits_move = 0,
  move_type = "ctmc",
  ctmc_move_dat = ctmc_data,
  adjacency_mat = adjacency,
  area_r = rep(1, 3),
  diffusion_formula = diffusion_formula,
  preference_formula = preference_formula,
  ctmc_diffusion_bounds = "upwind",
  move_year_re = "ar1",
  move_sex_re = list(1:2), # one block of both sexes, the same as "none"
  move_pe_spec = list(1:2, 3) # regions 1 and 2 share an sd and correlation, region 3 has its own
)
length(levels(input_list$map$move_devs)) # three series of years, one per region
length(levels(input_list$map$move_pe_pars)) # two log sds and two year correlations

# every region its own series, the two sexes correlated within it, one sd and correlation for all
input_list <- Setup_Mod_Movement(
  input_list = input_list,
  do_recruits_move = 0,
  move_type = "ctmc",
  ctmc_move_dat = ctmc_data,
  adjacency_mat = adjacency,
  area_r = rep(1, 3),
  diffusion_formula = diffusion_formula,
  preference_formula = preference_formula,
  ctmc_diffusion_bounds = "upwind",
  move_year_re = "ar1",
  move_sex_re = "us",
  move_pe_spec = "est_shared"
)
length(levels(input_list$map$move_sex_corr_pars)) # one correlation between the sexes, shared by every region
```
