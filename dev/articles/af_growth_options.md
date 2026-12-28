# Choosing Growth Options

In this vignette, we describe the growth options available in `SPoRC`,
and when users might use them. Growth enters the model through the
size-age transition matrix, which gives the probability that a fish of
age $`a`$ falls in length bin $`l`$, and is used for expected length
compositions, length-based selectivity, conditional age-at-length, and
(when weight-at-age is derived) converting numbers to biomass. All of
the growth options are arguments to
[`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md),
and the equations for each option are in
[`vignette("c_model_equations")`](https://chengmatt.github.io/SPoRC/dev/articles/c_model_equations.md).

First, let us load in the packaged EBS Pacific cod inputs, which have
length bins, a weight-length relationship and length compositions, so
that every option below can be turned on.

``` r

library(SPoRC)
data("sgl_rg_ebs_pcod_data")

dat <- sgl_rg_ebs_pcod_data
yrs <- dat$years
n_yrs <- length(yrs)
ages <- dat$ages
n_ages <- length(ages)
n_reg <- 1
n_sex <- 1

# lens are the bin midpoints the population is kept on; the transition is
# built on the lower edges, which is what growth_len_lower supplies
input_list <- Setup_Mod_Dim(
  years = yrs, ages = ages, lens = dat$lens,
  n_regions = n_reg, n_sexes = n_sex, n_fish_fleets = 1, n_srv_fleets = 1,
  n_seas = 1, n_pop = 1, natal_region = 1, verbose = FALSE
)

# Setup_Mod_Rec() has to run before the biologicals, because the maturity check
# reads rec_lag
input_list <- Setup_Mod_Rec(
  input_list = input_list, rec_model = "mean_rec", rec_lag = 0, t_spawn = 0,
  sigmaR_spec = "fix", ln_sigmaR = array(log(dat$rec$sigmaR), dim = c(2, 1, n_reg)),
  sigmaR_switch = 1, do_rec_bias_ramp = 0,
  init_age_strc = 2, equil_init_age_strc = 2, ln_global_R0 = dat$mle$ln_R0
)
```

## Notation

Growth parameters also have population, region and sex subscripts
($`p, r, s`$), which are dropped throughout (sharing across these is set
with `growth_spec`).

| Symbol | Meaning | Kind |
|----|----|----|
| $`a`$ | integer age class, $`a = a_{1}, \dots, a_{+}`$ | index |
| $`a_{+}`$ | accumulator age, holding every fish that old and older | index |
| $`a^{\ast}`$ | first age past $`A_{1}`$, where cohort propagation starts | index |
| $`y`$ | model year | index |
| $`\tau`$ | season, $`\tau = 1, \dots, n_{\tau}`$ | index |
| $`l`$ | length bin, $`l = 1, \dots, n_{l}`$ | index |
| $`d_{\tau}`$ | duration of season $`\tau`$ as a fraction of the year, $`\sum_{\tau} d_{\tau} = 1`$ (`seasdur`) | data |
| $`t`$ | fraction of a season elapsed at a reading point (0.5 for a fishery fleet, `t_srv`, `t_spawn`) | data |
| $`e`$ | fraction of the year elapsed at that reading point | derived |
| $`x`$ | real age, $`x = a + e`$ | derived |
| $`\ell_{l}`$ | lower edge of length bin $`l`$ (`growth_len_lower`) | data |
| $`\tilde{\ell}_{l}`$ | midpoint of length bin $`l`$ (`lens`) | data |
| $`A_{1}, A_{2}`$ | reference ages for $`L_{1}`$ and $`L_{2}`$ (`growth_A1`, `growth_A2`) | data |
| $`A_{2}^{cv}`$ | age at and above which $`CV_{2}`$ applies | data |
| $`L_{0}`$ | length at age zero, anchoring the linear phase (`growth_L0`) | data |
| $`L_{1}, L_{2}`$ | mean length at $`A_{1}`$ and at $`A_{2}`$ | estimated |
| $`K`$ | rate of approach to the asymptote | estimated |
| $`\rho`$ | Richards coefficient; $`\rho = 1`$ under `"vb_schnute"` | estimated |
| $`CV_{1}, CV_{2}`$ | spread parameters at the two reference ages | estimated |
| $`L_{\infty}`$ | asymptotic length, solved from $`L_{1}`$, $`L_{2}`$, $`K`$ | derived |
| $`\bar{L}(x)`$ | mean length at real age $`x`$ | derived |
| $`\bar{L}_{+}`$ | mean length of the plus group | derived |
| $`c(x)`$ | interpolated spread parameter at $`x`$ | derived |
| $`\sigma_{L}(x)`$ | standard deviation of length at $`x`$ | derived |
| $`g_{y}(L)`$ | growth increment over one year under year $`y`$’s parameters | derived |
| $`A_{l,a}`$ | size-age transition, $`P(\ell_{l} \mid a)`$ | derived |
| $`N_{y,a}`$ | numbers at age at the start of year $`y`$ | derived |
| $`W_{a}`$ | weight at age | derived |
| $`\delta_{y}`$ | time-varying deviation on a growth parameter in year $`y`$ | estimated |
| $`\varepsilon_{y,a}`$ | semi-parametric deviation on log mean length at age | estimated |
| $`P, P^{lo}, P^{hi}`$ | a growth parameter and its bounds (`growth_par_bounds`) | see above |
| $`\alpha, \beta`$ | weight-length parameters in $`W = \alpha L^{\beta}`$ (`wt_len_pars`) | data |
| $`\Phi`$ | standard normal distribution function | function |

## Data or parameters

Under `growth_model = "none"` (the default), the size-age transition
(`SizeAgeTrans`) and weight-at-age are supplied as data, and nothing
about size is estimated. `SizeAgeTrans` is dimensioned by `n_pop`,
`n_regions`, `n_years`, `n_seas`, `n_lens`, `n_ages`, and `n_sexes`, and
each column gives $`P(\ell \mid a)`$ (and should sum to 1). We would
generally use this option when growth is estimated externally and is not
under study, when bridging an assessment that fixes growth, or when
there are no length data.

Under `growth_model = "vb_schnute"` or `"richards"`, the size-age
transition is built inside the model from five or six estimated
parameters (`SizeAgeTrans` is ignored and can be `NA`), with one for
each fleet at that fleet’s timing (mid-season for a fishery fleet,
`t_srv` for a survey fleet), and one at spawning time. We would estimate
growth when length compositions or conditional age-at-length are fit to,
when size-at-age may have changed over time, when growth uncertainty
should propagate into biomass, or when selectivity is length-based (and
would otherwise absorb a misspecified size-age transition), although
this adds parameters and makes the model slower to build.

## Prerequisites

To estimate growth, the following are required (the setup stops if any
are missing):

| Requirement | Where |
|----|----|
| Length bin midpoints | `lens` in [`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md) |
| `fit_lengths = 1` | [`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md) |
| `growth_len_lower` | lower edges of those same bins, one per bin |
| `growth_A1`, `growth_A2` | the two reference ages the curve is anchored at |

Note that which data are fit to matters more than any option below.
Length compositions inform growth weakly, since a length distribution is
a mixture over ages, and abundance-at-age has to be separated from
size-at-age. By contrast, conditional age-at-length (CAAL) data are the
age compositions of otoliths from a given length bin, which are
informative about size-at-age but have little information about
abundance. Thus, aged otoliths with lengths should be fit as CAAL
(`ObsSrv_caal`, `do_caal = 1`) rather than as marginal age compositions.

## The curve and its anchors

``` r

MatAA <- array(0, dim = c(1, n_reg, n_yrs, 1, n_ages, n_sex))
MatAA[1, 1, , 1, , 1] <- dat$MatAA

input_list <- Setup_Mod_Biologicals(
  input_list = input_list,
  WAA = NULL, MatAA = MatAA, AgeingError = dat$AgeingError,
  M_spec = "fix", Fixed_natmort = array(0.3866, dim = c(1, n_reg, n_yrs, n_ages, n_sex)),
  fit_lengths = 1, SizeAgeTrans = NULL,
  growth_model = "vb_schnute",
  ln_growth_pars = array(log(c(L1 = 14, L2 = 100, K = 0.12, CV1 = 0.15, CV2 = 0.08)),
                         dim = c(1, n_reg, n_sex, 5)),
  growth_A1 = 1.5, growth_A2 = 20,
  growth_len_lower = dat$lens_lower, growth_L0 = dat$lens_lower[1],
  waa_model = "wt_len", wt_len_pars = dat$wtlen
)
```

Here, `WAA = NULL` and `SizeAgeTrans = NULL`, since both are built from
growth. The following sections change one argument of this call at a
time, where `...` is the rest of the call.

![](figures/af_growth_curve.png)

*The Schnute curve and three of the options that shape it. Top left:
mean length at age, with the linear phase below `growth_A1` shaded and a
band one standard deviation either side of the mean. Top right: the
Richards coefficient changes the shape of the approach to the asymptote,
and is von Bertalanffy at one. Bottom left: the same $`L_{2}`$ of 70
read as the length at age 8, from which the asymptote is solved, or read
as the asymptote itself. Bottom right: the plus-group adjustment adds
4.7 cm at an accumulator age of 8.*

Growth is parameterized in the Schnute form, where the parameters are
mean lengths at two reference ages (rather than $`L_{\infty}`$, $`K`$,
$`t_{0}`$), so starting values can be read off a length-at-age plot and
bounds are lengths. With $`x`$ denoting real age (integer age plus the
fraction of the year elapsed), mean length-at-age is:

``` math
\bar{L}(x) = \begin{cases}
L_{0} + \dfrac{x}{A_{1}}\left( L_{1} - L_{0} \right) & x < A_{1} \\[2ex]
L_{\infty} + \left( L_{1} - L_{\infty} \right)e^{-K(x - A_{1})} & x \geq A_{1}
\end{cases}
```

where $`L_{\infty}`$ is solved from the two reference ages,

``` math
L_{\infty} = L_{1} + \frac{L_{2} - L_{1}}{1 - e^{-K(A_{2} - A_{1})}}
```

and is reported as `Linf`. The Schnute parameters are also less
correlated than $`L_{\infty}`$ and $`K`$, since each is tied to an age
with data.

Under `growth_model = "richards"`, the same curve is applied to lengths
raised to a power $`\rho`$:

``` math
\bar{L}(x)^{\rho} = L_{\infty}^{\rho} + \left( L_{1}^{\rho} - L_{\infty}^{\rho} \right)e^{-K(x - A_{1})}
```

where
$`L_{\infty}^{\rho} = L_{1}^{\rho} + \left( L_{2}^{\rho} - L_{1}^{\rho} \right) / \left( 1 - e^{-K(A_{2} - A_{1})} \right)`$.
This reduces to von Bertalanffy when $`\rho = 1`$ (the linear phase
below $`A_{1}`$ is unchanged). $`\rho`$ allows for a more flexible
approach to the asymptote, although it is often poorly identified, so we
would start at $`\rho = 1`$ and revert to `"vb_schnute"` if the estimate
barely moves and its standard error is large.

The reference ages (`growth_A1` and `growth_A2`) are supplied as data.
We would set `growth_A1` at or just above the youngest age in the length
data, since below it the curve is a straight line from `growth_L0` (and
is assumed rather than fit), and `growth_A2` old enough that fish are
near the asymptote, but young enough that samples at that age are not
small. Alternatively, `growth_A2 = "Linf"` treats $`L_{2}`$ as the
asymptote itself (bottom-left panel), which is useful when matching an
assessment parameterized that way. `growth_L0` defaults to the lower
edge of the first length bin, is rarely estimable, and only matters when
recruits show up in the length compositions.

## The spread around the mean

The size-age transition also requires the spread of lengths around mean
length-at-age, which is set by `growth_cv_type`, `growth_sd_type`, and
`growth_dist`.

![](figures/af_growth_spread.png)

*Top left: the CV runs from `CV1` to `CV2` between the reference ages,
interpolated on mean length or on age. Top right: the same two
parameters read as CVs, which scale the mean, or as standard deviations,
which do not. Bottom left: the two pairings at a spread of 0.35, normal
with `growth_sd_type = "cv"` and lognormal with `"sd"`; note the mass
the normal puts in the smallest bin at age 1. Bottom right: the
resulting size-age transition, on a square root color scale.*

The spread is described by $`CV_{1}`$ and $`CV_{2}`$ at the two
reference ages, and `growth_cv_type` sets whether it is interpolated
between them on mean length (`"len"`) or on age (`"age"`):

``` math
c(x) = \begin{cases}
CV_{1} & x < A_{1} \\[1ex]
CV_{1} + \left( CV_{2} - CV_{1} \right)\dfrac{\bar{L}(x) - L_{1}}{L_{2} - L_{1}} & A_{1} \leq x < A_{2}^{cv}, \quad \texttt{"len"} \\[2ex]
CV_{1} + \left( CV_{2} - CV_{1} \right)\dfrac{x - A_{1}}{A_{2}^{cv} - A_{1}} & A_{1} \leq x < A_{2}^{cv}, \quad \texttt{"age"} \\[2ex]
CV_{2} & x \geq A_{2}^{cv}
\end{cases}
```

where $`A_{2}^{cv} = A_{2}`$, or the oldest age when
`growth_A2 = "Linf"`. Note that under both options the case is chosen by
age (only the value in the middle case depends on $`\bar{L}(x)`$). The
two agree at the reference ages and differ most where growth is fast,
since interpolating on length compresses the change in CV into the young
ages.

`growth_sd_type` then converts $`c(x)`$ into a standard deviation:

``` math
\sigma_{L}(x) = \begin{cases}
c(x)\,\bar{L}(x) & \texttt{"cv"} \\[1ex]
c(x) & \texttt{"sd"}
\end{cases}
```

Under `"cv"`, the spread scales with size (e.g., a 20 cm and a 60 cm
fish have standard deviations in the ratio 1:3), while under `"sd"`, the
two parameters are standard deviations and do not scale with the mean.
Note that `"cv"` can give an implausibly tight distribution at the
youngest ages when `growth_L0` is very small, in which case we would use
`"sd"`. The CV is generally estimated to decline with size
($`CV_{2} < CV_{1}`$), since the lengths of young fish vary with birth
date and early growth, while old fish have converged on the asymptote.

`growth_dist` sets the distribution of length-at-age (`"normal"` or
`"lognormal"`). The two are similar at the spreads most assessments
estimate (the bottom-left panel uses 0.35 to show the difference), and
we would use `"lognormal"` when a normal would put appreciable mass
below zero length. Note that `"lognormal"` should be paired with
`growth_sd_type = "sd"`, since it reads $`\sigma_{L}(x)`$ as a log-scale
standard deviation.

## The plus group

Given that the plus group holds every fish at the accumulator age
$`a_{+}`$ and older, its mean length is not the value of the curve at
$`a_{+}`$. Under `growth_plus_group = "mixture"` (the default), the plus
group is treated as a mixture of ages, where the proportion of fish
$`k`$ years older than $`a_{+}`$ is proportional to $`e^{-0.2k}`$ (i.e.,
survivorship under a total mortality of 0.2), and mean length increases
linearly from $`\bar{L}(a_{+})`$ to $`L_{\infty}`$ over another
$`a_{+}`$ years:

``` math
\bar{L}_{+} = \frac{\sum_{k=0}^{a_{+}} e^{-0.2k}\left[ \bar{L}(a_{+}) + \dfrac{k}{a_{+}}\left( L_{\infty} - \bar{L}(a_{+}) \right) \right]}{\sum_{k=0}^{a_{+}} e^{-0.2k}}
```

Note that the 0.2 is fixed rather than estimated, and sets how much
weight the older (and larger) fish get. Alternatively,
`growth_plus_group = "curve"` uses $`\bar{L}(a_{+})`$ directly, which is
similar when little growth remains at $`a_{+}`$, but undersizes the plus
group (and shifts its length composition left) when $`a_{+}`$ is well
short of the asymptote.

## Binning

The size-age transition is built by integrating the distribution over
each length bin. With $`\ell_{l}`$ the lower edge of bin $`l`$, each
edge is standardized:

``` math
z_{l,a} = \frac{\ell_{l} - \bar{L}(a)}{\sigma_{L}(a)}
```

and each bin takes the probability between its edges, with the two tails
added to the first and last bins:

``` math
A_{l,a} = \begin{cases}
\Phi(z_{2,a}) & l = 1 \\[1ex]
\Phi(z_{l+1,a}) - \Phi(z_{l,a}) & 1 < l < n_{l} \\[1ex]
1 - \Phi(z_{n_{l},a}) & l = n_{l}
\end{cases}
```

Thus, each column sums to 1, even when the mean is outside the range of
the length bins. Under `growth_dist = "lognormal"`, the same is done on
the log scale, with the mean corrected so that $`E[L] = \bar{L}(a)`$:

``` math
z_{l,a} = \frac{\log \ell_{l} - \left( \log \bar{L}(a) - \sigma_{L}^{2}(a)/2 \right)}{\sigma_{L}(a)}
```

## Timing within the year

Growth parameters are annual (`growth_pars_y` has no season dimension).
Instead, what changes within a year is the age at which the curve is
evaluated.

### Where each reading point falls

Each fleet uses its own size-age transition and weight-at-age, evaluated
when its observations are taken: fishery fleet $`f`$ at
$`t^{fish}_{\tau,f}`$, survey fleet $`g`$ at $`t^{srv}_{\tau,g}`$, and
spawning weight at $`t^{spawn}`$ in the spawning season. Note that each
$`t`$ is a fraction of its own season (between 0 and 1), not of the
year. The elapsed fraction of the year $`e`$ for a reading at fraction
$`t`$ of season $`\tau`$ is:

``` math
e(\tau, t) \;=\; \underbrace{\sum_{\tau' = 1}^{\tau - 1} d_{\tau'}}_{\text{seasons already completed}} \;+\; \underbrace{t\, d_{\tau}}_{\text{part of season } \tau \text{ elapsed}}
```

where $`d_{\tau'}`$ is the duration of season $`\tau'`$ as a fraction of
the year (`seasdur`), and $`\sum_{\tau = 1}^{n_{\tau}} d_{\tau} = 1`$,
so $`e(1, 0) = 0`$ is the start of the year. The curve is then evaluated
at real age:

``` math
x_{a} = a + e(\tau, t)
```

for every age class $`a`$ (nothing is interpolated between integer
ages). As an example, consider four equal seasons ($`d_{\tau} = 0.25`$)
and a survey halfway through the third season ($`\tau = 3`$ and
$`t = 0.5`$):

``` math
e = (0.25 + 0.25) + 0.5 \times 0.25 = 0.625
```

In this case, an age-4 fish is placed at $`x = 4.625`$ on the curve.
With a single season ($`d_{1} = 1`$), $`t = 0.5`$ gives $`x = a + 0.5`$.

### Why seasons add no approximation

The growth increment over one year under year $`y`$’s parameters is:

``` math
g_{y}(L) = \left[ L_{\infty,y}^{\rho_{y}} + \left( L^{\rho_{y}} - L_{\infty,y}^{\rho_{y}} \right)e^{-K_{y}} \right]^{1/\rho_{y}}
```

and over an elapsed time $`e`$ (written as $`g_{y}(L; e)`$),
$`e^{-K_{y}}`$ is replaced with $`e^{-K_{y}e}`$. Applied to a length on
the curve, this gives the curve’s value $`e`$ later:

``` math
g_{y}\!\left( \bar{L}(x);\, e \right) = \bar{L}(x + e)
```

which holds exactly for von Bertalanffy growth, and to machine precision
for Richards growth (a maximum absolute difference of
$`3 \times 10^{-14}`$ cm at $`\rho = 0.4`$ and $`\rho = 2.5`$). Given
that mean length is evaluated at $`x_{a}`$ directly rather than stepped
forward season by season, seasons do not introduce any error (i.e., with
growth constant over years, the same mean length-at-age is obtained for
any $`n_{\tau}`$ and $`d_{\tau}`$). Additionally, fleets that share the
same timing are only evaluated once.

### The two exceptions

There are two exceptions, where mean length is not on the curve and is
instead grown forward with $`g_{y}(\cdot\,; e)`$:

``` math
\bar{L}_{\tau,a} = \begin{cases}
g_{y}\!\left( \bar{L}_{+};\, e \right) & a = a_{+} \\[1.5ex]
g_{y}\!\left( \bar{L}_{y,a};\, e \right) & a \geq a^{\ast}, \quad \texttt{growth\_tv\_type = "cohort"} \\[1.5ex]
\bar{L}(x_{a}) & \text{otherwise}
\end{cases}
```

Here, the plus group starts from its mixture-adjusted mean length
$`\bar{L}_{+}`$, while under cohort growth, every age at or above
$`a^{\ast}`$ starts from $`\bar{L}_{y,a}`$, the mean length that cohort
reached.

## Sharing and fixing

``` r

# one curve per sex, shared across regions, with the second CV kept fixed
input_list <- Setup_Mod_Biologicals(
  input_list = input_list, ...,
  growth_model = "vb_schnute",
  growth_spec = "est_shared_r",
  growth_fix = c(L1 = FALSE, L2 = FALSE, K = FALSE, CV1 = FALSE, CV2 = TRUE)
)
```

`growth_spec` uses the same options as the other `_spec` arguments:
`"est_all"` (one set for each population, region and sex),
`"est_shared_r"`, `"est_shared_s"`, `"est_shared_r_s"`, or `"fix"`,
while `growth_fix` fixes individual parameters at their starting values.
With several populations, each of these can also share over populations
(e.g., `"est_shared_pop_r"`), and `growth_pop_group` gives the
populations that share. In general, we would:

1.  Estimate growth separately for each sex if the sexes differ in
    size-at-age and the compositions are sex-specific, since sharing
    growth across sexes would leave selectivity to absorb the
    difference,
2.  Share growth across regions, unless regional length data are
    available to identify a difference, and
3.  Fix `CV2` first, since it is informed only by the oldest ages, where
    samples tend to be small and the plus group confounds it.

### Fish that settle in different seasons

Fish that recruit in July are half a year behind fish that recruited in
January, but fish in one population all have the same length-at-age.
When this matters, we would set up one population for each settlement,
and give the time each starts growing with `growth_settle_time` (in
years from January 1). Both populations then follow one curve, with the
later one starting along it later.

``` r

# populations 1 and 2 are the January and July recruits of one stock
input_list <- Setup_Mod_Biologicals(
  input_list = input_list, ...,
  growth_model = "vb_schnute",
  growth_spec = "est_shared_pop_r",
  growth_pop_group = c(1, 1),
  growth_settle_time = c(0, 0.5)
)
```

These two populations would usually also be on one stock-recruitment
curve, which is `rec_dd = "global"` with `rec_pop_prop` in
[`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md).

Starting values are also important for growth. `ln_growth_pars` defaults
to the ends of the length bins, with $`K = 0.15`$ and CVs of 0.1, which
are placeholders rather than priors. Users should supply their own on
the log scale (even from a rough external growth fit), dimensioned by
`n_pop`, `n_regions`, `n_sexes`, and `n_growth_pars` (in the order `L1`,
`L2`, `K`, `CV1`, `CV2`, and then `rho`).

## Growth that changes over time

Growth can change over time through deviations on the growth parameters,
a semi-parametric surface on mean length-at-age, or both.

### Varying the parameters

``` r

input_list <- Setup_Mod_Biologicals(
  input_list = input_list, ...,
  growth_model = "richards",
  growth_tv_model = c(L1 = "iid", K = "iid"),
  growth_tv_years = list(L1 = 2000:2024, K = 2000:2024),
  growth_tv_link = "logit",
  growth_par_bounds = dat$growth$bounds,
  growth_tv_sigma_spec = "fix",
  growth_tv_type = "cohort"
)
```

`growth_tv_model` specifies the process for each parameter (`"none"`,
`"iid"`, or `"rw"`), either as a vector in parameter order, or as a
named vector where parameters not named are constant. Each time-varying
parameter gets deviations in `ln_growth_devs` and a process error
standard deviation. Given that growth parameters are correlated, letting
all five vary tends to fit well but is difficult to interpret, so we
would only let a parameter vary when there is a specific reason to.
`growth_tv_years` restricts the deviations to certain calendar years (as
a vector for all parameters, or a named list), generally the years in
which the length data are informative.

`growth_tv_link` sets the scale the deviations are applied on. For a
parameter $`P`$ with deviation $`\delta_{y}`$, the value in year $`y`$
is:

``` math
P_{y} = \begin{cases}
P\exp(\delta_{y}) & \texttt{"log"} \\[1ex]
P^{lo} + \left( P^{hi} - P^{lo} \right)\,\mathrm{logit}^{-1}\left[ \mathrm{logit}\!\left( \dfrac{P - P^{lo}}{P^{hi} - P^{lo}} \right) + \delta_{y} \right] & \texttt{"logit"}
\end{cases}
```

The log link is unbounded above and can drive $`K`$ or a CV to an
implausible value, while the logit link keeps the parameter within
`growth_par_bounds` ($`P^{lo}`$, $`P^{hi}`$), so we would generally use
`"logit"` with sensible bounds. The parameters in each year are reported
as `growth_pars_y`.

`growth_tv_sigma_spec` either fixes the process error standard
deviations at their starting values in `growth_pe_pars[,,,,1]`
(`"fix"`), in which case the deviations are estimated in a penalized
likelihood framework, or estimates them (`"est"`), in which case the
deviations need to be integrated out as random effects (see below).
`growth_tv_spec` shares the deviations across regions and sexes (with
the same options as `growth_spec`), which is often done even when the
base parameters are not shared, since deviations for each region and sex
add parameters quickly. Lastly, `growth_rw_init_sigma` sets the standard
deviation for the first year of a random walk (default = 5), which
leaves the starting point nearly unconstrained.

### Curve or cohort

![](figures/af_growth_tv.png)

*Top: the two growth parameters that vary in the EBS Pacific cod model,
as estimated in each year. Bottom: what the same deviations do to mean
length at age under each option. The estimated deviations are small
enough that the two nearly coincide, so the bottom panel exaggerates
them into one sustained drop in $`K`$ from 2000 for illustration (this
is not the assessment’s estimate).*

Under `growth_tv_type = "curve"` (the default), mean length-at-age in
each year is read off that year’s curve, so nothing is kept between
years (e.g., if $`K`$ drops, every age is immediately shorter). We would
use this option when the deviations represent something acting on all
ages at once, or when the curve describes the population sampled in a
given year rather than a growth process.

Alternatively, `"cohort"` grows mean length-at-age forward by cohort,
with $`g_{y}`$ the growth increment over one year (as above),

``` math
g_{y}(L) = \left[ L_{\infty,y}^{\rho_{y}} + \left( L^{\rho_{y}} - L_{\infty,y}^{\rho_{y}} \right)e^{-K_{y}} \right]^{1/\rho_{y}}
```

the start-of-year mean length is:

``` math
\bar{L}_{y+1,a} = \begin{cases}
L_{0} + \dfrac{a}{A_{1}}\left( L_{1,\,y+1-a} - L_{0} \right) & a < A_{1} \\[2ex]
\bar{L}_{y+1}(a) & a = a^{\ast} \\[2ex]
g_{y}\left( \bar{L}_{y,a-1} \right) & a^{\ast} < a < a_{+} \\[2ex]
\dfrac{\left( N_{y,a_{+}-1} + 0.01 \right)g_{y}\left( \bar{L}_{y,a_{+}-1} \right) + \left( N_{y,a_{+}} + 0.01 \right)g_{y}\left( \bar{L}_{y,a_{+}} \right)}{N_{y,a_{+}-1} + N_{y,a_{+}} + 0.02} & a = a_{+}
\end{cases}
```

where $`a^{\ast}`$ is the first age above $`A_{1}`$. Under this option:

1.  Ages in the linear phase take the length at $`A_{1}`$ given by their
    birth year’s parameters, so a cohort born in a poor year stays
    smaller,
2.  A poor growth year follows the affected cohorts as they age,
3.  The plus group is the average of the cohort entering it and the fish
    already there, weighted by numbers-at-age (the only place where
    growth depends on abundance), so growth is evaluated inside the
    population dynamics loop and the model is slower to build, and
4.  $`c(x)`$ is evaluated once from the first year’s curve and kept
    constant, so the deviations change mean length but not the spread.

We would use this option when the deviations represent conditions that a
cohort has lived through.

## Semi-parametric growth

`growth_semipar` adds a surface of year by age deviations on mean
length-at-age:

``` math
\bar{L}_{y,a}^{\ast} = \bar{L}_{y,a}\exp\left( \varepsilon_{y,a} \right)
```

which is applied after the curve (and after cohort propagation). This
allows for changes in size-at-age that the curve cannot capture (e.g., a
year in which only the four-year-olds were small), without estimating a
size-age transition for each year (which is not identifiable).

``` r

input_list <- Setup_Mod_Biologicals(
  input_list = input_list, ...,
  growth_model = "vb_schnute",
  growth_semipar = "2dar1",
  growth_semipar_spec = "est",
  growth_semipar_ages = 2:12,
  growth_semipar_years = 1990:2024
)
```

![](figures/af_growth_semipar.png)

*Top: a known year by age surface used to simulate length compositions
and conditional age-at-length. Bottom: mean length at age estimated from
those data by a model with a 2D AR(1) surface and by one with the
parametric curve alone, against the truth. Over the whole surface the
semi-parametric model is within 8.9% of the simulated mean length at
age, while the parametric curve alone is within 15.8%.*

The available options are the same as those for semi-parametric
selectivity: 1) `"iid"`, 2) `"rw"` (a random walk over years within an
age), 3) `"2dar1"` (a separable first-order autoregressive process over
ages and years), and 4) `"3dmarg"` and `"3dcond"` (a three-dimensional
Gaussian Markov random field over age, year and cohort, with marginal or
conditional variance).

Given that a single year and age deviation is not identifiable from
length data on its own, the correlated options are needed to borrow
information across neighboring ages and years. Thus, `"iid"` is mainly
useful as a null model, while `"2dar1"` is generally a sensible default,
and the three-dimensional options (which add a parameter and are also
correlated along cohorts) may be useful when a cohort signal is
expected. `growth_semipar_ages` and `growth_semipar_years` fix
deviations outside these ages and years at zero, and we would restrict
these to the ages and years covered by length data, since the deviations
are otherwise unconstrained. Projected years (`n_proj_yrs_devs` in
`Setup_Mod_Dim`) are always estimated, so that a projection uses the
growth the surface forecasts.

Note that under `growth_cv_type = "len"`, the spread follows the
deviated mean length, while under `"age"`, it is unaffected. When the
surface is used together with time-varying growth parameters, we would
use the parameters for changes that can be attributed to some mechanism
and the surface for the rest, while avoiding having both explain the
same variation.

### Why the two sets of deviations are separate

The two sets of deviations are dimensioned differently and are applied
at different points:

``` r

ln_growth_devs         # [n_pop, n_regions, n_yrs, n_growth_pars, n_sexes]  4th dim: parameter
ln_growth_semipar_devs # [n_pop, n_regions, n_yrs, n_ages,  n_sexes]  4th dim: age
```

`ln_growth_devs` is applied to the growth parameters before the curve is
evaluated, while `ln_growth_semipar_devs` is applied to mean
length-at-age after the curve (and after cohort propagation). Thus:

1.  `"2dar1"` and the three-dimensional options are only available for
    the surface, since correlation over age, year and cohort requires
    one of the dimensions to be age (so the parameter deviations only
    have `"iid"` and `"rw"`),
2.  Cohort propagation acts on the parameter deviations, while the
    surface is not propagated forward, and
3.  Parameter deviations keep size-at-age within the shape of the growth
    curve, while the surface allows size-at-age to move away from that
    shape entirely.

Both share one array, `growth_pe_pars`, where `growth_pe_pars[,,,,1]`
holds the time-varying standard deviations and `growth_pe_pars[,,,,2]`
holds the surface’s hyperparameters (values not used by a given option
are mapped off).

## Deviations as random effects

Both sets of deviations can be integrated out as random effects with the
Laplace approximation, rather than penalized (as is done for selectivity
deviations in
[`vignette("n_single_region_ebs_pollock_randomeff_case_study")`](https://chengmatt.github.io/SPoRC/dev/articles/n_single_region_ebs_pollock_randomeff_case_study.md)),
by passing the parameter names to
[`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md):

``` r

# time-varying growth parameters, with their process error estimated
fit <- fit_model(input_list$data, input_list$par, input_list$map,
                 random = "ln_growth_devs", newton_loops = 3, silent = TRUE)

# a semi-parametric surface, or both together
fit <- fit_model(input_list$data, input_list$par, input_list$map,
                 random = c("ln_growth_devs", "ln_growth_semipar_devs"),
                 newton_loops = 3, silent = TRUE)
```

Random effects are required when `growth_tv_sigma_spec = "est"` or
`growth_semipar_spec = "est"`, since estimating a process error standard
deviation together with the deviations it penalizes (both as fixed
effects) drives the standard deviation toward zero. When it is fixed, a
penalized likelihood approach is adequate and faster. Note that
[`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md)
only uses the exact Hessian for its Newton steps when there are no
random effects, so these steps are slower in a random effects model.

## Weight at age

``` r

input_list <- Setup_Mod_Biologicals(
  input_list = input_list,
  WAA = NULL, MatAA = MatAA, ...,
  growth_model = "richards",
  waa_model = "wt_len", wt_len_pars = dat$wtlen  # a, b in W = a L^b
)
```

Under `waa_model = "data"` (the default), weight-at-age is supplied
through `WAA`, `WAA_fish` and `WAA_srv`. Under `waa_model = "wt_len"`,
these are instead derived from the size-age transition and a
weight-length relationship $`W = \alpha L^{\beta}`$ (`wt_len_pars`),
evaluated at the length bin midpoints $`\tilde{\ell}_{l}`$:

``` math
W_{a} = \sum_{l} A_{l,a}\,\alpha\,\tilde{\ell}_{l}^{\beta}
```

Thus, weight-at-age accounts for the spread of length-at-age, rather
than being the weight at mean length (the two differ when
$`\beta \neq 1`$). Spawning and fleet weight-at-age use the size-age
transition at spawning time and at each fleet’s timing, so weight-at-age
is fleet-specific (and time-varying when growth is). We would use
`"wt_len"` when growth is estimated and biomass should reflect its
uncertainty and time-variation, and `"data"` when empirical
weight-at-age is available (which is generally preferable to a
weight-length relationship), or when matching an assessment that
supplies it.

Note that under `"wt_len"`, weight-at-age is a model output, but the
reference point and projection functions read `data$WAA`. Thus, users
will need to copy the reported weight-at-age into the data list before
calling
[`Get_Reference_Points()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md)
or
[`Do_Population_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md):

``` r

rep <- fit$rep
input_list$data$WAA <- rep$WAA
input_list$data$WAA_fish <- rep$WAA_fish
input_list$data$WAA_srv <- rep$WAA_srv
```

Additionally, `fish_waa_selected` and `srv_waa_selected` (set with the
fleet setup functions) compute catch and index biomass using
selectivity-weighted weight-at-age, which only applies with length-based
selectivity and derived weight-at-age. If retention is also
length-based, landed and discarded fish are weighed separately, so we
would use `fish_waa_selected = 1` when fitting discards in biomass.

## Compositions on coarser bins

`LenBinMap` maps the model’s length bins onto the bins the length
compositions are recorded on (a matrix dimensioned by `n_lens` and
`n_obs_lens`, with rows summing to 1), similar to how the ageing error
matrix maps ages. This allows growth to be modeled on fine length bins
(giving a smoother size-age transition and better-behaved tails), while
length compositions are fit on the bins they were collected on.

## Checking the setup

When `verbose = TRUE`,
[`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md)
prints a summary of the growth setup. For instance, the EBS Pacific cod
setup with a semi-parametric surface gives:

    Growth is estimated (Richards); SizeAgeTrans is built inside the model
    Growth parameters varying over time: L1 (iid), K (iid); link logit; size at age
      read from cohort propagation from 2000
    Weight at age (spawning, fishery, survey) is derived from growth and the
      weight-length relationship
    Semi-parametric growth: 2dar1 deviations on mean length at age over 48 years
      and 11 ages, process error fix
    Length compositions are recorded on 24 bins, mapped from the model's 121 bins
      inside the likelihood

After fitting, the following growth quantities are in the report:

| Field | What it holds |
|----|----|
| `growth_pars_y` | the parameters in effect, `[p x r x y x 6 x s]` |
| `Linf` | the derived asymptote, `[p x r x y x s]` |
| `L_beg` | mean length at age at the start of the year |
| `mean_LAA_fish`, `mean_LAA_srv`, `mean_LAA_spawn` | mean length at age at each fleet’s timing and at spawning |
| `sd_LAA_*` | the matching spreads |
| `SizeAgeTrans_fish`, `SizeAgeTrans_srv`, `SizeAgeTrans_spawn` | the size-age transitions |
| `growth_tv_nLL`, `growth_semipar_nLL` | the deviation penalties |

Before interpreting a time-varying growth fit, we would plot
`growth_pars_y` over time and compare `mean_LAA_*` against any external
length-at-age data, since large swings in growth without an identifiable
mechanism are likely absorbing something else (most often selectivity or
a change in sampling).

## Summary

| Question | Argument | Default and when to move off it |
|----|----|----|
| Estimate growth at all? | `growth_model` | `"none"`; move when fitting length or CAAL data |
| Which curve? | `growth_model` | `"vb_schnute"`; `"richards"` only if $`\rho`$ moves |
| Where to anchor? | `growth_A1`, `growth_A2` | no default; ages the data cover |
| Is $`L_{2}`$ the asymptote? | `growth_A2 = "Linf"` | no; use when matching a source that says so |
| How does the CV interpolate? | `growth_cv_type` | `"len"`; `"age"` for a steadier decline |
| CVs or SDs? | `growth_sd_type` | `"cv"`; `"sd"` if young ages get implausibly tight |
| Length distribution? | `growth_dist` | `"normal"`; `"lognormal"` at large spread, paired with `growth_sd_type = "sd"` |
| Plus group size? | `growth_plus_group` | `"mixture"`; `"curve"` only near the asymptote |
| Share across strata? | `growth_spec`, `growth_fix` | `"est_all"`; share regions, split sexes, fix `CV2` |
| Recruits in several seasons? | `growth_settle_time`, `growth_pop_group` | `0`; one population for each settlement when their sizes differ |
| Does growth move? | `growth_tv_model` | `NULL`; name only defensible parameters |
| Bounded deviations? | `growth_tv_link` | `"log"`; prefer `"logit"` with bounds |
| Memory of past years? | `growth_tv_type` | `"curve"`; `"cohort"` for lived conditions |
| Shape changes too? | `growth_semipar` | `"none"`; `"2dar1"` when the curve cannot express it |
| Penalized or integrated? | `random` in [`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md) | penalized; integrate to estimate a process error |
| Where does weight come from? | `waa_model` | `"data"`; `"wt_len"` to inherit growth’s uncertainty |

## See also

- [`vignette("c_model_equations")`](https://chengmatt.github.io/SPoRC/dev/articles/c_model_equations.md)
  for the equations behind each option.
- [`vignette("t_model_options")`](https://chengmatt.github.io/SPoRC/dev/articles/t_model_options.md)
  for the full argument reference.
- [`vignette("ad_goa_rex_sole_case_study")`](https://chengmatt.github.io/SPoRC/dev/articles/ad_goa_rex_sole_case_study.md)
  for constant parametric growth with conditional age-at-length in a
  two-region model.
- [`vignette("ae_ebs_pacific_cod_case_study")`](https://chengmatt.github.io/SPoRC/dev/articles/ae_ebs_pacific_cod_case_study.md)
  for Richards growth with time-varying parameters kept cohort by
  cohort.
- [`vignette("n_single_region_ebs_pollock_randomeff_case_study")`](https://chengmatt.github.io/SPoRC/dev/articles/n_single_region_ebs_pollock_randomeff_case_study.md)
  for the random effects options the growth deviations share with
  selectivity.
