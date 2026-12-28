# Description of Model Equations

The Stochastic Population over Regional Components (`SPoRC`) model is a
generalized integrated population model written in `RTMB` (R bindings
for Template Model Builder; Kristensen et al., 2016) that supports age,
sex, population, seasonal, and spatially-structured dynamics. Population
dynamics operate across an annual time step that is further subdivided
into $`n_\tau`$ seasons of duration $`\Delta\tau`$ (where
$`\sum_\tau \Delta\tau = 1`$). Within each annual-seasonal cycle,
processes occur in the following order:

1.  Recruitment generally occurs in the first season, with additional
    recruits apportioned to subsequent seasons according to seasonal
    proportions. The exception is age-0 recruitment (see Recruitment
    Processes), where recruits enter no earlier than the spawning
    season,
2.  Markovian movement of individuals (only in the spatial model) and
    total mortality act within the season, and individuals advance in
    age at the end of the final season.

How movement and mortality are sequenced within step 2 is set by
`move_timing`: movement then mortality (`0`, the default), mortality
then movement (`1`), or both acting simultaneously and continuously
(`2`). The three options give the same result when there is no movement
(e.g., single-region models), when total mortality is the same across
regions, or when mortality is zero.

Tag releases occur simultaneous to recruitment in the release year and
season (i.e., recruits can be tagged), and tag recaptures are computed
each season.

These processes are modeled across five primary partitions: population
($`p`$), region ($`r`$), year ($`y`$), season ($`\tau`$), age ($`a`$ and
$`a_{+}`$, where $`a_{+}`$ is the plus group), and sex ($`s`$). In
single-population, single-region and/or single-sex models, these
equations generally reduce by setting $`p = 1`$, $`r = 1`$ and/or
$`s = 1`$. In general, the same equations are used for both simulation
and estimation.

### Process Equations

#### Population Initialization

In `SPoRC`, three primary methods exist to initialize the equilibrium
population of the model. The first method derives the equilibrium
population using the following process:

``` math
N_{p,r,a,s}^{'} = \mu_p^{\text{RecInit}}\exp\left( - (a - 1) \cdot Z_{p,r,a,s}^{'} \right)\psi_{p,r,y = 1,s}\zeta_{p,r},\quad\text{for }2 \leq a < a_{+}
```

``` math
Z_{p,r,a,s}^{'} = \text{Natmort}_{p,r,y = 1,a,s} + \sum_{f=1}^{n_f} F_{r,\tau,f}^{\text{Init}} \cdot \mathbb{1}_{r,\tau,f}^{\text{Catch}} \cdot \left[\text{Sel}_{p,r,y=1,\tau,a,s,f}^{\text{Fsh}} \cdot \text{Sel}_{p,r,y=1,\tau,a,s,f}^{\text{Ret}} + \text{Sel}_{p,r,y=1,\tau,a,s,f}^{\text{Fsh}} \cdot \left(1 - \text{Sel}_{p,r,y=1,\tau,a,s,f}^{\text{Ret}}\right) \cdot \delta_{r,\tau,f}\right]
```

where:

- $`N_{p,r,a,s}^{'}`$ are the equilibrium numbers-at-age,
- $`\mu_p^{\text{RecInit}}`$ is a global recruitment parameter used to
  scale the equilibrium age structure, either the recruitment parameter
  of the stock-recruit relationship (virgin or mean recruitment) or a
  separate recruitment scalar estimated only for initialization,
- $`Z_{p,r,a,s}^{'}`$ is the initial instantaneous total mortality rate,
- $`\text{Natmort}_{p,r,y = 1,a,s}`$ is the instantaneous natural
  mortality rate,
- $`\mu_{r,\tau,f}^{\text{Fsh}}`$ is the log-mean fishing mortality rate
  for fleet $`f`$ in region $`r`$ and season $`\tau`$,
- $`F_{r,\tau,f}^{\text{Init}}`$ is the initialization fishing mortality
  for fleet $`f`$, either a proportion of the mean fishing mortality or
  an absolute rate (see below),
- $`\mathbb{1}_{r,\tau,f}^{\text{Catch}}`$ is an indicator variable
  equal to 1 if fleet $`f`$ is active in region $`r`$ and season
  $`\tau`$ in year 1, and 0 otherwise,
- $`\text{Sel}_{p,r,y = 1,\tau,a,s,f}^{\text{Fsh}}`$ is the total
  fishery selectivity-at-age for fleet $`f`$,
- $`\text{Sel}_{p,r,y = 1,\tau,a,s,f}^{\text{Ret}}`$ is the retention
  selectivity-at-age for fleet $`f`$,
- $`\delta_{r,\tau,f}`$ is the discard mortality rate for fleet $`f`$ in
  region $`r`$ and season $`\tau`$,
- $`n_f`$ is the number of fishing fleets,
- $`\psi_{p,r,y,s}`$ describes the recruitment sex-ratio,
- $`\zeta_{p,r}`$ apportions the global recruitment parameter across
  regions (estimated using a multinomial logit transform to ensure
  proportions sum to one).

The initialization fishing mortality $`F_{r,\tau,f}^{\text{Init}}`$ is
derived from a single parameter $`\theta_{r,\tau,f}^{\text{Init}}`$
(`init_F_par`), in one of two forms set by `init_F_form`:

``` math
F_{r,\tau,f}^{\text{Init}} = \begin{cases}
\text{logit}^{-1}\left(\theta_{r,\tau,f}^{\text{Init}}\right) \cdot \exp\left(\mu_{r,\tau,f}^{\text{Fsh}}\right), & \texttt{init\_F\_form = "prop"}\\[4pt]
\exp\left(\theta_{r,\tau,f}^{\text{Init}}\right), & \texttt{init\_F\_form = "abs"}
\end{cases}
```

Under `"prop"`, the initialization F is a proportion of the mean fishing
mortality, while under `"abs"` it is an absolute rate. Whether
$`\theta^{\text{Init}}`$ is estimated is set by `init_F_spec`. Note that
the lognormal bias correction used for recruitment deviations is also
applied to $`\mu_p^{\text{RecInit}}`$, as a fixed offset.

The plus group ($`a_{+}`$) of the initial population is then computed
as:

``` math
N_{p,r,a_{+},s}^{'} = N_{p,r,a_{+} - 1,s}^{'}\dfrac{\exp\left( - Z_{p,r,a = a_{+} - 1,s}^{'} \right)}{1 - \exp\left( - Z_{p,r,a = a_{+},s}^{'} \right)}
```

However, this scalar geometric series solution assumes that the plus
group accumulates in a closed system. Therefore, when movement dynamics
are present, this solution does not correctly accumulate individuals
into the plus group.

To address this, additional methods are provided to explicitly
incorporate movement dynamics into the plus group calculation. In
particular, the initial population can be derived by iterating the
population to equilibrium. An exponential decay model is used to first
initialize the age structure at the first iteration:

``` math
\begin{matrix}
N_{p,r,a,s}^{'} = \left\{ \begin{matrix}
\mu_p^{\text{RecInit}}\,\psi_{p,r,y = 1,s}\,\zeta_{p,r}, & \text{if }a = 1 \\
\mu_p^{\text{RecInit}}\,\psi_{p,r,y = 1,s}\,\zeta_{p,r}\,\exp\left( - \sum_{a = 1}^{n_{a}}Z_{p,r,a,s}^{'} \right), & \text{if }a > 1 \\
\end{matrix} \right.\  \\
\end{matrix}
```

The initialized age structure is then iterated forward to equilibrium by
applying recruitment, the seasonal transition $`\mathbf{\Phi}`$ (see
Population Projection), and ageing.

While the iterative method correctly accumulates the plus group when
movement is present, it can be computationally inefficient. Therefore,
`SPoRC` enables users to compute the plus group using the matrix
formulation of the geometric series, which correctly accounts for
movement processes. With $`\mathbf{\Phi}_{p,\tau,a,s}^{'}`$ as the
seasonal transition evaluated at the equilibrium mortality
$`\mathbf{Z}_{p,a,s}^{'}`$, the year-long transition for age $`a`$ is:

``` math
\mathbf{G}_{p,s}^{a} = \left( \mathbf{\Phi}_{p,n_\tau,a,s}^{'} \right)^{T}\left( \mathbf{\Phi}_{p,n_\tau - 1,a,s}^{'} \right)^{T}\cdots\left( \mathbf{\Phi}_{p,1,a,s}^{'} \right)^{T}
```

The population is projected forward to the penultimate age
($`\mathbf{N}_{p,a_{+} - 1,s}^{'}`$), and the penultimate age is then
projected forward through one more year:

``` math
\mathbf{X}_{p,s} = \mathbf{G}_{p,s}^{a_{+} - 1}\,\mathbf{N}_{p,a_{+} - 1,s}^{'}
```

where $`\mathbf{X}_{p,s}`$ represents the culmination of processes
applied to the penultimate age, and $`\mathbf{G}_{p,s}^{a_{+}}`$ takes
the place of the survival ratio in the scalar series, such that the plus
group solution incorporating movement is:

``` math
\mathbf{N}_{p,a_{+},s}^{'} = \left( \mathbf{I -}\mathbf{G}_{p,s}^{a_{+}} \right)^{- 1}\mathbf{X}_{p,s}
```

Under $`\text{move\_timing} = 0`$ and a single season,
$`\mathbf{G}_{p,s}^{a}`$ is
$`\text{diag}\left( \exp\left( - \mathbf{Z}_{p,a,s}^{'} \right) \right)\left( \mathbf{M}_{p,y = 1,a,s} \right)^{T}`$.
When only a single region is modeled or no movement occurs (i.e., an
identity matrix), the matrix formulation simplifies to the standard
scalar geometric series solution under every `move_timing`.

Following the definition of equilibrium age structure, initial age
deviations can be applied:

``` math
\begin{matrix}
N_{p,r,y = 1,a \neq 1,s} = N'_{p,r,a \neq 1,s}\text{exp}\left( \epsilon_{p,r,i}^{\text{Init}} \right) \\
\end{matrix}
```

where $`N_{p,r,y = 1,a \neq 1,s}`$ represents the numbers-at-age in the
first model year and season except for recruits ($`a \neq 1`$). These
values can be treated as a stochastic process by applying multiplicative
lognormal deviations $`\epsilon_{p,r,i}^{\text{Init}}`$ to the initial
equilibrium age structure. Note that the index $`i`$ is introduced
because users can determine whether initial age deviations are estimated
up to the penultimate age class, or across all classes including the
plus group.

Finally, the initial age structure can be specified as fully free
(`InitDevs_type = "free"`), in which case no equilibrium is projected
and the deviations are the initial numbers themselves:

``` math
N_{p,r,y = 1,a \neq 1,s} = \psi_{p,r,y=1,s}\exp\left( \epsilon_{p,r,i}^{\text{Init}} \right)
```

with the first age still taken from the recruitment process. Under
`InitDevs_sex_spec = "est_all"`, each sex has its own deviations
$`\epsilon_{p,r,i,s}^{\text{Init}}`$ (rather than one curve shared by
every sex, `"est_shared_s"`), which under the free option gives

``` math
N_{p,r,y = 1,a \neq 1,s} = \psi_{p,r,y=1,s}\exp\left( \epsilon_{p,r,i,s}^{\text{Init}} \right)
```

#### Recruitment Processes

Recruitment can be specified to arise about a mean parameter
($`\mu_p^{\text{Rec}}`$):

``` math
\begin{matrix}
N_{p,r,y,\tau = 1,a = 1,s} = \mu_p^{\text{Rec}}\exp\left( \epsilon_{p,r,y}^{\text{Rec}} - \frac{\sigma_{\text{Rec}}^{2}}{2}b_{y} \right)\chi_{p,\tau = 1}\psi_{p,r,y,s}\zeta_{p,r} \\
\end{matrix}
```

where $`\epsilon_{p,r,y}`$ are annual, lognormally distributed
recruitment deviations with a lognormal bias correction term
($`\frac{\sigma_{\text{Rec}}^{2}}{2}b_{y}`$), with $`b_{y}`$
representing the bias correction ramp from Methot and Taylor (2011), and
$`\chi_{p,\tau}`$ is the proportion of annual recruitment assigned to
season $`\tau`$ for population $`p`$ (with
$`\sum_\tau \chi_{p,\tau} = 1`$). For seasons $`\tau > 1`$, recruits are
added to the existing numbers at age 1:

``` math
N_{p,r,y,\tau > 1,a = 1,s} = N_{p,r,y,\tau > 1,a = 1,s} + \text{TotalRec}_{p,r,y} \cdot \chi_{p,\tau} \cdot \psi_{p,r,y,s}
```
where $`\text{TotalRec}_{p,r,y}`$ is the total annual recruitment
(before seasonal apportionment) for population $`p`$ in region $`r`$ and
year $`y`$.

The seasonal proportions can vary by year, either given for each year
(`fixed_rec_seas_prop` with a year dimension) or with deviations
$`\epsilon_{p,y,\tau}^{\chi}`$ (`rec_seas_prop_model`):

``` math
\chi_{p,y,\tau} = \frac{\chi_{p,\tau}\exp\left( \epsilon_{p,y,\tau}^{\chi} \right)}{\sum_{\tau'}\chi_{p,\tau'}\exp\left( \epsilon_{p,y,\tau'}^{\chi} \right)}
```

where the first season with recruits has no deviation.
$`\chi_{p,y,\tau}`$ then replaces $`\chi_{p,\tau}`$ in each year, with
the first year’s proportions used for the initial age structure and
those of `SR_ref_yr` for unfished spawning biomass per recruit.

Recruits that settle partway through a season (`rec_settle_frac`, the
fraction $`f_{p,\tau}`$ of the season elapsed at settlement) still enter
at its start, but are scaled up by the natural mortality before they
settle,

``` math
\chi_{p,\tau}\exp\left( M_{p,r,y,\tau,a = 1,s}\,\Delta_{\tau}\,f_{p,\tau} \right)
```

with $`\Delta_{\tau}`$ as the duration of the season in years. Thus,
without fishing, the number of fish left at settlement is the season’s
proportion of the recruits. Fish are available to fleets from the start
of the season, so they can be caught before they settle, and a survey
earlier in the season than settlement counts them as well.

Recruitment can also be specified to arise from a Beverton-Holt stock
recruitment function to invoke density-dependent population dynamics,
following the steepness parameterization (Mace and Doonan, 1988).
Localized density-dependent recruitment is defined as:

``` math
\begin{matrix}
N_{p,r,y,\tau = 1,a = 1,s} = \dfrac{4\mu_p^{\text{Rec}}\zeta_{p,r}h_{p,r}{\text{effSSB}}_{p,y - RecLag}}{\left( 1 - h_{p,r} \right)\text{SSB0}_{p,r} + \left( 5h_{p,r} - 1 \right){\text{effSSB}}_{p,y - RecLag}}\exp\left( \epsilon_{p,r,y}^{\text{Rec}} - \frac{\sigma_{\text{Rec}}^{2}}{2}b_{y} \right)\chi_{p,\tau=1}\psi_{p,r,y,s} \\
\end{matrix}
```

while global density-dependent recruitment can be defined as:

``` math
\begin{matrix}
N_{p,r,y,\tau = 1,a = 1,s} = \dfrac{4\mu_p^{\text{Rec}}\zeta_{p,r}h_p\sum_{r}^{}{SSB}_{p,r,y - RecLag}}{(1 - h_p)\sum_{r}^{}{SSB0_{p,r}} + (5h_p - 1)\sum_{r}^{}{SSB}_{p,r,y - RecLag}}\exp\left( \epsilon_{p,r,y}^{\text{Rec}} - \frac{\sigma_{\text{Rec}}^{2}}{2}b_{y} \right)\chi_{p,\tau=1}\psi_{p,r,y,s} \\
\end{matrix}
```

where $`\mu_p^{\text{Rec}}`$ under this parameterization is the virgin
unfished recruitment for population $`p`$, $`h_{p,r}`$ (or $`h_p`$) is
the steepness parameter representing the fraction of
$`\mu_p^{\text{Rec}}\zeta_{p,r}`$ that would be produced when at 20% of
$`\text{SSB0}_{p,r}`$ (or $`\sum_{r}^{}{SSB0_{p,r}}`$). The steepness
parameter is constrained to be between values of 0.2 and 1 and are
estimated in bounded logit space. $`\text{SSB0}_{p,r}`$ is a derived
variable that represents the unfished spawning stock biomass.
$`{SSB}_{p,r,y - RecLag}`$ is the spawning stock biomass for population
$`p`$ in region $`r`$, and $`\text{effSSB}_{p,y}`$ is the effective
spawning stock biomass (see Effective Spawning Biomass and
Multi-Population Dynamics below).

With several populations, global density dependence puts all of them on
one curve. Spawning biomass and $`\text{SSB0}`$ are then summed across
populations as well as regions, and the curve’s $`R_0`$ is the total
over populations. Each population takes a proportion $`\pi_p`$ of it
(`rec_pop_prop`, with $`\sum_p \pi_p = 1`$), such that
$`\mu_p^{\text{Rec}} = \pi_p R_0`$. The proportions are fixed, or
estimated through a multinomial logit transformation.

The proportions can vary by year with deviations
$`\epsilon_{p,y}^{\pi}`$ (`rec_pop_prop_model`):

``` math
\pi_{p,y} = \frac{\pi_p\exp\left( \epsilon_{p,y}^{\pi} \right)}{\sum_{p'}\pi_{p'}\exp\left( \epsilon_{p',y}^{\pi} \right)}
```

where the first population has no deviation. The recruits of each
population are then multiplied by $`\pi_{p,y} / \pi_p`$, such that the
total over populations still comes from the curve and the recruitment
deviation they share. $`\text{SSB0}`$ and the initial age structure use
$`\pi_p`$.

A Ricker stock-recruit relationship can alternatively be specified
(`rec_model = "ricker_rec"`), written in a depletion form. For localized
density dependence:

``` math
N_{p,r,y,\tau = 1,a = 1,s} = \mu_p^{\text{Rec}}\zeta_{p,r}\frac{\text{effSSB}_{p,y - RecLag}}{\text{SSB0}_{p,r}}\exp\left( \alpha_{p,r}\left\lbrack 1 - \frac{\text{effSSB}_{p,y - RecLag}}{\text{SSB0}_{p,r}} \right\rbrack \right)\exp\left( \epsilon_{p,r,y}^{\text{Rec}} - \frac{\sigma_{\text{Rec}}^{2}}{2}b_{y} \right)\chi_{p,\tau=1}\psi_{p,r,y,s}
```

with the global form defined analogously by replacing the regional
spawning biomass and $`\text{SSB0}`$ with their sums across regions. The
log-slope is derived from steepness as:

``` math
\alpha_{p,r} = \log\left( \frac{4h_{p,r}}{1 - h_{p,r}} \right)
```

so the curve passes through $`(\text{SSB0}, R_0)`$. Note that
$`R(0.2\,\text{SSB0})/R_0 = 0.2\left(4h/(1-h)\right)^{0.8}`$ under the
Ricker, which exceeds $`h`$, so steepness values (and priors) are not
interchangeable between the Beverton-Holt and Ricker forms.

For both stock-recruit forms, unfished spawning biomass per recruit
($`\phi_0`$) is computed from the biological inputs of a single
reference year (`SR_ref_yr`, the first model year by default), while
$`R_0`$ is the year’s own value,
$`\text{SSB0}_y = \phi_0(\texttt{SR\_ref\_yr})\, R_{0,y}`$. $`R_0`$ can
vary over time through `R0_blocks`,
$`R_{0,p,y} = \exp\left(\ln R_{0,p,b(y)}\right)`$, in which case
$`\text{SSB0}`$ and depletion change at the block boundary. Where a
single value is required (the initial age structure, regional
apportionment, the $`R_0`$ prior, the $`\ln r_{init}`$ penalty, the
stock-recruit penalty scale, and the curve of $`MSY`$ reference points
and projections), `R0_ref_block` is used. Because $`\phi_0`$ comes from
one year, there is one curve over the whole time series, and changes in
weight, maturity, natural mortality or movement only move the stock
along it (Miller and Brooks, 2021). Projections and $`MSY`$ reference
points use the same curve.

The spawning stock biomass is the product of numbers-at-age, spawning
weight-at-age, and maturity-at-age for females in the spawning season
$`\tau^{spawn}`$:

``` math
\begin{matrix}
SSB_{p,r,y} = \sum_{a = 1}^{a_{+}}{N_{p,r,y,\tau^{spawn},a,s = 1}^{spawn}W_{p,r,y,\tau^{spawn},a,s = 1}^{spawn}\text{Mat}_{p,r,y,\tau^{spawn},a,s = 1}} \\
\end{matrix}
```

where $`N^{spawn}`$ is the numbers-at-age propagated to the spawning
point $`t^{spawn}`$ within the spawning season (see Spawning Biomass
Timing).

For single-sex models, SSB is multiplied by 0.5 to obtain female-only
spawning biomass.

Note that `SPoRC` does not have a separate input for fecundity-at-age.
However, fecundity can be specified through maturity-at-age as
$`\text{Mat}_{a} = \text{Fec}_{a} / W_{a}^{spawn}`$, in which case SSB
and $`\text{SSB0}`$ are in units of fecundity (this is only exact when
weight-at-age is supplied as data).

Note that $`RecLag`$ denotes the delay (in seasons) between spawning and
when recruits enter the population ($`RecLag \geq 1`$, or $`RecLag = 0`$
for age-0 recruitment). When $`y \leq RecLag`$, the initial equilibrium
spawning biomass is used instead of $`{SSB}_{p,r,y - RecLag}`$.

##### Stock-Recruit Curve as a Penalty

Alternatively, `rec_model = "mean_rec"` with `sr_penalty = "bh"` or
`"ricker"` keeps recruitment arising about the mean parameter,

``` math
R_{p,r,y} = \mu_p^{\text{Rec}}\zeta_{p,r}\exp\left( \epsilon_{p,r,y}^{\text{Rec}} - \frac{\sigma_{\text{Rec}}^{2}}{2}b_{y} \right)
```

where $`R_{p,r,y} \equiv \text{TotalRec}_{p,r,y}`$ is the realized total
annual recruitment, while a stock-recruit curve (the Beverton-Holt or
Ricker expression above, with no recruitment deviation) gives a
prediction $`{\widehat{R}}_{p,r,y}`$ (`SR_pred`). The curve only enters
the model through the log residual

``` math
\xi_{p,r,y}^{\text{SR}} = \log R_{p,r,y} - \log{\widehat{R}}_{p,r,y}
```

which is penalized in the objective function (see Stock-Recruit
Residual). The scale of the curve is set by `sr_R0_spec`, either from
$`\mu_p^{\text{Rec}}`$ (`"shared"`, the default), its own estimated
scale $`\mu_p^{\text{SR}}`$ (`"est"`), or $`\mu_p^{\text{RecInit}}`$
(`"rinit"`, which requires `use_rinit = 1`).

##### Age-0 Recruitment ($`RecLag = 0`$)

When $`RecLag = 0`$, recruitment in year $`y`$ is driven by that same
year’s spawning biomass, and recruits enter starting in the spawning
season $`\tau^{spawn}`$ rather than season 1 (with any remaining
seasonal share added to the existing numbers at age 1, as above). Thus,
$`\chi_{p,\tau}`$ must be zero for every season before $`\tau^{spawn}`$,
and maturity at age 1 must be zero. Under $`\text{move\_timing} = 0`$,
age-0 recruits are given that season’s movement step when
$`\text{do\_recruits\_move} = 1`$, while under $`\text{move\_timing}`$ 1
and 2 they are moved by the end-of-season transition along with every
other age.

##### Effective Spawning Biomass and Multi-Population Dynamics

When multiple populations are modeled ($`n_p > 1`$), effective spawning
biomass at each population’s natal region accounts for stray
contributions from other populations:

``` math
\begin{matrix}
\text{effSSB}_{p,y} = SSB_{p, r^{\text{natal}}_p, y} + \sum_{p' \neq p} \frac{\phi_{p',y}}{npop_r} \cdot SSB_{p', r^{\text{natal}}_p, y}
\end{matrix}
```

where $`r^{\text{natal}}_p`$ is the natal region of population $`p`$,
$`\phi_{p',y}`$ is the stray rate of population $`p'`$ (the fraction of
its spawning biomass contributing to non-natal regions), and the sum is
taken over all other populations $`p' \neq p`$. For a single population,
$`\text{effSSB}_{1,y} = \sum_r SSB_{1,r,y}`$. Note that $`npop_r`$ is
the number of populations in a given region, where the contribution of
$`\phi_{p',y}`$ is split evenly among populations.

##### Single-Season Spawning Movement

When $`n_\tau = 1`$ and $`n_p > 1`$, a separate spawning movement matrix
$`\mathbf{M}^{spawn}_{p,y,a,s}`$ is applied to both fished and unfished
numbers-at-age prior to computing spawning biomass quantities,
representing natal homing of individuals to their spawning grounds. This
acts on the numbers already propagated to the spawning point,

``` math
\left(\mathbf{N}^{homed}_{p,y,a,s}\right)^T = \left(\mathbf{N}^{spawn}_{p,y,\tau^{spawn},a,s}\right)^T \mathbf{M}^{spawn}_{p,y,a,s}
```

where, under $`\text{move\_timing} = 0`$, natal homing is applied before
the $`t^{spawn}`$ mortality, and under $`\text{move\_timing}`$ 1 and 2
after it.

This additional movement is applied only for spawning biomass
calculations and does not alter the numbers-at-age array used for
subsequent mortality and movement processes.

#### Population Projection

Following recruitment processes, the population is projected forward. In
the spatial model, each season advances the population under both
Markovian movement and total mortality, where movement is described by a
first-order Markov matrix $`\mathbf{M}_{p,y,\tau,a,s}`$ acting on the
numbers-at-region vector,
$`\left( \mathbf{N}_{p,y,\tau,a,s} \right)^{T}\mathbf{M}_{p,y,\tau,a,s}`$.
In a single-region case, no movement is applied (i.e.,
$`\mathbf{M}_{p,y,\tau,a,s}`$ is an implied identity matrix).

Movement and mortality are combined into a single seasonal transition
$`\mathbf{\Phi}_{p,y,\tau,a,s}`$, where $`\mathbf{Z}_{p,y,\tau,a,s}`$ is
the vector of seasonal total mortality across regions,
$`\mathbf{s}_{p,y,\tau,a,s} = \exp\left( -\mathbf{Z}_{p,y,\tau,a,s} \right)`$
is seasonal survival, and $`\dot{\mathbf{Q}}_{p,y,\tau,a,s}`$ is the
CTMC generator:

``` math
\mathbf{\Phi}_{p,y,\tau,a,s} = \begin{cases}
\mathbf{M}_{p,y,\tau,a,s}\,\text{diag}\left( \mathbf{s}_{p,y,\tau,a,s} \right) & \text{move\_timing} = 0 \\[4pt]
\text{diag}\left( \mathbf{s}_{p,y,\tau,a,s} \right)\mathbf{M}_{p,y,\tau,a,s} & \text{move\_timing} = 1 \\[4pt]
\left[ \exp\left( \mathbf{\Lambda}_{p,y,\tau,a,s} \right) \right]^{T} & \text{move\_timing} = 2 \\
\end{cases}
```

where

``` math
\mathbf{\Lambda}_{p,y,\tau,a,s} = \dot{\mathbf{Q}}_{p,y,\tau,a,s}^{T}\,\Delta\tau - \text{diag}\left( \mathbf{Z}_{p,y,\tau,a,s} \right)
```

is the combined movement-mortality generator for the season
($`\dot{\mathbf{Q}}`$ is stored row-wise, hence the transpose). Note
that $`\mathbf{\Lambda}`$ already includes the season duration, so
propagating a fraction $`t \in [0,1]`$ of the way through the season is
$`\exp\left( \mathbf{\Lambda}\,t \right)`$. Under
$`\text{move\_timing} = 2`$, $`\mathbf{M}`$ does not appear, and an
estimated CTMC generator is required ($`\text{move\_type} = 1`$ with
$`\text{use\_fixed\_movement} = 0`$).

For seasons within a year ($`\tau < n_\tau`$), individuals advance to
the next season at the same age:

``` math
\left( \mathbf{N}_{p,y,\tau + 1,a,s} \right)^{T} = \left( \mathbf{N}_{p,y,\tau,a,s} \right)^{T}\mathbf{\Phi}_{p,y,\tau,a,s}
```

At the end of the final season ($`\tau = n_\tau`$), individuals advance
in age:

``` math
\left( \mathbf{N}_{p,y + 1,1,a + 1,s} \right)^{T} = \left( \mathbf{N}_{p,y,n_\tau,a,s} \right)^{T}\mathbf{\Phi}_{p,y,n_\tau,a,s},\quad\text{for }1 \leq a < a_{+}
```

``` math
\left( \mathbf{N}_{p,y + 1,1,a_{+},s} \right)^{T} = \left( \mathbf{N}_{p,y + 1,1,a_{+},s} \right)^{T} + \left( \mathbf{N}_{p,y,n_\tau,a_{+},s} \right)^{T}\mathbf{\Phi}_{p,y,n_\tau,a_{+},s}
```

When $`\text{move\_timing} = 0`$ these reduce to the elementwise
sequential form, with movement applied first as
$`\mathbf{N}_{p,y,\tau,a,s} = \left( \mathbf{N}_{p,y,\tau,a,s} \right)^{T}\mathbf{M}_{p,y,\tau,a,s}`$
and mortality applied afterwards as:

``` math
N_{p,r,y,\tau + 1,a,s} = N_{p,r,y,\tau,a,s}\exp\left( - Z_{p,r,y,\tau,a,s} \right)
```

``` math
N_{p,r,y + 1,1,a + 1,s} = N_{p,r,y,n_\tau,a,s}\exp\left( - Z_{p,r,y,n_\tau,a,s} \right),\quad\text{for }1 \leq a < a_{+}
```

``` math
N_{p,r,y + 1,1,a_{+},s} = N_{p,r,y+1,1,a_{+},s} + N_{p,r,y,n_\tau,a_{+},s}\exp\left( - Z_{p,r,y,n_\tau,a_{+},s} \right)
```

If recruits do not move ($`\text{do\_recruits\_move} = 0`$),
$`\mathbf{M}_{p,y,\tau,a=1,s} = \mathbf{I}`$ and
$`\dot{\mathbf{Q}}_{p,y,\tau,a=1,s} = \mathbf{0}`$, so
$`\mathbf{\Phi}_{p,y,\tau,a=1,s}`$ reduces to
$`\text{diag}\left( \mathbf{s}_{p,y,\tau,a=1,s} \right)`$ under all
three cases.

$`Z_{p,r,y,\tau,a,s}`$ denotes the seasonal total instantaneous
mortality rate and is defined as the combination of natural mortality
($`\text{Natmort}_{p,r,y,\tau,a,s}`$) scaled by seasonal duration
$`\Delta\tau`$, retained fishing mortality
($`\text{retFmort}_{p,r,y,\tau,a,s,f}`$), and dead discard fishing
mortality ($`\text{discFmort}_{p,r,y,\tau,a,s,f}`$):

``` math
\begin{matrix}
Z_{p,r,y,\tau,a,s} = \text{Natmort}_{p,r,y,\tau,a,s} \cdot \Delta\tau + \sum_{f}^{}\left[\text{retFmort}_{p,r,y,\tau,a,s,f} + \text{discFmort}_{p,r,y,\tau,a,s,f}\right] \\
\end{matrix}
```

where the retained and dead discard fishing mortality rates at age are:

``` math
\text{retFmort}_{p,r,y,\tau,a,s,f} = \text{Fmort}_{r,y,\tau,f} \cdot \text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Fsh}} \cdot \text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Ret}}
```

``` math
\text{discFmort}_{p,r,y,\tau,a,s,f} = \text{Fmort}_{r,y,\tau,f} \cdot \text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Fsh}} \cdot \left(1 - \text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Ret}}\right) \cdot \delta_{r,y,\tau,f}
```

Here, $`\text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Fsh}}`$ is the total
fishery selectivity (governing encounter probability),
$`\text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Ret}}`$ is the retention
selectivity (governing the probability of retention given encounter),
and $`\delta_{r,y,\tau,f}`$ is the discard mortality rate for fleet
$`f`$. Only the dead fraction of discards contributes to total
mortality. When both are by length, retention selectivity at age is
averaged over the fish encountered (see [Selecting at length rather than
at age](#selecting-at-length-rather-than-at-age)). The seasonal
instantaneous fishing mortality rate is defined as:

``` math
\begin{matrix}
\text{Fmort}_{r,y,\tau,f} = \mu_{r,\tau,f}^{\text{Fsh}}\text{exp}\left( \epsilon_{r,y,\tau,f}^{\text{Fsh}} \right) \\
\end{matrix}
```

where $`\text{Fmort}_{r,y,\tau,f}`$ is parameterized based on lognormal
deviations ($`\epsilon_{r,y,\tau,f}^{\text{Fsh}})`$ about a mean fishing
mortality parameter for a given region, season, and fishery fleet
($`\mu_{r,\tau,f}^{\text{Fsh}}`$). When no catch data are available for
a given region, season, and fleet, fishing mortality is set to zero.

Alternatively, `ln_F_mean_spec = "fix"` fixes the mean at its starting
value (zero on the log scale unless supplied), such that

``` math
\text{Fmort}_{r,y,\tau,f} = \exp\left( \epsilon_{r,y,\tau,f}^{\text{Fsh}} \right)
```

and the deviations are annual log fishing mortality. This must be paired
with a penalty that leaves the level of $`F`$ free
(`Fdev_pen_center = "own_mean"`, `Fdev_model = "rw"`, or
`Use_F_pen = 0`). An `"iid"` or `"ar1"` penalty centered on zero would
shrink the deviations toward $`F = 1`$, so that combination is stopped
at setup.

The discard mortality rate is parameterized analogously via logistic
deviations about a mean logit-scale discard mortality rate:

``` math
\delta_{r,y,\tau,f} = \text{logistic}\left(\mu_{r,\tau,f}^{\delta} + \epsilon_{r,y,\tau,f}^{\delta}\right)
```

where $`\mu_{r,\tau,f}^{\delta}`$ is the logit-scale mean discard
mortality rate and $`\epsilon_{r,y,\tau,f}^{\delta}`$ are annual
deviations. The discard mortality rate is bounded between 0 and 1.

Note that natural mortality is an annual rate in every season (with
seasonal blocks of $`\ln M`$), so annual mortality is
$`\sum_{\tau} \text{Natmort}_{p,r,y,\tau,a,s} \cdot \Delta\tau`$, which
is used for the equilibrium initial age structure.

##### Where in the Season Each Quantity Is Evaluated

| Quantity | $`\text{move\_timing} = 0`$ | $`\text{move\_timing} = 1`$ | $`\text{move\_timing} = 2`$ |
|----|----|----|----|
| Spawners, $`\mathbf{N}^{spawn}`$ | Post-movement location, discounted by $`t^{spawn}`$ mortality | Pre-movement (origin) location, discounted by $`t^{spawn}`$ mortality | Partially redistributed: $`\exp(\mathbf{\Lambda}\,t^{spawn})`$ |
| Catch and discards | Baranov at post-movement location | Baranov at pre-movement location | Season-integrated abundance $`\mathbf{N}^{\int}`$ (spatial Baranov) |
| Fishery index | Post-movement $`\mathbf{N}`$, no discount | Pre-movement $`\mathbf{N}`$, no discount | $`\mathbf{N}^{\int}`$ |
| Survey index | Post-movement $`\mathbf{N}`$, discounted by $`t^{srv}`$ mortality | Pre-movement $`\mathbf{N}`$, discounted by $`t^{srv}`$ mortality | Snapshot $`\exp(\mathbf{\Lambda}\,t^{srv})\mathbf{N}`$ |
| Tag recaptures | Baranov on the tag cohort | Baranov on the tag cohort | Season-integrated tag abundance |

##### Spawning Biomass Timing

Spawning biomass is computed from the population propagated a fraction
$`t^{spawn}`$ into the spawning season:

``` math
\left( \mathbf{N}_{p,y,\tau^{spawn},a,s}^{spawn} \right)^{T} = \begin{cases}
\left( \left( \mathbf{N}_{p,y,\tau^{spawn},a,s} \right)^{T}\mathbf{M}_{p,y,\tau^{spawn},a,s} \right)\text{diag}\left( \exp\left( - t^{spawn}\mathbf{Z}_{p,y,\tau^{spawn},a,s} \right) \right) & \text{move\_timing} = 0 \\[4pt]
\left( \mathbf{N}_{p,y,\tau^{spawn},a,s} \right)^{T}\text{diag}\left( \exp\left( - t^{spawn}\mathbf{Z}_{p,y,\tau^{spawn},a,s} \right) \right) & \text{move\_timing} = 1 \\[4pt]
\left( \mathbf{N}_{p,y,\tau^{spawn},a,s} \right)^{T}\left[ \exp\left( \mathbf{\Lambda}_{p,y,\tau^{spawn},a,s}\,t^{spawn} \right) \right]^{T} & \text{move\_timing} = 2 \\
\end{cases}
```

where the same $`\mathbf{N}^{spawn}`$ is used for $`SSB_{p,r,y}`$, total
biomass, and the unfished $`\text{Dynamic\_SSB0}_{p,r,y}`$ (with
$`\mathbf{Z}`$ replaced by natural mortality).

##### Catch Under Continuous Movement

Under $`\text{move\_timing} = 2`$, catch is taken from the
season-integrated abundance:

``` math
\mathbf{N}_{p,y,\tau,a,s}^{\int} = \left[ \int_{0}^{1}\exp\left( \mathbf{\Lambda}_{p,y,\tau,a,s}\,\upsilon \right)d\upsilon \right]\mathbf{N}_{p,y,\tau,a,s}
```

``` math
C_{p,r,y,\tau,a,s,f} = \text{retFmort}_{p,r,y,\tau,a,s,f} \cdot N_{p,r,y,\tau,a,s}^{\int}
```

``` math
D_{p,r,y,\tau,a,s,f} = \text{discFmort}_{p,r,y,\tau,a,s,f} \cdot N_{p,r,y,\tau,a,s}^{\int}
```

where $`\upsilon`$ is the elapsed fraction of the season. The same
season-integrated abundance is used for the fishery index and tag
recaptures.

#### State-Space Numbers at Age

Setting `NAA_re` to anything other than `"none"` turns on a state-space
treatment of numbers-at-age, where the log numbers-at-age for ages two
and older are estimated and penalized against the deterministic
prediction. With $`\widehat{N}_{p,r,y,k,a,s}`$ as the deterministic
prediction at the start of season $`k`$ of year $`y`$, the process error
is:

``` math
\eta_{p,r,y,k,a,s} = \ln N_{p,r,y,k,a,s} - \ln \widehat{N}_{p,r,y,k,a,s}
```

A state in season one applies to the whole annual step (including ageing
and the plus group), while a state in a later season applies to the
within-year step only. The default (`NAA_re_seasons = "annual"`) only
keeps $`k = 1`$.

The unfished numbers-at-age take the same realized difference,

``` math
N^{0}_{p,r,y,k,a,s} = \widehat{N}^{0}_{p,r,y,k,a,s}\,\exp\left( \eta_{p,r,y,k,a,s} \right)
```

and tagged cohorts are rescaled by the same factor. Note that the state
covers ages two and older from year two onward, so it does not overlap
with recruitment or the initial age structure. The active ages, years
and seasons can be narrowed with `NAA_re_ages`, `NAA_re_years` and
`NAA_re_seasons`.

#### Movement Processes

Movement processes can be parameterized as either an unstructured Markov
process (discrete-time Markov) or as a Continuous-time Markov chain
(CTMC) process. Movement parameterized as an unstructured Markov process
is estimated using a multinomial logit link function, with
$`n_r \times (n_r-1)`$ free parameters per stratum:

``` math
M_{p,r,k,y,\tau,a,s} = \frac{\exp(\omega_{p,r,k,y,\tau,a,s})}{\sum_k\exp(\omega_{p,r,k,y,\tau,a,s})}
```

where the reference region $`k = 1`$ is set as
$`\omega_{p,r,k=1,y,\tau,a,s} = 0`$. Under this parameterization,
movement fractions can be estimated independently for each stratum
$`(p,y,\tau,a,s)`$, or grouped into blocks to reduce the number of
parameters.

Alternatively, movement can be specified as a continuous-time Markov
chain (CTMC) process, which decomposes into diffusive and taxis
components. Diffusive processes represent undirected movement of
individuals, while taxis processes represent directed movement toward
more preferred habitat. This CTMC movement parameterization is governed
by an adjacency matrix ($`A_{r,k}`$), which defines neighboring regions
that can receive individuals within a given time step. Diffusive
processes are given by:

``` math
  \dot{D}_{p,r,k,y,\tau,a,s} =
  \begin{cases} 
  \dfrac{e^{2\theta}}{V_r}, & \text{if } A_{r,k} = 1 \text{ and } r \neq k, \\[0.5em]
  - \sum_{j \neq r} \dot{D}_{p,r,j,y,\tau,a,s}, & \text{if } r = k, \\[0.5em]
  0, & \text{otherwise.}
  \end{cases}
```

where $`\dot{D}_{p,r,k,y,\tau,a,s}`$ represents diffusion, $`\theta`$ is
the log diffusion rate, $`V_r`$ scales the log diffusion rate, such that
smaller regions have higher diffusion rates, and $`j`$ in the second
equation indexes all destinations except the source to ensure that the
rows of the matrix sum to 0, thereby conserving abundance. Taxis
processes (preference) can then be written as:

``` math
\dot{P}_{r,k,y,a,s} =
\begin{cases} 
h_{k,y,a,s} - h_{r,y,a,s}, & \text{if } A_{r,k} = 1 \text{ and } r \neq k, \\[0.5em]
- \sum_{j \neq r} \dot{P}_{r,j,y,a,s}, & \text{if } r = k, \\[0.5em]
0, & \text{otherwise.}
\end{cases}
```

Here, $`\dot{P}_{p,r,k,y,\tau,a,s}`$ represents the taxis (preference)
component of movement. Equation 1 determines local differences in the
habitat preference function, $`\mathbf{h}_{y,a,s}`$, while equation 2
ensures that the rows of the matrix sum to 0, conserving abundance.

Habitat preference can be defined flexibly as a combination of linear
effects and basis splines:

``` math
h_{p,r,y,\tau,a,s} = \sum_{k=1}^{n_k} \beta_{r,k} W_{p,r,k,y,\tau,a,s}
```

where $`\beta_{r,k}`$ are the estimated effects (incorporating linear or
spline effects), and $`W_{p,r,k,y,\tau,a,s}`$ is the design matrix.

Diffusive and taxis processes can then be combined to construct a
generator matrix:

``` math
\dot{Q}_{p,r,k,y,\tau,a,s} = \dot{D}_{p,r,k,y,\tau,a,s} + \dot{P}_{p,r,k,y,\tau,a,s}
```

Here, $`\dot{Q}_{p,r,k,y,\tau,a,s}`$ represents instantaneous movement
rates. The generator matrix $`\dot{\mathbf{Q}}_{p,y,\tau,a,s}`$ is
Metzler, such that all off-diagonal elements satisfy:

``` math
\dot{Q}_{p,y,\tau,a,s} \ge 0 \quad \text{for } r \neq k.
```

Under the sequential timings ($`\text{move\_timing}`$ 0 and 1), the
instantaneous movement matrix is converted to movement fractions using
the matrix exponential:

``` math
\mathbf{M}_{p,y,\tau,a,s} = \exp\Big( \dot{\mathbf{Q}}_{p,y,\tau,a,s} \, \Delta t \Big)
```

where $`\Delta t`$ is the duration of the movement interval. When
`ctmc_scale_by_seasdur = 1` (the default), $`\dot{\mathbf{Q}}`$ is an
annual rate and $`\Delta t = \Delta\tau`$, while under `0`,
$`\Delta t = 1`$ regardless of season duration.

Every matrix exponential is evaluated according to `move_expm_nsub`,
where the default (`0`) is exact and a power of two $`n \ge 1`$ applies
$`n`$ implicit (backward Euler) steps,

``` math
\exp(\mathbf{A}) \;\approx\; \left( \mathbf{I} - \frac{\mathbf{A}}{n} \right)^{-n},
```

which is faster to estimate but biased at small $`n`$ (at $`n = 1`$,
survival is $`1/(1 + Z)`$ rather than $`e^{-Z}`$, and the estimated
diffusion rate was biased high by roughly 12% in simulation testing).
Under $`\text{move\_timing} = 2`$, $`\mathbf{M}`$ is only reported as a
diagnostic, and `ctmc_scale_by_seasdur` is set to `1`.

### Observation Equations

#### Growth and the Size-Age Transition

The size-age transition $`\mathbf{A}_{p,r,y,\tau,s}^{l}`$ converts
numbers-at-age to numbers-at-length (column $`a`$ is the probability
that a fish of age $`a`$ falls in each length bin). It is either
supplied as data or built from growth parameters, in which case each
fleet has its own, evaluated at that fleet’s timing within the year
(survey timing `t_srv`, the spawning time, or mid season for fishery
fleets).

##### Mean length at age

Growth follows a von Bertalanffy curve in Schnute’s parameterization,
anchored by the mean lengths $`L_{1}`$ and $`L_{2}`$ at reference ages
$`A_{1}`$ and $`A_{2}`$, with growth rate $`K`$, and a linear increase
from $`L_{0}`$ (the lower edge of the first length bin) below $`A_{1}`$.
With $`x`$ as the real age:

``` math
\bar{L}_{p,r,s}(x) = \begin{cases}
L_{0} + \dfrac{x}{A_{1}}\left( L_{1,p,r,s} - L_{0} \right) & x < A_{1} \\[2ex]
L_{\infty,p,r,s} + \left( L_{1,p,r,s} - L_{\infty,p,r,s} \right)\exp\left\lbrack - K_{p,r,s}\left( x - A_{1} \right) \right\rbrack & x \geq A_{1}
\end{cases}
```

where the asymptote follows from the two anchors,

``` math
L_{\infty,p,r,s} = L_{1,p,r,s} + \dfrac{L_{2,p,r,s} - L_{1,p,r,s}}{1 - \exp\left\lbrack - K_{p,r,s}\left( A_{2} - A_{1} \right) \right\rbrack}
```

Setting `growth_A2 = "Linf"` treats $`L_{2}`$ as $`L_{\infty}`$, and the
growth parameters can be shared across populations, regions or sexes
(`growth_spec`, with `growth_pop_group` for populations shared in
groups).

By default, the real age $`x`$ is counted from the start of the year.
When populations settle at different times, `growth_settle_time` gives
the time $`t_p^{\text{settle}}`$ within the year that each one starts
growing, and the curve is read at $`x - t_p^{\text{settle}}`$.

Under `growth_model = "richards"`, the same curve is applied to lengths
raised to an estimated power $`\rho`$:

``` math
\bar{L}_{p,r,s}(x)^{\rho} = L_{\infty,p,r,s}^{\rho} + \left( L_{1,p,r,s}^{\rho} - L_{\infty,p,r,s}^{\rho} \right)\exp\left\lbrack - K_{p,r,s}\left( x - A_{1} \right) \right\rbrack
```

with the asymptote on the same powered scale,
$`L_{\infty}^{\rho} = L_{1}^{\rho} + \left( L_{2}^{\rho} - L_{1}^{\rho} \right)/\left( 1 - e^{-K(A_{2} - A_{1})} \right)`$.

##### Spread of length at age

The spread of length-at-age is set by $`CV_{1}`$ and $`CV_{2}`$ (the
values at the two reference ages), interpolated on mean length
(`growth_cv_type = "len"`, the default) or on age (`"age"`):

``` math
c(x) = \begin{cases}
CV_{1} & x < A_{1} \\[1ex]
CV_{1} + \left( CV_{2} - CV_{1} \right)\dfrac{\bar{L}(x) - L_{1}}{L_{2} - L_{1}} & A_{1} \leq x < A_{2}^{cv}, \quad \texttt{cv\_type = "len"} \\[2ex]
CV_{1} + \left( CV_{2} - CV_{1} \right)\dfrac{x - A_{1}}{A_{2}^{cv} - A_{1}} & A_{1} \leq x < A_{2}^{cv}, \quad \texttt{cv\_type = "age"} \\[2ex]
CV_{2} & x \geq A_{2}^{cv}
\end{cases}
```

where $`A_{2}^{cv} = A_{2}`$, or the oldest age when
`growth_A2 = "Linf"`. The standard deviation is then $`c(x)`$ multiplied
by mean length (`growth_sd_type = "cv"`, the default) or $`c(x)`$ itself
(`"sd"`):

``` math
\sigma_{L}(x) = \begin{cases}
c(x)\,\bar{L}(x) & \texttt{sd\_type = "cv"} \\[1ex]
c(x) & \texttt{sd\_type = "sd"}
\end{cases}
```

##### The plus group

Under `growth_plus_group = "mixture"`, the plus group mean length is a
mixture of the ages it contains, assuming a geometric decline in its age
composition (total mortality of 0.2 per year) and a linear increase in
mean length from $`\bar{L}(a_{+})`$ to $`L_{\infty}`$ over another
$`a_{+}`$ years:

``` math
\bar{L}_{+} = \dfrac{\sum_{k = 0}^{a_{+}}e^{- 0.2k}\left\lbrack \bar{L}(a_{+}) + \dfrac{k}{a_{+}}\left( L_{\infty} - \bar{L}(a_{+}) \right) \right\rbrack}{\sum_{k = 0}^{a_{+}}e^{- 0.2k}}
```

Under `growth_plus_group = "curve"`, the plus group is the curve at
$`a_{+}`$.

##### Growth that changes over time

Growth can vary over time in two ways, which can be used together.
First, any growth parameter can have a deviation series
(`growth_tv_model`), so the parameter in year $`y`$ is

``` math
P_{y} = \begin{cases}
P\exp(\delta_{y}) & \texttt{growth\_tv\_link = "log"} \\[1ex]
P^{lo} + \left( P^{hi} - P^{lo} \right)\,\mathrm{logit}^{-1}\left\lbrack \mathrm{logit}\!\left( \dfrac{P - P^{lo}}{P^{hi} - P^{lo}} \right) + \delta_{y} \right\rbrack & \texttt{"logit"}
\end{cases}
```

where the logit link keeps a parameter within
$`\left( P^{lo}, P^{hi} \right)`$. Under `growth_tv_type = "curve"`,
each year’s sizes are read off that year’s curve, while under
`"cohort"`, size-at-age is projected forward so each cohort keeps the
history of the conditions it experienced. With $`g_{y}`$ as the growth
increment over one year under year $`y`$’s parameters,

``` math
g_{y}(L) = \left\lbrack L_{\infty,y}^{\rho_{y}} + \left( L^{\rho_{y}} - L_{\infty,y}^{\rho_{y}} \right)e^{- K_{y}} \right\rbrack^{1/\rho_{y}}
```

the start-of-year mean length advances as

``` math
\bar{L}_{y+1,a} = \begin{cases}
L_{0} + \dfrac{a}{A_{1}}\left( L_{1,\,y+1-a} - L_{0} \right) & a < A_{1} \quad \text{(the cohort's own birth-year } L_{1}) \\[2ex]
\bar{L}_{y+1}(a) & a = a^{\ast} \quad \text{(the first age past } A_{1}, \text{ read off the year's curve)} \\[2ex]
g_{y}\left( \bar{L}_{y,a-1} \right) & a^{\ast} < a < a_{+} \\[2ex]
\dfrac{\left( N_{y,a_{+}-1} + 0.01 \right)g_{y}\left( \bar{L}_{y,a_{+}-1} \right) + \left( N_{y,a_{+}} + 0.01 \right)g_{y}\left( \bar{L}_{y,a_{+}} \right)}{N_{y,a_{+}-1} + N_{y,a_{+}} + 0.02} & a = a_{+}
\end{cases}
```

Here, ages still in the linear phase take the length at $`A_{1}`$ from
their birth year’s parameters, and the plus group blends the cohort
entering it and the fish already there by their numbers. The coefficient
of variation at age is kept at the first year’s values.

Second, deviations can be applied to mean length-at-age directly,
indexed by year and age (`growth_semipar`),

``` math
\bar{L}_{y,a}^{\ast} = \bar{L}_{y,a}\exp\left( \varepsilon_{y,a} \right)
```

after the curve and any cohort projection (see Growth Deviations).

##### Binning length at age

The size-age transition is the normal distribution of length-at-age
(with mean $`\bar{L}(a)`$ and standard deviation $`\sigma_{L}(a)`$)
integrated over each length bin. With $`\ell_{l}`$ as the lower edge of
bin $`l`$, each edge is first standardized,

``` math
z_{l,a} = \dfrac{\ell_{l} - \bar{L}(a)}{\sigma_{L}(a)}
```

and each bin takes the probability between its edges ($`\Phi`$ is the
standard normal distribution function), with the two tails added to the
end bins:

``` math
A_{l,a} = \begin{cases}
\Phi(z_{2,a}) & l = 1 \\[1ex]
\Phi(z_{l+1,a}) - \Phi(z_{l,a}) & 1 < l < n_{l} \\[1ex]
1 - \Phi(z_{n_{l},a}) & l = n_{l}
\end{cases}
```

Under `growth_dist = "lognormal"`, the same differences are taken on the
log scale, about a median-corrected mean such that
$`E[L] = \bar{L}(a)`$:

``` math
z_{l,a} = \dfrac{\log \ell_{l} - \left( \log \bar{L}(a) - \sigma_{L}^{2}(a)/2 \right)}{\sigma_{L}(a)}
```

where $`\sigma_{L}(a)`$ is on the log scale (paired with
`growth_sd_type = "sd"`).

##### Weight at age

When `waa_model = "wt_len"`, weight-at-age is computed from the size-age
transition and the weight at the bin midpoints $`\tilde{\ell}_{l}`$,
with $`W = \alpha L^{\beta}`$:

``` math
W_{p,r,y,\tau,a,s} = \sum_{l}A_{p,r,y,\tau,l,a,s}\,\alpha_{p,r,s}\,\tilde{\ell}_{l}^{\beta_{p,r,s}}
```

#### Fishery Observation Model

The fishery observation model describes the expected retained
catch-at-age, retained catch-at-length, discarded catch-at-age,
discarded catch-at-length, catch and discard (in units of biomass or
abundance), and fishery indices.

Expected retained catch-at-age ($`C_{p,r,y,\tau,a,s,f}^{a}`$) for a
given fishery fleet is calculated using Baranov’s catch equation applied
to the retained fishing mortality:

``` math
\begin{matrix}
C_{p,r,y,\tau,a,s,f}^{a} = \dfrac{\text{retFmort}_{p,r,y,\tau,a,s,f}}{Z_{p,r,y,\tau,a,s}}N_{p,r,y,\tau,a,s}\left\lbrack 1 - \exp\left( - Z_{p,r,y,\tau,a,s} \right) \right\rbrack \\
\end{matrix}
```

Expected dead discarded catch-at-age ($`D_{p,r,y,\tau,a,s,f}^{a}`$) is
similarly:

``` math
\begin{matrix}
D_{p,r,y,\tau,a,s,f}^{a} = \dfrac{\text{discFmort}_{p,r,y,\tau,a,s,f}}{Z_{p,r,y,\tau,a,s}}N_{p,r,y,\tau,a,s}\left\lbrack 1 - \exp\left( - Z_{p,r,y,\tau,a,s} \right) \right\rbrack \\
\end{matrix}
```

To track length-based dynamics, retained catch-at-length
($`C_{p,r,y,\tau,l,s,f}^{l}`$) and discarded catch-at-length
($`D_{p,r,y,\tau,l,s,f}^{l}`$) are derived using:

``` math
\begin{matrix}
C_{p,r,y,\tau,l,s,f}^{l} = \mathbf{A}_{p,r,y,\tau,s}^{l}{\mathbf{C}^{\mathbf{a}}}_{p,r,y,\tau,s,f} \\
D_{p,r,y,\tau,l,s,f}^{l} = \mathbf{A}_{p,r,y,\tau,s}^{l}{\mathbf{D}^{\mathbf{a}}}_{p,r,y,\tau,s,f} \\
\end{matrix}
```

where $`\mathbf{A}_{p,r,y,\tau,s}^{l}`$ is the size-age transition
matrix. When conditional age-at-length data are fit, the joint
catch-at-length-and-age are also computed:

``` math
\begin{matrix}
C_{p,r,y,\tau,l,a,s,f}^{la} = A_{p,r,y,\tau,l,a,s}\,C_{p,r,y,\tau,a,s,f}^{a} \\
D_{p,r,y,\tau,l,a,s,f}^{la} = A_{p,r,y,\tau,l,a,s}\,D_{p,r,y,\tau,a,s,f}^{a} \\
\end{matrix}
```

###### Selecting at length rather than at age

By default (`FishLenComps_sel = "age"` and `SrvLenComps_sel = "age"`),
selectivity is applied at age as its average over the lengths within an
age, $`s_{a} = \sum_{l}A_{l,a}\,s_{l}`$. Under `"length"`,
numbers-at-age are spread over the transition first and then selected by
length,

``` math
C_{p,r,y,\tau,l,s,f}^{l} = s_{r,y,l,s,f}\sum_{a}^{a_{+}}A_{p,r,y,\tau,l,a,s}\,N_{p,r,y,\tau,a,s}\left( 1 - e^{- Z_{p,r,y,\tau,a,s}} \right)\frac{F_{r,y,\tau,f}}{Z_{p,r,y,\tau,a,s}}
```

which is generally preferred for length-based selectivity informed by
length compositions.

Retention at length (`ret_selex_type = "length"`) is also applied at
age. Since the fish a length-based fleet takes of an age are not the
average fish of that age, retention at age is averaged over the fish
taken,

``` math
\text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Ret}} = \dfrac{\sum_{l}A_{p,r,y,\tau,l,a,s}\,s_{r,y,l,s,f}\,\text{ret}_{r,y,l,s,f}}{\sum_{l}A_{p,r,y,\tau,l,a,s}\,s_{r,y,l,s,f}}
```

where $`s_{r,y,l,s,f}`$ is selectivity at length and
$`\text{ret}_{r,y,l,s,f}`$ is retention at length. For example, suppose
1 in 10 fish of an age are long, and a fleet takes only long fish and
keeps all of them. Selectivity at age is 0.1 and retention at age is 1,
so 1 in 10 fish are landed and none are discarded. Under selectivity at
age, retention at age is the average over every fish of the age,
$`\sum_{l}A_{p,r,y,\tau,l,a,s}\,\text{ret}_{r,y,l,s,f}`$.

Expected retained catch ($`\text{Catch}_{r,y,\tau,f}`$) is computed by
summing over populations and then either as abundance:

``` math
\begin{matrix}
\text{Catch}_{r,y,\tau,f} = \sum_{p}^{n_p}\sum_{a}^{a_{+}}{\sum_{s}^{n_{s}}C_{p,r,y,\tau,a,s,f}^{a}} \\
\end{matrix}
```

or as biomass:

``` math
\begin{matrix}
\text{Catch}_{r,y,\tau,f} = \sum_{p}^{n_p}\sum_{a}^{a_{+}}{\sum_{s}^{n_{s}}C_{p,r,y,\tau,a,s,f}^{a}}W_{p,r,y,\tau,a,s,f}^{fish} \\
\end{matrix}
```

With `fish_waa_selected = 1` (`srv_waa_selected` for a survey biomass
index), the fishery weight-at-age $`W^{fish}`$ is the mean weight of the
fish caught at each age (rather than the population mean weight-at-age),

``` math
W_{p,r,y,\tau,a,s,f}^{fish} = \dfrac{\sum_{l}A_{p,r,y,\tau,l,a,s}\,s_{r,y,l,s,f}\,w_{l}}{\sum_{l}A_{p,r,y,\tau,l,a,s}\,s_{r,y,l,s,f}}
```

where $`w_{l}`$ is the weight at the bin midpoint from `wt_len_pars`.
When retention is also by length, the fish landed and the fish discarded
at an age have their own weights,

``` math
W_{p,r,y,\tau,a,s,f}^{fish} = \dfrac{\sum_{l}A_{p,r,y,\tau,l,a,s}\,s_{r,y,l,s,f}\,\text{ret}_{r,y,l,s,f}\,w_{l}}{\sum_{l}A_{p,r,y,\tau,l,a,s}\,s_{r,y,l,s,f}\,\text{ret}_{r,y,l,s,f}}
```

``` math
W_{p,r,y,\tau,a,s,f}^{disc} = \dfrac{\sum_{l}A_{p,r,y,\tau,l,a,s}\,s_{r,y,l,s,f}\left(1 - \text{ret}_{r,y,l,s,f}\right)w_{l}}{\sum_{l}A_{p,r,y,\tau,l,a,s}\,s_{r,y,l,s,f}\left(1 - \text{ret}_{r,y,l,s,f}\right)}
```

where $`W^{fish}`$ is the mean weight of the fish landed and
$`W^{disc}`$ is the mean weight of the fish discarded. In every other
case, $`W^{disc} = W^{fish}`$.

Population-specific predicted retained catch
($`\text{Catch}_{p,r,y,\tau,f}`$) retains the population index and is
not summed across $`p`$:

``` math
\begin{matrix}
\text{Catch}_{p,r,y,\tau,f} = \sum_{a}^{a_{+}}{\sum_{s}^{n_{s}}C_{p,r,y,\tau,a,s,f}^{a}}W_{p,r,y,\tau,a,s,f}^{fish} \\
\end{matrix}
```

Expected total discards ($`\text{Discard}_{r,y,\tau,f}`$) are computed
from the dead discarded catch-at-age scaled back by the discard
mortality rate to yield total discarded individuals (dead and released
alive):

``` math
\begin{matrix}
\text{Discard}_{r,y,\tau,f} = \sum_{p}^{n_p}\sum_{a}^{a_{+}}{\sum_{s}^{n_{s}}\frac{D_{p,r,y,\tau,a,s,f}^{a}}{\delta_{r,y,\tau,f}}} \quad \text{(abundance)} \\
\end{matrix}
```

``` math
\begin{matrix}
\text{Discard}_{r,y,\tau,f} = \sum_{p}^{n_p}\sum_{a}^{a_{+}}{\sum_{s}^{n_{s}}\frac{D_{p,r,y,\tau,a,s,f}^{a}}{\delta_{r,y,\tau,f}}}W_{p,r,y,\tau,a,s,f}^{disc} \quad \text{(biomass)} \\
\end{matrix}
```

Discards can also be expressed as a fraction of total catch (abundance
or biomass). In this case, the discards and the total catch are each
summed over populations (and over seasons for an annual total) before
the ratio is taken:

``` math
\begin{matrix}
\text{Discard}_{r,y,f} = \dfrac{\sum_{p}\sum_{\tau}\sum_{a}\sum_{s} D_{p,r,y,\tau,a,s,f}^{a} / \delta_{r,y,\tau,f}}{\sum_{p}\sum_{\tau}\sum_{a}\sum_{s}\left( C_{p,r,y,\tau,a,s,f}^{a} + D_{p,r,y,\tau,a,s,f}^{a} / \delta_{r,y,\tau,f} \right)} \quad \text{(abundance fraction)} \\
\end{matrix}
```

with $`C^{a}`$ weighted by $`W_{p,r,y,\tau,a,s,f}^{fish}`$ and $`D^{a}`$
by $`W_{p,r,y,\tau,a,s,f}^{disc}`$ for a biomass fraction.
Population-specific discards follow the same structure without summing
across $`p`$.

Expected fishery indices ($`\text{FshIdx}_{p,r,y,\tau,f}`$) are computed
from the mean numbers available over the season:

``` math
\bar{N}_{p,r,y,\tau,a,s} = N_{p,r,y,\tau,a,s}\frac{1 - \exp\left( - Z_{p,r,y,\tau,a,s} \right)}{Z_{p,r,y,\tau,a,s}}
```

(the season-integrated abundance $`N^{\int}_{p,r,y,\tau,a,s}`$ under
$`\text{move\_timing} = 2`$), using the product of total fishery and
retention selectivity:

``` math
\begin{matrix}
\text{FshIdx}_{p,r,y,\tau,f} = q_{r,y,f}^{\text{Fsh}}\sum_{a}^{a_{+}}{\sum_{s}^{n_{s}}\bar{N}_{p,r,y,\tau,a,s}}\text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Fsh}}\text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Ret}} \quad \text{(abundance)} \\
\text{FshIdx}_{p,r,y,\tau,f} = q_{r,y,f}^{\text{Fsh}}\sum_{a}^{a_{+}}{\sum_{s}^{n_{s}}\bar{N}_{p,r,y,\tau,a,s}}\text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Fsh}}\text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Ret}}W_{p,r,y,\tau,a,s,f}^{fish} \quad \text{(biomass)} \\
\end{matrix}
```

where $`q_{r,y,f}^{\text{Fsh}}`$ is the catchability coefficient for a
given fishery fleet. The ages in the index can be restricted for each
fleet with `fish_idx_ages`.

The observed region-aggregated fishery index is compared to the sum of
predicted indices across populations:
$`\sum_p \text{FshIdx}_{p,r,y,\tau,f}`$. Population-specific fishery
indices are compared directly to $`\text{FshIdx}_{p,r,y,\tau,f}`$
without summation.

A fishery index reported once a year (`FishIdx_seas_Type = "aggSeas"`)
is each season’s index weighted by that season’s fully selected fishing
mortality:

``` math
\text{FshIdx}_{p,r,y,f} = \frac{\sum_{\tau}F_{r,y,\tau,f}\,\text{FshIdx}_{p,r,y,\tau,f}}{\sum_{\tau}F_{r,y,\tau,f}}
```

#### Survey Observation Model

Likewise, the survey observation model describes the expected survey
catch-at-age, survey catch-at-length, and survey indices. Expected
survey catch-at-age ($`I_{p,r,y,\tau,a,s,sf}^{a}`$) is calculated as
follows:

``` math
\begin{matrix}
I_{p,r,y,\tau,a,s,sf}^{a} = N_{p,r,y,\tau,a,s}\exp\left( - Z_{p,r,y,\tau,a,s} \cdot t_{r,\tau,sf}^{srv} \right)\text{Sel}_{p,r,y,\tau,a,s,sf}^{\text{Srv}} \\
\end{matrix}
```

where subscript $`sf`$ denotes a given survey fleet,
$`t_{r,\tau,sf}^{srv}`$ is the survey timing as a fraction of the
season, and $`\text{Sel}_{p,r,y,\tau,a,s,sf}^{\text{Srv}}`$ is the
survey selectivity-at-age pattern.

Under $`\text{move\_timing} = 2`$, the survey observes the population
propagated a fraction $`t^{srv}`$ into the season:

``` math
\begin{matrix}
I_{p,r,y,\tau,a,s,sf}^{a} = \left\lbrack \exp\left( \mathbf{\Lambda}_{p,y,\tau,a,s}\,t_{r,\tau,sf}^{srv} \right)\mathbf{N}_{p,y,\tau,a,s} \right\rbrack_{r}\text{Sel}_{p,r,y,\tau,a,s,sf}^{\text{Srv}} \\
\end{matrix}
```

where the subscript $`r`$ outside the bracket denotes that region’s
survey time.

Expected survey catch-at-length ($`I_{p,r,y,\tau,l,s,sf}^{l}`$) is given
by:

``` math
\begin{matrix}
I_{p,r,y,\tau,l,s,sf}^{l} = \mathbf{A}_{p,r,y,\tau,s}^{l}{\mathbf{I}^{\mathbf{a}}}_{p,r,y,\tau,s,sf} \\
\end{matrix}
```

and, when conditional age-at-length data are fit,
$`I_{p,r,y,\tau,l,a,s,sf}^{la} = A_{p,r,y,\tau,l,a,s}\,I_{p,r,y,\tau,a,s,sf}^{a}`$.

Survey indices ($`\text{SrvIdx}_{p,r,y,\tau,sf}`$) can be computed as
either abundance-based or biomass-based. Abundance-based survey indices
are calculated as:

``` math
\begin{matrix}
\text{SrvIdx}_{p,r,y,\tau,sf} = q_{r,y,sf}^{\text{Srv}}\sum_{a}^{a_{+}}{\sum_{s}^{n_{s}}I_{p,r,y,\tau,a,s,sf}^{a}} \\
\end{matrix}
```

while biomass-based indices are computed as:

``` math
\begin{matrix}
\text{SrvIdx}_{p,r,y,\tau,sf} = q_{r,y,sf}^{\text{Srv}}\sum_{a}^{a_{+}}{\sum_{s}^{n_{s}}I_{p,r,y,\tau,a,s,sf}^{a}}W_{p,r,y,\tau,a,s,sf}^{srv} \\
\end{matrix}
```

Here, $`W_{p,r,y,\tau,a,s,sf}^{srv}`$ is the weight-at-age for a given
survey, $`q_{r,y,sf}^{\text{Srv}}`$ represents the survey catchability
coefficient. The observed region-aggregated survey index is compared to
the sum of predicted indices across populations:
$`\sum_p \text{SrvIdx}_{p,r,y,\tau,sf}`$. Population-specific survey
indices are compared directly to $`\text{SrvIdx}_{p,r,y,\tau,sf}`$
without summation.

The ages in the survey index can be restricted for each fleet with
`srv_idx_ages`.

Survey catchability is by default an estimated parameter,
$`q_{r,y,sf}^{\text{Srv}} = \exp\left(\ln q_{r,\hat{b}(y),sf}\right)`$
with time blocks $`\hat{b}(y)`$. Alternatively, catchability can be
solved analytically (`srv_q_type`) for each region, fleet and block,
either as the ratio of mean observed to mean predicted index
(`"arith"`):

``` math
\hat{q}_{r,sf} = \frac{\overline{\text{ObsSrvIdx}_{r,\cdot,sf}}}{\overline{\text{SrvIdx}_{r,\cdot,sf}^{(q=1)}}}
```

or as the exponentiated mean log-ratio (`"geo"`):

``` math
\hat{q}_{r,sf} = \exp\left( \overline{\log\left(\text{ObsSrvIdx}_{r,\cdot,sf}\right) - \log\left(\text{SrvIdx}_{r,\cdot,sf}^{(q=1)}\right)} \right)
```

where $`\text{SrvIdx}^{(q=1)}`$ is the predicted index at $`q = 1`$. A
block with no observations takes the value solved over all years, and
analytic catchability cannot have deviations or priors.

Estimated catchability can vary annually about its block value
(`srv_q_model`, `fish_q_model`):

``` math
q_{r,y,sf}^{\text{Srv}} = \exp\left(\ln q_{r,\hat{b}(y),sf} + \epsilon_{r,y,sf}^{q}\right)
```

where $`\epsilon_{r,y,sf}^{q}`$ is a log-scale deviation (fishery
catchability takes the same form), following one of three process errors
with standard deviation $`\sigma_{r,sf}^{q}`$:

``` math
\epsilon_{r,y,sf}^{q} \sim \begin{cases}
\text{Normal}\left(0, \sigma_{r,sf}^{q}\right) & \text{independent} \\
\text{Normal}\left(\epsilon_{r,y-1,sf}^{q}, \sigma_{r,sf}^{q}\right) & \text{random walk} \\
\text{Normal}\left(\rho_{r,sf}\,\epsilon_{r,y-1,sf}^{q}, \sigma_{r,sf}^{q}\right) & \text{first-order autoregressive}
\end{cases}
```

where $`\rho_{r,sf} \in (-1, 1)`$ is the autoregressive correlation. The
first year of a random walk has its own standard deviation (defaulting
to $`\sigma_{r,sf}^{q}`$), and the first year of an autoregressive
series takes its stationary standard deviation.

Environmental effects on catchability can be included through the
dynamic structural equation model (`srv_q_model = "dsem"`), where, with
a standard deviation of zero, the deviation is a deterministic function
of its covariates:

``` math
\epsilon_{r,y,sf}^{q} = \sum_{k} \beta_{k}\left(x_{y - l_{k},k} - \bar{x}_{k}\right)
```

where $`x_{y,k}`$ is covariate $`k`$ in year $`y`$, $`\bar{x}_{k}`$ its
mean, $`\beta_{k}`$ the path coefficient and $`l_{k}`$ the lag in years.

#### Tagging Observation Model

The tagging observation model tracks tag cohorts
($`T_{p,r,y,\tau,a,s}^{k}`$) by the combination of release region,
release year, and release season ($`k`$) and follows a Brownie tag
attrition framework. Tag cohorts are tracked for a pre-defined maximum
duration (maximum tag liberty; $`n_{L}`$), after which calculations for
the tag cohort are no longer computed. Tag dynamics incorporate both
population ($`p`$) and season ($`\tau`$) dimensions, and tag reporting
rates are fleet-specific ($`\beta_{r,y,f}`$). In general, the process
dynamics for the tagged cohort mimic those specified for the overall
population. Immediately following release, tag cohorts are decremented
by an initial tag-induced mortality rate:

``` math
T_{p,r,y,\tau,a,s}^{k} = T_{p,r,y,\tau,a,s}^{k}\exp( - \eta^{\text{mort}})
```

where $`\eta^{\text{mort}}`$ is the initial tag-induced mortality rate.

Tag cohorts are then projected with the same seasonal transition as the
population, but with the tag-specific total mortality
$`\mathbf{Z}^{\text{Tag}}`$ over the fraction of the season the cohort
is at liberty:

``` math
\mathbf{\Phi}_{p,y,\tau,a,s}^{\text{Tag}} = \begin{cases}
\mathbf{M}_{p,y,\tau,a,s}\,\text{diag}\left( \exp\left( -\mathbf{Z}^{\text{Tag}}_{p,y,\tau,a,s} \right) \right) & \text{move\_timing} = 0 \\[4pt]
\text{diag}\left( \exp\left( -\mathbf{Z}^{\text{Tag}}_{p,y,\tau,a,s} \right) \right)\mathbf{M}_{p,y,\tau,a,s} & \text{move\_timing} = 1 \\[4pt]
\left[ \exp\left( \dot{\mathbf{Q}}_{p,y,\tau,a,s}^{T}\,\Delta\tau\,\omega^{k}_{\tau} - \text{diag}\left( \mathbf{Z}^{\text{Tag}}_{p,y,\tau,a,s} \right) \right) \right]^{T} & \text{move\_timing} = 2 \\
\end{cases}
```

For seasons within a year ($`\tau < n_\tau`$):

``` math
\left( \mathbf{T}_{p,y,\tau + 1,a,s}^{k} \right)^{T} = \left( \mathbf{T}_{p,y,\tau,a,s}^{k} \right)^{T}\mathbf{\Phi}_{p,y,\tau,a,s}^{\text{Tag}}
```

and at the end of the final season ($`\tau = n_\tau`$), individuals
advance in age with accumulation in the plus group:

``` math
\left( \mathbf{T}_{p,y + 1,1,a + 1,s}^{k} \right)^{T} = \left( \mathbf{T}_{p,y,n_\tau,a,s}^{k} \right)^{T}\mathbf{\Phi}_{p,y,n_\tau,a,s}^{\text{Tag}},\quad\text{for }1 \leq a < a_{+}
```

``` math
\left( \mathbf{T}_{p,y + 1,1,a_{+},s}^{k} \right)^{T} = \left( \mathbf{T}_{p,y+1,1,a_{+},s}^{k} \right)^{T} + \left( \mathbf{T}_{p,y,n_\tau,a_{+},s}^{k} \right)^{T}\mathbf{\Phi}_{p,y,n_\tau,a_{+},s}^{\text{Tag}}
```

Under the sequential timings, a cohort released partway through its
release season does not move in that season, while under continuous
movement, the generator is scaled by the same at-liberty fraction as
mortality.

Total mortality for the tagged cohort
($`Z_{p,r,y,\tau,a,s}^{\text{Tag}}`$) is specified as:

``` math
Z_{p,r,y,\tau,a,s}^{\text{Tag}} = \omega^{k}_{\tau} \left( \kappa \cdot \Delta\tau + \text{NatMort}_{p,r,y,\tau,a,s} \cdot \Delta\tau + \sum_{f \in \mathcal{F}^{\text{Tag}}} \left[\text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Fsh}} \cdot \text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Ret}} \cdot \text{Fmort}_{r,y,\tau,f} + \text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Fsh}} \cdot \left(1 - \text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Ret}}\right) \cdot \delta_{r,y,\tau,f} \cdot \text{Fmort}_{r,y,\tau,f}\right] \right)
```

where $`\omega^{k}_{\tau}`$ is the fraction of season $`\tau`$ that
cohort $`k`$ is at liberty:

``` math
\omega^{k}_{\tau} = \begin{cases} t^{\text{tag}}_{k} & \text{release season of the release year} \\ 1 & \text{otherwise} \end{cases}
```

Here $`\kappa`$ is a parameter describing chronic tag loss (i.e., annual
tag shedding) and $`\mathcal{F}^{\text{Tag}}`$ denotes the subset of
fishing fleets that contribute tagging data. The summation over
$`\mathcal{F}^{\text{Tag}}`$ rather than all fleets is intentional:
restricting the tag mortality calculation to fleets with tagging data
prevents non-tagging fleets from unintentionally influencing tag-based
parameter estimates (e.g., selectivity, reporting rates).

Similar to computations for retained catch-at-age, tag recaptures are
calculated using a modified version of Baranov’s catch equation, with
fleet-specific tag reporting rates applied to the retained component:

``` math
\text{Recap}_{p,r,y,\tau,a,s,f}^{k} = \beta_{r,y,f}\dfrac{\text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Fsh}} \cdot \text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Ret}} \cdot \text{Fmort}_{r,y,\tau,f}}{Z_{p,r,y,\tau,a,s}^{\text{Tag}}}T_{p,r,y,\tau,a,s}^{k}\left\lbrack 1 - \exp\left( - Z_{p,r,y,\tau,a,s}^{\text{Tag}} \right) \right\rbrack
```

Under $`\text{move\_timing} = 2`$, recaptures use the season-integrated
tag abundance:

``` math
\mathbf{T}_{p,y,\tau,a,s}^{k,\int} = \left\lbrack \int_{0}^{1}\exp\left( \mathbf{\Lambda}^{\text{Tag}}_{p,y,\tau,a,s}\upsilon \right)d\upsilon \right\rbrack\mathbf{T}_{p,y,\tau,a,s}^{k},\qquad
\mathbf{\Lambda}^{\text{Tag}}_{p,y,\tau,a,s} = \dot{\mathbf{Q}}_{p,y,\tau,a,s}^{T}\Delta\tau\,\omega^{k}_{\tau} - \text{diag}\left( \mathbf{Z}^{\text{Tag}}_{p,y,\tau,a,s} \right)
```

``` math
\text{Recap}_{p,r,y,\tau,a,s,f}^{k} = \beta_{r,y,f} \cdot \text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Fsh}} \cdot \text{Sel}_{p,r,y,\tau,a,s,f}^{\text{Ret}} \cdot \text{Fmort}_{r,y,\tau,f} \cdot T_{p,r,y,\tau,a,s}^{k,\int}
```

Here $`\beta_{r,y,f}`$ represents a fleet-specific tag reporting rate
parameter that can vary across space, time, and fleet, which is
estimated in logit space such that it is constrained between $`[0,1]`$.
Recaptures are computed only for fleets in $`\mathcal{F}^{\text{Tag}}`$.

### Fishery and Survey Selectivity

In the following descriptions of selectivity, we omit subscripts for
sexes and fleets for brevity, although note that the equations remain
specific to those model partitions. Several approaches are available for
parameterizing fishery and survey selectivity. Selectivity can be
defined as either age- or length-based. Selectivity parameters are
estimated by region ($`r`$), year ($`y`$), sex ($`s`$), and fleet, and
are explicitly invariant across populations ($`p`$) and seasons
($`\tau`$).

For age-based selectivity, an age vector is applied directly with a
chosen functional form, and the resulting selectivity-at-age
($`\text{Sel}_{p,r,y,\tau,a,s,f}`$) is likewise invariant across
populations and seasons. For length-based selectivity, a length vector
is used to compute selectivity-at-length ($`\text{Sel}^l_{r,y,s,f}`$),
which is then converted to selectivity-at-age via a dot product with the
size-age transition matrix:

``` math
\mathbf{Sel}^{a}_{p,r,y,\tau,s,f} = \left( \mathbf{A}_{p,r,y,\tau,s}^{l} \right)^{T} \mathbf{Sel}^{l}_{r,y,s,f}
```

Because the size-age transition matrix $`\mathbf{A}_{p,r,y,\tau,s}^{l}`$
varies across populations and seasons, the derived selectivity-at-age
inherits population and season specificity upon conversion, even though
the underlying selectivity-at-length parameters remain shared across
these dimensions. Given the age-based nature of the model,
selectivity-at-age is utilized for all subsequent calculations. In the
following we use the subscript $`b`$ to denote a generalized bin number.

Two forms of logistic selectivity can be specified. The first form is
defined as:

``` math
\begin{matrix}
{Sel}_{b} = \frac{1}{1 + \exp\left\lbrack - k\left( b - b^{50} \right) \right\rbrack} \\
\end{matrix}
```

where $`k`$ determines the slope/steepness of the logistic curve and
$`b^{50}`$ is the bin-at-50% selection. Parameters are supplied in the
order $`\left( b^{50},k \right)`$, and all selectivity parameters are
estimated on the log scale. The second form can be expressed as:

``` math
\begin{matrix}
{Sel}_{b} = \frac{1}{1 + 19^{\left( \frac{b^{50} - b}{b^{95}} \right)}} \\
\end{matrix}
```

Here, $`b^{50}`$ is also the bin-at-50% selection and $`b^{95}`$ is the
bin-at-95% selection. Beyond the specification of flat-topped
selectivity, `SPoRC` also allows for dome-shaped selectivity. In
particular, a reparametrized gamma function can be specified:

``` math
\begin{matrix}
p = 0.5\left\lbrack \sqrt{\left( b^{\max} \right)^{2} + 4\gamma^{2}} - b^{\max} \right\rbrack \\
\end{matrix}
```

``` math
{Sel}_{b} = \left( \frac{b}{b^{\max}} \right)^{\frac{b^{\max}}{p}}\exp\left( \frac{b^{\max} - b}{p} \right)
```

In this parameterization, $`p`$ is a derived power parameter, $`\gamma`$
is the shape parameter that describes the steepness of the descending
limb, and $`b^{\max}`$ describes the bin-at-maximum selection.
Dome-shaped selectivity can also be expressed as a power function:

``` math
\begin{matrix}
{Sel}_{b} = \frac{1}{b^{\phi}} \\
\end{matrix}
```

with $`\phi`$ being a power parameter that determines the descending
limb of the curve (larger values are steeper). The last dome-shaped
selectivity form that can be specified includes a 6 parameter (denoted
as $`{\widehat{p}}_{1}`$ through $`{\widehat{p}}_{6}`$) double normal
functional form with the following transformations applied:

``` math
p_{1} = \ {\widehat{p}}_{1}
```

``` math
p_{2} = \ p_{1} + w + \frac{0.99 \cdot max(b) - p_{1} - w}{1 + exp( - {\widehat{p}}_{2})}
```

``` math
p_{3} = \exp\left( {\widehat{p}}_{3} \right),\ \ p_{4} = \exp\left( {\widehat{p}}_{4} \right)
```

``` math
p_{5} = \frac{1}{1 + \exp\left( - {\widehat{p}}_{5} \right)},\ \ p_{6} = \frac{1}{1 + \exp\left( - {\widehat{p}}_{6} \right)}
```

where $`p_{1}`$ is the bin at which the plateau begins, $`p_{2}`$ the
bin at which the plateau ends, $`w`$ the bin width, $`p_{3}`$ and
$`p_{4}`$ control the ascending and descending widths, $`p_{5}`$ and
$`p_{6}`$ are the selectivity at the first and last bins, and $`A`$ is
the plateau height (one unless a sex has an apical offset). The curve is
then built from

``` math
\begin{matrix}
{asc}_{b} = \exp\left( - \frac{\left( b - p_{1} \right)^{2}}{p_{3}} \right),\ \ {asc}_{min} = \exp\left( - \frac{\left( min(b) - p_{1} \right)^{2}}{p_{3}} \right) \\
{ascscaled}_{b} = p_{5} + \left( A - p_{5} \right) \cdot \frac{{asc}_{b} - {asc}_{min}}{1 - {asc}_{min}} \\
{desc}_{b} = \exp\left( - \frac{\left( b - p_{2} \right)^{2}}{p_{4}} \right),\ \ {desc}_{min} = \exp\left( - \frac{\left( max(b) - p_{2} \right)^{2}}{p_{4}} \right) \\
{descscaled}_{b} = A + \left( p_{6} - A \right) \cdot \frac{{desc}_{b} - 1}{{desc}_{min} - 1} \\
join1_{b} = \frac{1}{1 + \exp\left( - 20 \cdot \frac{b - p_{1}}{1 + \left| b - p_{1} \right|} \right)} \\
join2_{b} = \frac{1}{1 + \exp\left( - 20 \cdot \frac{b - p_{2}}{1 + \left| b - p_{2} \right|} \right)} \\
\end{matrix}
```

and are joined together as:

``` math
\begin{matrix}
{Sel}_{b} = {ascscaled}_{b} \cdot \left( 1 - join1_{b} \right) + join1_{b} \cdot \left\lbrack A \cdot \left( 1 - join2_{b} \right) + {descscaled}_{b} \cdot join2_{b} \right\rbrack \\
\end{matrix}
```

The double normal functional form is incredibly flexible and is able to
reduce to both flat-topped and dome-shaped selectivity forms, depending
on the values of the parameters.

Non-parametric selectivity can also be specified, where bin-specific
logit-scale parameters are transformed via the logistic function:

``` math
\begin{matrix}
{Sel}_{b} = \text{logistic}\left( \eta_{b} \right)
\end{matrix}
```

where $`\eta_{b}`$ is a freely estimated logit-scale selectivity
parameter for each bin.

A second non-parametric form (`"nonparlog"`) has the free parameters on
the log scale and standardizes within each year so selectivity averages
to one over a set of bins $`\mathcal{B}`$:

``` math
\begin{matrix}
{Sel}_{y,b} = \frac{\exp\left( \eta_{y,b} \right)}{\frac{1}{\left| \mathcal{B} \right|}\sum_{b' \in \mathcal{B}}^{}{\exp\left( \eta_{y,b'} \right)}}
\end{matrix}
```

The standardization bins $`\mathcal{B}`$ are given per fleet
(`fish_sel_norm_bins` and `srv_sel_norm_bins`) and are every bin by
default. Note that the level of $`\eta`$ is not identified (it is
absorbed by catchability or fishing mortality), so this form is
generally paired with the selectivity parameter centering penalty, and
$`\mathcal{B}`$ sets the level that catchability is defined against
(which matters under an informative prior on $`q`$).

Two additional logistic forms with a freely estimated asymptote
parameter $`\alpha \in (0, 1)`$ are also available. The first uses the
bin-at-50% and slope parameterization:

``` math
\begin{matrix}
{Sel}_{b} = \frac{\alpha}{1 + \exp\left\lbrack - k\left( b - b^{50} \right) \right\rbrack}
\end{matrix}
```

The second uses the bin-at-50% and bin-at-95% parameterization:

``` math
\begin{matrix}
{Sel}_{b} = \frac{\alpha}{1 + 19^{\left( \frac{b^{50} - b}{b^{95}} \right)}}
\end{matrix}
```

where $`\alpha`$ is estimated on the logit scale, allowing the
asymptotic selectivity to be less than 1. These forms are useful for
fleets where full vulnerability is not achieved even at the largest
observed sizes or ages.

A descending logistic and a double logistic are also available:

``` math
\begin{matrix}
{Sel}_{b} = \frac{1}{1 + \exp\left\lbrack k\left( b - b^{50} \right) \right\rbrack}
\end{matrix}
```

where $`b^{50}`$ is the bin at which selectivity has fallen to 50% and
$`k`$ is the slope, and

``` math
\begin{matrix}
{Sel}_{b} = \frac{1}{1 + \exp\left\lbrack - k^{asc}\left( b - b^{50,asc} \right) \right\rbrack} \cdot \frac{1}{1 + \exp\left\lbrack k^{desc}\left( b - b^{50,desc} \right) \right\rbrack}
\end{matrix}
```

where the superscripts denote the ascending and descending limbs. The
double logistic is not rescaled, so its peak is below one where the two
limbs overlap.

##### Selectivity Plateau

Any functional form can also have a plateau (the `_NSelBins_<n>` suffix
on the model string), where bins beyond $`n^{\text{sel}}`$ are kept at
that bin’s value,

``` math
{Sel}_{b} = {Sel}_{n^{\text{sel}}} \quad \text{for } b > n^{\text{sel}}
```

##### Bins Not Selected

A fleet can also specify bins it does not select (`fish_sel_zero_bins`,
`srv_sel_zero_bins`),

``` math
{Sel}_{y,b} = 0 \quad \text{for } b \in \mathcal{B}^{0}
```

where $`\mathcal{B}^{0}`$ is the set of bins named for that fleet
(applied after every other transformation). When selectivity is by
length, a fleet can also specify ages it does not select
(`fish_sel_zero_ages`, `srv_sel_zero_ages`). Selectivity at those ages
is then zero for every length, and selectivity at length is unchanged
for the other ages.

##### Sex Offsets

For models with more than one sex, a fleet’s sexes can be linked through
offsets (`fish_sel_sex_offset`, `ret_sel_sex_offset` and
`srv_sel_sex_offset`). Under a parameter offset (`"par"`), the
parameters of every sex beyond the first are additive offsets on the
first sex’s transformed-scale parameters,

``` math
\theta_{s} = \theta_{1} + \delta_{s}
```

while under a scale offset (`"scale"`), each sex has its own parameters
and the curve of every sex beyond the first is multiplied by a constant,

``` math
{Sel}_{b,s} = {Sel}_{b,s}^{\text{form}}\,e^{\gamma_{s}}
```

with $`\gamma_{s}`$ estimated by region, block, and sex (this cannot be
used with the non-parametric forms or the semi-parametric time-varying
structures, since a constant multiplier is removed by mean
standardization, unless it is turned off). Under an apical offset
(`"apical"`, double normal only), the same estimated constant

``` math
A_{s} = e^{\gamma_{s}}
```

instead replaces the plateau height of the double normal. Thus, a scale
offset evaluates the form with its plateau at one and then multiplies,

``` math
\begin{matrix}
{ascscaled}_{b} = p_{5} + \left( 1 - p_{5} \right)\dfrac{{asc}_{b} - {asc}_{min}}{1 - {asc}_{min}},\ \ \ 
{descscaled}_{b} = 1 + \left( p_{6} - 1 \right)\dfrac{{desc}_{b} - 1}{{desc}_{min} - 1} \\
\\
{Sel}_{b,s} = \underbrace{e^{\gamma_{s}}}_{\text{outside}} \cdot \left\lbrack {ascscaled}_{b}\left( 1 - join1_{b} \right) + join1_{b}\left( 1 \cdot \left( 1 - join2_{b} \right) + {descscaled}_{b}\,join2_{b} \right) \right\rbrack \\
\end{matrix}
```

while an apical offset puts $`A_{s}`$ everywhere that one appeared,

``` math
\begin{matrix}
{ascscaled}_{b,s} = p_{5} + \left( \underbrace{A_{s}}_{\text{inside}} - p_{5} \right)\dfrac{{asc}_{b} - {asc}_{min}}{1 - {asc}_{min}},\ \ \ 
{descscaled}_{b,s} = \underbrace{A_{s}}_{\text{inside}} + \left( p_{6} - A_{s} \right)\dfrac{{desc}_{b} - 1}{{desc}_{min} - 1} \\
\\
{Sel}_{b,s} = {ascscaled}_{b,s}\left( 1 - join1_{b} \right) + join1_{b}\left( \underbrace{A_{s}}_{\text{inside}} \cdot \left( 1 - join2_{b} \right) + {descscaled}_{b,s}\,join2_{b} \right) \\
\end{matrix}
```

where both put the plateau at $`e^{\gamma_{s}}`$, but only a scale
offset also scales $`p_{5}`$ and $`p_{6}`$:

|  | first bin | plateau | last bin |
|----|----|----|----|
| no offset | $`p_{5}`$ | $`1`$ | $`p_{6}`$ |
| scale offset | $`e^{\gamma_{s}}p_{5}`$ | $`e^{\gamma_{s}}`$ | $`e^{\gamma_{s}}p_{6}`$ |
| apical offset | $`p_{5}`$ | $`A_{s} = e^{\gamma_{s}}`$ | $`p_{6}`$ |

##### Bicubic Spline Selectivity

Selectivity can also be a bicubic spline surface over bins and years,
where a grid of $`n_{\hat{b}} \times n_{\hat{y}}`$ log-scale node
parameters $`\eta_{\hat{y},\hat{b}}`$ is expanded to the full
bin-by-year surface. Bin-nodes and evaluation bins are placed on a
common $`\lbrack 0,1 \rbrack`$ scale:

``` math
\tilde{b}_{\hat{b}} = \frac{\hat{b} - 1}{n_{\hat{b}} - 1},\qquad \tilde{b}_{b} = \frac{b - 1}{n_{b} - 1}
```

A natural cubic spline through the node positions gives an
$`n_{b} \times n_{\hat{b}}`$ interpolation weight matrix
$`\mathbf{W}^{\text{bin}}`$ (and $`\mathbf{W}^{\text{yr}}`$,
$`n_{y} \times n_{\hat{y}}`$, for years), and the surface is obtained by
interpolating across bins,

``` math
\mathbf{\Xi} = \mathbf{N}\left(\mathbf{W}^{\text{bin}}\right)^{T}
```

where $`\mathbf{N}`$ is the $`n_{\hat{y}} \times n_{\hat{b}}`$ matrix of
node parameters, and then across years:

``` math
\log\left(\text{Sel}_{y,b}\right) = \mathbf{W}_{y,}^{\text{yr}}\mathbf{\Xi}_{,b}
```

Setting $`n_{\hat{y}} = 1`$ gives a spline over bins that is constant
over time. The fitted range can also be restricted, with values outside
it kept constant, either to years from $`y^{\text{SelStyr}}`$ through
the end of a block,

``` math
\text{Sel}_{y,b} = \text{Sel}_{y^{\text{SelStyr}},b},\qquad y < y^{\text{SelStyr}}
```

or to bins $`1,\ldots,n_{b}^{\text{fit}}`$,

``` math
\text{Sel}_{y,b} = \text{Sel}_{y,n_{b}^{\text{fit}}},\qquad b > n_{b}^{\text{fit}}
```

In addition to the functional forms that can be specified to describe
selectivity processes, several options exist to specify continuous
time-varying processes. In particular, options to specify time-varying
parametric selectivity and time-varying semi-parametric selectivity are
available. To illustrate, if logistic selectivity is specified and
parametric deviations are invoked, the following expression is used:

``` math
{\begin{matrix}
{Sel}_{y,b} = \frac{1}{1 + \exp\left\lbrack - k_{y}\left( b - b_{y}^{50} \right) \right\rbrack} \\
\end{matrix}
}{k_{y} = k \cdot \exp\left( \epsilon_{y,1}^{Sel} \right)
}{b_{y}^{50} = b^{50} \cdot exp(\epsilon_{y,2}^{Sel})}
```

where the parameters of the logistic form are allowed to vary over time.
A fleet can name the parameters that vary (`fish_sel_devs_pars`,
`srv_sel_devs_pars`), and deviations can also be additive on the
parameter’s own scale (`fish_sel_devs_form = "additive"`):

``` math
b_{y}^{50} = b^{50} + \epsilon_{y,1}^{Sel}
```

In the context of semi-parametric selectivity, the following equation is
used:

``` math
{\begin{matrix}
{Sel}_{y,b}^{'} = \frac{1}{1 + \exp\left( - k\left\lbrack b - b^{50} \right\rbrack \right)}\exp\left( {\epsilon_{y,b}}^{Sel} \right) \\
\end{matrix}
}{{Sel}_{y,b} = \frac{{Sel}_{y,b}^{'}}{mean(\mathbf{Se}\mathbf{l}^{\mathbf{'}})}}
```

where deviations are placed about the parametric form and selectivity
values are mean standardized to aid with interpretability. Mean
standardization is applied only when semi-parametric deviations are
specified (process error models 3-5), or when non-parametric selectivity
is specified. It can be turned off for semi-parametric deviations
(`fish_sel_mean_std = "none"`, and likewise for retention and surveys),
where $`{Sel}_{y,b} = {Sel}_{y,b}^{'}`$. For age-based selectivity, the
mean is computed from a single population and season reference
($`p = 1, \tau = 1`$) since the underlying selectivity is invariant
across these dimensions, and the standardization is then applied
identically across all populations and seasons:

``` math
{Sel}_{r,y,b,s,j} = \exp\left(\log\left({Sel}_{r,y,b,s,j}\right) - \log\left(\overline{\mathbf{Sel}}_{r,s,j}\right)\right)
```

where $`\overline{\mathbf{Sel}}_{r,s,j}`$ is the mean of selectivity
across all fitted years and bins for a given region, sex, and fleet. For
length-based selectivity, mean standardization is applied directly to
the selectivity-at-length values before conversion to the age domain via
the size-age transition matrix. The log-scale non-parametric form is
excluded from this, since it is already standardized within each year.
Further details on how selectivity deviations arise can be found in the
“Fishery and Survey Selectivity” section under Process Error Penalties.

Finally, individual bins can be given their own annual deviations
(`_sel_bin_dev_bins`), regardless of the fleet’s functional form:

``` math
\text{Sel}_{r,y,b^{},s,j} = \exp\left( \epsilon_{r,y,b^{},s,j}^{\text{BinDev}} \right)
```

which replaces the selectivity for that bin after every other
transformation.

## Likelihoods

Currently, `SPoRC` incorporates data likelihood components for the
following data sources:

1.  region-aggregated fishery catches (summed across populations),
2.  population-specific fishery catches,
3.  region-aggregated fishery discards (summed across populations),
4.  population-specific fishery discards,
5.  region-aggregated fishery indices (summed across populations),
6.  population-specific fishery indices,
7.  region-aggregated fishery age compositions (summed across
    populations),
8.  population-specific fishery age compositions,
9.  region-aggregated fishery length compositions (summed across
    populations),
10. population-specific fishery length compositions,
11. region-aggregated discard age compositions (summed across
    populations),
12. population-specific discard age compositions,
13. region-aggregated discard length compositions (summed across
    populations),
14. population-specific discard length compositions,
15. region-aggregated survey indices (summed across populations),
16. population-specific survey indices,
17. region-aggregated survey age compositions (summed across
    populations),
18. population-specific survey age compositions,
19. region-aggregated survey length compositions (summed across
    populations),
20. population-specific survey length compositions, and
21. conventional tagging data.

Region-aggregated likelihoods compare observed data to predicted
quantities summed across all populations ($`\sum_p`$), while
population-specific likelihoods compare observed data to predicted
quantities for a single population $`p`$ directly. The total likelihood
(objective function) is the sum of the individual likelihood
contributions from these data sources along with priors and penalties,
where the objective function is minimized using a non-linear
optimization algorithm to estimate model parameters.

### Observation Likelihoods

#### Age-Disaggregated Observations

Catch, discards and the survey index can each be fit at age (rather than
as an aggregate with a composition), where each age is its own
observation with its own standard deviation. The fleet’s Type in that
year ($`\mathcal{R}_{y,f}, \mathcal{S}_{y,f}`$) determines whether
regions and sexes are reported separately or summed. With
$`\mathcal{P} = \{1,\dots,n_{p}\}`$ as the populations, the prediction
for retained catch is

``` math
\text{CatchAA}_{r,y,\tau,a,\varsigma,f} =
\sum_{p \in \mathcal{P}} \sum_{r' \in \mathcal{R}_{f}(r)} \sum_{s \in \mathcal{S}_{f}(\varsigma)}
C_{p,r',y,\tau,a,s,f} \, \left[ w_{p,r',y,\tau,a,s,f} \right]^{u_{f}}
```

where $`\mathcal{R}_{y,f}(r) = \{r\}`$ when the fleet splits regions in
that year and $`\{1,\dots,n_{r}\}`$ when it sums over them,
$`\mathcal{S}_{y,f}(\varsigma)`$ likewise for sexes, and
$`u_{f} \in \{0,1\}`$ selects abundance or biomass. Discards and survey
indices are computed similarly:

``` math
\text{DiscardAA}_{r,y,\tau,a,\varsigma,f} = \sum \frac{D_{p,r',y,\tau,a,s,f}}{\text{dmr}_{r',y,\tau,f}}
\, \left[ w_{p,r',y,\tau,a,s,f} \right]^{u_{f}}
```

``` math
\text{SrvIdxAA}_{r,y,\tau,a,\varsigma,f} = \sum I_{p,r',y,\tau,a,s,f}
```

where $`C`$ and $`D`$ are retained catch and dead discards at age,
$`\text{dmr}`$ the discard mortality rate, $`w`$ weight-at-age
($`W^{fish}`$ for retained catch and $`W^{disc}`$ for discards), and
$`I`$ the survey numbers-at-age (age-specific catchability is included
in selectivity).

Observations are lognormal or normal, with residuals
$`\varepsilon_{a} = \log O_{a} - \log \mu_{a}`$ or
$`\varepsilon_{a} = O_{a} - \mu_{a}`$, and standard deviation

``` math
s_{a} = \sigma_{a,\varsigma,f}, \qquad \varsigma^{obs}_{a}, \qquad
\varsigma^{obs}_{a} + \sigma_{a,\varsigma,f}, \qquad
\sqrt{(\varsigma^{obs}_{a})^{2} + \sigma_{a,\varsigma,f}^{2}}
```

for `"none"`, `"data"`, `"est_additive"` and `"est_quadrature"`
respectively.

where the estimated $`\sigma_{a,\varsigma,f}`$ can be shared through
integer key arrays over age, sex and fleet.

This is not the same statement as an aggregated observation with a
composition beside it. That factorization is exact for a multinomial
over Poisson counts, where the total is a genuine count sum, but the sum
of lognormals is not lognormal, so the two forms differ for the
lognormal used here. A fleet fits one or the other.

##### Correlation across ages

Ages within a cell can be independent (`"iid"`), or correlated through
one of three structures with $`\varepsilon \sim \text{MVN}(0, \Sigma)`$.
Under `"1dar1"`, the correlation is a function of age distance:

``` math
\Sigma_{ij} = s_{a_i} \, s_{a_j} \, \rho_{r,\varsigma,f}^{\,|a_i - a_j|}
```

Under `"us"`, the correlation is unstructured, built from
$`n_{a}(n_{a}-1)/2`$ parameters that fill the strict lower triangle of a
matrix $`L`$ with a unit diagonal, so

``` math
R = L L^{\top}, \qquad \Sigma_{ij} = s_{a_i} \, s_{a_j} \, R_{ij}
```

is a correlation matrix for any parameter values. Under `"2dar1"`, the
correlation is over ages and years jointly:

``` math
\Sigma = \left( R^{\text{age}}(\rho_{r,\varsigma,f}) \otimes
R^{\text{year}}(\rho^{y}_{r,\varsigma,f}) \right) \odot \left( s \, s^{\top} \right),
\qquad R^{\text{age}}_{ij} = \rho^{\,|i-j|}
```

In all three, $`s_{a}`$ is the marginal standard deviation, and the
correlations are shared through `rho_*_spec`. These structures require a
fleet’s observed ages and years to form a complete grid.

#### Fishery Catches

Fishery catches can be fit using a lognormal likelihood. The
log-likelihood for region-aggregated observed catch,
$`\ell\left( \log\left( \text{ObsCatch}_{r,y,\tau,f} \right) \right)`$,
is defined as:

``` math
\begin{matrix}
\ell\left( \log\left( \text{ObsCatch}_{r,y,\tau,f} \right) \right) = \\
\end{matrix}
```

``` math
\lambda_{\text{ObsCatch}_{r,y,\tau,f}} \cdot \frac{1}{\sqrt{2\pi\sigma_{\text{ObsCatch}_{r,y,\tau,f}}^{2}}\,}\exp\left( - \frac{\left\lbrack \log\left( \text{ObsCatch}_{r,y,\tau,f} \right) - log\left( \text{Catch}_{r,y,\tau,f} \right) \right\rbrack^{2}}{2\sigma_{\text{ObsCatch}_{r,y,\tau,f}}^{2}} \right)
```

Here, $`\lambda_{\text{ObsCatch}_{r,y,\tau,f}}`$ is the likelihood
weight, $`\text{ObsCatch}_{r,y,\tau,f}`$ is the observed catch,
$`\text{Catch}_{r,y,\tau,f}`$ is the predicted catch summed over
populations, and $`\sigma_{\text{ObsCatch}_{r,y,\tau,f}}^{2}`$ is the
variance of catch on the log scale.

Population-specific catch observations can additionally be fit using the
same lognormal form, comparing observed catch for a single population to
the predicted catch for that population without summing across
populations:

``` math
\begin{matrix}
\ell\left( \log\left( \text{ObsCatch}_{p,r,y,\tau,f} \right) \right) = \\
\end{matrix}
```

``` math
\lambda_{\text{ObsCatch}_{p,r,y,\tau,f}} \cdot \frac{1}{\sqrt{2\pi\sigma_{\text{ObsCatch}_{p,r,y,\tau,f}}^{2}}\,}\exp\left( - \frac{\left\lbrack \log\left( \text{ObsCatch}_{p,r,y,\tau,f} \right) - log\left( \text{Catch}_{p,r,y,\tau,f} \right) \right\rbrack^{2}}{2\sigma_{\text{ObsCatch}_{p,r,y,\tau,f}}^{2}} \right)
```

where $`\text{Catch}_{p,r,y,\tau,f}`$ is the predicted catch for
population $`p`$ only.

##### Reporting Once a Year in a Seasonal Model

Each observation above is compared to a prediction in a given season
$`\tau`$. A data source can instead report once a year, in which case
the prediction is the year’s total:

``` math
\text{Catch}^{\text{agg}}_{r,y,f} = \sum_{\tau = 1}^{n_{\tau}} \text{Catch}_{r,y,\tau,f}
```

where $`\text{Catch}_{r,y,\tau,f}`$ is the predicted catch in season
$`\tau`$ summed over populations, $`n_{\tau}`$ is the number of seasons,
and $`\text{Catch}^{\text{agg}}_{r,y,f}`$ replaces
$`\text{Catch}_{r,y,\tau^{*},f}`$ in the lognormal above (other seasons
contribute nothing). The same applies to discards, survey indices, and
the at-age data sources, while fishery indices are weighted by fishing
mortality (see Fishery Observation Model). For compositions, the sum is
taken before the proportions are computed, so the expected proportion at
age $`a`$ is

``` math
\hat{p}_{r,y,a,s,f} = \frac{\sum_{\tau = 1}^{n_{\tau}} \sum_{p} \text{CAA}_{p,r,y,\tau,a,s,f}}
{\sum_{\tau = 1}^{n_{\tau}} \sum_{p} \sum_{a'} \text{CAA}_{p,r,y,\tau,a',s,f}}
```

where $`\text{CAA}_{p,r,y,\tau,a,s,f}`$ is the predicted catch-at-age
(i.e., a catch-weighted composition for the year). Note that fishing
mortality is still estimated by season, so one annual observation does
not inform the seasonal split.

#### Fishery Discards

Fishery discards are fit using the same lognormal likelihood form as
catches. The log-likelihood for region-aggregated observed discards is:

``` math
\begin{matrix}
\ell\left( \log\left( \text{ObsDiscard}_{r,y,\tau,f} \right) \right) = \\
\end{matrix}
```

``` math
\lambda_{\text{ObsDiscard}_{r,y,\tau,f}} \cdot \frac{1}{\sqrt{2\pi\sigma_{\text{ObsDiscard}_{r,y,\tau,f}}^{2}}\,}\exp\left( - \frac{\left\lbrack \log\left( \text{ObsDiscard}_{r,y,\tau,f} \right) - log\left( \text{Discard}_{r,y,\tau,f} \right) \right\rbrack^{2}}{2\sigma_{\text{ObsDiscard}_{r,y,\tau,f}}^{2}} \right)
```

where $`\lambda_{\text{ObsDiscard}_{r,y,\tau,f}}`$ is the likelihood
weight, $`\text{ObsDiscard}_{r,y,\tau,f}`$ is the observed discard,
$`\text{Discard}_{r,y,\tau,f}`$ is the predicted discard summed over
populations, and $`\sigma_{\text{ObsDiscard}_{r,y,\tau,f}}^{2}`$ is the
variance of discards on the log scale. Population-specific discard
observations follow the same lognormal form with
$`\text{Discard}_{p,r,y,\tau,f}`$ for population $`p`$ only.

#### Fishery and Survey Indices

Fishery indices can also be fit assuming a lognormal likelihood. The
log-likelihood for region-aggregated observed fishery indices is:

``` math
\begin{matrix}
\ell\left( \log\left( \text{ObsFshIdx}_{r,y,\tau,f} \right) \right) = \\
\end{matrix}
```

``` math
\lambda_{\text{ObsFshIdx}_{r,y,\tau,f}} \cdot \frac{1}{\sqrt{2\pi\sigma_{\text{ObsFshIdx}_{r,y,\tau,f}}^{2}}\,}\exp\left( - \frac{\left\lbrack \log\left( \text{ObsFshIdx}_{r,y,\tau,f} \right) - log\left( \text{FshIdx}_{r,y,\tau,f} \right) \right\rbrack^{2}}{2\sigma_{\text{ObsFshIdx}_{r,y,\tau,f}}^{2}} \right)
```

where $`\lambda_{\text{ObsFshIdx}_{r,y,\tau,f}}`$ controls the weight of
fishery indices to the objective function,
$`\text{ObsFshIdx}_{r,y,\tau,f}`$ represents the observed fishery
indices, $`\text{FshIdx}_{r,y,\tau,f}`$ is the predicted fishery index
summed across populations, and
$`\sigma_{\text{ObsFshIdx}_{r,y,\tau,f}}^{2}`$ denotes the variance of
the fishery index.

Population-specific fishery indices can additionally be fit, comparing
observed population-specific indices to the predicted index for that
population directly:

``` math
\begin{matrix}
\ell\left( \log\left( \text{ObsFshIdx}_{p,r,y,\tau,f} \right) \right) = \\
\end{matrix}
```

``` math
\lambda_{\text{ObsFshIdx}_{p,r,y,\tau,f}} \cdot \frac{1}{\sqrt{2\pi\sigma_{\text{ObsFshIdx}_{p,r,y,\tau,f}}^{2}}\,}\exp\left( - \frac{\left\lbrack \log\left( \text{ObsFshIdx}_{p,r,y,\tau,f} \right) - log\left( \text{FshIdx}_{p,r,y,\tau,f} \right) \right\rbrack^{2}}{2\sigma_{\text{ObsFshIdx}_{p,r,y,\tau,f}}^{2}} \right)
```

where $`\text{FshIdx}_{p,r,y,\tau,f}`$ is the predicted fishery index
for population $`p`$ only.

Likewise, survey indices can be fit assuming a lognormal likelihood. The
log-likelihood for region-aggregated survey indices is:

``` math
\begin{matrix}
\ell\left( \log\left( \text{ObsSrvIdx}_{r,y,\tau,sf} \right) \right) = \\
\end{matrix}
```

``` math
\lambda_{\text{ObsSrvIdx}_{r,y,\tau,sf}} \cdot \frac{1}{\sqrt{2\pi\sigma_{\text{ObsSrvIdx}_{r,y,\tau,sf}}^{2}}\,}\exp\left( - \frac{\left\lbrack \log\left( \text{ObsSrvIdx}_{r,y,\tau,sf} \right) - log\left( \text{SrvIdx}_{r,y,\tau,sf} \right) \right\rbrack^{2}}{2\sigma_{\text{ObsSrvIdx}_{r,y,\tau,sf}}^{2}} \right)
```

$`\lambda_{\text{ObsSrvIdx}_{r,y,\tau,sf}}`$ is the likelihood weight
applied to survey indices, $`\text{ObsSrvIdx}_{r,y,\tau,sf}`$ are the
observed survey indices, $`\text{SrvIdx}_{r,y,\tau,sf}`$ is the
predicted survey index summed across populations, and
$`\sigma_{\text{ObsSrvIdx}_{r,y,\tau,sf}}^{2}`$ indicates the variance
of the survey index.

Population-specific survey indices can additionally be fit, comparing
observed population-specific indices to the predicted index for that
population directly:

``` math
\begin{matrix}
\ell\left( \log\left( \text{ObsSrvIdx}_{p,r,y,\tau,sf} \right) \right) = \\
\end{matrix}
```

``` math
\lambda_{\text{ObsSrvIdx}_{p,r,y,\tau,sf}} \cdot \frac{1}{\sqrt{2\pi\sigma_{\text{ObsSrvIdx}_{p,r,y,\tau,sf}}^{2}}\,}\exp\left( - \frac{\left\lbrack \log\left( \text{ObsSrvIdx}_{p,r,y,\tau,sf} \right) - log\left( \text{SrvIdx}_{p,r,y,\tau,sf} \right) \right\rbrack^{2}}{2\sigma_{\text{ObsSrvIdx}_{p,r,y,\tau,sf}}^{2}} \right)
```

where $`\text{SrvIdx}_{p,r,y,\tau,sf}`$ is the predicted survey index
for population $`p`$ only.

Each region-aggregated index fleet can instead use a normal likelihood
(`FishIdx_LikeType`, `SrvIdx_LikeType`):

``` math
\ell\left( \text{ObsIdx}_{r,y,\tau,j} \right) = \frac{1}{\sqrt{2\pi\sigma_{r,y,\tau,j}^{2}}\,}\exp\left( - \frac{\left\lbrack \text{ObsIdx}_{r,y,\tau,j} - \text{Idx}_{r,y,\tau,j} \right\rbrack^{2}}{2\sigma_{r,y,\tau,j}^{2}} \right)
```

or a multivariate normal likelihood over the fleet’s whole observed
series, with a user-supplied covariance $`\mathbf{\Sigma}_{j}`$ (e.g.,
from a model-based index):

``` math
\ell\left( \mathbf{ObsIdx}_{j} \right) = \frac{1}{(2\pi)^{n/2}\left| \mathbf{\Sigma}_{j} \right|^{1/2}}\exp\left( - \frac{1}{2}\left( \mathbf{ObsIdx}_{j} - \mathbf{Idx}_{j} \right)^{T}\mathbf{\Sigma}_{j}^{- 1}\left( \mathbf{ObsIdx}_{j} - \mathbf{Idx}_{j} \right) \right)
```

where $`n`$ is the number of fitted observations for the fleet.

#### Fishery and Survey Compositions

Several options for fitting composition data are available in `SPoRC`.
These include the multinomial, the Dirichlet-multinomial, and the
logistic-normal likelihoods. In the case of the multinomial likelihood,
the following expression is used:

``` math
{\begin{matrix}
\ell\left( \text{ObsCompositionData}_{r,y,\tau,j} \right) = \\
\end{matrix}
}{\lambda_{\text{ObsCompositionData}_{r,y,\tau,j}} \cdot \text{ISS}_{r,y,\tau,j} \cdot \prod_{b = 1}^{n_{b}}E_{r,y,\tau,b,j}^{O_{r,y,\tau,b,j}}}
```

where subscript $`j`$ is used to indicate a fishery or survey fleet and
the $`b`$ subscript generically indicates a bin number.
$`\lambda_{\text{ObsCompositionData}_{r,y,\tau,j}}`$ are likelihood
weights applied to composition data, $`ISS_{r,y,\tau,j}`$ is the input
sample size, $`E_{r,y,\tau,b,j}`$ denotes the expected composition
proportions, and $`O_{r,y,\tau,b,j}`$ are the observed composition
proportions.

In negative log form, a small constant $`c`$ (`addtocomp`) and an offset
are used so that a perfect fit contributes zero:

``` math
-\ell = \text{ESS}\sum_{b}\left( O_{b} + c \cdot \mathbb{1}^{\text{const}} \right)\left\lbrack \log\left( O_{b} + c \right) - \log\left( E_{b} + c \right) \right\rbrack
```

where `comp_const_obs` ($`\mathbb{1}^{\text{const}}`$) sets whether
$`c`$ is also added to the observed proportions used as weights.

If a Dirichlet-multinomial likelihood is assumed, the following
parameterization (linear) is used:

``` math
\begin{matrix}
\ell\left( \text{ObsCompositionData}_{r,y,\tau,j} \right) = \\
\lambda_{\text{ObsCompositionData}_{r,y,\tau,j}} \cdot \frac{\Gamma\left( \text{ISS}_{r,y,\tau,j} + 1 \right)}{\text{ISS}_{r,y,\tau,j} \cdot O_{r,y,\tau,b,j} + 1} \cdot \frac{\Gamma\left( \text{ISS}_{r,y,\tau,j}\theta_{r,j} \right)}{\text{Γ(}\text{ISS}_{r,y,\tau,j}\text{+}\text{ISS}_{r,y,\tau,j}\theta_{r,j}\text{)}} \cdot \\
\prod_{b = 1}^{n_{b}}\frac{\Gamma(\text{ISS}_{r,y,\tau,j}O_{r,y,\tau,b,j} + \text{ISS}_{r,y,\tau,j}\theta_{r,j}E_{r,y,\tau,b,j})}{\text{ISS}_{r,y,\tau,j}\theta_{r,j}E_{r,y,\tau,b,j}} \\
\end{matrix}
```

Here, $`\theta_{r,j}`$ is the overdispersion parameter of the
Dirichlet-multinomial that adjusts the input sample size. The effective
sample size ($`\text{ESS}_{r,y,\tau,j})`$ can then be derived as:

``` math
\begin{matrix}
\text{ESS}_{r,y,\tau,j} = \frac{1}{1 + \theta_{r,j}\ } + \text{ISS}_{r,y,\tau,j}\frac{\theta_{r,j}}{1 + \theta_{r,j}\ } \\
\end{matrix}
```

A multivariate logistic-normal likelihood can also be assumed, which is
given by:

``` math
{\begin{matrix}
\ell\left( \text{ObsCompositionData}_{r,y,\tau,j} \right) = \\
\end{matrix}
}{\frac{1}{(2\pi)^{\frac{B - 1}{2}}\left| \mathbf{\Sigma} \right|^{\frac{1}{2}}}\exp\left( - \frac{1}{2}\left\{ \mathbf{O}_{r,y,\tau,j}^{\mathbf{'}} - \mathbf{E}_{r,y,\tau,j}^{\mathbf{'}} \right\}^{T}\mathbf{\Sigma}^{- 1}\left\{ \mathbf{O}_{r,y,\tau,j}^{\mathbf{'}} - \mathbf{E}_{r,y,\tau,j}^{\mathbf{'}} \right\} \right)}
```

Both $`\mathbf{O}_{r,y,\tau,j}^{\mathbf{'}}`$ and
$`\mathbf{E}_{r,y,\tau,j}^{\mathbf{'}}`$ are $`(B - 1)`$ dimensional
vectors, while $`\mathbf{\Sigma}`$ is a $`(B - 1) \times (B - 1)`$
covariance matrix (see below for further details).
$`\mathbf{O}_{r,y,\tau,j}^{\mathbf{'}}`$ and
$`\mathbf{E}_{r,y,\tau,j}^{\mathbf{'}}`$ are derived via an additive
logistic function:

``` math
\begin{matrix}
O_{r,y,\tau,b,j}^{'} = \log\left( O_{r,y,\tau, - B,j} \right) - log(O_{r,y,\tau,B,j}) \\
E_{r,y,\tau,b,j}^{'} = \log\left( E_{r,y,\tau, - B,j} \right) - log(E_{r,y,\tau,B,j}) \\
\end{matrix}
```

where $`O_{r,y,\tau,b,j}^{'}`$ and $`E_{r,y,\tau,b,j}^{'}`$ are
transformed proportions using the last bin $`B`$ as the reference
category. Because the logarithm of zero is undefined, all untransformed
proportions must be strictly positive. If any observed proportion is
zero, both the observed and corresponding expected values are removed,
and the remaining proportions are renormalized to ensure that they sum
to one before applying the transformation. The covariance matrix of the
logistic-normal likelihood can be specified in various ways. In the
simplest case, the covariance matrix can be assumed to be independent
and identically distributed (iid):

``` math
\begin{matrix}
\mathbf{\Sigma =}\left( \mathbf{I}_{B} \cdot \theta^{2} \right)_{\mathbf{-}B} \\
\end{matrix}
```

where $`\mathbf{I}_{B}`$ is a $`B \times B`$ identity matrix and
$`\theta^{2}`$ is an estimated overdispersion parameter representing the
variance. The simple iid case can be further extended to incorporate a
one-dimensional lag-1 autoregressive structure:

``` math
\begin{matrix}
\mathbf{\Sigma =}\left( \mathbf{R}_{B} \cdot \frac{\theta^{2}}{1-\rho^2_B} \right)_{- B} \\
\left( \mathbf{R}_{B} \right)_{i,j}\mathbf{=}\rho_{B}^{|i - j|},\ \ i,j = \ 1,\ \cdots,\ B \\
\end{matrix}
```

Here, $`\mathbf{R}_{B}`$ is a $`B \times B`$ correlation matrix with a
lag-1 autoregressive structure, where $`\rho_{B}^{|i - j|}`$ defines the
correlation across bins. Lastly, if the model is specified to be
sex-structured and sex-composition data are utilized, a two-dimensional
autoregressive structure can be specified:

``` math
\begin{matrix}
\mathbf{\Sigma =}\left( {\mathbf{R}_{S}\mathbf{\ \bigotimes\ R}}_{C} \cdot \frac{\theta^{2}}{(1-\rho^2_S)(1-\rho^2_C)} \right)_{- B} \\
\end{matrix}
```

``` math
\left( \mathbf{R}_{C} \right)_{i,j}\mathbf{=}\rho_{C}^{|i - j|},\ \ i,j = \ 1,\ \cdots,\ C
```

``` math
\left( \mathbf{R}_{S} \right)_{i,j}\mathbf{=}\left\{ \begin{matrix}
1,\ \ if i = j \\
\rho_{s},\ \ if i \neq j \\
\end{matrix} \right.\ ,\ \ i,j = 1,\ldots,n_{s}
```

$`\mathbf{R}_{S}`$ is a constant correlation matrix dimensioned by
$`n_{s} \times n_{s}`$ for sexes, with off-diagonal elements
$`\rho_{s}`$ controlling the correlation of age/length categories across
sexes, while $`\mathbf{R}_{C}`$ is a $`n_{c} \times n_{c}`$ lag-1
autoregressive correlation structure, where $`\rho_{C}^{|i - j|}`$
defines the correlation across age/length categories.
$`\mathbf{\bigotimes}`$ denotes the Kronecker product.

##### Logistic-Normal on Observed Bins

Alternatively, empty bins can be dropped instead of adding a small
constant. With
$`\mathcal{P}_{r,y,\tau,j} = \left\{ b : O_{r,y,\tau,b,j} > 0 \right\}`$
as the $`n_{P}`$ non-empty bins, both vectors are renormalized over that
set,

``` math
\tilde{O}_{r,y,\tau,b,j} = \frac{O_{r,y,\tau,b,j}}{\sum_{b' \in \mathcal{P}} O_{r,y,\tau,b',j}},
\qquad
\tilde{E}_{r,y,\tau,b,j} = \frac{E_{r,y,\tau,b,j}}{\sum_{b' \in \mathcal{P}} E_{r,y,\tau,b',j}},
\qquad b \in \mathcal{P}_{r,y,\tau,j}
```

and the additive logistic transform is taken over those bins, with
covariance

``` math
\left( \mathbf{\Sigma} \right)_{i,k} = \frac{\exp(2\theta)}{N_{r,y,\tau,j}} \cdot
\begin{cases}
1, & i = k \text{ (independent bins)} \\
\varrho^{\,|b_{i} - b_{k}|}, & \text{(autoregressive across bins)} \\
\left( \mathbf{R}_{S} \otimes \mathbf{R}_{C} \right)_{i,k}, & \text{(across bins and sexes)}
\end{cases}
```

where $`N_{r,y,\tau,j}`$ is the input sample size, $`\theta`$ is the
estimated log-scale standard deviation, $`b_{i}`$ is the bin number of
the $`i`$th element of $`\mathcal{P}`$, and
$`\varrho = \left( 1 + e^{-\rho} \right)^{-1}`$ is the correlation. Note
that the lag $`|b_{i} - b_{k}|`$ is measured in bins, so a gap left by
an empty bin is a longer lag. The log-likelihood includes the change of
variables from the transform:

``` math
\ell\left( \text{ObsCompositionData}_{r,y,\tau,j} \right) =
\log \mathrm{MVN}\!\left( \tilde{\mathbf{O}}^{'} ; \tilde{\mathbf{E}}^{'}, \mathbf{\Sigma} \right)
- \sum_{b \in \mathcal{P}_{r,y,\tau,j}} \log\left( \tilde{O}_{r,y,\tau,b,j} \right)
```

All three composition likelihood forms (multinomial,
Dirichlet-multinomial, logistic-normal) can be applied to retained
fishery, discarded fishery, and survey composition data, as well as to
both region-aggregated and population-specific variants. For
region-aggregated compositions, expected values $`E_{r,y,\tau,b,j}`$ are
derived from catch-at-age or survey index-at-age quantities summed
across populations ($`\sum_p`$). For population-specific compositions,
expected values $`E_{p,r,y,\tau,b,j}`$ are derived from the quantities
for a single population $`p`$ directly. For discard compositions,
expected values are derived from discarded catch-at-age
($`D_{p,r,y,\tau,a,s,f}^{a}`$) or discarded catch-at-length quantities
analogously. Each likelihood form and covariance structure described
above applies identically across all composition data types;
population-specific likelihoods additionally have separate
overdispersion ($`\theta_{p,r,j}`$) and correlation parameters
($`\rho_{p,r,j}`$) estimated independently from their region-aggregated
counterparts.

##### Structuring Compositions and Ageing Error

Related to the use of composition data likelihoods, composition data can
be structured differently depending on model assumptions and data
constraints. In particular, three options are available to fit to
composition data:

1.  ‘Aggregated’ compositions across regions and sexes,

2.  ‘Split’ compositions for each region and sex (i.e., no implicit
    information about sex-ratios), and

3.  ‘Joint’ compositions across sexes (i.e., implicit information is
    provided about sex-ratios).

The expected compositions (i.e., catch-at-age, catch-at-length, survey
catch-at-age, survey catch-at-length) when specified as ‘aggregated’ are
derived with the following:

``` math
{\begin{matrix}
E_{y,\tau,b}^{'} = \frac{\sum_{r = 1}^{n_{r}}{\sum_{s = 1}^{n_{s}}E_{r,y,\tau,b,s}^{'}}}{n_{s} \cdot n_{r}} \\
\end{matrix}
}{\mathbf{E}_{y,\tau} = \mathbf{E}_{y,\tau}^{\mathbf{'}}\mathbf{\Theta}_{y}}
```

where compositions are summed across regions and sexes and normalized to
sum to one. The observation is stored in region one. Ageing error
($`\mathbf{\Theta}_{y}`$) can then be applied using standard matrix
multiplication. Expected compositions that are specified as ‘Split’ by
sexes and regions are computed as:

``` math
\begin{matrix}
E_{y,\tau,b,s}^{'} = \frac{E_{r,y,\tau,b,s}^{'}}{\sum_{b = 1}^{n_{B}}E_{r,y,\tau,b,s}^{'}} \\
\end{matrix}
```

``` math
\mathbf{E}_{y,\tau,s} = \mathbf{E}_{y,\tau,s}^{\mathbf{'}}\mathbf{\Theta}_{y}
```

Here, expected compositions sum to one within a given region and sex
combination and ageing error is similarly applied via matrix
multiplication. In the case where expected compositions are specified as
‘Joint’, they are calculated as:

``` math
\begin{matrix}
E_{y,\tau,b,s}^{'} = \frac{E_{r,y,\tau,b,s}^{'}}{\sum_{s = 1}^{n_{s}}{\sum_{b = 1}^{n_{B}}E_{r,y,\tau,b,s}^{'}}} \\
\end{matrix}
```

``` math
\mathbf{E}_{y,\tau} = \left( \mathbf{E}_{y,\tau} \right)^{T}(\mathbf{I}_{s}\mathbf{\ \bigotimes\ \Theta}_{y})
```

where the expected compositions sum to one jointly across bins and
sexes, thus preserving implicit sex-ratio information. Ageing error is
then applied by taking the Kronecker product of a
$`n_{s}\ \times\ n_{s}`$ identity matrix with the ageing error matrix,
followed by matrix multiplication. These three structuring options apply
identically to retained fishery, discarded fishery, and survey
composition likelihoods, as well as to both region-aggregated and
population-specific variants.

Ageing error is fleet specific, $`\mathbf{\Theta}_{y,f}`$, supplied
through `AgeingError_fish` and `AgeingError_srv` to accommodate
different reading methods. Every fleet’s matrix maps onto the same
observed age bins. The length equivalent $`\mathbf{\Lambda}`$
(`LenBinMap`) is applied the same way for length compositions and is
shared across fleets.

Every composition data source can also be restricted to a subset of
observed bins (the `_bins` arguments), where both observed and expected
compositions are subset and renormalized:

``` math
E_{b}^{\text{fit}} = \frac{E_{b}}{\sum_{b' \in \mathcal{B}}E_{b'}},\qquad O_{b}^{\text{fit}} = \frac{O_{b}}{\sum_{b' \in \mathcal{B}}O_{b'}},\qquad b \in \mathcal{B}
```

where $`\mathcal{B}`$ is the fitted bin set, indexed on observed bins
(i.e., after ageing error is applied). For ‘Joint’ compositions, the
restriction is applied to each sex’s bins, so the implicit sex ratio is
the ratio within $`\mathcal{B}`$.

##### Conditional Age-at-Length

A conditional age-at-length observation is the age composition of fish
aged from one length bin. Its expectation is the row of the joint array
for that bin, normalized across ages and then passed through the ageing
error matrix:

``` math
E_{p,r,y,\tau,a,s,f}^{\,\text{caal}(l)} = \dfrac{C_{p,r,y,\tau,l,a,s,f}^{la}}{\sum_{a'}C_{p,r,y,\tau,l,a',s,f}^{la}}
```

which is $`P(a \mid l)`$ under the model. When ages were recorded on
coarser length ranges (`CAAL_LenBinMap`), row $`k`$ sums the joint array
over its set $`L_k`$ of model length bins:

``` math
E_{p,r,y,\tau,a,s,f}^{\,\text{caal}(k)} = \dfrac{\sum_{l \in L_k} C_{p,r,y,\tau,l,a,s,f}^{la}}{\sum_{a'}\sum_{l \in L_k} C_{p,r,y,\tau,l,a',s,f}^{la}}
```

Each length bin is then fit as its own composition with the multinomial
or Dirichlet-multinomial, with the input sample size as the number of
fish aged from that bin:

``` math
-\ell^{\text{caal}} = \sum_{l}\lambda_{l}\,\text{ISS}_{l}\sum_{a}\left( O_{a}^{(l)} + c\,\mathbb{1}^{\text{const}} \right)\left\lbrack \log\left( O_{a}^{(l)} + c \right) - \log\left( E_{a}^{(l)} + c \right) \right\rbrack
```

with $`\theta`$ shared across the length bins of a fleet under the
Dirichlet-multinomial. The logistic-normal families are not available,
since a bin’s age sample is small and mostly zeros. Note that when fit
together with marginal length compositions, marginal ages should not
also be fit, since this would count the same fish twice.

#### Tagging

`SPoRC` currently allows for various tagging likelihoods, ranging from
the Poisson, Negative Binomial, multinomial, and Dirichlet-multinomial
likelihood. Additionally, `SPoRC` also allows for both release- and
recapture-conditioned dynamics (McGarvey and Feenstra, 2002). Note that
a small constant (`addtotag`) is added to the expected recaptures, and
to the observed recaptures where there is one, such that a count of zero
remains zero under each likelihood. The Poisson tag likelihood is given
by:

``` math
\begin{matrix}
\ell\left( {ObsRecap}_{p,r,y,\tau,a,s,f}^{k} \right) = \lambda_{\text{Tagging}}\frac{\exp\left( - {Recap}_{p,r,y,\tau,a,s,f}^{k} \right)\left( {Recap}_{p,r,y,\tau,a,s,f}^{k} \right)^{{ObsRecap}_{p,r,y,\tau,a,s,f}^{k}}}{{ObsRecap}_{p,r,y,\tau,a,s,f}^{k}!} \\
\end{matrix}
```

where $`{ObsRecap}_{p,r,y,\tau,a,s,f}^{k}`$ are the observed tag
recaptures and $`\lambda_{\text{Tagging}}`$ is the likelihood weight
applied to tagging data. In the case where the Negative Binomial is
invoked, the following expression is used:

``` math
\begin{matrix}
\ell\left( {ObsRecap}_{p,r,y,\tau,a,s,f}^{k} \right) = \\
\lambda_{\text{Tagging}}\frac{\Gamma\left( {ObsRecap}_{p,r,y,\tau,a,s,f}^{k} + \eta \right)}{\Gamma(\eta)\Gamma\left( {ObsRecap}_{p,r,y,\tau,a,s,f}^{k} + 1 \right)}\left( \frac{\eta}{{Recap}_{p,r,y,\tau,a,s,f}^{k} + \eta} \right)^{\eta}\left( \frac{{Recap}_{p,r,y,\tau,a,s,f}^{k}}{{Recap}_{p,r,y,\tau,a,s,f}^{k} + \eta} \right)^{{ObsRecap}_{p,r,y,\tau,a,s,f}^{k}} \\
\end{matrix}
```

Here, $`\eta`$ represents the estimated overdispersion parameter for
tagging data.

Under release conditioned dynamics, both recaptured and non-recaptured
states are fit to. Proportions of observed
($`{PObsRecap}_{p,r,y,\tau,a,s,f}^{k}`$) and expected recaptured
($`{PRecap}_{p,r,y,\tau,a,s,f}^{k})`$ individuals are given by:

``` math
\begin{matrix}
{PObsRecap}_{p,r,y,\tau,a,s,f}^{k} = \frac{{ObsRecap}_{p,r,y,\tau,a,s,f}^{k}}{{InitTag}^{k}} \\
\end{matrix}
```

``` math
{PRecap}_{p,r,y,\tau,a,s,f}^{k} = \frac{{Recap}_{p,r,y,\tau,a,s,f}^{k}}{{InitTag}^{k}}
```

$`{InitTag}^{k}`$ denotes the total tags released for a given tag cohort
(combination of release region, year, and season). Non-recaptured states
can then be written as:

``` math
\begin{matrix}
{PObsNonRecap}^{k} = 1 - \sum_{p}^{}{\sum_{r}^{}{\sum_{y}^{}{\sum_{\tau}^{}{\sum_{a}^{}{\sum_{s}^{}{\sum_{f}^{}{PObsRecap}_{p,r,y,\tau,a,s,f}^{k}}}}}}} \\
\end{matrix}
```

``` math
{PNonRecap}^{k} = 1 - \sum_{p}^{}{\sum_{r}^{}{\sum_{y}^{}{\sum_{\tau}^{}{\sum_{a}^{}{\sum_{s}^{}{\sum_{f}^{}{PRecap}_{p,r,y,\tau,a,s,f}^{k}}}}}}}
```

where $`{PObsNonRecap}^{k}`$ and $`{PNonRecap}^{k}`$ are the observed
and expected non-recaptured states, respectively. These states are then
combined into a single vector of observed and expected values:

``` math
\begin{matrix}
\mathbf{O}_{Tagging}^{k} = \left\{ \mathbf{PObsReca}\mathbf{p}^{k},{PObsNonRecap}^{k} \right\} \\
\end{matrix}
```

``` math
\mathbf{E}_{Tagging}^{k} = \{\mathbf{PReca}\mathbf{p}^{k},{PNonRecap}^{k}\}
```

If a Multinomial likelihood is assumed for release conditioned dynamics,
this is given by:

``` math
\begin{matrix}
\ell\left( {ObsRecap}^{k} \right) = {\lambda_{\text{Tagging}}InitTag}^{k}\prod_{i}^{}\left( E_{i,Tagging}^{k} \right)^{O_{i,Tagging}^{k}} \\
\end{matrix}
```

Here, the subscript $`i`$ is used to generically denote a given element.
If a Dirichlet-multinomial with released-condition dynamics was assumed,
the tagging likelihood would be written as:

``` math
\begin{matrix}
\ell\left( {ObsRecap}^{k} \right) = \\
\lambda_{\text{Tagging}} \cdot \frac{\Gamma\left( {InitTag}^{k}\  + 1 \right)}{{InitTag}^{k}\  \cdot O_{i,Tagging}^{k} + 1} \cdot \frac{\Gamma\left( {InitTag}^{k}\ \eta \right)}{\text{Γ(}{InitTag}^{k}\text{+}{InitTag}^{k}\eta\text{)}} \cdot \\
\prod_{i}^{}\frac{\Gamma({InitTag}^{k} \cdot O_{i,Tagging}^{k} + {InitTag}^{k} \cdot \eta \cdot E_{i,Tagging}^{k})}{{InitTag}^{k} \cdot \eta \cdot E_{i,Tagging}^{k}} \\
\end{matrix}
```

The $`\eta`$ parameter in the Dirichlet-multinomial likelihood
represents the overdispersion parameter for tagging data. Here, the
gamma terms of an element with no observed recaptures cancel, such that
the product is taken over elements with a recapture and the
non-recaptured state. Expected proportions are still computed across all
elements, such that an element with no observed recaptures is still fit.

Under recapture-conditioned dynamics, tag shedding, tag induced
mortality, and tag reporting rates are assumed to be spatially-invariant
and do not need to be estimated, given that these terms cancel out in
the denominator (McGarvey and Feenstra, 2002). Unlike
release-conditioned dynamics, assuming recaptured-conditioned processes
does not require fitting to non-recaptured states. Thus, the observed
and expected recaptured proportions can be written as:

``` math
{\begin{matrix}
{PObsRecap}_{p,r,y,\tau,a,s,f}^{k} = \frac{{ObsRecap}_{p,r,y,\tau,a,s,f}^{k}}{\sum_{p}^{}{\sum_{r}^{}{\sum_{a}^{}{\sum_{s}^{}{ObsRecap}_{p,r,y,\tau,a,s,f}^{k}}}}} \\
\end{matrix}
}{{PRecap}_{p,r,y,\tau,a,s,f}^{k} = \frac{{Recap}_{p,r,y,\tau,a,s,f}^{k}}{\sum_{p}^{}{\sum_{r}^{}{\sum_{a}^{}{\sum_{s}^{}{Recap}_{p,r,y,\tau,a,s,f}^{k}}}}}}
```

where recapture probabilities are normalized by the total number of
recaptures across populations, regions, ages, and sexes in a given year
and season. A tag cohort with no recaptures in a given year and season
does not contribute to the likelihood. If a Dirichlet-multinomial is
assumed, the gamma terms of elements with no observed recaptures
similarly cancel.

### Lognormal Bias Corrections

A deviation on the log scale with variance $`v`$ satisfies

``` math
E\left\lbrack \exp(\varepsilon) \right\rbrack = \exp\left( \mu + \frac{v}{2} \right)
```

where $`\mu`$ is its mean. Thus, the quantity the deviation multiplies
keeps its mean only when $`\mu = -v/2`$, while $`\mu = 0`$ gives a
median unbiased deviation.

#### Which variance $`v`$ is

Here, $`v`$ is the marginal variance of the deviation:

| Process | marginal variance $`v`$ |
|----|----|
| independent | $`\sigma^{2}`$ |
| autoregressive over one dim, correlation $`\rho`$ | $`\sigma^{2}/(1 - \rho^{2})`$ |
| separable over two dims, correlations $`\rho_{1},\rho_{2}`$ | $`\sigma^{2}/\left\lbrack (1 - \rho_{1}^{2})(1 - \rho_{2}^{2}) \right\rbrack`$ |
| parameterized on the marginal variance directly | $`\sigma^{2}`$ |
| a random walk | none, so no correction is defined |
| an arbitrary Gaussian field with precision $`\mathbf{Q}`$ | the diagonal of $`\mathbf{Q}^{-1}`$, one value per cell |

#### The process error side (`bias_correct_pe`)

For the numbers-at-age state, the deviation is

``` math
\eta_{p,r,y,\tau,a,s} = \ln N_{p,r,y,\tau,a,s} - \ln\widehat{N}_{p,r,y,\tau,a,s}
```

where $`\widehat{N}`$ is the deterministic prediction. Under
`bias_correct_pe = "all"`, $`\eta`$ is centered on $`-v/2`$, so the
state keeps the mean of its prediction. The same switch applies to
recruitment (under `"rec"`, the default, and `"all"`) and the initial
age deviations. The bias ramp only scales the recruitment correction,
and only for independent recruitment deviations.

#### The observation side (`bias_correct_oe`)

With `bias_correct_oe` on, the prediction of a lognormal observation is
its mean rather than its median:

``` math
-\log L = \frac{1}{2}\log\left( 2\pi\sigma^{2} \right) + \frac{\left\lbrack \log(O) - \log(P) + \frac{\sigma^{2}}{2} \right\rbrack^{2}}{2\sigma^{2}}
```

where $`O`$ is the observation, $`P`$ is the prediction and $`\sigma`$
is the observation standard deviation (log scale). This applies to every
data source fit lognormally.

### Parameter Priors and Process Error Penalties

#### Parameter Priors

Considering the complexity of integrated population models, several
priors can be specified to help inform the estimation of parameters by
providing additional knowledge. Priors can currently be specified for
natural mortality, fishery and survey catchability, fishery and survey
selectivity, steepness, recruitment population scale ($`R_0`$) and
proportions, stray rates, movement rates, and tag reporting rates.

##### Natural Mortality

In the case of natural mortality, a lognormal prior is utilized:

``` math
\begin{matrix}
P\left( \log\left( \text{NatMort}_{p,r,y,a,s} \right) \right) = \frac{1}{\sqrt{2\pi\sigma_{p,r,y,a,s}^{2\ (Natmort)}}\,}\exp\left( - \frac{\left\lbrack \log\left( \text{NatMort}_{p,r,y,a,s} \right) - log\left( \mu_{p,r,y,a,s}^{\text{(NatMort)}} \right) \right\rbrack^{2}}{2\sigma_{p,r,y,a,s}^{2\ (Natmort)}} \right) \\
\end{matrix}
```

where the variance of the prior is given by
$`\sigma_{p,r,y,a,s}^{2\ (Natmort)}`$, and
$`\mu_{p,r,y,a,s}^{\text{(NatMort)}}`$ denotes the prior mean.

##### Fishery and Survey Catchability

For fishery and survey catchability, a lognormal prior can also be
specified:

``` math
\begin{matrix}
P\left( \log\text{(}q_{r,y,j}\text{)} \right) = \frac{1}{\sqrt{2\pi\sigma_{r,y,j}^{2\ (qPrior)}}\,}\exp\left( - \frac{\left\lbrack \log\left( q_{r,y,j} \right) - log\left( \mu_{r,y,j}^{\text{(qPrior)}} \right) \right\rbrack^{2}}{2\sigma_{r,y,j}^{2\ (qPrior)}} \right) \\
\end{matrix}
```

where $`j`$ here represents either a fishery or survey fleet,
$`\sigma_{r,y,j}^{2\ (qPrior)}`$ is the variance of the prior, and
$`\mu_{r,y,j}^{\text{(qPrior)}}`$ indicates the prior mean for
catchability.

##### Fishery and Survey Selectivity

In general, selectivity priors can be utilized to serve as regularizing
priors to facilitate stable parameter estimation (Monnahan, 2024). These
priors are assumed to be lognormal and are applied to the selectivity
parameters themselves:

``` math
\begin{matrix}
P\left( \log\left( \theta_{r,p,y,s,j} \right) \right) = \frac{1}{\sqrt{2\pi{\sigma^{2}}_{r,p,y,s,j}^{\text{(Sel)}}}\,}\exp\left( - \frac{\left\lbrack \ln\left( \theta_{r,p,y,s,j} \right) - ln\left( \mu_{r,p,y,s,j}^{\text{(Sel)}} \right) \right\rbrack^{2}}{2{\sigma^{2}}_{r,p,y,s,j}^{\text{(Sel)}}} \right) \\
\end{matrix}
```

where $`\theta_{r,p,y,s,j}`$ is a selectivity parameter for a given
functional form specified, $`{\sigma^{2}}_{r,p,y,s,j}^{\text{(Sel)}}`$
is the prior variance, and $`\mu_{r,p,y,s,j}^{\text{(Sel)}}`$ is the
prior mean for the specific selectivity parameter.

A centering penalty can also be applied jointly to a named set of
log-scale selectivity parameters $`\mathcal{P}`$ (`Use__selex_penalty`):

``` math
P_{\text{SelCenter}} = w\left\lbrack \log\left( \frac{1}{|\mathcal{P}|}\sum_{i \in \mathcal{P}}\exp\left( \theta_{i} \right) \right) \right\rbrack^{2}
```

which pushes the mean selectivity of the set toward one (e.g., to set
the scale of `"nonparlog"` selectivity).

##### Steepness

If a stock-recruit relationship is assumed (Beverton-Holt or Ricker),
priors for steepness can be specified. Currently, a scaled beta prior
(bounded between 0.2 and 1 by default) can be invoked:

``` math
{\begin{matrix}
a_{p,r}^{(h)} = \left( \frac{\mu_{p,r}^{\text{(}\text{h}\text{)}} - 0.2}{1 - 0.2} \right)\left( \frac{\sigma_{p,r}^{(h)}}{1 - 0.2} \right)^{2} \\
\end{matrix}
}{b_{p,r}^{(h)} = \left\lbrack 1 - \ \left( \frac{\mu_{p,r}^{\text{(}\text{h}\text{)}} - 0.2}{1 - 0.2} \right) \right\rbrack\left\lbrack \left( \frac{\sigma_{p,r}^{(h)}}{1 - 0.2} \right)^{2} \right\rbrack
}{P\left( h_{p,r} \right) = \frac{\Gamma\left( a_{p,r}^{(h)} \right)\Gamma\left( b_{p,r}^{(h)} \right)}{\Gamma\left( a_{p,r}^{(h)} + b_{p,r}^{(h)} \right)}h_{p,r}^{a - 1}\left( 1 - h_{p,r} \right)^{b - 1}}
```

Here, $`a_{p,r}^{(h)}`$ and $`b_{p,r}^{(h)}`$ are parameters of the beta
distribution, $`\mu_{p,r}^{\text{(}\text{h}\text{)}}`$ is the prior mean
steepness for a given population and region (bounded between 0.2 and 1)
while $`\sigma_{p,r}^{(h)}`$ is the standard deviation for these priors.

The bounds of the beta can be changed with the optional `lb` and `ub`
columns of the prior table.

##### Recruitment Proportions

Regional recruitment is derived by apportioning a global recruitment
parameter using regional recruitment proportions for each population
(i.e., $`\mu_p^{\text{Rec}} \cdot \zeta_{p,r}`$). Here, $`\zeta_{p,r}`$
is derived via a multinomial logit transformation and Dirichlet priors
can be used to help constrain estimation:

``` math
\begin{matrix}
P\left( \mathbf{\zeta}_p \right) = \frac{\Gamma\left( \sum_{r}^{n_{r}}\alpha_{p,r} \right)}{\prod_{r}^{n_{r}}{\Gamma(\alpha_{p,r})}}\prod_{r = 1}^{n_{r}}\zeta_{p,r}^{\alpha_{p,r} - 1} \\
\end{matrix}
```

$`\mathbf{\zeta}_p = \{\zeta_{p,1},\zeta_{p,2},\ldots,\zeta_{p,n_{r}}\}`$
are the estimated recruitment proportions across regions for population
$`p`$, and $`\alpha_{p,r}`$ is the concentration parameter governing the
spread of the Dirichlet distribution. Similarly, seasonal recruitment
proportions $`\chi_{p,\tau}`$ can be constrained with Dirichlet priors
when estimated. When $`RecLag = 0`$, the prior is only evaluated over
seasons $`\tau^{spawn},\ldots,n_\tau`$. The proportions of populations
on one stock-recruit curve, $`\pi_p`$, can also have a Dirichlet prior.

##### R0

A lognormal prior can be placed on $`R_0`$ for any population:

``` math
P\left(\ln R_{0,p}\right) = \frac{1}{\sigma_p^{(R_0)}\sqrt{2\pi}}\exp\left(-\frac{\left(\ln R_{0,p} - \ln \mu_p^{(R_0)}\right)^2}{2\left(\sigma_p^{(R_0)}\right)^2}\right)
```

where $`\mu_p^{(R_0)}`$ is the prior mean on the natural scale and
$`\sigma_p^{(R_0)}`$ is the standard deviation on the log scale.

##### Stray Rates

When stray rates are estimated ($`n_p > 1`$ and
`use_fixed_stray_rate = 0`), a standard beta prior can be applied to
regularize estimation. The prior is parameterized via method-of-moments
in terms of a mean and standard deviation:

``` math
\kappa_{p,b}^{(\phi)} = \frac{\mu_{p,b}^{(\phi)}\left(1 - \mu_{p,b}^{(\phi)}\right)}{\left(\sigma_{p,b}^{(\phi)}\right)^{2}} - 1
```

``` math
a_{p,b}^{(\phi)} = \mu_{p,b}^{(\phi)} \cdot \kappa_{p,b}^{(\phi)}
```

``` math
b_{p,b}^{(\phi)} = \left(1 - \mu_{p,b}^{(\phi)}\right) \cdot \kappa_{p,b}^{(\phi)}
```

where $`\kappa_{p,b}^{(\phi)}`$ is the concentration parameter. The
stray rate is numerically stabilized by squishing the logistic transform
away from the boundaries:

``` math
\tilde{\phi}_{p,b} = \epsilon + (1 - 2\epsilon) \cdot \text{logistic}\left(\phi_{p,b}^{}\right)
```

where $`\phi_{p,b}^{}`$ is the logit-scale parameter and $`\epsilon`$ is
a small constant (e.g. $`10^{-4}`$) ensuring
$`\tilde{\phi}_{p,b} \in (\epsilon, 1-\epsilon)`$. The prior is then:

``` math
P\left(\tilde{\phi}_{p,b}\right) = \frac{\Gamma\left(a_{p,b}^{(\phi)} + b_{p,b}^{(\phi)}\right)}{\Gamma\left(a_{p,b}^{(\phi)}\right)\Gamma\left(b_{p,b}^{(\phi)}\right)}\tilde{\phi}_{p,b}^{a_{p,b}^{(\phi)} - 1}\left(1 - \tilde{\phi}_{p,b}\right)^{b_{p,b}^{(\phi)} - 1}
```

where $`\sigma_{p,b}^{(\phi)}`$ is the literal standard deviation of the
Beta distribution and must satisfy
$`\sigma_{p,b}^{(\phi)} < \sqrt{\mu_{p,b}^{(\phi)}\left(1 - \mu_{p,b}^{(\phi)}\right)}`$
to ensure $`\kappa_{p,b}^{(\phi)} > 0`$. Because stray rates are
generally not identifiable from fisheries data alone, this prior serves
primarily as a regularizing constraint rather than an informative prior,
and tight values of $`\sigma_{p,b}^{(\phi)}`$ are recommended. Note that
when $`\sigma_{p,b}^{(\phi)}`$ is large relative to
$`\mu_{p,b}^{(\phi)}(1 - \mu_{p,b}^{(\phi)})`$, $`a`$ and $`b`$ approach
zero and the Beta density becomes U-shaped, placing mass near 0 and 1.
In this regime numerical instability can occur during optimization,
which is why $`\tilde{\phi}_{p,b}`$ is squished away from the boundaries
via the $`\epsilon`$ transformation.

##### Movement

Likewise, priors on movement values can be assumed to arise from a
Dirichlet process:

``` math
\begin{matrix}
P\left( \mathbf{M}_{p,.,k,y,\tau,a,s} \right) = \frac{\Gamma\left( \sum_{r}^{n_{r}}c_{p,r,k,y,\tau,a,s} \right)}{\prod_{r}^{n_{r}}{\Gamma\left( c_{p,r,k,y,\tau,a,s} \right)}}\prod_{r = 1}^{n_{r}}M_{p,r,k,y,\tau,a,s}^{c_{p,r,k,y,\tau,a,s} - 1} \\
\end{matrix}
```

where $`r`$ is the origin region, $`k`$ is the destination, and
$`c_{p,r,k,y,\tau,a,s}`$ are the concentration parameters that control
the Dirichlet distribution.

For CTMC movement, the prior is evaluated on the annual fractions from
the generator,

``` math
\mathbf{m}_{p,r,\cdot,y,\tau,a,s} = \left\lbrack \exp\left( \dot{\mathbf{Q}}_{p,y,\tau,a,s} \right) \right\rbrack_{r,\cdot}
```

(i.e., at $`\Delta t = 1`$), so a fixed $`\mathbf{c}`$ does not become a
stronger constraint as the number of seasons increases.

With $`\mathbf{c}`$ as the concentration vector of one origin region and
$`n_{r}`$ as the number of regions:

``` math
\text{mode}_{k} = \frac{c_{k} - 1}{\sum_{j} c_{j} - n_{r}}\ \ (c_{k} > 1), \qquad \text{mean}_{k} = \frac{c_{k}}{\sum_{j} c_{j}}, \qquad \kappa = \sum_{j} c_{j} - n_{r}
```

where $`\kappa`$ is the number of prior pseudo-observations. Note that
$`\mathbf{c} = \mathbf{1}`$ gives a uniform density over the simplex,
while $`\mathbf{c} = c\mathbf{1}`$ with $`c > 1`$ centers the prior on
equal movement among regions (which is informative).

##### Tag Reporting Rates

Two types of priors can be specified for tag reporting rates. In
particular, a symmetric beta distribution is applied:

``` math
\begin{matrix}
P\left( \beta_{r,y,f} \right) = \left( \beta_{r,y,f} + 1e - 4 \right)^{\sigma_{r,y,f}^{(\beta)}}\left( 1 - \beta_{r,y,f} + 1e - 4 \right)^{\sigma_{r,y,f}^{(\beta)}} \\
\end{matrix}
```

Here, $`\sigma_{r,y,f}^{(\beta)}`$ determines the scale of the tag
reporting parameter and determines how strongly to penalize estimates
when they approach the bounds of $`\lbrack 0,1\rbrack`$. Smaller values
of $`\sigma_{r,y,f}^{(\beta)}`$ result in larger penalties, and vice
versa.

Tag reporting rate priors can also be specified as a standard beta
distribution, parameterized via method-of-moments in terms of a mean and
standard deviation:

``` math
\kappa_{r,f}^{(\beta)} = \frac{\mu_{r,y,f}^{(\beta)}\left(1 - \mu_{r,y,f}^{(\beta)}\right)}{\left(\sigma_{r,y,f}^{(\beta)}\right)^{2}} - 1
```

``` math
a_{r,f}^{(\beta)} = \mu_{r,y,f}^{(\beta)} \cdot \kappa_{r,f}^{(\beta)}
```

``` math
b_{r,f}^{(\beta)} = \left(1 - \mu_{r,y,f}^{(\beta)}\right) \cdot \kappa_{r,f}^{(\beta)}
```

``` math
P\left(\tilde{\beta}_{r,y,f}\right) = \frac{\Gamma\left(a_{r,f}^{(\beta)} + b_{r,f}^{(\beta)}\right)}{\Gamma\left(a_{r,f}^{(\beta)}\right)\Gamma\left(b_{r,f}^{(\beta)}\right)}\tilde{\beta}_{r,y,f}^{a_{r,f}^{(\beta)} - 1}\left(1 - \tilde{\beta}_{r,y,f}\right)^{b_{r,f}^{(\beta)} - 1}
```

where
$`\tilde{\beta}_{r,y,f} = \epsilon + (1 - 2\epsilon) \cdot \text{logistic}\left(\beta_{r,y,f}^{}\right)`$
is the numerically stabilized reporting rate with $`\beta_{r,y,f}^{}`$
the logit-scale parameter and $`\epsilon`$ a small constant
(e.g. $`10^{-4}`$). Here $`\sigma_{r,y,f}^{(\beta)}`$ is the literal
standard deviation of the Beta distribution and must satisfy
$`\sigma_{r,y,f}^{(\beta)} < \sqrt{\mu_{r,y,f}^{(\beta)}\left(1 - \mu_{r,y,f}^{(\beta)}\right)}`$
to ensure $`\kappa_{r,f}^{(\beta)} > 0`$. Note that when
$`\sigma_{r,y,f}^{(\beta)}`$ is large relative to
$`\mu_{r,y,f}^{(\beta)}(1 - \mu_{r,y,f}^{(\beta)})`$, $`a`$ and $`b`$
approach zero and the Beta density becomes U-shaped, placing mass near 0
and 1. In this case, numerical instability can occur during
optimization, which is why $`\tilde{\beta}_{r,y,f}`$ is squished away
from the boundaries via the $`\epsilon`$ transformation.

##### Prior Jacobians

The priors on steepness, stray rates, tag reporting rates, movement
rates, recruitment proportions and the `"par_normal"` selectivity rows
are on the natural scale of a parameter estimated on a log or logit
scale, so the density in the estimated parameter is

``` math
P\left( \theta \right) = P_{\phi}\left( g\left( \theta \right) \right)\left| \frac{dg\left( \theta \right)}{d\theta} \right|
```

where:

- $`\theta`$ is the estimated parameter, on the log or logit scale,
- $`g`$ is the transformation applied to it,
- $`\phi = g\left( \theta \right)`$ is the natural-scale value the prior
  is on,
- $`P_{\phi}`$ is the prior density, and
- $`\left| dg\left( \theta \right)/d\theta \right|`$ is the Jacobian of
  the transformation (the determinant of the matrix of derivatives when
  $`\phi`$ is a vector of proportions).

By default, the Jacobian is not included (as in a penalized likelihood
fit). For MCMC sampling, `prior_jacobian = 1` adds the log of the
Jacobian to the log prior:

| Transformation | $`\log\left| dg/d\theta \right|`$ |
|----|----|
| Log, $`\phi = e^{\theta}`$ (`"par_normal"` selectivity rows) | $`\theta`$ |
| Steepness, $`h = 0.2 + 0.8 \cdot \text{logistic}\left( \theta \right)`$ | $`\log\left( h - 0.2 \right) + \log\left( 1 - h \right) - \log\left( 0.8 \right)`$ |
| Logit, $`p = \text{logistic}\left( \theta \right)`$ (tag reporting rate) | $`\log\left( p \right) + \log\left( 1 - p \right)`$ |
| Stray rate, $`\epsilon + \left( 1 - 2\epsilon \right) \cdot p`$ with $`p = \text{logistic}\left( \theta \right)`$ | $`\log\left( 1 - 2\epsilon \right) + \log\left( p \right) + \log\left( 1 - p \right)`$ |
| Multinomial logit over $`K`$ proportions $`p_{k}`$, the first with its logit at zero (recruitment proportions, unstructured movement) | $`\sum_{k \in E}{\log\left( p_{k} \right)} + \log\left( \sum_{k \notin E}{p_{k}} \right)`$ |

where $`E`$ is the set of proportions whose logits are estimated. Priors
on a realized selectivity value and the Dirichlet prior on CTMC movement
are not adjusted.

#### Process Error Penalties

In addition to priors, penalties are also utilized to aid in the
estimation of process errors (either penalized likelihood or integrating
random effects via Laplace Approximation are possible). Currently,
process errors can be specified to arise for initial age deviations,
recruitment, fishing mortality, discard mortality rate, fishery and
survey selectivity, and movement.

##### Initial Age Deviations

To estimate non-equilibrium initial age deviations, multiplicative
deviations can be specified:

``` math
\ell\left( \epsilon_{p,r,i}^{\text{Init}} \right) = \frac{1}{\sqrt{2\pi\sigma_{\text{Init}}^{2}}\,}\exp\left( - \frac{\left( \epsilon_{p,r,i}^{\text{Init}} - \mu^{\text{Init}} \right)^{2}}{2\sigma_{\text{Init}}^{2}} \right)
```

where deviations arise from a normal distribution with variance
$`\sigma_{\text{Init}}^{2}`$. The penalty mean $`\mu^{\text{Init}}`$ is
set by `InitDevs_pen_center`, where `"fixed"` (the default) uses the
prior mean, while `"own_mean"` uses the mean of the estimated
deviations. The penalty has its own weight $`\lambda^{\text{InitRec}}`$
(`Wt_Init_Rec`).

A deviation shared across sexes, regions, or ages (e.g.,
`InitDevs_spec = "est_shared_r"`) is penalized once, a shared age at its
first age, and only estimated cells are penalized (e.g., the plus group
under `InitDevs_ages = "no_plus"` is neither estimated nor penalized).
The penalty is turned off with `Use_InitDevs_pen = 0`, the default under
`InitDevs_type = "free"`. Sex-specific curves can also be penalized
against one another (`Use_init_sex_pen`):

``` math
\ell\left( \epsilon_{p,r,i,s}^{\text{Init}} - \epsilon_{p,r,i,1}^{\text{Init}} \right) = \frac{1}{\sqrt{2\pi\sigma_{\text{InitSex}}^{2}}\,}\exp\left( - \frac{\left( \epsilon_{p,r,i,s}^{\text{Init}} - \epsilon_{p,r,i,1}^{\text{Init}} \right)^{2}}{2\sigma_{\text{InitSex}}^{2}} \right), \quad s > 1
```

where $`\sigma_{\text{InitSex}}`$ is fixed.

##### Recruitment Deviations

Annual recruitment deviations can also be specified, where
multiplicative deviations are assumed:

``` math
\ell\left( \epsilon_{p,r,y}^{\text{Rec}} \right) = \frac{1}{\sqrt{2\pi}\sigma_{\text{Rec}}^{2}\,}\exp\left( - \frac{\left( \epsilon_{p,r,y}^{\text{Rec}} - \mu^{\text{Rec}} \right)^{2}}{2\sigma_{\text{Rec}}^{2}} \right)
```

with variance $`\sigma_{\text{Rec}}^{2}`$. As for initial age
deviations, `RecDevs_pen_center` sets the penalty mean
$`\mu^{\text{Rec}}`$ (`"fixed"`, the default, or `"own_mean"`).

`RecDevs_model` sets the process error the deviations follow, where the
density above is the independent case. Under `"rw"`, the deviations
follow a random walk,

``` math
\ell\left( \epsilon_{p,r,y}^{\text{Rec}} \right) = \left\{ \begin{matrix}
\frac{1}{\sqrt{2\pi\sigma_{0}^{2}}\,}\exp\left( - \frac{\left( \epsilon_{p,r,y}^{\text{Rec}} \right)^{2}}{2\sigma_{0}^{2}} \right),\ y = 1 \\
\frac{1}{\sqrt{2\pi\sigma_{\text{Rec}}^{2}}\,}\exp\left( - \frac{\left( \epsilon_{p,r,y}^{\text{Rec}} - \epsilon_{p,r,y-1}^{\text{Rec}} \right)^{2}}{2\sigma_{\text{Rec}}^{2}} \right),\ y > 1 \\
\end{matrix} \right.\ 
```

and under `"ar1"` they revert toward zero at rate $`\rho^{\text{Rec}}`$,

``` math
\ell\left( \epsilon_{p,r,y}^{\text{Rec}} \right) = \left\{ \begin{matrix}
\frac{1}{\sqrt{2\pi\sigma_{\text{Rec}}^{2}/(1 - (\rho^{\text{Rec}})^{2})}\,}\exp\left( - \frac{\left( \epsilon_{p,r,y}^{\text{Rec}} \right)^{2}\left( 1 - (\rho^{\text{Rec}})^{2} \right)}{2\sigma_{\text{Rec}}^{2}} \right),\ y = 1 \\
\frac{1}{\sqrt{2\pi\sigma_{\text{Rec}}^{2}}\,}\exp\left( - \frac{\left( \epsilon_{p,r,y}^{\text{Rec}} - \rho^{\text{Rec}}\epsilon_{p,r,y-1}^{\text{Rec}} \right)^{2}}{2\sigma_{\text{Rec}}^{2}} \right),\ y > 1 \\
\end{matrix} \right.\ 
```

where

- $`\epsilon_{p,r,y}^{\text{Rec}}`$ is the recruitment deviation for
  population $`p`$, region $`r`$ and year $`y`$ (log scale,
  `ln_RecDevs`),
- $`\sigma_{\text{Rec}}`$ is the recruitment standard deviation in year
  $`y`$ (`ln_sigmaR`, with an early and late value split at
  `sigmaR_switch`),
- $`\sigma_{0}`$ is the standard deviation in year one
  (`RecDevs_rw_init_sigma`, default 5), and
- $`\rho^{\text{Rec}} \in (-1, 1)`$ is the AR1 correlation for
  population $`p`$ and region $`r`$ (`RecDevs_rho`).

Only estimated deviations are penalized (a deviation mapped off in
`map$ln_RecDevs` stays at its value in the parameter list), and the
recruitment weight $`\lambda^{\text{Rec}}`$ (`Wt_Rec`) can also be an
array, so individual deviations can be down-weighted while still
estimated.

Deviations of the seasonal proportions, $`\epsilon_{p,y,\tau}^{\chi}`$,
take the same independent, random walk or AR1 forms over years for each
population and season (`rec_seas_prop_model`), with a mean of zero and
no bias correction. A random walk starts from zero, and an AR1 starts
from its stationary distribution. Deviations of the population
proportions, $`\epsilon_{p,y}^{\pi}`$, take the same forms for each
population (`rec_pop_prop_model`).

An optional penalty on the level of the recruitment series can also be
applied (`Use_rec_level_pen`):

``` math
\ell\left( \log R_{p,r,y} \right) = \frac{1}{\sqrt{2\pi\sigma_{\text{RecLevel}}^{2}}\,}\exp\left( - \frac{\left( \log R_{p,r,y} - \mu^{\text{RecLevel}} \right)^{2}}{2\sigma_{\text{RecLevel}}^{2}} \right)
```

over a chosen set of years (`rec_level_pen_yrs`), with
$`\mu^{\text{RecLevel}}`$ either the mean of the log series
(`"own_mean"`) or zero (`"fixed"`).

##### State-Space Numbers at Age

The process errors $`\eta_{p,r,y,a,s}`$ from the State-Space Numbers at
Age section are given a zero-mean Gaussian prior with a correlation that
factors across dimensions:

``` math
\text{Corr}\left( \eta_{p,r,y,a,s},\ \eta_{p',r',y',a',s'} \right)
= C^{\text{pop}}_{p p'}\; C^{\text{reg}}_{r r'}\; C^{\text{seas}}_{k k'}\; R^{ay}_{(y,a),(y',a')}\; C^{\text{sex}}_{s s'}
```

with standard deviation $`\sigma^{\text{NAA}}`$, where each factor is a
correlation matrix. With $`w_{p,r} \in \{0, 1\}`$ as the cells the state
is estimated for (e.g., under natal homing, a population may never reach
a region), the prior is taken over those cells only,

``` math
\ell\left( \boldsymbol{\eta} \right) = \sum_{p,r,y,k,a,s} w_{p,r}\,
\log \phi\!\left( \eta_{p,r,y,k,a,s} ; 0, \sigma^{\text{NAA}}_{p,r,y,k,a,s} \right)
```

where $`\phi`$ is the normal density.

The age and year correlation $`R^{ay}`$ is chosen with `NAA_re`, with
$`\rho_a`$, $`\rho_y`$ and $`\rho_c`$ as the age, year and cohort
correlations:

| `NAA_re` | $`R^{ay}`$ | parameters |
|:---|:---|:---|
| `"iid"` | identity | none |
| `"1dar1_a"` | $`\rho_a^{\lvert a - a' \rvert}`$, years independent | $`\rho_a`$ |
| `"1dar1_y"` | $`\rho_y^{\lvert y - y' \rvert}`$, ages independent | $`\rho_y`$ |
| `"2dar1"` | the product of the two | $`\rho_a,\ \rho_y`$ |
| `"3dcond"`, `"3dmarg"` | Gaussian Markov random field over age, year and cohort | $`\rho_a,\ \rho_y,\ \rho_c`$ |

The population, region, season and sex correlations are set with
`NAA_re_pop`, `NAA_re_region`, `NAA_re_season` and `NAA_re_sex`, each
either the identity or unstructured. The standard deviation
$`\sigma^{\text{NAA}}`$ is blocked with the `NAA_sigma_*blk_spec`
arguments (only `"iid"` allows it to vary over years or ages). The full
covariance is then

``` math
\boldsymbol{\Sigma} = \left( \sigma^{\text{NAA}} \right)^{2}
\left( \mathbf{C}^{\text{sex}} \otimes \mathbf{R}^{a} \otimes \mathbf{R}^{y}
\otimes \mathbf{C}^{\text{reg}} \otimes \mathbf{C}^{\text{pop}} \right)
```

where the factors are in the reverse of the array’s dimension order. For
example, with two regions, three ages (2 to 4), three years (1995 to
1997), `NAA_re = "2dar1"`, `NAA_re_region = "us"`, $`\rho_a = 0.6`$,
$`\rho_y = 0.3`$, $`\rho_r = 0.5`$ and $`\sigma^{\text{NAA}} = 0.4`$:

``` math
\mathbf{R}^{a} = \begin{bmatrix} 1 & 0.6 & 0.36 \\ 0.6 & 1 & 0.6 \\ 0.36 & 0.6 & 1 \end{bmatrix},
\quad
\mathbf{R}^{y} = \begin{bmatrix} 1 & 0.3 & 0.09 \\ 0.3 & 1 & 0.3 \\ 0.09 & 0.3 & 1 \end{bmatrix},
\quad
\mathbf{C}^{\text{reg}} = \begin{bmatrix} 1 & 0.5 \\ 0.5 & 1 \end{bmatrix}
```

and the full covariance is

``` math
\boldsymbol{\Sigma} = 0.4^{2}\left( \mathbf{R}^{a} \otimes \mathbf{R}^{y} \otimes \mathbf{C}^{\text{reg}} \right)
```

and the correlation between the age-3 process error in region 1 in 1995
and the age-4 process error in region 2 in 1996 is

``` math
\text{Corr}\left( \eta_{1,1995,3},\ \eta_{2,1996,4} \right)
= \underbrace{0.5}_{\text{regions}} \times \underbrace{0.6^{\lvert 3-4 \rvert}}_{\text{ages}}
\times \underbrace{0.3^{\lvert 1995-1996 \rvert}}_{\text{years}} = 0.09
```

##### Initial Recruitment Offset

When the initial age structure has its own recruitment level
(`use_rinit = 1`), that level can be penalized toward
$`\mu_{p}^{\text{Rec}}`$ (`Use_rinit_pen`):

``` math
L_{\text{RecInit}} = - \sum_{p = 1}^{n_{p}}\log\left\lbrack \phi\left( \log\mu_{p}^{\text{RecInit}} - \log\mu_{p}^{\text{Rec}};\ 0,\ \sigma_{\text{RecInit}} \right) \right\rbrack
```

Given that an equilibrium recruitment represents an average over several
years, $`\sigma_{\text{RecInit}}`$ should generally be smaller than
$`\sigma_{R}`$.

##### Stock-Recruit Residual

When a stock-recruit curve is used as a penalty (`sr_penalty`), the log
residual enters the objective function as:

``` math
\ell\left( \xi_{p,r,y}^{\text{SR}} \right) = \frac{1}{\sqrt{2\pi\sigma_{\text{SR}}^{2}}\,}\exp\left( - \frac{\left( \xi_{p,r,y}^{\text{SR}} \right)^{2}}{2\sigma_{\text{SR}}^{2}} \right)
```

where $`\sigma_{\text{SR}}`$ (`sr_pen_sigma`) is fixed, summed over the
years in `sr_pen_yrs` (by default, every year with a lagged spawning
biomass). When populations or regions share a recruitment deviation
(`RecDevs_spec`), the penalty is averaged over those that share it, so
each deviation is penalized once.

##### Fishing Mortality Deviations

Fishing mortality deviations are multiplicative deviations about a mean
rate, with one of three process error structures set by `Fdev_model`:
independent (`"iid"`), random walk (`"rw"`), or first-order
autoregressive (`"ar1"`). In all three, the penalty is only evaluated
for region, season, and fleet combinations with observed catch (i.e.,
$`\text{UseCatch}_{r,y,\tau,f} = 1`$ or any
$`\text{UseCatch\_pop}_{p,r,y,\tau,f} = 1`$).

###### IID

``` math
\ell\left( \epsilon_{r,y,\tau,f}^{\text{Fsh}} \right) = \frac{1}{\sqrt{2\pi\sigma_{r,\tau,f,\text{Fsh}}^{2}}\,}\exp\left( - \frac{\left( \epsilon_{r,y,\tau,f}^{\text{Fsh}} - \mu^{\text{Fsh}} \right)^{2}}{2\sigma_{r,\tau,f,\text{Fsh}}^{2}} \right)
```

Fishing mortality deviations are assumed to arise from a normal
distribution with variance $`\sigma_{r,\tau,f,\text{Fsh}}^{2}`$. The
penalty mean $`\mu^{\text{Fsh}}`$ is either zero
(`Fdev_pen_center = "fixed"`, the default) or the mean of the estimated
deviations (`"own_mean"`). Note that `"own_mean"` with an estimated mean
can leave $`\mu_{r,\tau,f}^{\text{Fsh}}`$ and the level of the
deviations unidentified (setup warns when this is the case), which
`ln_F_mean_spec = "fix"` avoids.

###### Random Walk

With $`y'`$ as the previous catch-active year and $`d = y - y'`$ as the
number of years between them (e.g., for a fishery that closes for
several years), the random walk variance is inflated by $`d`$:

``` math
\ell\left( \epsilon_{r,y,\tau,f}^{\text{Fsh}} \right) = \left\{ \begin{matrix}
\frac{1}{\sqrt{2\pi \cdot 5^{2}}\,}\exp\left( - \frac{\left( \epsilon_{r,y,\tau,f}^{\text{Fsh}} \right)^{2}}{2 \cdot 5^{2}} \right),\ y\ \text{is the first catch-active year} \\
\frac{1}{\sqrt{2\pi d\sigma_{r,\tau,f,\text{Fsh}}^{2}}\,}\exp\left( - \frac{\left( \epsilon_{r,y,\tau,f}^{\text{Fsh}} - \epsilon_{r,y',\tau,f}^{\text{Fsh}} \right)^{2}}{2d\sigma_{r,\tau,f,\text{Fsh}}^{2}} \right),\ \text{otherwise} \\
\end{matrix} \right.\ 
```

so no deviations are estimated for closed years.

###### AR1

The AR1 form also estimates a correlation
$`\rho_{r,\tau,f,\text{Fsh}} \in (-1,1)`$ (`Fdev_rho`), where the first
catch-active year is drawn from the stationary distribution:

``` math
\ell\left( \epsilon_{r,y,\tau,f}^{\text{Fsh}} \right) = \left\{ \begin{matrix}
\frac{1}{\sqrt{2\pi\sigma_{r,\tau,f,\text{Fsh}}^{2}/\left(1 - \rho_{r,\tau,f,\text{Fsh}}^{2}\right)}\,}\exp\left( - \frac{\left(1 - \rho_{r,\tau,f,\text{Fsh}}^{2}\right)\left( \epsilon_{r,y,\tau,f}^{\text{Fsh}} \right)^{2}}{2\sigma_{r,\tau,f,\text{Fsh}}^{2}} \right),\ y\ \text{is the first catch-active year} \\
\frac{1}{\sqrt{2\pi V_{d}}\,}\exp\left( - \frac{\left( \epsilon_{r,y,\tau,f}^{\text{Fsh}} - \rho_{r,\tau,f,\text{Fsh}}^{d}\epsilon_{r,y',\tau,f}^{\text{Fsh}} \right)^{2}}{2V_{d}} \right),\ \text{otherwise} \\
\end{matrix} \right.\ 
```

where
``` math
V_{d} = \sigma_{r,\tau,f,\text{Fsh}}^{2}\sum_{i = 0}^{d - 1}{\rho_{r,\tau,f,\text{Fsh}}^{2i}} = \sigma_{r,\tau,f,\text{Fsh}}^{2}\frac{1 - \rho_{r,\tau,f,\text{Fsh}}^{2d}}{1 - \rho_{r,\tau,f,\text{Fsh}}^{2}}
```
is the variance over the gap of $`d`$ years.

##### Discard Mortality Rate Deviations

Discard mortality rate deviations are penalized analogously on the logit
scale:

``` math
\ell\left( \epsilon_{r,y,\tau,f}^{\delta} \right) = \frac{1}{\sqrt{2\pi{\sigma_{r,\tau,f}^{2}}_{\delta}}\,}\exp\left( - \frac{\left( \epsilon_{r,y,\tau,f}^{\delta} \right)^{2}}{2{\sigma_{r,\tau,f}^{2}}_{\delta}} \right)
```

where $`{\sigma_{r,\tau,f}^{2}}_{\delta}`$ is the variance of the
discard mortality rate deviations. The penalty is only applied in years
and fleets where discard data are available.

##### Fishery and Survey Selectivity

A variety of process error parameterizations can be specified for
fishery and survey selectivity. Across all parameterizations,
multiplicative deviations are assumed. In the most basic case, iid
deviations can be assumed to vary about a parameter on a given
selectivity functional form:

``` math
\ell\left( \epsilon_{r,y,i,s,j}^{\text{Sel}} \right) = \frac{1}{\sqrt{2\pi\sigma_{r,i,s,j,Sel}^{2}}\,}\exp\left( - \frac{\left( \epsilon_{r,y,i,s,j}^{\text{Sel}} \right)^{2}}{2\sigma_{r,i,s,j,Sel}^{2}} \right)
```

where $`\epsilon_{r,y,i,s,j}^{\text{Sel}}`$ are selectivity deviations
about a given parameter for region $`r`$, year $`y`$, parameter $`i`$,
sex $`s`$, and fleet $`j`$. Deviations are assumed to have a mean of 0
and a variance of $`\sigma_{r,i,s,j,Sel}^{2}`$, constrained by a normal
distribution.

Extending the iid case, random walk selectivity deviations can also be
specified about a given parameter, assuming a normal distribution:

``` math
\ell\left( \epsilon_{r,y,i,s,j}^{\text{Sel}} \right) = \left\{ \begin{matrix}
\frac{1}{\sqrt{2\pi \cdot \sigma_{0,j}^{2}}\,}\exp\left( - \frac{\left( \epsilon_{r,y = 1,i,s,j}^{\text{Sel}} \right)^{2}}{2\sigma_{0,j}^{2}} \right),\ if\ y = 1 \\
\frac{1}{\sqrt{2\pi\sigma_{r,i,s,j,Sel}^{2}}\,}\exp\left( - \frac{\left( \epsilon_{r,y,i,s,j}^{\text{Sel}} - \epsilon_{r,y - 1,i,s,j}^{\text{Sel}} \right)^{2}}{2\sigma_{r,i,s,j,Sel}^{2}} \right),\ if\ y > 1 \\
\end{matrix} \right.\ 
```

where the first-year deviations have their own standard deviation
$`\sigma_{0,j}`$ (`sel_rw_init_sigma`, default 5). Following the first
year, process error deviations follow a random walk process with a mean
conditional on the previous year’s value
($`\epsilon_{r,y - 1,i,s,j}^{\text{Sel}}`$) and a variance of
$`\sigma_{r,i,s,j,Sel}^{2}`$.

Each fleet’s process error is also scaled by a weight
$`\lambda_{j}^{\text{SelPE}}`$ (`fishsel_pe_wt`, `retsel_pe_wt`,
`srvsel_pe_wt`; default 1), and a deviation shared over regions or
fleets is penalized once. The bin-override deviations
(`cont_tv_sel_bin_devs`) use the same iid or random walk forms.

In addition to being constrained by a normal distribution, both iid and
random walk cases have an optional additional smoothness penalty
applied:

``` math
P_{SelYrSmooth} = \sum_{r = 1}^{n_{r}}{\sum_{j = 1}^{n_{j}}{\sum_{s = 1}^{n_{s}}{\sum_{y = 2}^{n_{y}}{\sum_{i = 1}^{n_{i}}\left( \epsilon_{r,y,i,s,j}^{\text{Sel}}- \epsilon_{r,y - 1,i,s,j}^{\text{Sel}} \right)^{2}}}}}
```

Additionally, semi-parametric deviations can also be specified. In
total, there are three options that can be utilized, two of which allow
age, year, and cohort correlations, while one allows for only age or
length and year correlations. In the case where age, year, and cohort
correlations are specified (note that this is only possible when
age-based selectivity is specified), marginal stationary variance and a
conditional non-stationary variance can be invoked. The following
equations describe the conditional variance version:

``` math
\mathbf{\epsilon}_{r,s,j}^{\text{Sel}}\mathbf{=}vec\left( \epsilon_{r,y,a,s,j}^{\text{Sel}} \right)
```

where we vectorize the selectivity deviations across its year and age
dimensions. These deviations are then assumed to arise from a
multivariate normal distribution (or Gaussian Markov Random Field) with
a covariance matrix ($`\mathbf{\Sigma} = \mathbf{Q}^{- 1}`$) determined
by:

``` math
\begin{matrix}
\text{Q} = \left( \text{I} - \left( \text{B} \right)^{T} \right)\mathbf{\Omega}\left( \text{I} - \text{B} \right) \\
\text{diag}\left( \mathbf{\Omega} \right) = \sigma_{r,s,j,Sel}^{- 2} \\
\end{matrix}
```

Here, $`\text{I}`$ is an identity matrix and $`\mathbf{\Omega}`$ is a
diagonal matrix that determines the variance of the multivariate normal
process. $`\text{B}`$ is a square matrix representing the partial effect
of $`\mathbf{\epsilon}_{r,s,j}^{\text{Sel}}`$ on preceding ages and/or
years, governed by partial correlation coefficients for ages, years, and
cohorts. To demonstrate the formulation of $`\text{B}`$, a simplified
example is provided with rows representing ages
$`a\ \epsilon\ \{ 1,2\}`$ and columns representing years
$`y\ \epsilon\ \{ 1,2\}`$. In this example, $`\text{B}`$ is a
$`4\ \times\ 4`$ matrix, where both the rows and columns represent
combinations of age and year:

``` math
\begin{matrix}
\mathbf{B} = \begin{bmatrix}
1 & 0 & 0 & 0 \\
\rho_{y} & 0 & 0 & 0 \\
\rho_{a} & 0 & 0 & 0 \\
\rho_{c} & \rho_{a} & \rho_{y} & 0 \\
\end{bmatrix} \\
\end{matrix}
```

where $`\rho_{y}`$, $`\rho_{a}`$, and $`\rho_{c}`$ are parameters
describing the partial autocorrelation among years within a given age,
among ages within a given year, and years within a cohort, respectively.
The multivariate likelihood is then defined as:

``` math
\ell\left( \mathbf{\epsilon}_{r,s,j}^{\text{Sel}} \right) = \frac{\left| \mathbf{Q} \right|^{1/2}}{(2\pi)^{\frac{n}{2}}}\exp\left( - \frac{1}{2}\left( \mathbf{\epsilon}_{r,s,j}^{\text{Sel}} \right)^{T}\mathbf{Q}\left( \mathbf{\epsilon}_{r,s,j}^{\text{Sel}} \right) \right)
```

If age or length and year correlations are specified (i.e., a
two-dimensional autoregressive structure), a multivariate normal
likelihood is similarly assumed, but the covariance structure of this
process is defined as:

``` math
\text{Q}^{- 1} = \frac{\sigma_{r,s,j,Sel}^{2}}{\left( 1 - \rho_{y} \right)^{2}\left( 1 - \rho_{b} \right)^{2}}\text{R}_{y} \otimes \text{R}_{b}
```

where $`\rho_{y}`$ and $`\rho_{b}`$ are correlation coefficients across
years and bins, respectively.

##### Selectivity Smoothness Penalties

Six penalties can also be applied to a fleet’s realized selectivity,
regardless of the selectivity form. The dome-shape penalty penalizes
decreases across adjacent bins:

``` math
P_{SelSmoothDome} = \sum_{r = 1}^{n_{r}}{\sum_{j = 1}^{n_{j}}{\sum_{s = 1}^{n_{s}}{\sum_{y}{\sum_{b}{\left\lbrack \max\left( \log\left( {Sel}_{r,y,b,s,j} \right) - \log\left( {Sel}_{r,y,b + 1,s,j} \right),\ 0 \right) \right\rbrack^{2}}}}}}
```

The bin curvature penalty is a second-difference penalty across bins
($`n_{b}^{\text{fit}}`$ is the number of fitted bins):

``` math
P_{SelSmoothBinCurve} = \frac{1}{n_{b}^{\text{fit}}}\sum_{r = 1}^{n_{r}}{\sum_{j = 1}^{n_{j}}{\sum_{s = 1}^{n_{s}}{\sum_{y}{\sum_{b}\left( \log\left( {Sel}_{r,y,b + 1,s,j} \right) - 2\log\left( {Sel}_{r,y,b,s,j} \right) + \log\left( {Sel}_{r,y,b - 1,s,j} \right) \right)^{2}}}}}
```

and the bin first-difference penalty is:

``` math
P_{SelSmoothBinDiff} = \frac{1}{n_{b}^{\text{fit}}}\sum_{r = 1}^{n_{r}}{\sum_{j = 1}^{n_{j}}{\sum_{s = 1}^{n_{s}}{\sum_{y}{\sum_{b}\left( \log\left( {Sel}_{r,y,b,s,j} \right) - \log\left( {Sel}_{r,y,b + 1,s,j} \right) \right)^{2}}}}}
```

Inter-annual variation is penalized with a first-difference penalty
across years ($`n_{y}^{\text{fit}}`$ is the number of fitted years):

``` math
P_{SelSmoothYrDiff} = \frac{1}{n_{y}^{\text{fit}}}\sum_{r = 1}^{n_{r}}{\sum_{j = 1}^{n_{j}}{\sum_{s = 1}^{n_{s}}{\sum_{b}{\sum_{y}\left( \log\left( {Sel}_{r,y,b,s,j} \right) - \log\left( {Sel}_{r,y - 1,b,s,j} \right) \right)^{2}}}}}
```

and inter-annual smoothness with a second-difference penalty:

``` math
P_{SelSmoothYrCurve} = \frac{1}{n_{y}^{\text{fit}}}\sum_{r = 1}^{n_{r}}{\sum_{j = 1}^{n_{j}}{\sum_{s = 1}^{n_{s}}{\sum_{b}{\sum_{y}\left( \log\left( {Sel}_{r,y + 1,b,s,j} \right) - 2\log\left( {Sel}_{r,y,b,s,j} \right) + \log\left( {Sel}_{r,y - 1,b,s,j} \right) \right)^{2}}}}}
```

Finally, a mean-centering penalty pushes the per-year mean of
log-selectivity toward zero (e.g., for the bicubic spline):

``` math
P_{SelSmoothMeanCenter} = \sum_{r = 1}^{n_{r}}{\sum_{j = 1}^{n_{j}}{\sum_{s = 1}^{n_{s}}{\sum_{y}\left\lbrack \frac{1}{n_{b}^{\text{fit}}}\sum_{b}{\log\left( {Sel}_{r,y,b,s,j} \right)} \right\rbrack^{2}}}}
```

Each term is scaled by its own weight (e.g., `smooth_bin_curve`,
`smooth_yr_diff`), which can be a vector by year. These penalties can be
specified by fleet, restricted to a range of bins (`bin_range`), and
normalized or not (`normalize`), and the first year of the
first-difference penalty can be penalized toward a reference curve
(`yr_diff_ref`).

##### Growth Deviations

A time-varying growth parameter has one deviation per year, which are
independent (`"iid"`) or follow a random walk (`"rw"`):

``` math
\begin{matrix}
\delta_{p,r,y,k,s} \sim N\left( 0, \sigma_{k}^{2} \right) & \texttt{iid} \\[1ex]
\delta_{p,r,y,k,s} \sim N\left( \delta_{p,r,y - 1,k,s}, \sigma_{k}^{2} \right) & \texttt{rw}
\end{matrix}
```

with one $`\sigma_{k}`$ per varying parameter $`k`$ (`growth_pe_pars`),
and the first year of a walk having its own standard deviation
(`growth_rw_init_sigma`).

The semi-parametric surface $`\varepsilon_{p,r,y,a,s}`$ can take the
`"iid"`, `"rw"`, `"2dar1"`, and `"3dmarg"`/`"3dcond"` forms described
for selectivity. The correlated forms are the ones that make a growth
surface estimable in practice: the deviations are not identified year by
year and age by age from length data alone, and it is the correlation
that lets neighboring ages and years share information.

##### Movement

Time-varying movement is introduced through process error deviations,
$`\epsilon^{\text{Move}}`$, which modify baseline movement parameters.
The interpretation of these deviations depends on the movement
formulation, but their stochastic structure is shared.

###### General Structure

Each origin $`r`$ and destination $`r'`$ (each region under CTMC
movement) has one deviation surface
$`\boldsymbol{\epsilon}^{\text{Move}}_{r,r'}`$ over population, year,
season, age and sex, where `move_year_re` and `move_age_re` take
`"none"`, `"iid"` or `"ar1"`, and `move_pop_re`, `move_seas_re` and
`move_sex_re` take `"none"`, `"iid"` or `"us"` (unstructured).

Each surface has a Kronecker product covariance, with marginal standard
deviation
$`\sigma^{*}_{r,r'} = \sigma_{r,r'} / \sqrt{(1 - \rho_{y,r,r'}^2)(1 - \rho_{a,r,r'}^2)}`$,
where $`\sigma_{r,r'}`$ is the estimated conditional standard deviation:

``` math
\boldsymbol{\epsilon}^{\text{Move}}_{r,r'}
\sim
\text{MVN}\left(\mathbf{0},\;
\sigma^{*2}_{r,r'}\,
\mathbf{C}_{s} \otimes \mathbf{C}_{a}(\rho_{a,r,r'}) \otimes \mathbf{C}_{\tau}
\otimes \mathbf{C}_{y}(\rho_{y,r,r'}) \otimes \mathbf{C}_{p}\right),
\qquad
[\mathbf{C}(\rho)]_{i,j} = \rho^{|i-j|}
```

where $`\mathbf{C}_{y}`$ and $`\mathbf{C}_{a}`$ are AR1 correlation
matrices over years and ages, $`\mathbf{C}_{p}`$, $`\mathbf{C}_{\tau}`$
and $`\mathbf{C}_{s}`$ are unstructured correlation matrices under
`"us"` and identity otherwise, and a dimension that is `"none"` has one
row. Under unstructured movement, only pairs connected in the adjacency
matrix have a surface.

###### Unstructured Markov Movement

For multinomial logit movement, deviations enter additively in logit
space:

``` math
\omega_{p,r,k,y,\tau,a,s}
=
\omega_{p,r,k,\tau,s}
+
\epsilon^{\text{Move}}_{p,r,k,y,\tau,a,s}
```

Thus, time variation is expressed as year-specific perturbations around
a mean logit, and movement probabilities are obtained via the softmax
transform.

###### CTMC Movement

For CTMC movement, deviations are added to the habitat preference of
their region:

``` math
h_{p,r,y,\tau,a,s}
=
\bar{h}_{p,r,y^,\tau,a,s}
+
\epsilon^{\text{Move}}_{p,r,y,\tau,a,s}
```

where: - $`\bar{h}_{p,r,y^,\tau,a,s}`$ is the baseline preference
(constructed from covariates and parameters, with year lookups capped at
$`y^ = \min(y, n_{\text{yrs}})`$), -
$`\epsilon^{\text{Move}}_{p,r,y,\tau,a,s}`$ is the deviation, one per
region rather than one per origin-destination pair.

The taxis component is then built from $`h`$ as without deviations, so
one deviation changes every edge that touches its region.

Deviations are applied only to off-diagonal elements (i.e., actual
transitions), and the diagonal of the generator matrix is recomputed to
preserve mass balance.

###### Likelihood for Deviations

The movement process error contribution is the sum over surfaces:

``` math
\ell_{\text{Move}}
=
\sum_{r,r'}
\log \text{MVN}\left(\boldsymbol{\epsilon}^{\text{Move}}_{r,r'};\,
\mathbf{0},\;
\sigma^{*2}_{r,r'}\,
\mathbf{C}_{s} \otimes \mathbf{C}_{a} \otimes \mathbf{C}_{\tau}
\otimes \mathbf{C}_{y} \otimes \mathbf{C}_{p}\right)
```

which with every switch `"iid"` or `"none"` reduces to

``` math
\ell_{\text{Move}}
=
\sum_{r,r'}\sum_{p,y,\tau,a,s}
\left[
-\frac{1}{2}\log\left(2\pi \sigma^2_{r,r'}\right)
-
\frac{\left(\epsilon^{\text{Move}}_{p,r,r',y,\tau,a,s}\right)^2}{2\sigma^2_{r,r'}}
\right]
```

over the active cells. Under `move_year_re = "dsem"`, the deviations
take their density from the DSEM instead and $`\ell_{\text{Move}}`$ is
zero.

##### Dynamic Structural Equation Model

Any deviation process above (recruitment, the numbers-at-age state,
growth, the semi-parametric growth surface, movement) can instead take
its density from a dynamic structural equation model (DSEM; Thorson et
al. 2024), along with covariate series. Here, arrow lines
(`from -> to, lag, name`) build a precision matrix $`Q`$ over a grid of
years by series (covariates, latent states, and deviation series), which
is evaluated as a Gaussian Markov random field. The notation and the
density are those of the `dsem` package (Thorson et al. 2024).

A deviation series linked to the DSEM is removed from its own penalty
through the parameter’s map, and the DSEM log likelihood enters the
objective function as $`\ell^{\text{DSEM}} + \ell^{\text{DSEM,obs}}`$,
where the second term is for covariates observed with error. See the
“Dynamic Structural Equation Model” vignette for further details.

#### Joint Likelihood

Lastly, the joint likelihood to be minimized represents the sum of all
observational likelihood components, priors, and penalties defined
above:

``` math
\begin{matrix}
\text{Joint Likelihood} = \sum\text{Observation Likelihoods} + \sum\text{Priors} + \sum\text{Penalties} \\
\end{matrix}
```

Note that some of these components may be zero (i.e., if no priors are
used) depending on the configuration of the model. The recruitment and
initial age deviation penalties have their own weights
($`\lambda^{\text{Rec}}`$ and $`\lambda^{\text{InitRec}}`$), while the
recruitment level penalty and the stock-recruit residual penalty enter
unweighted.

## References

Kristensen, K., Nielsen, A., Berg, C.W., Skaug, H., Bell, B., 2016. TMB:
Automatic Differentiation and Laplace Approximation. J. Stat. Soft. 70.
<https://doi.org/10.18637/jss.v070.i05>

Mace, P.M., Doonan, I.J., 1988. A Generalized Bioeconomic Simulation
Model for Fish Population Dynamics. MAFFish, N.Z. Ministry of
Agriculture and Fisheries.

McGarvey, R., Feenstra, J.E., 2002. Estimating rates of fish movement
from tag recoveries: conditioning by recapture. Can. J. Fish. Aquat.
Sci. 59, 1054-1064. <https://doi.org/10.1139/f02-080>

Methot, R.D., Taylor, I.G., 2011. Adjusting for bias due to variability
of estimated recruitments in fishery assessment models. Can. J. Fish.
Aquat. Sci. 68, 1744-1760. <https://doi.org/10.1139/f2011-092>

Miller, T.J., Brooks, E.N., 2021. Steepness is a slippery slope. Fish
and Fisheries 22, 634-645.

Monnahan, C.C., 2024. Toward good practices for Bayesian data-rich
fisheries stock assessments using a modern statistical workflow.
Fisheries Research 275, 107024.
<https://doi.org/10.1016/j.fishres.2024.107024>

Thorson, J.T., Andrews, A.G., Essington, T.E., Large, S.I., 2024.
Dynamic structural equation models synthesize ecosystem dynamics
constrained by ecological mechanisms. Methods in Ecology and Evolution
15, 744-755. <https://doi.org/10.1111/2041-210X.14289>

Thorson, J.T., Johnson, K.F., Methot, R.D., Taylor, I.G., 2017.
Model-based estimates of effective sample size in stock assessment
models using the Dirichlet-multinomial distribution. Fisheries Research
192, 84-93. <https://doi.org/10.1016/j.fishres.2016.06.005>
