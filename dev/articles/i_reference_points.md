# Deriving Reference Points, Catch Advice, and Projections

``` r

library(SPoRC)
library(here)
library(RTMB)
library(ggplot2)
library(dplyr)
library(tidyr)
library(purrr)
```

Several options exist for deriving management reference points and catch
advice in `SPoRC`. In this vignette, we will first discuss the
mathematical details for deriving different management reference points,
and then demonstrate how catch advice might be developed with estimated
reference points.

### Reference Points

Deriving reference points in SPoRC is generally divided into
single-region and multi-region reference points, along with spawning
potential ratio ($`SPR`$) and maximum sustainable yield ($`MSY`$)
reference points. All per-recruit calculations propagate cohorts through
$`n_\tau`$ seasons of duration $`\Delta\tau_\tau`$. In the following, we
will discuss the mathematical details pertaining to these key management
quantities.

#### Fishing Mortality Decomposition

Across all reference point calculations, total fishing mortality at age
is decomposed into retained and dead discard components. For a given
region $`r`$, season $`\tau`$, age $`a`$, and trial fishing mortality
$`F_x`$:

``` math
F_{r,\tau,a}^{\text{ret}} = \sum_f \text{Frat}_{r,f,\tau} \cdot F_x \cdot \text{Sel}_{r,\tau,a,f}^{\text{Fsh}} \cdot \text{Sel}_{r,\tau,a,f}^{\text{Ret}}
```

``` math
F_{r,\tau,a}^{\text{disc}} = \sum_f \text{Frat}_{r,f,\tau} \cdot F_x \cdot \text{Sel}_{r,\tau,a,f}^{\text{Fsh}} \cdot \left(1 - \text{Sel}_{r,\tau,a,f}^{\text{Ret}}\right) \cdot \delta_{r,\tau,f}
```

``` math
Z_{r,\tau,a} = \text{Natmort}_{r,a} \cdot \Delta\tau_\tau + F_{r,\tau,a}^{\text{ret}} + F_{r,\tau,a}^{\text{disc}}
```

where $`\text{Sel}^{\text{Fsh}}`$ is total fishery selectivity,
$`\text{Sel}^{\text{Ret}}`$ is retention selectivity,
$`\delta_{r,\tau,f}`$ is the discard mortality rate (fraction of
discarded fish that die), and $`\text{Frat}_{r,f,\tau}`$ is the relative
fishing mortality fraction for fleet $`f`$ in region $`r`$ and season
$`\tau`$ (derived from terminal year estimates). Only the dead fraction
of discards contributes to $`Z`$; the surviving fraction
$`(1 - \delta)`$ of discarded fish remains in the population. For
MSY-based reference points, users have the option to define discard
fleets, wherein landed yield is computed using only fleets where
`is_discard_fleet = 0`; discard-only fleets still contribute to $`Z`$
and affect population dynamics.

#### Single Region

Single-region reference points can currently be derived for $`SPR`$
reference points, which estimate the fishing mortality rate that reduces
spawning biomass per recruit ($`SSBPR`$) to $`x\%\ `$of the unfished
level. Additionally, $`MSY`$ reference points based on a Beverton-Holt
relationship, which estimate the fishing mortality rate that maximizes
long-term yield, can also be derived if density-dependence is assumed.

##### Spawning Potential Ratio

To derive $`SPR`$ reference points, a target percentage must be
specified, representing the $`SSBPR`$ under fishing relative to the
unfished level. Following that, several additional quantities are needed
to compute these reference points. These include:

- the relative fishing mortality between fishery fleets and seasons
  ($`\text{Frat}_{f,\tau} = \text{Fmort}_{y = n_{y},\tau,f}/\sum_{f}^{}{\text{Fmort}_{y = n_{y},\tau,f}}`$),
- fleet-specific total fishery selectivity
  ($`\text{Sel}_{y = y^{*},\tau,a,s = 1,f}^{\text{Fsh}}`$),
- fleet-specific retention selectivity
  ($`\text{Sel}_{y = y^{*},\tau,a,s = 1,f}^{\text{Ret}}`$),
- fleet-specific discard mortality rates ($`\delta_{y = n_y,\tau,f}`$),
- natural mortality for females
  ($`\text{Natmort}_{p,y = y^{*},a,s = 1}`$),
- spawning weight at age for females
  ($`W_{p,y = y^{*},\tau^{spawn},a,s = 1}^{spawn}`$),
- maturity at age for females
  ($`\text{Mat}_{p,y = y^{*},\tau^{spawn},a,s = 1}`$),
- spawn timing ($`t^{spwn}`$),
- estimated recruitment values ($`{Rec}_{p,y}`$),
- the female recruitment sex ratio ($`\psi_{p,y = y^{*},s = 1}`$),
- seasonal recruitment proportions ($`\chi_{p,\tau}`$),
- stray rates between populations ($`\phi_p`$),
- recruitment age ($`RecAge`$), and
- the first year in the recruitment vector ($`RecYear`$) to be used for
  mean recruitment calculations, or the full set of recruitment years
  ($`\mathcal{Y}`$).

For relative fishing mortality between fleets and discard mortality
rates, the terminal year is utilized for these calculations. In
contrast, estimates based on a user-defined averaging period ($`y^{*}`$;
controlled by the `n_avg_yrs` argument) are used for natural mortality,
weight at age, maturity at age, total fishery selectivity, and retention
selectivity.

$`SPR\ `$reference points are then derived by initializing per-recruit
numbers at the female recruitment sex-ratio scaled by the first-season
recruitment proportion:

``` math
N_{p,a = 1}^{fished} = \psi_{p,s = 1}\chi_{p,\tau = 1}
```

``` math
N_{p,a = 1}^{unfished} = \psi_{p,s = 1}\chi_{p,\tau = 1}
```

where $`N_{p,a = 1}^{fished}`$ and $`N_{p,a = 1}^{unfished}`$ are the
fished and unfished numbers at age per-recruit for population $`p`$,
respectively. For seasons $`\tau > 1`$ and age $`a = 1`$, additional
recruits are added:

``` math
N_{p,a=1}^{fished} \mathrel{+}= \psi_{p,s=1}\chi_{p,\tau}, \quad N_{p,a=1}^{unfished} \mathrel{+}= \psi_{p,s=1}\chi_{p,\tau}
```

Subsequent numbers at age per-recruit are computed with a seasonal
exponential mortality model. Within each season $`\tau`$, the seasonal
total mortality follows the decomposition described above, with the
unfished mortality containing only natural mortality:

``` math
Z_{p,a,\tau}^{unfished} = \text{Natmort}_{p,a,s=1} \cdot \Delta\tau_\tau
```

For seasons within a given age class ($`\tau < n_\tau`$), within-season
mortality is applied without ageing:

``` math
N_{p,a}^{fished} \leftarrow N_{p,a}^{fished} \cdot \exp\left(-Z_{p,a,\tau}^{fished}\right)
```

At the end of the final season ($`\tau = n_\tau`$), ageing occurs:

``` math
N_{p,a}^{fished} = N_{p,a-1}^{fished,\,\text{prev}} \cdot \exp\left(-Z_{p,a-1,n_\tau}^{fished}\right), \quad \text{for } 2 \leq a < a_+
```

The plus group ($`a_+`$) is solved analytically using the scalar
geometric series, which is appropriate for the non-spatial case. Annual
total fishing mortality for the plus group is accumulated across all
seasons and both retained and dead discard components:

``` math
F_{p,a}^{\text{annual}} = \sum_\tau \left(F_{p,\tau,a}^{\text{ret}} + F_{p,\tau,a}^{\text{disc}}\right)
```

``` math
N_{p,a_{+}}^{fished} = N_{p,a_{+}-1}^{fished} \cdot \frac{\exp\left(-Z_{p,a_{+}-1}^{fished}\right)}{1 - \exp\left(-Z_{p,a_{+}}^{fished}\right)}
```

``` math
N_{p,a_{+}}^{unfished} = N_{p,a_{+}-1}^{unfished} \cdot \frac{\exp\left(-Z_{p,a_{+}-1}^{unfished}\right)}{1 - \exp\left(-Z_{p,a_{+}}^{unfished}\right)}
```

where
$`Z_{p,a_{+}}^{fished} = \text{Natmort}_{p,a_+} + F_{p,a_+}^{\text{annual}}`$
and $`Z_{p,a_{+}}^{unfished} = \text{Natmort}_{p,a_+}`$ are the annual
total mortality rates for the plus group. $`N_{a}^{\text{fished}}`$ can
then be converted to fished $`SSBPR`$ with the following equation, where
a mid-season spawning correction $`t^{spawn}`$ is applied:

``` math
SS{BPR}_{p}^{\text{fished}} = \sum_{a}^{}N_{p,a}^{\text{fished}} \cdot W_{p,\tau^{spawn},a,s = 1}^{spawn} \cdot \text{Mat}_{p,\tau^{spawn},a,s = 1} \cdot \exp\left( - t^{spawn} \cdot Z_{p,a,\tau^{spawn}}^{fished} \right)
```

Similarly, $`N_{p,a}^{unfished}`$ is converted to unfished $`SSBPR`$:

``` math
SS{BPR}_{p}^{\text{unfished}} = \sum_{a}^{}N_{p,a}^{\text{unfished}} \cdot W_{p,\tau^{spawn},a,s = 1}^{spawn} \cdot \text{Mat}_{p,\tau^{spawn},a,s = 1} \cdot \exp\left( - t^{spawn} \cdot Z_{p,a,\tau^{spawn}}^{unfished} \right)
```

When multiple populations are modeled ($`n_p > 1`$), effective spawning
biomass per recruit is accumulated at each population’s natal location,
incorporating stray contributions from other populations:

``` math
\text{effSB}_{p_2} = SS{BPR}_{p_2}^{fished} + \sum_{p \neq p_2} \frac{\phi_p}{npop_r} \cdot SS{BPR}_{p}^{fished}
```

``` math
\text{effSB0}_{p_2} = SS{BPR}_{p_2}^{unfished} + \sum_{p \neq p_2} \frac{\phi_p}{npop_r} \cdot SS{BPR}_{p}^{unfished}
```

where $`\phi_p`$ is the stray rate of population $`p`$ and $`npop_r`$ is
the number of populations sharing the natal region of $`p_2`$, used to
preserve mass balance. The $`SPR`$ rate is then defined as:

``` math
SPR = \frac{\sum_{p}^{}\text{effSB}_p}{\sum_{p}^{}\text{effSB0}_p}
```

$`F_{x}`$ can then be solved for using a non-linear function minimizer
by minimizing the following criteria:

``` math
F_{x} = \arg\min_{F}\left\{ \left( \text{SPR}(F) - x\% \right)^{2} \right\}
```

Biological $`SPR`$-based reference points ($`B_{p,x}`$) are then
computed as:

``` math
B_{p,x} = SS{BPR}_{p}^{\text{fished}} \cdot \frac{1}{n_{\mathcal{Y}}}\sum_{y \in \mathcal{Y}}{Rec}_{p,y}
```

where $`SS{BPR}_{p}^{\text{fished}}\ `$is multiplied by mean recruitment
over the set of recruitment years $`\mathcal{Y}`$, which has
$`n_{\mathcal{Y}}`$ years. By default
$`\mathcal{Y} = \{RecYear, \ldots, n_{y} - RecAge\}`$, so that
$`n_{\mathcal{Y}} = n_{y} - RecAge - RecYear + 1`$, where $`n_{y}`$ is
the number of model years, $`RecYear`$ the first model year averaged
over, and $`RecAge`$ the number of most recent years left out.
$`\mathcal{Y}`$ can instead be given directly, for a mean that runs to
the terminal year or leaves out years whose recruitment is poorly
estimated. The mean recruitment is returned alongside the reference
points.

##### Maximum Sustainable Yield (Beverton-Holt)

Deriving $`MSY`$ based reference points using a Beverton-Holt stock
recruitment relationship involves maximizing the equilibrium yield per
recruit ($`YPR`$) and requires several additional inputs. These inputs
include:

- the relative fishing mortality between fishery fleets and seasons
  ($`\text{Frat}_{f,\tau}`$),
- fleet-specific total fishery selectivity
  ($`\text{Sel}_{y = y^{*},\tau,a,s = 1,f}^{\text{Fsh}}`$),
- fleet-specific retention selectivity
  ($`\text{Sel}_{y = y^{*},\tau,a,s = 1,f}^{\text{Ret}}`$),
- fleet-specific discard mortality rates ($`\delta_{y = n_y,\tau,f}`$),
- natural mortality for females
  ($`\text{Natmort}_{p,y = y^{*},a,s = 1}`$),
- spawning weight at age for females
  ($`W_{p,y = y^{*},\tau^{spawn},a,s = 1}^{spawn}`$),
- maturity at age for females
  ($`\text{Mat}_{p,y = y^{*},\tau^{spawn},a,s = 1}`$),
- spawn timing ($`t^{spawn})`$,
- estimated recruitment values ($`{Rec}_{p,y}`$),
- the female recruitment sex ratio ($`\psi_{p,y = y^{*},s = 1}`$),
- seasonal recruitment proportions ($`\chi_{p,\tau}`$),
- stray rates between populations ($`\phi_p`$),
- an estimate of virgin recruitment ($`\mu_p^{Rec}`$),
- an estimate of steepness ($`h_p`$), and
- an indicator for which fleets contribute to landed yield
  (`is_discard_fleet`).

$`MSY`$ reference points can then be derived using the standard
per-recruit calculations, where the initial number of fished and
unfished individuals are set at the female recruitment sex ratio scaled
by the first-season recruitment proportion:

``` math
N_{p,a = 1}^{fished} = \psi_{p,s = 1}\chi_{p,\tau=1}, \quad N_{p,a = 1}^{unfished} = \psi_{p,s = 1}\chi_{p,\tau=1}
```

The numbers-at-age are decremented following the same seasonal
exponential mortality model as described for $`SPR`$ above, with $`F_x`$
replaced by $`F_{msy}`$. Catch-at-age per recruit is accumulated across
seasons using Baranov’s catch equation, using only the landed fishing
mortality from non-discard fleets:

``` math
C_{p,a,\tau} = N_{p,a}^{fished} \cdot \frac{\sum_{f \in \mathcal{F}^{\text{land}}}^{}\text{Frat}_{f,\tau} \cdot F_{\text{msy}} \cdot \text{Sel}_{a,s = 1,f}^{\text{Fsh}} \cdot \text{Sel}_{a,s=1,f}^{\text{Ret}}}{Z_{p,a,\tau}^{fished}} \cdot \left( 1 - \exp\left\lbrack - Z_{p,a,\tau}^{fished} \right\rbrack \right)
```

where $`\mathcal{F}^{\text{land}}`$ denotes fleets with
`is_discard_fleet = 0`. Fished and unfished $`SSBPR`$ are derived as in
the $`SPR`$ case, with $`F_x`$ replaced by $`F_{msy}`$. Effective
spawning biomass per recruit is accumulated with stray rates as defined
above, yielding $`\text{effSB}_p`$ and $`\text{effSB0}_p`$. Equilibrium
recruitment ($`EqRec_p`$) is then solved analytically from the
Beverton-Holt stock-recruitment relationship. Rearranging the
equilibrium condition $`R = f(R\cdot\phi_F)`$ yields:

``` math
EqRec_p = \mu_p^{Rec} \cdot \frac{4h_p \cdot \text{effSB}_p - (1 - h_p) \cdot \text{effSB0}_p}{(5h_p - 1) \cdot \text{effSB}_p}
```

Yield and $`B_{msy}`$ are then derived by multiplying per-recruit
quantities by equilibrium recruitment:

``` math
Yield_p = \sum_{\tau}^{}\sum_{a}^{}C_{p,a,\tau} \cdot W_{p,\tau,a,s = 1}^{spawn} \cdot EqRec_p
```

``` math
B_{p,msy} = SS{BPR}_{p}^{\text{fished}} \cdot EqRec_p
```

Lastly, $`F_{msy}`$ is solved for by minimizing the following criteria
(maximizing total yield):

``` math
F_{msy} = \arg\min_{F}\left\{ -\sum_p Yield_p \right\}
```

#### Multi-Region

In general, multi-region reference points can be computed in a similar
manner as single-region reference points. The additional complication
when calculating spatial reference points includes the additional region
subscript for all quantities, as well as the potential need to account
for movement processes. All fishing mortality decompositions follow the
same retained + dead discard structure described above, now additionally
indexed by region $`r`$.

##### Spawning Potential Ratio

###### Independent

In the case where independent spatial regions are assumed (i.e., no
movement occurs among regions), $`SPR`$ rates can be calculated
independently for each region, which results in region-specific
$`F_{r,x}`$ and $`B_{r,x}`$ estimates. All calculations are derived in
the same manner as equations described for computing $`SPR`$ in the
single region case, with the exception that an additional region
subscript is added to all demographic rates. Following that, $`F_{r,x}`$
can then be solved for by minimizing the following criteria for each
region:

``` math
F_{r,x} = \arg\min_{F_{r}}\left\{ \left( \text{SPR}\left( F_{r} \right) - x\%\ \right)^{2} \right\}
```

Regional biological $`SPR`$-based reference points ($`B_{p,x}`$) can
then be derived by multiplying $`SS{BPR}_{p,r}^{\text{fished}}`$ by
regional mean recruitment over the recruitment years $`\mathcal{Y}`$:

``` math
B_{p,r,x} = SS{BPR}_{p,r}^{\text{fished}} \cdot \frac{1}{n_{\mathcal{Y}}}\sum_{y \in \mathcal{Y}}{Rec}_{p,r,y}
```

###### Global

In contrast to computing reference points when assuming independent
spatial dynamics, $`SPR`$ rates can also be computed globally, where
movement occurs among regions. Given the assumption of global $`SPR`$
rates, this results in a global $`F_{x}`$ estimate, but regional
estimates of $`B_{r,x}`$ because mean recruitment estimates are defined
on a regional scale. Thus, the global $`SPR`$ solution results in a
$`F_{x}`$ that reduces the global $`SSBPR`$ to $`x\%`$ of its unfished
value, such that the aggregate spawning biomass reaches equilibrium at
$`\sum_{r}^{}B_{r,x}`$ if applied over the long-term.

Deriving global $`SPR`$ reference points requires a different set of
inputs. These include:

- the relative fishing mortality between fishery fleets and seasons
  ($`\text{Frat}_{r,f,\tau} = \text{Fmort}_{r,y = n_{y},\tau,f}/\sum_{f}^{}{\text{Fmort}_{r,y = n_{y},\tau,f}}`$),
- fleet-specific total fishery selectivity
  ($`\text{Sel}_{r,y = y^{*},\tau,a,s = 1,f}^{\text{Fsh}}`$),
- fleet-specific retention selectivity
  ($`\text{Sel}_{r,y = y^{*},\tau,a,s = 1,f}^{\text{Ret}}`$),
- fleet-specific discard mortality rates
  ($`\delta_{r,y = n_y,\tau,f}`$),
- natural mortality for females
  ($`\text{Natmort}_{p,r,y = y^{*},a,s = 1}`$),
- spawning weight at age for females
  ($`W_{p,r,y = y^{*},\tau^{spawn},a,s = 1}^{spawn}`$),
- maturity at age for females
  ($`\text{Mat}_{p,r,y = y^{*},\tau^{spawn},a,s = 1}`$),
- seasonal movement matrices
  ($`\mathbf{M}_{p,y = y^{*},\tau,a,s = 1}`$),
- single-season spawning movement matrices when $`n_\tau = 1`$ and
  $`n_p > 1`$ ($`\mathbf{M}^{spawn}_{p,y = y^{*},a,s = 1}`$),
- spawn timing ($`t^{spwn}`$),
- estimated recruitment values ($`{Rec}_{p,r,y}`$),
- the female recruitment sex ratio ($`\psi_{p,r,y = y^{*},s = 1}`$),
- seasonal recruitment proportions ($`\chi_{p,\tau}`$),
- stray rates between populations ($`\phi_p`$),
- natal regions ($`r^{natal}_p`$),
- the recruitment proportions (apportionment) by area ($`\zeta_{p,r}`$),
- recruitment age ($`RecAge`$), and
- the first year in the recruitment vector ($`RecYear`$) to be used for
  mean recruitment calculations, or the full set of recruitment years
  ($`\mathcal{Y}`$).

Global $`SPR`$ reference points are calculated by first setting the
regional numbers-at-age per-recruit to the estimated recruitment
apportionment parameters multiplied by the seasonal and sex-ratio
factors:

``` math
N_{p,r,a = 1}^{\text{fished}} = \zeta_{p,r} \cdot \psi_{p,r,s = 1} \cdot \chi_{p,\tau=1}, \quad N_{p,r,a = 1}^{\text{unfished}} = \zeta_{p,r} \cdot \psi_{p,r,s = 1} \cdot \chi_{p,\tau=1}
```

For seasons $`\tau > 1`$ and age $`a = 1`$, additional recruits are
added proportional to $`\chi_{p,\tau}`$.

**Seasonal transition operator.** Movement and mortality are applied
together over each season by a single operator, whose form depends on
the movement timing $`\kappa`$ (`move_timing`). Writing
$`\mathbf{Z}_{p,a,\tau}`$ for the vector of total mortality over the
season (retained and dead discard components as defined above),
$`\mathbf{M}_{p,\tau,a,s=1}`$ for the movement fractions and
$`\mathbf{Q}_{p,\tau,a,s=1}`$ for the instantaneous rate matrix
(generator), both stored as $`[\text{from},\text{to}]`$:

``` math
\mathbf{T}_{p,\tau,a} = \left\{ \begin{matrix}
\mathbf{M}_{p,\tau,a,s=1} \, \text{diag}\left(e^{-\mathbf{Z}_{p,a,\tau}}\right) & \kappa = 0 \quad \text{(movement, then mortality)} \\
\text{diag}\left(e^{-\mathbf{Z}_{p,a,\tau}}\right) \mathbf{M}_{p,\tau,a,s=1} & \kappa = 1 \quad \text{(mortality, then movement)} \\
\left[\exp\left(\mathbf{A}_{p,\tau,a}\right)\right]^{\top}, \quad \mathbf{A}_{p,\tau,a} = \mathbf{Q}_{p,\tau,a,s=1}^{\top}\Delta\tau_\tau - \text{diag}\left(\mathbf{Z}_{p,a,\tau}\right) & \kappa = 2 \quad \text{(continuous)} \\
\end{matrix} \right.\ 
```

Under $`\kappa = 2`$ movement and mortality act simultaneously, so the
two cannot be separated into an ordered pair of steps;
$`\mathbf{Q}^{\top}`$ converts the stored convention to the column
convention used by the matrix exponential. Abundance is advanced by

``` math
\mathbf{N}_{p,a} \leftarrow \left(\mathbf{N}_{p,a}\right)^{\top}\mathbf{T}_{p,\tau,a}\quad\text{for }a = a_{\min},\ldots,a_+,\quad a_{\min} = \left\{ \begin{matrix}
1 & \text{if  recruits move} \\
2 & \text{otherwise} \\
\end{matrix} \right.\ 
```

for both the fished and unfished vectors, with ageing at the end of the
final season. Ages that do not move take $`\mathbf{M} = \mathbf{I}`$ and
$`\mathbf{Q} = \mathbf{0}`$, which leaves survival unchanged under every
$`\kappa`$. The three timings coincide exactly when $`\mathbf{Z}`$ is
constant across regions, because a scalar multiple of the identity
commutes with the generator.

**Spawning state.** Spawners are propagated a fraction $`t^{spawn}`$
into the spawning season, which fixes both where they spawn and how much
mortality they have experienced:

``` math
\mathbf{N}_{p,a}^{spawn} = \left\{ \begin{matrix}
\left[\left(\mathbf{N}_{p,a}\right)^{\top}\mathbf{M}_{p,\tau^{spawn},a,s=1}\right] \odot e^{-t^{spawn}\mathbf{Z}_{p,a,\tau^{spawn}}} & \kappa = 0 \\
\mathbf{N}_{p,a} \odot e^{-t^{spawn}\mathbf{Z}_{p,a,\tau^{spawn}}} & \kappa = 1 \\
\exp\left(t^{spawn}\mathbf{A}_{p,\tau^{spawn},a}\right)\mathbf{N}_{p,a} & \kappa = 2 \\
\end{matrix} \right.\ 
```

Under $`\kappa = 0`$ fish move at the start of the season and spawn at
their post-movement location; under $`\kappa = 1`$ movement follows
spawning, so they spawn where they started; under $`\kappa = 2`$ they
are partially redistributed by the time they spawn. The $`t^{spawn}`$
mortality discount is kept inside $`\mathbf{N}^{spawn}`$ in all three
cases rather than applied separately to $`SSBPR`$.

When $`n_\tau = 1`$ and $`n_p > 1`$ (single-season natal homing), a
separate spawning movement matrix $`\mathbf{M}^{spawn}_{p,a,s=1}`$ then
redistributes fish to natal grounds. Under $`\kappa = 1`$ and
$`\kappa = 2`$ it is applied to the spawning state above:

``` math
\mathbf{N}^{spawn}_{p,a} \leftarrow \left(\mathbf{N}^{spawn}_{p,a}\right)^{\top} \mathbf{M}^{spawn}_{p,a,s=1}
```

Under $`\kappa = 0`$ fish move, then home, and the $`t^{spawn}`$
mortality discount is taken afterwards at the natal grounds, as in the
population dynamics:

``` math
\mathbf{N}_{p,a}^{spawn} = \left[\left(\mathbf{N}_{p,a}\right)^{\top}\mathbf{M}_{p,\tau^{spawn},a,s=1}\mathbf{M}^{spawn}_{p,a,s=1}\right] \odot e^{-t^{spawn}\mathbf{Z}_{p,a,\tau^{spawn}}}
```

**Analytical plus-group solution.** For the spatial case, the scalar
geometric series does not correctly accumulate the plus group under
movement. Instead, the plus-group abundance vector
$`\mathbf{N}_{p,a_+}`$ is solved analytically using four annual
transition matrices that accumulate the effects of seasonal survival and
movement for both the penultimate age and the plus-group age under
fished and unfished conditions. Each annual matrix $`\mathbf{T}_{p,a}`$
is the year-long composition of the seasonal operators
$`\mathbf{T}_{p,\tau,a}`$ defined above, transposed into the column
convention so it acts on $`\mathbf{N}`$ directly:

``` math
\mathbf{T}_{p,a}^{\text{fished}} = \prod_{\tau=1}^{n_\tau} \left(\mathbf{T}_{p,\tau,a}\right)^{\top}
```

where the product is ordered sequentially across seasons, season 1
applied first. Under $`\kappa = 0`$ this reduces to the familiar
$`\prod_\tau \text{diag}(e^{-\mathbf{Z}_{p,a,\tau}}) \left(\mathbf{M}_{p,\tau,a,s=1}\right)^{\top}`$.
The plus-group equilibrium vector satisfies
$`\mathbf{N}_{p,a_+} = \mathbf{T}_{p,a_+} \mathbf{N}_{p,a_+} + \mathbf{T}_{p,a_+-1} \mathbf{N}_{p,a_+-1}`$,
which rearranges to the linear system:

``` math
\left(\mathbf{I} - \mathbf{T}_{p,a_+}^{\text{fished}}\right) \mathbf{N}_{p,a_+}^{\text{fished}} = \mathbf{T}_{p,a_+-1}^{\text{fished}} \mathbf{N}_{p,a_+-1}^{\text{fished}}
```

and the solution for both fished and unfished plus-group vectors is
obtained via matrix inversion.

Regional fished and unfished numbers-at-age per-recruit can then be
converted to *SSBPR* quantities. For regional fished *SSBPR*
($`SS{BPR}_{p,r}^{\text{fished}})`$, this is written as:

``` math
SS{BPR}_{p,r}^{\text{fished}} = \sum_{a}^{}N_{p,r,a}^{spawn,\text{fished}} \cdot W_{p,r,\tau^{spawn},a,s = 1}^{spawn} \cdot \text{Mat}_{p,r,\tau^{spawn},a,s = 1}
```

where $`N^{spawn}`$ is the spawning state defined above; the
$`t^{spawn}`$ mortality discount is already inside it and is not applied
again here.

Regional unfished $`SSBPR`$ ($`SS{BPR}_{p,r}^{\text{unfished}})`$ is
computed in a similar manner. When multiple populations are modeled,
effective spawning biomass per recruit at each population’s natal region
accounts for stray contributions, divided by $`npop_r`$ to preserve mass
balance:

``` math
\text{effSB}_{p_2} = SS{BPR}_{p_2, r^{natal}_{p_2}}^{fished} + \sum_{p \neq p_2} \frac{\phi_p}{npop_r} \cdot SS{BPR}_{p, r^{natal}_{p_2}}^{fished}
```

The global $`SPR`$ rate is then defined as:

``` math
SPR = \frac{\sum_{p}^{}\text{effSB}_p}{\sum_{p}^{}\text{effSB0}_p}
```

When $`n_p = 1`$, this simplifies to
$`SPR = \sum_r SS{BPR}_r^{fished} / \sum_r SS{BPR}_r^{unfished}`$.
$`F_{x}`$ can then be solved for using a non-linear function minimizer
by minimizing the following criteria for global $`SPR`$:

``` math
F_{x} = \arg\min_{F}\left\{ \left( \text{SPR}(F) - x\% \right)^{2} \right\}
```

Biological $`SPR`$-based reference points are regional ($`B_{p,r,x}`$)
and are derived by multiplying $`SS{BPR}_{p,r}^{\text{fished}}`$ by the
total mean recruitment (summed across regions) for population $`p`$ over
the recruitment years $`\mathcal{Y}`$:

``` math
B_{p,r,x} = SS{BPR}_{p,r}^{\text{fished}} \cdot \frac{1}{n_{\mathcal{Y}}}\sum_{y \in \mathcal{Y}}\sum_r{Rec}_{p,r,y}
```

Thus, the global $`SPR`$ calculations result in a single $`F_{x}`$ and
regional $`B_{p,r,x}`$ estimates.

##### Maximum Sustainable Yield (Beverton-Holt)

Similar to deriving spatial reference points for $`SPR`$ rates,
$`MSY`$-based reference points assuming a Beverton-Holt stock
recruitment relationship can be derived either assuming independent
populations without movement or a global population with movement
processes incorporated. In cases where density-dependence is defined
locally (i.e., area-specific stock-recruitment curves), local
$`MSY`$-based reference points can also be derived (Kapur et al., 2021).

###### Independent

In the case where independent spatial regions are assumed,
region-specific $`F_{r,msy}`$ and $`B_{r,msy}`$ estimates can be
obtained. All calculations are derived in the same manner as equations
described for computing $`MSY`$ in a single region case, with the
exception that demographic rates, fishery selectivity, retention
selectivity, and discard mortality rates additionally include a region
subscript. Virgin recruitment is defined regionally as:

``` math
\mu_{p,r}^{Rec} = \mu_p^{Rec}\zeta_{p,r}
```

Equilibrium recruitment per region is then derived analytically as:

``` math
{EqRec}_{p,r} = \mu_{p,r}^{Rec} \cdot \frac{4h_{p,r} \cdot \text{effSB}_{p,r} - (1-h_{p,r}) \cdot \text{effSB0}_{p,r}}{(5h_{p,r}-1) \cdot \text{effSB}_{p,r}}
```

$`F_{r,msy}`$ can then be solved for by minimizing (maximizing) yield
for each region independently:

``` math
F_{r,msy} = \arg\min_{F_{r}}\ \left\{-Yield_{r}\right\}
```

and $`B_{p,r,msy}`$ can then be written as:

``` math
B_{p,r,msy} = SS{BPR}_{p,r}^{fished} \cdot {EqRec}_{p,r}
```

###### Global

In a spatial context, global $`MSY`$ explicitly accounts for movement
dynamics and results in a single $`F_{msy}`$ estimate applied uniformly
across regions, but regional estimates of $`B_{r,msy}`$ because
recruitment parameters are defined regionally. This option is only valid
for single-population models ($`n_p = 1`$); multi-population models
should use the local $`MSY`$ approach given localized density-dependence
when multiple populations occur within the model.

The inputs, per-recruit accounting, seasonal mortality, movement, and
analytical plus-group solution for global $`MSY`$ follow the same
structure as described under global $`SPR`$ above, with $`F_x`$ replaced
by $`F_{msy}`$. Additionally, catch-at-age per recruit is accumulated
each season using only the landed fishing mortality,

``` math
\mathbf{F}^{\text{land}}_{a,\tau} = \sum_{f \in \mathcal{F}^{\text{land}}}\text{Frat}_{r,f,\tau} \cdot F_{\text{msy}} \cdot \text{Sel}_{r,a,s = 1,f}^{\text{Fsh}} \cdot \text{Sel}_{r,a,s=1,f}^{\text{Ret}}
```

taken from the fish where they actually are during the season:

``` math
C_{r,a,\tau} = \left\{ \begin{matrix}
\widetilde{N}_{r,a}^{\text{fished}} \cdot \dfrac{F^{\text{land}}_{r,a,\tau}}{Z_{r,a,\tau}} \cdot \left(1 - e^{-Z_{r,a,\tau}}\right), \quad \widetilde{\mathbf{N}}_{a}^{\text{fished}} = \left(\mathbf{N}_{a}^{\text{fished}}\right)^{\top}\mathbf{M}_{\tau,a,s=1} & \kappa = 0 \\
N_{r,a}^{\text{fished}} \cdot \dfrac{F^{\text{land}}_{r,a,\tau}}{Z_{r,a,\tau}} \cdot \left(1 - e^{-Z_{r,a,\tau}}\right) & \kappa = 1 \\
F^{\text{land}}_{r,a,\tau} \cdot \left[\left(\int_{0}^{1} e^{\mathbf{A}_{\tau,a}u}\,du\right)\mathbf{N}_{a}^{\text{fished}}\right]_{r} & \kappa = 2 \\
\end{matrix} \right.\ 
```

Catch is taken at the post-movement location under $`\kappa = 0`$, where
movement happens at the start of the season, and at the pre-movement
location under $`\kappa = 1`$, where it happens at the end.

Under $`\kappa = 2`$ fish redistribute among regions while they are
being caught, so the region-local $`\tfrac{F}{Z}(1 - e^{-Z})`$ form is
not valid and the season-integrated (spatial Baranov) abundance is
required instead. The integral runs over elapsed fraction of the season,
since $`\mathbf{A}_{\tau,a}`$ already has $`\Delta\tau_\tau`$ in both of
its terms, and is evaluated together with $`\exp(\mathbf{A}_{\tau,a})`$
from the single block exponential

``` math
\exp\begin{pmatrix} \mathbf{A} & \mathbf{I} \\ \mathbf{0} & \mathbf{0} \end{pmatrix} = \begin{pmatrix} e^{\mathbf{A}} & \int_{0}^{1} e^{\mathbf{A}u}\,du \\ \mathbf{0} & \mathbf{I} \end{pmatrix}
```

In every case $`\mathbf{N}_{a}^{\text{fished}}`$ is abundance at the
*start* of season $`\tau`$, advanced across seasons by
$`\mathbf{T}_{\tau,a}`$. This applies to the penultimate age and the
plus group as well as to the ages advanced through the main loop: their
catch is accumulated over the same seasonal sweep, so each season’s
catch is taken from the survivors of the preceding ones.

After computing $`SS{BPR}_{r}^{fished}`$ and $`SS{BPR}_{r}^{unfished}`$,
equilibrium recruitment is derived as:

``` math
{EqRec} = \mu^{Rec} \cdot \frac{4h \cdot \phi_F - (1-h) \cdot \phi_0}{(5h-1) \cdot \phi_F}
```

where $`\phi_F = \sum_r SS{BPR}_r^{fished}`$ and
$`\phi_0 = \sum_r SS{BPR}_r^{unfished}`$. Yield and $`B_{r,msy}`$ are
calculated as:

``` math
{Yield} = \sum_{\tau}^{}\sum_{a}^{}\sum_{r}^{} C_{r,a,\tau} \cdot W_{r,\tau,a,s = 1}^{spawn} \cdot {EqRec}
```

``` math
B_{r,msy} = SS{BPR}_{r}^{\text{fished}} \cdot {EqRec}
```

$`F_{msy}`$ can then be solved for using the following:

``` math
F_{msy} = \arg\min_{F}\ \left\{-Yield\right\}
```

###### Local

A key challenge in estimating local spatial reference points (i.e.,
meta-population dynamics) is that combinations of local fishing
mortality rates can sometimes be non-identifiable, because multiple
combinations of local reference points can produce similar solutions.
However, as highlighted by Kapur et al., 2021, local spatial reference
points under density-dependence can potentially be estimated by tracking
area-specific yields resulting from a single recruit in each spawning
area. This allows the yield surface to be defined and can be used to
compute local reference points such as $`F_{r,msy}`$ and $`B_{r,msy}`$.

The following inputs are required for computing local $`MSY`$:

- the relative fishing mortality between fishery fleets and seasons
  ($`\text{Frat}_{r,f,\tau}`$),
- fleet-specific total fishery selectivity
  ($`\text{Sel}_{r,y = y^{*},\tau,a,s = 1,f}^{\text{Fsh}}`$),
- fleet-specific retention selectivity
  ($`\text{Sel}_{r,y = y^{*},\tau,a,s = 1,f}^{\text{Ret}}`$),
- fleet-specific discard mortality rates
  ($`\delta_{r,y = n_y,\tau,f}`$),
- natural mortality for females
  ($`\text{Natmort}_{p,r,y = y^{*},a,s = 1}`$),
- spawning weight at age for females
  ($`W_{p,r,y = y^{*},\tau^{spawn},a,s = 1}^{spawn}`$),
- maturity at age for females
  ($`\text{Mat}_{p,r,y = y^{*},\tau^{spawn},a,s = 1}`$),
- seasonal movement matrices
  ($`\mathbf{M}_{p,y = y^{*},\tau,a,s = 1}`$),
- single-season spawning movement matrices when applicable
  ($`\mathbf{M}^{spawn}_{p,y = y^{*},a,s = 1}`$),
- spawn timing ($`t^{spwn}`$),
- the female recruitment sex ratio ($`\psi_{p,r,y = y^{*},s = 1}`$),
- seasonal recruitment proportions ($`\chi_{p,\tau}`$),
- an estimate of global virgin recruitment ($`\mu_p^{Rec}`$),
- the local steepness value to be used ($`h_{p,r}`$),
- stray rates ($`\phi_p`$),
- natal regions ($`r^{natal}_p`$),
- the recruitment proportions (apportionment) by area ($`\zeta_{p,r}`$),
  and
- an indicator for which fleets contribute to landed yield
  (`is_discard_fleet`).

To ensure identifiability, quantities are tracked by origin region
($`o`$) and destination region ($`r`$). Using standard per-recruit
calculations, each region is initialized with one female recruit:

``` math
N_{p,o,r,a = 1}^{\text{fished}} = \left\{ \begin{matrix}
\psi_{p,r,s = 1} \cdot \chi_{p,\tau=1} \cdot \zeta_{p,r},\ \ \text{if }o = r \\
0,\ \ \ \text{if }o\  \neq r \\
\end{matrix} \right.\ 
```

For multi-population models, population $`p`$ recruits only into its own
natal region. The same seasonal transition operator, spawning state, and
analytical plus-group solution described under global $`SPR`$ and global
$`MSY`$ are applied, with cohorts tracked by both origin $`o`$ and
destination $`r`$. Catch-at-age per-recruit takes the same three forms
in $`\kappa`$ given for global $`MSY`$, applied to each origin cohort
$`\mathbf{N}_{p,o,\cdot,a}^{\text{fished}}`$ separately and with
$`F_{r,msy}`$ now region-specific:

``` math
\mathbf{F}^{\text{land}}_{a,\tau} = \sum_{f \in \mathcal{F}^{\text{land}}}\text{Frat}_{r,f,\tau} \cdot F_{r,msy} \cdot \text{Sel}_{r,a,s = 1,f}^{\text{Fsh}} \cdot \text{Sel}_{r,a,s=1,f}^{\text{Ret}}
```

Each origin cohort is advanced across seasons by its own
$`\mathbf{T}_{p,\tau,a}`$ before its next season’s catch is taken.

Regional equilibrium recruitment is computed by solving a non-linear
Beverton-Holt stock-recruitment relationship that ensures internal
consistency. The specific formulation differs between single-population
and multi-population models.

**Single-population.** Equilibrium recruitment is tracked by origin
region ($`OrigEqRec_o`$) and solved such that the recruitment produced
at each destination region is self-consistent. The effective fished SSB
at destination region $`r`$ is the sum of SBPR contributions from all
origin regions weighted by their equilibrium recruitment:

``` math
EqSSB_{r}^{fished} = \sum_{o}^{} SBPR_{o,r}^{fished} \cdot OrigEqRec_o
```

The Beverton-Holt parameters for each destination region are defined as:

``` math
A_r = 4h_r \zeta_r R_0, \quad B_r = (1-h_r)\sum_{o}^{} SBPR_{o,r}^{unfished} \cdot R_0 \cdot \zeta_o, \quad C_r = 5h_r - 1
```

Destination equilibrium recruitment is then:

``` math
DestEqRec_r = \frac{A_r \cdot EqSSB_r^{fished}}{B_r + C_r \cdot EqSSB_r^{fished}}
```

Newton-Raphson’s method adjusts $`OrigEqRec_o`$ until
$`OrigEqRec_o = DestEqRec_o`$ for all $`o`$. The Jacobian is derived
analytically via the quotient rule applied to the BH formula and the
chain rule through the spatial redistribution of SSB:

``` math
J_{r,o} = \delta_{r,o} - \frac{A_r B_r}{(B_r + C_r \cdot EqSSB_r^{fished})^2} \cdot SBPR_{o,r}^{fished}
```

**Multi-population.** Equilibrium recruitment is tracked by population
($`Req_p`$) at each population’s natal region, with stray rates coupling
the system across populations. The effective fished SSB at population
$`p_2`$’s natal region accumulates contributions from all populations,
divided by $`npop_r`$ to preserve mass balance:

``` math
\text{effSSB}_{p_2}^{fished} = SBPR_{p_2, r^{natal}_{p_2}}^{fished} \cdot Req_{p_2} + \sum_{p \neq p_2} \frac{\phi_p}{npop_r} \cdot SBPR_{p, r^{natal}_{p_2}}^{fished} \cdot Req_p
```

Virgin effective SSB (used to define the unfished equilibrium) is:

``` math
\text{effSSB0}_{p_2}^{virgin} = SBPR_{p_2, r^{natal}_{p_2}}^{unfished} \cdot R_{0,p_2} + \sum_{p \neq p_2} \frac{\phi_p}{npop_r} \cdot SBPR_{p, r^{natal}_{p_2}}^{unfished} \cdot R_{0,p}
```

The Beverton-Holt parameters for each population are defined at its
natal region:

``` math
A_{p_2} = 4h_{p_2, r^{natal}_{p_2}} R_{0,p_2}, \quad B_{p_2} = (1-h_{p_2, r^{natal}_{p_2}}) \cdot \text{effSSB0}_{p_2}^{virgin}, \quad C_{p_2} = 5h_{p_2, r^{natal}_{p_2}} - 1
```

Destination equilibrium recruitment by population is then:

``` math
DestEqRec_{p_2} = \frac{A_{p_2} \cdot \text{effSSB}_{p_2}^{fished}}{B_{p_2} + C_{p_2} \cdot \text{effSSB}_{p_2}^{fished}}
```

Newton-Raphson’s method adjusts $`Req_p`$ until $`Req_p = DestEqRec_p`$
for all $`p`$. The Jacobian accounts for cross-population coupling
through stray rates:

``` math
J_{p_2, p} = \delta_{p_2, p} - \frac{A_{p_2} B_{p_2}}{(B_{p_2} + C_{p_2} \cdot \text{effSSB}_{p_2}^{fished})^2} \cdot \phi_{p \to p_2} \cdot SBPR_{p, r^{natal}_{p_2}}^{fished}
```

where $`\phi_{p \to p_2} = 1`$ if $`p = p_2`$ and
$`\phi_{p \to p_2} = \phi_p / npop_r`$ otherwise.

In both cases, total yield and $`B_{p,r,msy}`$ are then defined as:

``` math
Yield_{p,r} = \sum_{o}^{}\left(\sum_{\tau}^{}\sum_{a}^{} C_{p,o,r,a,\tau} \cdot W_{p,r,\tau,a,s=1}^{spawn}\right) \cdot \zeta_{p,o} \cdot OrigEqRec_p
```

``` math
B_{p,r,msy} = \sum_{o}^{} SBPR_{p,o,r}^{fished} \cdot OrigEqRec_p
```

``` math
F_{r,msy} = \arg\min_{F_{r,msy}} \left\{-\sum_{p}\sum_r Yield_{p,r}\right\}
```

#### Uncertainty in Reference Points

Every reference point above is solved with the estimated quantities
handed in as fixed data, so each comes back as a single number. However,
we also note that projections can be done internally to obtain standard
errors from associated reference points. Nonetheless, in cases where
reference points and projections are not computed internally inside the
model, they are not fixed quantities and are built from selectivity,
natural mortality, weight at age, and where a stock recruitment curve is
used, $`R_0`$ and steepness, all of which the assessment estimated with
error.

Let $`\boldsymbol{p}`$ be everything the model estimated stacked into
one vector, and $`\Sigma`$ its covariance matrix from `sdreport`. Every
reference point in this vignette is the value of $`F`$ that minimizes
some criterion $`h(\boldsymbol{p}, F)`$, a curve built so that its
lowest point sits at the answer we want: for $`F_{msy}`$ that criterion
is negative equilibrium yield, and for $`F_{x\%}`$ it is the squared
distance between $`SSBPR_F / SSBPR_0`$ and the target. There is no
formula for the answer, which is what makes the uncertainty awkward.
$`F^*`$ exists only as the solution to that minimization.

##### Delta method

Here, we will work on the log scale, since fishing mortalities and
biomasses are positive, and write $`x^* = \log F^*`$. Define the
sensitivity of the reference point to each estimated parameter:

``` math
d_j = \frac{\partial x^*}{\partial p_j}
```

which tells us if parameter $`j`$ moves by one unit, the reference point
moves by $`d_j`$. Collecting the $`d_j`$ into a row vector
$`\boldsymbol{d}`$,

``` math
Var(\log F^*) \approx \boldsymbol{d} \Sigma \boldsymbol{d}^\top
```

which says that the uncertainty in the reference point is the
uncertainty in the parameters, weighted by how strongly each one moves
it. This is the variance of a weighted sum (i.e., the matrix algebra),
with the sensitivities as weights and $`\Sigma`$ supplying the
covariance between every pair of parameters. A 95% interval is
$`F^* \exp\left(\pm 1.96 \sqrt{\boldsymbol{d} \Sigma \boldsymbol{d}^\top}\right)`$,
which stays positive and is asymmetric on the natural scale.

Writing the same quantity out term by term shows what earns a parameter
a place in that interval:

``` math
\boldsymbol{d} \Sigma \boldsymbol{d}^\top = \sum_j d_j^2 \Sigma_{jj} + \sum_{j \neq k} d_j d_k \Sigma_{jk}
```

which says that each parameter contributes on its own, and then every
pair contributes again through its correlation. The first sum is a
product rather than a trade off, so a parameter widens the interval only
if it both moves the reference point and is itself uncertain, and either
factor near zero removes it entirely. Recruitment scale is a good
example: it is estimated with real uncertainty, but it cannot move a
per-recruit quantity like $`F_{x\%}`$, so $`d_j`$ is zero and it drops
out no matter how uncertain it is. The second sum then adds to or
subtracts from the total, so parameters that are correlated and push the
reference point in opposite directions partly offset one another.

The sensitivities come from the minimization itself. The argument is
easiest to follow as a walk along the criterion curve.

Start at the solution. The criterion is flat there, because that is what
being at the bottom means: its slope is zero.

Now change $`p_j`$ a little. The whole curve deforms, and the place you
are standing is no longer the bottom, so the slope underneath you is no
longer zero. Say it has become $`0.3`$, meaning the criterion now rises
as $`x`$ increases.

To find the new bottom, walk until the slope is back to zero. Walking
changes the slope, at a rate set by how sharply the curve bends. Say the
slope changes by $`2`$ for every unit of $`x`$ you cover. You need to
shed $`0.3`$ of slope, so you walk $`0.3 / 2 = 0.15`$, and you walk to
the left, since the slope was positive and you need to bring it down.

That distance is the sensitivity. The solution moves by the slope the
parameter gave you, divided by the rate the slope changes as you walk,
with the minus sign giving the direction:

``` math
d_j = -\ \frac{\text{slope gained per unit of } p_j}{\text{slope shed per unit of } x}
```

![Changing a parameter changes the criterion (dashed) away from its
fitted shape (solid), leaving a non-zero slope (blue) at the old
solution. The new solution is how far you must walk to get rid of that
slope. Both panels get the same parameter change, so both pick up the
same slope, but the flatter curve on the right gets rid of it four times
more slowly and the solution travels four times
further.](figures/i_refpt_sensitivity.png)

Changing a parameter changes the criterion (dashed) away from its fitted
shape (solid), leaving a non-zero slope (blue) at the old solution. The
new solution is how far you must walk to get rid of that slope. Both
panels get the same parameter change, so both pick up the same slope,
but the flatter curve on the right gets rid of it four times more slowly
and the solution travels four times further.

Both quantities in that fraction are rates of change of the slope, so
both are second derivatives of the criterion. Writing them that way,

``` math
d_j = -\frac{\partial^2 h / \partial x \partial p_j}{\partial^2 h / \partial x^2}
```

which is the same statement: the numerator is the slope gained, measured
per unit of $`p_j`$, and the denominator is the slope shed, measured per
unit of $`x`$. Their ratio has units of $`x`$ per unit of $`p_j`$, which
is what a sensitivity should be.

This is where the familiar intuition about flat topped yield curves
becomes a number. A curve that bends slowly sheds slope slowly, so the
solution has to travel a long way before it is flat again, and the
interval widens accordingly.

##### Simulation

The delta method replaces the reference point with a straight line in
$`\boldsymbol{p}`$ (i.e., because it is a derivative), which is accurate
near the estimates but can mislead where the reference point minmization
criterion is strongly curved. The alternative drops the linearization
entirely and instead does a random draw:

``` math
\boldsymbol{p}^{(b)} \sim MVN(\hat{\boldsymbol{p}}, \Sigma), \qquad b = 1, \ldots, B
```

Then for each draw rebuild the population dynamics, re-solve the
reference point, and take the interval from the quantiles of the
resulting $`F^{*(b)}`$. Where the linearization holds the two approaches
agree closely, and a disagreement is the signal that the delta method
interval should not be trusted.

##### Correlated quantities

Stock status compares a current quantity against a reference point, and
the two are built from the same parameters. $`SSB_{n_y}`$ and $`B_{40}`$
both rise when estimated recruitment scale rises, so much of the error
cancels in their ratio. Treating their intervals as independent
overstates the uncertainty in status, sometimes by a factor of two or
more. Both methods propagate the ratio through the same calculation
rather than combining intervals afterwards, so the cancellation is
retained.

##### What is not propagated

Only estimated quantities contribute. Maturity at age, natural mortality
where it is fixed, steepness where it is fixed, and anything switched
off through `mapping` are treated as known and contribute exactly zero.
An interval can therefore be tight because the quantities driving it
were fixed rather than because the reference point is well determined,
which is worth checking before reporting one.

## Deriving Catch Advice and Projections

A core part of the assessment process is to convert reference point
estimates into catch advice. In the following sections, we will
mathematically describe how catch advice is derived, and proceed to
provide code examples for demonstration. To conduct projections from the
terminal year, users must define the following quantities:

- Terminal year estimates of numbers-at-age,
- A user defined period of recruitment values to use,
- A user defined period of weight-at-age values to use for projections,
- A user defined period of natural mortality-at-age values to use for
  projections,
- A user defined period of maturity-at-age values to use for
  projections,
- A user defined period of fishery selectivity values to use for
  projections,
- A user defined period of movement values to use for projections,
- Terminal year estimates of fishing mortality,
- Fishing mortality rate to use to decrement the population.

Optionally, users can define:

- Biological reference points to use to project fishing mortality in
  subsequent years, if a harvest control rule is utilized, and
- A function describing a harvest control rule.

In the first year of the projection period, projected fishing mortality
is determined with estimates of fishing mortality in the terminal year
of the assessment:

``` math
projF_{r,\tau,y} = \sum_f Fmort_{r,y = term,\tau,f}
```

Total mortality can then be computed as:

``` math
F_{r,\tau,y,a,s,f} = projF_{r,\tau,y} \cdot Frat_{r,f,\tau} \cdot Sel^{Fsh}_{r,y,a,s,f}
```

where the terminal year ratio $`Frat`$ splits into a seasonal split and
a within-season fleet split,

``` math
Frat_{r,f,\tau} = \underbrace{\frac{\sum_f Fmort_{r,y=term,\tau,f}}{\sum_\tau \sum_f Fmort_{r,y=term,\tau,f}}}_{\text{seasonal split } \phi_{r,\tau}} \cdot \underbrace{\frac{Fmort_{r,y=term,\tau,f}}{\sum_f Fmort_{r,y=term,\tau,f}}}_{\text{fleet split } \varphi_{r,\tau,f}}
```

so that an annual fishing mortality $`projF_{r,y}`$ is distributed as
$`projF_{r,\tau,y} = projF_{r,y} \cdot \phi_{r,\tau}`$. Writing it this
way changes nothing for the options below, since $`\phi \cdot \varphi`$
recovers $`Frat`$ exactly, but it separates the two allocations so that
catch-constrained projections can solve for a seasonal fishing mortality
while holding the fleet split fixed (see *Projecting on a Catch
Target*). Seasons the terminal year did not fish have
$`\phi_{r,\tau} = 0`$ and $`\varphi_{r,\tau,f} = 0`$.

``` math
Z_{p,r,\tau,y,a,s} = \sum_f F_{r,\tau,y,a,s,f} + NatMort_{p,r,y,a,s} \cdot \Delta\tau_\tau
```

Similarly, projected numbers at age in the first year utilizes estimates
of numbers at age in the terminal year of the assessment, for which
movement has already been applied. A seasonal exponential mortality
model is then used to determine the numbers at age in the next year
($`y+1`$):

``` math
projN_{p,r,\tau,y,a,s} = N_{p,r,\tau=1,y = term,a,s}
```

``` math
\begin{aligned}
projN_{p,r,\tau+1,y,a,s} &= projN_{p,r,\tau,y,a,s}\exp(-Z_{p,r,\tau,y,a,s}), \quad \text{for } \tau < n_\tau \\
projN_{p,r,1,y+1,a+1,s} &= projN_{p,r,n_\tau,y,a,s}\exp(-Z_{p,r,n_\tau,y,a,s}), \quad \text{for } 1 \leq a < a_+
\end{aligned}
```

Quantities of spawning stock biomass can then be computed as:

``` math
projSSB_{p,r,y} = \sum_a projN_{p,r,\tau^{spawn},y,a,s=1}W_{p,r,\tau^{spawn},y,a,s=1}Mat_{p,r,\tau^{spawn},y,a,s=1}
```

Projected total biomass is accumulated at the same point in the season,
but over all ages and both sexes rather than mature females only, and
without the maturity weighting:

``` math
projTotBiom_{p,r,y} = \sum_s^{n_s} \sum_a^{a_+} projN_{p,r,\tau^{spawn},y,a,s}W_{p,r,\tau^{spawn},y,a,s}
```

This is the same definition the estimation model uses for $`TotBiom`$,
so the projected series continues the estimated one without a
discontinuity at the terminal year. It is returned as `proj_Total_Biom`.

Additionally, quantities of projected catch can be derived using
Baranov’s catch equation:

``` math
projC^a_{p,r,\tau,y,a,s,f} = \frac{Fmort_{r,\tau,y,f}Sel^{Fsh}_{r,y,a,s,f}}{Z_{p,r,\tau,y,a,s}} projN_{p,r,\tau,y,a,s} \left[1-\exp(-Z_{p,r,\tau,y,a,s})\right]
```

``` math
projCatch_{p,r,\tau,y,f} = \sum_a^{a_+} \sum_s^{n_s} projC^a_{p,r,\tau,y,a,s,f} \cdot W_{p,r,\tau,y,a,s,f}
```

Fishing mortality in the next year can then be projected forward using
either a harvest control rule, or projected forward using user inputs:

``` math
projF_{r,y+1} = 
\begin{cases}
f(SSB_{r,y};\, BRP_{r,y};\, FRP_{r,y}) & \text{if using a HCR}  \\ 
f(Finput_{r,y}) & \text{if using a user defined fishing mortality rate} 
\end{cases}
```

where $`f()`$ is a harvest control function that takes the inputs
$`SSB`$, $`BRP`$ (biological reference points), and $`FRP`$ (a fishery
reference point). Alternatively, $`f()`$ can be a user defined matrix of
fishing mortality rates to use during the projection period across
regions. Projected fishing mortality is then summed with natural
mortality to compute the projected total mortality in a given projection
year.

Both of these options set fishing mortality for year $`y+1`$ from
quantities known at the end of year $`y`$. A third option instead
constrains the catch itself, and is described next.

### Projecting on a Catch Target

Rather than specifying fishing mortality, users may specify the catch
$`\tilde{C}_{r,y}`$ to be removed and solve for the fishing mortality
that removes it. All estimated quantities and demographic assumptions
are unchanged; only $`projF`$ moves. Formally, we require

``` math
\sum_p \sum_\tau \sum_f projCatch_{p,r,\tau,y,f}\big(projF_{r,y}\big) = \tilde{C}_{r,y}
```

This cannot be inverted in closed form. Projected catch in region $`r`$
is a function of fishing mortality in *every* region, because movement
redistributes fish between the seasons over which catch accumulates;
under continuous movement (`move_timing = 2`) catch is built on a
season-integrated abundance that couples regions within a season as
well. Where age-0 Beverton-Holt recruitment is used, $`projF_{r,y}`$
additionally alters $`projSSB_{p,r,y}`$ and hence the recruitment
entering that same year. The left hand side is therefore the entire
seasonal projection cycle, and $`projF`$ is obtained numerically by
evaluating that cycle at trial values until the equality holds.

Because $`projCatch`$ increases monotonically in $`projF`$, a single
unconstrained region is bracketed on $`[0, F^{max}]`$ and bisected,
where failure to reach $`\tilde{C}_{r,y}`$ at $`F^{max}`$ identifies the
target as unattainable. Where several regions are solved together, the
system is solved jointly on the log scale, so that residuals are
relative catch errors,

``` math
\varepsilon_r = \log\left(\sum_p \sum_\tau \sum_f projCatch_{p,r,\tau,y,f}\right) - \log \tilde{C}_{r,y}
```

Targets may be specified annually or seasonally. Given annual targets, a
single $`projF_{r,y}`$ is solved per region and allocated over seasons
using the terminal year seasonal split $`\phi_{r,\tau}`$ defined above.
Given seasonal targets $`\tilde{C}_{r,\tau,y}`$, that allocation is
released and a separate $`projF_{r,\tau,y}`$ is solved for each season,
subject to the fleet split $`\varphi_{r,\tau,f}`$ remaining fixed. In
the seasonal case the year is solved sequentially over $`\tau`$, which
is exact because catch in season $`\tau`$ depends only on fishing
mortality in seasons $`\tau' \leq \tau`$:

``` math
\frac{\partial\, projCatch_{p,r,\tau,y,f}}{\partial\, projF_{r,\tau',y}} = 0, \quad \tau' > \tau
```

Targets are set on regions, not on populations. Fishing mortality has no
population index, so where several populations occupy a region there is
a single rate $`projF_{r,y}`$ to solve against several targets, and the
division of catch between them follows their relative abundance and
selectivity:

``` math
\frac{projCatch_{p,r,\tau,y,f}}{projCatch_{p',r,\tau,y,f}} \;\; \text{is set by } projN \text{ and } Sel^{Fsh}, \text{ not by } projF_{r,y}
```

which is the expected behavior of a fishery that cannot select on
population identity. Population-specific catch should therefore be
summed to a regional total before being supplied. The realized split is
still available in `proj_Catch`, which retains its population dimension,
and comparing it against an expected split is a useful diagnostic of
movement and relative abundance. Where populations are region-exclusive
the two quantities coincide and no aggregation is needed.

Years in which no target is supplied revert to the harvest control rule
or user-specified fishing mortality described above, so that a
projection may combine a period of prescribed catch with a subsequent
period under a management procedure. Projection year 1 reproduces the
terminal assessment year at $`\sum_f Fmort_{r,y=term,\tau,f}`$ unless it
too is constrained, which is appropriate where the terminal year is
incomplete and its catch is itself projected.

Recruitment dynamics are then projected in each year following the
initial projection year. In particular, several recruitment projection
options are available. These include both deterministic predictions as
well as the ability to incorporate stochasticity into recruitment
projections.

In particular, deterministic recruitment has the option to be projected
forward as `zero`:

``` math
projN_{p,r,\tau=1,y,1,s} = 0, \quad \text{if } y > 1
```

where no recruitment occurs. Deterministic recruitment can also be
projected forward using mean recruitment (`mean_rec`) from a matrix of
estimated recruitment values from the assessment model supplied by the
user:

``` math
projN_{p,r,\tau=1,y,1,s} = \frac{\sum_y Rec_{p,r,y}}{n} \cdot \chi_{p,\tau=1} \cdot \psi_{p,r,s}, \quad \text{if } y > 1
```

Alternatively, users can also specify a Beverton-Holt stock recruitment
function (`bh_rec`) to be used for deterministic recruitment projection,
which then requires users to supply the necessary parameter inputs. In
the case where local recruitment is specified, this is computed as
(i.e., metapopulation dynamics):

``` math
projN_{p,r,\tau=1,y,1,s} = \frac{4\cdot h_{p,r} \cdot R_{p,r,0} \cdot projSSB_{p,r}}{SSB_{p,r}^{\text{unfished}} \cdot (1 - h_{p,r}) + projSSB_{p,r} \cdot (5 \cdot h_{p,r} - 1)}
```

By contrast, if global recruitment is specified, this is computed as:

``` math
projN_{p,r,\tau=1,y,1,s} = \left( \frac{4\cdot h_p \cdot R_{p,0} \cdot \sum_r projSSB_{p,r}}{\sum_r SSB_{p,r}^{\text{unfished}} \cdot (1 - h_p) + \sum_r projSSB_{p,r} \cdot (5 \cdot h_p - 1)} \right) \zeta_{p,r}
```

where density-dependence occurs globally, and a recruitment
apportionment parameter is utilized to partition global recruits in a
given year.

Lastly, users can specify recruitment projections to be stochastic,
wherein an inverse Gaussian (`inv_gauss`) distribution parameterized
based on estimated recruitment values from the assessment model is
utilized to project recruitment into the future:

``` math
\text{AMeanRec}_{p,r} = \frac{1}{Y} \sum_{y = avg}^{Y} \text{Rec}_{p,r,y}
```

``` math
\text{HMeanRec}_{p,r} = \left( \frac{1}{Y} \sum_{y = avg}^{Y} \frac{1}{\text{Rec}_{p,r,y}} \right)^{-1}
```

``` math
\gamma_{p,r} = \frac{\text{AMeanRec}_{p,r}}{\text{HMeanRec}_{p,r}}, \quad \beta_{p,r} = \text{AMeanRec}_{p,r}, \quad \delta_{p,r} = \frac{1}{\gamma_{p,r} - 1}
```

For each year a random draw is made from a standard normal distribution,
which is then transformed:

``` math
\psi_y = B_y^2, \quad \text{where } B_y \sim N(0,1)
```

``` math
\omega_{p,r,y} = \beta_{p,r} \left( 1 + \frac{\psi_y - \sqrt{4 \delta_{p,r} \psi_y + \psi_y^2}}{2 \delta_{p,r}} \right)
```

``` math
\zeta_{p,r,y} = \beta_{p,r} \left( 1 + \frac{\psi_y + \sqrt{4 \delta_{p,r} \psi_y + \psi_y^2}}{2 \delta_{p,r}} \right)
```

``` math
\theta_{p,r,y} = \frac{\beta_{p,r}}{\beta_{p,r} + \omega_{p,r,y}}
```

Then, a draw is conducted $`\sim U(0,1)`$, and simulated recruitment is
defined as:

``` math
\text{Rec}_{p,r,y}^{\text{sim}} =
  \begin{cases}
\omega_{p,r,y}, & \text{if } U_y \leq \theta_{p,r,y} \\
\zeta_{p,r,y}, & \text{otherwise}
\end{cases}
```

Thus, this inverse Gaussian mixture ensures the simulated values have
approximately the correct mean and variability based on historical
recruitment values.

Recruitment is the only stochastic element of a projection. The
state-space numbers at age (`NAA_re`, see the model options vignette)
are **not** projected: numbers past the terminal year advance
deterministically, so a projection run from a state-space fit leaves
that process error out and its spread is understated by it. The closed
loop operating model is a separate path and does hold the state into the
future.

After recruitment processes occur, movement is applied (only in
projected years $`y > 1`$, as it has already been accounted for in the
terminal year estimates of numbers at age), followed by the seasonal
exponential mortality model. Projected spawning stock biomass and catch
are then derived, and fishing mortality in subsequent years is updated
accordingly. Catch advice for the year following the terminal assessment
year corresponds to the projected catch in projection year 2 (i.e.,
$`projCatch_{r, y = 2, f}`$).

### How the Projection Module is Organized

[`Do_Population_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md)
is a loop over projection years. Within each year it does four things in
order, which determines what each `fmort_opt` setting is able to
condition on.

1.  **Generate this year’s recruitment.** For all recruitment options
    other than age-0 Beverton-Holt (`bh_rec_opt$rec_lag = 0`), the
    year’s recruitment is known before the year runs, because it depends
    on a previous year’s spawning biomass. It is apportioned across
    regions, sexes, and seasons and inserted into the first age class.
2.  **Figure out this year’s fishing mortality**, $`projF_{r,\tau,y}`$,
    by region and season. Which rule does this is what `fmort_opt`
    selects; see the table below.
3.  **Run the season loop.** For each season in turn: insert any
    seasonal recruits, build $`F_{r,\tau,y,a,s,f}`$ and
    $`Z_{p,r,\tau,y,a,s}`$, apply movement, apply mortality and (in the
    last season) ageing, derive spawning biomass in the spawning season,
    and derive catch with the Baranov equation.
4.  **Set next year’s fishing mortality**, where the rule is one that
    works off this year’s outcome (the harvest control rule options).

#### Setting Projected Fishing Mortality

Four options are available, and they differ in *when* $`projF`$ can be
known and therefore in where in the annual cycle they are applied.

| `fmort_opt` | $`projF_{r,y}`$ is set from | Applied at |
|----|----|----|
| `"Input"` | `f_ref_pt[r, y-1]`, a fixed user-supplied $`F`$ | end of year $`y-1`$ |
| `"HCR"` | `HCR_function()` of region $`r`$’s own SSB in year $`y-1`$ | end of year $`y-1`$ |
| `"HCR_global"` | `HCR_function()` of SSB summed over all regions in year $`y-1`$ | end of year $`y-1`$ |
| `"Catch"` | solved so that realized catch equals `catch_input[r, y]` | start of year $`y`$ |

The first three depend only on the *previous* year’s quantities, so they
are computed at the end of the previous year. This is why
`f_ref_pt[r, y]` sets the fishing mortality applied in year $`y+1`$
rather than year $`y`$.

**`catch_input` does not have that lag.** `catch_input[r, y]` is the
catch taken *during* projection year $`y`$, aligned with
`proj_Catch[, r, y, , ]` in the returned list. The two conventions
differ, so take care when mixing them.

Under every option, projection year 1 replays the terminal assessment
year at $`\sum_f Fmort_{r,y=term,\tau,f}`$, and the first actual
projected year is year 2. The one exception is
`catch_terminal_yr = TRUE`, described below.

#### Arguments for Catch Targets

The equations of the catch solve is given under *Projecting on a Catch
Target* above. The arguments controlling it are:

- **`catch_input`** holds the targets, and its shape selects annual or
  seasonal targeting. Given `[n_regions, n_proj_yrs]`, one annual
  fishing mortality per region is solved and distributed at the terminal
  year seasonal splits. Given `[n_regions, n_proj_yrs, n_seas]`, a
  separate fishing mortality is solved per region and season. Either way
  the fleet split within a season is kept at terminal year ratios, so
  fleet-specific targets are not supported. `catch_input[r, y]` is the
  catch taken *in* year `y`, which is not the same convention as
  `f_ref_pt[r, y]`, which sets fishing mortality in year `y + 1`.
- **`catch_fallback_opt`** (`"HCR"`, `"HCR_global"`, or `"Input"`)
  governs years left `NA`. Note that `NA` (no target, use the fallback)
  and `0` (a target of no fishing) mean different things, and that a
  year must be either fully specified or fully `NA` across regions and
  seasons.
- **`catch_terminal_yr`** additionally solves projection year 1. This
  overrides the fishing mortality the assessment estimated for that
  year, and so changes the numbers-at-age entering year 2. With
  $`n_\tau > 1`$ the terminal year takes all of its seasons from the
  terminal numbers-at-age rather than propagating them, so only the last
  season’s fishing mortality feeds into year 2; earlier seasons still
  take their catch but do not otherwise feed forward.
- **`catch_f_max`** bounds the search, and **`catch_tol`** and
  **`catch_max_iter`** control convergence.

Two returned quantities support the option. `proj_F_seas`
`[n_regions, n_proj_yrs + 1, n_seas]` breaks `proj_F` out by season, and
is the only place the answer lives when seasonal targets are used.
`proj_catch_resid`, shaped like `catch_input`, holds the relative miss
$`\varepsilon_r`$ on each target and is `NA` for years without one. It
should be checked directly rather than relying on warnings alone.

#### Constraining the Rule’s Catch

A control rule returns a fishing mortality before the year has run, and
the only catch it can see is the previous year’s. A cap on the catch, or
a limit on how far the catch may move from one year to the next,
therefore cannot be written inside the rule exactly (i.e., limits on
catch itself on the control rule). `F_constraint` applies such a
constraint at the start of the year instead, where the year’s numbers at
age are known: each constraint is a function of the fishing mortality
vector the rule (or `f_ref_pt` under `"Input"`) gave and a `state` list,
and returns the fishing mortality to fish at. It runs from projection
year 2 on, since year 1 replays the terminal year, and never in a year
solved to a catch target.

The `state` list holds `y`, the rule’s fishing mortality `F_rule`, the
previous year’s retained catch by region `last_catch` and spawning
biomass `SSB`, this year’s starting numbers at age `NAA`, and two
functions built on this year’s numbers. `catch_at_F(F)` returns the
retained catch each region would take at an annual fishing mortality,
and `F_at_catch(target, F)` returns the fishing mortality that takes
`target` where it is given and keeps `F` where it is `NA`, solved
jointly across regions the same way a catch target is. Catch is in the
units of `proj_Catch`, summed over populations, seasons and fleets.

Two constraints are built in. `catch_cap(cap)` lowers the fishing
mortality wherever the catch the rule would take is above the cap; the
cap is one value, one per region, or a matrix by region and year indexed
as `catch_input` is. `catch_stability(down, up)` keeps each year’s catch
within a band of the previous year’s, lowering or raising the fishing
mortality to the nearer edge, and leaves a region alone when it took no
catch the year before. Both take `scope = "region"` (the default),
applied to each region’s own catch, or `scope = "global"`, applied to
the catch summed over regions with the allowed total shared across
regions in proportion to the catch the rule would have taken. Note that
`"global"` is the companion to `fmort_opt = "HCR_global"`, which reads
one stock status across regions, but either scope runs under either
rule. A list of constraints is applied in the order given, each reading
the fishing mortality the one before it returned, so a cap goes last
when nothing is to exceed it. `proj_F_rule` in the returned list holds
the fishing mortality before any constraint, so a year where it differs
from `proj_F` is a year a constraint was invoked.

## Code Demonstration

In the subsequent sections, we will demonstrate how reference points,
catch projections, catch advice, and stochastic projections can be
derived and conducted using `SPoRC`. These features rely on users to
have a report file from a `SPoRC` model, and we have generally coded
this in a way that there is flexibility for users to define how
projections are done.

### Getting Reference Points

#### Single Region

To illustrate how reference points are derived, we begin by extracting
the report file from the single-region sablefish case study
(sgl_rg_sable_rep). We then call the Get_Reference_Points function to
calculate the reference points. In the example below, we estimate the
$`F_{40}`$ and $`B_{40}`$ values in a single-region context. This
requires passing the sablefish data file (`sgl_reg_sable_data`) to the
data argument, the report file to the rep argument, and setting the SPR
rate (`SPR_x`) to 0.4. We also specify that the reference point is
SPR-based and pertains to a single region. Additional inputs include the
first year of recruitment used for calculating $`B_{40}`$, the
recruitment age (which excludes the last `rec_age` years when computing
the mean), the timing of spawning, and the sex ratio used in the
$`B_{40}`$ calculation. Alternatively, `calc_rec_yrs` takes the model
years to average recruitment over directly (e.g., `calc_rec_yrs = 1:65`
for every year of the sablefish model), overriding `calc_rec_st_yr` and
`rec_age`. The mean recruitment used is returned as `mean_rec`, by
population and region. Note that the sablefish example does not utilize
a stock recruitment relationship. However, if a Beverton-Holt stock
recruitment relationship is utilized and users want to estimate
MSY-based reference points, this can be derived by setting
`what = 'BH_MSY'`. The `n_avg_yrs` argument controls how many terminal
years of demographic rates (selectivity, natural mortality, weight,
maturity) are averaged before computing reference points; the default is
1 (terminal year only). The `is_discard_fleet` argument (relevant only
for MSY methods) is an integer vector of length `n_fish_fleets`
indicating which fleets should be excluded from landed yield
calculations (0 = landing fleet, 1 = discard-only fleet).

``` r

data("sgl_rg_sable_rep") # read in single region report
data("sgl_rg_sable_data") # read in single region data

# single area model
sgl_ref_pt <- Get_Reference_Points(data = sgl_rg_sable_data,
                                   rep = sgl_rg_sable_rep,
                                   SPR_x = 0.4,
                                   type = 'single_region',
                                   what = 'SPR',
                                   calc_rec_st_yr = 20,
                                   rec_age = 2
                                   )
sgl_ref_pt$f_ref_pt # F40
sgl_ref_pt$b_ref_pt # B40
```

#### Multi Region

In the following, we will demonstrate how spatial reference points can
be derived. In general, this is similar to the single region case,
except that a spatial model and associated report files will be needed.
Again, we will use the five-region sablefish case study as an example,
where we will estimate both independent SPR rates and global SPR rates.
In contrast to the single region case, `type` would now need to be
specified as `multi_region`. Additionally, for independent SPR rates
where movement dynamics are ignored, `what` is now set at
`independent_SPR`. All the other arguments are defined the same as the
example above. Given that these are treated as independent populations,
fishery reference points and biological reference points are
region-specific and can be applied accordingly.

``` r

data("mlt_rg_sable_rep") # read in multi region report
data("mlt_rg_sable_data") # read in multi region data

# multi region model with independent SPR
mlt_ref_pt_indp <- Get_Reference_Points(data = mlt_rg_sable_data,
                                        rep = mlt_rg_sable_rep,
                                        SPR_x = 0.4,
                                        type = 'multi_region',
                                        what = 'independent_SPR',
                                        calc_rec_st_yr = 20,
                                        rec_age = 2,
                                        sex_ratio_f = array(0.5, dim = c(mlt_rg_sable_data$n_pop,
                                                                         mlt_rg_sable_data$n_regions))
                                        )
mlt_ref_pt_indp$f_ref_pt # F40
mlt_ref_pt_indp$b_ref_pt # B40
```

By contrast, users can also specify global SPR rates. This involves
simply changing the `what` argument to `global_SPR`, which results in a
single $`F_{40}`$ being estimated, but region-specific $`B_{p,r,40}`$
given that regional estimates of recruitment are utilized. Note that the
$`F_{40}`$ outputs 5 values for the 5 regions modeled in the case study,
but these values are all identical.

``` r

data("mlt_rg_sable_rep") # read in multi region report
data("mlt_rg_sable_data") # read in multi region data

# multi region model with global SPR
mlt_ref_pt_global <- Get_Reference_Points(data = mlt_rg_sable_data,
                                          rep = mlt_rg_sable_rep,
                                          SPR_x = 0.4,
                                          type = 'multi_region',
                                          what = 'global_SPR',
                                          calc_rec_st_yr = 20,
                                          rec_age = 2,
                                          sex_ratio_f = array(0.5, dim = c(
                                            mlt_rg_sable_data$n_pop,
                                            mlt_rg_sable_data$n_regions
                                          ))
                                          )
mlt_ref_pt_global$f_ref_pt # F40
mlt_ref_pt_global$b_ref_pt # B40
```

Similarly, MSY-based reference points assuming a Beverton-Holt stock
recruitment function can be specified as well. This can be easily
specified and involves either assuming independent populations
(`what = 'independent_BH_MSY'`) or a population with global density
dependence (`what = 'global_BH_MSY'`). For MSY-based methods, the
`is_discard_fleet` argument can be used to exclude discard-only fleets
from the landed yield calculation while still allowing them to
contribute to total mortality.

#### Reference Point Uncertainty

`Get_Reference_Point_Uncertainty` attaches confidence intervals to any
of the reference points above. Unlike `Get_Reference_Points`, it takes
the fitted model object rather than a report file, because it needs the
parameter covariance and the ability to rebuild the report at perturbed
parameter values. All the reference point arguments are passed through
unchanged, so a call mirrors the one you would make to
`Get_Reference_Points`. Here we use the fitted dusky rockfish model that
ships with the package.

``` r

data("dusky_rtmb_model") # read in fitted dusky rockfish model

rp <- Get_Reference_Point_Uncertainty(obj = dusky_rtmb_model,
                                      SPR_x = 0.4,
                                      type = 'single_region',
                                      what = 'SPR'
                                      )
rp$refpts
```

The `log_se` column is the standard error of $`\log F^*`$, `cv` is the
coefficient of variation, and `lwr` and `upr` are the exponentiated
bounds. The `d` element holds the sensitivities, which are worth
inspecting because many are structurally zero. $`F_{40}`$ is a
per-recruit quantity, so the scale of recruitment cannot move it, and
with one fleet and one season the fleet apportionment of $`F`$ is fixed
at one regardless of the $`F`$ deviations.

``` r

# which parameters actually move F40
contrib <- abs(rp$d['f_ref_pt', ]) * sqrt(diag(dusky_rtmb_model$sdrep$cov.fixed))
head(sort(contrib, decreasing = TRUE), 4)

sum(rp$d['f_ref_pt', ] == 0) # parameters with no effect at all
```

To propagate stock status through the same calculation, pass a function
of the report and the reference points to `extra_quantities`. Setting
`method = 'both'` also runs the simulation version, which draws
parameter vectors from the joint covariance and re-solves the reference
point at each draw.

``` r

# terminal spawning biomass and its ratio to B40
status <- function(rep, refpts) {
  ssb <- rep$SSB[1, 1, dim(rep$SSB)[3]]
  c(SSB_terminal = ssb, status = ssb / as.numeric(refpts$b_ref_pt))
}

rp_both <- Get_Reference_Point_Uncertainty(obj = dusky_rtmb_model,
                                           SPR_x = 0.4,
                                           type = 'single_region',
                                           what = 'SPR',
                                           extra_quantities = status,
                                           method = 'both',
                                           n_draw = 200,
                                           seed = 123
                                           )

# delta method against re-solving at each draw
data.frame(quantity = rp_both$refpts$quantity,
           delta_se = round(rp_both$refpts$log_se, 4),
           sim_sd = round(rp_both$mvn$log_sd, 4))
```

The two columns agree closely here, indicating that the linearizing
approximation is fine model. A large disagreement would point to a
strongly curved reference point minimization criteria and argue for
reporting the simulation interval instead. Terminal spawning biomass and
$`B_{40}`$ are each considerably more uncertain than their ratio,
because the parameters that raise one raise the other.

``` r

se <- setNames(rp_both$refpts$log_se, rp_both$refpts$quantity)
c(SSB_terminal = se[['SSB_terminal']],
  B40 = se[['b_ref_pt']],
  status_joint = se[['status']],
  status_if_independent = sqrt(se[['SSB_terminal']]^2 + se[['b_ref_pt']]^2))
```

### Conducting Catch Projections to Derive Catch Advice (Deterministic Recruitment)

#### Single Region

Next, using the reference points derived from the single region case
study, we can conduct population and catch projections to derive catch
advice. Note that this will require users to have a data file to extract
the relevant demographic rates and data components, as well as a report
file to extract necessary estimates to conduct projections. Let us first
define a threshold harvest control rule to utilize in our population
projections, although note that this is not strictly necessary.

``` r

# Define HCR to use
HCR_function <- function(x, frp, brp, alpha = 0.05) {
  stock_status <- x / brp
  if(stock_status >= 1) f <- frp
  if(stock_status > alpha && stock_status < 1) f <- frp * (stock_status - alpha) / (1 - alpha)
  if(stock_status < alpha) f <- 0
  return(f)
}

# Create a tibble for plotting
hcr_df <- tibble(
  i = 1:200,
  SSB_B40 = i / sgl_ref_pt$b_ref_pt,
  F = sapply(i, function(x) {
    HCR_function(x = x, frp = sgl_ref_pt$f_ref_pt, brp = sgl_ref_pt$b_ref_pt)
  })
)

ggplot(hcr_df, aes(x = SSB_B40, y = .data$F)) +
  geom_line(color = "steelblue", size = 1) +
  labs(x = "SSB / B40", y = "F") +
  theme_bw(base_size = 13)
```

![](figures/i_threshold_hcr.png)

We can define all the inputs needed to run the population projection:

``` r


data("sgl_rg_sable_rep") # read in single region report
data("sgl_rg_sable_data") # read in single region data

# Setup necessary inputs
t_spawn <- 0 # spawn timing
n_proj_yrs <- 15 # number of projection years
n_regions <- 1 # number of regions
n_ages <- length(sgl_rg_sable_data$ages) # number of ages
n_sexes <- sgl_rg_sable_data$n_sexes # number of sexes
n_fish_fleets <- sgl_rg_sable_data$n_fish_fleets # number of fishery fleets
n_seas <- 1
n_pop <- 1
do_recruits_move <- 0 # recruits don't move
terminal_NAA <- array(sgl_rg_sable_rep$NAA[,,length(sgl_rg_sable_data$years),,,], dim = c(n_pop, n_regions, n_seas, n_ages, n_sexes)) # terminal numbers at age
terminal_NAA0 <- array(sgl_rg_sable_rep$NAA0[,,length(sgl_rg_sable_data$years),,,], dim = c(n_pop, n_regions, n_seas, n_ages, n_sexes)) # terminal numbers at age
WAA <- array(0, dim = c(n_pop, n_regions, n_proj_yrs, n_seas, n_ages, n_sexes))
for(y in 1:n_proj_yrs) WAA[,,y,,,] <- sgl_rg_sable_data$WAA[,,length(sgl_rg_sable_data$years),,,]
WAA_fish <- array(0, dim = c(n_pop, n_regions, n_proj_yrs, n_seas, n_ages, n_sexes, n_fish_fleets))
for(y in 1:n_proj_yrs) WAA_fish[,,y,,,,] <- sgl_rg_sable_data$WAA[,,length(sgl_rg_sable_data$years),,,]
MatAA <- array(0, dim = c(n_pop, n_regions, n_proj_yrs, n_seas, n_ages, n_sexes))
for(y in 1:n_proj_yrs) MatAA[,,y,,,] <- sgl_rg_sable_data$MatAA[,,length(sgl_rg_sable_data$years),,,]
fish_sel <- array(0, dim = c(n_pop, n_regions, n_proj_yrs, n_seas, n_ages, n_sexes, n_fish_fleets))
for(y in 1:n_proj_yrs) fish_sel[,,y,,,,] <- sgl_rg_sable_rep$fish_sel[,,length(sgl_rg_sable_data$years),,,,]
Movement <- array(rep(sgl_rg_sable_rep$Movement[,,,length(sgl_rg_sable_data$years),,,], each = n_proj_yrs), dim = c(n_pop, n_regions, n_regions, n_seas, n_proj_yrs, n_ages, n_sexes)) # movement
terminal_F <- array(sgl_rg_sable_rep$Fmort[,length(sgl_rg_sable_data$years),,], dim = c(n_regions, n_seas, n_fish_fleets)) # terminal F
natmort <- array(0, dim = c(n_pop, n_regions, n_proj_yrs, n_ages, n_sexes))
for(y in 1:n_proj_yrs) natmort[,,y,,] <- sgl_rg_sable_rep$natmort[,,length(sgl_rg_sable_data$years),,]
recruitment <- array(sgl_rg_sable_rep$Rec[,,20:(length(sgl_rg_sable_data$years) - 2)], dim = c(n_pop, n_regions, length(20:(length(sgl_rg_sable_data$years) - 2)))) # recruitment values to use for mean recruitment calculations or inverse gaussian parameterization
sexratio <- array(0.5, dim = c(n_pop, n_regions, n_proj_yrs, n_sexes)) # recruitment sex ratio

# Define reference points to use in HCR
f_ref_pt = array(sgl_ref_pt$f_ref_pt, dim = c(n_regions, n_proj_yrs))
b_ref_pt = array(sgl_ref_pt$b_ref_pt, dim = c(n_pop, n_regions, n_proj_yrs))
```

Note that in these projections, all demographic rates (e.g.,
weight-at-age, movement, maturity) use estimates from the terminal year
of the assessment. However, this is not required, users may instead
define demographic rates for the projection period using other
approaches (e.g., averages over the last 5 years). A population
projection can then be conducted with the `Do_Population_Projection`
function:

``` r

out <- Do_Population_Projection(n_proj_yrs = n_proj_yrs,
                               n_regions = n_regions,
                               n_ages = n_ages,
                               n_sexes = n_sexes,
                               sexratio = sexratio,
                               n_fish_fleets = n_fish_fleets,
                               do_recruits_move = do_recruits_move,
                               recruitment = recruitment,
                               terminal_NAA = terminal_NAA,
                               terminal_NAA0 = terminal_NAA0,
                               n_pop = 1,
                               terminal_F = terminal_F,
                               natmort = natmort,
                               WAA = WAA,
                               WAA_fish = WAA_fish,
                               MatAA = MatAA,
                               fish_sel = fish_sel,
                               Movement = Movement,
                               f_ref_pt = f_ref_pt,
                               b_ref_pt = b_ref_pt,
                               HCR_function = HCR_function,
                               recruitment_opt = "mean_rec",
                               fmort_opt = "HCR",
                               t_spawn = t_spawn)
```

The outputted object from the function then includes the projected
fishing mortality rates, the projected catch (i.e., the catch advice),
the projected spawning stock biomass, the projected numbers at age, and
the projected total mortality at age. We can plot a few of these
quantities out below. In the example below, we show the projected SSB:

``` r

combined_ssb <- c(sgl_rg_sable_rep$SSB[1,1, -65], out$proj_SSB[1,1,])
years <- 1960:(2023 + n_proj_yrs)

ssb_df <- tibble(Year = years, SSB = combined_ssb)

ggplot(ssb_df, aes(x = Year, y = SSB)) +
  geom_line(size = 1) +
  geom_vline(xintercept = 2024, linetype = "dashed") +
  scale_y_continuous(limits = c(0, 300)) +
  labs(x = "Year", y = "SSB (kt)") +
  theme_bw(base_size = 13)
```

![](figures/i_sgl_proj_ssb.png)

as well as projected catches, which can then be the basis of management
advice:

``` r

combined_catch <- c(
  rowSums(sgl_rg_sable_rep$PredCatch[1, 1, -65, 1, ]),
  rowSums(out$proj_Catch[1, 1, , 1, ])
)

years <- 1960:(2023 + n_proj_yrs)
catch_df <- tibble(Year = years, Catch = combined_catch)

ggplot(catch_df, aes(x = Year, y = Catch)) +
  geom_line(size = 1) +
  geom_vline(xintercept = 2024, linetype = "dashed") +
  labs(x = "Year", y = "Catch (kt)") +
  theme_bw(base_size = 13)
sum(out$proj_Catch[1,1,2,1,]) # Catch advice in terminal year + 1
```

![](figures/i_sgl_proj_catch.png)

Catch advice should be based on terminal year+1 rather than the first
projection year, since the first projection year serves only as an
initialization step for the projection.

#### Capping and Stabilizing the Catch Advice

A cap on the catch, or a limit on how far the advice may move from one
year to the next, is applied through `F_constraint`. The rule still sets
the fishing mortality. Each constraint then reads the catch that rate
would take in the coming year and modifies the rate wherever that catch
falls outside what is allowed, solving for the rate the same way a catch
target is solved. Here the advice is kept within 15% of the previous
year’s catch and capped at 25 kt, with the cap applied last so that
nothing exceeds it:

``` r

out_constrained <- Do_Population_Projection(n_proj_yrs = n_proj_yrs,
                                           n_regions = n_regions,
                                           n_ages = n_ages,
                                           n_sexes = n_sexes,
                                           sexratio = sexratio,
                                           n_fish_fleets = n_fish_fleets,
                                           do_recruits_move = do_recruits_move,
                                           recruitment = recruitment,
                                           terminal_NAA = terminal_NAA,
                                           terminal_NAA0 = terminal_NAA0,
                                           n_pop = 1,
                                           terminal_F = terminal_F,
                                           natmort = natmort,
                                           WAA = WAA,
                                           WAA_fish = WAA_fish,
                                           MatAA = MatAA,
                                           fish_sel = fish_sel,
                                           Movement = Movement,
                                           f_ref_pt = f_ref_pt,
                                           b_ref_pt = b_ref_pt,
                                           HCR_function = HCR_function,
                                           recruitment_opt = "mean_rec",
                                           fmort_opt = "HCR",
                                           F_constraint = list(catch_stability(down = 0.15, up = 0.15), # within 15% of last year's catch
                                                               catch_cap(25)), # and never above 25 kt
                                           t_spawn = t_spawn)

# the rule's F and the F fished; a year where they differ is one a constraint bound
cbind(rule = out_constrained$proj_F_rule[1,], fished = out_constrained$proj_F[1,])

# catch by projection year; year 2 is the first year the constraints apply
rowSums(out_constrained$proj_Catch[1,1,,1,])
```

For a multi-region projection, defining `scope = "global"` in
`catch_cap` or `catch_stability` (e.g.,
`catch_cap(cap = 25, scope = 'global')`) applies the cap or the band to
the catch summed over regions and shares the allowed total across
regions in proportion to the catch the rule would have taken, which
pairs with `fmort_opt = "HCR_global"`. The default `scope = "region"`
constrains each region’s catch on its own. Either scope runs under
either rule.

#### Projecting on a Specified Catch

Rather than allowing a harvest control rule to determine fishing
mortality, catch can be specified directly, with the projection solving
for the fishing mortality required to remove the specified catch. This
approach is particularly useful for harvest projections in years when
catch information has been updated but a new assessment has not been
conducted. In such cases, the most recent assessment provides the
initial conditions for the projection, and observed catches are applied
directly to the projected population in the corresponding years. No
other components of the model are changed. The projection retains the
same terminal-year numbers-at-age, demographic rates, and recruitment
assumptions from the most recent assessment; only $`projF`$ is adjusted
to achieve the specified catch. For demonstration, we apply the observed
catch from the most recent five years to the first five years of the
projection, after which the harvest control rule resumes.

##### Lining Catch Up With Projection Years for Harvest Projection Updates

Note that **projection year 1 is the terminal assessment year replayed,
not a projected year.** It reproduces the terminal year at the fishing
mortality the assessment estimated, and exists to pass the terminal
numbers-at-age into year 2. The first projected year is index 2. This is
the same reason catch advice is read from `proj_Catch[, , 2, , ]` rather
than index 1 in the harvest control rule example above.

Note also that **`catch_input` is indexed by the year the catch is
taken.** `catch_input[r, y]` is the catch removed during projection year
`y`, so it lines up directly with `proj_Catch[, r, y, , ]` and
`proj_SSB[, r, y]`. This is deliberately *not* the convention `f_ref_pt`
uses: `f_ref_pt[r, y]` sets fishing mortality in year `y + 1`, because a
harvest control rule reads year `y`’s spawning biomass to set the
following year’s rate. A catch target has no such lag, since the fishing
mortality that takes a given catch is solved against that same year’s
numbers-at-age.

For the sablefish model the terminal assessment year is 2024 and
`n_proj_yrs` is 15, so `catch_input[1, 2:6] <- recent_catch` maps as:

| `catch_input` column | Projection year | Calendar year | What sets fishing mortality |
|----|----|----|----|
| 1 (ignored here) | 1 | 2024 | terminal year replayed at its estimated $`F`$ |
| 2 | 2 | 2025 | `recent_catch[1]` = 19.71 |
| 3 | 3 | 2026 | `recent_catch[2]` = 21.99 |
| 4 | 4 | 2027 | `recent_catch[3]` = 27.55 |
| 5 | 5 | 2028 | `recent_catch[4]` = 25.62 |
| 6 | 6 | 2029 | `recent_catch[5]` = 23.15 |
| 7 to 15 (`NA`) | 7 to 15 | 2030 to 2038 | `catch_fallback_opt`, here the harvest control rule |

Column 1 is left `NA` because `catch_terminal_yr` defaults to `FALSE`,
which leaves the terminal year fished at its estimated rate. Setting it
to `TRUE` instead solves column 1 against its own target, which is the
appropriate choice when the terminal year is not yet complete and its
catch is itself a projection, as is often the case when an assessment is
conducted partway through a year. Be aware that doing so overrides the
fishing mortality the assessment estimated for that year and therefore
changes the numbers-at-age entering year 2, so the two runs are not
directly comparable.

Every input below is the one defined for the single-region example
above:

``` r

n_yrs <- length(sgl_rg_sable_data$years) # terminal year index

# the five most recent years of observed catch, summed over fleets
recent_catch <- apply(sgl_rg_sable_data$ObsCatch[1, (n_yrs - 4):n_yrs, 1, , drop = FALSE], 2, sum)
recent_catch # 19.71 21.99 27.55 25.62 23.15

# NA leaves a year to catch_fallback_opt, so only projection years 2 to 6 are
# constrained. Note catch_input is indexed by the year the catch is taken, so
# column 2 is terminal year + 1 (column 1 is the terminal year itself, which is
# left alone here because catch_terminal_yr defaults to FALSE).
catch_input <- array(NA, dim = c(n_regions, n_proj_yrs))
catch_input[1, 2:6] <- recent_catch

out_catch <- Do_Population_Projection(n_proj_yrs = n_proj_yrs,
                                      n_regions = n_regions,
                                      n_ages = n_ages,
                                      n_sexes = n_sexes,
                                      sexratio = sexratio,
                                      n_fish_fleets = n_fish_fleets,
                                      do_recruits_move = do_recruits_move,
                                      recruitment = recruitment,
                                      terminal_NAA = terminal_NAA,
                                      terminal_NAA0 = terminal_NAA0,
                                      n_pop = 1,
                                      terminal_F = terminal_F,
                                      natmort = natmort,
                                      WAA = WAA,
                                      WAA_fish = WAA_fish,
                                      MatAA = MatAA,
                                      fish_sel = fish_sel,
                                      Movement = Movement,
                                      recruitment_opt = "mean_rec",
                                      fmort_opt = "Catch",
                                      catch_input = catch_input,
                                      # years left NA revert to the HCR, which needs its usual inputs
                                      catch_fallback_opt = "HCR",
                                      f_ref_pt = f_ref_pt,
                                      b_ref_pt = b_ref_pt,
                                      HCR_function = HCR_function,
                                      t_spawn = t_spawn)
```

Always confirm the solver landed on the targets before interpreting
anything else. `proj_catch_resid` holds how much the specified catch is
missed by and is `NA` in years without a target:

``` r

out_catch$proj_catch_resid[1, ] # ~1e-7 in years 2 to 6, NA in year 1 and years 7 to 15
out_catch$proj_F[1, 2:6]        # 0.0331 0.0372 0.0475 0.0455 0.0424
out_catch$proj_F[1, 1]          # 0.0394, the terminal year's estimated F, untouched
rowSums(terminal_F)             # 0.0394, the same value, so year 1 was not solved
sgl_ref_pt$f_ref_pt             # 0.0863
```

The fishing mortality implied by recent catch is roughly half of
$`F_{40}`$, so this is a considerably less aggressive trajectory than
the harvest control rule would have prescribed. We can see the
implications of this by plotting spawning biomass and total biomass
against the harvest control rule projection from the previous section.

``` r

n_hist <- n_yrs - 1 # projection year 1 reproduces the terminal year, so drop it here
years <- 1960:(2023 + n_proj_yrs)

biom_df <- bind_rows(
  tibble(Year = years, Biomass = c(sgl_rg_sable_rep$SSB[1,1,-n_yrs], out$proj_SSB[1,1,]),
         Quantity = "Spawning biomass", Projection = "HCR"),
  tibble(Year = years, Biomass = c(sgl_rg_sable_rep$SSB[1,1,-n_yrs], out_catch$proj_SSB[1,1,]),
         Quantity = "Spawning biomass", Projection = "Recent catch"),
  tibble(Year = years, Biomass = c(sgl_rg_sable_rep$Total_Biom[1,1,-n_yrs], out$proj_Total_Biom[1,1,]),
         Quantity = "Total biomass", Projection = "HCR"),
  tibble(Year = years, Biomass = c(sgl_rg_sable_rep$Total_Biom[1,1,-n_yrs], out_catch$proj_Total_Biom[1,1,]),
         Quantity = "Total biomass", Projection = "Recent catch")
)

ggplot(biom_df, aes(x = Year, y = Biomass, color = Projection)) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = 2024, linetype = "dashed") +
  facet_wrap(~Quantity, scales = "free_y") +
  labs(x = "Year", y = "Biomass (kt)", color = "Projection") +
  theme_bw(base_size = 13) +
  theme(legend.position = "bottom")
```

![](figures/i_sgl_catch_proj_biomass.png)

Because catch is pinned for the first five projected years, the two runs
differ only in fishing mortality over that period, and spawning biomass
under the recent-catch trajectory sits above the harvest control rule
run. Once the targets run out the harvest control rule takes over, and
it responds to the higher biomass the constrained years produced rather
than to the trajectory it would have followed on its own:

``` r

catch_df <- bind_rows(
  tibble(Year = years[-(1:n_hist)], Catch = apply(out$proj_Catch[,1,,,, drop = FALSE], 3, sum),
         Projection = "HCR"),
  tibble(Year = years[-(1:n_hist)], Catch = apply(out_catch$proj_Catch[,1,,,, drop = FALSE], 3, sum),
         Projection = "Recent catch")
)

ggplot(catch_df, aes(x = Year, y = Catch, color = Projection)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  geom_vline(xintercept = 2029.5, linetype = "dotted") +
  annotate("text", x = 2027, y = Inf, label = "catch specified", vjust = 1.5, size = 3.5) +
  annotate("text", x = 2033, y = Inf, label = "HCR resumes", vjust = 1.5, size = 3.5) +
  labs(x = "Year", y = "Catch (kt)", color = "Projection") +
  theme_bw(base_size = 13) +
  theme(legend.position = "bottom")
```

![](figures/i_sgl_catch_proj_catch.png)

A target larger than can be taken at `catch_f_max` (default 5) is
unreachable. In that case fishing mortality is capped there, a warning
names the affected regions, and `proj_catch_resid` records how far short
the catch fell, so an infeasible request is never silently reported as
met.

#### Multi Region

In the following, we will then demonstrate how catch projections can be
conducted in a multi-region context, using independent SPR rates, such
that there are region-specific estimates of $`F_{r,40}`$ and
$`B_{r,40}`$. In general, the steps are similar to the single-region
case. Again, we will utilize the harvest control rule function defined
above. Given that each region has their own unique estimates, this will
result in different harvest control rules being applied to each region:

``` r

HCR_function <- function(x, frp, brp, alpha = 0.05) {
  stock_status <- x / brp
  if(stock_status >= 1) f <- frp
  if(stock_status > alpha && stock_status < 1) f <- frp * (stock_status - alpha) / (1 - alpha)
  if(stock_status < alpha) f <- 0
  return(f)
}

hcr_df <- expand.grid(j = 1:5, i = 1:50) %>%
  mutate(
    frp = mapply(function(j) mlt_ref_pt_indp$f_ref_pt[j], j),
    brp = mapply(function(j) mlt_ref_pt_indp$b_ref_pt[j], j),
    F = mapply(function(i, j) {
      HCR_function(x = i, frp = mlt_ref_pt_indp$f_ref_pt[j], brp = mlt_ref_pt_indp$b_ref_pt[j])
    }, i, j),
    SSB_B40 = i / brp
  )

ggplot(hcr_df, aes(x = SSB_B40, y = .data$F, color = factor(j))) +
  geom_line(lwd = 1.3) +
  facet_wrap(~j, scales = 'free') +
  labs(x = "SSB / B40", y = "F", color = 'Region') +
  theme_bw(base_size = 13) +
  theme(legend.position = 'none')
```

![](figures/i_mlt_threshold_hcr.png)

Let’s then define all the inputs needed to run the population
projection:

``` r


data("mlt_rg_sable_rep") # read in multi region report
data("mlt_rg_sable_data") # read in multi region data

# Setup necessary inputs
t_spawn <- 0
n_proj_yrs <- 15
n_regions <- mlt_rg_sable_data$n_regions
n_ages <- length(mlt_rg_sable_data$ages)
n_sexes <- mlt_rg_sable_data$n_sexes
n_fish_fleets <- mlt_rg_sable_data$n_fish_fleets
do_recruits_move <- 0
n_pop <- mlt_rg_sable_data$n_pop
n_seas <- mlt_rg_sable_data$n_seas
terminal_NAA <- array(mlt_rg_sable_rep$NAA[,,length(mlt_rg_sable_data$years),,,], dim = c(n_pop, n_regions, n_seas, n_ages, n_sexes))
terminal_NAA0 <- array(mlt_rg_sable_rep$NAA0[,,length(mlt_rg_sable_data$years),,,], dim = c(n_pop, n_regions, n_seas, n_ages, n_sexes))
WAA <- array(0, dim = c(n_pop, n_regions, n_proj_yrs, n_seas, n_ages, n_sexes))
for(y in 1:n_proj_yrs) WAA[,,y,,,] <- mlt_rg_sable_data$WAA[,,length(mlt_rg_sable_data$years),,,]
WAA_fish <- array(0, dim = c(n_pop, n_regions, n_proj_yrs, n_seas, n_ages, n_sexes, n_fish_fleets))
for(y in 1:n_proj_yrs) WAA_fish[,,y,,,,] <- mlt_rg_sable_data$WAA[,,length(mlt_rg_sable_data$years),,,]
MatAA <- array(0, dim = c(n_pop, n_regions, n_proj_yrs, n_seas, n_ages, n_sexes))
for(y in 1:n_proj_yrs) MatAA[,,y,,,] <- mlt_rg_sable_data$MatAA[,,length(mlt_rg_sable_data$years),,,]
fish_sel <- array(0, dim = c(n_pop, n_regions, n_proj_yrs, n_seas, n_ages, n_sexes, n_fish_fleets))
for(y in 1:n_proj_yrs) fish_sel[,,y,,,,] <- mlt_rg_sable_rep$fish_sel[,,length(mlt_rg_sable_data$years),,,,]
Movement <- abind::abind(replicate(n_proj_yrs, mlt_rg_sable_rep$Movement[,,,length(mlt_rg_sable_data$years),,,,drop = FALSE], simplify = FALSE), along = 4)
terminal_F <- array(mlt_rg_sable_rep$Fmort[,length(mlt_rg_sable_data$years),,], dim = c(n_regions, n_seas, n_fish_fleets))
natmort <- array(0, dim = c(n_pop, n_regions, n_proj_yrs, n_ages, n_sexes))
for(y in 1:n_proj_yrs) natmort[,,y,,] <- mlt_rg_sable_rep$natmort[,,length(mlt_rg_sable_data$years),1,,] # season 1
natmort <- SPoRC:::expand_natmort_seasons(natmort, n_seas) # M is constant within the year, so repeat season 1 over seasons
recruitment <- array(mlt_rg_sable_rep$Rec[,,20:(length(mlt_rg_sable_data$years) - 2)], dim = c(n_pop, n_regions, length(20:(length(mlt_rg_sable_data$years) - 2))))
sexratio <- array(0.5, dim = c(n_pop, n_regions, n_proj_yrs, n_sexes))

# Define independent SPR reference points to use in HCR
f_ref_pt_indp = array(mlt_ref_pt_indp$f_ref_pt, dim = c(n_regions, n_proj_yrs))
b_ref_pt_indp = array(mlt_ref_pt_indp$b_ref_pt, dim = c(n_pop, n_regions, n_proj_yrs))
```

When global reference points (SPR or MSY-based) are used, the same
fishing mortality ($`F`$) is applied across all regions because only a
single global $`F`$ is estimated. This is illustrated below:

``` r

f_ref_pt_global = array(mlt_ref_pt_global$f_ref_pt, dim = c(n_regions, n_proj_yrs))
b_ref_pt_global = array(mlt_ref_pt_global$b_ref_pt, dim = c(n_pop, n_regions, n_proj_yrs))
```

By contrast, the independent SPR approach assigns a region-specific
$`F`$ value. For example, in the first projection year:

``` r

f_ref_pt_indp[,2] # independent SPR
f_ref_pt_global[,2] # global SPR
b_ref_pt_indp[,,2] # independent SPR
b_ref_pt_global[,,2] # global SPR
```

For the projections that follow, we use independent SPR rates to allow
for region-specific reference points:

``` r

out <- Do_Population_Projection(n_proj_yrs = n_proj_yrs,
                              n_regions = n_regions,
                              n_ages = n_ages,
                              n_sexes = n_sexes,
                              sexratio = sexratio,
                              n_fish_fleets = n_fish_fleets,
                              do_recruits_move = do_recruits_move,
                              recruitment = recruitment,
                              terminal_NAA = terminal_NAA,
                              terminal_NAA0 = terminal_NAA0,
                              terminal_F = terminal_F,
                              n_pop = n_pop,
                              natmort = natmort,
                              WAA = WAA,
                              WAA_fish = WAA_fish,
                              MatAA = MatAA,
                              fish_sel = fish_sel,
                              Movement = Movement,
                              f_ref_pt = f_ref_pt_indp,
                              b_ref_pt = b_ref_pt_indp,
                              HCR_function = HCR_function,
                              recruitment_opt = "mean_rec",
                              fmort_opt = "HCR",
                              t_spawn = t_spawn,
                              n_seas = n_seas)
```

Again, we can visualize what these projections look like in terms of SSB
and catch advice:

``` r

combined_ssb <- cbind(mlt_rg_sable_rep$SSB[1,,-62], out$proj_SSB[1,,])
combined_ssb_df <- reshape2::melt(combined_ssb) %>%
  rename(Region = Var1, Year = Var2, SSB = value)

ggplot(combined_ssb_df, aes(x = Year + 1959, y = SSB, color = factor(Region))) +
  geom_line(size = 1) +
  geom_vline(xintercept = 2021, linetype = "dashed") +
  facet_wrap(~Region) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(x = "Year", y = "SSB (kt)") +
  theme_bw(base_size = 13) +
  theme(legend.position = 'none')
```

![](figures/i_mlt_proj_ssb.png)

``` r

combined_catch <- cbind(apply(mlt_rg_sable_rep$PredCatch[,,-62,,, drop = FALSE], c(2,3), sum), apply(out$proj_Catch, c(2,3), sum))
combined_catch_df <- reshape2::melt(combined_catch) %>%
  rename(Region = Var1, Year = Var2, Catch = value)

ggplot(combined_catch_df, aes(x = Year + 1959, y = Catch, color = factor(Region))) +
  geom_line(size = 1) +
  geom_vline(xintercept = 2021, linetype = "dashed") +
  facet_wrap(~Region) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(x = "Year", y = "Catch") +
  theme_bw(base_size = 13) +
  theme(legend.position = 'none')

rowSums(out$proj_Catch[1,,2,1,]) # Catch advice by region in terminal year + 1
```

![](figures/i_mlt_proj_catch.png)

### Conducting Stochastic Population Projections

In the final section of this vignette, we demonstrate how to conduct
stochastic population projections. For simplicity, we focus on the
single-region case, though the approach extends similarly to
multi-region scenarios. Stochastic projections follow the same general
structure as deterministic ones, with the key difference being that
`recruitment_opt = 'inv_gauss'` is specified to introduce variability in
recruitment. For demonstration purposes, we will set up the following
projection scenarios:

1.  Using $`F_{40}`$ for projections, where an HCR is applied to adjust
    $`F_{40}`$ in each projection year,
2.  Using $`F = 0`$ for projections.

``` r

data("sgl_rg_sable_rep")
data("sgl_rg_sable_data")

n_sims <- 1e3
t_spawn <- 0
n_proj_yrs <- 15
n_regions <- 1
n_ages <- length(sgl_rg_sable_data$ages)
n_sexes <- sgl_rg_sable_data$n_sexes
n_fish_fleets <- sgl_rg_sable_data$n_fish_fleets
do_recruits_move <- 0
n_pop <- 1
n_seas <- 1
terminal_NAA <- array(sgl_rg_sable_rep$NAA[,,length(sgl_rg_sable_data$years),,,], dim = c(n_pop, n_regions, n_seas, n_ages, n_sexes))
terminal_NAA0 <- array(sgl_rg_sable_rep$NAA0[,,length(sgl_rg_sable_data$years),,,], dim = c(n_pop, n_regions, n_seas, n_ages, n_sexes))
WAA <- array(0, dim = c(n_pop, n_regions, n_proj_yrs, n_seas, n_ages, n_sexes))
for(y in 1:n_proj_yrs) WAA[,,y,,,] <- sgl_rg_sable_data$WAA[,,length(sgl_rg_sable_data$years),,,]
WAA_fish <- array(0, dim = c(n_pop, n_regions, n_proj_yrs, n_seas, n_ages, n_sexes, n_fish_fleets))
for(y in 1:n_proj_yrs) WAA_fish[,,y,,,,] <- sgl_rg_sable_data$WAA[,,length(sgl_rg_sable_data$years),,,]
MatAA <- array(0, dim = c(n_pop, n_regions, n_proj_yrs, n_seas, n_ages, n_sexes))
for(y in 1:n_proj_yrs) MatAA[,,y,,,] <- sgl_rg_sable_data$MatAA[,,length(sgl_rg_sable_data$years),,,]
fish_sel <- array(0, dim = c(n_pop, n_regions, n_proj_yrs, n_seas, n_ages, n_sexes, n_fish_fleets))
for(y in 1:n_proj_yrs) fish_sel[,,y,,,,] <- sgl_rg_sable_rep$fish_sel[,,length(sgl_rg_sable_data$years),,,,]
Movement <- array(rep(sgl_rg_sable_rep$Movement[,,,length(sgl_rg_sable_data$years),,,], each = n_proj_yrs), dim = c(n_pop, n_regions, n_regions, n_proj_yrs, n_seas, n_ages, n_sexes))
terminal_F <- array(sgl_rg_sable_rep$Fmort[,length(sgl_rg_sable_data$years),,], dim = c(n_regions, n_seas, n_fish_fleets))
natmort <- array(sgl_rg_sable_rep$natmort[,,length(sgl_rg_sable_data$years),,], dim = c(n_pop, n_regions, n_proj_yrs, n_ages, n_sexes))
recruitment <- array(sgl_rg_sable_rep$Rec[,,20:(length(sgl_rg_sable_data$years) - 2)], dim = c(n_pop, n_regions, length(20:(length(sgl_rg_sable_data$years) - 2))))
sexratio <- array(0.5, dim = c(n_pop, n_regions, n_proj_yrs, n_sexes))
```

We can then define our two projection scenarios and arrays to store
results in:

``` r

proj_inputs <- list(
  list(f_ref_pt = array(sgl_ref_pt$f_ref_pt, dim = c(n_regions, n_proj_yrs)),
       b_ref_pt = array(sgl_ref_pt$b_ref_pt, dim = c(n_pop, n_regions, n_proj_yrs)),
       fmort_opt = 'HCR'),
  list(f_ref_pt = array(0, dim = c(n_regions, n_proj_yrs)),
       b_ref_pt = NULL,
       fmort_opt = 'Input')
)

all_scenarios_f <- array(0, dim = c(n_regions, n_proj_yrs, n_sims, length(proj_inputs)))
all_scenarios_ssb <- array(0, dim = c(n_regions, n_proj_yrs, n_sims, length(proj_inputs)))
all_scenarios_catch <- array(0, dim = c(n_regions, n_proj_yrs, n_fish_fleets, n_sims, length(proj_inputs)))
```

``` r

set.seed(123)
for (i in seq_along(proj_inputs)) {
  for (sim in 1:n_sims) {
    out <- Do_Population_Projection(n_proj_yrs = n_proj_yrs,
                                    n_regions = n_regions,
                                    n_ages = n_ages,
                                    n_sexes = n_sexes,
                                    sexratio = sexratio,
                                    n_fish_fleets = n_fish_fleets,
                                    do_recruits_move = do_recruits_move,
                                    recruitment = recruitment,
                                    terminal_NAA = terminal_NAA,
                                    terminal_NAA0 = terminal_NAA0,
                                    terminal_F = terminal_F,
                                    natmort = natmort,
                                    WAA = WAA,
                                    n_pop = 1,
                                    WAA_fish = WAA_fish,
                                    MatAA = MatAA,
                                    fish_sel = fish_sel,
                                    Movement = Movement,
                                    f_ref_pt = proj_inputs[[i]]$f_ref_pt,
                                    b_ref_pt = proj_inputs[[i]]$b_ref_pt,
                                    HCR_function = HCR_function,
                                    recruitment_opt = "inv_gauss",
                                    fmort_opt = proj_inputs[[i]]$fmort_opt,
                                    t_spawn = t_spawn)
    all_scenarios_ssb[,,sim,i] <- out$proj_SSB
    all_scenarios_catch[,,,sim,i] <- out$proj_Catch
    all_scenarios_f[,,sim,i] <- out$proj_F[,-(n_proj_yrs + 1)]
  }
  print(i)
}
```

Finally, we can plot these stochastic simulations to inspect results:

``` r

historical <- reshape2::melt(array(rep(sgl_rg_sable_rep$SSB, n_sims),
                                   dim = c(n_regions, length(sgl_rg_sable_data$years), n_sims))) %>%
  mutate(Year = Var2 + 1959, Scenario = "FABC (F40)", Type = "Historical") %>%
  rename(Region = Var1, Simulation = Var3, SSB = value)

scenarios <- reshape2::melt(all_scenarios_ssb) %>%
  mutate(Year = Var2 + 2023,
         Scenario = case_when(Var4 == 1 ~ "S1: FABC (F40)", Var4 == 2 ~ "S2: F = 0"),
         Type = "Projection") %>%
  rename(Region = Var1, Simulation = Var3, SSB = value)

scenarios_unique <- unique(scenarios$Scenario)
historical_expanded <- historical[rep(seq_len(nrow(historical)), times = length(scenarios_unique)), ]
historical_expanded$Scenario <- rep(scenarios_unique, each = nrow(historical))
combined_ssb <- bind_rows(historical_expanded, scenarios)

combined_ssb %>%
  ggplot(aes(x = Year, y = SSB, group = interaction(Scenario, Simulation), color = Type)) +
  geom_line(alpha = 0.05) +
  facet_wrap(~Scenario, scales = 'free') +
  geom_hline(yintercept = sgl_ref_pt$b_ref_pt, lty = 2) +
  geom_vline(xintercept = 2024, lty = 2) +
  scale_color_manual(values = c("Historical" = "black", "Projection" = "blue")) +
  theme_bw(base_size = 15) +
  theme(legend.position = 'none')
```

![](figures/i_sgl_stoch_proj_ssb.png)

``` r

historical <- reshape2::melt(array(rep(sgl_rg_sable_data$ObsCatch, n_sims),
                                   dim = c(n_regions, length(sgl_rg_sable_data$years), sgl_rg_sable_data$n_fish_fleets, n_sims))) %>%
  mutate(Year = Var2 + 1959, Scenario = "FABC (F40)", Type = "Historical") %>%
  rename(Region = Var1, Simulation = Var4, Fleet = Var3, Catch = value) %>%
  select(-Var2)

historical$Catch[is.na(historical$Catch)] <- 0

scenarios <- reshape2::melt(all_scenarios_catch) %>%
  mutate(Year = Var2 + 2023,
         Scenario = case_when(Var5 == 1 ~ "S1: FABC (F40)", Var5 == 2 ~ "S2: F = 0"),
         Type = "Projection") %>%
  rename(Region = Var1, Simulation = Var4, Catch = value, Fleet = Var3) %>%
  select(-c(Var2, Var5))

scenarios_unique <- unique(scenarios$Scenario)
historical_expanded <- historical[rep(seq_len(nrow(historical)), times = length(scenarios_unique)), ]
historical_expanded$Scenario <- rep(scenarios_unique, each = nrow(historical))
combined_cat <- bind_rows(historical_expanded, scenarios)

combined_cat %>%
  group_by(Year, Scenario, Simulation, Type, Region) %>%
  summarize(Catch = sum(Catch)) %>%
  ggplot(aes(x = Year, y = Catch, group = interaction(Scenario, Simulation), color = Type)) +
  geom_line(alpha = 0.05) +
  facet_wrap(~Scenario) +
  coord_cartesian(ylim = c(0, NA)) +
  scale_color_manual(values = c("Historical" = "black", "Projection" = "blue")) +
  theme_bw() +
  theme(legend.position = 'none')
```

![](figures/i_sgl_stoch_proj_catch.png)

### Projecting Inside the Model

The projections above run after the model is fitted, with the estimates
passed in as fixed numbers, so the projected spawning biomass and catch
come back as single values with no standard errors.
`Setup_Mod_Projection` instead adds the projection to the model itself.
The model is fitted without it, since the projection adds nothing to the
likelihood, and is then rebuilt at the estimates with the projection
included. The estimates are therefore the same as those from a fit
without the projection, but `sdreport` now also gives standard errors
for the projected spawning biomass, catch, fishing mortality and total
biomass, and for the reference points when they are solved inside the
model.

#### Setting Up the Projection

`Setup_Mod_Projection` is called last, after the other `Setup_Mod_*`
functions. Recruitment in the projection years is mean recruitment times
a deviation. Under the default `rec_opt = "propagate"`, these deviations
are parameters of the model with no data to inform them, so they stay at
zero and the projection runs at mean recruitment. However, each has the
recruitment process error as its standard error, so the projected
intervals widen over time as a forecast’s should. These deviations need
to be declared when the model is dimensioned, one for each projection
year after the first, since the first projection year replays the
terminal year. Using the single region sablefish model built in
[`vignette("e_single_region_sablefish_case_study")`](https://chengmatt.github.io/SPoRC/dev/articles/e_single_region_sablefish_case_study.md),
a 15 year projection needs 14 deviations:

``` r

input_list <- Setup_Mod_Dim(
  years = seq_along(dat$years),
  ages = seq_along(dat$ages),
  lens = seq(41, 99, 2),
  n_regions = 1,
  n_sexes = dat$n_sexes,
  n_fish_fleets = dat$n_fish_fleets,
  n_srv_fleets = dat$n_srv_fleets,
  n_pop = dat$n_pop,
  verbose = FALSE,
  n_proj_yrs_devs = 14 # recruitment deviations for projection years 2 to 15
)
```

The rest of the model is set up as in that vignette. Alternatively,
`rec_opt = "mean"` projects at mean recruitment with no deviations and
does not need `n_proj_yrs_devs`, although the projected uncertainty then
only reflects uncertainty in the mean itself, which is small.

`f_opt` determines how fishing mortality is set in the projection years.
`"terminal"` fishes at the terminal year’s fishing mortality, and
`"input"` fishes at the values given in `f_input`. `"hcr"` fishes at
reference points the user supplies through `f_ref_pt` and `b_ref_pt`
(e.g., from `Get_Reference_Points`), which are treated as known numbers.
Lastly, `"refpt"` fishes at reference points the model solves from its
own estimates, so the uncertainty in $`F_{40}`$ and $`B_{40}`$ is
propagated into the projection’s standard errors. Under `"refpt"`, the
reference points are defined with `refpt_type`, `refpt_what` and
`SPR_x`, named as in `Get_Reference_Points`. Under either option, there
is no harvest control rule unless one is given through `hcr_function`,
so every projection year is fished at the F reference point (e.g.,
$`F_{40}`$) regardless of stock status.

#### Reference Points Solved Inside the Model

Here, we project 15 years under a harvest control rule on $`F_{40}`$ and
$`B_{40}`$ solved inside the model. The rule is given by `hcr_function`,
here `hcr_threshold`, which is the same threshold rule as `HCR_function`
defined above. In each projection year, the rule reads that year’s
spawning biomass and sets the next year’s fishing mortality: $`F_{40}`$
at or above $`B_{40}`$, decreasing linearly to zero at 5% of $`B_{40}`$.
Note that the window mean recruitment is averaged over defaults to the
first model year through the second-to-last year. In the example below,
we set it to match the projections above, which average recruitment from
the 20th model year and leave off the two most recent year classes:

``` r

input_proj <- Setup_Mod_Projection(input_list = input_list,
                                   n_proj_yrs = 15,
                                   f_opt = "refpt", # the rule runs on reference points the model solves
                                   hcr_function = hcr_threshold, # the harvest control rule; leaving it out fishes F40 every year
                                   refpt_type = "single_region",
                                   refpt_what = "SPR",
                                   SPR_x = 0.4, # F40 and B40
                                   calc_rec_st_yr = 20, # mean recruitment from 1979
                                   rec_age = 2) # leaving off the two most recent year classes

proj_model <- fit_model(input_proj$data,
                        input_proj$par,
                        input_proj$map,
                        random = NULL,
                        newton_loops = 3,
                        silent = TRUE,
                        do_sdrep = TRUE)
```

The reference points and the projection are then reported like any other
derived quantity. The reference points equal those from
`Get_Reference_Points` with the same recruitment window, and as with the
projections above, catch advice is read from the second projection year:

``` r

proj_model$rep$proj_f_ref_pt # F40
proj_model$rep$proj_b_ref_pt # B40
sum(proj_model$rep$proj_Catch[,1,2,,]) # catch advice in terminal year + 1

# standard errors are reported on the log scale, so intervals stay positive
sd_tab <- summary(proj_model$sd_rep, "report")
sd_tab[rownames(sd_tab) %in% c("log_proj_f_ref_pt", "log_proj_b_ref_pt"), ]
ssb_rows <- sd_tab[rownames(sd_tab) == "log_proj_SSB", ]

proj_ssb_df <- tibble(Year = 2024 + 0:14, # projection year 1 is the terminal year
                      SSB = exp(ssb_rows[, "Estimate"]),
                      lwr = exp(ssb_rows[, "Estimate"] - 1.96 * ssb_rows[, "Std. Error"]),
                      upr = exp(ssb_rows[, "Estimate"] + 1.96 * ssb_rows[, "Std. Error"]))
hist_df <- tibble(Year = 1960:2024, SSB = as.vector(proj_model$rep$SSB))

ggplot() +
  geom_ribbon(data = proj_ssb_df, aes(x = Year, ymin = lwr, ymax = upr), fill = "steelblue", alpha = 0.3) +
  geom_line(data = hist_df, aes(x = Year, y = SSB), linewidth = 1) +
  geom_line(data = proj_ssb_df, aes(x = Year, y = SSB), linewidth = 1, color = "steelblue") +
  geom_hline(yintercept = proj_model$rep$proj_b_ref_pt[1, 1], linetype = "dashed") +
  labs(x = "Year", y = "SSB (kt)") +
  theme_bw(base_size = 13)
```

![Estimated and projected spawning biomass for the single region
sablefish model, with 95% intervals from sdreport over the projection
years. The dashed line is B\_{40} solved inside the
model.](figures/i_internal_proj_ssb.png)

Estimated and projected spawning biomass for the single region sablefish
model, with 95% intervals from `sdreport` over the projection years. The
dashed line is $`B_{40}`$ solved inside the model.

Note that the threshold rule is applied in every projection year, but
sablefish spawning biomass stays above $`B_{40}`$ throughout (see
`proj_model$rep$proj_status`), so the rule returns $`F_{40}`$ in each
year and `proj_F` is $`F_{40}`$ from the second projection year on. The
ramp below $`B_{40}`$ would only lower fishing mortality for a stock
projected under its target. The projected intervals include uncertainty
in terminal numbers at age, in the reference points, and in future
recruitment. Other projected quantities are reported as `log_proj_Catch`
(by region and year), `log_proj_F`, `log_proj_Total_Biom` and
`log_proj_status` (spawning biomass relative to $`B_{40}`$).

#### Writing a Control Rule for the Model

`hcr_threshold` is one rule that can be given to `hcr_function`. A rule
of your own can be passed instead, but it runs inside the model, where
the spawning biomass `x` and, under `f_opt = "refpt"`, the reference
points `frp` and `brp` are quantities the model is differentiating. Such
quantities cannot be compared with `>` or `<`. As such, passing
`HCR_function` from above stops with the error
`Comparison is generally unsafe for AD types`. Instead, the comparison
should be made on
[`ad_value()`](https://chengmatt.github.io/SPoRC/dev/reference/ad_value.md)
of each quantity, which returns the plain number, while the arithmetic
that follows is kept on `x` itself so that the rule still has a
derivative:

``` r

HCR_function <- function(x, frp, brp, alpha = 0.05) {
  stock_status <- ad_value(x) / ad_value(brp) # plain numbers, only for picking the branch
  if(stock_status >= 1) return(frp) # above B40, the target F
  if(stock_status <= alpha) return(0 * frp) # below the cutoff, no fishing
  return(frp * (x / brp - alpha) / (1 - alpha)) # the ramp between, on x so it has a derivative
}

input_proj <- Setup_Mod_Projection(input_list = input_list,
                                   n_proj_yrs = 15,
                                   f_opt = "refpt",
                                   hcr_function = HCR_function,
                                   SPR_x = 0.4,
                                   calc_rec_st_yr = 20,
                                   rec_age = 2)
```

[`ad_value()`](https://chengmatt.github.io/SPoRC/dev/reference/ad_value.md)
returns a plain number unchanged, so this version also works in
`Do_Population_Projection`. Note that the branch of the rule is picked
at the estimates, so the standard errors describe the part of the rule
the stock is estimated to be in. They do not reflect how the advice
would change if the stock were on the other side of $`B_{40}`$.

#### Capping and Stabilizing the Catch

`F_constraint` takes the same `catch_cap` and `catch_stability`
constraints as `Do_Population_Projection`, and applies them inside the
model. They apply with or without a harvest control rule. Here, no rule
is given, so each year starts from $`F_{40}`$, and the catch is kept
within 15% of the previous year’s and capped at 40 kt, with the cap
applied last so that nothing exceeds it:

``` r

input_con <- Setup_Mod_Projection(input_list = input_list,
                                  n_proj_yrs = 15,
                                  f_opt = "refpt",
                                  SPR_x = 0.4,
                                  calc_rec_st_yr = 20,
                                  rec_age = 2,
                                  F_constraint = list(catch_stability(down = 0.15, up = 0.15), # within 15% of last year's catch
                                                      catch_cap(40))) # and never above 40 kt

con_model <- fit_model(input_con$data,
                       input_con$par,
                       input_con$map,
                       random = NULL,
                       newton_loops = 3,
                       silent = TRUE,
                       do_sdrep = TRUE)

# the rule's F and the F fished; a year where they differ is one a constraint bound
cbind(rule = con_model$rep$proj_F_rule[1,], fished = con_model$rep$proj_F[1,])

# catch by projection year
apply(con_model$rep$proj_Catch, 3, sum)
```

For sablefish, $`F_{40}`$ would take a much larger catch than the
terminal year’s. The stability constraint therefore raises the catch by
15% a year until it reaches the cap, the cap then binds for a few years,
and $`F_{40}`$ is fished once the catch it takes falls below the cap.
With no rule given, `proj_F_rule` is $`F_{40}`$ from the second
projection year on, so the differences between `proj_F_rule` and
`proj_F` come from the constraints alone. In years where the cap binds,
the catch is fixed at the cap and its standard error is zero, so the
uncertainty instead moves into the fishing mortality and spawning
biomass.

#### Projecting on a Specified Catch

`catch_input` gives the catch directly, as described for
`Do_Population_Projection` above, and the model solves for the fishing
mortality that removes it. Years left `NA` are fished under `f_opt`,
with any `F_constraint` applied, so known catch in the first years can
be followed by $`F_{40}`$ (or by a rule, if `hcr_function` is given):

``` r

catch_input <- array(NA, dim = c(1, 15)) # [n_regions, n_proj_yrs]
catch_input[1, 2:3] <- 30 # 30 kt taken in terminal year + 1 and + 2

input_cat <- Setup_Mod_Projection(input_list = input_list,
                                  n_proj_yrs = 15,
                                  f_opt = "refpt", # fishes the NA years from year 4 on
                                  SPR_x = 0.4,
                                  calc_rec_st_yr = 20,
                                  rec_age = 2,
                                  catch_input = catch_input)
```

As with a binding cap, the specified catch has no standard error, and
its uncertainty moves into the fishing mortality that takes it and the
projected spawning biomass. Note that when every year is filled in, the
projection becomes a constant catch scenario, and the reference points
(and any rule) are not used.

## References

Kapur, M.S., Siple, M.C., Olmos, M., Privitera-Johnson, K.M., Adams, G.,
Best, J., Castillo-Jordán, C., Cronin-Fine, L., Havron, A.M., Lee, Q.,
Methot, R.D., Punt, A.E., 2021. Equilibrium reference point calculations
for the next generation of spatial assessments. Fisheries Research 244,
106132. <https://doi.org/10.1016/j.fishres.2021.106132>
