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
over the $`n_{\mathcal{Y}}`$ recruitment years in $`\mathcal{Y}`$. By
default, $`\mathcal{Y} = \{RecYear, \ldots, n_{y} - RecAge\}`$, where
$`n_{y}`$ is the number of model years, $`RecYear`$ is the first year
averaged over, and $`RecAge`$ is the number of most recent years left
out, although $`\mathcal{Y}`$ can also be supplied directly.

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
- fishery weight at age for each fleet
  ($`W_{p,y = y^{*},\tau,a,s,f}^{fish}`$),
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
replaced by $`F_{msy}`$. Yield is the landed catch of both sexes, so
males are also followed in the same way, starting from
$`\psi_{p,s = 2}\chi_{p,\tau=1}`$ and using their own selectivity,
retention and natural mortality (in a single-sex model, all recruits are
followed). Catch-at-age per recruit is then calculated for each season
and fleet using Baranov’s catch equation, using only the landed fishing
mortality from non-discard fleets:

``` math
C_{p,a,s,\tau,f} = N_{p,a,s}^{fished} \cdot \frac{\text{Frat}_{f,\tau} \cdot F_{\text{msy}} \cdot \text{Sel}_{a,s,f}^{\text{Fsh}} \cdot \text{Sel}_{a,s,f}^{\text{Ret}}}{Z_{p,a,s,\tau}^{fished}} \cdot \left( 1 - \exp\left\lbrack - Z_{p,a,s,\tau}^{fished} \right\rbrack \right), \quad f \in \mathcal{F}^{\text{land}}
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

Here, $`\text{effSB0}_p`$ is that of the fitted stock-recruitment curve,
which steepness and $`\mu_p^{Rec}`$ were estimated with. This comes from
the year in `SR_ref_yr` rather than $`y^{*}`$, such that when biology
changes by year, $`MSY`$ stays on the fitted curve (Miller and Brooks,
2021). The same applies to every $`MSY`$ method below. Unfished spawning
biomass is $`SSBPR_p^{unfished}`$ in $`y^{*}`$ multiplied by its own
equilibrium recruitment, calculated as above with no fishing.

This applies to a single population. With several populations, strays
add in proportion to their own population’s recruitment, so equilibrium
recruitment is solved for all populations together, as described for
multiple populations under local $`MSY`$ below.

Yield and $`B_{msy}`$ are then derived by multiplying per-recruit
quantities by equilibrium recruitment:

``` math
Yield_p = \sum_{\tau}^{}\sum_{a}^{}\sum_{s}^{}\sum_{f \in \mathcal{F}^{\text{land}}}^{}C_{p,a,s,\tau,f} \cdot W_{p,\tau,a,s,f}^{fish} \cdot EqRec_p
```

``` math
B_{p,msy} = SS{BPR}_{p}^{\text{fished}} \cdot EqRec_p
```

where $`W^{fish}`$ is the weight at age of each fishery fleet
(`WAA_fish`), such that $`Yield`$ is the catch a projection at
$`F_{msy}`$ settles at. Lastly, $`F_{msy}`$ is solved for by minimizing
the following criteria (maximizing total yield):

``` math
F_{msy} = \arg\min_{F}\left\{ -\sum_p Yield_p \right\}
```

If yield never declines with fishing mortality (e.g., when fish mature
well before they are selected), $`F_{msy}`$ does not have an upper
limit. In these cases, it is set to 100 with a warning. The same applies
to $`F_{x}`$ when its $`SPR`$ target is never reached.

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

Movement and mortality are then applied over each season with a single
transition operator, which depends on the movement timing $`\kappa`$
(`move_timing`):

``` math
\mathbf{T}_{p,\tau,a} = \left\{ \begin{matrix}
\mathbf{M}_{p,\tau,a,s=1} \, \text{diag}\left(e^{-\mathbf{Z}_{p,a,\tau}}\right) & \kappa = 0 \quad \text{(movement, then mortality)} \\
\text{diag}\left(e^{-\mathbf{Z}_{p,a,\tau}}\right) \mathbf{M}_{p,\tau,a,s=1} & \kappa = 1 \quad \text{(mortality, then movement)} \\
\left[\exp\left(\mathbf{A}_{p,\tau,a}\right)\right]^{\top}, \quad \mathbf{A}_{p,\tau,a} = \mathbf{Q}_{p,\tau,a,s=1}^{\top}\Delta\tau_\tau - \text{diag}\left(\mathbf{Z}_{p,a,\tau}\right) & \kappa = 2 \quad \text{(continuous)} \\
\end{matrix} \right.\ 
```

where $`\mathbf{Z}_{p,a,\tau}`$ is the vector of total mortality over
the season (retained and dead discard components),
$`\mathbf{M}_{p,\tau,a,s=1}`$ are the movement fractions, and
$`\mathbf{Q}_{p,\tau,a,s=1}`$ is the instantaneous movement rate matrix,
both dimensioned $`[\text{from},\text{to}]`$. Abundance is then advanced
by

``` math
\mathbf{N}_{p,a} \leftarrow \left(\mathbf{N}_{p,a}\right)^{\top}\mathbf{T}_{p,\tau,a}\quad\text{for }a = a_{\min},\ldots,a_+,\quad a_{\min} = \left\{ \begin{matrix}
1 & \text{if  recruits move} \\
2 & \text{otherwise} \\
\end{matrix} \right.\ 
```

for both the fished and unfished vectors, with ageing at the end of the
final season. Ages that do not move take $`\mathbf{M} = \mathbf{I}`$ and
$`\mathbf{Q} = \mathbf{0}`$.

Next, spawners are propagated a fraction $`t^{spawn}`$ into the spawning
season, which determines both where they spawn and how much mortality
they have experienced:

``` math
\mathbf{N}_{p,a}^{spawn} = \left\{ \begin{matrix}
\left[\left(\mathbf{N}_{p,a}\right)^{\top}\mathbf{M}_{p,\tau^{spawn},a,s=1}\right] \odot e^{-t^{spawn}\mathbf{Z}_{p,a,\tau^{spawn}}} & \kappa = 0 \\
\mathbf{N}_{p,a} \odot e^{-t^{spawn}\mathbf{Z}_{p,a,\tau^{spawn}}} & \kappa = 1 \\
\exp\left(t^{spawn}\mathbf{A}_{p,\tau^{spawn},a}\right)\mathbf{N}_{p,a} & \kappa = 2 \\
\end{matrix} \right.\ 
```

When $`n_\tau = 1`$ and $`n_p > 1`$ (single-season natal homing), a
separate spawning movement matrix $`\mathbf{M}^{spawn}_{p,a,s=1}`$ then
redistributes fish to natal grounds. Under $`\kappa = 1`$ and
$`\kappa = 2`$, this is applied to the spawning state above:

``` math
\mathbf{N}^{spawn}_{p,a} \leftarrow \left(\mathbf{N}^{spawn}_{p,a}\right)^{\top} \mathbf{M}^{spawn}_{p,a,s=1}
```

Under $`\kappa = 0`$, fish move, then home, and the $`t^{spawn}`$
mortality is applied at the natal grounds:

``` math
\mathbf{N}_{p,a}^{spawn} = \left[\left(\mathbf{N}_{p,a}\right)^{\top}\mathbf{M}_{p,\tau^{spawn},a,s=1}\mathbf{M}^{spawn}_{p,a,s=1}\right] \odot e^{-t^{spawn}\mathbf{Z}_{p,a,\tau^{spawn}}}
```

**Analytical plus-group solution.** For the spatial case, the scalar
geometric series does not correctly accumulate the plus group under
movement. Instead, the plus-group abundance vector
$`\mathbf{N}_{p,a_+}`$ is solved analytically using four annual
transition matrices that accumulate the effects of seasonal survival and
movement for both the penultimate age and the plus-group age under
fished and unfished conditions. Each annual matrix is the product of the
seasonal operators defined above:

``` math
\mathbf{T}_{p,a}^{\text{fished}} = \prod_{\tau=1}^{n_\tau} \left(\mathbf{T}_{p,\tau,a}\right)^{\top}
```

where the product is ordered sequentially across seasons. The plus-group
equilibrium vector satisfies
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

where $`N^{spawn}`$ is the spawning state defined above, which already
includes the $`t^{spawn}`$ mortality.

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

or, with several populations, by solving for all of them together as in
the single region case.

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
each season for both sexes using only the landed fishing mortality of
each fleet in $`\mathcal{F}^{\text{land}}`$,

``` math
F^{\text{land}}_{r,a,s,\tau,f} = \text{Frat}_{r,f,\tau} \cdot F_{\text{msy}} \cdot \text{Sel}_{r,a,s,f}^{\text{Fsh}} \cdot \text{Sel}_{r,a,s,f}^{\text{Ret}}
```

which is applied to fish where they are during the season:

``` math
C_{r,a,s,\tau,f} = \left\{ \begin{matrix}
\widetilde{N}_{r,a,s}^{\text{fished}} \cdot \dfrac{F^{\text{land}}_{r,a,s,\tau,f}}{Z_{r,a,s,\tau}} \cdot \left(1 - e^{-Z_{r,a,s,\tau}}\right), \quad \widetilde{\mathbf{N}}_{a,s}^{\text{fished}} = \left(\mathbf{N}_{a,s}^{\text{fished}}\right)^{\top}\mathbf{M}_{\tau,a,s} & \kappa = 0 \\
N_{r,a,s}^{\text{fished}} \cdot \dfrac{F^{\text{land}}_{r,a,s,\tau,f}}{Z_{r,a,s,\tau}} \cdot \left(1 - e^{-Z_{r,a,s,\tau}}\right) & \kappa = 1 \\
F^{\text{land}}_{r,a,s,\tau,f} \cdot \left[\left(\int_{0}^{1} e^{\mathbf{A}_{\tau,a,s}u}\,du\right)\mathbf{N}_{a,s}^{\text{fished}}\right]_{r} & \kappa = 2 \\
\end{matrix} \right.\ 
```

Under $`\kappa = 2`$, catch is computed from the season-integrated
abundance, where the integral runs over the elapsed fraction of the
season and is evaluated together with $`\exp(\mathbf{A}_{\tau,a,s})`$
from a single block exponential:

``` math
\exp\begin{pmatrix} \mathbf{A} & \mathbf{I} \\ \mathbf{0} & \mathbf{0} \end{pmatrix} = \begin{pmatrix} e^{\mathbf{A}} & \int_{0}^{1} e^{\mathbf{A}u}\,du \\ \mathbf{0} & \mathbf{I} \end{pmatrix}
```

Note that in every case, $`\mathbf{N}_{a,s}^{\text{fished}}`$ is
abundance at the start of season $`\tau`$, including for the penultimate
age and the plus group.

After computing $`SS{BPR}_{r}^{fished}`$ and $`SS{BPR}_{r}^{unfished}`$,
equilibrium recruitment is derived as:

``` math
{EqRec} = \mu^{Rec} \cdot \frac{4h \cdot \phi_F - (1-h) \cdot \phi_0}{(5h-1) \cdot \phi_F}
```

where $`\phi_F = \sum_r SS{BPR}_r^{fished}`$ and
$`\phi_0 = \sum_r SS{BPR}_r^{unfished}`$. Yield and $`B_{r,msy}`$ are
calculated as:

``` math
{Yield} = \sum_{\tau}^{}\sum_{a}^{}\sum_{s}^{}\sum_{f \in \mathcal{F}^{\text{land}}}^{}\sum_{r}^{} C_{r,a,s,\tau,f} \cdot W_{r,\tau,a,s,f}^{fish} \cdot {EqRec}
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
calculations, each region of a single population is initialized with one
recruit, of which $`\psi_{r,s = 1}`$ are female:

``` math
N_{o,r,a = 1}^{\text{fished}} = \left\{ \begin{matrix}
\psi_{r,s = 1} \cdot \chi_{\tau=1},\ \ \text{if }o = r \\
0,\ \ \ \text{if }o\  \neq r \\
\end{matrix} \right.\ 
```

For multi-population models, one recruit of each population is split
among the regions it recruits to:

``` math
N_{p,o,r,a = 1}^{\text{fished}} = \left\{ \begin{matrix}
\psi_{p,r,s = 1} \cdot \chi_{p,\tau=1} \cdot \zeta_{p,r},\ \ \text{if }o = r \\
0,\ \ \ \text{if }o\  \neq r \\
\end{matrix} \right.\ 
```

where $`\zeta_{p,r}`$ is one in the natal region when
`rec_region_prop_spec = "no_dispersal"`. The same seasonal transition
operator, spawning state, and analytical plus-group solution described
under global $`SPR`$ and global $`MSY`$ are applied, with cohorts
tracked by both origin $`o`$ and destination $`r`$. Catch-at-age
per-recruit is computed as for global $`MSY`$, for each origin cohort
separately, with a region-specific $`F_{r,msy}`$:

``` math
F^{\text{land}}_{r,a,s,\tau,f} = \text{Frat}_{r,f,\tau} \cdot F_{r,msy} \cdot \text{Sel}_{r,a,s,f}^{\text{Fsh}} \cdot \text{Sel}_{r,a,s,f}^{\text{Ret}}
```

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

Newton-Raphson’s method adjusts the log of $`OrigEqRec_o`$ (such that
recruitment stays above zero) until $`OrigEqRec_o = DestEqRec_o`$ for
all $`o`$. The Jacobian is derived analytically via the quotient rule
applied to the BH formula and the chain rule through the spatial
redistribution of SSB:

``` math
J_{r,o} = \delta_{r,o} - \frac{A_r B_r}{(B_r + C_r \cdot EqSSB_r^{fished})^2} \cdot SBPR_{o,r}^{fished} \cdot \frac{OrigEqRec_o}{DestEqRec_r}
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

Newton-Raphson’s method adjusts the log of $`Req_p`$ until
$`Req_p = DestEqRec_p`$ for all $`p`$. The Jacobian accounts for
cross-population coupling through stray rates:

``` math
J_{p_2, p} = \delta_{p_2, p} - \frac{A_{p_2} B_{p_2}}{(B_{p_2} + C_{p_2} \cdot \text{effSSB}_{p_2}^{fished})^2} \cdot \phi_{p \to p_2} \cdot SBPR_{p, r^{natal}_{p_2}}^{fished} \cdot \frac{Req_p}{DestEqRec_{p_2}}
```

where $`\phi_{p \to p_2} = 1`$ if $`p = p_2`$ and
$`\phi_{p \to p_2} = \phi_p / npop_r`$ otherwise.

In both cases, total yield and $`B_{p,r,msy}`$ are then defined as:

``` math
Yield_{p,r} = \sum_{o}^{}\left(\sum_{\tau}^{}\sum_{a}^{}\sum_{s}^{}\sum_{f \in \mathcal{F}^{\text{land}}}^{} C_{p,o,r,a,s,\tau,f} \cdot W_{p,r,\tau,a,s,f}^{fish}\right) \cdot R_{p,o}^{eq}
```

``` math
B_{p,r,msy} = \sum_{o}^{} SBPR_{p,o,r}^{fished} \cdot R_{p,o}^{eq}
```

where $`R_{p,o}^{eq}`$ is $`OrigEqRec_o`$ for a single population, and
$`Req_p`$ with several populations (whose recruits are already split
among regions).

``` math
F_{r,msy} = \arg\min_{F_{r,msy}} \left\{-\sum_{p}\sum_r Yield_{p,r}\right\}
```

#### Uncertainty in Reference Points

Every reference point above is solved with the estimates passed in as
fixed values, although these estimates (e.g., selectivity, natural
mortality, weight at age, $`R_0`$, and steepness) are uncertain. This
uncertainty can be propagated by solving reference points inside the
model (see *Projecting Inside the Model*), or with the approaches below.

Let $`\boldsymbol{p}`$ be the vector of estimated parameters, and
$`\Sigma`$ its covariance matrix from `sdreport`. Each reference point
$`F^*`$ is the value of $`F`$ that minimizes some criterion
$`h(\boldsymbol{p}, F)`$ (negative equilibrium yield for $`F_{msy}`$,
and the squared distance between $`SSBPR_F / SSBPR_0`$ and the target
for $`F_{x\%}`$).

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

and a 95% interval is
$`F^* \exp\left(\pm 1.96 \sqrt{\boldsymbol{d} \Sigma \boldsymbol{d}^\top}\right)`$.
Written out term by term:

``` math
\boldsymbol{d} \Sigma \boldsymbol{d}^\top = \sum_j d_j^2 \Sigma_{jj} + \sum_{j \neq k} d_j d_k \Sigma_{jk}
```

Thus, a parameter only widens the interval if it both moves the
reference point and is itself uncertain, while correlated parameters
that push the reference point in opposite directions partly offset one
another.

The sensitivities come from the minimization itself, where changing
$`p_j`$ leaves a non-zero slope at the old solution, and the solution
moves by that slope divided by the rate at which the slope changes in
$`x`$:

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

Both quantities are second derivatives of the criterion:

``` math
d_j = -\frac{\partial^2 h / \partial x \partial p_j}{\partial^2 h / \partial x^2}
```

so a flat topped criterion (e.g., a flat yield curve) gives a large
sensitivity and a wide interval.

##### Simulation

The delta method replaces the reference point with a straight line in
$`\boldsymbol{p}`$ (i.e., because it is a derivative), which is accurate
near the estimates but can mislead where the reference point
minimization criterion is strongly curved. Alternatively, parameters can
be drawn at random:

``` math
\boldsymbol{p}^{(b)} \sim MVN(\hat{\boldsymbol{p}}, \Sigma), \qquad b = 1, \ldots, B
```

where for each draw the population dynamics are rebuilt, the reference
point is re-solved, and the interval is taken from the quantiles of
$`F^{*(b)}`$. If the two approaches disagree, the delta method interval
should not be trusted.

##### Correlated quantities

Stock status compares a current quantity against a reference point built
from the same parameters (e.g., $`SSB_{n_y}`$ and $`B_{40}`$ both
increase with recruitment scale), so much of the error cancels in their
ratio. Both methods keep this cancellation.

##### What is not propagated

Only estimated quantities contribute, so an interval can be tight
because the quantities driving it (e.g., maturity at age, or natural
mortality and steepness when fixed) were fixed rather than because the
reference point is well determined.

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
$`projF_{r,\tau,y} = projF_{r,y} \cdot \phi_{r,\tau}`$. Seasons not
fished in the terminal year have
$`\phi_{r,\tau} = \varphi_{r,\tau,f} = 0`$. If a region was not fished
at all in the terminal year, both splits are taken from the last year it
was fished instead.
[`Get_Reference_Points()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md)
returns this split as `F_split`, and it needs to be passed to
[`Do_Population_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md)
whenever a region was closed in the terminal year.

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

Projected total biomass (`proj_Total_Biom`) is computed at the same
point in the season, but summed across sexes and without maturity,
following the definition of total biomass in the estimation model:

``` math
projTotBiom_{p,r,y} = \sum_s^{n_s} \sum_a^{a_+} projN_{p,r,\tau^{spawn},y,a,s}W_{p,r,\tau^{spawn},y,a,s}
```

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

Note that recruitment is the only stochastic element of these
projections, so when the state-space numbers at age are turned on
(`NAA_re`), that process error is not projected and the spread of the
projection is understated.

After recruitment processes occur, movement is applied (only in
projected years $`y > 1`$, as it has already been accounted for in the
terminal year estimates of numbers at age), followed by the seasonal
exponential mortality model. Projected spawning stock biomass and catch
are then derived, and fishing mortality in subsequent years is updated
accordingly. Catch advice for the year following the terminal assessment
year corresponds to the projected catch in projection year 2 (i.e.,
$`projCatch_{r, y = 2, f}`$).

### Projecting on a Catch Target

Rather than specifying fishing mortality, users may specify the catch
$`\tilde{C}_{r,y}`$ to be removed and solve for the fishing mortality
that removes it, with all other quantities unchanged:

``` math
\sum_p \sum_\tau \sum_f projCatch_{p,r,\tau,y,f}\big(projF_{r,y}\big) = \tilde{C}_{r,y}
```

Given that projected catch in region $`r`$ depends on fishing mortality
in every region through movement (and on same-year recruitment under
age-0 Beverton-Holt recruitment), $`projF`$ is solved numerically, by
bisection on $`[0, F^{max}]`$ for a single region, or jointly on the log
scale when several regions are solved together, so that residuals are
relative catch errors:

``` math
\varepsilon_r = \log\left(\sum_p \sum_\tau \sum_f projCatch_{p,r,\tau,y,f}\right) - \log \tilde{C}_{r,y}
```

Targets may be specified annually or seasonally. Given annual targets, a
single $`projF_{r,y}`$ is solved per region and allocated over seasons
with the seasonal split $`\phi_{r,\tau}`$. Given seasonal targets
$`\tilde{C}_{r,\tau,y}`$, a separate $`projF_{r,\tau,y}`$ is solved for
each season with the fleet split $`\varphi_{r,\tau,f}`$ kept fixed, and
seasons are solved in order, since catch in season $`\tau`$ does not
depend on later seasons:

``` math
\frac{\partial\, projCatch_{p,r,\tau,y,f}}{\partial\, projF_{r,\tau',y}} = 0, \quad \tau' > \tau
```

Note that targets are set on regions, not on populations. Fishing
mortality has no population index, so where several populations occupy a
region, the division of catch between them follows their relative
abundance and selectivity:

``` math
\frac{projCatch_{p,r,\tau,y,f}}{projCatch_{p',r,\tau,y,f}} \;\; \text{is set by } projN \text{ and } Sel^{Fsh}, \text{ not by } projF_{r,y}
```

Thus, population-specific catch should be summed to a regional total
before being supplied, and the realized split can be found in
`proj_Catch`. Years without a target revert to the harvest control rule
or user-specified fishing mortality described above.

### How the Projection Module is Organized

Within each projection year,
[`Do_Population_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md)
first generates recruitment (which, other than under age-0 Beverton-Holt
recruitment with `srr_opt$rec_lag = 0`, depends on a previous year’s
spawning biomass), then determines fishing mortality
($`projF_{r,\tau,y}`$), runs the season loop, and lastly sets the next
year’s fishing mortality if a harvest control rule is used.

#### Setting Projected Fishing Mortality

Four options are available for `fmort_opt`, which differ in when
$`projF`$ is set:

| `fmort_opt` | $`projF_{r,y}`$ is set from | Applied at |
|----|----|----|
| `"Input"` | `f_ref_pt[r, y-1]`, a fixed user-supplied $`F`$ | end of year $`y-1`$ |
| `"HCR"` | `HCR_function()` of region $`r`$’s own SSB in year $`y-1`$ | end of year $`y-1`$ |
| `"HCR_global"` | `HCR_function()` of SSB summed over all regions in year $`y-1`$ | end of year $`y-1`$ |
| `"Catch"` | solved so that realized catch equals `catch_input[r, y]` | start of year $`y`$ |

The first three depend only on the previous year’s quantities, so
`f_ref_pt[r, y]` sets the fishing mortality applied in year $`y+1`$,
while `catch_input[r, y]` is the catch taken during projection year
$`y`$. Under every option, projection year 1 replays the terminal
assessment year (unless `catch_terminal_yr = TRUE`), and the first
projected year is year 2.

#### Arguments for Catch Targets

The catch solve is controlled by the following arguments (see
[`?Do_Population_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md)):

1.  `catch_input`, which holds the targets, dimensioned by `n_regions`
    and `n_proj_yrs` for annual targets, or by `n_regions`,
    `n_proj_yrs`, and `n_seas` for seasonal targets,
2.  `catch_fallback_opt` (`"HCR"`, `"HCR_global"`, or `"Input"`), which
    determines how years left `NA` are fished (note that `NA` is no
    target, while `0` is a target of no catch),
3.  `catch_terminal_yr`, which also solves projection year 1, overriding
    the fishing mortality estimated for the terminal year, and
4.  `catch_f_max`, `catch_tol`, and `catch_max_iter`, which bound the
    search and control convergence.

Two additional quantities are returned: `proj_F_seas`, which is `proj_F`
by season, and `proj_catch_resid` (dimensioned as `catch_input`), which
is the relative miss $`\varepsilon_r`$ on each target and should be
checked directly.

#### Constraining the Rule’s Catch

Given that a harvest control rule sets fishing mortality before the year
has run, a cap on catch, or a limit on how far catch can change between
years, cannot be written exactly inside the rule. Instead,
`F_constraint` applies these constraints at the start of the year, when
the year’s numbers at age are known, by modifying the fishing mortality
from the rule (or `f_ref_pt` under `"Input"`) from projection year 2 on
(and never in a year solved to a catch target). Users can also write
their own constraints, as described in
[`?Do_Population_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md).

Two constraints are available: `catch_cap(cap)`, which lowers fishing
mortality wherever the rule’s catch is above the cap, and
`catch_stability(down, up)`, which keeps each year’s catch within a band
of the previous year’s catch. Both take `scope = "region"` (default),
applied to each region’s catch, or `scope = "global"`, applied to the
catch summed across regions. A list of constraints is applied in order,
so a cap should go last. `proj_F_rule` is the fishing mortality before
any constraint, so years where it differs from `proj_F` are years where
a constraint was applied.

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
$`B_{40}`$ calculation. Alternatively, the recruitment years can be
supplied directly with `calc_rec_yrs` (overriding `calc_rec_st_yr` and
`rec_age`), and the mean recruitment used is returned as `mean_rec`.
Note that the sablefish example does not utilize a stock recruitment
relationship. However, if a Beverton-Holt stock recruitment relationship
is utilized and users want to estimate MSY-based reference points, this
can be derived by setting `what = 'MSY'`. The `n_avg_yrs` argument
controls how many terminal years of demographic rates (selectivity,
natural mortality, weight, maturity) are averaged before computing
reference points; the default is 1 (terminal year only). The
`is_discard_fleet` argument (relevant only for MSY methods) is an
integer vector of length `n_fish_fleets` indicating which fleets should
be excluded from landed yield calculations (0 = landing fleet, 1 =
discard-only fleet).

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
(`what = 'independent_MSY'`) or a population with global density
dependence (`what = 'global_MSY'`). For MSY-based methods, the
`is_discard_fleet` argument can be used to exclude discard-only fleets
from the landed yield calculation while still allowing them to
contribute to total mortality. Yield counts the landed catch of both
sexes using the weight at age of each fishery fleet (`WAA_fish`).

#### Reference Point Uncertainty

Confidence intervals for any of the reference points above can be
obtained with `Get_Reference_Point_Uncertainty`, which takes the fitted
model object rather than a report file (since it needs the parameter
covariance), along with the same arguments as `Get_Reference_Points`.
Here, we use the fitted dusky rockfish model included in the package:

``` r

data("dusky_rtmb_model") # read in fitted dusky rockfish model

rp <- Get_Reference_Point_Uncertainty(obj = dusky_rtmb_model,
                                      SPR_x = 0.4,
                                      type = 'single_region',
                                      what = 'SPR'
                                      )
rp$refpts
```

Here, `log_se` is the standard error of $`\log F^*`$, `cv` is the
coefficient of variation, while `lwr` and `upr` are the bounds of the
interval. The sensitivities are returned in `d`, and many of these are
zero (e.g., the scale of recruitment cannot move a per-recruit quantity
like $`F_{40}`$):

``` r

# which parameters actually move F40
contrib <- abs(rp$d['f_ref_pt', ]) * sqrt(diag(dusky_rtmb_model$sdrep$cov.fixed))
head(sort(contrib, decreasing = TRUE), 4)

sum(rp$d['f_ref_pt', ] == 0) # parameters with no effect at all
```

Stock status can also be propagated through the same calculation by
passing a function of the report and the reference points to
`extra_quantities`, while `method = 'both'` also runs the simulation
approach:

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

In this case, the two columns agree closely, indicating that the
linearizing approximation is fine for this model. Additionally, terminal
spawning biomass and $`B_{40}`$ are each more uncertain than their
ratio:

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
for(y in 1:n_proj_yrs) natmort[,,y,,] <- sgl_rg_sable_rep$natmort[,,length(sgl_rg_sable_data$years),1,,]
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

Here, we use `F_constraint` to keep the catch advice within 15% of the
previous year’s catch and below 25 kt, with the cap applied last so that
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

#### Projecting on a Specified Catch

Catch can also be specified directly, which is particularly useful for
harvest projections in years when catch information has been updated but
a new assessment has not been conducted. For demonstration, we apply the
observed catch from the most recent five years to the first five years
of the projection, after which the harvest control rule resumes.

##### Lining Catch Up With Projection Years for Harvest Projection Updates

Recall that `catch_input[r, y]` is the catch removed during projection
year `y`, where projection year 1 is the terminal assessment year. For
the sablefish model, the terminal assessment year is 2024 and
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

Column 1 is left `NA` because `catch_terminal_yr` defaults to `FALSE`.
Setting it to `TRUE` solves column 1 against its own target, which is
useful when the terminal year is incomplete (e.g., an assessment
conducted partway through a year). All other inputs are the same as in
the single-region example above:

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

We can first check that the specified catches were met with
`proj_catch_resid`, which is `NA` in years without a target:

``` r

out_catch$proj_catch_resid[1, ] # ~1e-7 in years 2 to 6, NA in year 1 and years 7 to 15
out_catch$proj_F[1, 2:6]        # 0.0331 0.0371 0.0475 0.0455 0.0423
out_catch$proj_F[1, 1]          # 0.0394, the terminal year's estimated F, untouched
rowSums(terminal_F)             # 0.0394, the same value, so year 1 was not solved
sgl_ref_pt$f_ref_pt             # 0.0863
```

The fishing mortality implied by recent catch is roughly half of
$`F_{40}`$, and we can see the implications of this by plotting spawning
biomass and total biomass against the harvest control rule projection
from the previous section:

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

Given that catch is specified for the first five projected years,
spawning biomass under recent catch is higher than under the harvest
control rule, which then responds to this higher biomass once the
specified catches end:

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

Note that if a target cannot be taken at `catch_f_max` (default 5),
fishing mortality is set at `catch_f_max`, a warning is given, and
`proj_catch_resid` records how far short the catch fell.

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
natmort <- array(0, dim = c(n_pop, n_regions, n_proj_yrs, n_ages, n_sexes))
for(y in 1:n_proj_yrs) natmort[,,y,,] <- sgl_rg_sable_rep$natmort[,,length(sgl_rg_sable_data$years),1,,]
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

The projections above are conducted after the model is fit, so projected
quantities have no standard errors. Alternatively,
`Setup_Mod_Projection` adds the projection to the model itself, so that
`sdreport` also gives standard errors for projected spawning biomass,
catch, fishing mortality, and total biomass (and for reference points
solved inside the model). Given that the projection does not contribute
to the likelihood, the estimates are unchanged.

#### Setting Up the Projection

`Setup_Mod_Projection` is called after the other `Setup_Mod_*`
functions. Under the default `rec_opt = "propagate"`, recruitment in the
projection years is mean recruitment multiplied by a deviation, which
stays at its mean (such that recruitment is projected at mean
recruitment) but has the recruitment process error as its standard
error, so the projected intervals widen over time. These deviations are
specified when the model is dimensioned (one for each projection year
after the first), so for the single region sablefish model from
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
`rec_opt = "mean"` projects at mean recruitment with no deviations (and
does not need `n_proj_yrs_devs`), although the projected uncertainty
then only reflects the uncertainty in mean recruitment, which is small.

`f_opt` determines how fishing mortality is set in the projection years:

1.  `"terminal"`, which fishes at the terminal year’s fishing mortality,
2.  `"input"`, which fishes each year at the value given for it in
    `f_input` (the first column is the terminal year and is not used),
3.  `"hcr"`, which fishes at reference points supplied through
    `f_ref_pt` and `b_ref_pt` (e.g., from `Get_Reference_Points`),
    treated as known values, and
4.  `"refpt"`, which fishes at reference points solved inside the model,
    so that the uncertainty in $`F_{40}`$ and $`B_{40}`$ is propagated
    into the projection.

Under `"refpt"`, the reference points are defined with `refpt_type`,
`refpt_what` and `SPR_x`, named as in `Get_Reference_Points`. Under
either of the last two options, there is no harvest control rule unless
one is given through `hcr_function`, so every projection year is fished
at the F reference point (e.g., $`F_{40}`$) regardless of stock status.

Each reference point is projected with the recruitment it assumes. Under
the SPR options, projected recruitment varies around mean recruitment,
while under the MSY options, it follows the stock-recruitment curve that
the model was fit with. Thus, a long projection at $`F_{40}`$ settles at
$`B_{40}`$, and one at $`F_{MSY}`$ settles at $`B_{MSY}`$, as long as
the biology and selectivity do not change over the projection. Either
one can be chosen directly with `recruitment_opt`.

#### Reference Points Solved Inside the Model

Here, we project 15 years under a harvest control rule (`hcr_threshold`,
the same threshold rule as `HCR_function` above) on $`F_{40}`$ and
$`B_{40}`$ solved inside the model, with mean recruitment calculated as
in the projections above:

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

The reference points (which equal those from `Get_Reference_Points` with
the same recruitment years) and projected quantities are then reported
like any other derived quantity, and catch advice is again taken from
the second projection year:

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

In this case, sablefish spawning biomass stays above $`B_{40}`$
throughout (see `proj_model$rep$proj_status`), so `proj_F` is $`F_{40}`$
from the second projection year on. The projected intervals include
uncertainty in terminal numbers at age, the reference points, and future
recruitment. Other projected quantities are reported as `log_proj_Catch`
(by region and year), `log_proj_F`, `log_proj_Total_Biom` and
`log_proj_status` (spawning biomass relative to $`B_{40}`$).

#### Writing a Control Rule for the Model

Users can also pass their own rule to `hcr_function`. However, inside
the model, spawning biomass `x` (and under `f_opt = "refpt"`, the
reference points `frp` and `brp`) cannot be compared with `>` or `<`, so
passing `HCR_function` from above stops with the error
`Comparison is generally unsafe for AD types`. Instead, comparisons
should be made on
[`ad_value()`](https://chengmatt.github.io/SPoRC/dev/reference/ad_value.md)
of each quantity, while the arithmetic is kept on `x` so that the rule
still has a derivative:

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

This version also works in `Do_Population_Projection`. Note that the
branch of the rule is chosen at the estimates, so the standard errors do
not reflect how the advice would change if the stock were on the other
side of $`B_{40}`$.

#### Capping and Stabilizing the Catch

`F_constraint` can also be applied inside the model, with or without a
harvest control rule. Here, no rule is given, so each year starts from
$`F_{40}`$, and catch is kept within 15% of the previous year’s catch
and below 40 kt, with the cap applied last:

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

Note that in years where the cap is applied, catch has no standard
error, and the uncertainty is instead in fishing mortality and spawning
biomass.

#### Projecting on a Specified Catch

Catch can also be specified with `catch_input`, as in
`Do_Population_Projection`, where years left `NA` are fished under
`f_opt` (with any `F_constraint` applied):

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

Similarly, the specified catch has no standard error. Note that when
every year is specified, the reference points (and any rule) are not
used.

## References

Kapur, M.S., Siple, M.C., Olmos, M., Privitera-Johnson, K.M., Adams, G.,
Best, J., Castillo-Jordán, C., Cronin-Fine, L., Havron, A.M., Lee, Q.,
Methot, R.D., Punt, A.E., 2021. Equilibrium reference point calculations
for the next generation of spatial assessments. Fisheries Research 244,
106132. <https://doi.org/10.1016/j.fishres.2021.106132>

Miller, T.J., Brooks, E.N., 2021. Steepness is a slippery slope. Fish
and Fisheries 22, 634-645.
