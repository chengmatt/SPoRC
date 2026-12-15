# Development Roadmap

This document records what `SPoRC` development is working towards, what
is saved for later to be revisited, and what is likely not in the
development plan (out of scope).

Three tracks are under active development: structural equation models
linking the deviation processes to each other and to environmental
covariates, process error on the remaining parameter blocks, and
electronic tagging. Close-kin mark-recapture is planned, but has not
been started.

Work to date has involved the following released versions:

## Released versions

| Version | Date | What it added |
|----|----|----|
| 1.0.0 | 2025-11-24 | First public release. Age, sex, season and region structured dynamics, closed loop simulation and management strategy evaluation. |
| 1.1.0 | 2026-03-31 | Movement estimated as a continuous time Markov chain with preference functions. |
| 1.2.0.9000 | in development | Population specific (natal homing) and seasonal dynamics, discarding and retention, time varying and semi-parametric growth, conditional age at length, at age data sources, estimated index observation error, per fleet ageing error, numbers at age as a state space process, and catchability process error. |

## In progress

### Structural equation models and environmental covariates

Recruitment, the state-space numbers at age, time-varying and
semi-parametric growth, continuous movement, and catchability each
estimate annual deviations, and each of these has its own penalty.
Estimating these deviations jointly with environmental covariates, with
estimated paths between them, would allow a covariate to affect any of
these processes, and one process to inform another. Structural equation
models are under consideration for this.

### Process error on the remaining parameter blocks

Selectivity and growth deviations can already be estimated with a choice
of covariance structures, while fishing mortality and catchability
deviations can be independent, a random walk, or first-order
autoregressive. However, natural mortality is still constant within a
population, region, and time block. Allowing for annual deviations in
natural mortality would also allow a temperature or body condition
covariate to be specified for natural mortality.

### Electronic tagging

Conventional tags inform movement through recaptures, which are sparse,
only occur where the fishery operates, and depend on a reporting rate.
Archival and satellite tags record position throughout a fish’s life
independently of the fishery, and thus inform movement rates directly,
rather than movement rates confounded with fishing processes. An
experimental implementation was developed but removed from the package
when the movement parameterization changed, and it is being reworked for
the current parameterization.

## Implemented

### Numbers at age as a state space process

Without process error on numbers at age, recruitment is the only
stochastic element of the population. From age two onwards, numbers at
age are determined by recruitment, mortality, and movement, so any
misspecification in natural mortality, selectivity, or the reported
catch is absorbed by the recruitment deviations. Process error on
numbers at age (as in SAM and WHAM) allows that misspecification to
enter at the age it occurs instead. The state can be placed at the start
of each season as well as each year. Note that the state is not advanced
in the deterministic projection, so a forecast from a state-space model
does not include that process error, while the closed loop operating
model does advance the state.

## To be revisited

### Close-kin mark-recapture

Close-kin mark-recapture estimates absolute abundance from the rate at
which pairs of sampled fish are found to be related. The quantities it
requires are already available in the report file (numbers at age by
population, region, year, and sex, maturity-at-age, and weight-at-age,
from which relative reproductive output can be derived), but the
pairwise comparison data and its likelihood have not been implemented.

## Outside current scope

| Capability | Rationale |
|----|----|
| Multispecies models and predation mortality | `SPoRC` is designed for single-species population dynamics, potentially with multiple populations or regions. Multispecies interactions and predation mortality are therefore outside the current scope of the framework. |
| Fully length-structured dynamics | `SPoRC` uses age as the primary population-structure dimension. Length-based observations and selectivity can be represented through age-length relationships without requiring the population dynamics themselves to be fully length structured. A fully length-structured implementation would substantially expand the model structure and computational burden without being necessary for the primary applications of `SPoRC`. |
| Hermaphroditism and sex change | `SPoRC` assumes sex is fixed after recruitment. Given that hermaphroditism and sex change are relevant to relatively few species and are not a primary focus of the intended applications, they are outside the current scope of the framework. |
