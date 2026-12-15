# EBS Pacific cod bridge data (Model 24.1)

A data list containing inputs for the 2024 eastern Bering Sea Pacific
cod assessment (Model 24.1). The model is single region and single sex,
with Richards growth (annual deviations on the length at the young
reference age and on K, applied by cohort), length-based double normal
selectivity with two fishery blocks and annual deviations on the survey
width, compositions on coarser length bins than the population, and two
ageing error definitions. The assessment's report quantities (`$ss3`),
weight and fecundity at age by year (`$wtatage`), and maximum likelihood
estimates (`$mle`) are also included, which are used in the Pacific cod
regression test to evaluate SPoRC at the assessment's estimates. Built
by `dev/pcod_bridge/R/build_pcod_data.R` from the AFSC EBS_PCOD
repository.

## Usage

``` r
sgl_rg_ebs_pcod_data
```

## Format

A named list of observation arrays, biological inputs, the assessment's
configuration, `$LenBinMap` (the population-to-data length bin map),
`$MatAA` (maturity at age as the share of the weight at age that
spawns), `$wtatage` (weight and fecundity at age by year), `$mle`
(parameter values) and `$ss3` (report quantities: numbers at age,
spawning biomass, recruitment, total biomass, catch, the index, growth
parameters by year, selectivity at length and age, expected
compositions, likelihood components and deviation penalties).

## Source

<https://github.com/afsc-assessments/EBS_PCOD>
