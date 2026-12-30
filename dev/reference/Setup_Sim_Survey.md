# Set up survey inputs for the operating model

Sets up survey selectivity, catchability and timing, and how survey
indices and compositions are simulated in the operating model. Most data
sources have a population-specific counterpart (`_pop`), drawn from each
population's own numbers. Call after
[`Setup_Sim_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md).

## Usage

``` r
Setup_Sim_Survey(
  sim_list,
  srv_sel_input,
  ObsSrvIdx_SE = array(0.2, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas,
    sim_list$n_srv_fleets)),
  ln_sigmaSrvIdxAA = array(log(0.2), dim = c(sim_list$n_obs_ages, sim_list$n_sexes,
    sim_list$n_srv_fleets)),
  UseSrvIdxAA = array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas,
    sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_srv_fleets)),
  ObsSrvIdxAA_SE = NULL,
  SrvIdxAA_Type = "spltRaggS",
  SrvIdxAA_LikeType = "lognormal",
  SrvIdxAA_sigma_form = "none",
  use_srv_idx_aa = rep(0, sim_list$n_srv_fleets),
  AgeObsCorr_srv_idx = "iid",
  trans_rho_srv_idx = NULL,
  trans_rho_srv_idx_year = NULL,
  trans_rho_srv_idx_us = NULL,
  SrvIdxAA_seas_Type = 0,
  UseSrvIdxAA_pop = NULL,
  ln_sigmaSrvIdxAA_pop = NULL,
  ObsSrvIdxAA_pop_SE = NULL,
  SrvIdxAA_pop_Type = "spltRaggS",
  SrvIdxAA_pop_LikeType = "lognormal",
  SrvIdxAA_pop_sigma_form = "none",
  SrvIdxAA_pop_seas_Type = 0,
  AgeObsCorr_srv_idx_pop = "iid",
  trans_rho_srv_idx_pop = NULL,
  trans_rho_srv_idx_pop_year = NULL,
  trans_rho_srv_idx_pop_us = NULL,
  ObsSrvIdx_pop_SE = array(0.2, dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_yrs, sim_list$n_seas, sim_list$n_srv_fleets)),
  srv_q_input = array(1, dim = c(sim_list$n_regions, sim_list$n_yrs,
    sim_list$n_srv_fleets, sim_list$n_sims)),
  t_srv = array(1, dim = c(sim_list$n_regions, sim_list$n_seas, sim_list$n_srv_fleets)),
  srv_idx_type = array(1, dim = c(sim_list$n_srv_fleets)),
  srv_idx_ages = NULL,
  SrvIdx_LikeType = rep(0, sim_list$n_srv_fleets),
  sigmaSrvIdx_form = "fix",
  ln_sigmaSrvIdx = NULL,
  sigmaSrvIdx_pop_form = "fix",
  ln_sigmaSrvIdx_pop = NULL,
  SrvIdx_seas_Type = NULL,
  SrvIdx_pop_seas_Type = NULL,
  SrvAgeComps_seas_Type = NULL,
  SrvLenComps_seas_Type = NULL,
  SrvAgeComps_pop_seas_Type = NULL,
  SrvLenComps_pop_seas_Type = NULL,
  seas_agg_slot = NULL,
  SrvIdx_Cov = NULL,
  UseSrvIdx = NULL,
  SrvIdx_CV = NULL,
  SrvIdx_Corr = NULL,
  comp_srv_caal_like = rep(999, sim_list$n_srv_fleets),
  ISS_Srv_caal = NULL,
  ln_Srv_caal_theta = NULL,
  ln_Srv_caal_theta_agg = NULL,
  Srv_caal_Type = array(999, dim = c(sim_list$n_yrs, sim_list$n_srv_fleets)),
  comp_srvage_like = rep(0, sim_list$n_srv_fleets),
  ISS_SrvAgeComps = array(100, dim = c(sim_list$n_regions, sim_list$n_yrs,
    sim_list$n_seas, sim_list$n_sexes, sim_list$n_srv_fleets, sim_list$n_sims)),
  ln_SrvAge_theta = array(log(1), dim = c(sim_list$n_regions, sim_list$n_sexes,
    sim_list$n_srv_fleets)),
  ln_SrvAge_theta_agg = rep(log(1), sim_list$n_srv_fleets),
  SrvAge_corr_pars_agg = rep(0.01, sim_list$n_srv_fleets),
  SrvAge_corr_pars = array(0.01, dim = c(sim_list$n_regions, sim_list$n_sexes,
    sim_list$n_srv_fleets, 2)),
  SrvAgeComps_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_srv_fleets)),
  comp_srvlen_like = rep(0, sim_list$n_srv_fleets),
  ISS_SrvLenComps = array(100, dim = c(sim_list$n_regions, sim_list$n_yrs,
    sim_list$n_seas, sim_list$n_sexes, sim_list$n_srv_fleets, sim_list$n_sims)),
  ln_SrvLen_theta = array(log(1), dim = c(sim_list$n_regions, sim_list$n_sexes,
    sim_list$n_srv_fleets)),
  ln_SrvLen_theta_agg = rep(log(1), sim_list$n_srv_fleets),
  SrvLen_corr_pars_agg = rep(0.01, sim_list$n_srv_fleets),
  SrvLen_corr_pars = array(0.01, dim = c(sim_list$n_regions, sim_list$n_sexes,
    sim_list$n_srv_fleets, 2)),
  SrvLenComps_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_srv_fleets)),
  comp_srvage_pop_like = rep(0, sim_list$n_srv_fleets),
  ISS_SrvAgeComps_pop = array(100, dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_yrs, sim_list$n_seas, sim_list$n_sexes, sim_list$n_srv_fleets,
    sim_list$n_sims)),
  ln_SrvAge_pop_theta = array(log(1), dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_sexes, sim_list$n_srv_fleets)),
  ln_SrvAge_pop_theta_agg = array(log(1), dim = c(sim_list$n_pop, sim_list$n_srv_fleets)),
  SrvAge_pop_corr_pars = array(0.01, dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_sexes, sim_list$n_srv_fleets, 2)),
  SrvAge_pop_corr_pars_agg = array(0.01, dim = c(sim_list$n_pop, sim_list$n_srv_fleets)),
  SrvAgeComps_pop_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_srv_fleets)),
  comp_srvlen_pop_like = rep(0, sim_list$n_srv_fleets),
  ISS_SrvLenComps_pop = array(100, dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_yrs, sim_list$n_seas, sim_list$n_sexes, sim_list$n_srv_fleets,
    sim_list$n_sims)),
  ln_SrvLen_pop_theta = array(log(1), dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_sexes, sim_list$n_srv_fleets)),
  ln_SrvLen_pop_theta_agg = array(log(1), dim = c(sim_list$n_pop, sim_list$n_srv_fleets)),
  SrvLen_pop_corr_pars = array(0.01, dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_sexes, sim_list$n_srv_fleets, 2)),
  SrvLen_pop_corr_pars_agg = array(0.01, dim = c(sim_list$n_pop, sim_list$n_srv_fleets)),
  SrvLenComps_pop_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_srv_fleets)),
  SrvLenComps_sel = rep("age", sim_list$n_srv_fleets),
  srv_sel_l_input = NULL
)
```

## Arguments

- sim_list:

  Simulation list from
  [`Setup_Sim_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md).

- srv_sel_input:

  Survey selectivity at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_srv_fleets x n_sims]`
  (required).

- ObsSrvIdx_SE:

  Observation error for the survey index
  `[n_regions x n_yrs x n_seas x n_srv_fleets]` (default = `0.2`).

- ln_sigmaSrvIdxAA:

  Observation error for the survey index at age, log scale
  `[n_obs_ages x n_sexes x n_srv_fleets]` (default = `log(0.2)`). The
  sex dimension is required.

- UseSrvIdxAA:

  Indicator for whether the survey index at age is simulated
  `[n_regions x n_yrs x n_seas x n_obs_ages x n_sexes x n_srv_fleets]`
  (default = `0`). The index at age is read through
  `AgeingError_srv_input` onto the observed ages. A data source summed
  over sexes has its flag in the first sex.

- ObsSrvIdxAA_SE:

  Reported standard errors for the survey index at age, dimensioned as
  `UseSrvIdxAA` (default = `NULL`, zeros). Only read when
  `SrvIdxAA_sigma_form` uses the data.

- SrvIdxAA_Type:

  Which dimensions the survey index at age is reported by (default =
  `"spltRaggS"`). One value for all fleets, one per fleet, or year and
  fleet specifications such as `"spltRaggS_Year_1-20_Fleet_1"`. Options:

  - `"agg"` (`0`): Summed over regions and sexes

  - `"spltRaggS"` (`1`): Split by region, summed over sexes

  - `"aggRspltS"` (`2`): Summed over regions, split by sex

  - `"spltRspltS"` (`3`): Split by region and sex

  A summed dimension is stored in its first region or sex.

- SrvIdxAA_LikeType:

  Error distribution for the survey index at age, `"lognormal"` (`0`) or
  `"normal"` (`1`), one value for all fleets or one per fleet (default =
  `"lognormal"`).

- SrvIdxAA_sigma_form:

  Where the observation error for the survey index at age comes from
  (default = `"none"`). Options:

  - `"none"` (`0`): `ln_sigmaSrvIdxAA` alone

  - `"data"` (`1`): `ObsSrvIdxAA_SE` alone

  - `"est_additive"` (`2`): The sum of both

  - `"est_quadrature"` (`3`): Both, added in quadrature

- use_srv_idx_aa:

  Indicator for whether each fleet's index at age is simulated
  `[n_srv_fleets]` (default = `0`).

- AgeObsCorr_srv_idx:

  Correlation of the index at age residuals, one value for all fleets or
  one per fleet, as in
  [`Setup_Mod_SrvIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md)
  (default = `"iid"`). Options:

  - `"iid"` (`0`): Independent across ages

  - `"1dar1"` (`1`): AR1 across ages

  - `"us"` (`2`): Unstructured across ages

  - `"2dar1"` (`3`): AR1 across ages and observed years

- trans_rho_srv_idx:

  Correlation across ages for the index at age, unconstrained
  `[n_regions x n_sexes x n_srv_fleets]` (default = `NULL`, zero).

- trans_rho_srv_idx_year:

  Correlation across years for the index at age, unconstrained
  `[n_regions x n_sexes x n_srv_fleets]` (default = `NULL`, zero).

- trans_rho_srv_idx_us:

  Unstructured correlation parameters for the index at age, one per pair
  of observed ages, unconstrained
  `[n_pairs x n_regions x n_sexes x n_srv_fleets]` (default = `NULL`,
  zero).

- SrvIdxAA_seas_Type:

  Whether the index at age is drawn each season or once a year, one
  value for all fleets or one per fleet (default = `0`). Options:

  - `"spltSeas"` (`0`): Drawn each season

  - `"aggSeas"` (`1`): Drawn once a year from all seasons summed, into
    the season its `UseSrvIdxAA` flags name

- UseSrvIdxAA_pop:

  Indicator for whether the population-specific index at age is
  simulated
  `[n_pop x n_regions x n_yrs x n_seas x n_obs_ages x n_sexes x n_srv_fleets]`
  (default = `NULL`, none).

- ln_sigmaSrvIdxAA_pop:

  Observation error for the population-specific index at age, log scale
  `[n_pop x n_obs_ages x n_sexes x n_srv_fleets]` (default = `NULL`,
  `log(0.2)`).

- ObsSrvIdxAA_pop_SE:

  Reported standard errors for the population-specific index at age,
  dimensioned as `UseSrvIdxAA_pop` (default = `NULL`, zeros).

- SrvIdxAA_pop_Type:

  Which dimensions the population-specific index at age is reported by,
  with the options of `SrvIdxAA_Type` (default = `"spltRaggS"`).

- SrvIdxAA_pop_LikeType:

  Error distribution for the population-specific index at age, with the
  options of `SrvIdxAA_LikeType` (default = `"lognormal"`).

- SrvIdxAA_pop_sigma_form:

  Where the observation error for the population-specific index at age
  comes from, with the options of `SrvIdxAA_sigma_form` (default =
  `"none"`).

- SrvIdxAA_pop_seas_Type:

  Whether the population-specific index at age is drawn each season or
  once a year, as `SrvIdxAA_seas_Type` (default = `0`).

- AgeObsCorr_srv_idx_pop:

  Correlation of the population-specific index at age residuals, with
  the options of `AgeObsCorr_srv_idx` (default = `"iid"`).

- trans_rho_srv_idx_pop:

  Correlation across ages for the population-specific index at age,
  unconstrained `[n_pop x n_regions x n_sexes x n_srv_fleets]` (default
  = `NULL`, zero).

- trans_rho_srv_idx_pop_year:

  Correlation across years for the population-specific index at age,
  unconstrained `[n_pop x n_regions x n_sexes x n_srv_fleets]` (default
  = `NULL`, zero).

- trans_rho_srv_idx_pop_us:

  Unstructured correlation parameters for the population-specific index
  at age, unconstrained
  `[n_pairs x n_pop x n_regions x n_sexes x n_srv_fleets]` (default =
  `NULL`, zero).

- ObsSrvIdx_pop_SE:

  Observation error for the population-specific survey index
  `[n_pop x n_regions x n_yrs x n_seas x n_srv_fleets]` (default =
  `0.2`).

- srv_q_input:

  Survey catchability `[n_regions x n_yrs x n_srv_fleets x n_sims]`
  (default = `1`).

- t_srv:

  Survey timing as a fraction of the season (of the year when
  `n_seas = 1`) `[n_regions x n_seas x n_srv_fleets]` (default = `1`).

- srv_idx_type:

  Survey index type `[n_srv_fleets]` (default = `1`). Options:

  - `"abd"` (`0`): Abundance index

  - `"biom"` (`1`): Biomass index

  - `"none"` (`999`): No index

- srv_idx_ages:

  Ages counted in each fleet's index, a 0/1 array
  `[n_ages x n_srv_fleets]`, as `srv_idx_ages` in the estimation model
  (default = `NULL`, all ages).

- SrvIdx_LikeType:

  Error distribution for each fleet's index `[n_srv_fleets]` (default =
  `0`). Options:

  - `"lognormal"` (`0`): Lognormal

  - `"normal"` (`1`): Normal

  - `"mvn"` (`2`): Multivariate normal, drawn from `SrvIdx_Cov` instead
    of `ObsSrvIdx_SE` (see
    [`cov_to_factor`](https://chengmatt.github.io/SPoRC/dev/reference/cov_to_factor.md))

  The population-specific index of an `"mvn"` fleet stays lognormal.

- sigmaSrvIdx_form:

  How the survey index sd combines `ObsSrvIdx_SE` with an estimated
  part, as `sigmaSrvIdx_spec` in
  [`Setup_Mod_SrvIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md)
  (default = `"fix"`). Options:

  - `"fix"` (`0`): `ObsSrvIdx_SE` alone

  - `"est_additive"` (`1`): `SE + sigma`

  - `"est_quadrature"` (`2`): `sqrt(SE^2 + sigma^2)`

  - `"est_replace"` (`3`): `sigma` alone

- ln_sigmaSrvIdx:

  Estimated part of the survey index sd, log scale `[n_srv_fleets]`
  (default = `NULL`). Required when `sigmaSrvIdx_form` is not `"fix"`.

- sigmaSrvIdx_pop_form:

  How the population-specific survey index sd is formed, with the
  options of `sigmaSrvIdx_form` (default = `"fix"`).

- ln_sigmaSrvIdx_pop:

  Estimated part of the population-specific survey index sd, log scale
  `[n_srv_fleets]` (default = `NULL`).

- SrvIdx_seas_Type:

  Whether the survey index is drawn each season or once a year, one
  value for all fleets or one per fleet (default = `NULL`,
  `"spltSeas"`). Options:

  - `"spltSeas"` (`0`): Drawn each season

  - `"aggSeas"` (`1`): Drawn once a year as the season total, into the
    season named in `seas_agg_slot`

  Cannot be `"aggSeas"` for an `"mvn"` fleet. An estimation model fit to
  these data should flag the same season in its `Use` array and set the
  matching argument in
  [`Setup_Mod_SrvIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md).

- SrvIdx_pop_seas_Type:

  Whether the population-specific survey index is drawn each season or
  once a year, with the options of `SrvIdx_seas_Type` (default =
  `NULL`).

- SrvAgeComps_seas_Type:

  Whether survey age compositions are drawn each season or once a year,
  with the options of `SrvIdx_seas_Type` (default = `NULL`). A year
  total is drawn from the numbers summed over the year.

- SrvLenComps_seas_Type:

  Whether survey length compositions are drawn each season or once a
  year, with the options of `SrvIdx_seas_Type` (default = `NULL`).

- SrvAgeComps_pop_seas_Type:

  Whether population-specific survey age compositions are drawn each
  season or once a year, with the options of `SrvIdx_seas_Type` (default
  = `NULL`).

- SrvLenComps_pop_seas_Type:

  Whether population-specific survey length compositions are drawn each
  season or once a year, with the options of `SrvIdx_seas_Type` (default
  = `NULL`).

- seas_agg_slot:

  Named list, by survey data source (`"SrvIdx"`, `"SrvAgeComps_pop"`,
  and so on), of the season each fleet's year total is written into,
  each an integer matrix `[n_yrs x n_srv_fleets]` (default = `NULL`,
  season 1). See
  [`Setup_Sim_Fishing`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fishing.md).

- SrvIdx_Cov:

  List with one fixed covariance matrix per fleet, over that fleet's
  fitted index observations in the order they appear in `UseSrvIdx`
  (default = `NULL`). Required for `"mvn"` fleets.

- UseSrvIdx:

  Indicator array from the estimation model
  `[n_regions x n_yrs x n_seas x n_srv_fleets]`, used to place each
  simulated observation in `SrvIdx_Cov` (default = `NULL`). Required for
  `"mvn"` fleets. The year dimension may be shorter than `n_yrs`, in
  which case later years use the mean scale and loading.

- SrvIdx_CV:

  Coefficient of variation of each `"mvn"` fleet's index
  `[n_srv_fleets]`, `NA` for other fleets (default = `NULL`). If
  supplied, the index sd is `SrvIdx_CV` times the true index, so it
  follows the population. Years in `SrvIdx_Cov` keep their own sd, and
  `SrvIdx_Cov` can be left out to use the coefficient of variation in
  every year.

- SrvIdx_Corr:

  Correlation between any two index observations of each `"mvn"` fleet
  `[n_srv_fleets]`, from 0 to less than 1 (default = `NULL`). Required
  with `SrvIdx_CV`, and used in every year in place of the correlations
  in `SrvIdx_Cov`.

- comp_srv_caal_like:

  Conditional age-at-length likelihood for each fleet `[n_srv_fleets]`
  (default = `999`). Options:

  - `"Multinomial"` (`0`): Multinomial

  - `"Dirichlet-Multinomial"` (`1`): Dirichlet-multinomial

  - `"none"` (`999`): Not simulated

- ISS_Srv_caal:

  Number of fish aged in each length bin
  `[n_regions x n_yrs x n_seas x n_caal_lens x n_sexes x n_srv_fleets x n_sims]`
  (default = `NULL`, no conditional age-at-length). Conditional
  age-at-length is simulated when this is supplied and
  `comp_srv_caal_like` is not `"none"`. A bin whose sample size rounds
  to zero is skipped. Requires `n_lens`.

- ln_Srv_caal_theta:

  Overdispersion for the Dirichlet-multinomial, log scale
  `[n_regions x n_sexes x n_srv_fleets]` (default = `NULL`, `log(1)`).

- ln_Srv_caal_theta_agg:

  Overdispersion for aggregated conditional age-at-length, log scale
  `[n_srv_fleets]` (default = `NULL`, `log(1)`).

- Srv_caal_Type:

  Conditional age-at-length structure `[n_yrs x n_srv_fleets]` (default
  = `999`). Options:

  - `"agg"` (`0`): Pooled across regions and sexes

  - `"spltRspltS"` (`1`): Split by region and sex, each sex in a length
    bin drawn as its own sample

  - `"spltRjntS"` (`2`): Split by region, one sample across ages and
    sexes

  - `"none"` (`999`): Not simulated

- comp_srvage_like:

  Survey age composition likelihood for each fleet `[n_srv_fleets]`
  (default = `0`). Options:

  - `"Multinomial"` (`0`): Multinomial

  - `"Dirichlet-Multinomial"` (`1`): Dirichlet-multinomial

  - `"iid-Logistic-Normal"` (`2`): Logistic-normal, independent bins

  - `"1d-Logistic-Normal"` (`3`): Logistic-normal, AR1 across bins

  - `"2d-Logistic-Normal"` (`4`): Logistic-normal, AR1 across bins and a
    constant correlation across sexes. Requires `"spltRjntS"`
    compositions

  - `"iid-Logistic-Normal-miss0"` (`5`): As `2`, with the variance
    divided by the input sample size

  - `"1d-Logistic-Normal-miss0"` (`6`): As `3`, with the variance
    divided by the input sample size and a positive correlation

  - `"2d-Logistic-Normal-miss0"` (`7`): As `4`, with the variance
    divided by the input sample size and positive correlations

  - `"none"` (`999`): Not simulated

- ISS_SrvAgeComps:

  Input sample size for survey age compositions
  `[n_regions x n_yrs x n_seas x n_sexes x n_srv_fleets x n_sims]`
  (default = `100`).

- ln_SrvAge_theta:

  Overdispersion (Dirichlet-multinomial) or sd (logistic-normal) for
  survey age compositions, log scale
  `[n_regions x n_sexes x n_srv_fleets]` (default = `log(1)`).

- ln_SrvAge_theta_agg:

  Overdispersion or sd for aggregated survey age compositions, log scale
  `[n_srv_fleets]` (default = `log(1)`).

- SrvAge_corr_pars_agg:

  Correlation across bins for aggregated survey age compositions,
  unconstrained `[n_srv_fleets]` (default = `0.01`).

- SrvAge_corr_pars:

  Correlation parameters for survey age compositions, unconstrained
  `[n_regions x n_sexes x n_srv_fleets x 2]` (default = `0.01`). The
  first is the correlation across bins and the second the correlation
  across sexes.

- SrvAgeComps_Type:

  Survey age composition structure `[n_yrs x n_srv_fleets]` (default =
  `2`). Options:

  - `"agg"` (`0`): Aggregated across regions and sexes

  - `"spltRspltS"` (`1`): Split by region and sex

  - `"spltRjntS"` (`2`): Split by region, joint by sex

  - `"none"` (`999`): Not simulated

- comp_srvlen_like:

  Survey length composition likelihood for each fleet, with the options
  of `comp_srvage_like` (default = `0`).

- ISS_SrvLenComps:

  Input sample size for survey length compositions
  `[n_regions x n_yrs x n_seas x n_sexes x n_srv_fleets x n_sims]`
  (default = `100`).

- ln_SrvLen_theta:

  Overdispersion or sd for survey length compositions, log scale
  `[n_regions x n_sexes x n_srv_fleets]` (default = `log(1)`).

- ln_SrvLen_theta_agg:

  Overdispersion or sd for aggregated survey length compositions, log
  scale `[n_srv_fleets]` (default = `log(1)`).

- SrvLen_corr_pars_agg:

  Correlation across bins for aggregated survey length compositions,
  unconstrained `[n_srv_fleets]` (default = `0.01`).

- SrvLen_corr_pars:

  Correlation parameters for survey length compositions, as
  `SrvAge_corr_pars` `[n_regions x n_sexes x n_srv_fleets x 2]` (default
  = `0.01`).

- SrvLenComps_Type:

  Survey length composition structure, with the options of
  `SrvAgeComps_Type` (default = `2`).

- comp_srvage_pop_like:

  Population-specific survey age composition likelihood, with the
  options of `comp_srvage_like` (default = `0`).

- ISS_SrvAgeComps_pop:

  Input sample size for population-specific survey age compositions
  `[n_pop x n_regions x n_yrs x n_seas x n_sexes x n_srv_fleets x n_sims]`
  (default = `100`).

- ln_SrvAge_pop_theta:

  Overdispersion or sd for population-specific survey age compositions,
  log scale `[n_pop x n_regions x n_sexes x n_srv_fleets]` (default =
  `log(1)`).

- ln_SrvAge_pop_theta_agg:

  Overdispersion or sd for aggregated population-specific survey age
  compositions, log scale `[n_pop x n_srv_fleets]` (default = `log(1)`).

- SrvAge_pop_corr_pars:

  Correlation parameters for population-specific survey age
  compositions, unconstrained
  `[n_pop x n_regions x n_sexes x n_srv_fleets x 2]` (default = `0.01`).

- SrvAge_pop_corr_pars_agg:

  Correlation across bins for aggregated population-specific survey age
  compositions, unconstrained `[n_pop x n_srv_fleets]` (default =
  `0.01`).

- SrvAgeComps_pop_Type:

  Population-specific survey age composition structure, with the options
  of `SrvAgeComps_Type` (default = `2`).

- comp_srvlen_pop_like:

  Population-specific survey length composition likelihood, with the
  options of `comp_srvage_like` (default = `0`).

- ISS_SrvLenComps_pop:

  Input sample size for population-specific survey length compositions
  `[n_pop x n_regions x n_yrs x n_seas x n_sexes x n_srv_fleets x n_sims]`
  (default = `100`).

- ln_SrvLen_pop_theta:

  Overdispersion or sd for population-specific survey length
  compositions, log scale `[n_pop x n_regions x n_sexes x n_srv_fleets]`
  (default = `log(1)`).

- ln_SrvLen_pop_theta_agg:

  Overdispersion or sd for aggregated population-specific survey length
  compositions, log scale `[n_pop x n_srv_fleets]` (default = `log(1)`).

- SrvLen_pop_corr_pars:

  Correlation parameters for population-specific survey length
  compositions, unconstrained
  `[n_pop x n_regions x n_sexes x n_srv_fleets x 2]` (default = `0.01`).

- SrvLen_pop_corr_pars_agg:

  Correlation across bins for aggregated population-specific survey
  length compositions, unconstrained `[n_pop x n_srv_fleets]` (default =
  `0.01`).

- SrvLenComps_pop_Type:

  Population-specific survey length composition structure, with the
  options of `SrvAgeComps_Type` (default = `2`).

- SrvLenComps_sel:

  Whether survey length compositions are selected at age or at length,
  as in
  [`Setup_Mod_SrvIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md)
  `[n_srv_fleets]` (default = `"age"`). Options:

  - `"age"` (`0`): Selected at age

  - `"length"` (`1`): The numbers at each age are spread over length and
    selected with `srv_sel_l_input`

- srv_sel_l_input:

  Survey selectivity at length
  `[n_regions x n_yrs x n_lens x n_sexes x n_srv_fleets x n_sims]`
  (default = `NULL`). Required when any `SrvLenComps_sel = "length"`.

## Value

Updated `sim_list` with the survey inputs, character options converted
to integer codes.

## See also

Other Simulation Setup:
[`Setup_Sim_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Biologicals.md),
[`Setup_Sim_Containers()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Containers.md),
[`Setup_Sim_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md),
[`Setup_Sim_Fishing()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fishing.md),
[`Setup_Sim_Fleet_Devs()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fleet_Devs.md),
[`Setup_Sim_NAA_state()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_NAA_state.md),
[`Setup_Sim_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md),
[`Setup_Sim_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Tagging.md),
[`Setup_sim_env()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
[`Simulate_Pop_Static()`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md),
[`run_annual_cycle()`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md),
[`simulation_data_to_SPoRC()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_data_to_SPoRC.md),
[`simulation_self_test()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md)
