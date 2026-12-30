# Set up fishery inputs for the operating model

Sets up fishing mortality, fishery selectivity, catchability, retention
and discard mortality, and how catch, discards, fishery indices and
compositions are simulated in the operating model. Most data sources
have a population-specific counterpart (`_pop`), which is drawn from
each population's own numbers and never summed over populations. Call
after
[`Setup_Sim_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md).

## Usage

``` r
Setup_Sim_Fishing(
  sim_list,
  ln_sigmaC = array(log(0.02), dim = c(sim_list$n_regions, sim_list$n_yrs,
    sim_list$n_seas, sim_list$n_fish_fleets)),
  ln_sigmaC_pop = array(log(0.02), dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets)),
  ln_sigmaCAA = array(log(0.2), dim = c(sim_list$n_obs_ages, sim_list$n_sexes,
    sim_list$n_fish_fleets)),
  ln_sigmaDAA = array(log(0.2), dim = c(sim_list$n_obs_ages, sim_list$n_sexes,
    sim_list$n_fish_fleets)),
  UseCatchAA = array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas,
    sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_fish_fleets)),
  UseDiscardAA = array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas,
    sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_fish_fleets)),
  ObsCatchAA_SE = NULL,
  ObsDiscardAA_SE = NULL,
  CatchAA_Type = "spltRaggS",
  DiscardAA_Type = "spltRaggS",
  CatchAA_LikeType = "lognormal",
  DiscardAA_LikeType = "lognormal",
  CatchAA_sigma_form = "none",
  DiscardAA_sigma_form = "none",
  use_catch_aa = rep(0, sim_list$n_fish_fleets),
  use_discard_aa = rep(0, sim_list$n_fish_fleets),
  AgeObsCorr_catch = "iid",
  AgeObsCorr_discard = "iid",
  trans_rho_catch = NULL,
  trans_rho_catch_year = NULL,
  trans_rho_catch_us = NULL,
  trans_rho_discard = NULL,
  trans_rho_discard_year = NULL,
  trans_rho_discard_us = NULL,
  CatchAA_seas_Type = 0,
  DiscardAA_seas_Type = 0,
  UseCatchAA_pop = NULL,
  UseDiscardAA_pop = NULL,
  ln_sigmaCAA_pop = NULL,
  ln_sigmaDAA_pop = NULL,
  ObsCatchAA_pop_SE = NULL,
  ObsDiscardAA_pop_SE = NULL,
  CatchAA_pop_Type = "spltRaggS",
  DiscardAA_pop_Type = "spltRaggS",
  CatchAA_pop_LikeType = "lognormal",
  DiscardAA_pop_LikeType = "lognormal",
  CatchAA_pop_sigma_form = "none",
  DiscardAA_pop_sigma_form = "none",
  CatchAA_pop_seas_Type = 0,
  DiscardAA_pop_seas_Type = 0,
  AgeObsCorr_catch_pop = "iid",
  AgeObsCorr_discard_pop = "iid",
  trans_rho_catch_pop = NULL,
  trans_rho_catch_pop_year = NULL,
  trans_rho_catch_pop_us = NULL,
  trans_rho_discard_pop = NULL,
  trans_rho_discard_pop_year = NULL,
  trans_rho_discard_pop_us = NULL,
  catch_units = array(1, dim = c(sim_list$n_fish_fleets)),
  init_F_val = array(0, dim = c(sim_list$n_regions, sim_list$n_seas,
    sim_list$n_fish_fleets)),
  Fmort_input = array(0.1, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas,
    sim_list$n_fish_fleets, sim_list$n_sims)),
  fish_sel_input,
  fish_q_input = array(1, dim = c(sim_list$n_regions, sim_list$n_yrs,
    sim_list$n_fish_fleets, sim_list$n_sims)),
  ObsFishIdx_SE = array(0.2, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas,
    sim_list$n_fish_fleets)),
  ObsFishIdx_pop_SE = array(0.2, dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets)),
  fish_idx_type = array(1, dim = c(sim_list$n_regions, sim_list$n_fish_fleets)),
  fish_idx_ages = NULL,
  FishIdx_LikeType = rep(0, sim_list$n_fish_fleets),
  sigmaFishIdx_form = "fix",
  ln_sigmaFishIdx = NULL,
  sigmaFishIdx_pop_form = "fix",
  ln_sigmaFishIdx_pop = NULL,
  Catch_seas_Type = NULL,
  Catch_pop_seas_Type = NULL,
  FishIdx_seas_Type = NULL,
  FishIdx_pop_seas_Type = NULL,
  FishAgeComps_seas_Type = NULL,
  Discard_seas_Type = NULL,
  Discard_pop_seas_Type = NULL,
  FishLenComps_seas_Type = NULL,
  FishAgeComps_pop_seas_Type = NULL,
  FishLenComps_pop_seas_Type = NULL,
  FishAgeComps_discard_seas_Type = NULL,
  FishLenComps_discard_seas_Type = NULL,
  FishAgeComps_discard_pop_seas_Type = NULL,
  FishLenComps_discard_pop_seas_Type = NULL,
  seas_agg_slot = NULL,
  FishIdx_Cov = NULL,
  UseFishIdx = NULL,
  FishIdx_CV = NULL,
  FishIdx_Corr = NULL,
  comp_fish_caal_like = rep(999, sim_list$n_fish_fleets),
  ISS_Fish_caal = NULL,
  ln_Fish_caal_theta = NULL,
  ln_Fish_caal_theta_agg = NULL,
  Fish_caal_Type = array(999, dim = c(sim_list$n_yrs, sim_list$n_fish_fleets)),
  comp_fishage_like = rep(0, sim_list$n_fish_fleets),
  ISS_FishAgeComps = array(100, dim = c(sim_list$n_regions, sim_list$n_yrs,
    sim_list$n_seas, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims)),
  ln_FishAge_theta = array(log(1), dim = c(sim_list$n_regions, sim_list$n_sexes,
    sim_list$n_fish_fleets)),
  ln_FishAge_theta_agg = rep(log(1), sim_list$n_fish_fleets),
  FishAge_corr_pars_agg = rep(0.01, sim_list$n_fish_fleets),
  FishAge_corr_pars = array(0.01, dim = c(sim_list$n_regions, sim_list$n_sexes,
    sim_list$n_fish_fleets, 2)),
  FishAgeComps_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_fish_fleets)),
  comp_fishlen_like = rep(0, sim_list$n_fish_fleets),
  ISS_FishLenComps = array(100, dim = c(sim_list$n_regions, sim_list$n_yrs,
    sim_list$n_seas, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims)),
  ln_FishLen_theta = array(log(1), dim = c(sim_list$n_regions, sim_list$n_sexes,
    sim_list$n_fish_fleets)),
  ln_FishLen_theta_agg = rep(log(1), sim_list$n_fish_fleets),
  FishLen_corr_pars_agg = rep(0.01, sim_list$n_fish_fleets),
  FishLen_corr_pars = array(0.01, dim = c(sim_list$n_regions, sim_list$n_sexes,
    sim_list$n_fish_fleets, 2)),
  FishLenComps_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_fish_fleets)),
  comp_fishage_pop_like = rep(0, sim_list$n_fish_fleets),
  ISS_FishAgeComps_pop = array(100, dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_yrs, sim_list$n_seas, sim_list$n_sexes, sim_list$n_fish_fleets,
    sim_list$n_sims)),
  ln_FishAge_pop_theta = array(log(1), dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_sexes, sim_list$n_fish_fleets)),
  ln_FishAge_pop_theta_agg = array(log(1), dim = c(sim_list$n_pop,
    sim_list$n_fish_fleets)),
  FishAge_pop_corr_pars = array(0.01, dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_sexes, sim_list$n_fish_fleets, 2)),
  FishAge_pop_corr_pars_agg = array(0.01, dim = c(sim_list$n_pop,
    sim_list$n_fish_fleets)),
  FishAgeComps_pop_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_fish_fleets)),
  comp_fishlen_pop_like = rep(0, sim_list$n_fish_fleets),
  ISS_FishLenComps_pop = array(100, dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_yrs, sim_list$n_seas, sim_list$n_sexes, sim_list$n_fish_fleets,
    sim_list$n_sims)),
  ln_FishLen_pop_theta = array(log(1), dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_sexes, sim_list$n_fish_fleets)),
  ln_FishLen_pop_theta_agg = array(log(1), dim = c(sim_list$n_pop,
    sim_list$n_fish_fleets)),
  FishLen_pop_corr_pars = array(0.01, dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_sexes, sim_list$n_fish_fleets, 2)),
  FishLen_pop_corr_pars_agg = array(0.01, dim = c(sim_list$n_pop,
    sim_list$n_fish_fleets)),
  FishLenComps_pop_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_fish_fleets)),
  FishLenComps_sel = rep("age", sim_list$n_fish_fleets),
  fish_sel_l_input = NULL,
  ret_sel_l_input = NULL,
  ret_sel_input = array(1, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs,
    sim_list$n_seas, sim_list$n_ages, sim_list$n_sexes, sim_list$n_fish_fleets,
    sim_list$n_sims)),
  dmr_input = array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas,
    sim_list$n_fish_fleets, sim_list$n_sims)),
  discard_units = array(3, dim = c(sim_list$n_fish_fleets)),
  ln_sigmaD = array(log(0.02), dim = c(sim_list$n_regions, sim_list$n_yrs,
    sim_list$n_seas, sim_list$n_fish_fleets)),
  ln_sigmaD_pop = array(log(0.02), dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets)),
  comp_fishage_discard_like = rep(0, sim_list$n_fish_fleets),
  ISS_FishAgeComps_discard = array(100, dim = c(sim_list$n_regions, sim_list$n_yrs,
    sim_list$n_seas, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims)),
  ln_FishAge_discard_theta = array(log(1), dim = c(sim_list$n_regions, sim_list$n_sexes,
    sim_list$n_fish_fleets)),
  ln_FishAge_discard_theta_agg = rep(log(1), sim_list$n_fish_fleets),
  FishAge_discard_corr_pars = array(0.01, dim = c(sim_list$n_regions, sim_list$n_sexes,
    sim_list$n_fish_fleets, 2)),
  FishAge_discard_corr_pars_agg = rep(0.01, sim_list$n_fish_fleets),
  FishAgeComps_discard_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_fish_fleets)),
  comp_fishlen_discard_like = rep(0, sim_list$n_fish_fleets),
  ISS_FishLenComps_discard = array(100, dim = c(sim_list$n_regions, sim_list$n_yrs,
    sim_list$n_seas, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims)),
  ln_FishLen_discard_theta = array(log(1), dim = c(sim_list$n_regions, sim_list$n_sexes,
    sim_list$n_fish_fleets)),
  ln_FishLen_discard_theta_agg = rep(log(1), sim_list$n_fish_fleets),
  FishLen_discard_corr_pars = array(0.01, dim = c(sim_list$n_regions, sim_list$n_sexes,
    sim_list$n_fish_fleets, 2)),
  FishLen_discard_corr_pars_agg = rep(0.01, sim_list$n_fish_fleets),
  FishLenComps_discard_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_fish_fleets)),
  comp_fishage_discard_pop_like = rep(0, sim_list$n_fish_fleets),
  ISS_FishAgeComps_discard_pop = array(100, dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_yrs, sim_list$n_seas, sim_list$n_sexes, sim_list$n_fish_fleets,
    sim_list$n_sims)),
  ln_FishAge_discard_pop_theta = array(log(1), dim = c(sim_list$n_pop,
    sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets)),
  ln_FishAge_discard_pop_theta_agg = array(log(1), dim = c(sim_list$n_pop,
    sim_list$n_fish_fleets)),
  FishAge_discard_pop_corr_pars = array(0.01, dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_sexes, sim_list$n_fish_fleets, 2)),
  FishAge_discard_pop_corr_pars_agg = array(0.01, dim = c(sim_list$n_pop,
    sim_list$n_fish_fleets)),
  FishAgeComps_discard_pop_Type = array(2, dim = c(sim_list$n_yrs,
    sim_list$n_fish_fleets)),
  comp_fishlen_discard_pop_like = rep(0, sim_list$n_fish_fleets),
  ISS_FishLenComps_discard_pop = array(100, dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_yrs, sim_list$n_seas, sim_list$n_sexes, sim_list$n_fish_fleets,
    sim_list$n_sims)),
  ln_FishLen_discard_pop_theta = array(log(1), dim = c(sim_list$n_pop,
    sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets)),
  ln_FishLen_discard_pop_theta_agg = array(log(1), dim = c(sim_list$n_pop,
    sim_list$n_fish_fleets)),
  FishLen_discard_pop_corr_pars = array(0.01, dim = c(sim_list$n_pop, sim_list$n_regions,
    sim_list$n_sexes, sim_list$n_fish_fleets, 2)),
  FishLen_discard_pop_corr_pars_agg = array(0.01, dim = c(sim_list$n_pop,
    sim_list$n_fish_fleets)),
  FishLenComps_discard_pop_Type = array(2, dim = c(sim_list$n_yrs,
    sim_list$n_fish_fleets))
)
```

## Arguments

- sim_list:

  Simulation list from
  [`Setup_Sim_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md).

- ln_sigmaC:

  Observation error for catch, log scale
  `[n_regions x n_yrs x n_seas x n_fish_fleets]` (default =
  `log(0.02)`).

- ln_sigmaC_pop:

  Observation error for population-specific catch, log scale
  `[n_pop x n_regions x n_yrs x n_seas x n_fish_fleets]` (default =
  `log(0.02)`).

- ln_sigmaCAA:

  Observation error for catch at age, log scale
  `[n_obs_ages x n_sexes x n_fish_fleets]` (default = `log(0.2)`). The
  sex dimension is required.

- ln_sigmaDAA:

  Observation error for discards at age, log scale
  `[n_obs_ages x n_sexes x n_fish_fleets]` (default = `log(0.2)`).

- UseCatchAA:

  Indicator for whether catch at age is simulated (`1`) or not (`0`)
  `[n_regions x n_yrs x n_seas x n_obs_ages x n_sexes x n_fish_fleets]`
  (default = `0`). Catch at age is read through `AgeingError_fish_input`
  onto the observed ages, as in the estimation model. A data source
  summed over sexes has its flag in the first sex.

- UseDiscardAA:

  Indicator for whether discards at age are simulated, dimensioned as
  `UseCatchAA` (default = `0`).

- ObsCatchAA_SE:

  Reported standard errors for catch at age, dimensioned as `UseCatchAA`
  (default = `NULL`, zeros). Only read when `CatchAA_sigma_form` uses
  the data.

- ObsDiscardAA_SE:

  Reported standard errors for discards at age, dimensioned as
  `UseDiscardAA` (default = `NULL`, zeros).

- CatchAA_Type:

  Which dimensions catch at age is reported by (default =
  `"spltRaggS"`). One value for all fleets, one per fleet, or year and
  fleet specifications such as `"spltRaggS_Year_1-20_Fleet_1"`. Options:

  - `"agg"` (`0`): Summed over regions and sexes

  - `"spltRaggS"` (`1`): Split by region, summed over sexes

  - `"aggRspltS"` (`2`): Summed over regions, split by sex

  - `"spltRspltS"` (`3`): Split by region and sex

  A summed dimension is stored in its first region or sex.

- DiscardAA_Type:

  Which dimensions discards at age are reported by, with the options of
  `CatchAA_Type` (default = `"spltRaggS"`).

- CatchAA_LikeType:

  Error distribution for catch at age, one value for all fleets or one
  per fleet (default = `"lognormal"`). Options:

  - `"lognormal"` (`0`): Lognormal

  - `"normal"` (`1`): Normal

- DiscardAA_LikeType:

  Error distribution for discards at age, with the options of
  `CatchAA_LikeType` (default = `"lognormal"`).

- CatchAA_sigma_form:

  Where the observation error for catch at age comes from (default =
  `"none"`). Options:

  - `"none"` (`0`): `ln_sigmaCAA` alone

  - `"data"` (`1`): `ObsCatchAA_SE` alone

  - `"est_additive"` (`2`): The sum of both

  - `"est_quadrature"` (`3`): Both, added in quadrature

- DiscardAA_sigma_form:

  Where the observation error for discards at age comes from, with the
  options of `CatchAA_sigma_form` (default = `"none"`).

- use_catch_aa:

  Indicator for whether each fleet's catch at age is simulated
  `[n_fish_fleets]` (default = `0`).

- use_discard_aa:

  Indicator for whether each fleet's discards at age are simulated
  `[n_fish_fleets]` (default = `0`).

- AgeObsCorr_catch:

  Correlation of the catch at age residuals, one value for all fleets or
  one per fleet, as in
  [`Setup_Mod_Catch_and_F`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md)
  (default = `"iid"`). Options:

  - `"iid"` (`0`): Independent across ages

  - `"1dar1"` (`1`): AR1 across ages

  - `"us"` (`2`): Unstructured across ages

  - `"2dar1"` (`3`): AR1 across ages and observed years

  For a correlated fleet, the residuals for every year and age are drawn
  together before the first year.

- AgeObsCorr_discard:

  Correlation of the discards at age residuals, with the options of
  `AgeObsCorr_catch` (default = `"iid"`).

- trans_rho_catch:

  Correlation across ages for catch at age, unconstrained
  `[n_regions x n_sexes x n_fish_fleets]` (default = `NULL`, zero).

- trans_rho_catch_year:

  Correlation across years for catch at age, unconstrained
  `[n_regions x n_sexes x n_fish_fleets]` (default = `NULL`, zero).

- trans_rho_catch_us:

  Unstructured correlation parameters for catch at age, one per pair of
  observed ages, unconstrained
  `[n_pairs x n_regions x n_sexes x n_fish_fleets]` (default = `NULL`,
  zero).

- trans_rho_discard:

  Correlation across ages for discards at age, as `trans_rho_catch`
  (default = `NULL`, zero).

- trans_rho_discard_year:

  Correlation across years for discards at age, as
  `trans_rho_catch_year` (default = `NULL`, zero).

- trans_rho_discard_us:

  Unstructured correlation parameters for discards at age, as
  `trans_rho_catch_us` (default = `NULL`, zero).

- CatchAA_seas_Type:

  Whether catch at age is drawn each season or once a year, one value
  for all fleets or one per fleet (default = `0`). Options:

  - `"spltSeas"` (`0`): Drawn each season

  - `"aggSeas"` (`1`): Drawn once a year from all seasons summed, into
    the season its `UseCatchAA` flags name

- DiscardAA_seas_Type:

  Whether discards at age are drawn each season or once a year, with the
  options of `CatchAA_seas_Type` (default = `0`).

- UseCatchAA_pop:

  Indicator for whether population-specific catch at age is simulated
  `[n_pop x n_regions x n_yrs x n_seas x n_obs_ages x n_sexes x n_fish_fleets]`
  (default = `NULL`, none).

- UseDiscardAA_pop:

  Indicator for whether population-specific discards at age are
  simulated, dimensioned as `UseCatchAA_pop` (default = `NULL`, none).

- ln_sigmaCAA_pop:

  Observation error for population-specific catch at age, log scale
  `[n_pop x n_obs_ages x n_sexes x n_fish_fleets]` (default = `NULL`,
  `log(0.2)`).

- ln_sigmaDAA_pop:

  Observation error for population-specific discards at age, log scale
  `[n_pop x n_obs_ages x n_sexes x n_fish_fleets]` (default = `NULL`,
  `log(0.2)`).

- ObsCatchAA_pop_SE:

  Reported standard errors for population-specific catch at age,
  dimensioned as `UseCatchAA_pop` (default = `NULL`, zeros).

- ObsDiscardAA_pop_SE:

  Reported standard errors for population-specific discards at age,
  dimensioned as `UseDiscardAA_pop` (default = `NULL`, zeros).

- CatchAA_pop_Type:

  Which dimensions population-specific catch at age is reported by, with
  the options of `CatchAA_Type` (default = `"spltRaggS"`).

- DiscardAA_pop_Type:

  Which dimensions population-specific discards at age are reported by,
  with the options of `CatchAA_Type` (default = `"spltRaggS"`).

- CatchAA_pop_LikeType:

  Error distribution for population-specific catch at age, with the
  options of `CatchAA_LikeType` (default = `"lognormal"`).

- DiscardAA_pop_LikeType:

  Error distribution for population-specific discards at age, with the
  options of `CatchAA_LikeType` (default = `"lognormal"`).

- CatchAA_pop_sigma_form:

  Where the observation error for population-specific catch at age comes
  from, with the options of `CatchAA_sigma_form` (default = `"none"`).

- DiscardAA_pop_sigma_form:

  Where the observation error for population-specific discards at age
  comes from, with the options of `CatchAA_sigma_form` (default =
  `"none"`).

- CatchAA_pop_seas_Type:

  Whether population-specific catch at age is drawn each season or once
  a year, with the options of `CatchAA_seas_Type` (default = `0`).

- DiscardAA_pop_seas_Type:

  Whether population-specific discards at age are drawn each season or
  once a year, with the options of `CatchAA_seas_Type` (default = `0`).

- AgeObsCorr_catch_pop:

  Correlation of the population-specific catch at age residuals, with
  the options of `AgeObsCorr_catch` (default = `"iid"`).

- AgeObsCorr_discard_pop:

  Correlation of the population-specific discards at age residuals, with
  the options of `AgeObsCorr_catch` (default = `"iid"`).

- trans_rho_catch_pop:

  Correlation across ages for population-specific catch at age,
  unconstrained `[n_pop x n_regions x n_sexes x n_fish_fleets]` (default
  = `NULL`, zero).

- trans_rho_catch_pop_year:

  Correlation across years for population-specific catch at age,
  unconstrained `[n_pop x n_regions x n_sexes x n_fish_fleets]` (default
  = `NULL`, zero).

- trans_rho_catch_pop_us:

  Unstructured correlation parameters for population-specific catch at
  age, unconstrained
  `[n_pairs x n_pop x n_regions x n_sexes x n_fish_fleets]` (default =
  `NULL`, zero).

- trans_rho_discard_pop:

  Correlation across ages for population-specific discards at age, as
  `trans_rho_catch_pop` (default = `NULL`, zero).

- trans_rho_discard_pop_year:

  Correlation across years for population-specific discards at age, as
  `trans_rho_catch_pop_year` (default = `NULL`, zero).

- trans_rho_discard_pop_us:

  Unstructured correlation parameters for population-specific discards
  at age, as `trans_rho_catch_pop_us` (default = `NULL`, zero).

- catch_units:

  Catch units for each fleet `[n_fish_fleets]` (default = `1`). Options:

  - `"abd"` (`0`): Abundance

  - `"biom"` (`1`): Biomass

- init_F_val:

  Initial fishing mortality used to set up the initial age structure
  `[n_regions x n_seas x n_fish_fleets]` (default = `0`).

- Fmort_input:

  Fishing mortality
  `[n_regions x n_yrs x n_seas x n_fish_fleets x n_sims]` (default =
  `0.1`).

- fish_sel_input:

  Fishery selectivity at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets x n_sims]`
  (required).

- fish_q_input:

  Fishery catchability `[n_regions x n_yrs x n_fish_fleets x n_sims]`
  (default = `1`).

- ObsFishIdx_SE:

  Observation error for the fishery index
  `[n_regions x n_yrs x n_seas x n_fish_fleets]` (default = `0.2`).

- ObsFishIdx_pop_SE:

  Observation error for the population-specific fishery index
  `[n_pop x n_regions x n_yrs x n_seas x n_fish_fleets]` (default =
  `0.2`).

- fish_idx_type:

  Fishery index type `[n_regions x n_fish_fleets]` (default = `1`).
  Options:

  - `"abd"` (`0`): Abundance index

  - `"biom"` (`1`): Biomass index

  - `"none"` (`999`): No index

- fish_idx_ages:

  Ages counted in each fleet's index, a 0/1 array
  `[n_ages x n_fish_fleets]`, as `fish_idx_ages` in the estimation model
  (default = `NULL`, all ages).

- FishIdx_LikeType:

  Error distribution for each fleet's index `[n_fish_fleets]` (default =
  `0`). Options:

  - `"lognormal"` (`0`): Lognormal

  - `"normal"` (`1`): Normal

  - `"mvn"` (`2`): Multivariate normal, drawn from `FishIdx_Cov` instead
    of `ObsFishIdx_SE` (see
    [`cov_to_factor`](https://chengmatt.github.io/SPoRC/dev/reference/cov_to_factor.md))

  The population-specific index of an `"mvn"` fleet stays lognormal.

- sigmaFishIdx_form:

  How the fishery index sd combines `ObsFishIdx_SE` with an estimated
  part, as `sigmaFishIdx_spec` in
  [`Setup_Mod_FishIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md)
  (default = `"fix"`). Options:

  - `"fix"` (`0`): `ObsFishIdx_SE` alone

  - `"est_additive"` (`1`): `SE + sigma`

  - `"est_quadrature"` (`2`): `sqrt(SE^2 + sigma^2)`

  - `"est_replace"` (`3`): `sigma` alone

  `ObsFishIdx_SE` keeps the reported errors, so a refit estimates the
  same part.

- ln_sigmaFishIdx:

  Estimated part of the fishery index sd, log scale `[n_fish_fleets]`
  (default = `NULL`). Required when `sigmaFishIdx_form` is not `"fix"`.

- sigmaFishIdx_pop_form:

  How the population-specific fishery index sd is formed, with the
  options of `sigmaFishIdx_form` (default = `"fix"`).

- ln_sigmaFishIdx_pop:

  Estimated part of the population-specific fishery index sd, log scale
  `[n_fish_fleets]` (default = `NULL`).

- Catch_seas_Type:

  Whether catch is drawn each season or once a year, one value for all
  fleets or one per fleet (default = `NULL`, `"spltSeas"`). Options:

  - `"spltSeas"` (`0`): Drawn each season

  - `"aggSeas"` (`1`): Drawn once a year as the season total, into the
    season named in `seas_agg_slot`

  Under `"aggSeas"`, the other seasons are left at zero and the
  observation error is applied once to the total. An estimation model
  fit to these data should flag the same season in its `Use` array and
  set the matching argument in
  [`Setup_Mod_Catch_and_F`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md)
  or
  [`Setup_Mod_FishIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md).

- Catch_pop_seas_Type:

  Whether population-specific catch is drawn each season or once a year,
  with the options of `Catch_seas_Type` (default = `NULL`).

- FishIdx_seas_Type:

  Whether the fishery index is drawn each season or once a year, with
  the options of `Catch_seas_Type` (default = `NULL`). Cannot be
  `"aggSeas"` for an `"mvn"` fleet.

- FishIdx_pop_seas_Type:

  Whether the population-specific fishery index is drawn each season or
  once a year, with the options of `Catch_seas_Type` (default = `NULL`).

- FishAgeComps_seas_Type:

  Whether fishery age compositions are drawn each season or once a year,
  with the options of `Catch_seas_Type` (default = `NULL`). A year total
  is drawn from the numbers summed over the year.

- Discard_seas_Type:

  Whether discards are drawn each season or once a year, with the
  options of `Catch_seas_Type` (default = `NULL`). A discard fraction is
  then the year's discards over the year's catch.

- Discard_pop_seas_Type:

  Whether population-specific discards are drawn each season or once a
  year, with the options of `Catch_seas_Type` (default = `NULL`).

- FishLenComps_seas_Type:

  Whether fishery length compositions are drawn each season or once a
  year, with the options of `Catch_seas_Type` (default = `NULL`).

- FishAgeComps_pop_seas_Type:

  Whether population-specific fishery age compositions are drawn each
  season or once a year, with the options of `Catch_seas_Type` (default
  = `NULL`).

- FishLenComps_pop_seas_Type:

  Whether population-specific fishery length compositions are drawn each
  season or once a year, with the options of `Catch_seas_Type` (default
  = `NULL`).

- FishAgeComps_discard_seas_Type:

  Whether discard age compositions are drawn each season or once a year,
  with the options of `Catch_seas_Type` (default = `NULL`).

- FishLenComps_discard_seas_Type:

  Whether discard length compositions are drawn each season or once a
  year, with the options of `Catch_seas_Type` (default = `NULL`).

- FishAgeComps_discard_pop_seas_Type:

  Whether population-specific discard age compositions are drawn each
  season or once a year, with the options of `Catch_seas_Type` (default
  = `NULL`).

- FishLenComps_discard_pop_seas_Type:

  Whether population-specific discard length compositions are drawn each
  season or once a year, with the options of `Catch_seas_Type` (default
  = `NULL`).

- seas_agg_slot:

  Named list, by data source (`"Catch"`, `"FishIdx_pop"`,
  `"FishAgeComps_discard"`, and so on), of the season each fleet's year
  total is written into, each an integer matrix
  `[n_yrs x n_fish_fleets]` (default = `NULL`, season 1).
  [`simulation_self_test`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md)
  and
  [`condition_closed_loop_simulations`](https://chengmatt.github.io/SPoRC/dev/reference/condition_closed_loop_simulations.md)
  fill this from the estimation model's `Use` arrays.

- FishIdx_Cov:

  List with one fixed covariance matrix per fleet, over that fleet's
  fitted index observations in the order they appear in `UseFishIdx`
  (default = `NULL`). Required for `"mvn"` fleets.

- UseFishIdx:

  Indicator array from the estimation model
  `[n_regions x n_yrs x n_seas x n_fish_fleets]`, used to place each
  simulated observation in `FishIdx_Cov` (default = `NULL`). Required
  for `"mvn"` fleets. The year dimension may be shorter than `n_yrs`, in
  which case later years use the mean scale and loading from
  [`cov_to_factor`](https://chengmatt.github.io/SPoRC/dev/reference/cov_to_factor.md).

- FishIdx_CV:

  Coefficient of variation of each `"mvn"` fleet's index
  `[n_fish_fleets]`, `NA` for other fleets (default = `NULL`). If
  supplied, the index sd is `FishIdx_CV` times the true index, so it
  follows the population. Years in `FishIdx_Cov` keep their own sd, and
  `FishIdx_Cov` can be left out to use the coefficient of variation in
  every year.

- FishIdx_Corr:

  Correlation between any two index observations of each `"mvn"` fleet
  `[n_fish_fleets]`, from 0 to less than 1 (default = `NULL`). Required
  with `FishIdx_CV`, and used in every year in place of the correlations
  in `FishIdx_Cov`.

- comp_fish_caal_like:

  Conditional age-at-length likelihood for each fleet `[n_fish_fleets]`
  (default = `999`). Options:

  - `"Multinomial"` (`0`): Multinomial

  - `"Dirichlet-Multinomial"` (`1`): Dirichlet-multinomial

  - `"none"` (`999`): Not simulated

- ISS_Fish_caal:

  Number of fish aged in each length bin
  `[n_regions x n_yrs x n_seas x n_caal_lens x n_sexes x n_fish_fleets x n_sims]`
  (default = `NULL`, no conditional age-at-length). Conditional
  age-at-length is simulated when this is supplied and
  `comp_fish_caal_like` is not `"none"`. A bin whose sample size rounds
  to zero is skipped. Requires `n_lens`.

- ln_Fish_caal_theta:

  Overdispersion for the Dirichlet-multinomial, log scale
  `[n_regions x n_sexes x n_fish_fleets]` (default = `NULL`, `log(1)`).
  Read at `[r, s, f]` when sexes are split and at `[r, 1, f]` when
  joint.

- ln_Fish_caal_theta_agg:

  Overdispersion for aggregated conditional age-at-length, log scale
  `[n_fish_fleets]` (default = `NULL`, `log(1)`).

- Fish_caal_Type:

  Conditional age-at-length structure `[n_yrs x n_fish_fleets]` (default
  = `999`). Options:

  - `"agg"` (`0`): Pooled across regions and sexes

  - `"spltRspltS"` (`1`): Split by region and sex, each sex in a length
    bin drawn as its own sample

  - `"spltRjntS"` (`2`): Split by region, one sample across ages and
    sexes

  - `"none"` (`999`): Not simulated

- comp_fishage_like:

  Fishery age composition likelihood for each fleet `[n_fish_fleets]`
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

- ISS_FishAgeComps:

  Input sample size for fishery age compositions
  `[n_regions x n_yrs x n_seas x n_sexes x n_fish_fleets x n_sims]`
  (default = `100`).

- ln_FishAge_theta:

  Overdispersion (Dirichlet-multinomial) or sd (logistic-normal) for
  fishery age compositions, log scale
  `[n_regions x n_sexes x n_fish_fleets]` (default = `log(1)`).

- ln_FishAge_theta_agg:

  Overdispersion or sd for aggregated fishery age compositions, log
  scale `[n_fish_fleets]` (default = `log(1)`).

- FishAge_corr_pars_agg:

  Correlation across bins for aggregated fishery age compositions,
  unconstrained `[n_fish_fleets]` (default = `0.01`).

- FishAge_corr_pars:

  Correlation parameters for fishery age compositions, unconstrained
  `[n_regions x n_sexes x n_fish_fleets x 2]` (default = `0.01`). The
  first is the correlation across bins and the second the correlation
  across sexes.

- FishAgeComps_Type:

  Fishery age composition structure `[n_yrs x n_fish_fleets]` (default =
  `2`). Options:

  - `"agg"` (`0`): Aggregated across regions and sexes

  - `"spltRspltS"` (`1`): Split by region and sex

  - `"spltRjntS"` (`2`): Split by region, joint by sex

  - `"none"` (`999`): Not simulated

- comp_fishlen_like:

  Fishery length composition likelihood for each fleet, with the options
  of `comp_fishage_like` (default = `0`).

- ISS_FishLenComps:

  Input sample size for fishery length compositions
  `[n_regions x n_yrs x n_seas x n_sexes x n_fish_fleets x n_sims]`
  (default = `100`).

- ln_FishLen_theta:

  Overdispersion or sd for fishery length compositions, log scale
  `[n_regions x n_sexes x n_fish_fleets]` (default = `log(1)`).

- ln_FishLen_theta_agg:

  Overdispersion or sd for aggregated fishery length compositions, log
  scale `[n_fish_fleets]` (default = `log(1)`).

- FishLen_corr_pars_agg:

  Correlation across bins for aggregated fishery length compositions,
  unconstrained `[n_fish_fleets]` (default = `0.01`).

- FishLen_corr_pars:

  Correlation parameters for fishery length compositions, as
  `FishAge_corr_pars` `[n_regions x n_sexes x n_fish_fleets x 2]`
  (default = `0.01`).

- FishLenComps_Type:

  Fishery length composition structure, with the options of
  `FishAgeComps_Type` `[n_yrs x n_fish_fleets]` (default = `2`).

- comp_fishage_pop_like:

  Population-specific fishery age composition likelihood, with the
  options of `comp_fishage_like` (default = `0`).

- ISS_FishAgeComps_pop:

  Input sample size for population-specific fishery age compositions
  `[n_pop x n_regions x n_yrs x n_seas x n_sexes x n_fish_fleets x n_sims]`
  (default = `100`).

- ln_FishAge_pop_theta:

  Overdispersion or sd for population-specific fishery age compositions,
  log scale `[n_pop x n_regions x n_sexes x n_fish_fleets]` (default =
  `log(1)`).

- ln_FishAge_pop_theta_agg:

  Overdispersion or sd for aggregated population-specific fishery age
  compositions, log scale `[n_pop x n_fish_fleets]` (default =
  `log(1)`).

- FishAge_pop_corr_pars:

  Correlation parameters for population-specific fishery age
  compositions, unconstrained
  `[n_pop x n_regions x n_sexes x n_fish_fleets x 2]` (default =
  `0.01`).

- FishAge_pop_corr_pars_agg:

  Correlation across bins for aggregated population-specific fishery age
  compositions, unconstrained `[n_pop x n_fish_fleets]` (default =
  `0.01`).

- FishAgeComps_pop_Type:

  Population-specific fishery age composition structure, with the
  options of `FishAgeComps_Type` (default = `2`).

- comp_fishlen_pop_like:

  Population-specific fishery length composition likelihood, with the
  options of `comp_fishage_like` (default = `0`).

- ISS_FishLenComps_pop:

  Input sample size for population-specific fishery length compositions
  `[n_pop x n_regions x n_yrs x n_seas x n_sexes x n_fish_fleets x n_sims]`
  (default = `100`).

- ln_FishLen_pop_theta:

  Overdispersion or sd for population-specific fishery length
  compositions, log scale
  `[n_pop x n_regions x n_sexes x n_fish_fleets]` (default = `log(1)`).

- ln_FishLen_pop_theta_agg:

  Overdispersion or sd for aggregated population-specific fishery length
  compositions, log scale `[n_pop x n_fish_fleets]` (default =
  `log(1)`).

- FishLen_pop_corr_pars:

  Correlation parameters for population-specific fishery length
  compositions, unconstrained
  `[n_pop x n_regions x n_sexes x n_fish_fleets x 2]` (default =
  `0.01`).

- FishLen_pop_corr_pars_agg:

  Correlation across bins for aggregated population-specific fishery
  length compositions, unconstrained `[n_pop x n_fish_fleets]` (default
  = `0.01`).

- FishLenComps_pop_Type:

  Population-specific fishery length composition structure, with the
  options of `FishAgeComps_Type` (default = `2`).

- FishLenComps_sel:

  Whether fishery length compositions are selected at age or at length,
  as in
  [`Setup_Mod_FishIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md)
  `[n_fish_fleets]` (default = `"age"`). Options:

  - `"age"` (`0`): Selected at age

  - `"length"` (`1`): The fish available at each age are spread over
    length and selected with `fish_sel_l_input`

- fish_sel_l_input:

  Fishery selectivity at length
  `[n_regions x n_yrs x n_lens x n_sexes x n_fish_fleets x n_sims]`
  (default = `NULL`). Required when any `FishLenComps_sel = "length"`,
  and when
  [`Setup_Sim_Fleet_Devs`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fleet_Devs.md)
  redraws the selectivity or retention of a fishery that selects and
  retains at length.

- ret_sel_l_input:

  Retention at length, dimensioned as `fish_sel_l_input` (default =
  `NULL`, retention stays at age). Read under
  `FishLenComps_sel = "length"` and when either curve is redrawn, as
  above.

- ret_sel_input:

  Retention at age, the share retained of the fish the fleet selects at
  each age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets x n_sims]`
  (default = `1`).

- dmr_input:

  Discard mortality rate
  `[n_regions x n_yrs x n_seas x n_fish_fleets x n_sims]` (default =
  `0`).

- discard_units:

  Discard units for each fleet `[n_fish_fleets]` (default = `3`).
  Options:

  - `"abd"` (`0`): Abundance

  - `"biom"` (`1`): Biomass

  - `"abd_frac"` (`2`): Fraction of the catch in abundance

  - `"biom_frac"` (`3`): Fraction of the catch in biomass

- ln_sigmaD:

  Observation error for discards, log scale
  `[n_regions x n_yrs x n_seas x n_fish_fleets]` (default =
  `log(0.02)`).

- ln_sigmaD_pop:

  Observation error for population-specific discards, log scale
  `[n_pop x n_regions x n_yrs x n_seas x n_fish_fleets]` (default =
  `log(0.02)`).

- comp_fishage_discard_like:

  Discard age composition likelihood, with the options of
  `comp_fishage_like` (default = `0`).

- ISS_FishAgeComps_discard:

  Input sample size for discard age compositions
  `[n_regions x n_yrs x n_seas x n_sexes x n_fish_fleets x n_sims]`
  (default = `100`).

- ln_FishAge_discard_theta:

  Overdispersion or sd for discard age compositions, log scale
  `[n_regions x n_sexes x n_fish_fleets]` (default = `log(1)`).

- ln_FishAge_discard_theta_agg:

  Overdispersion or sd for aggregated discard age compositions, log
  scale `[n_fish_fleets]` (default = `log(1)`).

- FishAge_discard_corr_pars:

  Correlation parameters for discard age compositions, unconstrained
  `[n_regions x n_sexes x n_fish_fleets x 2]` (default = `0.01`).

- FishAge_discard_corr_pars_agg:

  Correlation across bins for aggregated discard age compositions,
  unconstrained `[n_fish_fleets]` (default = `0.01`).

- FishAgeComps_discard_Type:

  Discard age composition structure, with the options of
  `FishAgeComps_Type` (default = `2`).

- comp_fishlen_discard_like:

  Discard length composition likelihood, with the options of
  `comp_fishage_like` (default = `0`).

- ISS_FishLenComps_discard:

  Input sample size for discard length compositions
  `[n_regions x n_yrs x n_seas x n_sexes x n_fish_fleets x n_sims]`
  (default = `100`).

- ln_FishLen_discard_theta:

  Overdispersion or sd for discard length compositions, log scale
  `[n_regions x n_sexes x n_fish_fleets]` (default = `log(1)`).

- ln_FishLen_discard_theta_agg:

  Overdispersion or sd for aggregated discard length compositions, log
  scale `[n_fish_fleets]` (default = `log(1)`).

- FishLen_discard_corr_pars:

  Correlation parameters for discard length compositions, unconstrained
  `[n_regions x n_sexes x n_fish_fleets x 2]` (default = `0.01`).

- FishLen_discard_corr_pars_agg:

  Correlation across bins for aggregated discard length compositions,
  unconstrained `[n_fish_fleets]` (default = `0.01`).

- FishLenComps_discard_Type:

  Discard length composition structure, with the options of
  `FishAgeComps_Type` (default = `2`).

- comp_fishage_discard_pop_like:

  Population-specific discard age composition likelihood, with the
  options of `comp_fishage_like` (default = `0`).

- ISS_FishAgeComps_discard_pop:

  Input sample size for population-specific discard age compositions
  `[n_pop x n_regions x n_yrs x n_seas x n_sexes x n_fish_fleets x n_sims]`
  (default = `100`).

- ln_FishAge_discard_pop_theta:

  Overdispersion or sd for population-specific discard age compositions,
  log scale `[n_pop x n_regions x n_sexes x n_fish_fleets]` (default =
  `log(1)`).

- ln_FishAge_discard_pop_theta_agg:

  Overdispersion or sd for aggregated population-specific discard age
  compositions, log scale `[n_pop x n_fish_fleets]` (default =
  `log(1)`).

- FishAge_discard_pop_corr_pars:

  Correlation parameters for population-specific discard age
  compositions, unconstrained
  `[n_pop x n_regions x n_sexes x n_fish_fleets x 2]` (default =
  `0.01`).

- FishAge_discard_pop_corr_pars_agg:

  Correlation across bins for aggregated population-specific discard age
  compositions, unconstrained `[n_pop x n_fish_fleets]` (default =
  `0.01`).

- FishAgeComps_discard_pop_Type:

  Population-specific discard age composition structure, with the
  options of `FishAgeComps_Type` (default = `2`).

- comp_fishlen_discard_pop_like:

  Population-specific discard length composition likelihood, with the
  options of `comp_fishage_like` (default = `0`).

- ISS_FishLenComps_discard_pop:

  Input sample size for population-specific discard length compositions
  `[n_pop x n_regions x n_yrs x n_seas x n_sexes x n_fish_fleets x n_sims]`
  (default = `100`).

- ln_FishLen_discard_pop_theta:

  Overdispersion or sd for population-specific discard length
  compositions, log scale
  `[n_pop x n_regions x n_sexes x n_fish_fleets]` (default = `log(1)`).

- ln_FishLen_discard_pop_theta_agg:

  Overdispersion or sd for aggregated population-specific discard length
  compositions, log scale `[n_pop x n_fish_fleets]` (default =
  `log(1)`).

- FishLen_discard_pop_corr_pars:

  Correlation parameters for population-specific discard length
  compositions, unconstrained
  `[n_pop x n_regions x n_sexes x n_fish_fleets x 2]` (default =
  `0.01`).

- FishLen_discard_pop_corr_pars_agg:

  Correlation across bins for aggregated population-specific discard
  length compositions, unconstrained `[n_pop x n_fish_fleets]` (default
  = `0.01`).

- FishLenComps_discard_pop_Type:

  Population-specific discard length composition structure, with the
  options of `FishAgeComps_Type` (default = `2`).

## Value

Updated `sim_list` with the fishery inputs, character options converted
to integer codes.

## See also

Other Simulation Setup:
[`Setup_Sim_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Biologicals.md),
[`Setup_Sim_Containers()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Containers.md),
[`Setup_Sim_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md),
[`Setup_Sim_Fleet_Devs()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fleet_Devs.md),
[`Setup_Sim_NAA_state()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_NAA_state.md),
[`Setup_Sim_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md),
[`Setup_Sim_Survey()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Survey.md),
[`Setup_Sim_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Tagging.md),
[`Setup_sim_env()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
[`Simulate_Pop_Static()`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md),
[`run_annual_cycle()`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md),
[`simulation_data_to_SPoRC()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_data_to_SPoRC.md),
[`simulation_self_test()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md)
