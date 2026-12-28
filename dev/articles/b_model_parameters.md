# Description of Model Parameters

The following table describes all elements contained within
`input_list$pars`, which are generated using the `SPoRC::Setup_x`
functions. Note that when `n_sexes > 1`, the first dimension will always
be females and the second dimension will always be males.

Note that `label_dims(input_list$par, input_list$data)` can be used to
return a copy of `input_list$par`, where these dimensions are named and
labeled with calendar years and ages (see the model report vignette for
further details).

## Fishery Removals

| Parameter | Dimension | Description | Default |
|----|----|----|----|
| `ln_sigmaC` | `n_regions × n_years × n_seas × n_fish_fleets` | Log-scale standard deviation for aggregated (regional) catch likelihood | 0.01 |
| `ln_sigmaC_pop` | `n_pop × n_regions × n_years × n_seas × n_fish_fleets` | Log-scale standard deviation for population-specific catch likelihood. Only used when `UseCatch_pop[p,r,y,seas,f] == 1`. | 0.01 |
| `ln_sigmaF` | `n_regions × n_seas × n_fish_fleets` | Log-scale standard deviation for fishing mortality process error (used for all `Fdev_model` options: `"iid"`, `"rw"`, `"ar1"`) | 0 |
| `Fdev_rho` | `n_regions × n_seas × n_fish_fleets` | Unconstrained AR1 correlation parameter for fishing mortality deviations, transformed to `(-1, 1)` with `2 / (1 + exp(-2x)) - 1`. Only used when `Fdev_model = "ar1"`, and mapped off otherwise (regardless of `Fdev_rho_spec`) | 0 |
| `ln_F_mean` | `n_regions × n_seas × n_fish_fleets` | Log-scale mean fishing mortality rate | 0.1 |
| `init_F_par` | `n_regions × n_seas × n_fish_fleets` | Initial fishing mortality used to derive the equilibrium age structure. When `init_F_form = "prop"` (default), this is a logit-scale proportion of `exp(ln_F_mean)`, while when `init_F_form = "abs"`, this is the log of the initial fishing mortality. Only estimated when `init_F_spec = "est"` | Effectively zero (`qlogis(1e-10)` for `"prop"`, `log(1e-100)` for `"abs"`) |
| `ln_F_devs` | `n_regions × n_years × n_seas × n_fish_fleets` | Log-scale annual fishing mortality deviations (can be specified as random effects). The process error structure is specified with `Fdev_model` (`"iid"` (default), `"rw"`, or `"ar1"`), and years with catch do not need to be contiguous for `"rw"` and `"ar1"` (see [`vignette("c_model_equations")`](https://chengmatt.github.io/SPoRC/dev/articles/c_model_equations.md)) | 0 |
| `ln_sigmaD` | `n_regions × n_years × n_seas × n_fish_fleets` | Log-scale standard deviation for aggregated (regional) discard likelihood | 0.01 |
| `ln_sigmaD_pop` | `n_pop × n_regions × n_years × n_seas × n_fish_fleets` | Log-scale standard deviation for population-specific discard likelihood | 0.01 |
| `ln_sigma_dmr` | `n_regions × n_seas × n_fish_fleets` | Log-scale standard deviation for discard mortality rate process error | 0 |
| `logit_dmr_mean` | `n_regions × n_seas × n_fish_fleets` | Logit-scale mean discard mortality rate | 0 |
| `logit_dmr_devs` | `n_regions × n_years × n_seas × n_fish_fleets` | Logit-scale annual discard mortality rate deviations (can be specified as random effects). Fixed at zero by default, while `dmr_dev_spec = "est_all"` estimates a deviation for every region, year, season, and fleet with fishing, regardless of whether discard data are available (see [`vignette("t_model_options")`](https://chengmatt.github.io/SPoRC/dev/articles/t_model_options.md)) | 0 |

## Age-Disaggregated Observations

These parameters are only estimated when a fleet is fit to catch,
discards, or an index at age. Each is shared across ages and fleets
using an integer matrix, where equal values share a parameter and `NA`
excludes a parameter, such that a standard deviation can be estimated
for each age, age group, or fleet (see
[`vignette("t_model_options")`](https://chengmatt.github.io/SPoRC/dev/articles/t_model_options.md)).
The age dimension is the number of observed ages (`n_obs_ages`), which
are the columns of the ageing error matrix for that fleet, and is equal
to `n_ages` under the default identity matrix.

| Parameter | Dimension | Description | Default |
|----|----|----|----|
| `ln_sigmaCAA` | `n_obs_ages × n_sexes × n_fish_fleets` | Log-scale standard deviation for the catch-at-age likelihood, shared according to `sigmaCAA_key` | log(0.5) |
| `ln_sigmaCAA_pop` | `n_pop × n_obs_ages × n_sexes × n_fish_fleets` | Population-specific counterpart, shared according to `sigmaCAA_pop_key` | log(0.5) |
| `ln_sigmaDAA` | `n_obs_ages × n_sexes × n_fish_fleets` | Log-scale standard deviation for the discard-at-age likelihood, shared according to `sigmaDAA_key` | log(0.5) |
| `ln_sigmaDAA_pop` | `n_pop × n_obs_ages × n_sexes × n_fish_fleets` | Population-specific counterpart, shared according to `sigmaDAA_pop_key` | log(0.5) |
| `ln_sigmaSrvIdxAA` | `n_obs_ages × n_sexes × n_srv_fleets` | Log-scale standard deviation for the survey index-at-age likelihood, shared according to `sigmaSrvIdxAA_key` | log(0.5) |
| `ln_sigmaSrvIdxAA_pop` | `n_pop × n_obs_ages × n_sexes × n_srv_fleets` | Population-specific counterpart | log(0.5) |
| `trans_rho_catch` | `n_regions × n_sexes × n_fish_fleets` | Unconstrained AR(1) correlation across ages for catch-at-age, transformed to `(-1, 1)` with [`rho_trans()`](https://chengmatt.github.io/SPoRC/dev/reference/rho_trans.md). Shared according to `rho_catch_spec` (one per fleet by default), and mapped off unless `AgeObsCorr_catch` is `"1dar1"` or `"2dar1"` | 0 |
| `trans_rho_catch_year` | `n_regions × n_sexes × n_fish_fleets` | Correlation across years for catch-at-age, only used when `AgeObsCorr_catch = "2dar1"` | 0 |
| `trans_rho_catch_us` | `n_pairs × n_regions × n_sexes × n_fish_fleets` | Unconstrained parameters for the unstructured correlation across ages, where `n_pairs = n_obs_ages(n_obs_ages - 1)/2`. Only used when `AgeObsCorr_catch = "us"` | 0 |
| `trans_rho_discard`, `trans_rho_discard_year`, `trans_rho_discard_us` | as above | Same as above, for discards-at-age | 0 |
| `trans_rho_srv_idx`, `trans_rho_srv_idx_year`, `trans_rho_srv_idx_us` | `n_regions × n_sexes × n_srv_fleets` (and `n_pairs × …`) | Same as above, for the survey index-at-age | 0 |
| `trans_rho_catch_pop`, `trans_rho_discard_pop`, `trans_rho_srv_idx_pop` | as above with a leading `n_pop` | Population-specific counterparts (with their own `_year` and `_us` forms), which are estimated separately from the region-aggregated correlations | 0 |

## Fishery Selectivity

| Parameter | Dimension | Description | Default |
|----|----|----|----|
| `fish_fixed_sel_pars` | `n_regions × max_fish_pars × max_fishsel_blks × n_sexes × n_fish_fleets` | Log-scale selectivity curve parameters | 0 |
| `fishsel_pe_pars` | `n_regions × max(4, n_sel_pars) × n_sexes × n_fish_fleets` | Process error parameters for time-varying selectivity, which include sigma (iid and random walk), or partial correlations and the log variance (semi-parametric forms). See Fishery and Survey Selectivity in [`vignette("c_model_equations")`](https://chengmatt.github.io/SPoRC/dev/articles/c_model_equations.md). The second dimension is 4, unless the selectivity form requires more parameters (e.g., double normal, non-parametric) | 0 |
| `ln_fishsel_devs` | `n_regions × (n_years + n_proj_yrs_devs) × n_bins × n_sexes × n_fish_fleets` | Log-scale selectivity deviations w/ projection years (n_bins = n_ages or n_lens depending on selectivity type) (can be specified as random effects) | 0 |
| `ln_fishsel_bin_devs` | `n_regions × (n_years + n_proj_yrs_devs) × n_bins × n_sexes × n_fish_fleets` | Log-scale bin-override selectivity deviations (can be specified as random effects). Bins specified in `fish_sel_bin_dev_bins` use `exp(deviation)` as their selectivity, replacing the functional form for that bin, while all other deviations are fixed at zero and not used | 0 |
| `fishsel_bin_devs_pe_pars` | `n_regions × n_bins × n_sexes × n_fish_fleets` | Log-scale process error standard deviations for the bin-override deviations. Only estimated for bin-override bins where `cont_tv_fishsel_bin_devs` specifies an iid or random walk structure | 0 |
| `ln_fishsel_sex_scale` | `n_regions × n_blocks × n_sexes × n_fish_fleets` | Log-scale constant multiplied with the selectivity curve of each sex after the first (`fish_sel_sex_offset = "scale"` or `"par_scale"`). The first sex is the reference and is never estimated, and only blocks used by a fleet are estimated | 0 |
| `ret_fixed_sel_pars` | `n_regions × max_ret_pars × max_retsel_blks × n_sexes × n_fish_fleets` | Retention selectivity curve parameters | 0 |
| `retsel_pe_pars` | `n_regions × max(4, n_sel_pars) × n_sexes × n_fish_fleets` | Process error parameters for time-varying retention selectivity (see `fishsel_pe_pars` above) | 0 |
| `ln_retsel_devs` | `n_regions × (n_years + n_proj_yrs_devs) × n_bins × n_sexes × n_fish_fleets` | Log-scale retention selectivity deviations w/ projection years (can be specified as random effects) | 0 |
| `ln_retsel_bin_devs` | `n_regions × (n_years + n_proj_yrs_devs) × n_bins × n_sexes × n_fish_fleets` | Log-scale bin-override retention selectivity deviations (see `ln_fishsel_bin_devs` above) | 0 |
| `ln_retsel_sex_scale` | `n_regions × n_blocks × n_sexes × n_fish_fleets` | Log-scale constant multiplied with the retention selectivity curve of each sex after the first (see `ln_fishsel_sex_scale` above, `ret_sel_sex_offset`) | 0 |
| `retsel_bin_devs_pe_pars` | `n_regions × n_bins × n_sexes × n_fish_fleets` | Log-scale process error standard deviations for the retention bin-override deviations | 0 |

Note that `fish_fixed_sel_pars` are on the scale of the selectivity
functional form, which is the log scale for most forms, the logit scale
for the `"nonpar"` form and for asymptote parameters, and the log scale
for each bin under the `"nonparlog"` form (where selectivity in each
year is standardized to average one across the bins specified in
`fish_sel_norm_bins`, which defaults to all bins).

## Fishery Catchability

| Parameter | Dimension | Description | Default |
|----|----|----|----|
| `ln_fish_q` | `n_regions × max_fishq_blks × n_fish_fleets` | Log-scale fishery catchability coefficient | 0 |
| `ln_fish_q_devs` | `n_regions × n_years × n_fish_fleets` | Log-scale annual deviations from the mean fishery catchability, with the process error structure specified by `fish_q_model` | 0 |
| `ln_sigma_fish_q` | `n_regions × n_fish_fleets` | Log-scale standard deviation of the fishery catchability deviations | log(0.1) |
| `fish_q_rho` | `n_regions × n_fish_fleets` | Unconstrained AR1 correlation of the fishery catchability deviations, only used when `fish_q_model = "ar1"` | 0 |
| `ln_sigmaFishIdx` | `n_fish_fleets` | Log-scale estimated component of the region-aggregated fishery index standard deviation. This is added to the supplied standard errors (`sigmaFishIdx_spec = "est_additive"`), added in quadrature (`"est_quadrature"`), or replaces them (`"est_replace"`), and is not used when `sigmaFishIdx_spec = "fix"` (default) | log(0.01) |
| `ln_sigmaFishIdx_pop` | `n_fish_fleets` | Population-specific counterpart, specified with `sigmaFishIdx_pop_spec` | log(0.01) |

## Fishery Composition Likelihoods

Region-aggregated and population-specific composition likelihoods have
separate overdispersion and correlation parameters. The `_pop_` variants
mirror the structure of their region-aggregated counterparts with an
added leading `n_pop` dimension.

| Parameter | Dimension | Description | Default |
|----|----|----|----|
| `ln_FishAge_theta` | `n_regions × n_sexes × n_fish_fleets` | Log-scale overdispersion parameter for region-aggregated fishery age compositions | 0 |
| `ln_FishAge_theta_agg` | `n_fish_fleets` | Log-scale overdispersion for region- and sex-aggregated fishery age compositions | 0 |
| `FishAge_corr_pars` | `n_regions × n_sexes × n_fish_fleets × 2` | Correlation parameters for logistic-normal region-aggregated fishery age composition likelihood | 0.01 |
| `FishAge_corr_pars_agg` | `n_fish_fleets` | Correlation parameters for region- and sex-aggregated logistic-normal fishery age compositions | 0.01 |
| `ln_FishAge_pop_theta` | `n_pop × n_regions × n_sexes × n_fish_fleets` | Log-scale overdispersion parameter for population-specific fishery age compositions | 0 |
| `ln_FishAge_pop_theta_agg` | `n_pop × n_fish_fleets` | Log-scale overdispersion for population-specific sex-aggregated fishery age compositions | 0 |
| `FishAge_pop_corr_pars` | `n_pop × n_regions × n_sexes × n_fish_fleets × 2` | Correlation parameters for logistic-normal population-specific fishery age composition likelihood | 0.01 |
| `FishAge_pop_corr_pars_agg` | `n_pop × n_fish_fleets` | Correlation parameters for population-specific sex-aggregated logistic-normal fishery age compositions | 0.01 |
| `ln_FishLen_theta` | `n_regions × n_sexes × n_fish_fleets` | Log-scale overdispersion parameter for region-aggregated fishery length compositions | 0 |
| `ln_FishLen_theta_agg` | `n_fish_fleets` | Log-scale overdispersion for region- and sex-aggregated fishery length compositions | 0 |
| `FishLen_corr_pars` | `n_regions × n_sexes × n_fish_fleets × 2` | Correlation parameters for logistic-normal region-aggregated fishery length composition likelihood. The first parameter represents bin correlations, while the second represents sex correlations (if specified) | 0.01 |
| `FishLen_corr_pars_agg` | `n_fish_fleets` | Correlation parameters for region- and sex-aggregated logistic-normal fishery length compositions. The correlation represents bin correlations | 0.01 |
| `ln_FishLen_pop_theta` | `n_pop × n_regions × n_sexes × n_fish_fleets` | Log-scale overdispersion parameter for population-specific fishery length compositions | 0 |
| `ln_FishLen_pop_theta_agg` | `n_pop × n_fish_fleets` | Log-scale overdispersion for population-specific sex-aggregated fishery length compositions | 0 |
| `FishLen_pop_corr_pars` | `n_pop × n_regions × n_sexes × n_fish_fleets × 2` | Correlation parameters for logistic-normal population-specific fishery length composition likelihood. The first parameter represents bin correlations, while the second represents sex correlations (if specified) | 0.01 |
| `FishLen_pop_corr_pars_agg` | `n_pop × n_fish_fleets` | Correlation parameters for population-specific sex-aggregated logistic-normal fishery length compositions. The correlation represents bin correlations | 0.01 |
| `ln_FishAge_discard_theta` | `n_regions × n_sexes × n_fish_fleets` | Log-scale overdispersion parameter for region-aggregated discard age compositions | 0 |
| `ln_FishAge_discard_theta_agg` | `n_fish_fleets` | Log-scale overdispersion for region- and sex-aggregated discard age compositions | 0 |
| `FishAge_discard_corr_pars` | `n_regions × n_sexes × n_fish_fleets × 2` | Correlation parameters for logistic-normal region-aggregated discard age composition likelihood | 0.01 |
| `FishAge_discard_corr_pars_agg` | `n_fish_fleets` | Correlation parameters for region- and sex-aggregated logistic-normal discard age compositions | 0.01 |
| `ln_FishAge_discard_pop_theta` | `n_pop × n_regions × n_sexes × n_fish_fleets` | Log-scale overdispersion parameter for population-specific discard age compositions | 0 |
| `ln_FishAge_discard_pop_theta_agg` | `n_pop × n_fish_fleets` | Log-scale overdispersion for population-specific sex-aggregated discard age compositions | 0 |
| `FishAge_discard_pop_corr_pars` | `n_pop × n_regions × n_sexes × n_fish_fleets × 2` | Correlation parameters for logistic-normal population-specific discard age composition likelihood | 0.01 |
| `FishAge_discard_pop_corr_pars_agg` | `n_pop × n_fish_fleets` | Correlation parameters for population-specific sex-aggregated logistic-normal discard age compositions | 0.01 |
| `ln_FishLen_discard_theta` | `n_regions × n_sexes × n_fish_fleets` | Log-scale overdispersion parameter for region-aggregated discard length compositions | 0 |
| `ln_FishLen_discard_theta_agg` | `n_fish_fleets` | Log-scale overdispersion for region- and sex-aggregated discard length compositions | 0 |
| `FishLen_discard_corr_pars` | `n_regions × n_sexes × n_fish_fleets × 2` | Correlation parameters for logistic-normal region-aggregated discard length composition likelihood. The first parameter represents bin correlations, while the second represents sex correlations (if specified) | 0.01 |
| `FishLen_discard_corr_pars_agg` | `n_fish_fleets` | Correlation parameters for region- and sex-aggregated logistic-normal discard length compositions. The correlation represents bin correlations | 0.01 |
| `ln_FishLen_discard_pop_theta` | `n_pop × n_regions × n_sexes × n_fish_fleets` | Log-scale overdispersion parameter for population-specific discard length compositions | 0 |
| `ln_FishLen_discard_pop_theta_agg` | `n_pop × n_fish_fleets` | Log-scale overdispersion for population-specific sex-aggregated discard length compositions | 0 |
| `FishLen_discard_pop_corr_pars` | `n_pop × n_regions × n_sexes × n_fish_fleets × 2` | Correlation parameters for logistic-normal population-specific discard length composition likelihood. The first parameter represents bin correlations, while the second represents sex correlations (if specified) | 0.01 |
| `FishLen_discard_pop_corr_pars_agg` | `n_pop × n_fish_fleets` | Correlation parameters for population-specific sex-aggregated logistic-normal discard length compositions. The correlation represents bin correlations | 0.01 |
| `ln_Fish_caal_theta` | `n_regions × n_sexes × n_fish_fleets` | Log-scale overdispersion parameter for fishery conditional age-at-length data, with one per region and sex (shared across length bins). Only estimated when `Fish_caal_LikeType = "Dirichlet-Multinomial"` | 0 |
| `ln_Fish_caal_theta_agg` | `n_fish_fleets` | Log-scale overdispersion for region- and sex-aggregated fishery conditional age-at-length data | 0 |

## Survey Selectivity

| Parameter | Dimension | Description | Default |
|----|----|----|----|
| `srv_fixed_sel_pars` | `n_regions × max_srv_pars × max_srv_blks × n_sexes × n_srv_fleets` | Log-scale selectivity curve parameters | 0 |
| `srvsel_pe_pars` | `n_regions × max(4, n_sel_pars) × n_sexes × n_srv_fleets` | Process error parameters for time-varying survey selectivity (see `fishsel_pe_pars` in [Fishery Selectivity](#fishery-selectivity)) | 0 |
| `ln_srvsel_devs` | `n_regions × (n_years + n_proj_yrs_devs) × n_bins × n_sexes × n_srv_fleets` | Log-scale selectivity deviations w/ projection years (n_bins = n_ages or n_lens depending on selectivity type) (can be specified as random effects) | 0 |
| `ln_srvsel_bin_devs` | `n_regions × (n_years + n_proj_yrs_devs) × n_bins × n_sexes × n_srv_fleets` | Log-scale bin-override selectivity deviations (see `ln_fishsel_bin_devs` in [Fishery Selectivity](#fishery-selectivity)) | 0 |
| `ln_srvsel_sex_scale` | `n_regions × n_blocks × n_sexes × n_srv_fleets` | Log-scale constant multiplied with the survey selectivity curve of each sex after the first (see `ln_fishsel_sex_scale` in [Fishery Selectivity](#fishery-selectivity), `srv_sel_sex_offset`) | 0 |
| `srvsel_bin_devs_pe_pars` | `n_regions × n_bins × n_sexes × n_srv_fleets` | Log-scale process error standard deviations for the survey bin-override deviations | 0 |

## Survey Catchability

| Parameter | Dimension | Description | Default |
|----|----|----|----|
| `ln_srv_q` | `n_regions × max_srvq_blks × n_srv_fleets` | Log-scale survey catchability coefficient. Automatically fixed (not estimated) for fleets whose catchability is solved analytically via `srv_q_type` | 0 |
| `ln_srv_q_devs` | `n_regions × n_years × n_srv_fleets` | Log-scale annual deviations from the mean survey catchability, with the process error structure specified by `srv_q_model` | 0 |
| `ln_sigma_srv_q` | `n_regions × n_srv_fleets` | Log-scale standard deviation of the survey catchability deviations | log(0.1) |
| `srv_q_rho` | `n_regions × n_srv_fleets` | Unconstrained AR1 correlation of the survey catchability deviations, only used when `srv_q_model = "ar1"` | 0 |
| `ln_sigmaSrvIdx` | `n_srv_fleets` | Log-scale estimated component of the region-aggregated survey index standard deviation. This is added to the supplied standard errors (`sigmaSrvIdx_spec = "est_additive"`), added in quadrature (`"est_quadrature"`), or replaces them (`"est_replace"`), and is not used when `sigmaSrvIdx_spec = "fix"` (default) | log(0.01) |
| `ln_sigmaSrvIdx_pop` | `n_srv_fleets` | Population-specific counterpart, specified with `sigmaSrvIdx_pop_spec` | log(0.01) |

## Survey Composition Likelihoods

Region-aggregated and population-specific composition likelihoods have
separate overdispersion and correlation parameters. The `_pop_` variants
mirror the structure of their region-aggregated counterparts with an
added leading `n_pop` dimension.

| Parameter | Dimension | Description | Default |
|----|----|----|----|
| `ln_SrvAge_theta` | `n_regions × n_sexes × n_srv_fleets` | Log-scale overdispersion parameter for region-aggregated survey age compositions | 0 |
| `ln_SrvAge_theta_agg` | `n_srv_fleets` | Log-scale overdispersion for region- and sex-aggregated survey age compositions | 0 |
| `SrvAge_corr_pars` | `n_regions × n_sexes × n_srv_fleets × 2` | Correlation parameters for logistic-normal region-aggregated survey age composition likelihood | 0.01 |
| `SrvAge_corr_pars_agg` | `n_srv_fleets` | Correlation parameters for region-aggregated logistic-normal survey age compositions | 0.01 |
| `ln_SrvAge_pop_theta` | `n_pop × n_regions × n_sexes × n_srv_fleets` | Log-scale overdispersion parameter for population-specific survey age compositions | 0 |
| `ln_SrvAge_pop_theta_agg` | `n_pop × n_srv_fleets` | Log-scale overdispersion for population-specific sex-aggregated survey age compositions | 0 |
| `SrvAge_pop_corr_pars` | `n_pop × n_regions × n_sexes × n_srv_fleets × 2` | Correlation parameters for logistic-normal population-specific survey age composition likelihood | 0.01 |
| `SrvAge_pop_corr_pars_agg` | `n_pop × n_srv_fleets` | Correlation parameters for population-specific sex-aggregated logistic-normal survey age compositions | 0.01 |
| `ln_SrvLen_theta` | `n_regions × n_sexes × n_srv_fleets` | Log-scale overdispersion parameter for region-aggregated survey length compositions | 0 |
| `ln_SrvLen_theta_agg` | `n_srv_fleets` | Log-scale overdispersion for region- and sex-aggregated survey length compositions | 0 |
| `SrvLen_corr_pars` | `n_regions × n_sexes × n_srv_fleets × 2` | Correlation parameters for logistic-normal region-aggregated survey length composition likelihood. The first parameter represents bin correlations, while the second represents sex correlations (if specified) | 0.01 |
| `SrvLen_corr_pars_agg` | `n_srv_fleets` | Correlation parameters for region- and sex-aggregated logistic-normal survey length compositions. The correlation represents bin correlations | 0.01 |
| `ln_SrvLen_pop_theta` | `n_pop × n_regions × n_sexes × n_srv_fleets` | Log-scale overdispersion parameter for population-specific survey length compositions | 0 |
| `ln_SrvLen_pop_theta_agg` | `n_pop × n_srv_fleets` | Log-scale overdispersion for population-specific sex-aggregated survey length compositions | 0 |
| `SrvLen_pop_corr_pars` | `n_pop × n_regions × n_sexes × n_srv_fleets × 2` | Correlation parameters for logistic-normal population-specific survey length composition likelihood. The first parameter represents bin correlations, while the second represents sex correlations (if specified) | 0.01 |
| `SrvLen_pop_corr_pars_agg` | `n_pop × n_srv_fleets` | Correlation parameters for population-specific sex-aggregated logistic-normal survey length compositions. The correlation represents bin correlations | 0.01 |
| `ln_Srv_caal_theta` | `n_regions × n_sexes × n_srv_fleets` | Log-scale overdispersion parameter for survey conditional age-at-length data, with one per region and sex (shared across length bins). Only estimated when `Srv_caal_LikeType = "Dirichlet-Multinomial"` | 0 |
| `ln_Srv_caal_theta_agg` | `n_srv_fleets` | Log-scale overdispersion for region- and sex-aggregated survey conditional age-at-length data | 0 |

## Natural Mortality

| Parameter | Dimension | Description | Default |
|----|----|----|----|
| `ln_M` | `n_pop_block × n_regions_block × n_years_block × n_seasons_block × n_ages_block × n_sexes_block` | Log-scale natural mortality rate (dimensioned by user-defined blocks) | 0.5 |

## Growth

These parameters are only estimated when `growth_model` is
`"vb_schnute"` or `"richards"`, where the size-age transition matrix is
computed within the model. Here, `n_growth_pars` is 5 under
`"vb_schnute"` (L1, L2, K, CV1, CV2) and 6 under `"richards"` (adds
rho).

| Parameter | Dimension | Description | Default |
|----|----|----|----|
| `ln_growth_pars` | `n_pop × n_regions × n_sexes × n_growth_pars` | Log-scale growth parameters in the order of L1, L2, K, CV1, CV2, and rho, shared according to `growth_spec` | Log of the smallest (L1) and largest (L2) length bins, K = 0.15, CVs = 0.1, and rho = 1 |
| `ln_growth_devs` | `n_pop × n_regions × (n_years + n_proj_yrs_devs) × n_growth_pars × n_sexes` | Annual deviations for each growth parameter (`growth_tv_model`), applied on the scale specified by `growth_tv_link` | 0 |
| `ln_growth_semipar_devs` | `n_pop × n_regions × (n_years + n_proj_yrs_devs) × n_ages × n_sexes` | Year and age deviations multiplied with the parametric mean length-at-age (`growth_semipar`) | 0 |
| `growth_pe_pars` | `n_pop × n_regions × max(4, n_ages, n_growth_pars) × n_sexes × 2` | Growth process error parameters. The first index of the last dimension contains the log sigma for each time-varying growth parameter. The second index contains the semi-parametric correlations by age, year, and cohort (indices 1 to 3) and the log scale (index 4), or one log sigma per age under `"iid"` and `"rw"` | log(0.1) for the first index and log(0.05) for the second, with correlations of 0.3 where used |

## Recruitment

| Parameter | Dimension | Description | Default |
|----|----|----|----|
| `ln_global_R0` | `n_pop × n_R0_blocks` | Log-scale unfished or mean recruitment for each population and R0 time block (one column unless `R0_blocks` specifies more). Annual recruitment uses the block for that year, while the initial age structure, regional apportionment, R0 prior, `ln_rinit` penalty, and stock-recruitment scale use `R0_ref_block`. Also provides the scale of the stock-recruitment penalty curve when `sr_R0_spec = "shared"` (default) | 15 |
| `ln_rinit` | `n_pop` | Log-scale initial recruitment scalar for each population. Used to initialize the equilibrium age structure when `use_rinit = 1`, and also provides the scale of the stock-recruitment penalty curve when `sr_R0_spec = "rinit"`. Ignored when `use_rinit = 0` | 15 |
| `ln_sr_R0` | `n_pop` | Log-scale asymptote of the stock-recruitment curve fitted as a penalty under `rec_model = "mean_rec"`. Only estimated when `sr_R0_spec = "est"` and `sr_penalty` is not `"none"`, and mapped off otherwise | `ln_global_R0` |
| `rec_region_prop_pars` | `n_pop × (n_regions - 1)` | Logit-scale regional recruitment proportion parameters (simplex parameterization; omitted when `rec_region_prop_spec == 1`) | 0 |
| `rec_seas_prop_pars` | `n_pop × (n_seas - 1)` | Logit-scale seasonal recruitment proportion parameters (simplex parameterization; omitted when `use_fixed_rec_seas_prop == 1`) | 0 |
| `rec_seas_prop_devs` | `n_pop × n_years × (n_seas - 1)` | Yearly deviations of the seasonal recruitment proportions (can be specified as random effects). Seasons without recruits and the first season with them have none. Only present when `rec_seas_prop_model` is not `"none"` | 0 |
| `ln_sigma_rec_seas_prop` | `n_pop × (n_seas - 1)` | Log-scale standard deviation of `rec_seas_prop_devs` | log(0.1) |
| `rec_seas_prop_rho` | `n_pop × (n_seas - 1)` | Unconstrained AR1 correlation of `rec_seas_prop_devs`, only used when `rec_seas_prop_model = "ar1"` | 0 |
| `rec_pop_prop_pars` | `n_pop - 1` | Logit-scale proportion of the recruits in each population when several are on one stock-recruitment curve (`rec_dd = "global"` with `n_pop > 1`), fixed unless `rec_pop_prop_spec = "est"` | logit of `rec_pop_prop` |
| `rec_pop_prop_devs` | `(n_pop - 1) × n_years` | Yearly deviations of those proportions, for populations after the first (can be specified as random effects). Only present when `rec_pop_prop_model` is not `"none"` | 0 |
| `ln_sigma_rec_pop_prop` | `n_pop - 1` | Log-scale standard deviation of `rec_pop_prop_devs` | log(0.1) |
| `rec_pop_prop_rho` | `n_pop - 1` | Unconstrained AR1 correlation of `rec_pop_prop_devs`, only used when `rec_pop_prop_model = "ar1"` | 0 |
| `steepness_h` | `n_pop × n_regions` | Steepness of the stock-recruitment relationship (logit scale, bounded between 0.2 and 1). Used by `"bh_rec"`, `"ricker_rec"`, and the curve fitted as a penalty under `rec_model = "mean_rec"` (`sr_penalty`), and mapped off under mean recruitment otherwise. Note that steepness is not interchangeable between Beverton-Holt and Ricker (see [`vignette("c_model_equations")`](https://chengmatt.github.io/SPoRC/dev/articles/c_model_equations.md)) | 0 |
| `ln_sigmaR` | `2 × n_pop × n_regions` | Log-scale standard deviations for early (index 1) and late (index 2) recruitment periods | 0 |
| `ln_InitDevs` | `n_pop × n_regions × (n_ages - 1) × n_sexes` | Log-scale initial age structure deviations (can be specified as random effects). Deviations are shared across sexes when `InitDevs_sex_spec = "est_shared_s"` (default), and sex-specific when `InitDevs_sex_spec = "est_all"` | 0 |
| `ln_RecDevs` | `n_pop × n_regions × (n_recdev_years + n_proj_yrs_devs)` | Log-scale annual recruitment deviations w/ projection years (can be specified as random effects) | 0 |
| `RecDevs_rho` | `n_pop × n_regions` | Unconstrained AR1 correlation of the recruitment deviations, transformed to `(-1, 1)` with `2 / (1 + exp(-2x)) - 1`. Only used when `RecDevs_model = "ar1"`, and shared according to `RecDevs_rho_spec` | 0 |
| `ln_NAA` | `n_pop × n_regions × n_years × n_seasons × n_ages × n_sexes`, with `n_years + n_proj_yrs_devs` years when the state reaches the terminal year | Log-scale numbers-at-age at the start of a season when the state is turned on (`NAA_re`). These are the log numbers themselves rather than deviations, and are estimated for ages 2 and older (including the plus group) in years 2 onward. Values outside of `NAA_re_ages`, `NAA_re_years`, and `NAA_re_seasons` are mapped off. Season 1 is the start of the year, such that the default (`NAA_re_seasons = "annual"`) keeps numbers-at-age deterministic within a year |  |
| `ln_sigmaNAA` | `n_pop_block × n_regions_block × n_years_block × n_seasons_block × n_ages_block × n_sexes_block` | Log-scale process error standard deviation for `ln_NAA`, dimensioned by the `NAA_sigma_*blk_spec` blocks (similar to `ln_M`). Only `NAA_re = "iid"` allows variation across years and ages, while seasons can vary freely unless `NAA_re_season = "us"` | log(0.3) |
| `NAA_pe_pars` | `n_pop × n_regions × 3 × n_sexes` | Unconstrained correlations by age, year, and cohort for `ln_NAA`. Only the correlations used by the `NAA_re` form are estimated | 0 |
| `NAA_region_corr_pars` | `n_pop × n_regions(n_regions - 1)/2 × n_sexes` | Unconstrained parameters for an unstructured correlation across regions, shared according to `NAA_re_region_spec` | 0 |
| `NAA_season_corr_pars` | `n_pop × n_k(n_k - 1)/2 × n_sexes` | Unconstrained parameters for an unstructured correlation across the $`n_k`$ active seasons, shared according to `NAA_re_season_spec` | 0 |
| `NAA_pop_corr_pars` | `n_pop(n_pop - 1)/2` | Unconstrained parameters for an unstructured correlation across populations (one set for the whole model) | 0 |
| `NAA_sex_corr_pars` | `n_sexes(n_sexes - 1)/2` | Unconstrained parameters for an unstructured correlation across sexes (one set for the whole model). There is one parameter with two sexes, which is weakly identified unless sex-specific compositions are available | 0 |
| `sexratio_pars` | `n_pop × n_regions × n_blocks` | Logit-scale sex ratio parameters (defaults to 50:50 when n_sexes = 1) | 0 |
| `stray_rate_pars` | `n_pop × n_stray_blocks` | Logit-scale stray rate parameters controlling the proportion of population p’s spawning biomass in a non-natal region that contributes to other populations’ effective SSB at their natal regions. Only estimated when `use_fixed_stray_rate == 0`. Note: stray rate is likely unidentifiable from fishery and survey data alone and should be fixed or given an informative prior. | 0 |

## Dynamic Structural Equation Model

These parameters are only present when
[`Setup_Mod_DSEM()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)
is used. The dsem grid has one column per series, with covariates first,
followed by the linked deviation series.

| Parameter | Dimension | Description | Default |
|----|----|----|----|
| `dsem_beta` | `n_paths` | Path coefficients, with one per named path or covariance arrow, in the order the arrows are specified (`data$dsem_model$beta_names`). Fixed arrows (`NA` name, value in the fourth field) are not included | 0, or the arrow’s start value |
| `ln_dsem_sd` | `n_sd_lines` | Log innovation standard deviations, with one per sd line (`data$dsem_model$ln_sd_names`) | log(1), or the arrow’s start value |
| `dsem_mu` | `n_series` | Series means, which are estimated for covariates specified in `dsem_mu_spec`, fixed at the observed mean otherwise, and always zero for a deviation series | observed mean, 0 |
| `dsem_x` | `n_grid_years × n_series` | The dsem grid. Observed covariate values and linked deviations are mapped off (the deviations are filled in within the model), while missing covariate years, `"normal"` covariates, and years not covered by a linked series (the forecast) are estimated | the series means |
| `logit_dsem_tweedie_p` | `n_covariates` | Tweedie power parameter (`1 + plogis(.)`), only estimated when `dsem_family = "tweedie"` |  |
| `ln_dsem_obs_sd` | `n_covariates` | Log observation error for each covariate, on the scale of its family: sd (`"normal"`), CV (`"gamma"`), sd of the log (`"lognormal"`), or dispersion (`"tweedie"`). Mapped off for `"fixed"` | log(sd / 2) |
| `dsem_delta0` | `n_series` | First year offset for each series, estimated for series specified in `dsem_delta0_spec` | 0 |

## Movement

| Parameter | Dimension | Description | Default |
|----|----|----|----|
| `move_pars` | `n_pop × n_regions × (n_regions - 1) × n_years × n_seas × n_ages × n_sexes` | Logit-scale movement probabilities (unstructured Markov; move_type = 0) | 0 |
| `log_move_diffusion_pars` | (Vector; depends on formula) | Log-scale diffusion parameters for CTMC movement (move_type = 1) | log(0.1) |
| `move_preference_pars` | (Vector; depends on formula) | Preference parameters for CTMC movement (move_type = 1) | 0 |
| `move_devs` | `n_pop × n_regions × (n_regions - 1) × (n_years + n_proj_yrs_devs) × n_seas × n_ages × n_sexes`, where the third dimension is `1` under CTMC movement | Movement deviations w/ projection years (can be specified as random effects). These are offsets on the logit of a region pair (unstructured) or on the preference of a region (CTMC), with one set per pair, whose density is the sd times a Kronecker product across dimensions (specified by `move_year_re`, `move_age_re`, `move_pop_re`, `move_seas_re`, and `move_sex_re`) | 0 |
| `move_pe_pars` | `n_regions × (n_regions - 1) × 3`, where the second dimension is `1` under CTMC movement | Log sd, age correlation, and year correlation for each movement process error block. A correlation is only estimated when its dimension is `ar1` | 0 |
| `move_pop_corr_pars`, `move_seas_corr_pars`, `move_sex_corr_pars` | `n(n - 1) / 2` each, at least 1 | Unstructured correlation of the movement deviations across populations, seasons, and sexes, shared across all pairs. Only estimated under `"us"` | 0 |

## Tagging

| Parameter | Dimension | Description | Default |
|----|----|----|----|
| `ln_init_conv_tag_mort` | `n_conv_tag_cohorts` | Log-scale initial tagging mortality rate, with one per release event (a scalar is applied to all release events) | -1000 |
| `ln_conv_tag_shed` | `n_conv_tag_cohorts` | Log-scale chronic tag shedding rate, with one per release event (a scalar is applied to all release events) | -1000 |
| `conv_tag_fish_reporting_pars` | `n_regions × n_blocks × n_fish_fleets` | Logit-scale tag reporting rates | 0 |
| `ln_conv_fish_tag_theta` | `1` | Log-scale overdispersion parameter for tag recapture likelihood | 0 |
