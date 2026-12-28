# Description of Model Report

The following tables describe all elements contained within `obj$rep`,
which is generated after a model is run. Note that when `n_sexes > 1`,
the first dimension will always be females and the second dimension will
always be males. Similarly, when `n_pop > 1`, populations are indexed in
the order they are defined.

## Naming the Dimensions

Note that the arrays in `obj$rep` do not have dimension names, and the
plotting and diagnostic functions read them by position. However, users
can use the helper function
[`label_dims()`](https://chengmatt.github.io/SPoRC/dev/reference/label_dims.md),
which returns a copy with every dimension named and labeled (leaving
`obj$rep` unchanged), and also works for the parameter and data lists:

``` r

labels <- list(Sex = c("Female", "Male"))
rep <- label_dims(obj$rep, input_list$data, labels)
par <- label_dims(input_list$par, input_list$data, labels)
dat <- label_dims(input_list$data, labels = labels)
rep$SSB[1, , "2020"]    # spawning biomass in 2020, by region
reshape2::melt(rep$NAA) # columns Pop, Region, Year, Seas, Age, Sex, value
```

Here, years, ages, and length bins are taken from the data list, while
populations, regions, seasons, sexes, and fleets are numbered from one
unless named in `labels` (`Pop`, `Region`, `Seas`, `Sex`, `Fish_Fleet`,
`Srv_Fleet`). The two region dimensions of the movement arrays are named
`Region_From` and `Region_To`, and the columns of the ageing error
matrix are named `Obs_Age`. Year dimensions longer than the model years
(e.g., `NAA`, and the projection years of the deviation and selectivity
arrays) continue the calendar years, while dimensions for blocks,
parameters, or selectivity bins (`Block`, `Sel_Par`, `PE_Par`, `Bin`,
etc.) are numbered from one.

## Biological Processes

| Name | Description | Dimensions |
|----|----|----|
| `R0` | Global mean or virgin recruitment for each population | `n_pop` |
| `R0_yr` | Global mean or virgin recruitment by year (from the `R0_blocks` time blocks), where `R0` is the value in `R0_ref_block` | `n_pop × n_years` |
| `rinit` | Global recruitment scalar for initialization for each population | `n_pop` |
| `rec_region_prop` | Recruitment regional apportionment proportions | `n_pop × n_regions` |
| `rec_seas_prop` | Recruitment seasonal apportionment proportions. Has a year dimension when they are given by year or have yearly deviations | `n_pop × n_seas`, or `n_pop × n_years × n_seas` |
| `base_rec_seas_prop` | Recruitment seasonal apportionment proportions before any yearly deviations | `n_pop × n_seas` |
| `rec_pop_prop` | Proportion of the recruits in each population when several are on one stock-recruitment curve, and ones otherwise. Has a year dimension when they have yearly deviations | `n_pop`, or `n_pop × n_years` |
| `base_rec_pop_prop` | Proportion of the recruits in each population before any yearly deviations | `n_pop` |
| `stray_rate` | Proportion of each population’s spawning biomass contributing to non-natal regions (only relevant when `n_pop > 1`) | `n_pop × n_years` |
| `sexratio` | Recruitment sex ratio (female proportion) | `n_pop × n_regions × n_years × n_sexes` |
| `h_trans` | Steepness parameter by population and region; ignored if mean recruitment is specified, unless `sr_penalty` is used | `n_pop × n_regions` |
| `SR_pred` | Predicted recruitment from the stock recruitment curve under `rec_model = "mean_rec"` with `sr_penalty` (not used in the population dynamics); ones when `sr_penalty` is not used | `n_pop × n_regions × n_years` |
| `sr_R0` | Unfished recruitment of the stock recruitment curve under `sr_penalty`, which is `R0` under `sr_R0_spec = "shared"`, `exp(ln_sr_R0)` under `"est"`, and `rinit` under `"rinit"` | `n_pop` |
| `NAA` | Numbers-at-age (fished) | `n_pop × n_regions × (n_years + 1) × n_seas × n_ages × n_sexes` |
| `NAA0` | Numbers-at-age (unfished) | `n_pop × n_regions × (n_years + 1) × n_seas × n_ages × n_sexes` |
| `NAA_bef` | Numbers-at-age at the start of the season, before movement is applied | `n_pop × n_regions × (n_years + 1) × n_seas × n_ages × n_sexes` |
| `NAA_aft` | Numbers-at-age after movement is applied (before mortality under `move_timing = 0`, and at the end of the season, after both movement and mortality, under `move_timing = 1` or `2`) | `n_pop × n_regions × (n_years + 1) × n_seas × n_ages × n_sexes` |
| `NAA_pred` | Predicted numbers-at-age at the start of a season from mortality and ageing, before the state-space process error is applied (zero unless `NAA_re` is turned on, and in seasons outside `NAA_re_seasons`). The process error deviation is `ln_NAA - log(NAA_pred)` in the active cells | `n_pop × n_regions × n_years × n_seas × n_ages × n_sexes` |
| `NAA_scalar` | Multiplicative factor applied by the state-space process error to `NAA_pred` (one where it is not applied), which is also applied to tag cohorts and unfished numbers | `n_pop × n_regions × n_years × n_seas × n_ages × n_sexes` |
| `NAA_state_nLL` | Negative log-likelihood (penalty) for the state-space numbers-at-age deviations; zero when `NAA_re = "none"` | scalar |
| `ZAA` | Total instantaneous mortality | `n_pop × n_regions × n_years × n_seas × n_ages × n_sexes` |
| `natmort` | Instantaneous natural mortality (annual rate) in each season; multiply by `seasdur` for natural mortality within a season | `n_pop × n_regions × n_years × n_seas × n_ages × n_sexes` |
| `bias_ramp` | Vector of bias ramp correction values applied to recruitment deviations | `n_est_rec_devs` |
| `Movement` | Movement (transition) matrix | `n_pop × n_regions × n_regions × (n_years + n_proj_yrs_devs) × n_seas × n_ages × n_sexes` |
| `Mrate` | Instantaneous movement rate matrix (CTMC movement only; `NULL` otherwise) | `n_pop × n_regions × n_regions × (n_years + n_proj_yrs_devs) × n_seas × n_ages × n_sexes` |
| `sgl_seas_spawning_movement` | Spawning movement matrix applied during the spawning event when `n_pop > 1` and `use_spawning_movement` is on (by default only when `n_seas == 1`) | `n_pop × n_regions × n_regions × n_years × n_ages × n_sexes` |

## Fishery Processes

| Name | Description | Dimensions |
|----|----|----|
| `init_F` | Initial fishing mortality applied to equilibrium age structure | `n_regions × n_seas × n_fish_fleets` |
| `ln_sigmaC` | Log-scale standard deviation for the region-aggregated catch likelihood | `n_regions × n_years × n_seas × n_fish_fleets` |
| `ln_sigmaC_pop` | Log-scale standard deviation for the population-specific catch likelihood | `n_pop × n_regions × n_years × n_seas × n_fish_fleets` |
| `Fmort` | Fishing mortality scalar | `n_regions × n_years × n_seas × n_fish_fleets` |
| `dmr` | Discard mortality rate | `n_regions × n_years × n_seas × n_fish_fleets` |
| `tot_FAA` | Total fishing mortality at age (retained + dead discards) | `n_pop × n_regions × n_years × n_seas × n_ages × n_sexes × n_fish_fleets` |
| `ret_FAA` | Retained fishing mortality at age | `n_pop × n_regions × n_years × n_seas × n_ages × n_sexes × n_fish_fleets` |
| `disc_FAA` | Dead discard fishing mortality at age | `n_pop × n_regions × n_years × n_seas × n_ages × n_sexes × n_fish_fleets` |
| `CAA` | Retained catch-at-age | `n_pop × n_regions × n_years × n_seas × n_ages × n_sexes × n_fish_fleets` |
| `DAA` | Dead discarded catch-at-age | `n_pop × n_regions × n_years × n_seas × n_ages × n_sexes × n_fish_fleets` |
| `CAL` | Retained catch-at-length | `n_pop × n_regions × n_years × n_seas × n_lens × n_sexes × n_fish_fleets` |
| `DAL` | Dead discarded catch-at-length | `n_pop × n_regions × n_years × n_seas × n_lens × n_sexes × n_fish_fleets` |
| `PredCatch` | Predicted retained catch (population-specific; summed across populations for aggregated likelihood) | `n_pop × n_regions × n_years × n_seas × n_fish_fleets` |
| `PredDiscard` | Predicted discards (population-specific; summed across populations for aggregated likelihood) | `n_pop × n_regions × n_years × n_seas × n_fish_fleets` |
| `PredFishIdx` | Predicted fishery index (population-specific; summed across populations for aggregated likelihood) | `n_pop × n_regions × n_years × n_seas × n_fish_fleets` |
| `fish_sel` | Total fishery selectivity (age-based) | `n_pop × n_regions × (n_years + n_proj_yrs_devs) × n_seas × n_ages × n_sexes × n_fish_fleets` |
| `ret_sel` | Retention selectivity (age-based), the proportion of the fish selected at each age that is retained | `n_pop × n_regions × (n_years + n_proj_yrs_devs) × n_seas × n_ages × n_sexes × n_fish_fleets` |
| `WAA_disc` | Weight-at-age of the discarded fish, when selectivity and retention are by length and `fish_waa_selected = 1` | `n_pop × n_regions × (n_years + n_proj_yrs_devs) × n_seas × n_ages × n_sexes × n_fish_fleets` |
| `fish_q` | Fishery catchability | `n_regions × n_years × n_fish_fleets` |

## Survey Processes

| Name | Description | Dimensions |
|----|----|----|
| `PredSrvIdx` | Predicted survey index (population-specific; summed across populations for aggregated likelihood) | `n_pop × n_regions × n_years × n_seas × n_srv_fleets` |
| `srv_sel` | Survey selectivity (age-based) | `n_pop × n_regions × (n_years + n_proj_yrs_devs) × n_seas × n_ages × n_sexes × n_srv_fleets` |
| `srv_q` | Survey catchability | `n_regions × n_years × n_srv_fleets` |
| `SrvIAA` | Survey index-at-age | `n_pop × n_regions × n_years × n_seas × n_ages × n_sexes × n_srv_fleets` |
| `SrvIAL` | Survey index-at-length | `n_pop × n_regions × n_years × n_seas × n_lens × n_sexes × n_srv_fleets` |

Note: Length-based selectivity arrays (`fish_sel_l`, `ret_sel_l`,
`srv_sel_l`) are only reported when the corresponding `fish_selex_type`,
`ret_selex_type`, or `srv_selex_type` equals 1, and share the same
dimension structure as their age-based counterparts but replacing
`n_ages` with `n_lens` and without the population and season dimensions
(since length-based selectivity does not vary across those dimensions
directly, population and season specificity enters only upon conversion
to age via the size-age transition matrix).

## Tagging Processes

| Name | Description | Dimensions |
|----|----|----|
| `pred_conv_tag_fish_recap` | Predicted conventional tag recaptures | `conv_tag_max_liberty × n_seas × n_conv_tag_cohorts × n_pop × n_regions × n_ages × n_sexes × n_fish_fleets` |
| `conv_tag_fish_avail` | Number of tagged fish available for recapture at each time step | `(conv_tag_max_liberty + 1) × n_seas × n_conv_tag_cohorts × n_pop × n_regions × n_ages × n_sexes` |
| `conv_tag_fish_reporting` | Tag reporting rate by region, year, and fleet | `n_regions × n_years × n_fish_fleets` |

## Parameter Deviations

| Name | Description | Dimensions |
|----|----|----|
| `ln_RecDevs` | Log-scale recruitment deviations by population, region, and year (including projection years) | `n_pop × n_regions × (n_est_rec_devs + n_proj_yrs_devs)` |
| `move_devs` | Movement deviations by population, region pair (region alone under CTMC movement, where they sit on preference), year, season, age, and sex (including projection years) | `n_pop × n_regions × (n_regions - 1) × (n_years + n_proj_yrs_devs) × n_seas × n_ages × n_sexes`, the third dim `1` under CTMC movement |
| `ln_fishsel_devs` | Log-scale fishery selectivity deviations by region, year, bin, sex, and fleet | `n_regions × (n_years + n_proj_yrs_devs) × n_bins × n_sexes × n_fish_fleets` |
| `ln_srvsel_devs` | Log-scale survey selectivity deviations by region, year, bin, sex, and fleet | `n_regions × (n_years + n_proj_yrs_devs) × n_bins × n_sexes × n_srv_fleets` |
| `dsem_x_grid` | The DSEM grid `[year, series]` with the linked deviations written in, when a DSEM is set up |  |
| `dsem_margvar_grid` | Marginal variance of each DSEM cell `[year, series]` |  |

## Dynamic Structural Equation Model

| Name | Description |
|----|----|
| `dsem_nLL` | Negative log-likelihood of the DSEM, including the linked deviations and the covariate processes |
| `dsem_obs_nLL` | Negative log-likelihood of the covariate observations (for any `dsem_family` other than `"fixed"`) |

## Likelihoods

### Age-disaggregated observation likelihoods

These are always reported, and are zero unless that data source is fit.
Unlike the aggregated likelihoods, these have an age dimension, and are
summed across ages within a cell before weighting.

| Object | Dimensions |
|----|----|
| `CatchAA_nLL` | region, year, season, observed age, sex, fishery fleet |
| `DiscardAA_nLL` | region, year, season, observed age, sex, fishery fleet |
| `SrvIdxAA_nLL` | region, year, season, observed age, sex, survey fleet |
| `CatchAA_pop_nLL`, `DiscardAA_pop_nLL`, `SrvIdxAA_pop_nLL` | as above, with a leading population dimension |
| `PredCatchAA`, `PredDiscardAA`, `PredSrvIdxAA` (and `_pop`) | dimensioned as their likelihood arrays, on the natural scale |

The age dimension is the observed ages (i.e., the columns of the fleet’s
ageing error matrix, which are the model ages under the default identity
matrix). Note that a data source aggregated across regions or sexes is
stored in the first index of those dimensions, with the rest left at
zero, so the `Type` of the data source should be used to determine what
was fit. Additionally, when ages within a cell are correlated, the whole
density is stored in the first age present, so the array still sums
correctly but cannot be read age by age.

The associated log-scale observation error parameters are also reported
(`ln_sigmaCAA`, `ln_sigmaDAA`, and `ln_sigmaSrvIdxAA`), each dimensioned
by observed age, sex, and fleet. Note that catchability at age is not
reported here, since for an index fit at age, this is estimated through
selectivity (the `"nonparfree"` form).

Region-aggregated likelihoods combine contributions across all
populations; population-specific likelihoods (`_pop_`) are only computed
when the corresponding `UseCatch_pop`, `UseDiscard_pop`,
`UseFishIdx_pop`, `UseSrvIdx_pop`, or composition `_pop` use-arrays
contain active observations.

| Name | Description | Dimensions |
|----|----|----|
| `Catch_nLL` | Negative log-likelihood for region-aggregated catch | `n_regions × n_years × n_seas × n_fish_fleets` |
| `Catch_pop_nLL` | Negative log-likelihood for population-specific catch | `n_pop × n_regions × n_years × n_seas × n_fish_fleets` |
| `Discard_nLL` | Negative log-likelihood for region-aggregated discards | `n_regions × n_years × n_seas × n_fish_fleets` |
| `Discard_pop_nLL` | Negative log-likelihood for population-specific discards | `n_pop × n_regions × n_years × n_seas × n_fish_fleets` |
| `FishIdx_nLL` | Negative log-likelihood for region-aggregated fishery index | `n_regions × n_years × n_seas × n_fish_fleets` |
| `FishIdx_pop_nLL` | Negative log-likelihood for population-specific fishery index | `n_pop × n_regions × n_years × n_seas × n_fish_fleets` |
| `SrvIdx_nLL` | Negative log-likelihood for region-aggregated survey index | `n_regions × n_years × n_seas × n_srv_fleets` |
| `SrvIdx_pop_nLL` | Negative log-likelihood for population-specific survey index | `n_pop × n_regions × n_years × n_seas × n_srv_fleets` |
| `FishAgeComps_nLL` | Negative log-likelihood for region-aggregated fishery age compositions | `n_regions × n_years × n_seas × n_sexes × n_fish_fleets` |
| `FishAgeComps_pop_nLL` | Negative log-likelihood for population-specific fishery age compositions | `n_pop × n_regions × n_years × n_seas × n_sexes × n_fish_fleets` |
| `FishLenComps_nLL` | Negative log-likelihood for region-aggregated fishery length compositions | `n_regions × n_years × n_seas × n_sexes × n_fish_fleets` |
| `FishLenComps_pop_nLL` | Negative log-likelihood for population-specific fishery length compositions | `n_pop × n_regions × n_years × n_seas × n_sexes × n_fish_fleets` |
| `FishAgeComps_discard_nLL` | Negative log-likelihood for region-aggregated discard age compositions | `n_regions × n_years × n_seas × n_sexes × n_fish_fleets` |
| `FishAgeComps_discard_pop_nLL` | Negative log-likelihood for population-specific discard age compositions | `n_pop × n_regions × n_years × n_seas × n_sexes × n_fish_fleets` |
| `FishLenComps_discard_nLL` | Negative log-likelihood for region-aggregated discard length compositions | `n_regions × n_years × n_seas × n_sexes × n_fish_fleets` |
| `FishLenComps_discard_pop_nLL` | Negative log-likelihood for population-specific discard length compositions | `n_pop × n_regions × n_years × n_seas × n_sexes × n_fish_fleets` |
| `SrvAgeComps_nLL` | Negative log-likelihood for region-aggregated survey age compositions | `n_regions × n_years × n_seas × n_sexes × n_srv_fleets` |
| `SrvAgeComps_pop_nLL` | Negative log-likelihood for population-specific survey age compositions | `n_pop × n_regions × n_years × n_seas × n_sexes × n_srv_fleets` |
| `SrvLenComps_nLL` | Negative log-likelihood for region-aggregated survey length compositions | `n_regions × n_years × n_seas × n_sexes × n_srv_fleets` |
| `SrvLenComps_pop_nLL` | Negative log-likelihood for population-specific survey length compositions | `n_pop × n_regions × n_years × n_seas × n_sexes × n_srv_fleets` |
| `M_nLL` | Negative log-likelihood (prior) for natural mortality | scalar |
| `Fmort_nLL` | Negative log-likelihood (penalty) for fishing mortality deviations; zero where deviations are not estimated | `n_regions × n_years × n_seas × n_fish_fleets` |
| `dmr_nLL` | Negative log-likelihood (penalty) for discard mortality rate deviations; zero where deviations are not estimated | `n_regions × n_years × n_seas × n_fish_fleets` |
| `Rec_nLL` | Negative log-likelihood (penalty) for recruitment deviations | `n_pop × n_regions × n_est_rec_devs` |
| `Init_Rec_nLL` | Negative log-likelihood (penalty) for initial age deviations; when deviations are shared across sexes, only one sex is penalized (zero for the others) | `n_pop × n_regions × (n_ages - 1) × n_sexes` |
| `Init_Sex_nLL` | Negative log-likelihood (penalty) tying the initial age deviations of other sexes to those of the first sex (`Use_init_sex_pen`); zero for the first sex, or when the penalty is turned off | `n_pop × n_regions × (n_ages - 1) × n_sexes` |
| `Rec_level_nLL` | Negative log-likelihood (penalty) on log recruitment (`Use_rec_level_pen`); zero outside `rec_level_pen_yrs`, or when the penalty is turned off | `n_pop × n_regions × n_years` |
| `SR_pen_nLL` | Negative log-likelihood (penalty) on the log difference between recruitment and `SR_pred` under `rec_model = "mean_rec"` with `sr_penalty`; zero outside `sr_pen_yrs`, or when `sr_penalty` is not used | `n_pop × n_regions × n_years` |
| `conv_fish_tag_nLL` | Negative log-likelihood for conventional tag recaptures | `conv_tag_max_liberty × n_seas × n_conv_tag_cohorts × n_regions × n_fish_fleets` |
| `h_nLL` | Negative log-likelihood (prior) for steepness | scalar |
| `fish_q_nLL` | Negative log-likelihood (prior) for fishery catchability | scalar |
| `sel_nLL` | Negative log-likelihood (penalty/prior) for selectivity | scalar |
| `srv_q_nLL` | Negative log-likelihood (prior) for survey catchability | scalar |
| `Movement_nLL` | Negative log-likelihood (penalty/prior) for movement | scalar |
| `TagRep_nLL` | Negative log-likelihood (prior) for tag reporting rate | scalar |
| `rec_prop_nLL` | Negative log-likelihood (prior) for recruitment proportions | scalar |
| `jnLL` | Joint negative log-likelihood | scalar |
| `marginal_nLL` | Marginal negative log-likelihood (only added to `obj$rep` by `fit_model` when random effects are estimated) | scalar |
| `laplace_nLL` | Laplace approximation term (`marginal_nLL` minus `jnLL` at the mode of the random effects), added with `marginal_nLL` | scalar |

## Derived Quantities (also reported via ADREPORT)

| Name | Description | Dimensions |
|----|----|----|
| `Total_Biom` | Total biomass | `n_pop × n_regions × n_years` |
| `SSB` | Spawning stock biomass by population and region | `n_pop × n_regions × n_years` |
| `eff_SSB` | Effective spawning stock biomass at each population’s natal region, including stray contributions from other populations | `n_pop × n_years` |
| `Dynamic_SSB0` | Unfished spawning stock biomass by population and region | `n_pop × n_regions × n_years` |
| `Aggregated_SSB` | Spawning stock biomass summed across populations and regions | `n_years` |
| `Dynamic_Aggregated_SSB0` | Unfished spawning stock biomass summed across populations and regions | `n_years` |
| `Rec` | Recruitment by population and region | `n_pop × n_regions × n_years` |

Note: All derived quantities are additionally reported in log space via
`ADREPORT` (e.g., `log_SSB`, `log_eff_SSB`, `log_Total_Biom`, etc.) to
facilitate delta-method standard error estimation. A small constant
(1e-5) is added before log transformation to avoid numerical issues in
regions or populations with zero biomass.
