# Architecture

The purpose of this document is to describe how the `SPoRC` code is
organized, for anyone editing the package now or picking it up later. It
should be updated whenever the structure below changes (e.g., a new
`Setup_Mod_*` function, a new section of the objective function, or a
new post-fit diagnostic), since a document that no longer matches the
code will mislead the next person who reads it.

## Overview

`SPoRC` runs in three phases:

1.  Setup: a sequence of R functions builds three lists (`data`,
    `parameters`, and `mapping`). No likelihood is evaluated yet, and
    this phase only formats and checks the inputs.
2.  Fit: `data` and `parameters` are passed to `RTMB::MakeADFun` with a
    single objective function,
    [`SPoRC_rtmb()`](https://chengmatt.github.io/SPoRC/dev/reference/SPoRC_rtmb.md),
    which is optimized with `nlminb` followed by Newton steps.
3.  Post-fit: the fitted object (`obj$rep`, `obj$sdrep`, `obj$optim`) is
    passed to diagnostics, reference points, plotting, and resampling
    functions.

&nbsp;

    Setup_Mod_Dim()
       -> Setup_Mod_Rec()
       -> Setup_Mod_Biologicals()
       -> Setup_Mod_Movement()
       -> Setup_Mod_Tagging()
       -> Setup_Mod_Catch_and_F()
       -> Setup_Mod_FishIdx_and_Comps()   [+ Setup_Mod_Discard_Comps()]
       -> Setup_Mod_Fishsel_and_Q()       [+ Setup_Mod_Retsel()]
       -> Setup_Mod_SrvIdx_and_Comps()
       -> Setup_Mod_Srvsel_and_Q()
       -> Setup_Mod_Weighting()
       -> Setup_Mod_DSEM()                [optional, gives a process a dsem density]
            |
            v  input_list$data, input_list$par, input_list$map
       fit_model(data, parameters, mapping)
            |  RTMB::MakeADFun(cmb(SPoRC_rtmb, data), parameters, map = mapping)
            |  nlminb() + Newton steps
            v
       obj  (obj$rep, obj$sdrep, obj$optim)
            |
            +--> Get_Reference_Points()          SPR and MSY
            +--> get_idx_fits() / get_osa()      fit extraction and OSA residuals
            +--> plot_* / get_*_plot             figures and tables
            +--> do_retrospective(), do_jitter(), do_likelihood_profile(), run_francis()
            +--> Do_Population_Projection(), condition_closed_loop_simulations()

### The `input_list`

Each `Setup_Mod_*` function takes an `input_list` (initialized by
[`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md)
as `list(data = list(), par = list(), map = list())`) and returns it
with more elements filled in. Thus, the setup functions are not
independent of each other, but are run in sequence, with each one adding
to the same list.

The order of these functions matters, since later functions use
dimensions (e.g., `input_list$data$n_regions`) set by earlier ones, and
default arguments often refer to `input_list$data$...` (see the defaults
of
[`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md)
for an example).

After the last setup function, `input_list$data`, `input_list$par`, and
`input_list$map` are passed to
[`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).
The `Setup_Sim_*` functions are in the same files as their `Setup_Mod_*`
counterparts and work the same way, but build inputs for the operating
model instead.

### The objective function

`R/model_objective.R` contains a single RTMB objective function for
every model configuration (i.e., there are no separate files for
different models). The objective function always runs from start to end,
and which parts are used is controlled by the options set during setup
(e.g., `rec_model`, `move_type`, and the likelihood and OSA flags).

In order, it computes parameter transformations (movement, natural
mortality, selectivity), mortality, recruitment, the initial age
structure, the population projection, the observation models (fishery,
survey, tagging), the likelihood components (retained and discarded
catch, indices, compositions, tags), and lastly priors and penalties.

Each section calls functions in one of the other `model_*.R` files, so
that the objective function reads as an order of operations rather than
as the calculations themselves. When adding a new data source or
process, its likelihood is added here, while its data, parameters, and
mapping are prepared in the matching `Setup_Mod_*` function.

Within `model_objective.R`, `## Section` and `### Subsection` comments
are used throughout, and should be kept when the file is extended, since
they are the only way to navigate a function of this size.

We would recommend reading `R/model_transition.R` first, which computes
what happens to a vector of abundance over one season, given movement,
mortality, season duration, and the timing of movement. Eleven other
files use it, including the population dynamics in the objective
function, the reference point calculations, and the operating model.

## Naming conventions

### Files

The prefix of a file name indicates which phase it belongs to.

| Prefix | Phase |
|----|----|
| `setup_` | Builds `data`, `parameters`, and `mapping`, with one process or data source per file. Larger sources are split by topic (e.g., `setup_fishery_*.R` and `setup_survey_*.R`) |
| `model_` | The objective function and the functions it calls |
| `refpts_`, `projection` | Reference points and projections from a fitted model |
| `sim_` | The operating model: self testing and closed loop simulation |
| `diag_` | Post-fit diagnostics and residuals |
| `plot_` | Figures and summary tables |
| `utils_` | Helper functions shared across phases |
| `data_` | Roxygen documentation for the bundled datasets |

### Functions

| Prefix | Role |
|----|----|
| `Setup_Mod_*` | Builds inputs for the estimation model |
| `Setup_Sim_*` | Builds inputs for the operating model. Found in the same file as its `Setup_Mod_*` counterpart, except for the fishery and survey, which share `setup_sim_fleets.R` |
| `do_*_mapping` | Internal helper function that builds the RTMB `map` for one parameter block, which specifies whether parameters are fixed, shared across blocks, or turned into random effect deviations |
| `Get_*` | Extracts a derived quantity from the setup data, parameters, or a fitted object |
| `do_*` (top level) | A post-fit procedure that refits or perturbs a fitted model |
| `get_*_plot`, `get_*_fits` | Post-fit figures and tables |

A `do_*_mapping` helper function is only placed in `setup_mapping.R` if
more than one `setup_*` file calls it. Otherwise, it stays in the file
that uses it.

## File map

The table below lists every script, what it defines, and how it
interacts with other scripts, and is generated from the call graph of
the package. Here, “calls into” lists the files whose functions a given
file calls, while “called from” lists the files that call it.

![Directed graph of SPoRC pipeline stages, with arrows pointing from
each stage to the stages it calls
into.](figures/arch_stage_diagram-1.png)

The number on each arrow is the number of file-to-file dependencies it
represents. `Helpers` only receives calls and `Plotting` only makes
them, which is what we want, since the objective function should never
call the post-fit functions.

Below, the same information is shown for each file. A filled cell
indicates that the file in that row calls a function defined in the file
in that column, and cells are grouped by stage. Empty rows call nothing
else in the package, while empty columns are not called by anything.

![Dependency matrix of the 52 files in R/, grouped by pipeline stage,
where a filled cell means the row file calls a function defined in the
column file.](figures/arch_dependency_matrix-1.png)

The `model_transition` column is the most filled in the matrix, since
everything that moves fish through a season uses that file.

### Per stage detail

#### Setup: build data, parameters and mapping

| Script | Defines | Calls into | Called from |
|----|----|----|----|
| `setup_biologicals.R` | `do_growth_mapping`, `do_NAAstate_mapping`, `do_natmort_mapping`, `Setup_Mod_Biologicals`, `Setup_Sim_Biologicals` | `setup_checks.R`, `setup_mapping.R`, `utils_setup.R` | `sim_closed_loop.R`, `sim_self_test.R` |
| `setup_caal.R` | `parse_caal_type`, `setup_caal_source` | `utils_setup.R` | `setup_fishery_comps.R`, `setup_survey_comps.R` |
| `setup_catchability.R` | `do_q_devs_mapping`, `q_dev_par_names`, `renumber_map_levels`, `setup_q_devs` | `setup_mapping.R`, `utils_setup.R` | `setup_dsem.R`, `setup_fishery_selectivity.R`, `setup_mapping.R`, `setup_recruitment.R`, `setup_survey_selectivity.R`, `sim_catchability.R`, `sim_dsem.R` |
| `setup_checks.R` | `check_data_dimensions`, `check_miss0_osa`, `check_movement_rows`, `check_sim_dimensions` | nothing | `setup_biologicals.R`, `setup_fishery_catch.R`, `setup_fishery_comps.R`, `setup_fishery_selectivity.R`, `setup_movement.R`, `setup_recruitment.R`, `setup_sim_fleets.R`, `setup_survey_comps.R`, `setup_survey_selectivity.R`, `setup_tagging.R` |
| `setup_dimensions.R` | `Setup_Mod_Dim`, `Setup_Sim_Dim` | `utils_setup.R` | `sim_closed_loop.R`, `sim_self_test.R` |
| `setup_dsem.R` | `apply_dsem_link_switch`, `check_dsem_cov_support`, `dev_map_levels`, `dsem_cov_link_mean`, `dsem_cov_sd_start`, `dsem_declared_by`, `dsem_default_link`, `dsem_process_table`, `dsem_rec_correction_on`, `dsem_rec_margvar_on`, `dsem_series`, `get_dsem_cells`, `get_dsem_link`, `get_dsem_link_sd_arrow`, `get_dsem_link_settles`, `has_dsem_walk`, `peel_dsem_years`, `peel_series_order`, `read_dsem_arrows`, `set_dsem_logdet_atomic`, `Setup_Mod_DSEM` | `model_precision.R`, `setup_catchability.R`, `setup_movement.R`, `setup_recruitment.R`, `utils_setup.R` | `diag_retrospective.R`, `model_objective.R`, `model_projection.R`, `setup_mapping.R`, `sim_dsem.R`, `sim_setup.R` |
| `setup_fishery_catch.R` | `do_catch_par_mapping`, `do_dmr_dev_mapping`, `do_Fdev_rho_mapping`, `do_Fmort_mapping`, `Setup_Mod_Catch_and_F` | `setup_checks.R`, `setup_mapping.R`, `utils_setup.R`, `utils_year_fleet_spec.R` |  |
| `setup_fishery_comps.R` | `Setup_Mod_Discard_Comps`, `Setup_Mod_FishIdx_and_Comps` | `setup_caal.R`, `setup_checks.R`, `setup_mapping.R`, `utils_setup.R`, `utils_year_fleet_spec.R` |  |
| `setup_fishery_selectivity.R` | `Setup_Mod_Fishsel_and_Q`, `Setup_Mod_Retsel` | `setup_catchability.R`, `setup_checks.R`, `setup_mapping.R`, `utils_math.R`, `utils_setup.R` |  |
| `setup_mapping.R` | `at_age_block_complete`, `at_age_n_obs_ages`, `at_age_n_sexes`, `at_age_sigma_spec`, `build_pe_map`, `build_shared_spec_map`, `check_at_age_read`, `check_at_age_shape`, `check_fleet_spec_length`, `check_spec_map_identifiable`, `do_age_corr_setup`, `do_at_age_data_setup`, `do_at_age_like_setup`, `do_at_age_type_setup`, `do_comp_corr_pars_mapping`, `do_comp_theta_mapping`, `do_fixed_sel_pars_mapping`, `do_key_mapping`, `do_q_mapping`, `do_sel_devs_mapping`, `do_sel_pe_pars_mapping`, `do_sigmaIdx_mapping`, `get_first_row_on_par`, `get_par_map_numbers`, `get_prior_jacobian_rows`, `sel_has_data`, `sync_dev_map_data` | `model_lik_at_age.R`, `setup_catchability.R`, `setup_dsem.R`, `utils_setup.R`, `utils_year_fleet_spec.R` | `diag_jitter.R`, `diag_likelihood_profile.R`, `model_fit.R`, `setup_biologicals.R`, `setup_catchability.R`, `setup_fishery_catch.R`, `setup_fishery_comps.R`, `setup_fishery_selectivity.R`, `setup_movement.R`, `setup_recruitment.R`, `setup_sim_fleets.R`, `setup_survey_comps.R`, `setup_survey_selectivity.R`, `utils_setup.R` |
| `setup_movement.R` | `do_move_pars_mapping`, `do_move_re_mapping`, `get_yr_varying_pref_terms`, `make_move_steps`, `move_dim_blocks`, `Setup_Mod_Movement` | `model_movement.R`, `setup_checks.R`, `setup_mapping.R`, `utils_setup.R` | `setup_dsem.R`, `utils_setup.R` |
| `setup_projection.R` | `Setup_Mod_Projection` | `refpts_main.R`, `utils_setup.R` |  |
| `setup_recruitment.R` | `do_h_mapping`, `do_InitDevs_mapping`, `do_rec_region_prop_mapping`, `do_rec_seas_prop_mapping`, `do_RecDevs_mapping`, `do_RecDevs_rho_mapping`, `do_sexratio_pars_mapping`, `do_sigmaR_mapping`, `do_stray_rate_mapping`, `get_rec_bias_ramp`, `read_init_devs_options`, `read_sim_init_devs_options`, `Setup_Mod_Rec`, `setup_rec_pop_prop_devs`, `setup_rec_seas_prop_devs`, `Setup_Sim_Rec`, `setup_sim_rec_pop_prop_devs`, `setup_sim_rec_seas_prop_devs` | `setup_catchability.R`, `setup_checks.R`, `setup_mapping.R`, `utils_setup.R` | `model_objective.R`, `setup_dsem.R`, `sim_closed_loop.R`, `sim_self_test.R` |
| `setup_sim_containers.R` | `Setup_Sim_Containers` | nothing | `sim_closed_loop.R`, `sim_self_test.R` |
| `setup_sim_fleets.R` | `Setup_Sim_Fishing`, `Setup_Sim_Survey` | `setup_checks.R`, `setup_mapping.R`, `sim_observations.R`, `utils_setup.R`, `utils_year_fleet_spec.R` | `sim_closed_loop.R`, `sim_self_test.R` |
| `setup_survey_comps.R` | `Setup_Mod_SrvIdx_and_Comps` | `setup_caal.R`, `setup_checks.R`, `setup_mapping.R`, `utils_setup.R`, `utils_year_fleet_spec.R` |  |
| `setup_survey_selectivity.R` | `Setup_Mod_Srvsel_and_Q` | `setup_catchability.R`, `setup_checks.R`, `setup_mapping.R`, `utils_math.R`, `utils_setup.R` |  |
| `setup_tagging.R` | `default_tag_release_platform`, `do_conv_tag_event_mapping`, `do_conv_tag_fish_reporting_pars_mapping`, `do_conv_tag_theta_mapping`, `recycle_tag_event_par`, `Setup_Mod_Tagging`, `Setup_Sim_Tagging` | `setup_checks.R`, `utils_setup.R` | `sim_closed_loop.R`, `sim_self_test.R`, `utils_setup.R` |
| `setup_weighting.R` | `Setup_Mod_Weighting` | `utils_setup.R` |  |

#### Objective function and its modules

| Script | Defines | Calls into | Called from |
|----|----|----|----|
| `model_biomass.R` | `biom_at_spawn`, `compute_biom_y`, `spawn_move_on` | `model_transition.R` | `model_population_dynamics.R`, `model_recruitment.R`, `projection.R`, `refpts_msy.R`, `refpts_spr.R`, `sim_population.R` |
| `model_distributions.R` | `build_idx_sd`, `combine_idx_sd`, `dbeta_symmetric`, `ddirichlet`, `ddirmult`, `dlogistnormal`, `dnbinom_robust_noint`, `dpois_noint`, `eval_index_osa_nLL`, `get_at_age_2dar1_nLL`, `get_at_age_nLL`, `get_beta_scaled_pars`, `get_discard_pred`, `get_fish_idx_seas_wt`, `get_index_nLL`, `get_index_regional_nLL`, `get_logistnormal_miss0_nLL`, `get_seas_pred`, `get_seas_pred_pop` | `utils_math.R` | `model_lik_at_age.R`, `model_lik_comps.R`, `model_lik_tags.R`, `model_objective.R`, `model_obs_fishery_survey.R`, `model_priors_penalties.R`, `sim_observations.R` |
| `model_fit.R` | `check_fit_tape_settings`, `cmb`, `fit_model`, `fit_provenance` | `setup_mapping.R`, `utils_postfit.R`, `utils_setup.R` | `diag_francis.R`, `diag_jitter.R`, `diag_likelihood_profile.R`, `diag_retrospective.R`, `refpts_main.R`, `sim_self_test.R` |
| `model_growth.R` | `get_alk`, `Get_Growth`, `get_growth_pars_year`, `Get_Growth_Year`, `get_laa_curve`, `get_selected_waa`, `grow_increment`, `growth_containers`, `growth_fill_year`, `growth_laa_at`, `growth_len_mid`, `growth_selected_waa_year`, `growth_start_state`, `growth_take_year`, `plus_group_size` | nothing | `model_objective.R`, `model_population_dynamics.R`, `model_projection.R`, `sim_biologicals.R`, `sim_fleet_devs.R` |
| `model_init_naa.R` | `Get_Init_NAA` | `model_recruitment.R`, `model_transition.R`, `utils_setup.R` | `model_objective.R`, `sim_population.R` |
| `model_lik_at_age.R` | `at_age_obs_sd`, `at_age_split`, `get_at_age_obs_prediction`, `get_at_age_prediction`, `get_at_age_source_nLL`, `is_identity_ageing_error`, `prep_at_age_obs` | `model_distributions.R`, `utils_math.R` | `diag_osa_residuals.R`, `model_objective.R`, `plot_figures_tables.R`, `setup_mapping.R`, `sim_observations.R` |
| `model_lik_caal.R` | `caal_sum_pop`, `caal_sum_pop_len`, `eval_caal_osa`, `Get_CAAL_Likelihoods`, `pack_caal_osa` | `model_lik_comps.R` | `diag_osa_residuals.R`, `model_objective.R` |
| `model_lik_comps.R` | `comp_mltnml_term`, `eval_comp_osa`, `eval_comp_source_osa`, `Get_Comp_Likelihoods`, `Get_Comp_Likelihoods_OSA`, `get_comp_source_nLL`, `get_seas_comp_exp`, `pack_comp_osa`, `pack_comp_source_osa` | `model_distributions.R`, `model_osa.R`, `utils_math.R`, `utils_setup.R` | `diag_osa_residuals.R`, `model_lik_caal.R`, `model_objective.R` |
| `model_lik_tags.R` | `eval_tag_osa`, `get_conv_tag_likelihoods`, `pack_tag_osa`, `pool_conv_tag_recap`, `tag_fam_of`, `tag_grid` | `model_distributions.R`, `model_osa.R`, `projection_constraints.R` | `diag_osa_residuals.R`, `model_objective.R` |
| `model_movement.R` | `get_ctmc_bound_form`, `Get_Movement`, `get_movement_dp_design_matrix` | `utils_math.R` | `model_objective.R`, `setup_movement.R` |
| `model_objective.R` | `SPoRC_rtmb` | `model_distributions.R`, `model_growth.R`, `model_init_naa.R`, `model_lik_at_age.R`, `model_lik_caal.R`, `model_lik_comps.R`, `model_lik_tags.R`, `model_movement.R`, `model_obs_fishery_survey.R`, `model_obs_tagging.R`, `model_osa.R`, `model_population_dynamics.R`, `model_precision.R`, `model_priors_penalties.R`, `model_projection.R`, `model_recruitment.R`, `model_selectivity.R`, `setup_dsem.R`, `setup_recruitment.R`, `utils_setup.R` |  |
| `model_obs_fishery_survey.R` | `get_blocked_analytic_q`, `get_fishery_observation_model`, `get_survey_observation_model` | `model_distributions.R`, `model_transition.R` | `model_objective.R` |
| `model_obs_tagging.R` | `end_tag_cohort_season`, `get_tag_cohorts_at_liberty`, `get_tag_mort`, `get_tag_shed_group`, `get_tagging_observation_model`, `move_tag_cohorts`, `move_tag_stack`, `release_conv_tag_attr`, `start_tag_cohort_season` | `model_transition.R`, `projection_constraints.R` | `model_objective.R`, `sim_observations.R` |
| `model_osa.R` | `ddirmult_osa`, `dmultinom_osa`, `osa_dbetabinom`, `osa_extract_cdf`, `osa_extract_keep`, `osa_extract_values`, `osa_extract_x`, `osa_order`, `osa_pbetabinom`, `osa_pbinom`, `osa_squeeze` | nothing | `model_lik_comps.R`, `model_lik_tags.R`, `model_objective.R` |
| `model_population_dynamics.R` | `compute_mortality_year`, `get_population_projection` | `model_biomass.R`, `model_growth.R`, `model_recruitment.R`, `model_selectivity.R`, `model_transition.R` | `model_objective.R` |
| `model_precision.R` | `Get_3d_precision`, `get_dsem_arrow_values`, `get_dsem_cov_mean`, `get_dsem_grid`, `get_dsem_margvar`, `get_dsem_matrices`, `get_dsem_nLL`, `get_dsem_obs_nLL`, `get_dsem_Q_oo`, `get_dsem_solve_mat`, `pack_dsem_cov_osa`, `set_dsem_solved_cells` | nothing | `diag_dsem.R`, `diag_osa_residuals.R`, `model_objective.R`, `model_priors_penalties.R`, `model_projection.R`, `plot_dsem.R`, `setup_dsem.R`, `sim_biologicals.R`, `sim_dsem.R`, `sim_naa_state.R` |
| `model_priors_penalties.R` | `ctmc_year_fractions`, `dev_own_mean`, `dev_share_weights`, `Get_annual_dev_PE_nLL`, `get_dev_pe_nLL`, `get_dmr_penalty`, `Get_Fdev_PE_loglik`, `get_init_devs_penalty`, `Get_move_PE_loglik`, `get_movement_dirichlet_prior`, `Get_NAA_state_penalty`, `get_natmort_prior`, `Get_PE_loglik`, `get_q_prior`, `get_r0_prior`, `get_rec_devs_penalty`, `get_rec_level_penalty`, `get_recruitment_penalty`, `get_recruitment_proportion_priors`, `get_selex_fixed_penalty`, `get_selex_prior`, `Get_Selex_Smoothness_Penalty`, `get_sr_penalty`, `get_steepness_prior`, `get_tagrep_prior`, `penalize_naa_age_year`, `rec_dev_year_weights`, `sel_devs_by_unit` | `model_distributions.R`, `model_precision.R`, `projection_constraints.R`, `utils_math.R` | `model_objective.R`, `model_projection.R`, `sim_population.R`, `sim_self_test.R` |
| `model_projection.R` | `average_proj_years`, `avg_over_years`, `extended_proj_years`, `get_internal_projection`, `get_proj_cohort_growth`, `get_proj_cohort_growth_year`, `get_proj_naa_devs`, `get_proj_rec_dev_center`, `get_proj_rec_devs`, `get_proj_sel_and_waa`, `get_proj_sel_at_age`, `get_refpts_tape`, `hcr_threshold`, `refine_refpt_log_F`, `solve_refpt_tape` | `model_growth.R`, `model_precision.R`, `model_priors_penalties.R`, `model_recruitment.R`, `model_selectivity.R`, `projection_constraints.R`, `projection.R`, `refpts_main.R`, `refpts_msy.R`, `setup_dsem.R`, `utils_math.R` | `model_objective.R`, `model_recruitment.R`, `plot_figures_tables.R`, `projection.R`, `refpts_yield.R` |
| `model_recruitment.R` | `add_rec_prop_devs`, `avg_rec_seas_prop`, `Get_Det_Recruitment`, `Get_SBPR_Table`, `get_settle_scale` | `model_biomass.R`, `model_projection.R`, `model_transition.R` | `model_init_naa.R`, `model_objective.R`, `model_population_dynamics.R`, `model_projection.R`, `plot_figures_tables.R`, `projection.R`, `refpts_main.R`, `refpts_msy.R`, `refpts_spr.R`, `refpts_yield.R`, `sim_closed_loop.R`, `sim_population.R`, `sim_setup.R` |
| `model_selectivity.R` | `get_ret_at_age`, `Get_Selex`, `Get_Selex_Array`, `sel_par_dev` | nothing | `model_objective.R`, `model_population_dynamics.R`, `model_projection.R`, `sim_biologicals.R`, `sim_fleet_devs.R` |
| `model_transition.R` | `advance_seas`, `build_seas_operator`, `catch_at_age`, `integrate_seas_abundance`, `seas_operator_and_integral`, `spawn_state`, `survey_state` | `utils_math.R` | `model_biomass.R`, `model_init_naa.R`, `model_obs_fishery_survey.R`, `model_obs_tagging.R`, `model_population_dynamics.R`, `model_recruitment.R`, `projection.R`, `refpts_main.R`, `refpts_msy.R`, `refpts_spr.R`, `refpts_yield.R`, `sim_closed_loop.R`, `sim_observations.R`, `sim_population.R` |

#### Reference points and projection

| Script | Defines | Calls into | Called from |
|----|----|----|----|
| `projection_constraints.R` | `ad_value`, `catch_cap`, `catch_stability`, `constrain_proj_F`, `constraint_year_value` | `projection.R` | `model_lik_tags.R`, `model_obs_tagging.R`, `model_priors_penalties.R`, `model_projection.R`, `projection.R`, `refpts_main.R`, `refpts_msy.R`, `refpts_yield.R` |
| `projection.R` | `bind_proj_SSB`, `build_proj_F`, `Do_Population_Projection`, `proj_catch_at_F`, `proj_target_catch`, `refine_proj_F_catch`, `run_proj_year`, `solve_log_catch_newton`, `solve_proj_F_catch`, `solve_proj_year_F`, `split_seas_fleet_F` | `model_biomass.R`, `model_projection.R`, `model_recruitment.R`, `model_transition.R`, `projection_constraints.R`, `refpts_main.R`, `sim_random_variates.R`, `utils_setup.R` | `model_projection.R`, `plot_figures_tables.R`, `projection_constraints.R`, `sim_closed_loop.R` |
| `refpts_main.R` | `build_plus_group_T`, `check_msy_rec_model`, `get_F_split`, `Get_Reference_Points`, `optim_ref_pts`, `search_log_F`, `solve_plus_group` | `model_fit.R`, `model_recruitment.R`, `model_transition.R`, `projection_constraints.R`, `refpts_msy.R`, `utils_setup.R` | `model_projection.R`, `plot_figures_tables.R`, `projection.R`, `refpts_msy.R`, `refpts_spr.R`, `setup_projection.R`, `sim_closed_loop.R` |
| `refpts_msy.R` | `equil_rec_phi`, `equil_rec_ssb`, `equil_rec_ssb_deriv`, `get_curve_SB0`, `global_Fmsy`, `global_Fmsy_quantities`, `local_Fmsy_multipop`, `local_Fmsy_multipop_quantities`, `local_Fmsy_sglpop`, `local_Fmsy_sglpop_quantities`, `single_region_Fmsy`, `single_region_Fmsy_quantities`, `solve_equil_rec` | `model_biomass.R`, `model_recruitment.R`, `model_transition.R`, `projection_constraints.R`, `refpts_main.R`, `refpts_yield.R`, `utils_setup.R` | `model_projection.R`, `refpts_main.R` |
| `refpts_spr.R` | `global_SPR`, `global_SPR_quantities`, `single_region_SPR`, `single_region_SPR_quantities` | `model_biomass.R`, `model_recruitment.R`, `model_transition.R`, `refpts_main.R`, `utils_setup.R` |  |
| `refpts_uncertainty.R` | `eval_refpt_log_quantities`, `flatten_refpt`, `Get_Reference_Point_Uncertainty`, `refpt_draw_devs`, `refpt_par_cov` | nothing |  |
| `refpts_yield.R` | `get_equilibrium_landings` | `model_projection.R`, `model_recruitment.R`, `model_transition.R`, `projection_constraints.R` | `refpts_msy.R` |

#### Operating model

| Script | Defines | Calls into | Called from |
|----|----|----|----|
| `sim_biologicals.R` | `advance_sim_growth_year`, `derive_sim_growth`, `derive_sim_movement`, `draw_growth_pe_surface`, `draw_sim_growth_devs`, `draw_sim_move_devs`, `match_model_args`, `Setup_Sim_Growth_RE`, `Setup_Sim_Movement`, `sim_growth_args`, `sim_growth_devs`, `sim_growth_length_sel`, `sim_map_over_years`, `sim_move_setting`, `take_sim_growth_years` | `model_growth.R`, `model_precision.R`, `model_selectivity.R`, `sim_naa_state.R`, `utils_math.R`, `utils_setup.R` | `plot_figures_tables.R`, `sim_closed_loop.R`, `sim_dsem.R`, `sim_fleet_devs.R`, `sim_population.R`, `sim_self_test.R`, `sim_setup.R` |
| `sim_catchability.R` | `check_q_dsem_drawable`, `draw_sim_q_devs`, `Setup_Sim_q_devs`, `split_reported_q` | `setup_catchability.R` | `sim_closed_loop.R`, `sim_dsem.R`, `sim_population.R`, `sim_self_test.R`, `sim_setup.R` |
| `sim_closed_loop.R` | `catch_to_F_om`, `condition_closed_loop_simulations`, `get_closed_loop_reference_points`, `om_season_catch`, `solve_om_season_F` | `model_recruitment.R`, `model_transition.R`, `projection.R`, `refpts_main.R`, `setup_biologicals.R`, `setup_dimensions.R`, `setup_recruitment.R`, `setup_sim_containers.R`, `setup_sim_fleets.R`, `setup_tagging.R`, `sim_biologicals.R`, `sim_catchability.R`, `sim_dsem.R`, `sim_fleet_devs.R`, `sim_naa_state.R`, `sim_population.R`, `sim_self_test.R`, `sim_setup.R`, `utils_math.R`, `utils_postfit.R`, `utils_setup.R` |  |
| `sim_dsem.R` | `draw_dsem_conditional`, `draw_dsem_cov_obs`, `draw_dsem_recursive`, `draw_dsem_sim`, `draw_tweedie`, `get_dsem_conditional`, `scratch_dsem_fit`, `Setup_Sim_DSEM` | `model_precision.R`, `setup_catchability.R`, `setup_dsem.R`, `sim_biologicals.R`, `sim_catchability.R`, `utils_setup.R` | `sim_closed_loop.R`, `sim_self_test.R`, `sim_setup.R` |
| `sim_fleet_devs.R` | `draw_F_dev_series`, `draw_sel_dev_surface`, `draw_sel_devs_past_fit`, `draw_sim_fleet_devs`, `extend_devs_past_fit`, `pe_pars_at_weight`, `Setup_Sim_Fleet_Devs`, `sim_sel_at_length`, `sim_selex_args` | `model_growth.R`, `model_selectivity.R`, `sim_biologicals.R`, `utils_math.R` | `sim_closed_loop.R`, `sim_self_test.R`, `sim_setup.R` |
| `sim_naa_state.R` | `color_naa_dim`, `draw_naa_innovations`, `naa_eta_from_fit`, `naa_process_from_fit`, `Setup_Sim_NAA_state` | `model_precision.R`, `utils_math.R`, `utils_setup.R` | `sim_biologicals.R`, `sim_closed_loop.R`, `sim_population.R`, `sim_self_test.R` |
| `sim_observations.R` | `at_age_cell_std_resid`, `at_age_quantity`, `build_idx_factor`, `collapse_seas_discards`, `collapse_seas_obs`, `cov_to_factor`, `draw_at_age_sources`, `draw_index_obs`, `draw_sim_at_age_corr`, `draw_sim_idx_mvn`, `generate_fishery_catch_comp_idx`, `generate_fishery_conv_tags_recap`, `generate_survey_comp_idx`, `marginalize_conv_fish_tags`, `predict_sim_fish_iss_fmort`, `redraw_year_total_comps`, `release_conv_tags`, `resolve_idx_factor`, `seas_agg_season`, `sim_at_age_cell`, `sim_discard_waa`, `simulate_caal`, `simulate_comps`, `simulate_conv_tag_fish_recaptures`, `store_at_age_cell`, `year_discard_total` | `model_distributions.R`, `model_lik_at_age.R`, `model_obs_tagging.R`, `model_transition.R`, `sim_random_variates.R`, `utils_math.R`, `utils_setup.R` | `setup_sim_fleets.R`, `sim_population.R`, `sim_setup.R` |
| `sim_population.R` | `apply_pop_dy`, `compute_biom_y_sim`, `draw_sim_rec_devs`, `generate_initial_age_structure`, `generate_recruitment`, `get_fit_rec_devs_draws`, `init_devs_past_fit`, `rec_devs_past_fit`, `run_annual_cycle`, `sim_det_recruitment`, `Simulate_Pop_Static` | `model_biomass.R`, `model_init_naa.R`, `model_priors_penalties.R`, `model_recruitment.R`, `model_transition.R`, `sim_biologicals.R`, `sim_catchability.R`, `sim_naa_state.R`, `sim_observations.R`, `sim_setup.R`, `utils_math.R` | `sim_closed_loop.R`, `sim_self_test.R` |
| `sim_random_variates.R` | `comp_corr_natural`, `rdirM`, `rinvgauss_rec`, `rlogistnormal` | `utils_math.R` | `projection.R`, `sim_observations.R` |
| `sim_self_test.R` | `beta_mode_at`, `bind_sims`, `dirichlet_mode_at`, `fill_failed_replicates`, `make_data_perfect`, `om_truth`, `seas_agg_slot_list`, `self_test_priors`, `self_test_refit_inputs`, `sim_draw_views`, `simulation_data_to_SPoRC`, `simulation_self_test`, `warn_R0_ref_block_om` | `model_fit.R`, `model_priors_penalties.R`, `setup_biologicals.R`, `setup_dimensions.R`, `setup_recruitment.R`, `setup_sim_containers.R`, `setup_sim_fleets.R`, `setup_tagging.R`, `sim_biologicals.R`, `sim_catchability.R`, `sim_dsem.R`, `sim_fleet_devs.R`, `sim_naa_state.R`, `sim_population.R`, `sim_setup.R`, `utils_math.R`, `utils_postfit.R`, `utils_setup.R` | `sim_closed_loop.R` |
| `sim_setup.R` | `draw_sim_normals`, `draw_sim_rec_pop_prop_devs`, `draw_sim_rec_seas_prop_devs`, `get_rec_prop_model_name`, `get_sim_rec_pop_prop`, `get_sim_rec_pop_scale`, `get_sim_rec_seas_prop`, `Setup_sim_env` | `model_recruitment.R`, `setup_dsem.R`, `sim_biologicals.R`, `sim_catchability.R`, `sim_dsem.R`, `sim_fleet_devs.R`, `sim_observations.R`, `utils_setup.R` | `sim_closed_loop.R`, `sim_population.R`, `sim_self_test.R` |

#### Diagnostics

| Script | Defines | Calls into | Called from |
|----|----|----|----|
| `diag_dsem.R` | `dsem_estimates`, `dsem_total_effect`, `get_dsem_total_effect` | `model_precision.R` |  |
| `diag_fits.R` | `get_caal_fits`, `get_caal_prop`, `get_comp_prop`, `get_idx_fits`, `Restrc_Comps` | `utils_setup.R` | `diag_francis.R`, `plot_figures_tables.R` |
| `diag_francis.R` | `do_francis_reweighting`, `get_francis_weights`, `get_francis_weights_caal`, `run_francis`, `safe_inv_var` | `diag_fits.R`, `model_fit.R` | `diag_retrospective.R` |
| `diag_jitter.R` | `do_jitter`, `jitter_start_values` | `model_fit.R`, `setup_mapping.R` |  |
| `diag_likelihood_profile.R` | `build_profile_map`, `check_analytic_q`, `check_profile_mirrors`, `check_profile_random`, `do_likelihood_profile`, `weight_over_ages` | `model_fit.R`, `setup_mapping.R`, `utils_setup.R` |  |
| `diag_osa_residuals.R` | `comp_osa_field_map`, `get_osa`, `index_osa_field_map`, `osa_count_support`, `osa_default_bins`, `osa_discrete_method`, `osa_keep_subset`, `osa_one_step_predict`, `plot_resids`, `run_external_comp_osa`, `run_internal_caal_osa`, `run_internal_comp_osa`, `run_internal_dsem_osa`, `run_internal_index_osa`, `run_internal_tag_osa`, `validate_osa_method` | `model_lik_at_age.R`, `model_lik_caal.R`, `model_lik_comps.R`, `model_lik_tags.R`, `model_precision.R`, `utils_setup.R` | `utils_s3_methods.R` |
| `diag_retrospective.R` | `do_retrospective`, `get_retrospective_relative_difference`, `peel_map`, `peel_year_dim`, `truncate_idx_cov`, `truncate_yr` | `diag_francis.R`, `model_fit.R`, `setup_dsem.R`, `utils_setup.R` | `plot_figures_tables.R` |
| `diag_runs_test.R` | `do_runs_test` | nothing |  |

#### Plotting

| Script | Defines | Calls into | Called from |
|----|----|----|----|
| `plot_dsem.R` | `plot_dsem_dag` | `model_precision.R` |  |
| `plot_figures_tables.R` | `get_at_age_fits_plot`, `get_biological_plot`, `get_catch_fits_plot`, `get_data_fitted_plot`, `get_idx_fits_plot`, `get_key_quants`, `get_nLL_plot`, `get_retrospective_plot`, `get_selex_plot`, `get_ts_plot`, `plot_all_basic`, `theme_sablefish` | `diag_fits.R`, `diag_retrospective.R`, `model_lik_at_age.R`, `model_projection.R`, `model_recruitment.R`, `projection.R`, `refpts_main.R`, `sim_biologicals.R`, `utils_setup.R` | `utils_s3_methods.R` |

#### Shared helpers

| Script | Defines | Calls into | Called from |
|----|----|----|----|
| `utils_dim_labels.R` | `label_dims` | nothing | `utils_s3_methods.R` |
| `utils_math.R` | `ar1_precision`, `build_us_chol`, `build_us_corr`, `get_AR1_CorrMat`, `get_Constant_CorrMat`, `get_logistN_Sigma`, `Get_Natural_Cubic_Spline_Weights`, `mat_exp`, `rho_trans`, `rmvnorm_prec` | nothing | `model_distributions.R`, `model_lik_at_age.R`, `model_lik_comps.R`, `model_movement.R`, `model_priors_penalties.R`, `model_projection.R`, `model_transition.R`, `setup_fishery_selectivity.R`, `setup_survey_selectivity.R`, `sim_biologicals.R`, `sim_closed_loop.R`, `sim_fleet_devs.R`, `sim_naa_state.R`, `sim_observations.R`, `sim_population.R`, `sim_random_variates.R`, `sim_self_test.R` |
| `utils_option_reference.R` | `option_reference`, `rd_argument_text`, `rd_database` | nothing |  |
| `utils_postfit.R` | `get_model_rep_from_mcmc`, `get_optim_param_list`, `get_par_est_info`, `marg_AIC`, `post_optim_sanity_checks` | nothing | `model_fit.R`, `sim_closed_loop.R`, `sim_self_test.R` |
| `utils_s3_methods.R` | `as.data.frame.sporc_fit`, `coef.sporc_fit`, `confint.sporc_fit`, `logLik.sporc_fit`, `plot.sporc_fit`, `plot.sporc_osa`, `plot.sporc_retro`, `print.sporc_fit`, `summary.sporc_fit`, `vcov.sporc_fit` | `diag_osa_residuals.R`, `plot_figures_tables.R`, `utils_dim_labels.R` |  |
| `utils_setup.R` | `assign_sel_block`, `bins_or_null`, `check_bin_map`, `check_caal_len_bin_map`, `check_comp_bins_min`, `check_comp_like_type`, `check_par_map_lengths`, `check_sim_2d_comp`, `collapse_natmort_annual`, `collect_message`, `convert_to_name`, `convert_to_numeric`, `drop_empty_fitted_blocks`, `expand_fleet_ageing_error`, `expand_natmort_seasons`, `extend_years`, `fill_optional_modules`, `fleet_ageing_error`, `fleet_bins_or_null`, `keep_tag_cohorts`, `keep_tag_cohorts_peel`, `len_bin_labels`, `maintain_backwards_compatibility`, `obs_bin_count`, `obs_len_bins`, `parse_bin_subset`, `parse_comp_bins`, `parse_idx_cov`, `resolve_sel_pen_wts`, `resync_fitted_blocks`, `safe_extract`, `seed_dbnrml_peak`, `set_data_indicator_unused`, `setup_dbnrml_raw`, `setup_dbnrml_startbin`, `setup_sel_bin_devs`, `setup_sel_devs_form`, `setup_sel_mean_std`, `setup_sel_norm_bins`, `setup_sel_sex_offset`, `setup_sel_zero_ages`, `setup_sel_zero_bins`, `sim_at_age_corr_setup`, `store_idx_sigma`, `store_seas_agg_slot`, `truncate_years`, `unused_at_age_on_obs_ages`, `use_starting_value`, `validate_selex_penalty`, `validate_selex_prior_types` | `setup_mapping.R`, `setup_movement.R`, `setup_tagging.R` | `diag_fits.R`, `diag_likelihood_profile.R`, `diag_osa_residuals.R`, `diag_retrospective.R`, `model_fit.R`, `model_init_naa.R`, `model_lik_comps.R`, `model_objective.R`, `plot_figures_tables.R`, `projection.R`, `refpts_main.R`, `refpts_msy.R`, `refpts_spr.R`, `setup_biologicals.R`, `setup_caal.R`, `setup_catchability.R`, `setup_dimensions.R`, `setup_dsem.R`, `setup_fishery_catch.R`, `setup_fishery_comps.R`, `setup_fishery_selectivity.R`, `setup_mapping.R`, `setup_movement.R`, `setup_projection.R`, `setup_recruitment.R`, `setup_sim_fleets.R`, `setup_survey_comps.R`, `setup_survey_selectivity.R`, `setup_tagging.R`, `setup_weighting.R`, `sim_biologicals.R`, `sim_closed_loop.R`, `sim_dsem.R`, `sim_naa_state.R`, `sim_observations.R`, `sim_self_test.R`, `sim_setup.R` |
| `utils_year_fleet_spec.R` | `at_age_type_matrix`, `check_agg_comp_regions`, `check_seas_agg_use`, `parse_seas_agg_spec`, `parse_year_fleet_spec` | nothing | `setup_fishery_catch.R`, `setup_fishery_comps.R`, `setup_mapping.R`, `setup_sim_fleets.R`, `setup_survey_comps.R` |

#### Package data

| Script                 | Defines              | Calls into | Called from |
|------------------------|----------------------|------------|-------------|
| `data_documentation.R` | (documentation only) | nothing    |             |

## Module walkthroughs

The file map above shows which files call each other, but not why a
module is split into the functions it has, which is more important when
adding to one. In the following, we walk through two modules (growth and
selectivity) as examples, and most other `model_*.R` and `setup_*.R`
files follow the same structure.

### Growth

Growth is the mean length (and its variability) at age, computed from up
to six parameters (`L1`, `L2`, `K`, `CV1`, `CV2`, and `rho` under the
Richards form), and is used to build the size-age transition matrix used
by length compositions, conditional age-at-length observations, and
length-based selectivity.

    Setup_Mod_Biologicals()                                    [setup_biologicals.R]
      validates growth_model/growth_tv_model/growth_semipar, populates $data and $par
      -> do_growth_mapping()                                    [setup_biologicals.R]
           builds $map for ln_growth_pars, ln_growth_devs, ln_growth_semipar_devs
            |
            v
    SPoRC_rtmb()                                                [model_objective.R]
           pulls growth's ~20 arguments out of the RTMB frame by name
      -> growth_tv_type == "curve": Get_Growth() builds every year up front
                                                                    [model_growth.R]
         growth_tv_type == "cohort": one year at a time, from inside the
                                      population's year-by-year loop, because the
                                      plus group's size depends on how many old vs.
                                      really-old fish are alive THAT year, which
                                      growth cannot know in advance
           -> Get_Growth_Year()                                    [model_growth.R]
                builds this year's growth, given the population's numbers at age
           -> growth_take_year()                                   [model_growth.R]
                copies that year's growth into the objective's own arrays
           -> mortality_year()                                     [model_objective.R]
                rebuilds that year's fishing/total mortality; only actually
                changes anything for a length-based gear, whose age-specific
                selectivity is read off growth's key, but runs every year
                regardless rather than special-casing age-based gears out
      -> (both) growth_selected_waa_year()                        [model_growth.R]
           called from the objective's mortality_year step, once per year, only for
           fleets flagged fish_waa_selected / srv_waa_selected, and once more for the
           weight of the discarded fish when a fleet also retains at length
      -> ### Growth (Process Error): Get_PE_loglik()          [model_priors_penalties.R]
           penalizes ln_growth_devs and ln_growth_semipar_devs under the process
           they are supposed to follow, the same function selectivity uses

| Function | Why it is a separate function |
|----|----|
| [`get_laa_curve()`](https://chengmatt.github.io/SPoRC/dev/reference/get_laa_curve.md) | The closed-form curve: mean length and its variability at a vector of ages, from the six parameters alone. It has no years, fleets, or cohorts, so `test-model_growth.R` can test it directly against the von Bertalanffy and Richards formulas without building a model. |
| [`growth_start_state()`](https://chengmatt.github.io/SPoRC/dev/reference/growth_start_state.md) | The starting state for a year: [`get_laa_curve()`](https://chengmatt.github.io/SPoRC/dev/reference/get_laa_curve.md) at every integer age, with the plus group adjusted. Both `growth_tv_type` options need the same initial state in year 1, so it is a separate function rather than repeated in [`Get_Growth()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md) and [`Get_Growth_Year()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth_Year.md). |
| [`growth_laa_at()`](https://chengmatt.github.io/SPoRC/dev/reference/growth_laa_at.md) | Computes length at age at one elapsed time `e` within a year. Under `"curve"` growth, every age is [`get_laa_curve()`](https://chengmatt.github.io/SPoRC/dev/reference/get_laa_curve.md) at its real age, while under `"cohort"` growth, ages that were already projected have a length history that the closed form does not account for, so they grow from `L_beg` with [`grow_increment()`](https://chengmatt.github.io/SPoRC/dev/reference/grow_increment.md) instead. This is one function with a `cohort` switch rather than two, since everything else in it (the plus group, the CV, the semi-parametric deviations) is the same for both. |
| [`grow_increment()`](https://chengmatt.github.io/SPoRC/dev/reference/grow_increment.md) | Grows a length forward by `e` given `K`, `Linf`, and `rho`, with no dependence on ages, `A1`, or `A2`. It is used both for a fleet’s timing within a year (`growth_laa_at`) and for advancing a cohort a full year (`Get_Growth_Year`), which is why it is not written into either. |
| [`growth_fill_year()`](https://chengmatt.github.io/SPoRC/dev/reference/growth_fill_year.md) | Computes mean length at age and the age-length key for one year, at each time of year the model needs them (mid-season for the fishery, the survey timing `t_srv` for each survey, and the spawning time). Used by both [`Get_Growth()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md) and [`Get_Growth_Year()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth_Year.md). |
| [`plus_group_size()`](https://chengmatt.github.io/SPoRC/dev/reference/plus_group_size.md) | Computes the mean length of the plus group as a survivorship-weighted mixture. It is kept out of [`get_laa_curve()`](https://chengmatt.github.io/SPoRC/dev/reference/get_laa_curve.md) since it needs `Linf`, the last-age value of the curve, and the `growth_plus_group` flag, while [`get_laa_curve()`](https://chengmatt.github.io/SPoRC/dev/reference/get_laa_curve.md) only computes the curve. |
| [`get_growth_pars_year()`](https://chengmatt.github.io/SPoRC/dev/reference/get_growth_pars_year.md) | Applies a year’s time-varying deviations (log or logit link) to the base parameters before anything else is computed, so [`growth_start_state()`](https://chengmatt.github.io/SPoRC/dev/reference/growth_start_state.md), [`growth_laa_at()`](https://chengmatt.github.io/SPoRC/dev/reference/growth_laa_at.md), and [`growth_fill_year()`](https://chengmatt.github.io/SPoRC/dev/reference/growth_fill_year.md) only see that year’s parameters and do not need to know about the deviations. |
| [`do_growth_mapping()`](https://chengmatt.github.io/SPoRC/dev/reference/do_growth_mapping.md) | On the setup side, builds every growth map (parameters, time-varying deviations, semi-parametric deviations) in one place. It is called from the `# Mapping Options` section of [`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md) next to [`do_natmort_mapping()`](https://chengmatt.github.io/SPoRC/dev/reference/do_natmort_mapping.md), so that [`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md) itself only checks inputs and calls mapping functions, like every other `Setup_Mod_*` function. |

Note that growth is only computed within the population loop (one year
at a time) because of the plus group. Under `growth_tv_type = "cohort"`,
the mean size of the plus group is a mixture of fish that were already
in the plus group and fish that just entered it, weighted by their
abundance, which is only known once the population loop reaches that
year. This is the case regardless of selectivity, since a model with
age-based selectivity still needs growth for weight-at-age, spawning
biomass, and length compositions. Under `growth_tv_type = "curve"`,
there is no length history from year to year, so growth is computed for
every year before the population loop starts.

Separately, recomputing that year’s mortality along with growth is
needed for length-based selectivity.
[`get_population_projection()`](https://chengmatt.github.io/SPoRC/dev/reference/get_population_projection.md)
(in `model_population_dynamics.R`) takes an argument that allows it to
call a function from the objective once a year, which
`model_objective.R` uses to compute growth for that year, store the
results, and recompute that year’s fishing and total mortality before
the population loop continues. This last step only changes anything when
a fleet’s selectivity is defined on length rather than age, since that
is the only case where a fleet’s age-based selectivity is derived from
the age-length key and so changes whenever growth does. Under age-based
selectivity, recomputing leaves mortality unchanged, but the code does
not distinguish between the two cases, since repeating the calculation
is cheap and avoids a second, more complicated code path.

### Selectivity (fishery, retention, survey)

A model has up to three types of selectivity: fishery, retention (the
fraction of the fishery catch that is kept rather than discarded), and
survey. All three are set up and computed by the same code, which is run
three times with a short label (`"fish"`, `"ret"`, `"srv"`) indicating
which number of fleets and which set of inputs to use. Thus, retention
setup
([`Setup_Mod_Retsel()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Retsel.md))
calls the same functions as fishery setup
([`Setup_Mod_Fishsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md)).

    Setup_Mod_Fishsel_and_Q()/Setup_Mod_Retsel()/Setup_Mod_Srvsel_and_Q()
                                                  [setup_fishery_selectivity.R / setup_survey_selectivity.R]
      validate blocks, functional form per block, time-varying spec
      -> do_fixed_sel_pars_mapping(..., "fish"/"ret"/"srv")            [setup_mapping.R]
           maps the block-level functional-form parameters (b50, slope, double normal's 6, ...)
      -> do_sel_pe_pars_mapping(..., "fish"/"ret"/"srv")                [setup_mapping.R]
           maps the process-error settings for whichever time-varying form is chosen
      -> do_sel_devs_mapping(..., "fish"/"ret"/"srv")                   [setup_mapping.R]
           maps the year-by-year deviations themselves
            |
            v
    SPoRC_rtmb()                                                      [model_objective.R]
      ## Selectivity: Get_Selex_Array(), once for each of the three     [model_selectivity.R]
           works out which block and which deviation applies to a given
           region/year/fleet, then hands the actual math off to:
        -> Get_Selex()                                                 [model_selectivity.R]
             given one set of parameters and a vector of bins, the selectivity at
             each bin; knows nothing about years, blocks, or fleets
      ### Selectivity (Penalty): Get_PE_loglik(), once for each of the three
                                                                    [model_priors_penalties.R]
           penalizes the year-by-year deviations under whatever process they are
           supposed to follow (iid, random walk, ...); the same
           penalty function growth uses
      ### Selectivity Smoothness (Penalty)                             [model_objective.R]
           a separate penalty just for the bicubic spline form, since a smooth
           surface is not "deviations from a base curve" the way the others are
      ### Selectivity (Prior) / Parameter Centering (Penalty)
        -> get_selex_prior() / get_selex_fixed_penalty()            [model_priors_penalties.R]

| Function | Why it is a separate function |
|----|----|
| [`do_fixed_sel_pars_mapping()`](https://chengmatt.github.io/SPoRC/dev/reference/do_fixed_sel_pars_mapping.md), [`do_sel_pe_pars_mapping()`](https://chengmatt.github.io/SPoRC/dev/reference/do_sel_pe_pars_mapping.md), [`do_sel_devs_mapping()`](https://chengmatt.github.io/SPoRC/dev/reference/do_sel_devs_mapping.md) | Three separate functions, since a fleet can specify each part independently: the parameters of the curve, whether and how it varies over time, and the deviations themselves. For example, a fleet might fix the curve with no deviations, allow it to vary over time with fixed process parameters, or estimate both. Keeping the three separate means the sharing options of each do not need to be reconciled with the other two within a single function. |
| [`Get_Selex_Array()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex_Array.md) | The only function that deals with time blocks, annual deviations, and the number of fleets. Determines which block and deviation apply to a given region, year, and fleet, and then calls [`Get_Selex()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex.md). |
| [`Get_Selex()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex.md) | Computes selectivity at a vector of bins for one functional form and its parameters. Since it does not deal with years, blocks, or fleets, `test-model_selectivity.R` can check every functional form directly against its formula without building a model, while [`Get_Selex_Array()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex_Array.md) handles the blocks, years, and fleets. |
| [`Get_PE_loglik()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_PE_loglik.md) | Found in `model_priors_penalties.R` rather than `model_selectivity.R` or `model_growth.R`, since it does not depend on which process calls it. Given a deviation array, its map, and the process it follows (iid, random walk, …), it computes the penalty for that array. Thus, growth and selectivity call the same function with the same five arguments. |

### Other modules

The setup side of this structure is used throughout the package, where
every `Setup_Mod_*` function ends by passing its parameter blocks to one
or more `do_*_mapping` helper functions (e.g.,
[`do_RecDevs_mapping()`](https://chengmatt.github.io/SPoRC/dev/reference/do_RecDevs_mapping.md)
for recruitment,
[`do_conv_tag_fish_reporting_pars_mapping()`](https://chengmatt.github.io/SPoRC/dev/reference/do_conv_tag_fish_reporting_pars_mapping.md)
for tagging).

However, penalties are not as uniform. Annual deviations for growth and
selectivity both use
[`Get_PE_loglik()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_PE_loglik.md),
while movement deviations (`move_devs`) have their own penalty function,
[`Get_move_PE_loglik()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_move_PE_loglik.md)
(also in `model_priors_penalties.R`), since a movement deviation depends
on which regions are adjacent and the type of movement model used,
neither of which
[`Get_PE_loglik()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_PE_loglik.md)
takes as arguments. The tag reporting rate is a single estimated rate
rather than something that varies by year or bin, so it has a prior
([`get_tagrep_prior()`](https://chengmatt.github.io/SPoRC/dev/reference/get_tagrep_prior.md))
instead of a deviation penalty. Thus, when adding a new time-varying
process, one should check which of these three cases it falls under, and
whether it fits the five arguments of
[`Get_PE_loglik()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_PE_loglik.md)
or needs its own function (as movement does).

## How the code is layered

The code is structured as follows and interacts in a hopefully intuitive
fashion. Reading it as layers, lowest first:

1.  `utils_math.R`, `utils_setup.R`, `utils_postfit.R`,
    `setup_checks.R`, `model_transition.R`, `model_distributions.R`,
    `model_osa.R`, `model_precision.R`. These call nothing else in the
    package.
2.  The model modules (`model_recruitment.R`, `model_biomass.R`,
    `model_init_naa.R`, `model_movement.R`, `model_selectivity.R`,
    `model_obs_*.R`, `model_lik_*.R`, `model_priors_penalties.R`,
    `model_population_dynamics.R`).
3.  `model_objective.R`, which only calls functions in layer 2.
4.  The post-fit and simulation functions: reference points,
    projections, diagnostics, plotting, and the operating model.

## Tests

About half the test files in `tests/testthat/` use the same prefixes as
`R/`, so the tests for a given file are listed next to each other. The
rest are named for the type of check (`selftest_`, `regression_`) or the
feature (`dsem_`, `naa_state_`), so that the name describes what is
being tested rather than which stock the test uses. The table below
groups the files by the part of the model they cover, while
[Testing](https://chengmatt.github.io/SPoRC/dev/articles/testing.md)
lists every file, what it checks, and which ones to run when a file in
`R/` changes.

| Area | Files | What it covers |
|----|----|----|
| Bridges and refits | 23 | Bridges that evaluate a case study at the original assessment’s estimate, and refits compared with an earlier fit |
| Self tests | 33 | Simulate then refit: the estimates recover the values the data were simulated from |
| Operating model | 32 | The operating model’s draws and inputs, and its agreement with the estimation model |
| Closed loop | 10 | Conditioning closed loop simulations on a fitted model and running them |
| Reference points | 28 | SPR and MSY solvers, one file per spatial structure |
| Projections | 21 | Forward projection off a fitted model |
| Diagnostics | 27 | Post fit diagnostics: retrospectives, OSA residuals, profiles, jitter and runs tests |
| Fitting | 8 | [`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md): the Newton steps, the `sdreport` checks, the tape settings and the `sporc_fit` methods |
| dsem | 27 | Dynamic structural equation models for the process deviations |
| State-space numbers at age | 7 | Numbers at age as random effects |
| Setup, mapping and utilities | 37 | Input building: the `map` factor builders, the `Setup_Mod_*` validation, and shared numerical helpers |
| Package upkeep | 5 | The reference index, the option reference, vignette calls and replaced dependencies stay in step with the code |
| Model components and whole-model checks | 125 | One objective function module each (selectivity, movement, transition, observation models, likelihoods, distributions), and checks across the whole objective |

That is 383 test files in total.

Two groups of tests should be noted. The `test-regression_*` files
compare whole models with known answers (the bridges with the original
assessment at its own estimates, and the refits with an earlier `SPoRC`
fit), and are the most likely to catch an unintended change in the
objective function. The `test-integration_move_timing_*` files are the
strictest checks on `model_transition.R` and everything that uses it,
and check that the reference points, the projection, and the operating
model all agree under each movement timing, to a tolerance that would
catch a mistake in the order of operations.

## Extending the model

Adding a new process, fleet type, or data source generally involves the
following steps:

1.  Setup: add or extend a `Setup_Mod_*` function to accept the new
    specification, check it, and add the results to `input_list$data`,
    `$par`, and `$map`. If parameters need to be fixed or shared, add a
    `do_*_mapping` helper function in the same file, or use the shared
    functions in `setup_mapping.R` if the pattern already exists.
2.  Objective: add a `## Section` in `model_objective.R` that uses the
    new inputs and contributes to `jnll` or `nll`. Place it in the
    section it belongs to (transformations, observation models, or
    likelihoods and priors) rather than at the end. If the calculation
    is more than a few lines, move it into a `model_*.R` file instead of
    adding it to the objective function directly.
3.  Simulation: if the process should be simulated, add the matching
    `Setup_Sim_*` inputs and the simulation code in `sim_population.R`
    or `sim_observations.R`.
4.  Post-fit: provide derived outputs through a `Get_*` function if
    other code needs to use them, and through `plot_figures_tables.R` or
    `diag_fits.R` if they need to be plotted.
5.  Tests: add a test for the feature, and check whether the regression
    tests need updated reference values.
6.  Vignettes: if the feature is used directly by users, document it in
    the relevant lettered vignette rather than only in code comments.

For branch naming, running tests locally, and opening a pull request,
see the
[Contributing](https://chengmatt.github.io/SPoRC/dev/articles/contributing.md)
guide.
