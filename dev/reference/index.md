# Package index

## Model Setup

Functions for setting up a `SPoRC` model

- [`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md)
  : Set up biological inputs for the estimation model
- [`Setup_Mod_Catch_and_F()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md)
  : Set up catch, discards and fishing mortality for the estimation
  model
- [`Setup_Mod_FishIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md)
  : Set up fishery indices and composition data
- [`Setup_Mod_Fishsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md)
  : Set up fishery selectivity, retention and catchability for the
  estimation model
- [`Setup_Mod_Movement()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md)
  : Set up movement among regions
- [`Setup_Mod_Weighting()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
  : Set likelihood and penalty weights for the estimation model
- [`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md)
  : Set up recruitment dynamics for the estimation model Set up
  recruitment dynamics for the estimation model
- [`Setup_Mod_SrvIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md)
  : Set up survey indices and composition data
- [`Setup_Mod_Srvsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md)
  : Set up survey selectivity and catchability
- [`Setup_Mod_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md)
  : Set up conventional tagging for the estimation model
- [`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md)
  : Set up dimensions for the estimation model
- [`Setup_Mod_DSEM()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)
  : Set up a dynamic structural equation model on deviation processes
- [`Setup_Mod_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Projection.md)
  : Set up a projection inside the estimation model
- [`read_dsem_arrows()`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md)
  : Read dsem arrow and lag notation
- [`dsem_series()`](https://chengmatt.github.io/SPoRC/dev/reference/dsem_series.md)
  : Get the names of the deviation series a dsem can link
- [`dsem_estimates()`](https://chengmatt.github.io/SPoRC/dev/reference/dsem_estimates.md)
  : Get a table of dsem arrow estimates
- [`dsem_total_effect()`](https://chengmatt.github.io/SPoRC/dev/reference/dsem_total_effect.md)
  : Get the total effect of each dsem series on the others

## Reference Points and Projections

Functions for deriving reference points and catch projections

- [`Do_Population_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md)
  : Do population projections
- [`Get_Reference_Points()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md)
  : Get fishing and biological reference points
- [`Get_Reference_Point_Uncertainty()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Point_Uncertainty.md)
  : Confidence intervals for reference points
- [`get_key_quants()`](https://chengmatt.github.io/SPoRC/dev/reference/get_key_quants.md)
  : Get key quantities from a short projection
- [`catch_cap()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_cap.md)
  : Cap the catch in a projection
- [`catch_stability()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_stability.md)
  : Keep the catch in a projection within a band of last year's catch
- [`ad_value()`](https://chengmatt.github.io/SPoRC/dev/reference/ad_value.md)
  : Get the plain values of model quantities
- [`hcr_threshold()`](https://chengmatt.github.io/SPoRC/dev/reference/hcr_threshold.md)
  : Threshold harvest control rule

## Simulation Setup

Functions for setting up simulations

- [`Setup_Sim_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Biologicals.md)
  : Set up biological inputs for the operating model
- [`Setup_Sim_Containers()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Containers.md)
  : Set up containers for the operating model
- [`Setup_Sim_Fishing()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fishing.md)
  : Set up fishery inputs for the operating model
- [`Setup_Sim_Fleet_Devs()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fleet_Devs.md)
  : Set up fleet deviations for the operating model
- [`Setup_Sim_Growth_RE()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Growth_RE.md)
  : Set up growth deviations for the operating model
- [`Setup_Sim_Movement()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Movement.md)
  : Set up movement deviations for the operating model
- [`Setup_Sim_NAA_state()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_NAA_state.md)
  : Set up state-space numbers at age in the operating model
- [`Setup_Sim_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md)
  : Set up recruitment dynamics for the operating model
- [`Setup_Sim_Survey()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Survey.md)
  : Set up survey inputs for the operating model
- [`Setup_Sim_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Tagging.md)
  : Set up conventional tagging for the operating model
- [`Setup_Sim_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md)
  : Set up dimensions for the operating model
- [`Setup_Sim_DSEM()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_DSEM.md)
  : Set up dsem series in the operating model
- [`Setup_Sim_q_devs()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_q_devs.md)
  : Set up catchability deviations for the operating model
- [`Setup_sim_env()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md)
  : Set up the simulation environment
- [`run_annual_cycle()`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md)
  : Run the annual cycle for a year
- [`Simulate_Pop_Static()`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md)
  : Simulate a population without feedback
- [`simulation_self_test()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md)
  : Conduct a simulation self-test
- [`simulation_data_to_SPoRC()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_data_to_SPoRC.md)
  : Extract simulated data into SPoRC estimation model format

## Closed-Loop Simulation

Functions for setting up and running closed-loop population simulations

- [`condition_closed_loop_simulations()`](https://chengmatt.github.io/SPoRC/dev/reference/condition_closed_loop_simulations.md)
  : Set up the simulation list for closed-loop simulations
- [`get_closed_loop_reference_points()`](https://chengmatt.github.io/SPoRC/dev/reference/get_closed_loop_reference_points.md)
  : Get reference points in a closed-loop simulation
- [`catch_to_F_om()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_to_F_om.md)
  : Convert catch advice to fishing mortality in the operating model

## Francis Reweighting

Functions for setting up Francis Reweighting

- [`run_francis()`](https://chengmatt.github.io/SPoRC/dev/reference/run_francis.md)
  : Run iterative Francis reweighting
- [`do_francis_reweighting()`](https://chengmatt.github.io/SPoRC/dev/reference/do_francis_reweighting.md)
  : Get Francis weights

## Model Diagnostics

Functions for model diagnostics

- [`do_jitter()`](https://chengmatt.github.io/SPoRC/dev/reference/do_jitter.md)
  : Run a jitter analysis
- [`do_retrospective()`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md)
  : Run a retrospective analysis
- [`get_retrospective_relative_difference()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_relative_difference.md)
  : Get relative differences from the terminal year of a retrospective
  analysis
- [`do_runs_test()`](https://chengmatt.github.io/SPoRC/dev/reference/do_runs_test.md)
  : Runs test for residual randomness
- [`get_idx_fits()`](https://chengmatt.github.io/SPoRC/dev/reference/get_idx_fits.md)
  : Extract index fits
- [`get_comp_prop()`](https://chengmatt.github.io/SPoRC/dev/reference/get_comp_prop.md)
  : Get observed and predicted composition proportions
- [`get_caal_fits()`](https://chengmatt.github.io/SPoRC/dev/reference/get_caal_fits.md)
  : Get conditional age-at-length fits as mean age within each length
  bin
- [`get_osa()`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md)
  : Compute one-step-ahead residuals
- [`plot_resids()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_resids.md)
  [`plot(`*`<sporc_osa>`*`)`](https://chengmatt.github.io/SPoRC/dev/reference/plot_resids.md)
  : Plot OSA residuals
- [`get_nLL_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_nLL_plot.md)
  : Plot negative log likelihood components across models
- [`get_idx_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_idx_fits_plot.md)
  : Plot index fits across models
- [`get_catch_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_catch_fits_plot.md)
  : Plot catch and discard fits across models
- [`get_at_age_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_at_age_fits_plot.md)
  : Plot at-age observation fits across models
- [`get_retrospective_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_plot.md)
  [`plot(`*`<sporc_retro>`*`)`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_plot.md)
  : Plot a retrospective analysis
- [`do_likelihood_profile()`](https://chengmatt.github.io/SPoRC/dev/reference/do_likelihood_profile.md)
  : Run a likelihood profile
- [`get_model_rep_from_mcmc()`](https://chengmatt.github.io/SPoRC/dev/reference/get_model_rep_from_mcmc.md)
  : Get report quantities from MCMC posterior draws
- [`marg_AIC()`](https://chengmatt.github.io/SPoRC/dev/reference/marg_AIC.md)
  : Compute marginal AIC

## Utility

Functions for convenience

- [`fit_model()`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md)
  : Fit a SPoRC RTMB model
- [`print(`*`<sporc_fit>`*`)`](https://chengmatt.github.io/SPoRC/dev/reference/sporc_fit.md)
  [`summary(`*`<sporc_fit>`*`)`](https://chengmatt.github.io/SPoRC/dev/reference/sporc_fit.md)
  [`logLik(`*`<sporc_fit>`*`)`](https://chengmatt.github.io/SPoRC/dev/reference/sporc_fit.md)
  [`coef(`*`<sporc_fit>`*`)`](https://chengmatt.github.io/SPoRC/dev/reference/sporc_fit.md)
  [`vcov(`*`<sporc_fit>`*`)`](https://chengmatt.github.io/SPoRC/dev/reference/sporc_fit.md)
  [`confint(`*`<sporc_fit>`*`)`](https://chengmatt.github.io/SPoRC/dev/reference/sporc_fit.md)
  [`as.data.frame(`*`<sporc_fit>`*`)`](https://chengmatt.github.io/SPoRC/dev/reference/sporc_fit.md)
  [`plot(`*`<sporc_fit>`*`)`](https://chengmatt.github.io/SPoRC/dev/reference/sporc_fit.md)
  : Print, summarize, compare and plot a fitted SPoRC model
- [`option_reference()`](https://chengmatt.github.io/SPoRC/dev/reference/option_reference.md)
  : List every argument of the model setup functions
- [`set_data_indicator_unused()`](https://chengmatt.github.io/SPoRC/dev/reference/set_data_indicator_unused.md)
  : Turn off data in some years
- [`post_optim_sanity_checks()`](https://chengmatt.github.io/SPoRC/dev/reference/post_optim_sanity_checks.md)
  : Run convergence checks on a fitted SPoRC model
- [`get_par_est_info()`](https://chengmatt.github.io/SPoRC/dev/reference/get_par_est_info.md)
  : Tabulate parameter estimates from a fitted SPoRC model
- [`label_dims()`](https://chengmatt.github.io/SPoRC/dev/reference/label_dims.md)
  : Label the dimensions of a report, parameter list or data list
- [`rho_trans()`](https://chengmatt.github.io/SPoRC/dev/reference/rho_trans.md)
  : Transform a real value to a correlation in (-1, 1)
- [`get_logistN_Sigma()`](https://chengmatt.github.io/SPoRC/dev/reference/get_logistN_Sigma.md)
  : Build the logistic normal covariance matrix
- [`rmvnorm_prec()`](https://chengmatt.github.io/SPoRC/dev/reference/rmvnorm_prec.md)
  : Simulate from a multivariate normal given its precision matrix

## Plotting

Functions for plotting

- [`get_ts_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_ts_plot.md)
  : Plot time series across models
- [`get_selex_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_selex_plot.md)
  : Plot fishery and survey selectivity across models
- [`get_biological_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_biological_plot.md)
  : Plot biological inputs across models
- [`get_data_fitted_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_data_fitted_plot.md)
  : Plot the data fitted to across models
- [`plot_all_basic()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_all_basic.md)
  : Plot all basic quantities to a PDF
- [`plot_dsem_dag()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_dsem_dag.md)
  : Plot a dsem as a graph of its arrows
- [`theme_sablefish()`](https://chengmatt.github.io/SPoRC/dev/reference/theme_sablefish.md)
  : ggplot2 theme for SPoRC plots

## Data

Assessment data inputs provided by SPoRC

- [`sgl_rg_sable_data`](https://chengmatt.github.io/SPoRC/dev/reference/sgl_rg_sable_data.md)
  : Sablefish data for single region case study
- [`mlt_rg_sable_data`](https://chengmatt.github.io/SPoRC/dev/reference/mlt_rg_sable_data.md)
  : Sablefish data for multi region (5 area) case study
- [`three_rg_sable_data`](https://chengmatt.github.io/SPoRC/dev/reference/three_rg_sable_data.md)
  : Sablefish data for multi region (3 area) case study
- [`sgl_rg_ebswp_data`](https://chengmatt.github.io/SPoRC/dev/reference/sgl_rg_ebswp_data.md)
  : EBS Walleye Pollock data for single region case study
- [`sgl_rg_ebswp_m26_data`](https://chengmatt.github.io/SPoRC/dev/reference/sgl_rg_ebswp_m26_data.md)
  : EBS walleye pollock data for the Rceattle case study
- [`sgl_rg_dusky_data`](https://chengmatt.github.io/SPoRC/dev/reference/sgl_rg_dusky_data.md)
  : Dusky data for single region assessment case study
- [`sgl_rg_goa_nork_data`](https://chengmatt.github.io/SPoRC/dev/reference/sgl_rg_goa_nork_data.md)
  : GOA northern rockfish data for single region case study
- [`sgl_rg_bsai_nork_data`](https://chengmatt.github.io/SPoRC/dev/reference/sgl_rg_bsai_nork_data.md)
  : BSAI northern rockfish data for single region case study
- [`sgl_rg_bsai_pop_data`](https://chengmatt.github.io/SPoRC/dev/reference/sgl_rg_bsai_pop_data.md)
  : BSAI Pacific ocean perch data for single region case study
- [`sgl_rg_bsai_atka_data`](https://chengmatt.github.io/SPoRC/dev/reference/sgl_rg_bsai_atka_data.md)
  : BSAI Atka mackerel data for single region case study
- [`sgl_rg_wc_sablefish_data`](https://chengmatt.github.io/SPoRC/dev/reference/sgl_rg_wc_sablefish_data.md)
  : West Coast sablefish data for single region case study
- [`sgl_rg_bsai_nrs_data`](https://chengmatt.github.io/SPoRC/dev/reference/sgl_rg_bsai_nrs_data.md)
  : BSAI northern rock sole data for single region assessment case study
- [`sgl_rg_rebs_data`](https://chengmatt.github.io/SPoRC/dev/reference/sgl_rg_rebs_data.md)
  : BSAI blackspotted and rougheye rockfish data for single region case
  study
- [`mlt_rg_goa_rex_data`](https://chengmatt.github.io/SPoRC/dev/reference/mlt_rg_goa_rex_data.md)
  : GOA rex sole bridge data (Model 25.1)
- [`sgl_rg_ebs_pcod_data`](https://chengmatt.github.io/SPoRC/dev/reference/sgl_rg_ebs_pcod_data.md)
  : EBS Pacific cod bridge data (Model 24.1)
- [`sgl_rg_neacod_data`](https://chengmatt.github.io/SPoRC/dev/reference/sgl_rg_neacod_data.md)
  : Northeast Arctic cod data for the SAM case study
- [`sgl_rg_goa_pollock_data`](https://chengmatt.github.io/SPoRC/dev/reference/sgl_rg_goa_pollock_data.md)
  : Gulf of Alaska walleye pollock data for the Rceattle case study
- [`sgl_rg_nsei_sablefish_data`](https://chengmatt.github.io/SPoRC/dev/reference/sgl_rg_nsei_sablefish_data.md)
  : Northern Southeast Inside sablefish data for the TMB case study

## Fitted Model Objects

Fitted model output provided by SPoRC

- [`sgl_rg_sable_rep`](https://chengmatt.github.io/SPoRC/dev/reference/sgl_rg_sable_rep.md)
  : Sablefish report for single region case study
- [`mlt_rg_sable_rep`](https://chengmatt.github.io/SPoRC/dev/reference/mlt_rg_sable_rep.md)
  : Sablefish report for 5 region case study
- [`three_rg_sable_rep`](https://chengmatt.github.io/SPoRC/dev/reference/three_rg_sable_rep.md)
  : Sablefish report for 3 region case study
- [`dusky_rtmb_model`](https://chengmatt.github.io/SPoRC/dev/reference/dusky_rtmb_model.md)
  : Dusky model outputs from single region model
