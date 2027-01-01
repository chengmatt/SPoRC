# Testing

The purpose of this vignette is to describe the tests in `SPoRC`,
including what each one checks, what type of check it is, and what needs
to be updated when a part of the package changes. How the code is
organized is covered in
[Architecture](https://chengmatt.github.io/SPoRC/dev/articles/architecture.md),
while branching and CI are covered in
[Contributing](https://chengmatt.github.io/SPoRC/dev/articles/contributing.md).

The tests are in `tests/testthat/`, which has two types of files. The
`test-*.R` files contain the tests, while the `helper-*.R` files contain
test setups shared by several tests (e.g., a small model with every data
source turned on, or a case study rebuilt from another platform). Every
helper file is sourced by testthat before a test file is run, so a
function defined in a helper file can be called from any test.

## Running the tests

The tests call internal functions (e.g., `SPoRC:::Get_Selex`), so they
should be run against the source code rather than the installed package
(which can be several versions behind). First, let us load the source
code from the package folder:

``` r

pkgload::load_all(".")
```

Then, we can run all the tests, one file, or every file whose name
matches a pattern:

``` r

testthat::test_dir("tests/testthat")
testthat::test_file("tests/testthat/test-model_selectivity.R")
testthat::test_dir("tests/testthat", filter = "refpts_")
```

Note that
[`devtools::test()`](https://devtools.r-lib.org/reference/test.html)
does the first two steps in one call. Additionally, `filter` is a
regular expression matched against the file path with `.R` removed, so
`filter = "selftest"` runs every self test and `filter = "_hand$"` runs
every hand calculation.

Most files finish in a few seconds. The slower ones fit a model many
times or project a stock for hundreds of years (the self tests, the
refits of the case studies, the closed loop simulations, and the
reference point checks that project to equilibrium). Several self tests
call `skip_on_cran()`, and tests that need a suggested package (`dsem`,
`compResidual`, `mvtnorm`, `igraph`, `pkgdown`) are skipped when it is
not installed. Thus, a test that needs a package must have it listed
under `Suggests` in `DESCRIPTION` and check for it with
`skip_if_not_installed()`, otherwise it will pass locally but fail on
CI.

Note that a failing
[`testthat::test_file()`](https://testthat.r-lib.org/reference/test_file.html)
run writes the failing code to `tests/testthat/_problems/`, which should
be deleted once the failure is understood.

## Kinds of tests

Every test compares output from the package with an expected answer.
When a test fails, the first question is where that expected answer came
from, since that indicates how much it can be trusted. Thus, in this
section, we group the tests by the source of the expected answer rather
than by the part of the model they cover (the full list of files,
grouped by part of the model, is at the end).

### Calculations written out separately

Here, the expected answer is calculated separately from the package
code, either by hand from the equations in
[`vignette("c_model_equations")`](https://chengmatt.github.io/SPoRC/dev/articles/c_model_equations.md),
as a closed form, or by brute force (e.g., following a cohort for
several hundred years rather than using the plus group formula). Since
the two calculations share no code, these are the strongest checks in
the package. A failure indicates that the model computes something other
than what its equations say, or that the equations are wrong. Most of
these files end in `_hand` or `_brute_force`.

- `test-equation_handwrite.R`, with `helper-equation_handwrite.R`: the
  projection and plus group, the Baranov catch equation, spawning and
  total biomass, selectivity, and the multinomial and lognormal
  likelihoods, each written from the equations vignette.
- `test-projection_hand.R`, `test-spawning_biomass_hand.R`,
  `test-tag_season_steps_hand.R`, `test-selex_double_normal_hand.R` and
  the other `_hand` files: one quantity each, calculated by hand on a
  model where every dimension has a different length, so that a swapped
  index will be caught.
- `test-refpts_brute_force.R`, `test-sbpr_brute_force.R`,
  `test-init_naa_brute_force.R`: reference points, spawning biomass per
  recruit and the initial age structure against long runs of the
  population.
- `test-model_population_dynamics.R` and `test-model_distributions.R`:
  one year of the dynamics written as arithmetic, and each density
  against its closed form.

### Two routes that must agree

Here, the same quantity is computed in two different ways within the
package, and the answers must match (usually to 1e-8 or closer). A
failure indicates that the two no longer agree, but not which one is
wrong.

- The same population described differently:
  `test-collapse_equivalence.R` (a model split across identical regions,
  sexes, seasons, or fleets is the same as a model with one of each),
  `test-fleet_order_same_model.R`, `test-region_sex_order_same_model.R`,
  `test-scale_R0_population.R`, `test-blocks_equal_values_constant.R`
  and `test-retention_discard_reductions.R`.
- The objective against itself: `test-gradient_consistency.R` (the
  gradient against finite differences),
  `test-lik_missing_year_own_component.R`, and
  `test-model_objective_jnll_decomposition.R` with
  `expect_jnLL_decomposes()` (the joint negative log likelihood is the
  weighted sum of the components the model reports).
- The operating model against the estimation model:
  `test-sim_om_em_lockstep.R` and
  `test-integration_move_timing_om_em_parity.R`. At the fitted
  parameters, with no error simulated, every true state and observation
  in the operating model must equal the estimation model’s prediction.
- Projections and reference points: the `test-projection_internal*.R`
  files (the projection inside the model against
  [`Do_Population_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md)),
  `test-projection_reproduces_next_model_year.R`,
  `test-projection_same_as_longer_model.R` (a projection against the
  same model run for more years), `test-refpts_invariants.R`,
  `test-projection_equilibrium.R`, and the `test-refpts_mlt_rg_*.R`
  files, where a long projection must reach the reference points.
- One-step-ahead residuals: `test-diag_osa_internal_consistency.R`
  checks that the one-step-ahead path evaluates the ordinary composition
  likelihood up to a constant.

### Another implementation

The expected answer comes from another model or package.

- The bridges (`test-regression_*_bridge.R`). Each rebuilds a case study
  in `SPoRC`, evaluates it at the original assessment’s estimates
  without optimizing, and compares the results with the quantities
  reported by that assessment (ADMB, Stock Synthesis, TMB, Rceattle, or
  smsR). The expected values are stored in the packaged data (e.g.,
  `sgl_rg_goa_nork_data$admb`).
- `test-model_growth_wham_parity.R` against growth in WHAM (values
  stored in `wham_growth_reference.rds`), `test-dsem_package_parity.R`
  and `test-dsem_package_parity_variance.R` against the `dsem` package,
  `test-utils_math_spline_weights.R` against
  [`stats::splinefun()`](https://rdrr.io/r/stats/splinefun.html), and
  `test-replaced_dependencies.R` against the `abind` and `randtests`
  functions that the package used to call (values stored in
  `runs_test_reference.rds`).

A failure indicates that `SPoRC` no longer reproduces a model it used to
reproduce. The other model is not always right, but it is independent,
so the difference needs to be explained.

### Recovery over replicates

Here, data are simulated from known values and the model is refit, or
draws are summarized over many replicates. These tests are subject to
sampling error, so their tolerances are wider and a rare failure can be
due to chance. Thus, they should be run over a few seeds before a
failure is investigated.

- `test-selftest_*.R` and `test-sim_selftest_*.R`: the refit recovers
  the values the data were simulated from.
- `test-score_mean_zero.R`: on data the model generated, the gradient of
  the negative log likelihood at the true values averages zero, which
  holds only for a correct density.
- `test-sim_draw_distributions.R`,
  `test-sim_growth_draw_distributions.R` and
  `test-sim_random_variates.R`: the draws from the operating model have
  the expected moments.
- `test-diag_osa_external_comps.R` and
  `test-diag_osa_dsem_calibration.R`: residuals are standard normal
  under the model that generated the data.

A failure that is repeated across seeds indicates that the operating
model and the estimation model disagree about a process, or that the
estimates are biased.

### Values stored from an earlier run

A few tests refit a model and compare spawning biomass, recruitment, or
the objective function value with values stored from an earlier `SPoRC`
run.

| File | What is stored | Bridge of the same model |
|----|----|----|
| `test-regression_dusky.R` | SSB and recruitment |  |
| `test-regression_sabie_sgl.R` | SSB and recruitment |  |
| `test-regression_sabie_three_rg.R` | SSB and recruitment |  |
| `test-regression_ebs_pollock_sgl.R` | SSB and recruitment |  |
| `test-regression_bsai_nork_sgl.R` | SSB and recruitment | `test-regression_bsai_nork_bridge.R` |
| `test-regression_bsai_pop_sgl.R` | SSB and recruitment | `test-regression_bsai_pop_bridge.R` |
| `test-regression_goa_nork_sgl.R` | SSB and recruitment | `test-regression_goa_nork_bridge.R` |
| `test-regression_rebs_sgl.R` | SSB and recruitment | `test-regression_rebs_bridge.R` |
| `test-regression_ebs_pollock_m26_sgl.R` | objective, and SSB and recruitment against Rceattle | `test-regression_ebs_pollock_m26_bridge.R` |
| `test-regression_nsei_sablefish_sgl.R` | objective, and SSB and recruitment against the TMB fit | `test-regression_nsei_sablefish_bridge.R` |
| `test-refpts_sgl_rg_spr.R` | F40% and B40% |  |

The stored values are not necessarily correct, but came from a fit that
was checked and trusted at the time, so these tests only indicate that a
fitted result has changed. Where a refit has a bridge of the same stock,
the two should be read together. If the bridge still passes and the
refit fails, the change is in the optimizer or the setup rather than in
the model equations. When one of these tests fails:

1.  First, assume that a bug was introduced, where something in the
    likelihood, population dynamics, or setup has unintentionally
    changed the fit.
2.  If the change was intended, regenerate the stored values, check that
    the new fit is reasonable, and explain why in `NEWS.md`.
3.  Do not regenerate the stored values just because the difference
    looks small, since a change of a few percent in spawning biomass is
    generally what a real bug looks like.

A failure on only one platform, in the last digit or two, is usually due
to the optimizer or the linear algebra library rather than the code, and
the tolerance should allow for this.

### Setup checks

`test-setup_*.R`, `test-setup_checks_*.R`,
`test-setup_error_messages.R`, `test-sweep_spec_maps.R` and
`test-sweep_option_wiring.R` check what the setup functions build and
which inputs they reject. Here, the expected answer is the rule itself:
which parameters are estimated under a sharing option, which inputs are
rejected, and whether the error message names the incorrect argument.
The two sweep tests read the allowed values of every `*_spec` argument,
and of every option that selects a likelihood or functional form, from
the package itself, so that an option added later is tested without the
test needing to be edited.

### Runs without error

`test-diag_postfit_dusky.R` runs every diagnostic on the packaged dusky
rockfish fit, and `test-diag_osa_plot_multifleet.R` and
`test-diag_osa_plot_pop_multisex.R` draw the residual plots for models
with several fleets, regions, and sexes. These tests catch an error or a
broken plot, but not an incorrect value.

### Package upkeep

These check the package rather than the model:

- `test-pkgdown_index.R`: every exported function and every vignette is
  listed in `_pkgdown.yml`, or the website build fails.
- `test-option_reference.R`: every argument of every `Setup_Mod_*`
  function has help text, read from `man/`, since
  [`vignette("ta_option_reference")`](https://chengmatt.github.io/SPoRC/dev/articles/ta_option_reference.md)
  is built from it.
- `test-vignette_internal_calls.R`: an evaluated vignette chunk calls
  internal functions with `SPoRC:::`, since vignettes are knitted
  against the installed package.
- `test-label_dims.R`: every reported array, parameter, and data array
  has its dimensions named in `dim_roles` (in `R/utils_dim_labels.R`),
  which
  [`label_dims()`](https://chengmatt.github.io/SPoRC/dev/reference/label_dims.md)
  reads.

## Shared test setups

Each helper file below builds something that several test files use. A
change to a helper file affects every test file in its row, so those
should be run after editing it.

| Helper | What it sets up | Used by |
|----|----|----|
| `helper-at_age` | A minimal at-age model with configurable regions, sexes, fishery fleets and ageing error. At-age data sources are stored over regions and sexes whatever a fleet reports, so those tests need a model that has them. | `test-at_age_ageing_error`, `test-at_age_dimensions`, `test-at_age_type_year_varying`, `test-selftest_at_age_draws`, `test-sim_at_age_corr` |
| `helper-blocks` | A small operating and estimation model pair for the block tests. Survey selectivity breaks at a known year, and optionally catchability steps at the same year, so a blocked process has a truth to recover. | `test-model_R0_blocks`, `test-selftest_conditioning` |
| `helper-bridge_bsai_nork` | The 2023 BSAI northern rockfish assessment (ADMB) rebuilt in SPoRC. One area, one sex, one season, ages 3-45 with a plus group reported over 3-40, lengths 15-38 cm, years 1977-2023. | `test-regression_bsai_nork_bridge`, `test-regression_bsai_nork_sgl`, `test-sim_om_em_lockstep` |
| `helper-bridge_bsai_pop` | The 2024 BSAI Pacific ocean perch assessment (ADMB) rebuilt in SPoRC. One area, one sex, one season, ages 3-46 with a plus group reported over 3-40, lengths 15-39 cm, years 1960-2024. | `test-diag_osa_statistical`, `test-regression_bsai_pop_bridge`, `test-regression_bsai_pop_sgl` |
| `helper-bridge_ebs_pcod` | The 2024 EBS Pacific cod assessment (SS3 Model 24.1) rebuilt in SPoRC. One area, one sex, one season, ages 0-20, 121 one centimeter population bins reported to 24 five centimeter bins, years 1977-2024. | 16 files, including `test-catchability_devs`, `test-diag_osa_internal_consistency`, `test-diag_retrospective_growth`, `test-diag_retrospective_projection`, `test-dsem_declaration`, `test-dsem_projection_growth`, `test-dsem_sim_derived`, `test-key_quants_projection_options` |
| `helper-bridge_ebs_pollock_m26` | To set up the September 2026 EBS pollock Model 26.0 (Rceattle) in SPoRC and start it at the Rceattle estimate | `test-regression_ebs_pollock_m26_bridge`, `test-regression_ebs_pollock_m26_sgl` |
| `helper-bridge_goa_dusky` | The 2024 GOA dusky rockfish assessment rebuilt in SPoRC. One area, one sex, one season, ages 4-33 with a plus group, lengths 21-52 cm, years 1977-2024. | 16 files, including `test-diag_osa_dsem_cov`, `test-diag_profile_random_effects`, `test-dsem_diagnostics`, `test-dsem_multi`, `test-dsem_objective`, `test-dsem_series`, `test-dsem_sim_derived`, `test-dsem_simulation` |
| `helper-bridge_goa_nork` | The 2024 GOA northern rockfish assessment (ADMB) rebuilt in SPoRC. One area, one sex, one season, ages 2-51 with a plus group reported over 2-45, lengths 15-45 cm, years 1961-2024. | `test-regression_goa_nork_bridge`, `test-regression_goa_nork_sgl` |
| `helper-bridge_goa_rex` | Model 25.1 of the 2025 GOA rex sole assessment (SS3) rebuilt in SPoRC, from dev/rex_bridge/R/build_rex_data.R. Two areas, two sexes, one season, ages 0-20 observed from 1, 29 bins from 10 to 66 cm, 1982-2024, sigmaR 0.6. | `test-diag_francis_caal`, `test-diag_osa_bin_defaults`, `test-diag_retrospective_growth`, `test-label_dims`, `test-regression_goa_rex_bridge`, `test-sim_om_em_lockstep` |
| `helper-bridge_north_sea_sandeel` | North Sea sandeel area 1r, the smsR bridge. 1983-2021, ages 0-4, two half-year seasons, one region, one sex. | `test-regression_north_sea_sandeel_bridge` |
| `helper-bridge_nsei_sablefish` | To set up the 2025 NSEI sablefish TMB model (scaa_mod_v23_Aaron2) in SPoRC, with the fishery cpue and mark-recapture as fishery indices | `test-regression_nsei_sablefish_bridge`, `test-regression_nsei_sablefish_sgl` |
| `helper-bridge_rebs` | The 2024 BSAI blackspotted and rougheye rockfish assessment (ADMB) rebuilt in SPoRC. One area, one sex, one season, ages 3-54 reported over 3-45 with 45-54 pooled, lengths 12-50 cm, years 1977-2024. | `test-regression_rebs_bridge`, `test-regression_rebs_sgl` |
| `helper-bridge_ss3_seasonal` | A simulated two area SS3 model with two seasons, rebuilt in SPoRC. Each growth pattern has recruits settling in March and in September, which are four populations on one stock-recruitment curve, and the split between them changes by year. The inputs and SS3’s fit are in ss3_yearly_split_reference.rds, from dev/ss3_seasonal_bridge. Not a stock assessment. | `test-regression_ss3_yearly_split_bridge` |
| `helper-bridge_wc_sablefish` | The 2025 West Coast sablefish assessment (SS3) rebuilt in SPoRC. One area, two sexes, one season, ages 0-70 with comps binned to 0-50, years 1890-2024, six catch fleets and four trawl surveys. | `test-regression_wc_sablefish_bridge` |
| `helper-caal_len_bin_map` | Shared routines for the conditional age-at-length row tests, with rex sole at the assessment’s estimate, its survey age-at-length summed onto coarser rows, and a map pairing adjacent model length bins. | `test-diag_osa_internal_consistency`, `test-selftest_caal_len_bin_map` |
| `helper-catchability_devs` | An operating and estimation model pair for the catchability recovery tests. Sixty years, one region, one survey, flat catchability unless a deviation process or a covariate path is asked for. | `test-catchability_conditioning`, `test-catchability_devs`, `test-selftest_conditioning`, `test-selftest_q_devs` |
| `helper-collapse` | Test setups for the collapse tests, with the same population described at two resolutions, so the finer description must reproduce the coarser one. | 9 files, including `test-catch_to_F_om_two_pop`, `test-closed_loop_conditioning`, `test-closed_loop_recruitment_by_region`, `test-collapse_equivalence`, `test-equation_handwrite`, `test-key_quants_mlt_rg`, `test-plot_tag_release_cells`, `test-refpts_rec_window` |
| `helper-dsem` | Reference density for the dsem tests, with the covariance built densely from the arrows, Sigma = (I - B)^-1 t(Gamma) Gamma (I - B)^-T, as a multivariate normal. No dgmrf. | 15 files, including `test-dsem_declaration`, `test-dsem_init_devs_margvar`, `test-dsem_moderated`, `test-dsem_naa_structure`, `test-dsem_objective`, `test-dsem_package_parity_variance`, `test-dsem_precision`, `test-dsem_projection_growth` |
| `helper-equation_handwrite` | Independent implementations of the equations in vignettes/c_model_equations.Rmd, written from the vignette rather than from R/, so the two agree only if both are right. | `test-equation_handwrite` |
| `helper-jnll_decomposition` | Every term of the joint negative log likelihood, written out separately from the sum in model_objective.R, so a dropped or double counted term fails. | 35 files, including `test-diag_osa_index_sources`, `test-diag_osa_internal_discard_comps`, `test-diag_osa_internal_pop_comps_tags`, `test-diag_osa_plot_multifleet`, `test-diag_osa_plot_pop_multisex`, `test-integration_move_timing_diffusion`, `test-model_growth_semipar`, `test-model_objective_discard_pop` |
| `helper-objective_setup` | A small single-region operating model with retention and discarding, to switch on the priors, penalties and selectivity forms no other test turns on. | 35 files, including `test-closed_loop_conditioning`, `test-closed_loop_discard_mortality`, `test-closed_loop_len_sel_devs_past_fit`, `test-comp_bins_setup_integration`, `test-diag_retrospective_projection`, `test-fleet_ageing_error`, `test-growth_devs_projected_years`, `test-key_quants_growth` |
| `helper-om_em_lockstep` | The operating model a self test builds, run at a model’s current parameters and set beside the estimation model’s report there. Conditioned on the model’s own processes, every true state and observation is the prediction. | 12 files, including `test-model_movement_steps_refpts`, `test-model_unfished_equilibrium_movement`, `test-recruitment_population_deviations`, `test-recruitment_seasonal_growth`, `test-recruitment_seasonal_options`, `test-retention_at_length`, `test-selex_zero_ages`, `test-sim_naa_state_cells_only` |
| `helper-osa_consistency` | Shared routines for checking the internal one-step-ahead compositions against the ordinary likelihood, i.e. data made whole fish, so what the OSA path packs is the data itself, and the gaps between the two paths. | `test-diag_osa_internal_consistency`, `test-diag_osa_internal_discard_comps`, `test-diag_osa_internal_pop_comps_tags` |
| `helper-pop_sources` | A model with the population-specific data sources on, i.e. catch, fishery index, fishery comps, survey index and survey comps. Nothing else in the suite turns those five on together. | `test-pop_data_sources`, `test-pop_sources_likelihood_hand`, `test-sim_om_em_lockstep` |
| `helper-projection_inputs` | Post hoc projection inputs built from a data list and report, the archived builder kept as a test helper so the internal projection can be checked against Do_Population_Projection on any packaged model. Not package code. | 11 files, including `test-key_quants_two_pop_srr`, `test-projection_equilibrium`, `test-projection_internal_devs_hand`, `test-projection_internal_growth`, `test-projection_internal_naa_state`, `test-projection_internal_refpts`, `test-projection_length_selectivity`, `test-projection_reproduces_next_model_year` |
| `helper-recruitment_seasonal_options` | Models with the seasonal recruitment options on, i.e. seasonal proportions that vary by year, recruits that settle partway through a season, and several populations on one stock-recruitment curve. | `test-recruitment_population_deviations`, `test-recruitment_seasonal_options`, `test-recruitment_seasonal_projection`, `test-recruitment_seasonal_simulation` |
| `helper-refpt_projection` | Projection inputs for the reference point checks, written once so a test can say which fishing mortality it wants and nothing else. | 9 files, including `test-integration_move_timing_selftest`, `test-naa_state_projection`, `test-projection_ad_tape`, `test-projection_catch_target`, `test-projection_constraints`, `test-projection_policy_hooks`, `test-refpts_invariants`, `test-refpts_local_msy_plus_group` |
| `helper-retention_at_length` | Two regions, sexes and fleets over three seasons, where the fleets select and retain by length and growth gives the keys and weights. Shared by the tests of retention at length and of the years past the fit. | `test-closed_loop_discard_mortality`, `test-growth_devs_projected_years`, `test-key_quants_growth`, `test-projection_equilibrium`, `test-projection_length_selectivity`, `test-retention_at_length`, `test-selex_zero_ages` |
| `helper-seasonal_natmort` | Small two season OM and the EM over its data, for the seasonal M tests. One pop, region and sex, so the only thing under test is what happens within the year. | `test-logistnormal_miss0`, `test-naa_state_where`, `test-recdev_first_year_penalty`, `test-seas_aggregated_obs`, `test-seasonal_natmort`, `test-selftest_seasonal_natmort` |
| `helper-selftest_caal` | Shared routines for the conditional age-at-length self-tests. The operating model has length bins, a size-age transition built the way SS3 builds one, and a fixed number of otoliths per length bin. | `test-diag_osa_comp_support`, `test-diag_osa_internal_consistency`, `test-diag_osa_statistical`, `test-fleet_ageing_error`, `test-model_growth`, `test-selftest_caal`, `test-sim_om_em_lockstep` |
| `helper-selftest_exact_pars` | A joint self test at parameters known exactly, where a precision of 1e12 on every parameter makes each replicate’s draw the fit’s own vector to within 1e-6, so only the processes and the data are drawn fresh. | `test-selftest_growth_re`, `test-selftest_move_re`, `test-selftest_unbiased` |
| `helper-selftest_features` | Shared routines for the feature self-tests, i.e. normal/mvn index likelihoods, concentrated catchability, Ricker recruitment, and the Ricker reference point check. | `test-selftest_index_mvn`, `test-selftest_index_normal`, `test-selftest_joint_precision`, `test-selftest_joint_routing`, `test-selftest_q_concentrated`, `test-selftest_ricker_refpts_projection`, `test-sim_index_cv_corr` |
| `helper-selftest_growth_semipar` | Shared routines for the semi-parametric growth self test. Mean length at age moves by a surface set here, and the estimating model recovers it from the parametric curve. | `test-model_growth_semipar`, `test-selftest_growth_re` |
| `helper-selftest_naa_om_em` | Operating and estimation model routines for the state-space numbers at age. The operating model advances the population under a process error set here, and the estimating model recovers it from data alone with the states integrated out. | `test-closed_loop_conditioning`, `test-model_lik_comps_empty_bins`, `test-naa_state_projection`, `test-selftest_conditioning`, `test-selftest_fleet_devs`, `test-selftest_naa_closed_loop`, `test-selftest_naa_om_em`, `test-sim_om_em_lockstep` |
| `helper-selftest_naa_seasons` | Two season operating model with a known seasonal process error on the numbers at age, and the estimation model over its data. | `test-selftest_naa_seasons` |
| `helper-selftest_q_devs` | A random walk on survey catchability fitted once and reused, and the simulation list the self test passes the operating model, captured before any replicate runs. | `test-selftest_q_devs` |
| `helper-sim_year_totals` | Seasonal and population-specific models the self test, year total and lockstep tests share, i.e. totals reported once a year in the season the fit holds them in, and at-age data by population and as year totals. | `test-seas_aggregated_obs`, `test-sim_at_age_pop_seas`, `test-sim_om_em_lockstep`, `test-sim_seas_year_totals` |
| `helper-spatial_ctmc_om` | A three region CTMC operating model with everything the estimation model needs known exactly, and the matching estimation model, shared by the implicit exponential and movement deviation self tests. | 10 files, including `test-integration_move_timing_diffusion`, `test-model_movement_steps_refpts`, `test-model_movement_steps`, `test-selftest_implicit_expm_om_em`, `test-selftest_move_re`, `test-selftest_tag_platform`, `test-sim_data_tag_cohorts`, `test-sim_om_em_lockstep` |
| `helper-sr_ref_yr` | Operating and estimation model pair with time-varying weight at age, so that the year the per-recruit calculation is taken at changes S0. Flat biology gives the same phi0. | `test-selftest_sr_ref_yr` |
| `helper-sweep_setup` | Test setup for the option sweeps, i.e. one model with every data source turned on, so that an option doing nothing cannot be blamed on missing data. | 94 files, including `test-at_age_type_year_varying`, `test-biomass_maturity_one_female_share`, `test-block_numbering`, `test-blocks_equal_values_constant`, `test-closed_loop_conditioning`, `test-closed_loop_iss_f_pattern`, `test-closed_loop_naa_state_conditioning`, `test-diag_osa_dsem_calibration` |

## What to update when you change something

Some tests keep a list of what the package contains (e.g., the
likelihood components or the dimensions of every reported array), and
fail when something new is missing from it, while others store values
that need to be regenerated after an intended change. The table below
lists what to update for common changes, and which test will fail if it
is missed.

| When you | Also update | The test that fails if you do not |
|----|----|----|
| add a likelihood component (a reported `*_nLL`) | its entry in `jnLL_terms` (`helper-jnll_decomposition.R`), with its weight and how the weight applies; the components `diag_likelihood_profile.R` lists; its dimensions in `dim_roles` | `test-model_objective_jnll_decomposition.R` and every test that calls `expect_jnLL_decomposes()`, the bridges included; `test-label_dims.R` |
| report a new array, or add a parameter or a data array | its dimensions in `dim_roles` (`R/utils_dim_labels.R`); a scalar goes in `scalars` and an index vector in `index_vectors` (`test-label_dims.R`) | `test-label_dims.R` |
| add a `*_spec` argument | nothing if the sweep setup can turn it on; if it cannot, add it to `sweep_unconfigured` with the reason | `test-sweep_spec_maps.R` |
| add an option that picks a likelihood or a form (`*_LikeType`, `*_Type`, `*_type`, `*_form`) | nothing if the sweep setup reaches it; if it cannot, add it to `wiring_unconfigured` | `test-sweep_option_wiring.R` |
| add or rename a `Setup_Mod_*` argument | its `@param`, then regenerate `man/`; its section of [`vignette("t_model_options")`](https://chengmatt.github.io/SPoRC/dev/articles/t_model_options.md) | `test-option_reference.R` |
| add a data array or parameter with a year dim | [`truncate_yr()`](https://chengmatt.github.io/SPoRC/dev/reference/truncate_yr.md), and `year_axis_fields` in `test-diag_retrospective.R`; a new use flag also goes in [`set_data_indicator_unused()`](https://chengmatt.github.io/SPoRC/dev/reference/set_data_indicator_unused.md) | `test-diag_retrospective.R`, `test-utils_setup_data_indicator.R` |
| add an input the estimation model reads | its shape check in [`check_data_dimensions()`](https://chengmatt.github.io/SPoRC/dev/reference/check_data_dimensions.md), and in [`check_sim_dimensions()`](https://chengmatt.github.io/SPoRC/dev/reference/check_sim_dimensions.md) if the operating model reads it | `test-setup_checks_data_dims.R`, `test-setup_checks_sim_dims.R` |
| add a process or observation the operating model should draw | the draw in `sim_observations.R` or `sim_population.R`, the arguments in `setup_sim_fleets.R`, the containers in `setup_sim_containers.R`, both reset blocks in `sim_self_test.R`, and `sim_closed_loop.R`; a configuration that turns it on in `test-sim_om_em_lockstep.R` | `test-sim_om_em_lockstep.R`, and a self test for the new process |
| change a default | [`maintain_backwards_compatibility()`](https://chengmatt.github.io/SPoRC/dev/reference/maintain_backwards_compatibility.md), so an input list built before the change gives the same model | the tests that rebuild an older input list, for example `test-fleet_ageing_error.R`, `test-setup_rec_recdevs.R` and `test-seasonal_natmort.R` |
| change the order of mortality and movement within a season (`model_transition.R`) | nothing, but run the tests in the next column | `test-integration_move_timing_*.R`, `test-model_transition.R`, `test-tag_season_steps_hand.R`, `test-spawning_biomass_hand.R`, `test-sbpr_brute_force.R` and the `test-refpts_*.R` files |
| change an equation | [`vignette("c_model_equations")`](https://chengmatt.github.io/SPoRC/dev/articles/c_model_equations.md) and `helper-equation_handwrite.R` | `test-equation_handwrite.R` and the `_hand` tests |
| change a case study | its `helper-bridge_*.R` | its `test-regression_*_bridge.R`, and the refit of the same stock |
| change the fitted values on purpose | the stored numbers in the files listed under “Values stored from an earlier run”, with a line in `NEWS.md` saying why; the bridges should not move | those files |
| add an exported function or a vignette | `_pkgdown.yml` | `test-pkgdown_index.R` |
| call an internal function in an evaluated vignette chunk | write it as `SPoRC:::name()` | `test-vignette_internal_calls.R` |
| change [`do_runs_test()`](https://chengmatt.github.io/SPoRC/dev/reference/do_runs_test.md) or [`extend_years()`](https://chengmatt.github.io/SPoRC/dev/reference/extend_years.md) | `runs_test_reference.rds`, only if the change is intended | `test-replaced_dependencies.R` |
| change the growth module | `wham_growth_reference.rds`, only if WHAM’s growth changed, by its script in `dev/wham_growth_bridge/` | `test-model_growth_wham_parity.R` |

Note that the self tests and the lockstep test only use the operating
model through what is passed in by the setup and the self test. Thus, if
a new process is simulated but never passed in, the operating model uses
parameters that were never supplied, which the lockstep test will show.

## Which tests to run when you change a file in `R/`

Running all the tests takes a long time. The table below lists, for each
file in `R/`, how many test files run any of its lines, and up to six
test files to run first (the test files that run the most lines of that
file that few other tests run). The names are written without `test-`
and `.R`, as `filter` takes them, so

``` r

testthat::test_dir("tests/testthat", filter = "init_naa_brute_force|model_init_naa")
```

runs the first two for `model_init_naa.R`. The table was made on 3
December 2026 from one run of every test file with line coverage, so
files or tests added after that date are not included. Note that a file
that most tests run, such as `model_population_dynamics.R`, still needs
all the tests to be run before a merge.

| File in `R/` | Test files that run it | Start with |
|----|----|----|
| `diag_fits.R` | 9 | `diag_francis_caal`, `diag_postfit_dusky`, `diag_osa_internal_pop_comps_tags`, `diag_idx_fit_sd`, `diag_osa_bin_defaults`, `dsem_diagnostics` |
| `diag_francis.R` | 4 | `diag_francis_caal`, `diag_osa_internal_pop_comps_tags`, `diag_postfit_dusky`, `dsem_diagnostics` |
| `diag_jitter.R` | 4 | `diag_postfit_dusky`, `dsem_diagnostics`, `model_fit_newton_loops_zero`, `diag_jitter_start_values` |
| `diag_likelihood_profile.R` | 5 | `diag_postfit_dusky`, `dsem_diagnostics`, `diag_profile_random_effects`, `diag_profile_map_structure`, `diag_profile_analytic_q` |
| `diag_osa_residuals.R` | 13 | `diag_osa_bin_defaults`, `diag_osa_plot_multifleet`, `diag_osa_plot_pop_multisex`, `diag_osa_external_comps`, `diag_osa_internal_consistency`, `diag_osa_dsem_cov` |
| `diag_retrospective.R` | 10 | `diag_retrospective`, `diag_plot_methods`, `diag_postfit_dusky`, `naa_state_projection`, `naa_state`, `block_numbering` |
| `diag_runs_test.R` | 3 | `diag_runs_test`, `replaced_dependencies`, `diag_postfit_dusky` |
| `model_biomass.R` | 233 | `unfished_equilibrium_natal_homing`, `spawning_biomass_hand`, `integration_move_timing_diffusion`, `integration_move_timing_om_em_parity`, `integration_move_timing_selftest`, `refpts_msy_seas_yield` |
| `model_distributions.R` | 222 | `model_distributions`, `sim_om_em_lockstep`, `sweep_option_wiring`, `at_age_dimensions`, `lik_edge_cases_hand`, `logistnormal_miss0` |
| `model_fit.R` | 211 | `model_fit_tape_config`, `model_fit_sdrep_checks`, `projection_internal`, `diag_retrospective_projection`, `projection_internal_naa_state` |
| `model_growth.R` | 26 | `selftest_growth_re`, `dsem_iid_equivalence`, `diag_osa_internal_consistency`, `sim_om_em_lockstep`, `dsem_sim_derived`, `selftest_index_ages` |
| `model_init_naa.R` | 216 | `init_naa_brute_force`, `model_init_naa`, `catch_to_F_om`, `model_unfished_equilibrium_movement`, `integration_move_timing_om_em_parity`, `integration_move_timing_diffusion` |
| `model_lik_at_age.R` | 213 | `at_age_ageing_error`, `at_age_dimensions`, `lik_correlation_bias_correction_hand`, `at_age_type_year_varying`, `at_age_observations`, `sim_at_age_pop_seas` |
| `model_lik_caal.R` | 12 | `diag_osa_internal_consistency`, `diag_osa_bin_defaults`, `selftest_caal`, `caal_osa_packing_hand`, `selftest_caal_len_bin_map`, `diag_francis_caal` |
| `model_lik_comps.R` | 202 | `comp_bin_restriction`, `diag_osa_internal_consistency`, `model_lik_comps_osa`, `diag_osa_plot_multifleet`, `diag_osa_bin_defaults`, `diag_osa_internal_pop_comps_tags` |
| `model_lik_tags.R` | 11 | `model_lik_tags`, `diag_osa_internal_pop_comps_tags`, `model_lik_tags_reporting_fleets`, `regression_sabie_three_rg`, `tag_helpers_hand`, `integration_move_timing_diffusion` |
| `model_movement.R` | 216 | `model_movement`, `selftest_move_re`, `setup_movement_adjacency`, `integration_move_timing_om_em_parity`, `integration_move_timing_selftest`, `sim_om_em_lockstep` |
| `model_objective.R` | 195 | `diag_osa_internal_pop_comps_tags`, `sim_om_em_lockstep`, `diag_osa_internal_consistency`, `selftest_caal`, `model_selectivity_bicubic`, `dsem_iid_equivalence` |
| `model_obs_fishery_survey.R` | 201 | `sweep_option_wiring`, `seas_aggregated_obs`, `model_obs_catch_at_age_whole_array`, `model_obs_index_options`, `regression_ebs_pollock_bridge`, `regression_ebs_pollock_m26_bridge` |
| `model_obs_tagging.R` | 14 | `model_obs_tagging_release_attr`, `sim_om_em_tags_lockstep`, `tag_season_steps_hand`, `integration_move_timing_diffusion`, `selftest_implicit_expm_om_em`, `regression_sabie_three_rg` |
| `model_osa.R` | 19 | `model_osa_conditional`, `diag_osa_internal_consistency`, `comp_bin_restriction`, `model_lik_comps_osa`, `model_lik_tags`, `diag_osa_internal_discard_comps` |
| `model_population_dynamics.R` | 198 | `model_unfished_equilibrium_movement`, `sim_om_em_tags_lockstep`, `integration_move_timing_diffusion`, `projection_reproduces_next_model_year`, `regression_ebs_pcod_bridge`, `unfished_equilibrium_natal_homing` |
| `model_precision.R` | 38 | `dsem_package_parity_variance`, `dsem_variance_marginal`, `dsem_reduced_rank`, `dsem_moderated`, `dsem_families`, `diag_osa_dsem_cov` |
| `model_priors_penalties.R` | 210 | `prior_jacobian_hand`, `regression_ebs_pollock_bridge`, `dsem_iid_equivalence`, `regression_sabie_three_rg`, `sim_om_em_lockstep`, `regression_ebs_pollock_m26_bridge` |
| `model_projection.R` | 12 | `projection_internal_refpts`, `refpts_multi_pop_brute_force`, `projection_internal`, `projection_internal_sex_ratio`, `key_quants_projection_options`, `diag_retrospective_projection` |
| `model_recruitment.R` | 222 | `integration_move_timing_selftest`, `refpts_mlt_rg_pop_seas_local_bh_msy`, `diag_osa_internal_pop_comps_tags`, `diag_osa_plot_pop_multisex`, `refpts_mlt_rg_pop_seas_global_spr`, `refpts_multi_pop_brute_force` |
| `model_selectivity.R` | 203 | `model_selectivity_timevary`, `model_selectivity`, `selex_devs_additive`, `selex_desc_dbl_logistic`, `selex_zero_bins`, `equation_handwrite` |
| `model_transition.R` | 76 | `model_transition`, `model_transition_implicit_expm`, `integration_move_timing_selftest`, `refpts_local_msy_plus_group`, `integration_move_timing_diffusion`, `sim_om_em_tags_lockstep` |
| `plot_dsem.R` | 1 | `dsem_diagnostics` |
| `plot_figures_tables.R` | 12 | `model_fit_methods`, `diag_postfit_dusky`, `key_quants_projection_options`, `key_quants_mlt_rg`, `key_quants_t_spawn_default`, `refpts_rec_window` |
| `projection_constraints.R` | 46 | `projection_constraints`, `projection_constraints_regions_seasons`, `key_quants_projection_options`, `projection_internal`, `projection_internal_catch`, `projection_internal_refpts` |
| `projection.R` | 37 | `projection_catch_target`, `projection_internal_catch`, `projection_reproduces_next_model_year`, `projection_age0_rec_bh_msy`, `projection_seas_age0_rec`, `projection_constraints` |
| `refpts_main.R` | 31 | `refpts_multi_pop_brute_force`, `projection_internal_refpts`, `refpts_rec_window`, `refpts_mean_rec_msy_guard`, `refpts_mlt_rg_pop_seas_local_bh_msy`, `refpts_mlt_rg_local_bh_msy` |
| `refpts_msy.R` | 14 | `integration_move_timing_selftest`, `projection_internal_refpts`, `refpts_multi_pop_brute_force`, `refpts_mlt_rg_pop_seas_local_bh_msy`, `refpts_local_msy_plus_group`, `refpts_mlt_rg_local_bh_msy` |
| `refpts_spr.R` | 24 | `refpts_mlt_rg_pop_seas_global_spr`, `refpts_multi_pop_brute_force`, `projection_internal_refpts`, `refpts_rec_window`, `integration_move_timing_selftest`, `refpts_spr_spawn_seas` |
| `refpts_uncertainty.R` | 3 | `refpt_uncertainty`, `refpt_uncertainty_columns`, `projection_internal` |
| `setup_biologicals.R` | 217 | `naa_state`, `naa_state_seasons`, `dsem_declaration`, `dsem_iid_equivalence`, `selftest_growth_re`, `setup_sizeagetrans_fish_srv` |
| `setup_caal.R` | 194 | `sweep_option_wiring`, `selftest_caal`, `diag_francis_caal`, `diag_osa_bin_defaults`, `diag_osa_internal_consistency`, `diag_retrospective_growth` |
| `setup_catchability.R` | 214 | `catchability_devs`, `catchability_conditioning`, `dsem_iid_equivalence`, `selftest_q_devs`, `blocks_equal_values_constant`, `sweep_spec_maps` |
| `setup_checks.R` | 225 | `setup_checks_sim_dims`, `setup_checks_data_dims`, `logistnormal_miss0`, `setup_movement_row_sums`, `sim_om_em_lockstep`, `setup_sizeagetrans_fish_srv` |
| `setup_dimensions.R` | 227 | `setup_dimensions_natal_region`, `prior_jacobian_hand`, `sim_om_em_lockstep`, `selftest_move_re`, `diag_osa_plot_multifleet`, `integration_move_timing_diffusion` |
| `setup_dsem.R` | 223 | `dsem_declaration`, `dsem_variance_diagonal`, `dsem_multi`, `catchability_devs`, `sim_selftest_dsem`, `dsem_series` |
| `setup_fishery_catch.R` | 201 | `sim_om_em_lockstep`, `seas_aggregated_obs`, `sim_seas_year_totals`, `setup_fishery_catch_dmr_dev_mapping`, `model_objective_discard_pop`, `at_age_dimensions` |
| `setup_fishery_comps.R` | 195 | `sweep_option_wiring`, `sim_om_em_lockstep`, `pop_data_sources`, `pop_sources_likelihood_hand`, `seas_aggregated_obs`, `sim_seas_year_totals` |
| `setup_fishery_selectivity.R` | 193 | `model_selectivity_bicubic`, `model_objective_fixed_selex_length`, `regression_bsai_pop_bridge`, `regression_bsai_pop_sgl`, `selex_zero_bins`, `sweep_option_wiring` |
| `setup_mapping.R` | 235 | `sweep_spec_maps`, `at_age_dimensions`, `setup_mapping_sel_devs_shared_bins`, `at_age_ageing_error`, `regression_ebs_pollock_sgl`, `setup_sel_devs_first_year` |
| `setup_movement.R` | 201 | `dsem_declaration`, `setup_movement_mapping`, `setup_movement_adjacency`, `selftest_move_re`, `dsem_iid_equivalence`, `model_unfished_equilibrium_movement` |
| `setup_projection.R` | 9 | `projection_internal_catch`, `projection_internal`, `projection_internal_sex_ratio`, `key_quants_projection_options`, `projection_internal_growth`, `projection_internal_devs_hand` |
| `setup_recruitment.R` | 231 | `diag_osa_internal_pop_comps_tags`, `diag_osa_plot_pop_multisex`, `setup_rec_recdevs`, `sweep_spec_maps`, `sim_om_em_lockstep`, `model_R0_blocks` |
| `setup_sim_containers.R` | 102 | `at_age_ageing_error`, `at_age_dimensions`, `catch_to_F_om`, `closed_loop_conditioning`, `comp_bins_setup_integration`, `diag_osa_index_sources` |
| `setup_sim_fleets.R` | 101 | `sim_index_error_structures`, `sim_om_em_lockstep`, `selftest_len_sel`, `selftest_index_mvn`, `selftest_index_ages`, `fleet_ageing_error` |
| `setup_survey_comps.R` | 194 | `sweep_option_wiring`, `sim_om_em_lockstep`, `diag_osa_internal_pop_comps_tags`, `diag_osa_plot_pop_multisex`, `pop_data_sources`, `pop_sources_likelihood_hand` |
| `setup_survey_selectivity.R` | 192 | `model_selectivity_bicubic`, `model_objective_fixed_selex_length`, `blocks_equal_values_constant`, `regression_nsei_sablefish_bridge`, `regression_nsei_sablefish_sgl`, `sweep_option_wiring` |
| `setup_tagging.R` | 215 | `regression_sabie_three_rg`, `diag_osa_internal_pop_comps_tags`, `sim_om_em_lockstep`, `selftest_move_re`, `selftest_tag_platform`, `sim_om_em_tags_lockstep` |
| `setup_weighting.R` | 190 | `regression_ebs_pollock_bridge`, `model_penalty_options`, `sigma_index`, `sweep_option_wiring`, `diag_osa_dsem_cov`, `diag_profile_random_effects` |
| `sim_biologicals.R` | 50 | `selftest_move_re`, `selftest_growth_re`, `sim_move_devs_shared_block`, `selftest_len_bin_map`, `selftest_index_ages`, `selftest_len_sel` |
| `sim_catchability.R` | 104 | `catchability_conditioning`, `selftest_q_devs`, `catchability_devs`, `sim_paired_rec_devs`, `dsem_scratch_q`, `catch_to_F_om_two_pop` |
| `sim_closed_loop.R` | 28 | `catch_to_F_om`, `catch_to_F_om_two_pop`, `selftest_naa_closed_loop`, `closed_loop_discard_iss`, `closed_loop_iss_f_pattern`, `dsem_sim_derived` |
| `sim_dsem.R` | 12 | `sim_selftest_dsem`, `dsem_scratch_q`, `dsem_sim_derived`, `dsem_scratch_setup_defaults`, `dsem_families`, `catchability_conditioning` |
| `sim_fleet_devs.R` | 53 | `selftest_fleet_devs`, `closed_loop_len_sel_devs_past_fit`, `dsem_sim_derived`, `selftest_growth_re`, `selftest_index_ages`, `selftest_len_sel` |
| `sim_naa_state.R` | 17 | `selftest_naa_state`, `selftest_naa_seasons`, `selftest_conditioning`, `closed_loop_conditioning`, `selftest_naa_closed_loop`, `sim_naa_state_cells_only` |
| `sim_observations.R` | 102 | `sim_om_em_lockstep`, `sim_seas_year_totals`, `closed_loop_discard_iss`, `closed_loop_iss_f_pattern`, `diag_osa_internal_pop_comps_tags`, `refpts_mlt_rg_pop_seas_global_spr` |
| `sim_population.R` | 96 | `sim_om_em_lockstep`, `selftest_growth_re`, `selftest_joint_routing`, `selftest_joint_precision`, `selftest_q_devs`, `selftest_unbiased` |
| `sim_random_variates.R` | 7 | `sim_random_variates`, `logistnormal_one_log_ratio`, `diag_osa_external_comps`, `logistnormal_miss0`, `sim_draw_distributions`, `selftest_caal` |
| `sim_self_test.R` | 87 | `sim_om_em_lockstep`, `selftest_unbiased`, `selftest_q_devs`, `sim_seas_year_totals`, `sim_at_age_pop_seas`, `selftest_growth_re` |
| `sim_setup.R` | 97 | `catchability_conditioning`, `integration_move_timing_om_em_parity`, `sim_paired_rec_devs`, `selftest_move_re`, `catchability_devs`, `selftest_q_devs` |
| `utils_dim_labels.R` | 3 | `label_dims`, `model_fit_methods`, `report_derived_standard_errors` |
| `utils_math.R` | 96 | `utils_math_logistnormal`, `utils_math_spline_weights`, `model_selectivity_bicubic`, `model_selectivity`, `regression_bsai_pop_bridge`, `regression_bsai_pop_sgl` |
| `utils_option_reference.R` | 1 | `option_reference` |
| `utils_postfit.R` | 55 | `utils_postfit_mcmc_report`, `diag_postfit_dusky`, `utils_postfit_par_est_info`, `utils_postfit_sanity_checks`, `model_fit_sdrep_checks`, `model_fit_methods` |
| `utils_s3_methods.R` | 3 | `model_fit_methods`, `diag_plot_methods`, `report_derived_standard_errors` |
| `utils_setup.R` | 273 | `utils_setup_data_indicator`, `fleet_ageing_error`, `comp_bin_restriction`, `sweep_option_wiring`, `setup_comp_like_type_message`, `regression_ebs_pollock_m26_bridge` |
| `utils_year_fleet_spec.R` | 218 | `utils_year_fleet_spec`, `seas_aggregated_obs`, `sim_at_age_pop_seas`, `at_age_type_year_varying`, `sim_om_em_lockstep`, `sim_seas_year_totals` |

## Every test file

The table below lists every test file by the part of the model it
covers, using the first lines of its header to describe what it checks.

### Bridges and refits

| File | What it checks |
|----|----|
| `regression_bsai_nork_bridge` | Self-validating bridge test, where the expectations are the 2023 BSAI northern rockfish assessment’s own reported quantities in sgl_rg_bsai_nork_data\$admb, evaluated at its estimate without optimizing. |
| `regression_bsai_nork_sgl` | Regression test. Expected SSB and recruitment come from a previously validated SPoRC fit, not from hand-derived values, so a mismatch means something moved a fitted result. See tests/README.md. |
| `regression_bsai_nrs_bridge` | Self-validating bridge test, where the expectations are the 2024 BSAI northern rock sole assessment’s own reported quantities in sgl_rg_bsai_nrs_data\$fm, evaluated at its estimate without optimizing. |
| `regression_bsai_pop_bridge` | Self-validating bridge test, where the expectations are the 2024 BSAI Pacific ocean perch assessment’s own reported quantities in sgl_rg_bsai_pop_data\$admb, evaluated at its estimate without optimizing. |
| `regression_bsai_pop_sgl` | Regression test. Expected SSB and recruitment come from a previously validated SPoRC fit, not from hand-derived values, so a mismatch means something moved a fitted result. See tests/README.md. |
| `regression_dusky` | Regression test. Expected SSB and recruitment come from a previously validated SPoRC fit, not from hand-derived values, so a mismatch means something moved a fitted result. See tests/README.md. |
| `regression_ebs_pcod_bridge` | The expectations are the 2024 EBS Pacific cod assessment’s own reported quantities (SS3 Model 24.1), evaluated at its estimate without optimizing. |
| `regression_ebs_pollock_bridge` | Self-validating bridge test, where the expectations are the 2024 EBS walleye pollock assessment’s own reported quantities in sgl_rg_ebswp_data\$admb, evaluated at its estimate without optimizing. |
| `regression_ebs_pollock_m26_bridge` | checks SPoRC against the September 2026 EBS pollock Model 26.0 (Rceattle) at its estimate, without optimizing the fishery cpue (mean numbers over the year here, start of year in rceattle) and the bottom trawl age 1 penalty differ, so the gradient is only checked on the survey selectivity and catchability |
| `regression_ebs_pollock_m26_sgl` | refits SPoRC from the September 2026 EBS pollock Model 26.0 (Rceattle) estimate and checks it against Rceattle the fishery cpue is predicted from mean numbers over the year here, so SSB differs by up to 7.2% before 1980 (1966) and by 1.4% after |
| `regression_ebs_pollock_sgl` | Regression test. Expected SSB and recruitment come from a previously validated SPoRC fit, not from hand-derived values, so a mismatch means something moved a fitted result. See tests/README.md. |
| `regression_goa_nork_bridge` | Self-validating bridge test, where the expectations are the 2024 GOA northern rockfish assessment’s own reported quantities in sgl_rg_goa_nork_data\$admb, evaluated at its estimate without optimizing. |
| `regression_goa_nork_sgl` | Regression test. Expected SSB and recruitment come from a previously validated SPoRC fit, not from hand-derived values, so a mismatch means something moved a fitted result. See tests/README.md. |
| `regression_goa_rex_bridge` | Self-validating bridge test, where the expectations are the 2025 GOA rex sole assessment’s own reported quantities (SS3 Model 25.1) in mlt_rg_goa_rex_data\$ss3, evaluated at its estimate without optimizing. |
| `regression_north_sea_sandeel_bridge` | Bridge test for the sandeel case study (vignette(“ah_north_sea_sandeel_case_study”)). Every parameter sits at smsR’s own MLE and the model is evaluated there without optimizing. |
| `regression_nsei_sablefish_bridge` | checks SPoRC against the 2025 NSEI sablefish TMB model at its saved estimate, without optimizing the fishery cpue and mark-recapture are fishery indices here (mean numbers over the year), tmb predicts them in august, so those two are checked against their equation and everything else against tmb |
| `regression_nsei_sablefish_sgl` | refits SPoRC from the saved 2025 NSEI sablefish TMB estimate and checks it against the converged TMB fit the fishery cpue and mark-recapture are fishery indices here (mean numbers over the year) and tmb predicts them in august, so the fit sits about 2% from tmb (recruitment in 1981, informed only by the fishery cpue, 51%) |
| `regression_rebs_bridge` | Self-validating bridge test, where the expectations are the 2024 BSAI blackspotted and rougheye rockfish assessment’s own quantities in sgl_rg_rebs_data\$admb, evaluated at its estimate without optimizing. |
| `regression_rebs_sgl` | Regression test. Expected SSB and recruitment come from a previously validated SPoRC fit, not from hand-derived values, so a mismatch means something moved a fitted result. See tests/README.md. |
| `regression_sabie_sgl` | Regression test. Expected SSB and recruitment come from a previously validated SPoRC fit, not from hand-derived values, so a mismatch means something moved a fitted result. See tests/README.md. |
| `regression_sabie_three_rg` | Regression test. Expected SSB and recruitment come from a previously validated SPoRC fit, not from hand-derived values, so a mismatch means something moved a fitted result. See tests/README.md. Regenerated 2026-10-12 after the fishery input sample size fix (see NEWS.md). |
| `regression_ss3_yearly_split_bridge` | A seasonal SS3 model with one recruitment deviation a year and yearly deviations on the split of recruits between populations. Expectations are SS3’s own spawning biomass, recruits, split and age composition likelihood. |
| `regression_wc_sablefish_bridge` | Self-validating bridge test, where the expectations are the 2025 West Coast sablefish assessment’s own quantities in sgl_rg_wc_sablefish_data\$ss3, evaluated at its estimate without optimizing. |

### Self tests

| File | What it checks |
|----|----|
| `selftest_at_age_draws` | The self test has to pass its at-age settings to the operating model and the draws back to the refit. With either half missing the operating model draws nothing, the reset blocks copy that nothing over the observations, and every replicate refits a block of zeros. |
| `selftest_at_age` | Parameter recovery for the at-age data. The operating model draws catch at age through the same lognormal error the estimating model fits, so a refit returns the truth without median bias. |
| `selftest_caal_len_bin_map` | Conditional age-at-length on rows coarser than the model’s length bins (CAAL_LenBinMap), on GOA rex sole, i.e. a row’s expected ages sum the bins it covers in the fit, its diagnostics and the operating model, and a perfect-data self test on rows merging pairs of bins recovers the operating model. |
| `selftest_caal` | Conditional age-at-length end to end. The operating model draws a fixed number of otoliths per length bin from the joint of length and age, and the estimating model fits marginal lengths plus the age-at-length rows with no marginal ages, so all its age information arrives that way. |
| `selftest_conditioning` | A conditioning period reproduces the fit, i.e. the self test over all its years, the closed loop over the fitted ones with the projection still drawn. What conditioning does to a drawn dsem series is checked in test-dsem_sim_derived.R. |
| `selftest_fleet_devs` | Selectivity, F and discard mortality deviations in the operating model, i.e. drawn from the process the fit penalizes, F only when integrated out, and the estimation model at a replicate’s draws reproduces its selectivity and F exactly. |
| `selftest_growth_re` | Growth deviations end to end, where the operating model draws each varying parameter’s series and the semi-parametric surface from the process the estimation model penalizes, rebuilds growth from them, the estimation model at those deviations agrees, and a refit recovers the sd. |
| `selftest_implicit_expm_om_em` | The operating model runs on the exact matrix exponential and the estimating model on the implicit solve, which approximates it rather than reaching the same numbers faster. |
| `selftest_index_ages` | Index totals over a subset of ages (srv_idx_ages / fish_idx_ages) in the operating model. Conditioned on the EBS Pacific cod fit with both indices counting age 1 only, the operating model’s indices equal the fit’s predictions. |
| `selftest_index_mvn` | Simulate under a multivariate normal index error, a survey-wide scaling error with a strong common factor, and refit with the same covariance. The shared factor shifts a replicate’s whole series, which catchability absorbs, so its median settles more slowly and the tolerance is looser. |
| `selftest_index_normal` | Simulate under an arithmetic-scale normal index error and refit. The operating model draws through the same error structure the estimating model fits, so median relative error should sit at zero. |
| `selftest_joint_precision` | A joint simulation on a fit with random effects draws from sd_rep\$jointPrecision, which the cov.fixed route in test-selftest_joint_routing.R never reaches. Checks the precision is usable, that the branch runs, and that every replicate gets its own parameter vector. |
| `selftest_joint_routing` | Under sim_type = “joint” every replicate’s operating model has to run at that replicate’s own draw. Checks the draws differ, that they reach the simulation inputs, and that a parameter the data pin down returns at its own draw rather than at the fit. |
| `selftest_len_bin_map` | The operating model draws length compositions on the bins the data are recorded on, through the fit’s LenBinMap, and keeps the fit’s growth deviations over the conditioned years. The EBS Pacific cod self test on perfect data recovers the operating model to within the 0.001 observation error. |
| `selftest_len_sel` | Length compositions selected at length (FishLenComps_sel / SrvLenComps_sel = “length”) in the operating model, where, conditioned on the EBS Pacific cod fit, catch and index at length match the fit exactly, age-at-length rows follow the length-selected joint, and retention at length splits catch and discards as the fit does. |
| `selftest_move_re` | Movement random effects end to end, where the operating model draws AR1 deviations around the fit’s mean movement and rebuilds it, the estimation model at those deviations agrees, and a refit recovers the sd. |
| `selftest_naa_closed_loop` | A closed loop run end to end with the state-space numbers at age turned on, where an assessment is fitted, a closed loop conditioned from it, and a fresh estimation model fitted at each assessment year. |
| `selftest_naa_om_em` | The population is advanced under a process error set here, index and composition data generated from it, and the estimating model has to recover the process from those data alone with the states integrated out. |
| `selftest_naa_seasons` | The simulator draws innovations at every active season boundary and the penalty is the density of that same covariance, so the two have to agree on which dimension is the season and on what sigmaNAA means. A disagreement gives a plausible number rather than an error. |
| `selftest_naa_state` | The simulator draws innovations from a covariance and the penalty is the density of that same covariance, so the two have to agree on which dimension each correlation runs over and on what sigmaNAA means. Either disagreement gives a plausible number rather than an error. |
| `selftest_q_concentrated` | The analytic arithmetic and geometric solves fix ln_srv_q and derive catchability from the data inside the likelihood, so the self test reads back both the solved q and the biomass scale it implies. |
| `selftest_q_devs` | Catchability deviations in the self test, where conditional keeps the fit’s, and joint draws the process the fit penalizes fresh, at each replicate’s own sigma and only where the fit estimates. |
| `selftest_ricker_refpts_projection` | Fmsy and Bmsy come from the equilibrium solve, and a long deterministic projection at Fmsy has to settle at exactly Bmsy. The analytic equilibrium and the year loop share no code, so agreement is evidence about both. |
| `selftest_sdreport_failure` | simulation_self_test(do_sdrep = TRUE) keeps one sdreport slot per replicate, where a failed sdreport and a failed refit are NA there, and the replicates around them keep theirs. |
| `selftest_seasonal_natmort` | Replicate self test of seasonal M recovery. The OM runs 0.45 and 0.20 over seasons of 0.4 and 0.6, and each replicate refits both rates free from one shared start, so a recovered split is not the start. |
| `selftest_sex_offsets_init_devs` | Self-test of the sex-linked selectivity options and sex-specific initial age deviations, end to end. |
| `selftest_sr_ref_yr` | Every input to unfished spawning biomass per recruit is taken at SR_ref_yr, in both the operating and the estimating model. R0 is the exception, since it scales phi0 into S0 and also sits in the curve’s numerator, so it is the year’s own value. |
| `selftest_tag_platform` | A tagging model set up without a release platform keeps the default the operating model reads, in the estimation model’s data and in a self test built from a data list that predates the default. |
| `selftest_unbiased` | A joint self test, every process drawn fresh, returns the population without bias, where, over replicates, the mean log error of spawning biomass, recruitment, R0 and catchability sits within sampling error of zero. |
| `sim_selftest_age0_rec_year1_init` | Get_Init_NAA already seeds the recruit age class in year one, so recruiting at age 0 must not add recruits on top of it. The contamination only shows years later as that cohort matures. |
| `sim_selftest_age0_rec` | Recruiting at age 0 with spawning in the second of two seasons, simulated and refit, so the operating and estimating models have to place the recruits the same way. |
| `sim_selftest_dsem` | A self test of the dsem end to end, where the operating model sets its own arrows and values, recruitment follows an AR1 covariate, and the estimating model declares a dsem. |
| `sim_selftest_sgl_rg` | The baseline simulation self test, a single-region model simulated and refit many times, with median relative error in spawning biomass close to zero. |

### Operating model

| File | What it checks |
|----|----|
| `catch_to_F_om_two_pop` | catch_to_F_om on an operating model with two populations in two regions, where the F it solves takes the target catch by region once the year is run, with both populations contributing. Relative catch within 1e-6. |
| `catch_to_F_om` | catch_to_F_om, where the F it solves takes the target catch from the operating model once the year is run, by region, season and fleet, under rec_lag 0, in numbers, and capped where no F reaches the target. Relative catch within 1e-5. |
| `om_em_variance` | The operating model and the estimation model must agree on the variance each recruitment deviation has, and on the correction that variance implies. Deterministic, to 1e-8. |
| `sim_annual_cycle_env` | The annual cycle writes into the environment it is given, whatever the caller names it, so two operating models built from one seed and run side by side stay identical. |
| `sim_at_age_corr` | Correlated at-age residuals in the operating model, where each form draws at the correlations the estimation model builds from the same parameters, iid draws are unchanged, and the self test hands the operating model the fit’s settings. |
| `sim_at_age_pop_seas` | Population-specific at-age data and at-age year totals in the operating model. Each is drawn from the quantity the estimation model predicts, so at the fit the operating model’s truth is the prediction. |
| `sim_data_tag_cohorts` | simulation_data_to_SPoRC with y before the last release keeps only the cohorts released by y, and their tag arrays are the operating model’s own slices of those cohorts, cell for cell. |
| `sim_data_to_sporc_tag_flags` | simulation_data_to_SPoRC with one tagging flag per fishery fleet, as Setup_Mod_Tagging stores them. a closed loop conditioned on such a fit reads the whole vector back from the operating model. |
| `sim_draw_distributions` | Operating model draws, measured over many replicates, where AR1 catchability deviations start at the stationary sd and step at sigma (5 pct), resampled recruitment keeps the arithmetic and harmonic means of its series (1 pct), AR1 recruitment deviations follow the bias ramp (5 pct), fishing mortality deviations keep the fitted years and step on from the last one (5 pct), and a bias-corrected lognormal index is centered on the truth (0.5 pct). |
| `sim_dsem_recursive_draw_hand` | The dsem series drawn year by year in the operating model, against the same recursion written out by hand for two series (1e-12), where each series is its mean, plus every path’s coefficient times the source’s deviation from its own mean in the year the path reads, plus an innovation. The hand version takes the same random numbers. |
| `sim_env_natal_homing_default` | An operating model built without a fit gets complete natal homing in Setup_sim_env, as Setup_Mod_Rec assumes, so true reference points in the closed loop no longer stop on the missing spawning movement. Checked exactly. |
| `sim_fleet_devs_draw_hand` | F and discard mortality deviations drawn in the operating model, against the same draws written out by hand from the same random numbers (1e-12), where conditioning years keep the fit’s values, only estimated cells after them are drawn, at the sd over the root of the penalty weight, and a fleet’s years with no deviation are left alone. |
| `sim_fleet_devs_switches` | Which fleet deviations the operating model draws (exact), i.e. F and discard mortality only when the fit integrates them out or F_devs_draw = “all” asks for them, never when their penalty is off or centered, and nothing at all when no deviation is estimated. |
| `sim_growth_draw_distributions` | Correlated growth deviation surfaces drawn by the operating model, measured over 4000 replicates (10 pct of the variance), i.e. the 3D GMRF draws have the covariance its precision matrix implies, with the same variance in every cell under the marginal form, and the separable AR1 draws have the marginal sd and the two correlations asked for. Years drawn after fitted years are centered on what the fitted years imply, under a random walk and both forms. |
| `sim_index_cv_corr` | Multivariate normal survey and fishery indices given a coefficient of variation and correlation. |
| `sim_index_error_structures` | The simulator draws each index under the fleet’s own error structure. Three layers are checked apart, i.e. the factor decomposition that turns a fixed covariance into per-cell draw parameters, the validation and storage in setup, and the population-specific blocks that read the fleet’s form. |
| `sim_index_full_cov` | A multivariate normal index is drawn over its whole covariance for the cells it covers, so the draws have the correlation the estimation model’s dmvnorm reads, not the one-factor approximation of it. |
| `sim_init_devs_guards` | Checks the operating model says when it draws initial age deviations, centers them and recruitment on bias_correct_pe (the switch the estimation model reads too), and that the estimation setup notes rinit against a deviation on every initial age. |
| `sim_iss_from_fmort_hand` | The input sample size the operating model gives a new year from that year’s fishing mortality, against the rule written out by hand (1e-12), i.e. scaled between the smallest and largest past sample size by F over the largest past F, capped at the largest, the smallest at F of zero, the past mean when no past year was fished, and zero with no past. |
| `sim_move_devs_shared_block` | Movement deviations in the operating model when both movement pairs share one process error, where each pair still takes its own draw at the shared sd (within 10 pct over 400 replicates), and movement is rebuilt from the draw of both pairs (1e-12). |
| `sim_naa_state_cells_only` | The operating model given a fit’s numbers-at-age state reproduces the fit (1e-10) when the state covers only some ages or every season, i.e. numbers at age, their prediction, spawning biomass and catch. Cells outside the state hold the starting value of ln_NAA, which is not their prediction, so reading an innovation there would show. |
| `sim_om_bias_correction_switches` | The operating model takes the fit’s bias_correct_pe, bias_correct_oe and sigmaR_switch under both the self test and the closed loop, and draws discards and lognormal at-age data at their mean under bias_correct_oe = 1. |
| `sim_om_em_lockstep` | The operating model a self test builds reproduces the estimation model at the fit, across option configurations and case-study models, where every true state and fitted observation is the prediction (1e-8), compositions are drawn from the expectation the model builds, and perfect data from a jittered start return a model whose design identifies it. |
| `sim_om_em_tags_lockstep` | The operating model and the estimation model follow tagged fish through the same season steps (get_tag_cohorts_at_liberty, start_tag_cohort_season, move_tag_cohorts, end_tag_cohort_season), so their predicted recaptures agree under every move timing, for releases part way through a season, and with state-space numbers at age, which tagged fish take as the rest of the population does. |
| `sim_om_input_checks` | Operating model inputs checked and drawn the way the estimation model reads them, i.e. the population composition likelihoods are length checked, and an index whose sd is partly estimated is drawn at the fit’s sd. |
| `sim_om_recruitment_from_devs` | The operating model working out recruitment itself from the estimation model’s deviations, where a self test hands it the fitted recruitment, so recruitment, numbers at age and spawning biomass are the estimation model’s (1e-10), under Beverton-Holt and mean recruitment, with one or two regions, seasons and sexes. |
| `sim_paired_rec_devs` | Recruitment, initial age, numbers at age and catchability deviations scale standard normals Setup_sim_env draws before the first year, so operating models run at one seed share them however they are fished. Recruitment is checked exactly against the iid, random walk and ar1 recursions by hand. |
| `sim_random_variates` | The samplers the operating model draws with, i.e. the logistic normal, the Dirichlet-multinomial and the inverse Gaussian recruitment, each against the moments it should have. |
| `sim_rec_devs_drawn_ahead` | Under rec_lag 0 the operating model draws next year’s recruitment deviations at the end of each year, so the drawn deviation is the one used, random numbers used in between leave it alone, and spawning biomass from trial numbers matches the stored one. Exact equality throughout. |
| `sim_rec_init_devs_layout` | Checks InitDevs_type and InitDevs_ages in Setup_Sim_Rec, where the older form builds the same operating model, “equil” is zero deviations, “no_plus” and shared ages change only the ages they name, and the guard rails stop. |
| `sim_recdev_process` | Checks the recruitment deviations the operating model draws under each process error, against the density get_dev_pe_nLL penalizes them at. Year one of an ar1 is the case that differed. |
| `sim_seas_year_totals` | Data sources reported once a year in a seasonal model. The operating model draws each year total from the year’s numbers into the season the fit holds it in, and a discard fraction is the year’s discards over the year’s catch on both sides, never a sum of seasonal or population fractions. |
| `sim_tag_pools` | Tag recapture draws against the likelihood the estimation model fits them with, where a negative binomial over a pooled group of ages is one draw, and a cohort with nothing to recapture writes zeros rather than failing. |

### Closed loop

| File | What it checks |
|----|----|
| `closed_loop_conditioning` | Closed-loop conditioning against the assessment it is conditioned on. condition_closed_loop_simulations extends a fitted assessment forward and replicates it, and everything downstream inherits it. A silent error here gives advice computed from a stock that was not assessed. |
| `closed_loop_discard_iss` | discard input sample sizes in the closed loop, from condition_closed_loop_simulations() through to the operating model’s composition draws |
| `closed_loop_discard_mortality` | Discard mortality in the years a closed loop runs past the fit. Each fleet keeps the rate of the last year it fished, so the fish it throws back still die, with total mortality and true discards compared with by-hand values (1e-12). |
| `closed_loop_f_input` | fishing and discard mortality supplied to condition_closed_loop_simulations(), which takes both as overrides through … but until 2026-11-05 built them from the fit with zeros after it whatever was passed |
| `closed_loop_index_likelihood` | Closed-loop conditioning draws each index under the likelihood the assessment fit it with. |
| `closed_loop_iss_f_pattern_pooled` | F_pattern input sample sizes for the fishery age and length compositions in a closed loop, where the conditioning years keep the sample sizes they were given, the last one included, and each closed loop year is set from its F by the rule (1e-10). |
| `closed_loop_iss_f_pattern` | F_pattern input sample sizes in the closed loop, where each projection year’s sample size is set between the smallest and largest earlier one by that year’s F over the largest earlier F, capped at one |
| `closed_loop_len_sel_devs_past_fit` | Fishery selectivity at length with iid deviations, drawn in the years a closed loop runs past the fit, where the selectivity at age in a closed loop year is the estimation model’s at that year’s drawn deviations (1e-12), found by placing them in the model’s first year, since an iid year depends on its own deviations alone. |
| `closed_loop_naa_state_conditioning` | Conditioning a closed loop on a fit with a state on the numbers at age, where, given the fit’s random effects, the operating model is handed each state cell’s innovation, the fitted state over its prediction on the log scale (1e-12). Without them nothing is handed over and a warning says the conditioning years will draw their own. |
| `closed_loop_recruitment_by_region` | The unfished recruitment a closed loop operating model is conditioned on, by region, i.e. the fit’s unfished recruitment times the region’s share of recruits (1e-10), in every fitted and closed loop year and replicate. |
| `closed_loop_size_age_matrix` | The size-age matrix a closed loop operating model is conditioned on (exact), i.e. the fit’s in the fitted years and the terminal year’s in every closed loop year when lengths are fit, and none handed over when they are not. |

### Reference points

| File | What it checks |
|----|----|
| `key_quants_growth` | get_key_quants gives the reference points and catch advice of the projection inside the model (1e-6) when growth gives the weights and the keys that selectivity by length goes through. Growth is by curve or followed by cohort, recruitment at its mean or along a curve, and the demographics are propagated or averaged over one or two years. |
| `key_quants_mlt_rg` | get_key_quants on a multi-region model. Averaging over years drops the year dim of movement, which has to be put back as \[pop, from, to, year, seas, age, sex\] for the projection to index it, and the projection has to run under the fmort_opt asked for. |
| `key_quants_projection_options` | get_key_quants under the same choices as Setup_Mod_Projection gives the in-model projection’s catch advice (1e-6), i.e. a catch cap on dusky, nonzero projected state innovations and recruitment deviations on a state-space toy, propagated growth and selectivity on the Pacific cod bridge. the deviations are refused without the fit’s parameters, and the defaults give what the function always gave. |
| `key_quants_t_spawn_default` | get_key_quants with no t_spawn in reference_points_opt reads the data list’s spawn timing, as Get_Reference_Points and the projection do. Checked exactly against passing the same value, and against spawning at the start of the year. |
| `key_quants_two_pop_srr` | get_key_quants projects a model with two populations, and under a stock-recruit curve. The two populations give the in-model projection’s catch advice and spawning biomass (1e-6); the Beverton-Holt and Ricker cases give what Do_Population_Projection gives on the same inputs, and differ from mean recruitment. |
| `refpt_uncertainty_columns` | The interval and CV columns of Get_Reference_Point_Uncertainty against their definitions (1e-10), with lognormal bounds and CV from the log standard error, and the drawn bounds as quantiles of the draws. |
| `refpt_uncertainty` | Standard errors on a reference point by the delta method, i.e. the sensitivities, the parameters that cannot reach one, and agreement with re-solving at drawn parameters. |
| `refpts_brute_force` | SPR and MSY reference points for one region against a year class followed for 1500 years and a yield curve maximized numerically (1e-6). Spawning is part way through the year and natural mortality differs at every age, so spawn timing and the oldest ages both enter the answer. The fishery discards, with retention rising by age. |
| `refpts_derived_waa` | Reference points read weight at age from the data, which is a zero placeholder when the growth module derives it. A model with waa_model = “wt_len” would get an unfished biomass of zero silently. |
| `refpts_invariants` | Reference points against what they are defined to be, rather than against a stored baseline that came from the same code and so cannot catch one that was wrong when it was taken. |
| `refpts_local_msy_plus_group` | Local MSY quantities for two populations with a plus group. The same stock written with 6 ages and with 9 ages, where ages 7 to 9 are copies of age 6, gives the same spawning biomass per recruit, equilibrium recruitment and yield (1e-10). Two seasons, either spawning season, each movement timing, and movement, mortality, weight and selectivity that differ between the last two distinct ages, so the age before the plus group has to be read as itself. |
| `refpts_mean_rec_msy_guard` | MSY is the maximum of equilibrium yield over a stock-recruit curve, and a fit under mean recruitment never estimated one, so every route into the MSY solvers has to refuse it. |
| `refpts_mlt_rg_global_bh_msy` | Global Beverton-Holt MSY across regions. Projecting the packaged multi-region sablefish stock 500 years under the control rule has to settle exactly at Fmsy and Bmsy. |
| `refpts_mlt_rg_global_spr` | Global F40% across regions. Projecting the packaged multi-region sablefish stock 500 years under the control rule has to settle exactly at F40% and B40%. |
| `refpts_mlt_rg_local_bh_msy` | Beverton-Holt MSY solved region by region rather than over the whole stock, checked the same way, where a 500 year projection under the control rule settles exactly at Fmsy and Bmsy. |
| `refpts_mlt_rg_pop_seas_global_spr` | Global F40% in a model with two regions, two populations and four seasons, simulated here rather than taken from the packaged objects, then projected to equilibrium. |
| `refpts_mlt_rg_pop_seas_local_bh_msy` | Beverton-Holt MSY solved region by region in a model with two regions, two populations and four seasons, simulated here rather than taken from the packaged objects. |
| `refpts_msy_seas_yield` | Equilibrium yield at MSY against the catch a long projection settles at. The other reference point tests read spawning biomass, which never touches catch at age, and the catch side can fail in two ways: |
| `refpts_msy_solver` | How MSY reference points are searched for. A stock with nothing left still has an equilibrium recruitment, and one that lasts is never lost. local_MSY is each region’s own MSY (1e-5) with no movement, whatever the search passes through, and with movement among regions that are the same. global_MSY reads the steepness that the model’s curve reads under global density dependence (1e-8). A reference F that rises without end is set to the same value inside the model and outside it, a stock that can no longer replace itself has reference points of zero, and MSY stops where only discard fleets fish. |
| `refpts_msy_yield` | MSY is the landed catch of both sexes at each fleet’s own weights. Fmsy, Bmsy and MSY against a loop over ages written out here (1e-6), with sexes that differ in mortality, selectivity and weight and a third fleet that only discards, and the same reference points solved inside the model. |
| `refpts_multi_pop_brute_force` | Reference points for two populations that home and stray, with global SPR against year classes followed for 800 years (1e-6), global SPR and local MSY against where a 300 year projection settles (1e-5), and the reference points solved inside the model against Get_Reference_Points (1e-5). Two regions, spawning part way through the year, and mortality, movement and homing that differ by population, region and age. |
| `refpts_rec_window` | The years mean recruitment is averaged over for SPR biomass reference points, with calc_rec_yrs against the calc_rec_st_yr / rec_age window, the mean_rec it reports, and refusal of years outside the model. |
| `refpts_sgl_rg_bh_msy` | Beverton-Holt MSY for a single region, checked by projecting the packaged sablefish stock 500 years under the control rule and reading F and spawning biomass at the end. |
| `refpts_sgl_rg_spr` | Regression test. Expected F and biomass reference points come from a previously validated SPoRC run, not from hand-derived values, so a mismatch means something moved a reference point. See tests/README.md. |
| `refpts_spr_spawn_seas` | Spawning-per-recruit when spawning happens in season 1 of a multi-season year, the configuration the North Sea sandeel case study uses and the other seasonal reference point tests leave uncovered. |
| `sbpr_brute_force` | Spawning biomass per recruit against a cohort followed for 800 years, with no plus group formula (1e-10). Two regions, every movement timing, recruits moving or not, local and global density dependence. Mortality, movement, selectivity and retention differ at every age, so the oldest true age and the plus group cannot be swapped. |
| `unfished_equilibrium_natal_homing` | An unfished model with two populations that home to their natal region to spawn stays at equilibrium in every year, so spawning biomass does not change and recruitment equals R0 (1e-8). Checked with spawning at the start of the year and part way through, natural mortality the same or different by region, and each movement timing. |
| `unfished_single_region` | Unfished numbers at age and dynamic B0 in a one-region model, against a hand calculation from the reported natural mortality (1e-10). Two seasons, spawning part way into the second, and natural mortality that differs by age so the oldest true age and the plus group cannot be swapped. |

### Projections

| File | What it checks |
|----|----|
| `projection_ad_tape` | A projection can be taped with RTMB and given to an optimizer with an exact gradient, but only while every function in the chain keeps the AD values alive. |
| `projection_age0_rec_bh_msy` | Recruiting at age 0 rather than age 1 changes which year’s spawning biomass feeds the Beverton-Holt curve, not the per-recruit ratios, so both lags reach the same equilibrium. |
| `projection_catch_target` | Projecting to a catch target rather than an F. The central check is a round trip, i.e. run at a known F, take the realized catch as the target, and re-run against it. The solver has to recover that F and reproduce every other projected quantity, which fixes the whole seasonal and spatial catch. |
| `projection_constraints_regions_seasons` | catch_cap and catch_stability in a projection with two regions and two seasons, against what each is defined to do (1e-4, the solver’s tolerance). Half of region 1 moves to region 2 each season, so lowering one region’s F raises the other’s catch. |
| `projection_constraints` | Constraints on the fishing mortality a control rule or input gives the projection, i.e. a catch cap and a stability band, applied through F_constraint. Realized catch is checked at 1e-4 relative, the solver’s own tolerance, and year 1 is never constrained since it replays the terminal year. |
| `projection_data_years_unchanged` | Years past the data, for projected deviations or for the projection itself, leave every data year as it was (1e-12 at fixed parameters, 1e-8 refit on dusky). The objective grows by the penalty on the projected recruitment deviations alone, and the projection’s first year is the last data year. |
| `projection_equilibrium` | Long projections have to settle at the equilibrium the reference points describe. Fished at F40 the spawning biomass ends at B40 and unfished it ends at B0, with numbers at age equal to recruits times survival (1e-6), whichever process the projected deviations follow. Fished at Fmsy along a stock-recruitment curve it ends at Bmsy, in one region and in connected ones (1e-6), where the catch is highest (F within 0.1 percent). Fish get heavier over the fitted years there, and the curve is still that of the first year. Deviations that have returned to their mean leave nothing behind (1e-6). |
| `projection_hand` | Do_Population_Projection at input fishing mortality, against a hand calculation written from the equations (1e-8), i.e. numbers at age, retained and discard fishing mortality, catch, discards, spawning biomass and dynamic B0. Two fleets that discard, mortality that differs by age, and spawning half way through the year. |
| `projection_internal_catch` | Catch given by year, inside the objective and in the post hoc projection. A catch target is solved numerically, then refined with two Newton steps the model differentiates through, as a catch cap is. On dusky the in-model projection takes the catch and equals the post hoc one (1e-6), the catch has a standard error of zero, F’s derivative matches central differences of the re-solved projection (1e-4), and years left NA are fished under f_opt with any constraint. Annual and seasonal targets on a two-region, two-season stock match numerical gradients (1e-5), including the gradient in the catch itself. |
| `projection_internal_devs_hand` | The projection inside the model with projected recruitment deviations and state innovations set to known, nonzero values that differ by year, where each recruitment and state option reproduces Do_Population_Projection given the same deviations (1e-10), and projected recruits are the recruitment each option names, i.e. mean recruitment times the deviation measured from its center, the terminal year’s recruitment, or mean recruitment. |
| `projection_internal_growth` | Weight at age in the projection read from the fit’s projected growth, on the Pacific cod bridge whose growth is derived and time-varying, where the internal projection matches the post hoc one with the projected years copied in (1e-6), the average and propagated options differ, and the projected quantities have a finite gradient. The bridge’s Hessian is not positive definite, so no standard error is checked here. |
| `projection_internal_naa_state` | The projection inside the objective on a state-space numbers at age fit. With n_proj_yrs_devs the state runs over the projection years as innovations, so their standard error is the process sd (1e-3), the projected numbers’ variance grows by exactly that much (5%), year one starts from the terminal state, and the internal projection matches the post hoc one with naa_devs (1e-8), or without them under naa_opt terminal. |
| `projection_internal_refpts` | The reference points solved on the tape against Get_Reference_Points on the packaged sablefish reports, with every option (1e-5), the SPR options’ derivatives against central differences of the post hoc solve (1e-3), the local MSY corner, and the internal projection on five regions against the post hoc one under independent SPR (1e-8). |
| `projection_internal_sex_ratio` | The female share of recruits behind the reference points solved inside the model. By default a two-sex model reads its own recruitment sex ratio, so B40 equals Get_Reference_Points at that share (1e-8) and an estimated sex ratio moves B40 with the derivative central differences give (1e-5); a share given to the setup is used instead. The threshold rule is the default rule, with its cutoff set inside it rather than by hcr_alpha. |
| `projection_internal` | The projection inside the objective on dusky, where off leaves the fit alone; terminal F, input F and the threshold rule with a cap each reproduce the post hoc projection (1e-6); sdreport gives the terminal SE in year one (1e-3), a catch SE of zero where the cap binds, and the tape branches as the report does. |
| `projection_length_selectivity` | Selectivity and retention by length in the years past the fit, which a projection reads under sel_opt and growth_opt = “propagate”. Selectivity, retention and weight at age are compared with sums over lengths (1e-12), the projection with one given those sums (1e-8), and with nothing changing over time it has to be the averaged one (1e-10). |
| `projection_policy_hooks` | Three things a caller can supply to drive the projection as a management strategy loop: recruitment deviations from outside, a control rule that reads the population rather than spawning biomass alone, and catch at age coming back so a utility can be written on fish size. |
| `projection_reproduces_next_model_year` | A projection started from year 11 of a 12 year model, given year 12’s fishing mortality and the model’s own stock recruitment curve, reproduces the model’s year 12 (1e-10), i.e. numbers at age in every season, spawning biomass and catch, with two regions, one or two seasons, either spawning season, and recruitment at age 0 or a year later. |
| `projection_same_as_longer_model` | A fit projected at its last year’s fishing mortality, with every process taken from its projected years, is the same model run for those years with the same deviations and fishing mortality. Numbers at age, spawning and total biomass and catch match in every year (1e-10) with recruitment, selectivity, retention, movement, growth (by curve, surface or cohort) and the state on numbers at age varying by year, for each stock-recruitment curve and lag, with seasons, two populations, time blocks, and a region that was not fished in the last year. |
| `projection_seas_age0_rec` | Recruiting at age 0 when spawning falls after the first season, where recruits can only enter in the spawning season, so rec_seas_prop has to be zero before it. |
| `projection_unfished_region` | F is split among seasons and fleets as each region was last fished, and discards die at the rate they did then. Both are those of the last year with F above 0 (by hand), and a region closed in the last year is projected and has the reference points it would have if that year had been fished as the year before was (1e-8), inside the model and outside it. A region that was never fished stays unfished under the global reference points, and an F, a catch or another reference point asked for there stops. |

### Diagnostics

| File | What it checks |
|----|----|
| `diag_comp_prop_agg_regions` | get_comp_prop’s aggregated compositions (Comp_Type 0) are the total over regions and sexes in each bin, as the likelihood fits them. Restrc_Comps flattened a region-first array by bin, which mixed regions and bins. |
| `diag_francis_caal` | Francis weighting for conditional age-at-length. A CAAL row is the age composition of the fish aged from one length bin, so a fleet’s samples are its (year, season, length bin) rows, pooled into one weight. |
| `diag_idx_fit_sd` | get_idx_fits() intervals have to use the standard deviation the index likelihood used, which takes the estimated component on top of the reported errors. Exact, no tolerance. |
| `diag_jitter_start_values` | Checks how jitter_start_values() splits a starting vector into fixed and random parts, and that a wrong-length par_vec errors instead of recycling. Uses a toy RTMB model, not a SPoRC one. |
| `diag_osa_bin_defaults` | plot_resids draws its second panel against the residual’s bin labels, from get_osa’s bins and bin_label arguments. Left out, the label columns never reached the frame; they are filled from the data now. |
| `diag_osa_comp_support` | Internal composition residuals sweep every count a bin can hold, which runs to the composition’s total and not to the largest observed count. Past the fish left in a bin the density has to stay finite, or a model with random effects returns NaN residuals. |
| `diag_osa_dsem_calibration` | Checks that a dsem covariate’s OSA residuals are standard normal under a correct model, one family at a time. Data drawn from the model at known parameters, no refit, replicates as the independent unit. |
| `diag_osa_dsem_cov` | Checks OSA residuals for the covariates a dsem observes with error, i.e. that the packed vector and the objective read the same years in the same order, the labels, the count and tweedie families, and the refusals. |
| `diag_osa_external_comps` | One-step-ahead residuals from compResidual for each composition likelihood, drawn from a known multinomial or Dirichlet-multinomial. Calibrated means an SDNR within 0.1 of one. |
| `diag_osa_index_sources` | One-step-ahead residuals for the index-shaped data, i.e. catch, discards, and the fishery and survey indices. Checks that get_osa() reaches each and that plot_resids() draws them. |
| `diag_osa_internal_consistency` | Internal one-step-ahead compositions evaluate the same likelihood as the ordinary path, so on whole-fish data the two objectives differ by a constant and share their gradient, for every composition source at once. Also checks residuals on recorded length bins and age-at-length rows are standard normal and labeled by length. |
| `diag_osa_internal_discard_comps` | One-step-ahead residuals on discard compositions, fit once with the right model and once with the wrong one, so the residuals have to look worse under the wrong one. |
| `diag_osa_internal_pop_comps_tags` | One-step-ahead residuals on population-specific compositions and tag recaptures, with movement correctly and then incorrectly specified, so the residuals separate the two. |
| `diag_osa_plot_multifleet` | plot_resids() has to facet by fleet for every composition type, in a model with two fishery fleets, two surveys, two regions and two sexes. |
| `diag_osa_plot_pop_multisex` | get_osa() and plot_resids() on population-specific compositions in a joint-sex, two-sex model, where the sexes are stacked into one likelihood. |
| `diag_osa_statistical` | Checks that OSA residuals have the right statistical properties, i.e. a large outlier in an index comes back at its full size, and compositions with random effects match numerical integration and are standard normal. Also checks that lognormal and normal index fleets in one model each get their own exact residuals. |
| `diag_plot_methods` | plot() on the results of do_retrospective and get_osa draws what get_retrospective_plot and plot_resids draw. The labels that make this work must leave the results reading as the data frame and list they were. |
| `diag_postfit_dusky` | Every diagnostic in the package run once against the packaged dusky rockfish fit. This is a smoke test, so it checks each one runs and returns, not that the numbers are right. |
| `diag_profile_analytic_q` | A likelihood profile over a catchability the model solves analytically would come back flat, since the grid value never reaches the likelihood, so it is refused with the fleet named. |
| `diag_profile_map_structure` | A profile rebuilds the map at every grid value, starting from the map the model was fitted with. Renumbering every position instead frees parameters the fit never estimated, which lowers the likelihood everywhere and makes the difference from the MLE meaningless. |
| `diag_profile_random_effects` | A profile with random effects warns that the data components cannot be read on their own, and its jnLL_df is the marginal, so profiling R0 at the fitted value gives back the fit’s own objective. |
| `diag_retrospective_growth` | A retrospective peel has to shorten the growth deviations too. Their penalties re-dimension the deviation and map arrays to the year count, so an untruncated array is read in the wrong order, not just ignored. |
| `diag_retrospective_projection` | A retrospective peel of a fit with projected deviation years, where every extended parameter and data array keeps its projected cells after the kept fitted years, the projection’s mean recruitment window follows the new terminal year, and the peeled model fits with the projection on. Dusky covers recruitment, selectivity and catchability deviations, a two-region toy movement, and the Pacific cod bridge growth. |
| `diag_retrospective_tag_cohorts` | Retrospective peels keep the right tag cohorts, with everything recorded for each cohort |
| `diag_retrospective` | Retrospective peels, i.e. truncate_yr() on every year-indexed field, do_retrospective() run sequentially and in parallel, and the relative differences against the terminal year. |
| `diag_runs_test` | do_runs_test() returns three-sigma control limits and a runs-test p-value on a residual series. The limits come from the average moving range, so they are checkable by hand. |
| `fit_marginal_nll` | With random effects, fit_model adds the marginal and the laplace term to obj\$rep and get_nLL_plot shows the marginal as the total. Without random effects neither is added and the plot shows jnLL as before. |

### Fitting

| File | What it checks |
|----|----|
| `model_fit_dev_map_sync` | The map is applied by RTMB::MakeADFun and cannot be seen inside the objective, so the F and discard mortality penalties read a mirror of it in the data list. fit_model() rebuilds those mirrors from the map, which is what makes a hand edit reach the penalty as well. |
| `model_fit_methods` | Checks the sporc_fit class fit_model puts on its return, where the fit still reads as a list, print shows the fit rather than the list, summary, coef, vcov and confint match the sdreport, logLik gives the same AIC as marg_AIC, as.data.frame matches the report, and plot matches the plotting functions. |
| `model_fit_newton_guard` | Checks that a Newton step is only kept when it lowers the largest absolute gradient, since with an indefinite Hessian the step could move off the nlminb optimum to a worse point, so refinement stops instead and the gradient never ends above where it started. |
| `model_fit_newton_hessian_diff` | Checks fit_model(newton_hessian = “diff”), which differences the exact gradient for the Hessian of each Newton step. It should reach the same optimum as the exact Hessian, and return a Hessian close to it for sdreport. |
| `model_fit_newton_loops_zero` | Checks that asking fit_model and do_jitter for zero Newton loops takes no Newton step. Both loops were written 1:n, which at zero runs over c(1, 0) and took two steps, so a fit asked for none came back refined. |
| `model_fit_own_model` | Checks fit_model(model = ) on a model of the user’s own. A data list Setup_Mod_Dim did not build used to stop in fill_optional_modules, which read n_regions it does not have; such a list now skips the SPoRC setup steps, while a SPoRC data list with an edited copy of the objective still takes them. |
| `model_fit_provenance` | A saved fit used to carry no record of the package that built it, so an old results file could only be dated by which report names it lacked. fit_model now stamps every fit. |
| `model_fit_sdrep_checks` | Checks fit_model(do_sdrep = ), where FALSE (the default) attaches no sdreport and runs no checks, TRUE attaches the sdreport and the result of post_optim_sanity_checks on it, and post_optim_sanity_checks_control reaches the checks, with defaults for any tolerance left out and an error for any other name. |
| `model_fit_tape_config` | Checks fit_model’s tape_config and tmb_config, where each setting gives the default model’s objective and gradient, the session’s settings are restored after the fit and after a build that stops, NULL leaves them alone, and a misspelled name or value stops before anything is built. |

### dsem

| File | What it checks |
|----|----|
| `dsem_declaration` | Checks the “dsem” declaration at the process modules, where it holds the sigma nothing reads any more (or refuses an explicit estimate), Setup_Mod_DSEM takes the declared processes and insists every series has an arrow, and a declaration with no dsem cannot reach the fit. |
| `dsem_diagnostics` | Checks the package diagnostics run on a dsem model, i.e. profile (which needed a fix for plain vector parameters), jitter, Francis reweighting, OSA residuals, and the DAG plot. |
| `dsem_estimates` | Checks dsem_estimates, where each arrow should get its own estimate and standard error, and a list of fits, such as the peels of a retrospective, should stack into one table. |
| `dsem_families` | Checks the covariate families beyond fixed and normal, with each observation density against its base R form through SPoRC_rtmb (1e-10), the support checks, the maps and link-scale starts, the operating model draws, and dsem’s C++. |
| `dsem_iid_equivalence` | A dsem written as bare sd lines (no covariate, no path) is the iid penalty under another name, so the joint negative log likelihood has to come out the same (1e-8). Every process a dsem can link, both routes. |
| `dsem_init_devs_margvar` | Initial age deviations read the marginal variance of the recruitment process, not its sd line, i.e. the settled value under the arrows, or an ar1’s stationary sd. Oracle is dense_dsem_margvar in helper-dsem.R at 1e-8. |
| `dsem_moderated` | Checks arrows named after a series, so a path coefficient or an sd changes year to year, checked against a dense covariance (1e-9), against dsem’s C++ (1e-10), on the tape, and the refusals. |
| `dsem_multi` | Checks the general setup, i.e. series names from any deviation array, cells read back exactly, the same answer as the recruitment-only path (1e-8), and the map mirror switch. |
| `dsem_naa_structure` | Checks a numbers at age process error written in arrows with no covariate, where the iid arrows give the native iid penalty’s joint density (1e-8), an estimated sd has the native gradient, the age, year and cohort arrows give the native 3dcond penalty, and the 2dar1 arrows parse and evaluate. |
| `dsem_objective` | Checks SPoRC_rtmb against SPoRC_rtmb plus a hand-built grid density (1e-8), where linked series lose SPoRC’s recruitment penalty, unlinked ones keep it, and each series reads the right deviations. |
| `dsem_package_parity_variance` | Checks the diagonal and marginal sd forms against the dsem package’s C++ at the same values (1e-10), and that conditional, diagonal and marginal are one model under iid arrows, in the density and in a fit. The marginal form parts ways with dsem’s only when a covariance line couples the innovations. |
| `dsem_package_parity` | Checks our density against the dsem package’s C++ at the same values (1e-10) and our fit against its fit (1e-4), every series observed as data so both sides evaluate the same joint density. Skipped without dsem. |
| `dsem_precision` | Checks the dgmrf density against a dense covariance built from the arrows (1e-9), on the tape as in plain R, gradients against finite differences (1e-6), and the arrow reader’s refusals. |
| `dsem_projection_growth` | Checks that n_proj_yrs_devs extends growth like recruitment, where the deviation arrays gain the projected years, curve-mode Get_Growth runs over them, and the report’s weight at age follows the dsem forecast (1e-6). |
| `dsem_projection` | Checks that n_proj_yrs_devs is the projection, so the fitted model’s latent projected cells have the conditional mean (1e-6) and sd (1e-3) of the dense conditional distribution given the fitted years. |
| `dsem_reduced_rank_sim` | Checks the operating model draw for a reduced rank grid, where a projected cell is set from the drawn cells rather than drawn (1e-12), those cells take Q_oo’s covariance (5 SE), conditioned years are kept, and a full rank grid draws as the whole grid precision did (1e-14). |
| `dsem_reduced_rank_sparse` | A series with an sd of zero is solved out with sparse matrices throughout, i.e. the two flags setup works out, the precision against dense blocks by hand (1e-10), and stored entries that grow with years, not years squared. |
| `dsem_reduced_rank` | Checks a reduced rank dsem, where a series with an sd of zero is projected off the others, against the dsem package’s gmrf_project, i.e. the precision Q_oo entry by entry, the density, and the cells themselves. |
| `dsem_retro_peel` | Checks peel_dsem_years rebuilds the linked cells rather than truncating them. Recruitment’s year dim is last so its cells do not move; growth’s is third so they do, and truncating would read the wrong ones. |
| `dsem_scratch_q` | A dsem written from scratch on catchability, where the drawn series lands in the fleet’s deviations, scales the catchability the index is formed at, and is refused where the operating model has nothing to read it. |
| `dsem_scratch_setup_defaults` | A dsem set up from scratch for simulation, two settings a draw depends on (exact), i.e. a tweedie covariate with no power given takes 1.5, and the years marked as known are every observed covariate year and none of a deviation series linked from its first year. |
| `dsem_series` | Checks dsem_series, where the names it writes are the names the setup offers, a filter picks by array index, a dim left out takes every level, and the estimated switch drops series the map holds fixed. |
| `dsem_sim_derived` | Checks a drawn dsem series reaches the population when it is not a recruitment deviation, with growth rebuilt by Get_Growth, and by Get_Growth_Year from the OM’s own numbers (1e-10), movement by Get_Movement, the NAA state kept. |
| `dsem_simulation` | Checks the dsem operating model, i.e. draws against the dense covariance (5 SE), fitted years kept under conditioning, recruitment as the deterministic value times exp(deviation) (1e-10), and swapped inputs. |
| `dsem_total_effect` | Checks dsem_total_effect against dsem::total_effect, against effects worked out by hand, and its standard errors against numerical derivatives and a fitted model. |
| `dsem_variance_diagonal` | Checks the diagonal variance form, where an sd line is the marginal sd, so the innovation sd is the AR1 closed form, every cell’s variance comes back at its sd line squared, the density is the dense MVN, and the refusals. |
| `dsem_variance_marginal` | Checks the marginal variance form, where without covariance lines it is the diagonal form to the bit, with them every cell lands on its sd line squared while the diagonal form only lands near it, and the tape differentiates. |

### State-space numbers at age

| File | What it checks |
|----|----|
| `naa_state_density` | The numbers at age state penalty whitens its population, region, season and sex correlations by hand. Checks that against one separable density with multivariate normal factors, and the normal by hand (1e-8). |
| `naa_state_map_mirror` | Checks map_ln_NAA takes cells out of the numbers at age penalty without changing the rest (1e-12), and that a partial blank is refused when the state is correlated. |
| `naa_state_projection` | The numbers at age state run over the n_proj_yrs_devs projection years. Those cells hold innovations with no data behind them, so they have to leave the fit unchanged, sit at the process forecast given the fitted years, and, passed to Do_Population_Projection as naa_devs, land where the fit applies its own state. |
| `naa_state_seasons` | Seasonal state-space numbers at age. Season one is the year boundary, so the seasonal state contains the annual one and has to reproduce it. After that, checks that a season is not silently a year or an age, that the season correlation runs over seasons, and what the setup refuses. |
| `naa_state_two_sexes` | State-space numbers at age with two sexes, where at every state year, age and sex the numbers are the state, and the recorded factor is the state over the deterministic prediction (1e-10), for the second sex as well as the first. |
| `naa_state_where` | A natal homing population holds no fish in a region it never reaches, so it has no state there and the penalty would otherwise take the log of zero. Checks the argument, the map, the penalty and what happens inside a correlation that spans the dropped region. |
| `naa_state` | State-space numbers at age are inert when off, a reparameterization when seeded at the deterministic solution, every correlation form collapsing to independence at zero, and the age and year dimensions not transposed, which no objective value or gradient would show. |

### Setup, mapping and utilities

| File | What it checks |
|----|----|
| `setup_checks_data_dims` | check_data_dimensions() validates every input to the estimating model. The shapes that pass are exercised throughout the suite, so these drive the refusals instead, and check that the error names the input at fault. |
| `setup_checks_sim_dims` | check_sim_dimensions() is the same for the simulation inputs, which have a trailing replicate axis, so these also check that axis is validated rather than ignored. |
| `setup_comp_like_type_message` | The error for an unrecognized composition likelihood names the fleet, its value and the nearest accepted one. It used to list six of the nine accepted values and never said which fleet. |
| `setup_dimensions_natal_region` | Setup_Mod_Dim and Setup_Sim_Dim both infer where each population is homed when it is not given. Getting that wrong misassigns recruitment to the wrong region without saying so, so every branch and its error case is covered. Also the season durations and what is only printed. |
| `setup_error_messages` | What the setup functions say when an argument is wrong, since an error message is part of the interface. |
| `setup_fishery_catch_dmr_dev_mapping` | Discard mortality enters the likelihood through total mortality, so it moves predicted retained catch, indices and compositions in any fished cell where retention is less than one. Discard observations are not what makes it identifiable, since it cancels out of predicted discards. |
| `setup_fishery_catch_validation` | Estimating discard mortality deviations without a penalty warns, and fixing them with one is an error, since a fixed deviation has nothing for the penalty to act on. |
| `setup_fishery_fdev` | The F deviation penalty reads the map mirrored into the data list rather than recomputing which cells are fished, so a deviation mapped off by hand is neither estimated nor penalized. The iid, random walk and AR1 densities are checked against values worked out by hand. |
| `setup_fishery_fmean` | The mean fishing mortality is estimated only where a cell is fished in some year, by the same rule the deviations use, so the two maps have to agree once years are collapsed. |
| `setup_fishery_ln_F_mean_spec` | Fixing the mean at its starting value gives the deviations all of log F. Setup also warns when centering the deviations on their own mean is combined with an estimated mean in a model where nothing else reads it, since the two then trade off along a flat ridge. |
| `setup_fishery_retsel_pe_wt` | Retention is the only selectivity curve whose process error weight and random walk initial standard deviation were read by the objective without being reachable from setup. These check they arrive through Setup_Mod_Fishsel_and_Q, and that a zero weight removes the term. |
| `setup_mapping_comps` | Which composition parameters are estimated, i.e. overdispersion and correlation only where a fleet has data and its likelihood reads them, and catchability only where an index is fit. |
| `setup_mapping_pe_map` | build_pe_map and build_shared_spec_map, where a sharing setting collapses ids along the dimensions it names and no others, and an unrecognized setting errors with the list of valid ones. |
| `setup_mapping_sel_dev_slots` | A parametric fleet’s deviations are its parameters, so a slot beyond what its curve reads has to stay unmapped, e.g. a time-varying logistic fleet has two a year, not one per age. A dead slot is never read, leaving a zero-gradient parameter that pads the count and makes the Hessian singular. |
| `setup_mapping_sel_devs_shared_bins` | The est_shared_b family estimates one deviation series per bin group per year, with one process error standard deviation per group. Legal under iid or a random walk for non-parametric fleets, whose deviations are indexed by bin rather than by parameter. |
| `setup_mapping_selectivity` | The selectivity mapping helpers on the fishery, retention and survey curves, where they have to reach the right fields, fix everything with no time variation, and copy a shared fleet’s map. |
| `setup_movement_adjacency` | The adjacency matrix that says which regions touch, i.e. the shapes refused, and that a valid one gives a generator conserving fish. Also the diffusion floor and the bound forms. |
| `setup_movement_mapping` | Movement deviations, i.e. which cells share one, that a region’s deviation reaches every edge touching it, and the Kronecker process error density against a normal density worked by hand. |
| `setup_movement_row_sums` | Setup refuses a fixed movement matrix or a spawning movement matrix whose rows do not sum to one, or that is only partly given, naming the argument, and builds when every row sums to one. |
| `setup_rec_init_devs_layout` | The initial abundance options in Setup_Mod_Rec, i.e. InitDevs_type, InitDevs_ages and Use_InitDevs_pen, and the older equil_init_age_strc and init_age_devs_shared they replace. Each new form builds the same model as its older form, and the two defects fixed alongside them stay fixed, i.e. “equil” with a shared InitDevs_spec estimated one parameter, and the shared ages penalty read the shared values as age positions. |
| `setup_rec_init_F_free` | A free initial age structure takes ages two and older from the deviations outright, so no equilibrium is projected and the initial F never reaches the objective. Estimating the two together is refused. |
| `setup_rec_recdevs` | Process error on the recruitment deviations, i.e. independent, random walk, or AR1. |
| `setup_rec_seas_prop_shared` | Seasonal recruitment proportions shared across populations. Under rec_seas_prop_spec = “est_shared_pop”, each season gets its own parameter and every population uses it. The counter was never advanced, so every season once shared parameter 1. |
| `setup_sel_devs_first_year` | Dropping year one of a selectivity deviation series. A non-parametric form has one free base parameter per bin, so year one’s deviation is that value written twice. Checks the map, the penalty it removes, and the refusal for the field forms. |
| `setup_sizeagetrans_fish_srv` | SizeAgeTrans_fish/SizeAgeTrans_srv are fixed per-fleet size-age keys, the growth_model = “none” counterpart of derived per-fleet keys and of WAA_fish/WAA_srv overriding the shared WAA. |
| `setup_weighting_selex_penalties` | The selectivity smoothness penalties, i.e. how the weights are resolved per fleet, the per-year weights and bin ranges, and the dome penalty under RTMB. What each term adds is checked by hand in test-selex_smoothness_penalty_hand.R. |
| `sweep_option_wiring` | Sweeps the options that choose a form rather than a sharing structure, i.e. the likelihood a data source is fit under, how its observations are split, what an index measures, how a catchability is computed. |
| `sweep_spec_maps` | Sweeps every “*spec” argument in the Setup_Mod*\* API across the values it says are legal, and checks the map it builds against what its name claims. |
| `utils_math_logistnormal` | The correlation matrices behind the logistic normal, i.e. AR1 over bins, a constant correlation, and the covariance each composition likelihood builds from them. |
| `utils_math_rmvnorm_prec` | rmvnorm_prec takes a precision as a base matrix or a Matrix object, dense or sparse. A dense one once gave wrong draws without an error, because the solves inside need a sparse factor. |
| `utils_math_spline_weights` | Natural cubic spline weights against stats::splinefun, with the degenerate node counts and the clamping outside the node range. |
| `utils_postfit_mcmc_report` | get_model_rep_from_mcmc() replays the report at every posterior draw. A real ADFun is not needed, since the function only calls the report, so a stand-in echoing its input fixes the warmup handling, the chain collapse and the draw ordering exactly. |
| `utils_postfit_par_est_info` | Checks the standard errors get_par_est_info reports against RTMB’s own summary of the sdreport, for fixed effects and for random effects, whose variances the sdreport stores. |
| `utils_postfit_sanity_checks` | post_optim_sanity_checks() decides whether a fit is reported as converged, and its criteria only fire on a bad fit, so they are driven here with hand-built sdreport stand-ins. Also marg_AIC and get_optim_param_list. |
| `utils_setup_data_indicator` | set_data_indicator_unused() is how a closed loop and a retrospective peel withhold data from the estimating model. Failing to zero an indicator leaks future data into the fit without saying so, so every data type is checked, including the tag cohorts released in a withheld year. |
| `utils_setup_helpers` | extend_years() and convert_to_numeric() need no model to run, so each fill rule, each label lookup and each refusal is driven directly. |
| `utils_year_fleet_spec` | The year-by-fleet specification grammar, which twelve composition data sources each parsed with their own copy of the same forty lines, already diverged in their error messages. |

### Package upkeep

| File | What it checks |
|----|----|
| `label_dims` | label_dims names the dims of the report, parameter and data lists without changing a value. Dims are checked on a model where no two dims are the same size, so a dim given the wrong name has the wrong length, and on rex for the length bins, conditional age-at-length and growth. |
| `option_reference` | The generated half of the options documentation. ta_option_reference.Rmd is built by reading the package rather than describing it, which is what makes it complete. A change to how arguments or help pages are structured could leave it returning fewer rows. |
| `pkgdown_index` | The pkgdown index against what the package actually contains. Every exported topic and vignette has to appear in \_pkgdown.yml or the site build fails. |
| `replaced_dependencies` | extend_years and do_runs_test checked against the packages they used to call, i.e. abind directly, and randtests through do_runs_test outputs saved from its version (runs_test_reference.rds). |
| `vignette_internal_calls` | A vignette is knitted against the installed package, so an evaluated chunk that calls an internal function bare fails the build. This reads every vignette’s evaluated chunks and names such calls, SPoRC::: excepted. |

### Model components and whole-model checks

| File | What it checks |
|----|----|
| `at_age_ageing_error` | Ageing error on the at-age data sources, with each fleet’s prediction read through its own matrix onto the observed ages, the arrays sized by those ages, and the operating model drawing the same way. |
| `at_age_dimensions` | At-age data sources are stored over regions and sexes whatever a fleet reports. Each fleet names the dims it sums over, its density, where its observation error comes from and how its ages covary. |
| `at_age_observations` | Age-disaggregated observations, i.e. retained catch, discards, and the fishery and survey indices, each aggregated and population-specific. |
| `at_age_type_year_varying` | At-age aggregation that changes part way through a series. Composition sources always took a setting per year and fleet, at-age sources one per fleet. They now share the grammar, and a bare value still means the whole series, so nothing written before changes. |
| `biomass_maturity_one_female_share` | Total biomass is numbers at age times weight at age, and with every fish mature spawning biomass is the females’ share of it (1e-10), which is half with one sex or two sexes alike. An unfished stock sits at its unfished spawning biomass in every year. |
| `block_numbering` | Natural mortality and NAA process error blocks, where a cell reads ln_M\[popblk, regionblk, yearblk, seasblk, ageblk, sexblk\] for the blocks it sits in, the M prior reads the same slot, and a retrospective peel keeps the arrays whole and fixes the blocks it leaves with no cell. |
| `blocks_equal_values_constant` | A model that lets selectivity or catchability change over time, given the same value in every year, is the model with one constant value (1e-10). A value changed in one time block reaches that block’s years only, and catchability in a block multiplies the index in those years. |
| `caal_osa_packing_hand` | The conditional age-at-length observations packed for one step ahead residuals, against counts worked out by hand (exact), i.e. the order of the groups, the joint, split and aggregated forms, a group in the second season, and the label of every packed value. |
| `catchability_conditioning` | The operating model takes the fit’s block mean catchability and its deviations separately. These cover the split, the conditioning years reproducing the fit, and what a projection walks from. |
| `catchability_devs` | Catchability deviations, i.e. the penalty forms against hand written densities, the two refusals, the sharing maps, recovery from simulated data, and the dsem routes. Equivalence checked to 1e-8. |
| `collapse_equivalence` | The same population, described at two resolutions. A model split across identical regions, sexes, seasons or fleets describes exactly the population a model with one of each describes. Where they disagree, an index is walking a dim it should not. |
| `comp_bin_restriction` | The rule the whole feature rests on, where fitting some of a data source’s observed bins has to give exactly the likelihood of passing in only those bins, renormalized within them. That holds for every composition type and for lengths as well as ages. |
| `comp_bins_setup_integration` | The bin restriction driven through the real setup calls rather than through drop_empty_fitted_blocks alone, since two of the three paths reconciled in the wrong order. |
| `equation_handwrite` | The model against the equations it is documented by. c_model_equations.Rmd states what SPoRC computes and nothing checks that it does. A regression test fixes the number the code produces, so a model computing something else passes forever. |
| `extend_years_mean` | extend_years(fill = “mean”) builds the projection-year index standard errors and input sample sizes in condition_closed_loop_simulations(), where year is the second dim and sexes, fleets and sims follow it. |
| `fleet_ageing_error` | A fishery reading otoliths and a survey reading scales do not misclassify the same way, so each fleet may have its own matrix. Both default to the shared one, and a model written before these existed has to come out bit for bit unchanged. |
| `fleet_order_same_model` | The order fleets are entered in does not change the model (1e-10). Three fishery fleets and two surveys, each with its own data, selectivity, catchability and fishing mortality, are entered in two orders, and the population and the joint likelihood agree, and each fleet’s own outputs follow it to its new position. |
| `gradient_consistency` | The analytic gradient against a finite difference of the objective, and the score against zero on data the model generated itself. |
| `growth_devs_penalty_two_pop` | The penalty on iid growth deviations with two populations in two regions, i.e. the sum over every population and region of the normal density of its deviations at its own sd, by hand (1e-8). Each population and region has a different sd, so one left out or read at another’s sd would show. |
| `growth_devs_projected_years` | Growth deviations when the model has projected years (n_proj_yrs_devs \> 0), under growth by year and growth followed by cohort. The fitted years have to match the same model without projected years (1e-12), the penalties match densities by hand (1e-10), the projected deviations follow from the last fitted ones (1e-6), and the operating model grows fish as the fit does (1e-10). |
| `init_naa_brute_force` | Initial numbers at age under each init_age_strc against a population run for 200 years at constant recruitment (1e-8). Two regions, seasons, sexes and fleets, with discards, under every movement timing. Mortality, movement, selectivity and retention differ by region, season, age and sex. |
| `integration_move_timing_diffusion` | Does the likelihood point back at the diffusion rate that generated the data, at every move_timing? |
| `integration_move_timing_end_to_end` | move_timing through a whole model rather than one operator, i.e. the array shapes, the argument wiring, and the branches that only run under continuous movement. |
| `integration_move_timing_om_em_parity` | A self test can only recover the truth if the simulator applies move_timing everywhere the estimating model does. Three places once defaulted to movement before mortality inside the simulator, i.e. spawning-time biomass, the initial age structure, and the SSB0 behind the curve. |
| `integration_move_timing_selftest` | Reference points have to be a fixed point of the projection under every move_timing, the diffusion rate has to be recoverable, and spawning biomass the same stepped one season or several. Region-specific mortality is what makes the three timings tell apart. |
| `lik_correlation_bias_correction_hand` | Likelihoods with a correlation or a lognormal bias correction, against a multivariate normal written out by hand (1e-8), i.e. the logistic normal with a positive correlation across bins and across sexes, the at-age block correlated over years and ages, and the index residual likelihood with the bias correction on. |
| `lik_dirmult_multinomial_limit` | The Dirichlet-multinomial fit through the whole model tends to stats::dmultinom of the counts as theta grows (1e-4 at ln theta 14, the gap closing as 1 / theta), sits a constant away from the multinomial option whatever the parameters, and each region and fleet reads its own theta. |
| `lik_edge_cases_hand` | Likelihood pieces at their edges, against values worked out by hand (1e-10), i.e. the logistic normal with empty bins dropped when one, two or three bins are left, the total index standard deviation under each form, and the symmetric beta prior. |
| `lik_missing_year_own_component` | One year of one data source taken out lowers that source’s likelihood by the log density of the values taken out (stats::dnorm on the log scale, stats::dmultinom for compositions, 1e-8) and moves nothing else. A catch recorded and switched off is a closure, which is a different model, and is checked apart. |
| `logistnormal_miss0` | The logistic normal with the zeros dropped, where it renormalizes over the bins that are left, scales the variance by the input sample size, and takes the change of variables off. |
| `logistnormal_one_log_ratio` | A logistic normal composition left with exactly two positive bins has a single log ratio, so its covariance is 1 x 1. Subsetting a matrix down to 1 x 1 drops it to a number, and diag(rep(x, 1)) reads x as a size, so on plain numbers these cells used to stop (or take the wrong size) before the density was evaluated. |
| `mat_exp_dense` | The matrix exponential takes a dense matrix as it is given. It is checked here against the same matrix made sparse first, with plain numbers and on a tape, and the seasonal operator is checked against its closed form. |
| `model_analytic_q_blocks` | An analytically solved catchability is taken out of the likelihood rather than estimated, and solved inside each catchability time block, so a blocked q gets one value per block rather than one pooled value for the whole series. |
| `model_distributions` | The densities the package adds to R’s own, with each against its closed form or a special case of a standard distribution, and where each is maximized. |
| `model_growth_options` | Growth options no other test checks, i.e. seasons, several strata, the plus group choice, cohort growth with no deviations, and the parameter, sharing and year maps Setup_Mod_Biologicals builds. |
| `model_growth_semipar` | Time-varying and semi-parametric growth. The first moves the growth parameters year by year, off each year’s curve or cohort by cohort. The second adds a year-by-age surface of deviations to mean length at age. |
| `model_growth_wham_parity` | The growth module against the growth branch of WHAM (timjmiller/wham, branch growth). The reference values come from WHAM’s own C++, built by dev/wham_growth_bridge/make_wham_growth_reference.R. |
| `model_growth` | The growth module against the SS3 conventions it reproduces, then against the model that read growth as data, where, with parameters chosen to regenerate the size-age transition a test setup was built from, the objective and its gradient have to match that model. |
| `model_init_naa` | The initial age structure by iterating the annual cycle (init_age_strc 0), where enough passes reach the unfished ages worked by hand, and one pass does not. Every option against a long run is in test-init_naa_brute_force.R. |
| `model_lik_comps_empty_bins` | The written out multinomial with nothing added to the proportions, where a bin observed empty adds zero rather than 0 \* log(0), so addtocomp = 0 gives the multinomial’s likelihood instead of NaN, and nothing else changes. |
| `model_lik_comps_osa` | One-step-ahead composition residuals, i.e. what pack_comp_osa writes for each likelihood, and that eval_comp_osa reads it back and prefers the proportions the data were drawn from. |
| `model_lik_comps` | The composition likelihoods, i.e. every likelihood against every composition type, with the sample size, the weight, empty bins, ageing error and a perfect fit. |
| `model_lik_tags_reporting_fleets` | A recovery-conditioned tag likelihood conditions on the recaptures it fits, so a fleet that reports no tags adds nothing to its total. The Dirichlet-multinomial reads that total directly. |
| `model_lik_tags` | The tag recapture likelihoods, each against its density written out by hand, both called directly and packed through the one-step-ahead residuals. |
| `model_movement_steps_refpts` | move_steps beyond the fit, i.e. reference points, spawning biomass per recruit, projections (post hoc and in the objective), the movement prior and the simulation each move a split season through its steps in order. Steps at the same rates give the unsplit answers; turning steps give answers that agree with one another. |
| `model_movement_steps` | move_steps splits seasons into steps, each with its own CTMC rates. The steps from their lengths, the setup that repeats ctmc_move_dat for each step, Get_Movement’s step rates, and a whole model where steps with the same rates give the unsplit model’s likelihood. |
| `model_movement` | Get_Movement under both forms, i.e. a fixed matrix passed through, unstructured logit movement, and the continuous-time generator with its diffusion bounds, taxis and region deviations. |
| `model_objective_caal_report` | The joint arrays at age and length reported under do_caal. Nothing is fit to them, so what matters is that they are the joint distribution they claim to be, so summing over length gives the catch or index at age, summing over age gives it at length, and the objective does not move. |
| `model_objective_discard_pop` | Population-specific discards. Every other test setup supplies discards in aggregate only, so their likelihood and the weight that takes it into the objective are reached nowhere else. |
| `model_objective_fixed_selex_length` | Selectivity supplied as a fixed array over length bins, for the fishery, retention and the survey at once. No other test sets a fixed curve alongside a length based selectivity type, so the branch reading the input into the length arrays runs nowhere else. |
| `model_objective_jnll_decomposition` | The joint negative log likelihood has to equal the weighted sum of the components the model reports, and each weight has to scale only its own component. |
| `model_objective_priors_penalties` | Each prior and penalty is one line of the objective that no other test switches on. Each is checked by evaluating with the term off, then on, and reading the difference against the value worked out by hand from the prior’s own mean and standard deviation. Nothing is optimized. |
| `model_objective_ret_selex_length` | Retention selectivity estimated over length bins rather than ages. No other test sets retention to length, so the branch picking the length bins and the one mapping the curve onto ages through the size-age transition run nowhere else. |
| `model_obs_catch_at_age_whole_array` | Catch and discards at age are one product each over every slice, formed ahead of the observation loops. Checked slice by slice against the Baranov catch equation on unequal dims, with numbers at age carrying the model’s extra year, and under move_timing = 2 against the season-integrated abundance, passed in or built by the function itself. |
| `model_obs_fishery_survey` | The observation models, i.e. the Baranov catch equation, catch and discards in numbers or biomass, the index at mid-season survival, catchability, and selectivity at length. |
| `model_obs_index_options` | Index likelihoods and what an index can be fit to, i.e. lognormal, normal and multivariate normal, an index restricted to some ages, and catchability solved analytically or estimated. |
| `model_obs_tagging_partial_season` | Tags released part way into a season, where F over Z has to stay a death fraction, two partial steps have to compose into a full season, and recaptures have to match integrating the dynamics. |
| `model_obs_tagging_release_attr` | Spreading a release across regions, ages and sexes, where the totals and the marginals along the attended dimensions have to survive, and the weights come from selectivity or numbers at age. |
| `model_obs_tagging` | The tag observation model, i.e. reporting rates off the logit scale, recaptures in the release year by the Baranov form, and tags decaying and accumulating into the plus group across years. |
| `model_osa_conditional` | The conditional factorizations behind the one-step-ahead composition residuals. Each peeled bin has to be the exact conditional of the likelihood being fit at every candidate value oneStepPredict sweeps over, not only at the observed one, which is why these run on a tape, since off the tape the frozen observed counts and the candidate are the same numbers and nothing is tested. |
| `model_penalty_options` | The selectivity centering penalty and the recruitment penalty weights, i.e. what each penalizes, that a weight array selects years, and the shapes Setup_Mod_Weighting refuses. |
| `model_population_dynamics` | One year of population dynamics in one region, two seasons and three ages, with recruitment entering at age 1, mortality within the seasons, and ages advancing into the plus group across the year. Mean recruitment is used so the insertion step is exactly R0 times the region share. |
| `model_precision` | The 3D precision matrix over age, year and cohort, which is square, symmetric and positive definite under both variance forms, and the correlations putting entries where they belong. |
| `model_R0_blocks` | Time blocks on R0. Under mean recruitment R0 is mean recruitment, so a block is a productivity regime; under a stock-recruit form it is the curve’s scale. |
| `model_selectivity_bicubic` | A bicubic selectivity surface over year and age nodes, for fishery, survey and retention curves, i.e. the node grid through setup, the year blocks, and the smoothness penalties. |
| `model_selectivity_bin_devs_fleet` | Bin-override deviations read the fleet being built. ln\_\*sel_bin_devs is \[region, year, bin, sex, fleet\]. Get_Selex_Array once passed the whole array to Get_Selex, which reads fleet 1, so every fleet took fleet 1’s overrides. |
| `model_selectivity_nonparlog` | Non-parametric selectivity on the log scale, standardized so each year averages to one, and the per-bin overrides that give named bins their own free deviations. |
| `model_selectivity_timevary` | Deviations on the selectivity parameters, one form at a time, i.e. which parameters each moves, on what scale, and that a deviation of zero leaves every form as it was. The rest of the suite covers the deviations only on the logistic and non-parametric curves. |
| `model_selectivity` | Every selectivity form Get_Selex offers, each against what its parameters mean, and the deviations that move it over time. |
| `model_sr_ref_yr_R0` | The R0 scaling spawning biomass per recruit into S0 and the R0 in the curve’s numerator are the same year’s value. Steepness is recruitment at a fifth of S0 as a fraction of R0, so drawing them from different years leaves the unfished state off the curve. |
| `model_transition_implicit_expm` | The implicit option swaps the matrix exponential for (I - A/n)^-n, which every continuous movement operator routes through. Three things make that safe, i.e. no substeps is bit for bit the exponential, the operator keeps non-negative fractions and exact abundance, and it converges. |
| `model_transition_steps` | Seasons split into steps, each with its own movement rates, where one step is the unsplit season, equal rates in every step are too, the steps go in time order, and the season-integrated abundance and the survey, spawning and tag release times cut the steps where they should. |
| `model_transition` | The seasonal operator, with movement before, after or during mortality, and where the three have to agree. Also the season-integrated abundance, spawning and survey timing, and the plus group. |
| `model_unfished_equilibrium_movement` | An unfished three-region run, regions differing in weight and maturity, stays at equilibrium in every year, so SSB and Dynamic_SSB0 equal S0 from the per recruit table and recruitment equals R0 (1e-10), and the self test’s OM agrees. |
| `move_pe_map_mirror` | Checks map_move_devs takes cells out of the movement penalty, i.e. one at a time under the iid forms (1e-12), the way a dsem takes a series over, and a whole block at a time under ar1. |
| `multi_population` | Multi-population models, which nothing else in the suite evaluates. Every packaged dataset is single-population, the tests that build n_pop \> 1 only exercise truncate_yr, and the one worked example (r_natal-homing-pop-lrgr-rg.Rmd) has eval = FALSE on the chunk that fits. |
| `no_dispersal_single_pop` | A single population under rec_region_prop_spec = “no_dispersal” stopped with “Comparison is generally unsafe for AD types”, since the recruitment penalties tested its regional share against zero. |
| `null_defaults` | Inputs that are not given default to NULL. Leaving one out, passing NULL and passing NA (the older default) all build the same input list, and an input that is needed but left NULL is still refused. |
| `option_codes` | Checks that a categorical option given as its integer code builds the same model as its name, and that an unknown code stops with the option’s name. |
| `osa_observation_helpers_hand` | The helpers that read an observation handed over by RTMB::oneStepPredict (exact), i.e. the values, the keep indicator in the first column, and the lower and upper CDF indicators in the second and third. A plain vector, as in ordinary fitting, reads as all kept with no CDF terms. |
| `plot_tag_release_cells` | get_data_fitted_plot marks each tag release in its own region, year and season, and nowhere else. |
| `pop_data_sources` | The population-specific data sources against the objective. Before this, nothing in the suite fit population-specific catch, indices or compositions, so those blocks could break without a failure. |
| `pop_sources_likelihood_hand` | The population-specific catch and fishery index likelihoods, cell by cell against a lognormal written out by hand (1e-8), with the lognormal bias correction off and on, and with an observed index of zero, where the small constant inside the log is all that is left. |
| `prior_jacobian_hand` | prior_jacobian = 1 adds the log-Jacobian of each transformation to its natural-scale prior. Each term is checked against the stated prior’s own distribution, by integrating the prior over the estimated parameter. |
| `projected_deviations` | Every kind of yearly deviation in the projected years (n_proj_yrs_devs \> 0), other than growth (test-growth_devs_projected_years.R). The fitted years (1e-8) and the integrated likelihood (1e-6) are those of the same model without projected years, each projected deviation follows from the last fitted one (1e-6), a closed loop is the same from either fit (1e-10), and projected movement is compared with survivors by hand (1e-10). |
| `rec_bias_ramp_initial_ages_hand` | The recruitment bias ramp over the initial ages and the model years, against the ramp worked out by hand (1e-12), with the four ramp years placed so that initial ages sit on each part of it and on its break points, i.e. rising, full, falling and off. |
| `rec_init_age_devs_shared_length` | Setup_Mod_Rec under equil_init_age_strc = “stoch_shared_ages” stops with its own message, naming the length init_age_devs_shared needs, when the vector is the wrong length. |
| `recdev_first_year_penalty` | The first year’s recruitment is that year’s age one abundance, which under an equilibrium start belongs to the initial condition. dont_pen_recdev_first leaves those years estimated while taking their penalty away, which mapping them off would not do, since that fixes them instead. |
| `recruitment_devs_each_year` | Every recruitment deviation multiplies its own year’s recruitment by exp(deviation) and leaves earlier years alone (1e-10), the first and the last year included, under recruitment a year after spawning and in the same year. |
| `recruitment_lag_steepness` | Steepness and the recruitment lag, read off the fitted model’s own recruitment (1e-10). A spawning biomass at 0.2 of unfished gives h times R0, one at unfished gives R0, and a change to spawning biomass in a year first reaches recruitment rec_lag years on. Unfished spawning biomass is a hand sum under age-varying mortality. |
| `recruitment_population_deviations` | Yearly deviations on each population’s proportion of the recruits, when every population is on one stock-recruitment curve. They move recruits between populations and leave the total to the shared recruitment deviation. |
| `recruitment_seasonal_growth` | Growth that starts when each population settles, with parameters shared by groups of populations. Sizes are checked against the growth curve at the age since settlement (1e-10), and the operating model against the model. |
| `recruitment_seasonal_options` | Seasonal proportions of recruitment that vary by year, recruits that settle partway through a season, and several populations on one stock-recruitment curve. Each is checked against its definition by hand (1e-10), against the model it reduces to (1e-10), and in the operating model against the estimation model (1e-8). |
| `recruitment_seasonal_projection` | Projections and reference points when recruits settle partway through a season, their seasonal proportions vary by year, and several populations are on one stock-recruitment curve. Long projections have to settle at the biomass the reference points give (1e-6), and the projection inside the model has to match the one outside it (1e-8). |
| `recruitment_seasonal_simulation` | Seasonal recruitment options through the tools around the model. The operating model draws the proportions’ deviations from the process they were fitted under, the closed loop goes on from the fit, peels keep the years they should, and the estimated proportions and deviations come back from data without error. |
| `region_anchored_sharing` | The sharing specs anchored on region one and copied fleet maps region blind, which silently mapped selectivity off for any fleet whose data sit in a later region. |
| `region_sex_order_same_model` | The order regions are entered in does not change the model, since each region keeps its numbers, catch, indices and likelihoods wherever it sits, and the objective is the same (1e-10). The same for the sexes, apart from spawning biomass, which is of whichever sex is entered first. |
| `report_derived_standard_errors` | The derived quantities reported with uncertainty (log spawning biomass, recruitment, total biomass and the unfished series) each have a standard error, are the log of the reported array in the report’s order (1e-8), and end in the last data year. Fitted on dusky, with the order checked on a three-region model. |
| `retention_at_length` | Fleets that both select and retain by length. The fish such a fleet takes of an age are not the average fish of that age, so landings and discards are compared with sums written out length by length (1e-10), in the model and the simulator. |
| `retention_discard_reductions` | Retention and discard mortality at their limits give models that are already known (1e-10), where everything retained is the model with no discards, every discard dying is that model’s population with its catch split into retained and discarded, and no discard dying is the model fished at the retained share of F. |
| `scale_R0_population` | Multiplying unfished recruitment by k multiplies numbers, biomass, catch and indices by k and leaves every ratio alone (1e-10), i.e. depletion, selectivity, fishing mortality and the composition likelihoods. Fishing mortality is a parameter here, so a larger stock is fished at the same rate. |
| `score_mean_zero` | The likelihood against itself, through the data it generates. If the data really were drawn from the model at some parameter value, the gradient of the negative log likelihood there is a mean-zero random vector, maximum or not, so it can be checked without fitting. |
| `seas_aggregated_obs` | Data set to “aggSeas” are fit once a year against the season total rather than once a season. Checks the parser, the one observation a year rule, that a fleet reporting annually still fishes every season, that the likelihood reads the year total, and that a fishery index weighs seasons by F. |
| `seasonal_natmort` | Natural mortality has a season dimension and holds a rate per year, so mortality in a season is that rate times the season’s duration. One season block has to be numerically what the package did before, and more than one has to put the rate in the season it was asked for. |
| `sel_devs_fleet_share` | A selectivity deviation series shared over fleets (est_shared_f_x) or regions is one series with one variance, so penalized once, and its sigmas shared the same way, so no sigma is left that no penalty reads. |
| `sel_pe_region_share` | The selectivity process error penalty is evaluated one region at a time, so a deviation series shared across regions must be split over the regions holding it rather than penalized once in each. |
| `selex_bin_scale_seeding` | Starting values stated on a bin scale have to be read on the bin scale the model is using. |
| `selex_desc_dbl_logistic` | The descending and double logistic forms, i.e. the curves against their formulas, the parameter and deviation slots setup gives them, and \*\_sel_devs_pars keeping deviations to the parameters named. |
| `selex_devs_additive` | Selectivity deviations added on the natural scale, where under “additive” a parameter takes par + dev where the default is par \* exp(dev), in the curve, in the penalty and in the operating model’s selectivity alike. |
| `selex_double_normal_hand` | Double normal selectivity against the documented equations written out by hand (1e-10), with both limbs anchored at the end bins, either limb left as its own curve, a plateau height below one, and a start bin above the first. |
| `selex_mean_standardized_two_pop` | Semi-parametric fishery selectivity with two populations and two seasons, where averaged over years and ages it is 1 in each region (1e-10), and every population and season holds the same values, since the deviations are by region. |
| `selex_mean_std` | Semi-parametric selectivity left unscaled (\*\_sel_mean_std = “none”), i.e. the logistic times exp(deviation), where the default also divides by the mean over all years and ages. Without the mean, years more than one apart are not linked. |
| `selex_prior_par_normal` | A “par_normal” selectivity prior row is a normal on the parameter’s natural scale, exp(par), where a “par” row is a normal on the log parameter. |
| `selex_sex_apical_offset` | The apical sex offset against the scale sex offset. A scale multiplies the finished curve so the first and last bins move with it; an apical offset is the height the limbs build to, so those bins stay put. |
| `selex_sex_offset_init_sex_devs` | Male selectivity written as an offset on the female curve, on the parameters or on the whole curve, and initial age deviations estimated per sex with a Gaussian tie between them. Checked at the function level against values worked out by hand. |
| `selex_smoothness_penalty_hand` | Each term of the selectivity smoothness penalty against the sum written out by hand (1e-10), i.e. curvature and first differences across bins and across years, the dome penalty, mean centering, a bin range, weights by year, and the smallest number of bins or years each term can be taken over. |
| `selex_zero_ages` | Ages a fleet does not select when its selectivity is by length. Checked against sums over length done by hand, against releasing every fish of the age alive, in the projected years, and in the operating model. ret_len_input is in helper-retention_at_length.R, with two regions, sexes and fishery fleets. |
| `selex_zero_bins` | Bins a fleet does not select, so their selectivity is exactly zero in every year, the rest of the curve keeps its shape, and the operating model builds the same curve. |
| `sigma_index` | Estimated index observation error. An index has a standard error from its own survey design, and an assessment may additionally estimate a component covering everything that design does not. |
| `spawning_biomass_hand` | Spawning biomass at spawning time with three populations that home and stray, against a hand calculation from the documented equations (1e-10), and the numbers at the spawning point under each movement timing. Two regions, two sexes, and inputs that differ by population, region, age and sex. Recruits then follow from it (1e-8). |
| `spawning_movement_seasonal` | use_spawning_movement turns the spawning movement on in a seasonal model with more than one population, where each population’s fish are counted at its natal region before spawning biomass, without being moved. It defaults to the old rule (on with one season only) and refuses one population. With it on, spawning biomass is the hand calculation in every year, an unfished model stays at equilibrium, and the operating model counts spawners the same way (1e-8), whether the self test builds it or Setup_Sim_Rec does. |
| `steepness_map_and_sel_norm_bins` | Whether steepness is estimated under each recruitment model, and the bins the log-scale non-parametric selectivity averages over, with its default. |
| `tag_helpers_hand` | Small pieces of the tag model against what they should return, listed by hand, i.e. which recapture events are fit, which cohorts are at liberty in a season, and which cohorts share a shedding rate. |
| `tag_season_steps_hand` | Tagged fish through two regions and two years, against a hand calculation written from the equations (1e-8), under each movement timing, with and without the state-space numbers at age factor. Mortality, movement and reporting differ by region and age, and recruits do not move. |
| `tag_whole_array_steps` | Tag movement and the tag likelihood work on every cohort at once. Each is checked here against the same quantity worked out one cohort, age, sex and cell at a time. |

That is 386 test files and 40 helpers.
