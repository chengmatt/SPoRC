# Changelog

## version 1.2.0.9000 (dev-popn-seasons)

- Incorporates population-specific, seasonal, and discarding dynamics.

### Major changes

#### Population structure and dynamics

- Added population-specific (natal homing) and seasonal dynamics to both
  simulation and estimation. Most dimensions now follow population,
  region, year, season, age, sex, and fleet.
- Added movement-after-mortality and continuous movement dynamics.
- Added continuous-time Markov chain (CTMC) movement estimation using
  preference functions.
- Added `move_expm_nsub` to `Setup_Mod_Movement`, allowing CTMC matrix
  exponentials to be evaluated using implicit backward Euler substeps,
  providing a faster alternative for differentiation while preserving
  non-negative fractions and exact survivor catch balance.
- Added `move_steps` to `Setup_Mod_Movement`, which splits each season
  into steps (e.g., months) with their own CTMC movement rates, while
  catch, fishing and data stay by season. Preference and diffusion
  formulas can use `step` and `doy`.
- Added a state-space treatment of the numbers at age via `NAA_re` in
  `Setup_Mod_Biologicals` and `Setup_Sim_NAA_state`. The log numbers
  themselves become random effects for ages two and older including the
  plus group, with the deterministic mortality and ageing step as the
  prediction they are evaluated against. Forms are `"iid"`, `"1dar1_a"`,
  `"1dar1_y"`, `"2dar1"`, `"3dcond"` and `"3dmarg"` over the age-year
  grid, composable with unstructured correlations across populations,
  regions, seasons and sexes.
- The state runs at season boundaries as well as year boundaries.
  `NAA_re_seasons` takes `"annual"` (the default, a state at season one
  only, so the numbers within a year stay deterministic and the
  innovation is purely annual), `"all"`, or an arbitrary set of season
  indices, which need not be contiguous so that states can be placed
  only in the seasons with observations. `NAA_re_season` adds an
  unstructured correlation across the active seasons, and
  `NAA_sigma_seasblk_spec` blocks the process error standard deviation
  over them. `ln_NAA`, `ln_sigmaNAA`, `naa_sigma_blocks`, `NAA_pred` and
  `NAA_scalar` all have the season dim between year and age; saved input
  lists without it are promoted and hold the state at season one.
- Fixed the tag cohort rescale under a state-space fit: it indexed the
  state factor by years at liberty rather than by calendar year, so it
  was correct only for cohorts released in the first model year.
- Added support for local density dependence in reference points for
  meta-population and natal homing models.
- Added uncertainty estimation for reference points.
- Added `F_constraint` to
  [`Do_Population_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md):
  a function, or a list of them applied in order, that reads the catch
  the rule’s F would take in the coming year and moves F so the catch
  stays within what is allowed, solved the same way a catch target is.
  [`catch_cap()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_cap.md)
  caps the catch and
  [`catch_stability()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_stability.md)
  keeps it within the constraints of the previous year’s, each per
  region or, with `scope = "global"`, on the total across regions shared
  in proportion to the rule’s catch. `proj_F_rule` in the returned list
  holds the F before any constraint. The constraints run on a tape: the
  built-in ones decide on the values, through the new
  [`ad_value()`](https://chengmatt.github.io/SPoRC/dev/reference/ad_value.md),
  and the solved F takes two Newton steps on the tape so it has the
  derivative of the implicit solve.
- Added
  [`Setup_Mod_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Projection.md),
  a projection inside the objective. With `n_proj_yrs > 0` the
  population is projected forward inside the model from the terminal
  year under the terminal F, an input F, or reference points given as
  data or solved inside the model (`f_opt = "refpt"`, every option of
  [`Get_Reference_Points()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md),
  whose uncertainty then reaches the projected quantities), fished at
  the F reference point unless `hcr_function` gives a rule (e.g.,
  [`hcr_threshold()`](https://chengmatt.github.io/SPoRC/dev/reference/hcr_threshold.md)),
  with any `F_constraint`, demographics averaged over the terminal years
  or read from the years the fit extended, and mean recruitment times
  the fit’s projected deviations from `n_proj_yrs_devs`.

#### Data and observation processes

- Added population-specific catches, indices, compositions, tagging
  data, discards, and discarded compositions to simulation and
  estimation.
- Recoded tagging to allow fleet-specific reporting rates and missing
  attributes in tagged fish. `conv_tag_t_tagging`,
  `ln_init_conv_tag_mort`, and `ln_conv_tag_shed` are now
  per-release-event vectors rather than global scalars; scalars remain
  supported and are recycled.
  `init_conv_tag_mort_spec`/`conv_tag_shed_spec` accept `"fix"`,
  `"est_shared"`, or `"est_all"`.
- Added internal OSA residuals for catch, indices, compositions, and
  tagging data. Catch, discards and indices use
  `"oneStepGaussianOffMode"` by default.
- Added support for at-age data sources (e.g., ICES-style stock
  assessments).
- Added `SrvIdx_CV` and `SrvIdx_Corr` to
  [`Setup_Sim_Survey()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Survey.md),
  and `FishIdx_CV` and `FishIdx_Corr` to
  [`Setup_Sim_Fishing()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fishing.md),
  so a multivariate normal index can be simulated with an sd that scales
  with the true index and one correlation among years.
  [`condition_closed_loop_simulations()`](https://chengmatt.github.io/SPoRC/dev/reference/condition_closed_loop_simulations.md)
  takes all four.
  [`Setup_Mod_SrvIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md)
  also takes `SrvIdx_Corr`, and
  [`Setup_Mod_FishIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md)
  takes `FishIdx_Corr`, which build the covariance from the index
  standard errors.
- A fishery index is formed from the mean numbers available over the
  season, the numbers the catch is taken from, and `t_fish` is removed;
  fishery size-age keys and weights are read at mid season. A fishery
  index reported once a year (`"aggSeas"`) weighs the seasons by their
  fishing mortality, and a solved catchability uses the same year total
  as the likelihood.

#### Recruitment and fishing mortality

- Added age-0 (`rec_lag = 0`) Beverton-Holt recruitment, driven by the
  same year’s SSB.
- Added `Fdev_model` (`"iid"`, `"rw"`, `"ar1"`) to
  `Setup_Mod_Catch_and_F`, with `Fdev_rho`/`Fdev_rho_spec` for the AR1
  case.
- Fishing mortality deviations now distinguish missing catch
  observations from true recorded zeros: `NA` in `ObsCatch` with
  `UseCatch == 0` estimates F as an active year, whereas an observed
  zero forces `Fmort` to zero.
- Added the ability to parameterize fishing mortality as free annual
  log-F via `ln_F_mean_spec = "fix"`.

#### Biological processes and growth

- Growth parameters can vary over time via `growth_tv_model`
  (`"iid"`/`"rw"`), with support for year- and cohort-specific
  variation.
- Added semi-parametric growth (`growth_semipar`: `"iid"`, `"rw"`,
  `"2dar1"`, `"3dmarg"`, `"3dcond"`) for year-by-age deviations in mean
  length at age.
- Added the Richards growth form (`growth_model = "richards"`), with von
  Bertalanffy growth recovered when `rho = 1`.
- Added flexible size-age and weight-at-age inputs, including
  fleet-specific size-age keys and selection-weighted weight at age.
- Added conditional age-at-length fitting and Francis reweighting.

#### Selectivity

- Added non-parametric, bicubic, logistic-with-asymptote, and fixed
  selectivity forms.
- Added sex-specific selectivity offsets, allowing selectivity
  parameters to be linked across sexes using `"par"`, `"scale"`,
  `"par_scale"`, `"apical"`, and `"par_apical"` forms.
- Added time-, bin-, and surface-based selectivity deviations and
  expanded selectivity smoothness penalties.
- Corrected the double-normal (`"dbnrml"`) selectivity parameterization
  and added flexible anchoring of its ascending limb.
- Added `_NSelBins_<n>` suffixes to selectivity model strings to hold
  bins beyond `n` at the value of bin `n`.
- Added `fish_sel_norm_bins`/`srv_sel_norm_bins` to specify the bins
  over which non-parametric log-scale selectivity is standardized.
- Added descending logistic (`"desclogist1"`) and double logistic
  (`"dbllogist1"`) selectivity forms.
- Added `fish_sel_devs_pars`/`srv_sel_devs_pars` to name the selectivity
  parameters that `"iid"` or `"rw"` deviations apply to.
- Added `fish_sel_devs_form`/`srv_sel_devs_form`, `"multiplicative"`
  (default) or `"additive"`, for how those deviations enter the
  parameters.
- Added a `"par_normal"` selectivity prior type, a normal prior on a
  parameter’s natural scale.
- Added `fish_sel_zero_bins`/`srv_sel_zero_bins` to set selectivity to
  zero at named bins.
- Added `fish_sel_mean_std`/`ret_sel_mean_std`/`srv_sel_mean_std`
  (`"all_years"` or `"none"`) to turn off the mean standardization of
  2DAR1 and 3D GMRF selectivity.
- `Setup_Mod_Rec` has a new `R0_blocks` argument, which takes the same
  string forms as the selectivity blocks (`"none_Pop_p"`,
  `"Block_b_Year_a-e_Pop_p"`) and gives `ln_global_R0` a block
  dimension, together with `R0_ref_block` for the single value the
  initial age structure, the R0 prior, the `ln_rinit` penalty and the
  stock-recruit scale all read. Under mean recruitment an R0 block is a
  productivity regime; under a stock-recruit form it is the curve’s
  scale. `R0_yr` is reported. A model without R0 blocks keeps one column
  and is byte-identical to before.
- An analytically solved catchability is now solved **within each
  catchability time block** rather than pooled over the whole series.
  `srv_q_type` / `fish_q_type` of `"arith"` or `"geo"` previously
  computed one value per region and fleet and discarded `srv_q_blocks` /
  `fish_q_blocks` silently, so a blocked analytic q looked configured
  and did nothing. Each block is now solved from the observations it
  owns, a block with none takes the pooled value, and a fleet with a
  single block is unchanged to machine precision.

#### Reference points

- Reference points now support local density dependence for
  meta-population and natal homing models.
- Added uncertainty estimation for reference points.
- `Get_Reference_Points` now uses growth-derived weight at age from the
  model report rather than the data placeholder.
- [`Get_Reference_Points()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md)
  and
  [`Get_Reference_Point_Uncertainty()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Point_Uncertainty.md)
  read `t_spawn` from the fitted model when it is not given. It
  defaulted to 0 before.
- [`Do_Population_Projection()`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md)
  returns `proj_DAA`, the dead discards at age.
- [`Get_Reference_Points()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md)
  has a new `calc_rec_yrs` argument, the model years mean recruitment is
  averaged over for SPR biomass reference points, as an alternative to
  the `calc_rec_st_yr:(n_years - rec_age)` window, so the mean can run
  to the terminal year or skip years. It is passed through
  [`get_key_quants()`](https://chengmatt.github.io/SPoRC/dev/reference/get_key_quants.md),
  [`get_closed_loop_reference_points()`](https://chengmatt.github.io/SPoRC/dev/reference/get_closed_loop_reference_points.md)
  and
  [`Get_Reference_Point_Uncertainty()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Point_Uncertainty.md).
  The mean recruitment is also now returned as `mean_rec`
  `[n_pop, n_regions]` under every method.

#### Case studies and applications

- Added BSAI Atka mackerel, West Coast sablefish, EBS Pacific cod, North
  Sea sand eel, GOA Rex Sole, BSAI Northern Rock Sole case studies
  bridging recent assessments.
- Added a GOA walleye pollock case study bridging the 2026 `Rceattle`
  models 26a and 26b.
- The EBS walleye pollock case study now bridges the 2026 `Rceattle`
  base model (Model 26.0), with its data in `sgl_rg_ebswp_m26_data`.

#### Model fitting and diagnostics

- Added dynamic structural equation models via `Setup_Mod_DSEM`, linking
  recruitment, growth, movement, catchability and the numbers at age to
  each other and to covariates through arrow notation.
- A dsem series with an sd of zero is solved out with sparse matrices,
  so a large dsem with one now builds in seconds.
- `Setup_Mod_Movement` and `Setup_Mod_Tagging` no longer need to be
  specified; `fit_model` fills their off settings, movement for one
  region only.
- Added `bias_correct_pe` and `bias_correct_oe` to `Setup_Mod_Dim` and
  `Setup_Sim_Dim`. `bias_correct_pe` takes `"none"`, `"rec"` (the
  default, and what every model did before it existed) or `"all"`, and
  decides which process deviations are centered on minus half their
  marginal variance: recruitment and the initial ages under `"rec"`,
  those plus the numbers at age state under `"all"`. `do_rec_bias_ramp`
  and `bias_year` still scale the recruitment part. `bias_correct_oe`
  predicts a lognormally fit observation at its mean rather than its
  median, covering indices, catch, discards and the age-disaggregated
  sources.
- Added `prior_jacobian` to `Setup_Mod_Dim`. `1` adds the log-Jacobian
  to priors stated on the natural scale of a log or logit parameter,
  once for each parameter the map leaves estimated, for sampling the
  posterior; `0` (the default) leaves every prior as it was.
- Recruitment deviations under `RecDevs_model = "ar1"` are now mean
  unbiased, centered on minus half the stationary variance rather than
  on zero. A random walk takes no correction, since it has no stationary
  variance.
- `Setup_Sim_Rec` gained `sigmaR_switch`, so the operating model reads
  the early and late recruitment sigma by year as the estimation model
  does. It previously used the late value in every year.
- Improved Newton refinement in `fit_model` by obtaining the Hessian
  directly from the AD tape rather than finite differencing. The last
  Hessian is returned as `$hessian`.
- Added `newton_hessian` to `fit_model`. `"exact"` (the default) is the
  tape Hessian above, and `"diff"` differences the gradient instead, for
  models whose tape Hessian does not fit in memory.
- Added `ctmc_diffusion_bounds = "sg"`, the Scharfetter-Gummel flux with
  : diffusion and taxis go into one rate that is positive and smooth
  everywhere, central at small taxis and upwind at large. It has none of
  the softplus’s hinge, where an edge that taxis nearly cancels sits at
  a bend of width `ctmc_diffusion_eps` that the optimizer crawls along,
  nor its floor of `eps * log(2)`.
- `fit_model` no longer takes a Newton step that raises the largest
  absolute gradient. With an indefinite Hessian the step could leave the
  `nlminb` optimum for a worse point; refinement now stops there
  instead.
- Added `tape_config` and `tmb_config` to `fit_model`, passed to
  [`RTMB::TapeConfig()`](https://rdrr.io/pkg/RTMB/man/Tape.html)
  (`vectorize`, `atomic`, `comparison`) and
  [`TMB::config()`](https://rdrr.io/pkg/TMB/man/config.html) (such as
  `tmbad.sparse_hessian_compress`) for the fit only; the session’s
  settings are restored afterward.
- Added `do_sdrep` to `fit_model`. `TRUE` runs `RTMB::sdreport` at the
  fit, returned as `$sd_rep`, and `post_optim_sanity_checks` on it,
  returned as `$post_optim_sanity_checks`;
  `post_optim_sanity_checks_control` sets the gradient, standard error
  and correlation tolerances, and any left out take their defaults; any
  other name stops the fit with an error. The default `FALSE` skips
  both.
- Added
  [`label_dims()`](https://chengmatt.github.io/SPoRC/dev/reference/label_dims.md),
  which returns a copy of the report, the parameter list or the data
  list with every array’s dims named (`Pop`, `Region`, `Year`, `Seas`,
  `Age`, `Len`, `Sex`, `Fleet`, and `Block`, `Sel_Par`, `Bin` and so on
  for block and parameter dims) and labeled with calendar years, model
  ages and length bins, so
  [`reshape2::melt()`](https://rdrr.io/pkg/reshape2/man/melt.html) gives
  named columns. The lists themselves are left as they were, since the
  model and the plotting and diagnostic functions read their arrays by
  position.
- Added 95% confidence intervals for SDNR based on a chi-squared test
  for OSA residuals.
- Added OSA residuals for time-series observations, compositions, and
  tagging data.
- Added `data$extra_nll`, a likelihood from outside the package: a
  function `(pars, env)` whose value is added to the joint likelihood
  (reported as `extra_nLL`), where `env` is the objective’s environment,
  so the function can read anything the model computes (movement,
  mortality, numbers at age, spawning biomass, selectivities, …).
- `do_likelihood_profile` warns when `random` is set that the marginal
  in `jnLL_df` can be looked at but not the data components, since the
  random effects couple the data sources. The Laplace term is returned
  as `laplace_nLL_df`.
- With `random` set, `fit_model` adds `marginal_nLL` and `laplace_nLL`
  to `obj$rep`, and `get_nLL_plot` shows the marginal as the total.
- `fit_model` returns a list of class `sporc_fit` with `print`,
  `summary`, `logLik`, `coef`, `vcov`, `confint`, `as.data.frame` and
  `plot` methods, so `AIC(fit_1, fit_2)`,
  `as.data.frame(fit, what = "SSB")` and `plot(fit, type = "selex")`
  work. The general format of these functions remain unchanged.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) works on the
  results of `do_retrospective` and `get_osa` as well, and plot what
  `get_retrospective_plot` and `plot_resids` plot.

### Improvements

- Numeric and character codes are both accepted for simulator dynamics,
  matching the estimation model.
- Every categorical setup option takes its name or its integer code;
  `move_type` and `move_timing` take names (`"unstructured"`, `"ctmc"`;
  `"movement_first"`, `"mortality_first"`, `"simultaneous"`).
- Added a shared process-error sharing-spec helper
  (`build_pe_map`/`build_shared_spec_map`); migrated `sigmaF_spec`,
  `sigmaC_spec`, `sigmaR_spec`, `Fdev_rho_spec`, and `do_Fmort_mapping`
  onto it (for developers).
- Refactored movement’s continuous process-error map and log-likelihood
  onto the same shared code (for developers).
- Newton refinement in `fit_model` now takes its Hessian from the AD
  tape (`obj$he`) instead of finite-differencing, and stops early on a
  non-finite Hessian.
- Index ranges built from
  [`length()`](https://rdrr.io/r/base/length.html),
  [`nrow()`](https://rdrr.io/r/base/nrow.html),
  [`ncol()`](https://rdrr.io/r/base/nrow.html) and
  [`dim()`](https://rdrr.io/r/base/dim.html) now use
  [`seq_along()`](https://rdrr.io/r/base/seq.html) and
  [`seq_len()`](https://rdrr.io/r/base/seq.html), so an empty object
  gives no iterations instead of the indices 1 and 0. Semicolon chains
  are split one statement per line, `T`/`F` are written as
  `TRUE`/`FALSE`, two `if()` conditions use `&&`, operators have spaces
  around them, blocks that sat 2 or 4 spaces off their braces are
  re-indented, and multi-line pipelines put each step on its own line
  (for developers).
- `catch_to_F_singlefleet()` and `catch_to_F_multifleet()` are replaced
  by
  [`catch_to_F_om()`](https://chengmatt.github.io/SPoRC/dev/reference/catch_to_F_om.md),
  which converts catch advice by region, season and fleet into the
  operating model’s F by running the year through the operating model’s
  own dynamics, solved with Newton steps on an
  [`RTMB::MakeTape()`](https://rdrr.io/pkg/RTMB/man/Tape.html) tape of
  each season’s catch.
- Improved gamma dome selectivity parameterization (`Selex_Model = 1`)
  returning NaN at extreme optimizer guesess. Should give equivalent
  results to the old form.
- Expected compositions are normalized once, after ageing error, which
  gives the same likelihoods with a shorter random effects hessian (GOA
  pollock 26b gradient 37% faster).
- The tag likelihood adds `addtotag` once per pooled cell after summing
  the predicted recaptures, the same values with a shorter tape.
- Logistic normal compositions no longer normalize the expected values,
  which their log ratios cancel; the same likelihoods, a BSB gradient
  44% faster.
- The zeros dropped logistic normal (types 5 and 6) is written bin by
  bin, a sum of normals or a chain of conditional normals, without
  forming its covariance.
- The operating model draws the standard normals behind every
  recruitment, initial age, numbers at age and catchability deviation in
  [`Setup_sim_env()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
  before the first year, so management procedures run at one seed see
  the same process error. Simulations at an existing seed give different
  draws than before.
- abind, data.table, here, randtests, cowplot, gridExtra and igraph are
  no longer needed to install SPoRC; the last three are suggested, for
  the nLL and key quantities tables and
  [`plot_dsem_dag()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_dsem_dag.md).
  [`get_model_rep_from_mcmc()`](https://chengmatt.github.io/SPoRC/dev/reference/get_model_rep_from_mcmc.md)
  now returns data frames, and
  [`plot_all_basic()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_all_basic.md)
  reads a relative `out_path` from the working directory.
- The initial abundance in
  [`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md)
  is set by `InitDevs_type` (`"equil"`, `"devs"`, `"free"`),
  `InitDevs_ages` (`"all"`, `"no_plus"`, or shared ages) and
  `Use_InitDevs_pen`. `equil_init_age_strc`, `init_age_devs_shared` and
  `init_age_strc = "free"` are still read when none of these are given.
  [`Setup_Sim_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md)
  takes `InitDevs_type` and `InitDevs_ages` too, with
  `InitDevs_ages = "all"` by default as before.
- Setup arguments that defaulted to `NA` (e.g., `Fixed_Movement`,
  `SizeAgeTrans`, `bias_year`, `conv_tagged_fish`) now default to `NULL`
  for consistency. Passing `NA` still works.
- [`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md)
  stops when `do_rec_bias_ramp = 1` and `bias_year` does not give all
  four breakpoints, which did not use the bias correction silently
  before.

### Bug Fixes

- Fixed `virgin_pop_b_ref_pt` under `what = "independent_MSY"` with
  several populations scaling a population’s own unfished spawning
  biomass by its total R0, where every other term uses its R0 in that
  region.
- [`Setup_Mod_Movement()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md)
  and
  [`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md)
  now stop when a row of `Fixed_Movement` or
  `sgl_seas_spawning_movement` does not sum to one, or when the matrix
  is only partly given. Both were accepted before, the second by filling
  in the default.
- Fixed unfished spawning biomass per recruit and the reference points
  applying natal homing after the `t_spawn` mortality under
  `move_timing = 0`, where the population dynamics apply it before. An
  unfished natal homing model with mid-year spawning now starts at
  equilibrium.
- Fixed the initial age structure applying fleet discard mortality by
  age position rather than by fleet, which mattered only under a fished
  initial equilibrium with discards and a discard mortality that differs
  among fleets.
- Fixed `get_par_est_info` reporting the variance of a random effect in
  `SE_Val` rather than its standard error.
- Fixed `do_likelihood_profile` and `do_jitter` reporting `jnLL` at the
  random effect mode under random effects, rather than the marginal the
  fit minimizes.
- Fixed the time-varying selectivity smoothing penalty not being applied
  in the first year.
- Fixed the projection dropping the AD class when joining assessment and
  projected spawning biomass for the stock-recruit curve, which took
  recruitment off the tape.
- Fixed
  [`do_runs_test()`](https://chengmatt.github.io/SPoRC/dev/reference/do_runs_test.md)
  returning a NaN p-value when the runs test has too few runs for a
  variance (a two-point series, or zeros with every other residual one
  sign). It now returns 0.001, as it already did for a series with no
  sign changes.
- Fixed the aggregated Dirichlet-multinomial composition likelihood
  (`_Type = 0`) not adding `addtocomp` to the expected and observed
  proportions.
- Fixed simulating a Dirichlet-multinomial composition stopping in a
  year with no sample.
- Fixed
  [`get_comp_prop()`](https://chengmatt.github.io/SPoRC/dev/reference/get_comp_prop.md)
  mixing regions and bins in aggregated compositions (`_Type = 0`) with
  more than one region. The likelihood was not affected.
- Fixed `fit_model(model = )` stopping on a model that is not SPoRC’s,
  where there is a data list w/o `n_regions`.
- Fixed `rec_region_prop_spec = "no_dispersal"` with one population
  stopping with “Comparison is generally unsafe for AD types” in the
  recruitment penalties.
- Fixed `get_closed_loop_reference_points(use_true_values = TRUE)`
  stopping on an operating model built without a fit.
  [`Setup_sim_env()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md)
  now defaults `sgl_seas_spawning_movement` to complete natal homing, as
  [`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md)
  does.
- Fixed
  [`condition_closed_loop_simulations()`](https://chengmatt.github.io/SPoRC/dev/reference/condition_closed_loop_simulations.md)
  drawing every index as lognormal whatever the fit’s likelihood, which
  read the standard errors of normal and multivariate normal indices as
  log scale. It now uses the fit’s `SrvIdx_LikeType`, `SrvIdx_Cov` and
  `UseSrvIdx` (and the fishery versions), which can also be supplied
  extended over the projection years.
- Fixed
  [`run_annual_cycle()`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md)
  stopping with `could not find function "get_sim_rec_seas_prop"` when
  the closed loop is run from a script.
  [`Setup_sim_env()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md)
  now adds the missing recruitment functions to the simulation
  environment.
- [`get_key_quants()`](https://chengmatt.github.io/SPoRC/dev/reference/get_key_quants.md)
  no longer requires `t_spawn` in `reference_points_opt`. Left out, it
  reads `data$t_spawn`, as
  [`Get_Reference_Points()`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Reference_Points.md)
  and the projection do.
- Fixed
  [`get_logistN_Sigma()`](https://chengmatt.github.io/SPoRC/dev/reference/get_logistN_Sigma.md)
  with one bin returning an empty matrix, or an identity sized by the
  variance, instead of the variance.
- Fixed `rec_seas_prop_spec = "est_shared_pop"` sharing one parameter
  across every season, rather than one per season shared across
  populations.
- Fixed selectivity bin overrides (`*_sel_bin_dev_bins`) reading fleet
  1’s deviations for every fleet.
- Fixed
  [`get_optim_param_list()`](https://chengmatt.github.io/SPoRC/dev/reference/get_optim_param_list.md)
  returning `NA` for a random effect with no `mapping` entry.
- Fixed `equil_init_age_strc = "equil"` with
  `InitDevs_spec = "est_shared_r"` or `"est_shared_pop_r"` estimating
  one unpenalized parameter across every initial age, rather than none.
- Fixed shared initial ages reading the shared values as age positions
  in the penalty and the self-test draw, which left a shared age
  unpenalized when the values did not match its first age (e.g.,
  `c(1, 1, 2, 2)`). The self test now also gives the later ages of a
  shared age its first age’s draw.

## version 1.1.0

Release Date: 2026-3-31

### Major changes

- Added capability to estimate movement using continuous time Markov
  chains (CTMC) using preference functions.

### Bug Fixes

- Fixed bug to allow for size-based selectivity in the estimation model.

## version 1.0.0

Release Date: 2025-11-24

### Major changes

- First stable public release of SPoRC.
- Introduced a modular framework for estimating age-, sex-, season-, and
  region-structured population dynamics.
- Added closed-loop simulation and management strategy evaluation (MSE)
  capabilities.
