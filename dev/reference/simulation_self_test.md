# Conduct a simulation self-test

Runs a self-test of a fitted RTMB model by simulating new datasets from
the fitted model (the operating model) with
[`Simulate_Pop_Static`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md),
refitting the estimation model to each dataset, and comparing the
estimates to the true values used for simulation. It can be run
sequentially or in parallel.

## Usage

``` r
simulation_self_test(
  data,
  parameters,
  mapping,
  random,
  rep,
  sd_rep,
  n_sims,
  newton_loops = 3,
  do_sdrep = FALSE,
  do_par = FALSE,
  obj = NULL,
  n_cores = NULL,
  output_path = NULL,
  what = c("SSB", "Rec"),
  what_par = NULL,
  perfect_data = FALSE,
  sim_type = c("conditional", "joint"),
  prior_means = c("assessment", "truth", "off")
)
```

## Arguments

- data:

  Data list from the fitted model (`$data`).

- parameters:

  Parameter list from the fitted model (`$par`).

- mapping:

  Mapping list from the fitted model (`$map`).

- random:

  Character vector of random effects.

- rep:

  Report list from the fitted model (`$rep`).

- sd_rep:

  `sdreport` object from the fitted model, used to get the fitted
  parameters with `get_optim_param_list`.

- n_sims:

  Number of simulation replicates (required).

- newton_loops:

  Number of Newton loops used when refitting (default = `3`).

- do_sdrep:

  Whether to run `sdreport` for each refit (default = `FALSE`). Stored
  in `$sd_rep`, with `NA` where it fails.

- do_par:

  Whether to run replicates in parallel with
  [`future::multisession`](https://future.futureverse.org/reference/multisession.html)
  (default = `FALSE`).

- obj:

  Fitted model object (default = `NULL`). Required under
  `sim_type = "joint"`, which draws parameters at its parameter vector
  and reports through it.

- n_cores:

  Number of cores for parallel runs (default = `NULL`, which uses
  `parallel::detectCores() - 1`).

- output_path:

  Path to save the simulated datasets as an RDS file, passed to
  [`Simulate_Pop_Static`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md)
  (default = `NULL`, not saved).

- what:

  Names of report quantities in `rep` to store from each refit (default
  = `c("SSB", "Rec")`).

- what_par:

  Names of parameters in `parameters` to store from each refit (default
  = `NULL`, none). Mapped parameters come back at the values the map
  gave them.

- perfect_data:

  Whether to simulate near-perfect data, with observation sds set to
  0.001 and input sample sizes to 1e6 (default = `FALSE`). Process error
  is left as is. A correct model should then recover the operating model
  closely, although a state-space model generally recovers it only to a
  few percent, and a process error sd conditioned on the fit comes back
  low. The truth for an estimated observation sd is then 0.001.

- sim_type:

  Type of self-test (default = `"conditional"`). Options:

  - `"conditional"`: Every replicate is simulated at the fitted
    parameters and process deviations, so only the observations are new.
    This tests how well the data determine this history, and process
    error sds generally come back low

  - `"joint"`: Each replicate's parameters are drawn from the fit's
    uncertainty (`sd_rep$jointPrecision`), and process deviations are
    drawn fresh at them, so each replicate is a new population with its
    own truth. This tests bias in every estimate, including process
    error sds, and with `do_sdrep = TRUE` whether the standard errors
    cover the truth

  Under `"joint"`, recruitment and initial deviations are drawn from
  their penalty
  ([`rec_devs_past_fit`](https://chengmatt.github.io/SPoRC/dev/reference/rec_devs_past_fit.md),
  [`init_devs_past_fit`](https://chengmatt.github.io/SPoRC/dev/reference/init_devs_past_fit.md));
  numbers at age, selectivity, catchability, movement, growth and a
  linked dsem from their processes; and F and discard mortality
  deviations when they are random effects. Observation error and
  composition parameters stay at the fit. A fit with no random effects
  uses the inverse of the fixed effect covariance in place of the joint
  precision.

- prior_means:

  Where each refit's priors are centered, see
  [`self_test_priors`](https://chengmatt.github.io/SPoRC/dev/reference/self_test_priors.md)
  (default = `"assessment"`). Options:

  - `"assessment"`: Priors as given in the assessment, so every
    replicate is pulled toward a prior the fit sits away from

  - `"truth"`: Catchability, natural mortality, steepness, R0 and
    selectivity priors are centered on the replicate's true value with
    their sd kept, and the mode of each Dirichlet and beta prior is
    moved there

  - `"off"`: All priors turned off

## Value

A list with:

- one element per name in `what`, then `what_par`:

  Arrays with replicates in the last dimension.

- `sd_rep`:

  List of `sdreport` objects (`NA` for failed replicates), when
  `do_sdrep = TRUE`.

- `truth`:

  Each replicate's true values for the same names, from the operating
  model where it holds the quantity
  ([`om_truth`](https://chengmatt.github.io/SPoRC/dev/reference/om_truth.md))
  and from the fit otherwise, e.g., observation error and composition
  parameters.

## Details

- Data weights from the fit are applied to the simulated data (e.g.,
  `ISS_FishAgeComps` scaled by `Wt_FishAgeComps` and `ObsSrvIdx_SE`
  divided by `sqrt(Wt_SrvIdx)`), and are set to 1 when refitting.

- Penalty weights (`Wt_Rec`, `Wt_Init_Rec`, `Wt_F`, `Wt_D`, `*_pe_wt`)
  are kept, and the operating model draws that process at its sd over
  the square root of the weight. An estimated sd under a weighted
  penalty comes back at that value.

- The operating model uses the fit's `bias_correct_pe`,
  `bias_correct_oe` and `sigmaR_switch`.

- Replicates that fail to refit are stored as `NA`.

## See also

Other Simulation Setup:
[`Setup_Sim_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Biologicals.md),
[`Setup_Sim_Containers()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Containers.md),
[`Setup_Sim_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md),
[`Setup_Sim_Fishing()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fishing.md),
[`Setup_Sim_Fleet_Devs()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fleet_Devs.md),
[`Setup_Sim_NAA_state()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_NAA_state.md),
[`Setup_Sim_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md),
[`Setup_Sim_Survey()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Survey.md),
[`Setup_Sim_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Tagging.md),
[`Setup_sim_env()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
[`Simulate_Pop_Static()`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md),
[`run_annual_cycle()`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md),
[`simulation_data_to_SPoRC()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_data_to_SPoRC.md)

## Examples

``` r
if (FALSE) { # \dontrun{
res <- simulation_self_test(
  data = obj$data, parameters = obj$par, mapping = obj$map,
  random = obj$random, rep = obj$rep, sd_rep = obj$sd_rep,
  n_sims = 100, what = c("SSB", "Rec", "Fmort")
)
str(res$SSB)

# parameters drawn from the fit's uncertainty, each replicate compared with its own truth
sd_rep <- RTMB::sdreport(fit, getJointPrecision = TRUE)
res <- simulation_self_test(
  data = fit$data, parameters = par, mapping = map, random = NULL,
  rep = fit$rep, sd_rep = sd_rep, obj = fit, n_sims = 100,
  what = "SSB", what_par = "ln_global_R0", sim_type = "joint"
)
rel_err <- (res$SSB - res$truth$SSB) / res$truth$SSB
} # }
```
