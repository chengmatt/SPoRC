# Survey observation model

Computes the predicted survey index at age and length and the survey
indices from the population. Arrays named as outputs (e.g., `srv_q`,
`SrvIAA`) are passed in with their dimensions set and returned filled
over `1:n_yrs` (`srv_sel` is updated when selectivity is by length).
Called from
[`SPoRC_rtmb`](https://chengmatt.github.io/SPoRC/dev/reference/SPoRC_rtmb.md).

## Usage

``` r
get_survey_observation_model(
  n_pop,
  n_regions,
  n_yrs,
  n_seas,
  n_srv_fleets,
  n_sexes,
  srv_q_blocks,
  ln_srv_q,
  srv_q,
  ln_srv_q_devs,
  srv_selex_type,
  srv_sel,
  srv_sel_l,
  SizeAgeTrans,
  NAA,
  ZAA,
  t_srv,
  SrvIAA,
  fit_lengths,
  SrvIAL,
  srv_idx_type,
  WAA_srv,
  PredSrvIdx,
  Mrate = NULL,
  move_steps = NULL,
  move_timing = 0,
  seasdur = rep(1, n_seas),
  srv_idx_ages = NULL,
  srv_q_type = NULL,
  ObsSrvIdx = NULL,
  UseSrvIdx = NULL,
  SrvIdx_seas_Type = NULL,
  do_caal = 0,
  Srv_caal = NULL,
  SizeAgeTrans_srv = NULL,
  srv_len_comp_sel = NULL,
  expm_nsub = 0,
  srv_sel_zero_ages = NULL
)
```

## Arguments

- n_pop, n_regions, n_yrs, n_seas, n_srv_fleets, n_sexes:

  Model dimensions.

- srv_q_blocks:

  Catchability time block `[n_regions x n_yrs x n_srv_fleets]`.

- ln_srv_q:

  Log survey catchability `[n_regions x n_blocks x n_srv_fleets]`.

- srv_q:

  Survey catchability `[n_regions x n_yrs x n_srv_fleets]`, filled here.

- ln_srv_q_devs:

  Log-scale annual catchability deviations
  `[n_regions x n_yrs x n_srv_fleets]`, or `NULL` for none.

- srv_selex_type:

  Whether survey selectivity is by age (`0`) or length (`1`).

- srv_sel:

  Survey selectivity at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_srv_fleets]`.
  When `srv_selex_type = 1`, it is computed here from `srv_sel_l`
  through the size-age transition matrix.

- srv_sel_l:

  Survey selectivity at length
  `[n_regions x n_yrs x n_lens x n_sexes x n_srv_fleets]`.

- SizeAgeTrans:

  Size-age transition matrix
  `[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes]`.

- NAA:

  Numbers at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`.

- ZAA:

  Total mortality at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`.

- t_srv:

  Survey timing, as the fraction of the season elapsed
  `[n_regions x n_seas x n_srv_fleets]`.

- SrvIAA:

  Survey index at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_srv_fleets]`,
  filled here.

- fit_lengths:

  Whether length compositions are computed (`0` or `1`).

- SrvIAL:

  Survey index at length
  `[n_pop x n_regions x n_yrs x n_seas x n_lens x n_sexes x n_srv_fleets]`,
  filled here.

- srv_idx_type:

  Survey index type by fleet `[n_srv_fleets]`: `0` = abundance, `1` =
  biomass.

- WAA_srv:

  Survey weight at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_srv_fleets]`.

- PredSrvIdx:

  Predicted survey index
  `[n_pop x n_regions x n_yrs x n_seas x n_srv_fleets]`, filled here.

- Mrate:

  Instantaneous movement rates
  `[n_pop x n_regions (from) x n_regions (to) x n_yrs x n_seas x n_ages x n_sexes]`
  (default = `NULL`). Required under `move_timing = 2`.

- move_steps:

  The steps, with each one's season (`seas`), share of its season
  (`len`) and rates (`Mrate`, laid out as `Mrate` with the steps in
  place of the seasons) (default = `NULL`, each season one step at
  `Mrate`).

- move_timing:

  Order of movement and mortality within a season (default = `0`), see
  [`build_seas_operator`](https://chengmatt.github.io/SPoRC/dev/reference/build_seas_operator.md).
  Under `2`, the numbers are advanced to the survey time with
  [`survey_state`](https://chengmatt.github.io/SPoRC/dev/reference/survey_state.md).

- seasdur:

  Season durations `[n_seas]` (default = `rep(1, n_seas)`), used to
  scale `Mrate` under `move_timing = 2`.

- srv_idx_ages:

  Ages summed in each fleet's index, as 0 or 1 weights
  `[n_ages x n_srv_fleets]` (default = `NULL`, all ages). A single age
  gives an index of that age alone, while the compositions still use
  every age.

- srv_q_type:

  How catchability is obtained by fleet `[n_srv_fleets]` (default =
  `NULL`, all estimated): `0` = estimated as `exp(ln_srv_q)`, `1` =
  solved analytically as the ratio of mean observed to mean predicted,
  `2` = solved analytically on the log scale as
  `exp(mean(log(obs) - log(pred)))`.

- ObsSrvIdx, UseSrvIdx:

  Observed survey index and whether each value is used
  `[n_regions x n_yrs x n_seas x n_srv_fleets]` (default = `NULL`). Only
  needed when a fleet solves catchability analytically.

- SrvIdx_seas_Type:

  Whether each fleet's index is fit by season (`0`) or as a year total
  (`1`), in which case an analytic catchability is solved against that
  total, `[n_srv_fleets]` (default = `NULL`, all by season).

- do_caal:

  Whether the survey index at length and age array is built (default =
  `0`).

- Srv_caal:

  Survey index at length and age
  `[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x n_srv_fleets]`
  (default = `NULL`). Only filled when `do_caal = 1` and
  `fit_lengths = 1`.

- SizeAgeTrans_srv:

  Each survey's own size-age transition matrix from the growth module
  `[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x n_srv_fleets]`
  (default = `NULL`, the shared `SizeAgeTrans` is used).

- srv_len_comp_sel:

  How the survey index at length is formed, by fleet `[n_srv_fleets]`
  (default = `NULL`, all `0`): `0` = the index at age spread over
  lengths, `1` = the numbers spread over lengths and then selected at
  length, \\I_l = s(l) \sum_a P(l \mid a)\\ N_a e^{-t Z_a}\\. `1`
  requires `srv_selex_type = 1`.

- expm_nsub:

  How the matrix exponential is computed under `move_timing = 2`
  (default = `0`). See
  [`mat_exp`](https://chengmatt.github.io/SPoRC/dev/reference/mat_exp.md).

- srv_sel_zero_ages:

  Ages each fleet does not select (`1`) under selectivity by length
  `[n_ages x n_srv_fleets]` (default = `NULL`, none).

## Value

List of `srv_q`, `srv_sel`, `SrvIAA`, `SrvIAL`, `Srv_caal` and
`PredSrvIdx`.
