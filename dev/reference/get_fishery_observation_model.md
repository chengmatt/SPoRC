# Fishery observation model

Computes predicted catch and discards (at age, at length and in total)
and fishery indices from fishing mortality and the population. A fishery
index is taken from the mean numbers available over the season, \\N (1 -
e^{-Z}) / Z\\ (the season integral under `move_timing = 2`), which are
the numbers fishing mortality is applied to in the catch equation.
Arrays named as outputs (e.g., `fish_q`, `CAA`) are passed in with their
dimensions set and returned filled over `1:n_yrs`. Called from
[`SPoRC_rtmb`](https://chengmatt.github.io/SPoRC/dev/reference/SPoRC_rtmb.md).

## Usage

``` r
get_fishery_observation_model(
  n_pop,
  n_regions,
  n_yrs,
  n_seas,
  n_fish_fleets,
  n_sexes,
  fish_q_blocks,
  ln_fish_q,
  fish_q,
  ret_FAA,
  disc_FAA,
  ZAA,
  NAA,
  CAA,
  DAA,
  CAL,
  DAL,
  PredCatch,
  PredDiscard,
  PredFishIdx,
  fit_lengths,
  SizeAgeTrans,
  catch_units,
  discard_units,
  WAA_fish,
  dmr,
  fish_idx_type,
  fish_sel,
  ret_sel,
  Mrate = NULL,
  move_steps = NULL,
  move_timing = 0,
  seasdur = rep(1, n_seas),
  NAA_int = NULL,
  fish_idx_ages = NULL,
  fish_q_type = NULL,
  ln_fish_q_devs = NULL,
  ObsFishIdx = NULL,
  UseFishIdx = NULL,
  FishIdx_seas_Type = NULL,
  fish_idx_seas_wt = NULL,
  do_caal = 0,
  Fish_caal = NULL,
  Fish_caal_discard = NULL,
  SizeAgeTrans_fish = NULL,
  fish_len_comp_sel = NULL,
  fish_selex_type = 0,
  ret_selex_type = 0,
  fish_sel_l = NULL,
  ret_sel_l = NULL,
  Fmort = NULL,
  expm_nsub = 0,
  WAA_disc = NULL,
  fish_sel_zero_ages = NULL
)
```

## Arguments

- n_pop, n_regions, n_yrs, n_seas, n_fish_fleets, n_sexes:

  Model dimensions.

- fish_q_blocks:

  Catchability time block `[n_regions x n_yrs x n_fish_fleets]`.

- ln_fish_q:

  Log fishery catchability `[n_regions x n_blocks x n_fish_fleets]`.

- fish_q:

  Fishery catchability `[n_regions x n_yrs x n_fish_fleets]`, filled
  here.

- ret_FAA, disc_FAA:

  Retained and discarded fishing mortality at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]`.

- ZAA:

  Total mortality at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`.

- NAA:

  Numbers at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`.

- CAA, DAA:

  Retained and discarded catch at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]`,
  replaced here by `ret_FAA` and `disc_FAA` times the numbers available.

- CAL, DAL:

  Retained and discarded catch at length
  `[n_pop x n_regions x n_yrs x n_seas x n_lens x n_sexes x n_fish_fleets]`,
  filled here.

- PredCatch, PredDiscard, PredFishIdx:

  Predicted catch, discards and fishery index
  `[n_pop x n_regions x n_yrs x n_seas x n_fish_fleets]`, filled here.

- fit_lengths:

  Whether length compositions are computed (`0` or `1`).

- SizeAgeTrans:

  Size-age transition matrix
  `[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes]`.

- catch_units:

  Units of catch by fleet `[n_fish_fleets]`: `0` = abundance, `1` =
  biomass.

- discard_units:

  Units of discards by fleet `[n_fish_fleets]`: `0` = abundance, `1` =
  biomass, `2` = fraction of the total catch discarded, in abundance,
  `3` = fraction of the total catch discarded, in biomass.

- WAA_fish:

  Fishery weight at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]`.

- dmr:

  Discard mortality rate `[n_regions x n_yrs x n_seas x n_fish_fleets]`.

- fish_idx_type:

  Fishery index type by fleet `[n_fish_fleets]`: `0` = abundance, `1` =
  biomass.

- fish_sel, ret_sel:

  Total and retained fishery selectivity at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]`.

- Mrate:

  Instantaneous movement rates
  `[n_pop x n_regions (from) x n_regions (to) x n_yrs x n_seas x n_ages x n_sexes]`
  (default = `NULL`). Used under `move_timing = 2` when `NAA_int` is not
  given.

- move_steps:

  The steps, with each one's season (`seas`), share of its season
  (`len`) and rates (`Mrate`, laid out as `Mrate` with the steps in
  place of the seasons) (default = `NULL`, each season one step at
  `Mrate`).

- move_timing:

  Order of movement and mortality within a season (default = `0`), see
  [`build_seas_operator`](https://chengmatt.github.io/SPoRC/dev/reference/build_seas_operator.md).
  Under `2`, catch is taken from the season-integrated abundance
  (`NAA_int`).

- seasdur:

  Season durations `[n_seas]` (default = `rep(1, n_seas)`), used to
  scale `Mrate` under `move_timing = 2`.

- NAA_int:

  Season-integrated abundance
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]` from
  [`get_population_projection`](https://chengmatt.github.io/SPoRC/dev/reference/get_population_projection.md)
  (default = `NULL`, computed here under `move_timing = 2`).

- fish_idx_ages:

  Ages summed in each fleet's index, as 0 or 1 weights
  `[n_ages x n_fish_fleets]` (default = `NULL`, all ages).

- fish_q_type:

  How catchability is obtained by fleet `[n_fish_fleets]` (default =
  `NULL`, all estimated): `0` = estimated as `exp(ln_fish_q)`, `1` =
  solved analytically as the ratio of mean observed to mean predicted,
  `2` = solved analytically on the log scale (see
  [`get_blocked_analytic_q`](https://chengmatt.github.io/SPoRC/dev/reference/get_blocked_analytic_q.md)).

- ln_fish_q_devs:

  Log-scale annual catchability deviations
  `[n_regions x n_yrs x n_fish_fleets]` (default = `NULL`, none).

- ObsFishIdx, UseFishIdx:

  Observed fishery index and whether each value is used
  `[n_regions x n_yrs x n_seas x n_fish_fleets]` (default = `NULL`).
  Only needed when a fleet solves catchability analytically.

- FishIdx_seas_Type:

  Whether each fleet's index is fit by season (`0`) or as a year total
  (`1`), in which case an analytic catchability is solved against that
  total, `[n_fish_fleets]` (default = `NULL`, all by season).

- fish_idx_seas_wt:

  Weight of each season in a year total
  `[n_regions x n_yrs x n_seas x n_fish_fleets]`, from
  [`get_fish_idx_seas_wt`](https://chengmatt.github.io/SPoRC/dev/reference/get_fish_idx_seas_wt.md)
  (default = `NULL`, when no fleet is fit as a year total).

- do_caal:

  Whether the catch at length and age arrays are built (default = `0`).

- Fish_caal, Fish_caal_discard:

  Retained and discarded catch at length and age
  `[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x n_fish_fleets]`
  (default = `NULL`). Only filled when `do_caal = 1` and
  `fit_lengths = 1`.

- SizeAgeTrans_fish:

  Each fleet's own size-age transition matrix from the growth module
  `[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x n_fish_fleets]`
  (default = `NULL`, the shared `SizeAgeTrans` is used).

- fish_len_comp_sel:

  How catch at length is selected, by fleet `[n_fish_fleets]` (default =
  `NULL`, all `0`): `0` = selected at age and then spread over lengths,
  so every fish of an age is equally catchable, `1` = spread over
  lengths and then selected at length, \\C_l = s(l) \sum_a P(l \mid a)\\
  N_a (1 - e^{-Z_a}) F / Z_a\\, so longer fish of an age are caught more
  often. `1` requires `fish_selex_type = 1`.

- fish_selex_type, ret_selex_type:

  Whether total and retention selectivity are by age (`0`) or length
  (`1`) (default = `0`).

- fish_sel_l, ret_sel_l:

  Total and retained selectivity at length
  `[n_regions x n_yrs x n_lens x n_sexes x n_fish_fleets]` (default =
  `NULL`). Used under `fish_len_comp_sel = 1`.

- Fmort:

  Fishing mortality `[n_regions x n_yrs x n_seas x n_fish_fleets]`
  (default = `NULL`). Used under `fish_len_comp_sel = 1`.

- expm_nsub:

  How the matrix exponential is computed under `move_timing = 2`
  (default = `0`). See
  [`mat_exp`](https://chengmatt.github.io/SPoRC/dev/reference/mat_exp.md).

- WAA_disc:

  Weight at age of the discarded fish, with the same dimensions as
  `WAA_fish` (default = `NULL`, discarded fish weigh the same as landed
  fish).

- fish_sel_zero_ages:

  Ages each fleet does not select (`1`) under selectivity by length
  `[n_ages x n_fish_fleets]` (default = `NULL`, none). `fish_sel`
  already has these zeros, so it is only read under
  `fish_len_comp_sel = 1`.

## Value

List of `fish_q`, `CAA`, `DAA`, `CAL`, `DAL`, `Fish_caal`,
`Fish_caal_discard`, `PredCatch`, `PredDiscard` and `PredFishIdx`.
