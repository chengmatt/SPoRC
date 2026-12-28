# Fishing and total mortality for one year

Computes fishing and total mortality for one year, and the
selectivity-weighted weight at age for the fleets that use it. This is
done a year at a time because under cohort growth, the size-age key that
length-based selectivity acts through is only known once the population
loop reaches that year (other growth models run it for every year before
the loop). The year's values are passed in and returned through `state`.

## Usage

``` r
compute_mortality_year(
  y,
  state,
  growth_model,
  derive_waa,
  fish_selex_type,
  ret_selex_type,
  srv_selex_type,
  fish_waa_selected,
  srv_waa_selected,
  fish_sel_l,
  ret_sel_l,
  srv_sel_l,
  wt_len_pars,
  growth_len_mid_vals,
  UseCatch,
  UseCatch_pop,
  missing_catch,
  UseCatchAA,
  UseCatchAA_pop,
  use_catch_aa,
  ln_F_mean,
  ln_F_devs,
  logit_dmr_mean,
  logit_dmr_devs,
  SizeAgeTrans,
  natmort,
  seasdur,
  n_pop,
  n_regions,
  n_seas,
  n_ages,
  n_sexes,
  n_fish_fleets,
  catch_seas_agg = NULL,
  catch_pop_seas_agg = NULL,
  catch_aa_seas_agg = NULL,
  catch_aa_pop_seas_agg = NULL,
  fish_sel_zero_ages = NULL
)
```

## Arguments

- y:

  Year index.

- state:

  Named list with `Fmort`, `dmr`, `fish_sel`, `ret_sel`, `ret_FAA`,
  `disc_FAA`, `tot_FAA`, `ZAA`, `WAA_fish`, `WAA_srv`,
  `SizeAgeTrans_fish` and `SizeAgeTrans_srv`. The last two can be
  `NULL`, in which case the shared `SizeAgeTrans` is used.

- growth_model, derive_waa:

  Growth model and whether weight at age is derived from growth.

- fish_selex_type, ret_selex_type, srv_selex_type:

  Whether selectivity is by age (`0`) or length (`1`).

- fish_waa_selected, srv_waa_selected:

  Whether each fleet uses a selectivity-weighted weight at age (`0` or
  `1`), by fleet.

- fish_sel_l, ret_sel_l, srv_sel_l:

  Selectivity at length
  `[n_regions x n_yrs x n_lens x n_sexes x n_fleets]`.

- wt_len_pars:

  Weight-length parameters `[n_pop x n_regions x n_sexes x 2]`.

- growth_len_mid_vals:

  Length bin midpoints used in the weight-length relationship.

- UseCatch, UseCatch_pop:

  Whether each cell fits an aggregated or population-specific catch
  observation.

- missing_catch:

  Logical array, `TRUE` where the aggregated catch observation is
  missing (rather than a recorded zero).

- UseCatchAA, UseCatchAA_pop:

  Whether each catch at age cell is fit (non-zero)
  `[n_regions x n_years x n_seas x n_ages x n_sexes x n_fish_fleets]`,
  with a leading population dimension for the second. A fleet fitting
  catch at age is fished in any cell where at least one age is fit, in
  either data source.

- use_catch_aa:

  Whether each fleet fits catch at age rather than aggregated catch
  (non-zero) `[n_fish_fleets]`.

- ln_F_mean, ln_F_devs:

  Log fishing mortality mean and deviations.

- logit_dmr_mean, logit_dmr_devs:

  Discard mortality rate mean and deviations, on the logit scale.

- SizeAgeTrans:

  Shared size-age transition matrix, used when `state` has no
  fleet-specific one from growth.

- natmort, seasdur:

  Natural mortality at age as a rate per year
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`, and season
  duration.

- n_pop, n_regions, n_seas, n_ages, n_sexes, n_fish_fleets:

  Model dimensions.

- catch_seas_agg, catch_pop_seas_agg:

  Whether each fleet's aggregated and population-specific catch are fit
  as a year total (`1`) or by season (`0`) `[n_fish_fleets]` (default =
  `NULL`, all by season). A fleet fit as a year total is fished in every
  season of a year with an observation.

- catch_aa_seas_agg, catch_aa_pop_seas_agg:

  The same, for catch at age and population-specific catch at age
  (default = `NULL`, all by season).

- fish_sel_zero_ages:

  Ages each fleet does not select (`1`) under selectivity by length
  `[n_ages x n_fish_fleets]` (default = `NULL`, none).

## Value

`state` with year `y` updated.

## Details

When selectivity and retention are both by length, retention at age is
the share retained of the fish the fleet selects
([`get_ret_at_age`](https://chengmatt.github.io/SPoRC/dev/reference/get_ret_at_age.md)),
and `WAA_fish` is the weight of the fish landed.
