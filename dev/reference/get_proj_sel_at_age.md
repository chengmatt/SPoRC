# Selectivity at age from selectivity at length, in the projected years

Averages each fleet's curve at length over the lengths of the fish at
each age, \\\sum_l P(l \mid a) s(l)\\. The mortality and survey
calculations do this for the fitted years, and this does it for the
projected years after them, which a projection reads with
`sel_opt = "propagate"`
([`Setup_Mod_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Projection.md)).
A projected year uses its own age-length key where there is one.
Supplied keys and growth followed by cohort stop at the last fitted
year, and that year's key is then used for every year after it (a
projection fills in the keys by cohort itself, see
`get_proj_cohort_growth_year`).

## Usage

``` r
get_proj_sel_at_age(
  sel,
  sel_l,
  yrs,
  SizeAgeTrans,
  SizeAgeTrans_fleet = NULL,
  taken_l = NULL,
  zero_ages = NULL
)
```

## Arguments

- sel:

  Selectivity (or retention) at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fleets]`.

- sel_l:

  Selectivity (or retention) at length
  `[n_regions x n_yrs x n_lens x n_sexes x n_fleets]`.

- yrs:

  Year indices to fill.

- SizeAgeTrans:

  Age-length key shared by every fleet
  `[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes]`.

- SizeAgeTrans_fleet:

  Age-length key of each fleet, with `n_fleets` as the last dimension
  (default = `NULL`, `SizeAgeTrans` is used).

- taken_l:

  Selectivity at length of the same fleets, given for a retention curve
  so that it averages over the lengths taken (see
  [`get_ret_at_age`](https://chengmatt.github.io/SPoRC/dev/reference/get_ret_at_age.md);
  default = `NULL`, every fish of the age).

- zero_ages:

  Ages each fleet does not select (`1`) `[n_ages x n_fleets]` (default =
  `NULL`, none).

## Value

`sel` with `yrs` filled.
