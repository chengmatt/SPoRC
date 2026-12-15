# Set up the state-space numbers at age

Builds `ln_NAA`, the process error standard deviations `ln_sigmaNAA` and
their blocks, and their maps. The state covers ages 2 and older
(including the plus group) in years 2 and later, since year 1 is set by
`ln_InitDevs` and age 1 by `ln_RecDevs`.

## Usage

``` r
do_NAAstate_mapping(
  input_list,
  NAA_re,
  NAA_re_ages,
  NAA_re_years,
  NAA_sigma_spec,
  NAA_re_region = "iid",
  NAA_re_region_spec = "est_all",
  NAA_re_pop = "iid",
  NAA_re_sex = "iid",
  starting_values = list(),
  NAA_sigma_popblk_spec_vals,
  NAA_sigma_regionblk_spec_vals,
  NAA_sigma_yearblk_spec_vals,
  NAA_sigma_seasblk_spec_vals,
  NAA_sigma_ageblk_spec_vals,
  NAA_sigma_sexblk_spec_vals,
  NAA_pe_spec = "est_all",
  NAA_re_seasons = "annual",
  NAA_re_season = "iid",
  NAA_re_season_spec = "est_all",
  NAA_re_where = NULL,
  naa_sigma_given = TRUE
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- NAA_re:

  Process error model for numbers at age, with the same options as in
  [`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md).

- NAA_re_ages:

  Ages where the state is estimated (default = every age from the second
  on).

- NAA_re_years:

  Calendar years where the state is estimated (default = every year from
  the second on).

- NAA_sigma_spec:

  Whether `ln_sigmaNAA` is estimated. Options: `"est"` or `"fix"`.

- NAA_re_region:

  Correlation of the state across regions (default = `"iid"`). Options:
  `"iid"` (`0`) or `"us"` (`1`, unstructured).

- NAA_re_region_spec:

  How the region correlations are shared (default = `"est_all"`).
  Options: `"est_all"`, `"est_shared_p"`, `"est_shared_s"`,
  `"est_shared_p_s"` or `"fix"`.

- NAA_re_pop:

  Correlation of the state across populations (default = `"iid"`).
  Options: `"iid"` (`0`) or `"us"` (`1`).

- NAA_re_sex:

  Correlation of the state across sexes (default = `"iid"`). Options:
  `"iid"` (`0`) or `"us"` (`1`).

- starting_values:

  Named list of starting values from `...` in
  [`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md)
  (default = [`list()`](https://rdrr.io/r/base/list.html)).

- NAA_sigma_popblk_spec_vals:

  List of population indices in each block of `ln_sigmaNAA`.

- NAA_sigma_regionblk_spec_vals:

  List of region indices in each block of `ln_sigmaNAA`.

- NAA_sigma_yearblk_spec_vals:

  List of year indices in each block of `ln_sigmaNAA`.

- NAA_sigma_seasblk_spec_vals:

  List of season indices in each block of `ln_sigmaNAA`.

- NAA_sigma_ageblk_spec_vals:

  List of age indices in each block of `ln_sigmaNAA`.

- NAA_sigma_sexblk_spec_vals:

  List of sex indices in each block of `ln_sigmaNAA`.

- NAA_pe_spec:

  How `NAA_pe_pars` is shared, as in
  [`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md).

- NAA_re_seasons:

  Seasons where the state is estimated: `"annual"` (season 1 only),
  `"all"`, or a vector of season indices (default = `"annual"`).

- NAA_re_season:

  Correlation across seasons. Options: `"iid"` or `"us"` (default =
  `"iid"`).

- NAA_re_season_spec:

  How the season correlations are shared (default = `"est_all"`).

- NAA_re_where:

  Where the state is estimated, `[n_pop x n_regions]`, with `1` where it
  is estimated and `0` where a population is never in that region
  (default = `NULL`, everywhere).

- naa_sigma_given:

  Whether `NAA_sigma_spec` was supplied by the user; `"est"` is not
  allowed under `NAA_re = "dsem"`.

## Value

Updated `input_list` with the numbers at age state parameters, mapping
and data.
