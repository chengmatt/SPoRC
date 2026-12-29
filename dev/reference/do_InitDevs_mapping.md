# Map initial age deviation parameters

Builds the map for `ln_InitDevs`
`[n_pop x n_regions x (n_ages - 1) x n_sexes]`, the log-scale deviations
from the equilibrium initial age structure.

## Usage

``` r
do_InitDevs_mapping(
  input_list,
  InitDevs_spec,
  rec_dd,
  init_age_devs_shared,
  InitDevs_sex_spec = "est_shared_s"
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- InitDevs_spec:

  How `ln_InitDevs` is estimated. Options:

  - `NULL`: Estimated by population and region. Not allowed when
    `rec_region_prop_spec = "no_dispersal"` and `n_pop > 1`

  - `"est_shared_r"`: One set per population, shared across its regions

  - `"est_shared_pop_r"`: One set shared across populations and regions

  - `"fix"`: All deviations fixed at their starting values

  When `rec_dd = "global"` and `n_regions > 1`, a value other than
  `NULL` must be `"est_shared_r"` or `"est_shared_pop_r"`. Under
  `equil_init_age_strc = 0` every deviation is fixed at zero, whatever
  the option.

- rec_dd:

  Recruitment density dependence from
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md).

- init_age_devs_shared:

  Integer vector of length `n_ages - 1`; ages with the same value share
  one parameter, and `NA` fixes an age. Read under
  `equil_init_age_strc = 3`.

- InitDevs_sex_spec:

  How initial age deviations are shared across sexes (default =
  `"est_shared_s"`). Options: `"est_shared_s"` (one curve for all sexes)
  or `"est_all"` (one curve per sex).

## Value

Updated `input_list` with `$map$ln_InitDevs`. Starting values are set to
zero for a plus group at equilibrium, for non-natal regions under
`"no_dispersal"`, and for every age under `equil_init_age_strc = 0`.
