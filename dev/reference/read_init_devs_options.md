# Read the initial abundance options into the codes the model reads

Reads `InitDevs_type`, `InitDevs_ages` and `Use_InitDevs_pen`, or the
older `equil_init_age_strc` and `init_age_devs_shared` when none of
those three are given. Both forms give the same codes: `init_age_strc`
(`4` under `"free"`), `equil_init_age_strc` (`0` no deviations, `1` all
ages but the plus group, `2` all ages, `3` shared ages, `4` all ages and
no penalty), `init_age_devs_shared` and `Use_InitDevs_pen`.

## Usage

``` r
read_init_devs_options(
  init_age_strc,
  equil_init_age_strc,
  init_age_devs_shared,
  InitDevs_type,
  InitDevs_ages,
  Use_InitDevs_pen,
  n_ages
)
```

## Arguments

- init_age_strc, equil_init_age_strc:

  Integer codes from
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md).

- init_age_devs_shared, InitDevs_type, InitDevs_ages, Use_InitDevs_pen:

  As given to
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md).

- n_ages:

  Number of ages, including the plus group.

## Value

A list with `init_age_strc`, `equil_init_age_strc`,
`init_age_devs_shared` and `Use_InitDevs_pen`.
