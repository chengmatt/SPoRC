# Read the operating model's initial abundance options

Reads `InitDevs_type` and `InitDevs_ages` for
[`Setup_Sim_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md),
or the older `init_age_strc = "free"` when neither is given, which then
draws every age as before. Under `"devs"`, the ages are returned as an
index into the drawn deviations: each age takes the draw at the position
given, and `NA` is zero.

## Usage

``` r
read_sim_init_devs_options(
  init_age_strc,
  InitDevs_type,
  InitDevs_ages,
  has_input,
  n_ages
)
```

## Arguments

- init_age_strc:

  Integer code from
  [`Setup_Sim_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md).

- InitDevs_type, InitDevs_ages:

  As given to
  [`Setup_Sim_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md).

- has_input:

  Whether `ln_InitDevs_input` was given.

- n_ages:

  Number of ages, including the plus group.

## Value

A list with `init_age_strc` (`4` under `"free"`), `InitDevs_type`, and
`age_idx` (`NULL` when every age is drawn).
