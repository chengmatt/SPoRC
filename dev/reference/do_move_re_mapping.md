# Map the movement deviations and their process error parameters

Helper function used by
[`Setup_Mod_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md).
Each origin and destination pair (region under CTMC movement) has its
own deviations, and the other dimensions are split into blocks by their
switch
([`move_dim_blocks`](https://chengmatt.github.io/SPoRC/dev/reference/move_dim_blocks.md)),
where cells in the same blocks share one deviation. The process error
parameters are a log sd and two AR1 correlations for each block of pairs
in `move_pe_spec`, where a correlation is mapped off unless its
dimension is `"ar1"`, and all three are mapped off under a dsem or
`"fix"`. Nothing is estimated when movement is fixed, the model has one
region, or every switch is `"none"`.

## Usage

``` r
do_move_re_mapping(
  input_list,
  move_year_re,
  move_age_re,
  move_pop_re,
  move_seas_re,
  move_sex_re,
  move_pe_spec
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`, with the `move_re_*`
  levels already in `$data`.

- move_year_re:

  How the deviations vary across years, as in
  [`Setup_Mod_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md).

- move_age_re:

  How the deviations vary across ages, as in
  [`Setup_Mod_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md).

- move_pop_re:

  How the deviations vary across populations, as in
  [`Setup_Mod_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md).

- move_seas_re:

  How the deviations vary across seasons, as in
  [`Setup_Mod_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md).

- move_sex_re:

  How the deviations vary across sexes, as in
  [`Setup_Mod_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md).

- move_pe_spec:

  How the process error parameters are shared across pairs, as in
  [`Setup_Mod_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md).

## Value

Updated `input_list` with the maps of `move_devs`, `move_pe_pars` and
the three correlation vectors, and with `$data$map_move_devs`, the pair
table `$data$move_pairs`, the block of every population, year, season,
age and sex (`$data$move_*_block`) and the process error block of every
pair (`$data$move_pe_block`).
