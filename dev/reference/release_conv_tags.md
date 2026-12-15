# Release conventional tags for a year

Spreads each cohort's `n_tags` (or `n_tags_rel_input`) across
populations, ages and sexes in proportion to the numbers at age in the
release region (`NAA_bef`), times the fleet's selectivity for a fishery
or survey platform, rounded to integers. The releases are then summed to
the resolution of the recapture likelihood with
[`marginalize_conv_fish_tags`](https://chengmatt.github.io/SPoRC/dev/reference/marginalize_conv_fish_tags.md).

## Usage

``` r
release_conv_tags(y, sim, sim_env)
```

## Arguments

- y:

  Year index.

- sim:

  Replicate index.

- sim_env:

  Simulation environment from
  [`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
  modified in place (`conv_tagged_fish` and `conv_tagged_fish_attr` for
  each cohort released in year `y`).

## Value

`invisible(NULL)`. `sim_env` is modified in place.
