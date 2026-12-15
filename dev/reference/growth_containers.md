# Empty arrays for the growth module output

Empty arrays for the growth module output

## Usage

``` r
growth_containers(
  n_pop,
  n_regions,
  n_yrs,
  n_seas,
  n_lens,
  n_ages,
  n_sexes,
  n_fish_fleets,
  n_srv_fleets,
  derive_waa
)
```

## Arguments

- n_pop, n_regions, n_yrs, n_seas, n_lens, n_ages, n_sexes,
  n_fish_fleets, n_srv_fleets:

  Model dimensions.

- derive_waa:

  Whether to include the weight at age arrays (`0` or `1`).

## Value

A list of zero arrays, with the elements returned by
[`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md).
