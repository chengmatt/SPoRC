# Sum a conditional age-at-length array across populations, for one length row

As
[`caal_sum_pop`](https://chengmatt.github.io/SPoRC/dev/reference/caal_sum_pop.md),
for a single length row.

## Usage

``` r
caal_sum_pop_len(
  arr,
  y,
  seas,
  l,
  f,
  n_pop,
  n_regions,
  n_ages,
  n_sexes,
  caal_len_bin_map = NULL
)
```

## Arguments

- arr:

  Array
  `[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x n_fleets]`.

- y, seas, l, f:

  Year, season, length row and fleet to extract.

- n_pop, n_regions, n_ages, n_sexes:

  Model dimensions.

- caal_len_bin_map:

  Model length bins each age-at-length row covers, as 0 or 1
  `[n_lens x n_caal_lens]` (default = `NULL`, `l` is a model length
  bin).

## Value

Array `[n_regions x n_ages x n_sexes]`.
