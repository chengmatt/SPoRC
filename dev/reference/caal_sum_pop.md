# Sum a conditional age-at-length array across populations

Sums the population dimension, which the likelihood does not use, for
one year, season and fleet. With `caal_len_bin_map`, each age-at-length
row then sums the model length bins it covers.

## Usage

``` r
caal_sum_pop(
  arr,
  y,
  seas,
  f,
  n_pop,
  n_regions,
  n_lens,
  n_ages,
  n_sexes,
  caal_len_bin_map = NULL
)
```

## Arguments

- arr:

  Array
  `[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x n_fleets]`.

- y, seas, f:

  Year, season and fleet to extract.

- n_pop, n_regions, n_lens, n_ages, n_sexes:

  Model dimensions.

- caal_len_bin_map:

  Model length bins each age-at-length row covers, as 0 or 1
  `[n_lens x n_caal_lens]` (default = `NULL`, one row per model bin).

## Value

Array `[n_regions x n_length_rows x n_ages x n_sexes]`.
