# Selectivity-weighted weight at age

Returns the mean weight at age of the fish taken by a length-selective
gear, \\\sum_l P(l \mid a) s(l) w(l) / \sum_l P(l \mid a) s(l)\\.

## Usage

``` r
get_selected_waa(key, sel_l, w_len)
```

## Arguments

- key:

  Age-length key \\P(l \mid a)\\ `[n_lens x n_ages]`.

- sel_l:

  Selectivity at length, of length `n_lens`.

- w_len:

  Weight at the bin midpoints, of length `n_lens`.

## Value

Weight at age, of length `n_ages`.
