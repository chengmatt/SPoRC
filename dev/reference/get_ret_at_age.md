# Retention at age from retention at length

Returns the share of the fish a fleet takes at each age that it keeps. A
fleet that selects by length does not take the average fish of an age,
so retention is averaged over the lengths it takes, \\\sum_l P(l \mid a)
s(l) r(l) / \sum_l P(l \mid a) s(l)\\, and selectivity at age times
retention at age is then the catch kept length by length, \\\sum_l P(l
\mid a) s(l) r(l)\\. A fleet that selects by age takes the average fish
of each age, and its retention at age is \\\sum_l P(l \mid a) r(l)\\.
Used by the model and the simulator.

## Usage

``` r
get_ret_at_age(key, ret_l, sel_l = NULL)
```

## Arguments

- key:

  Age-length key \\P(l \mid a)\\ `[n_lens x n_ages]`.

- ret_l:

  Retention at length, of length `n_lens`.

- sel_l:

  Selectivity at length, of length `n_lens` (default = `NULL`, for a
  fleet that selects by age).

## Value

Retention at age, of length `n_ages`.
