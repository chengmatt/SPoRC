# Sum tag counts over the dimensions the recapture likelihood does not resolve

Sums population, age and sex dimensions not in `tag_recaptures_attr`
into index 1 and zeros the other indices. Used to match the released
tags `conv_tagged_fish` to the resolution of the recapture likelihood.

## Usage

``` r
marginalize_conv_fish_tags(vals, tag_recaptures_attr, n_pop, n_ages, n_sexes)
```

## Arguments

- vals:

  Tag counts, read as `[n_pop x n_ages x n_sexes]`.

- tag_recaptures_attr:

  Dimensions resolved, from `"p"`, `"a"` and `"s"` joined by
  underscores, as `conv_fish_tag_attr` in
  [`Setup_Sim_Tagging`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Tagging.md).

- n_pop:

  Number of populations.

- n_ages:

  Number of ages.

- n_sexes:

  Number of sexes.

## Value

Array `[n_pop x n_ages x n_sexes]` with the summed dimensions at index
1.
