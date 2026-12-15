# Classify the conventional tag likelihood family

Maps a tag likelihood code to the family used when packing and
evaluating OSA residuals.

## Usage

``` r
tag_fam_of(like_type)
```

## Arguments

- like_type:

  Tag likelihood code: `0` and `1` (Poisson, negative binomial) are
  counts, and `2` to `5` (multinomial, Dirichlet-multinomial) are
  compositions.

## Value

`"count"`, `"comp"`, or `NA` if the code is not recognized.
