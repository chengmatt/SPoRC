# Move stacked tag cohorts, each age and sex with its own movement matrix

Every cohort in the stack is moved at once. The result is the same as
`t(tag_vec) %*% move_mat` taken one cohort, age and sex at a time.

## Usage

``` r
move_tag_stack(tag_stack, move_mat)
```

## Arguments

- tag_stack:

  Tags `[n_regions x n_ages x n_sexes x n_cohorts]`.

- move_mat:

  Movement matrices `[region from x region to x n_ages x n_sexes]`.

## Value

The moved tags, with the same dimensions as `tag_stack`.
