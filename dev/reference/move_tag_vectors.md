# Move a set of tag vectors with one movement matrix

Each vector is one cohort's tags by region, moved as
`t(tag_vec) %*% move_mat`.

## Usage

``` r
move_tag_vectors(tag_vecs, move_mat)
```

## Arguments

- tag_vecs:

  List of tag vectors, each of length `n_regions`.

- move_mat:

  Movement matrix `[region from x region to]`.

## Value

List of the moved vectors, in the same order.
