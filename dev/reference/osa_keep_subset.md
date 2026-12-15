# Get the observations kept for internal OSA residuals

Helper function that drops the last bin of each composition, which is
determined by the others and so has no residual.

## Usage

``` r
osa_keep_subset(last_in_group)
```

## Arguments

- last_in_group:

  Logical vector (may contain `NA`) flagging the last bin of each
  composition, from `pack_comp_osa` or `pack_tag_osa` with
  `return_labels = TRUE`.

## Value

Integer vector of positions to keep.
