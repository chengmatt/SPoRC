# Take the linked deviations out of their own penalty

Helper function used by `sync_dev_map_data`. Every deviation penalty
reads `data$map_<parameter>` rather than the map itself, so setting the
linked cells to `NA` there takes those deviations out of their own
penalty.

## Usage

``` r
apply_dsem_link_switch(data)
```

## Arguments

- data:

  List of data with `dsem_link_par` and `dsem_link_cell`.

## Value

Updated `data` with the linked cells set to `NA` in each map mirror.
