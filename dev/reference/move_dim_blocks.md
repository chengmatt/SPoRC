# Get the blocks of one movement deviation dimension

Helper function that turns one switch of
[`Setup_Mod_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md)
into a block for each level. Inactive levels get `NA`, `"none"` gives
one block, `"iid"`, `"ar1"` and `"us"` give a block per active level,
and a list gives the blocks as listed. Under a dsem, `"none"` also gives
a block per active level, since the dsem has one series per cell.

## Usage

``` r
move_dim_blocks(switch, active, n_levels, dsem = FALSE)
```

## Arguments

- switch:

  Value of the switch.

- active:

  Integer vector of the active levels.

- n_levels:

  Number of levels in the dimension.

- dsem:

  Whether the deviations follow a dsem (default = `FALSE`).

## Value

Integer vector of length `n_levels` with the block of each level.
