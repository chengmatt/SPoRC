# Whether fish move onto their spawning grounds before spawning biomass is counted

The spawning movement in `sgl_seas_spawning_movement` only applies with
more than one population. `use_spawning_movement` turns it on or off. A
list built before that switch existed has none, and then the movement
applies only in a single-season model, as it always did.

## Usage

``` r
spawn_move_on(use_spawning_movement, n_pop, n_seas)
```

## Arguments

- use_spawning_movement:

  `1` to apply the spawning movement, `0` not to, or `NULL` to apply it
  only when `n_seas = 1`.

- n_pop, n_seas:

  Number of populations and seasons.

## Value

`TRUE` or `FALSE`.
