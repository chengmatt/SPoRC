# Get the names of the deviation series a dsem can link

Writes the names of deviation series from array indices, for use in
arrow lines. A series is one time series of deviations at fixed indices
of every dimension but the year, so recruitment in three regions is
three series, `rec_Pop_1_Region_1` through `rec_Pop_1_Region_3`.

## Usage

``` r
dsem_series(input_list, process, ..., estimated = TRUE)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`, after the setup function
  for that process.

- process:

  Deviations to name (required). Options are `"rec"`, `"growth"`,
  `"growth_semipar"`, `"NAA"`, `"move"`, `"fish_q"` and `"srv_q"`.

- ...:

  Indices to keep, named by dimension in any case: `pop`, `region`,
  `from`, `to`, `seas`, `age`, `sex`, `par` or `fleet`, whichever the
  process has. These are array indices, so `age = 3` is the third model
  age, and a dimension left out keeps every level. Under CTMC movement,
  `to` has one level and `from` is the region itself.

- estimated:

  Whether to leave out series the map fixes, which an arrow has no
  parameter to link (default = `TRUE`).

## Value

Character vector of series names, in the order
[`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)
reads them, and empty when the model has no such series (such as
movement with one region).

## See also

[`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)

## Examples

``` r
if (FALSE) { # \dontrun{
  dsem_series(input_list, "rec")                          # every recruitment series
  s <- dsem_series(input_list, "move", from = 1, to = 2)   # one exchange, every age
  paste0(s, " <-> ", s, ", 0, sd_move")                    # arrow lines sharing one sd
} # }
```
