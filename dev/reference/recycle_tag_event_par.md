# Recycle a tag release event value to every event

Helper function used by
[`Setup_Sim_Tagging`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Tagging.md)
and
[`Setup_Mod_Tagging`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md).
A scalar is recycled to every release event, a vector of length
`n_events` is kept, and any other length stops setup.

## Usage

``` r
recycle_tag_event_par(x, n_events, what)
```

## Arguments

- x:

  Scalar or vector.

- n_events:

  Number of tag release events.

- what:

  Argument name used in the error message.

## Value

Vector of length `n_events`.
