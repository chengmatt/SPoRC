# Draw jittered starting values for one jitter iteration

Helper function used within
[`do_jitter`](https://chengmatt.github.io/SPoRC/dev/reference/do_jitter.md).
Adds normal noise to the starting values and returns the fixed and
random effects separately, since
[`nlminb()`](https://rdrr.io/r/stats/nlminb.html) only sees the fixed
effects and the random effects have to be written into
`obj$env$last.par` by the caller.

## Usage

``` r
jitter_start_values(obj, par_vec, sd, jitter_random)
```

## Arguments

- obj:

  RTMB model object from `MakeADFun`.

- par_vec:

  Starting values, either the fixed-effect vector (`length(obj$par)`) or
  the joint fixed and random vector (`length(obj$env$par)`). `NULL` uses
  the model's own start.

- sd:

  Standard deviation of the additive normal draws.

- jitter_random:

  Whether the random effects are jittered as well.

## Value

A list with `fixed` (jittered fixed effects), `random` (random-effect
starting values in `obj$env$random` order, jittered only when
`jitter_random = TRUE` and empty when there are no random effects), and
`joint` (both combined in `obj$env$par` order).
