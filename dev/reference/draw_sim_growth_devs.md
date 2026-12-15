# Draw growth deviations for every replicate and rebuild growth

Draws each time-varying growth parameter and the semi-parametric surface
with
[`draw_growth_pe_surface`](https://chengmatt.github.io/SPoRC/dev/reference/draw_growth_pe_surface.md),
at the fitted process error parameters. The fit's maps decide what is
drawn: fixed cells stay at zero, a shared level gets one draw, and years
past the fit are active. The first `n_cond_yrs` years keep the fit's
deviations (or the replicate's own draw under a joint self-test). Growth
is then rebuilt with
[`derive_sim_growth`](https://chengmatt.github.io/SPoRC/dev/reference/derive_sim_growth.md).

## Usage

``` r
draw_sim_growth_devs(sim_env)
```

## Arguments

- sim_env:

  Simulation environment with what
  [`Setup_Sim_Growth_RE`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Growth_RE.md)
  stored, `n_yrs`, `n_sims` and `n_cond_yrs` (`NULL` or `0` draws every
  year).

## Value

`invisible(NULL)`. `sim_env` is modified in place.
