# Draw fleet deviations for every replicate and rebuild the fleet arrays

Draws F deviations from the process in
[`Get_Fdev_PE_loglik`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Fdev_PE_loglik.md),
discard mortality deviations as iid, and selectivity deviations from the
process in
[`Get_PE_loglik`](https://chengmatt.github.io/SPoRC/dev/reference/Get_PE_loglik.md),
each kept at the fit over `n_cond_yrs`. F and discard mortality are
rebuilt in the drawn cells as `exp(ln_F_mean + ln_F_devs)` and
`plogis(logit_dmr_mean + logit_dmr_devs)`, and selectivity with
[`Get_Selex_Array`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex_Array.md).
Years past the fit draw selectivity deviations on from the last fitted
year
([`extend_devs_past_fit`](https://chengmatt.github.io/SPoRC/dev/reference/extend_devs_past_fit.md)),
stored as `ln_<type>sel_devs_proj`. A bicubic surface keeps its last
fitted year's selectivity past the fit.

## Usage

``` r
draw_sim_fleet_devs(sim_env)
```

## Arguments

- sim_env:

  Simulation environment with what
  [`Setup_Sim_Fleet_Devs`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fleet_Devs.md)
  stored, `n_yrs`, `n_sims` and `n_cond_yrs` (`NULL` or `0` draws every
  fitted year).

## Value

`invisible(NULL)`. `sim_env` is modified in place.
