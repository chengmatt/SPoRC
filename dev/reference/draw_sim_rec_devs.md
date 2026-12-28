# Draw the recruitment deviations for a year

Writes each population and region's log recruitment deviation into
`sim_env$ln_RecDevs[, , y, sim]`, scaling `rec_devs_z` from
[`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md)
so the deviations do not depend on the observation draws. Under
`rec_lag = 0`,
[`run_annual_cycle`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md)
draws year `y`'s deviations at the end of year `y - 1`, so catch advice
for year `y` can be converted to F knowing its recruits.

## Usage

``` r
draw_sim_rec_devs(y, sim, sim_env)
```

## Arguments

- y:

  Year index.

- sim:

  Replicate index.

- sim_env:

  Simulation environment from
  [`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
  modified in place (`ln_RecDevs`).

## Value

`invisible(NULL)`. `sim_env` is modified in place.

## Details

- Every region of every population draws its own deviation, unless a fit
  shares them (see
  [`get_fit_rec_devs_draws`](https://chengmatt.github.io/SPoRC/dev/reference/get_fit_rec_devs_draws.md)),
  and populations with `R0 = 0` get zero deviations

- `RecDevs_model` sets the mean of the draw: zero for iid, the previous
  year's deviation for a random walk, and `RecDevs_rho` times it for an
  AR1

- Only iid and AR1 deviations are bias corrected, since a random walk
  has no stationary variance

- A year covered by `Rec_input` draws nothing, and a year covered by
  `ln_RecDevs_input` uses those deviations
