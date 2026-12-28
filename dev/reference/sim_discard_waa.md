# Weight at age of the fish a fleet discards

`WAA_disc` when the operating model has it, i.e. when a fleet selects
and retains at length and weighs the fish it selects
(`fish_waa_selected = 1`), so the fish discarded at an age are smaller
than the fish landed. Otherwise both weigh the same, `WAA_fish`.

## Usage

``` r
sim_discard_waa(sim_env, pops, r, y, seas, f, sim)
```

## Arguments

- sim_env:

  Simulation environment.

- pops, r, y, seas, f, sim:

  Population, region, year, season, fleet and replicate indices.
  Populations and regions can be vectors.

## Value

Weight at age, with every dimension of `WAA_fish` kept.
