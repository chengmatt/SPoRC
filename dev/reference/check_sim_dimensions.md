# Check the dimensions of an operating model input

Checks that `x` has the dimensions expected for the simulation input
named in `what`, and stops with an error if it does not. Simulation
inputs generally have `n_sims` as their last dimension. The dimension
arguments default to `NULL`, and only those used by `what` are needed.

## Usage

``` r
check_sim_dimensions(
  x,
  n_pop = NULL,
  n_regions = NULL,
  n_years = NULL,
  n_ages = NULL,
  n_lens = NULL,
  n_sexes = NULL,
  n_seas = NULL,
  n_fish_fleets = NULL,
  n_srv_fleets = NULL,
  n_sims = NULL,
  what
)
```

## Arguments

- x:

  Array or vector to check.

- n_pop:

  Number of populations.

- n_regions:

  Number of regions.

- n_years:

  Number of model years.

- n_ages:

  Number of ages.

- n_lens:

  Number of length bins.

- n_sexes:

  Number of sexes.

- n_seas:

  Number of seasons.

- n_fish_fleets:

  Number of fishery fleets.

- n_srv_fleets:

  Number of survey fleets.

- n_sims:

  Number of simulations.

- what:

  Name of the input being checked, which sets the expected dimensions.

## Value

No return value. Called for its error.
