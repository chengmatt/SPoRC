# Pool tag recaptures over the population, age and sex pools

Sums recaptures over the members of each population, age and sex pool,
for every cohort, year at liberty, season, region and fleet at once.

## Usage

``` r
pool_conv_tag_recap(
  recap,
  pop_pool,
  age_pool,
  sex_pool,
  n_pop_pool = length(pop_pool),
  n_age_pool = length(age_pool),
  n_sex_pool = length(sex_pool)
)
```

## Arguments

- recap:

  Recaptures
  `[liberty x n_seas x n_cohorts x n_pop x n_regions x n_ages x n_sexes x n_fish_fleets]`.

- pop_pool, age_pool, sex_pool:

  Lists of the populations, ages and sexes in each pool.

- n_pop_pool, n_age_pool, n_sex_pool:

  Number of population, age and sex pools to take from the lists
  (default = all of them).

## Value

Pooled recaptures
`[liberty x n_seas x n_cohorts x n_regions x sex pool x age pool x pop pool x n_fish_fleets]`.
