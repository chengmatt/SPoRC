# Dirichlet prior on movement

Dirichlet prior on the movement fractions out of each region. For CTMC
movement (`move_type = 1`), the prior is on the annual fractions
\\\exp(\dot{Q})\\, not the seasonal fractions \\\exp(\dot{Q} \Delta t)\\
in `Movement`. These differ when `ctmc_scale_by_seasdur = 1`, and since
a season's movement matrix approaches the identity as seasons get
shorter, a prior on the seasonal fractions would get stronger as
`n_seas` increases. On the annual fractions, `alpha` means the same
thing for any number of seasons. For unstructured movement
(`move_type = 0`), the prior is on `Movement` directly.

## Usage

``` r
get_movement_dirichlet_prior(
  Movement_prior,
  Movement,
  Mrate = NULL,
  prior_jacobian = 0,
  jacobian_props = NULL,
  move_steps = NULL
)
```

## Arguments

- Movement_prior:

  Data frame with columns `pop`, `region_from`, `year`, `seas`, `age`,
  `sex` and `alpha` (a list column of Dirichlet concentration vectors),
  one row per movement-from vector. For CTMC movement, `seas` selects
  the season whose rates give the annual fractions.

- Movement:

  Movement matrices
  `[n_pop x region from x region to x n_yrs x n_seas x n_ages x n_sexes]`.

- Mrate:

  Instantaneous movement rates \\\dot{Q}\\, the same dimensions as
  `Movement` and not scaled by season duration (default = `NULL`,
  unstructured movement, where `Movement` is used).

- prior_jacobian:

  Whether to add the log Jacobian of the multinomial logit to each row
  of unstructured movement (default = `0`), see
  [`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).
  CTMC movement has no closed form and gets none.

- jacobian_props:

  For each row, whether the logit of each destination is estimated (`0`
  or `1`), from
  [`get_prior_jacobian_rows`](https://chengmatt.github.io/SPoRC/dev/reference/get_prior_jacobian_rows.md)
  (default = `NULL`, all estimated).

- move_steps:

  The steps, from
  [`Get_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Movement.md)
  (default = `NULL`, each season one step at `Mrate`). A season split
  into steps moves the year through its steps in order, each for its
  share of the year.

## Value

Negative log likelihood, summed over the rows of `Movement_prior`.
