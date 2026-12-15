# Process error penalty on fishing mortality deviations

Negative log likelihood of `ln_F_devs` under an iid, random walk or
AR(1) process, returned with the same dimensions as `ln_F_devs` (zero
where a deviation is not estimated). Only estimated deviations are
penalized. For the random walk and AR(1), the step between two estimated
years is taken over the years between them, so estimated years need not
be contiguous (e.g., around years with no catch).

## Usage

``` r
Get_Fdev_PE_loglik(
  PE_model,
  ln_sigmaF,
  Fdev_rho,
  ln_F_devs,
  map_ln_F_devs,
  Fdev_pen_center = 0
)
```

## Arguments

- PE_model:

  Process error structure. Options:

  - `1`: iid

  - `2`: Random walk, with the first estimated year on a diffuse \\N(0,
    5)\\

  - `3`: AR(1), with the first estimated year from its stationary
    distribution

- ln_sigmaF:

  Process error sd `[n_regions x n_seas x n_fish_fleets]`, log scale.

- Fdev_rho:

  AR(1) correlation `[n_regions x n_seas x n_fish_fleets]`,
  unconstrained (back-transformed with
  [`rho_trans`](https://chengmatt.github.io/SPoRC/dev/reference/rho_trans.md)).
  Only used when `PE_model = 3`.

- ln_F_devs:

  Fishing mortality deviations
  `[n_regions x n_years x n_seas x n_fish_fleets]`, log scale.

- map_ln_F_devs:

  Map of `ln_F_devs` from
  [`do_Fmort_mapping`](https://chengmatt.github.io/SPoRC/dev/reference/do_Fmort_mapping.md),
  `NA` where a deviation is fixed. A deviation is estimated wherever
  catch is used or `ObsCatch` is `NA` (missing), while a recorded zero
  catch is a closure and is not estimated.

- Fdev_pen_center:

  Center of the iid penalty (default = `0`). `0` centers on zero and `1`
  on the deviations' own mean.

## Value

Negative log likelihood of each deviation, the same dimensions as
`ln_F_devs`.
