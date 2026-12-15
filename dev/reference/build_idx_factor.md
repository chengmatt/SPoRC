# Set up common-factor draws for multivariate normal index fleets

Checks each multivariate normal fleet's covariance against its use
indicators with
[`parse_idx_cov`](https://chengmatt.github.io/SPoRC/dev/reference/parse_idx_cov.md),
decomposes it with
[`cov_to_factor`](https://chengmatt.github.io/SPoRC/dev/reference/cov_to_factor.md),
and records each cell's row in the covariance. Rows follow the cells
with a use indicator of 1 in array order (region fastest, then year,
then season), the same order the estimation model collects the
observations in.

## Usage

``` r
build_idx_factor(cov_list, like_type_vals, use_arr, n_fleets, what)
```

## Arguments

- cov_list:

  List of covariance matrices, one per fleet, `NULL` for fleets without
  one.

- like_type_vals:

  Index likelihood codes `[n_fleets]`. Only fleets coded `2`
  (multivariate normal) are decomposed.

- use_arr:

  Use indicators `[n_regions x n_yrs x n_seas x n_fleets]`. The year
  dimension can be shorter than the operating model's when projection
  years extend past the data.

- n_fleets:

  Number of fleets.

- what:

  Name used in error messages.

## Value

List with one element per fleet, `NULL` for fleets that are not
multivariate normal:

- `d`, `lambda`:

  From
  [`cov_to_factor`](https://chengmatt.github.io/SPoRC/dev/reference/cov_to_factor.md).

- `row`:

  Each cell's row in the covariance `[n_regions x n_yrs x n_seas]`, `NA`
  elsewhere.

- `d_mean`, `lambda_mean`:

  Used for cells outside the covariance.

- `chol_lower`:

  Lower Cholesky factor of the covariance, used by
  [`draw_sim_idx_mvn`](https://chengmatt.github.io/SPoRC/dev/reference/draw_sim_idx_mvn.md).
