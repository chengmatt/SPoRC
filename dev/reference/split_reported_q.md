# Split a fit's reported catchability into its mean and deviations

The reported catchability is \\\exp(\ln q\_{blk} + \epsilon)\\. The mean
is the level the process error starts from, and the deviations are what
the conditioning years reproduce. A fleet with catchability solved from
the index has no `ln_q`, so its reported value is its mean.

## Usage

``` r
split_reported_q(rep_q, ln_q, q_blocks, q_type = NULL)
```

## Arguments

- rep_q:

  Reported catchability `[n_regions x n_yrs x n_fleets]`.

- ln_q:

  Block catchability, log scale `[n_regions x n_blocks x n_fleets]`.

- q_blocks:

  Block index `[n_regions x n_yrs x n_fleets]`.

- q_type:

  Whether each fleet's catchability is estimated (`0`) or solved from
  the index (nonzero) `[n_fleets]` (default = `NULL`, all estimated).

## Value

List with `q_mean` and `devs`, both `[n_regions x n_yrs x n_fleets]`.
